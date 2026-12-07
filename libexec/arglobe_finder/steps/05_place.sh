#!/usr/bin/env bash
# Step 05: place every query ARG against the 126,938 global ARGs.
#  a) Protein, vs the P100 cluster representatives (identical-protein clusters of the
#     global ARGs); works for every input type. Two DIAMOND runs:
#       nearest  best hit at >= 50% identity and coverage: the nearest global relative
#       P100     EVERY representative at 100% identity over >= 95% of both proteins. A
#                capped "top N" search lost these in big families, where longer,
#                non-identical representatives outscore the identical one. Low-complexity
#                masking is off (--masking 0): it shortened even a protein's alignment to itself
#                below 95% coverage. A query whose sequence is identical to a global protein
#                also joins that protein's P100 cluster through ref/global/p100_sequences.tsv.gz
#                (when the release has it): proteins with runs of X never reach 100% identity
#                in DIAMOND, not even against themselves.
#  b) Nucleotide: complete ORFs (partial = 00) only, MMseqs2 vs the L100 and L99 cluster
#     representatives of the global valid ORFs, >= 95% coverage of both sequences: the
#     variant levels used in the ARGlobe analyses.
# Usage: 05_place.sh <work_dir> <threads>
# Writes <work_dir>/place_nearest.tsv, place_P100.tsv, place_L100.tsv, place_L99.tsv
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/../config.sh"

WORK="$1"; THREADS="$2"
PDIR="${WORK}/place"; mkdir -p "${PDIR}"

# Query ARG proteins and complete-ORF CDS
awk -F'\t' '
  FILENAME == ARGV[1] { if (FNR > 1) want[$1] = 1; next }
  /^>/ { keep = (substr($1, 2) in want) } keep' "${WORK}/query_args.tsv" "${WORK}/proteins.faa" > "${PDIR}/args.faa"
awk -F'\t' '
  FILENAME == ARGV[1] { if (FNR > 1) want[$1] = 1; next }
  FILENAME == ARGV[2] { if (FNR > 1 && ($1 in want) && $7 == "00") ok[$1] = 1; next }
  /^>/ { keep = (substr($1, 2) in ok) } keep' "${WORK}/query_args.tsv" "${WORK}/genes.tsv" "${WORK}/cds.fna" > "${PDIR}/args_complete_cds.fna"

n_prot=$(grep -c '^>' "${PDIR}/args.faa" || true)
n_cds=$(grep -c '^>' "${PDIR}/args_complete_cds.fna" || true)
echo "[$(date +%H:%M:%S)] Placement: ${n_prot} ARG proteins, ${n_cds} complete ARG ORFs"

protein_search() {  # label  min_id  min_cov  max_target_seqs (0 = all)  [extra DIAMOND options]
  printf "qseqid\trep\tpident\taln_length\tqlen\tslen\tbitscore\n" > "${WORK}/place_$1.tsv"
  (( n_prot > 0 )) || return 0
  "${DIAMOND}" blastp --query "${PDIR}/args.faa" --db "${REF_DIR}/db/global_P100" \
    --out "${PDIR}/$1.tsv" --outfmt 6 qseqid sseqid pident length qlen slen bitscore \
    --id "$2" --query-cover "$3" --subject-cover "$3" --max-target-seqs "$4" \
    --sensitive --algo 1 "${@:5}" --threads "${THREADS}" --tmpdir "${WORK}/tmp" 2> "${WORK}/logs/05_$1.log"
  cat "${PDIR}/$1.tsv" >> "${WORK}/place_$1.tsv"
}
protein_search nearest "${PLACE_NEAREST_ID}" "${PLACE_NEAREST_COV}" 1
protein_search P100    100                   "${PLACE_COV}"          0 --masking 0
# Exact sequence = identical protein (trailing stop ignored): qseqid, rep, 100, length x3, no bitscore
P100_SEQ="${REF_DIR}/global/p100_sequences.tsv.gz"
if [[ -s "${P100_SEQ}" && ${n_prot} -gt 0 ]]; then
  awk -F'\t' -v OFS='\t' '
    NR == FNR { if (FNR > 1) rep[$1] = rep[$1] (rep[$1] == "" ? "" : " ") $2; next }
    /^>/ { if (id != "") emit(); id = substr($1, 2); s = ""; next } { s = s $0 }
    END { if (id != "") emit() }
    function emit(   n, a, i, L) { sub(/\*$/, "", s); if (!(s in rep)) return
      L = length(s); n = split(rep[s], a, " "); for (i = 1; i <= n; i++) print id, a[i], 100, L, L, L, "" }' \
    <(zcat "${P100_SEQ}") "${PDIR}/args.faa" >> "${WORK}/place_P100.tsv"
fi

for level in L100 L99; do
  min_id=$([[ "${level}" == L100 ]] && echo 1.0 || echo 0.99)
  printf "qseqid\trep\tfident\taln_length\tqlen\ttlen\tqcov\ttcov\tbits\n" > "${WORK}/place_${level}.tsv"
  (( n_cds > 0 )) || continue
  "${MMSEQS}" easy-search "${PDIR}/args_complete_cds.fna" "${REF_DIR}/db/global_${level}" \
    "${PDIR}/${level}.tsv" "${PDIR}/tmp_${level}" \
    --search-type 3 --min-seq-id "${min_id}" -c "0.${PLACE_COV}" --cov-mode 0 --alignment-mode 3 -k "${PLACE_NUC_KMER}" \
    --format-output query,target,fident,alnlen,qlen,tlen,qcov,tcov,bits \
    --threads "${THREADS}" > "${WORK}/logs/05_${level}.log" 2>&1
  cat "${PDIR}/${level}.tsv" >> "${WORK}/place_${level}.tsv"
  rm -rf "${PDIR}/tmp_${level}"
done
echo "  hits: P100 $(( $(wc -l < "${WORK}/place_P100.tsv") - 1 )) | L100 $(( $(wc -l < "${WORK}/place_L100.tsv") - 1 )) | L99 $(( $(wc -l < "${WORK}/place_L99.tsv") - 1 ))"

#!/usr/bin/env bash
# Step 01: validate the uploaded FASTA files and turn them into one protein set.
# Every input file is one sample (one genome, MAG, metagenome or protein set).
#
#   protein     used as is. Prodigal-style headers (>contig_N # start # end # strand # ...)
#               keep their contig and coordinates, so the MGE step can still run.
#   genome      Prodigal -p single per file (isolate genome or MAG); files under
#               PRODIGAL_SINGLE_MIN_BP fall back to -p meta (Prodigal cannot train on them).
#   metagenome  Prodigal -p meta, contigs split into chunks run in parallel.
#   gene        one gene (CDS or gene fragment) per record: the longest stop-free reading
#               frame of the 6 is translated.
#
# IDs follow the global 3-field form sample|contig|gene ('|' and spaces in names become '_').
# Usage: 01_prepare_input.sh <input_type> <work_dir> <threads> <file>...
# Writes <work_dir>/: samples.tsv, proteins.faa, genes.tsv, cds.fna, contigs.fna,
#                     contig_lengths.tsv, prepare_warnings.txt
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/../config.sh"

INPUT_TYPE="$1"; WORK="$2"; THREADS="$3"; shift 3
IN_DIR="${WORK}/input"; CALL_DIR="${WORK}/prodigal"
mkdir -p "${IN_DIR}" "${CALL_DIR}"
WARN="${WORK}/prepare_warnings.txt"; : > "${WARN}"

# ---- 1. One clean FASTA per sample: names sanitised, CRLF and blank lines removed -------
# Prints: n_seqs total_bp nt_fraction n_duplicate_names
clean_fasta() {
  zcat -f "$1" | awk -v OUT="$2" '
    { sub(/\r$/, "") }
    /^[ \t]*$/ { next }
    /^>/ {
      name = substr($1, 2); gsub(/[|\/\\\t]/, "_", name)
      if (name == "") name = "seq" (n + 1)
      if (name in seen) dup++
      seen[name] = 1; n++
      print ">" name substr($0, length($1) + 1) > OUT; next
    }
    { gsub(/[ \t]/, ""); s = toupper($0); bp += length(s)
      if (sampled < 200000) { sampled += length(s); nt += gsub(/[ACGTUN]/, "&", s) }
      print toupper($0) > OUT }
    END { printf "%d\t%d\t%.3f\t%d\n", n, bp, (sampled ? nt / sampled : 0), dup + 0 }'
}

printf "sample_id\tinput_file\tinput_type\tn_sequences\ttotal_bp_or_aa\tgene_calling\n" > "${WORK}/samples.tsv"
declare -A used_ids
for f in "$@"; do
  [[ -s "${f}" ]] || { echo "ERROR: empty or missing input: ${f}" >&2; exit 2; }
  sid="$(basename "${f}")"; sid="${sid%.gz}"; sid="${sid%.*}"
  sid="$(printf '%s' "${sid}" | tr -c 'A-Za-z0-9._-' '_')"
  if [[ -n "${used_ids[${sid}]:-}" ]]; then sid="${sid}_$(( ${#used_ids[@]} + 1 ))"; fi
  used_ids[${sid}]=1

  read -r n_seq total nt_frac n_dup < <(clean_fasta "${f}" "${IN_DIR}/${sid}.fa")
  (( n_seq > 0 )) || { echo "ERROR: ${f}: no FASTA records" >&2; exit 2; }
  (( total > 0 )) || { echo "ERROR: ${f}: headers but no sequence" >&2; exit 2; }
  (( n_dup == 0 )) || { echo "ERROR: ${f}: ${n_dup} duplicate sequence names" >&2; exit 2; }
  is_nt=$(awk -v x="${nt_frac}" 'BEGIN { print (x >= 0.9) ? 1 : 0 }')
  if [[ "${INPUT_TYPE}" == "protein" && "${is_nt}" == 1 ]]; then
    echo "ERROR: ${f} looks like nucleotide sequence; use --type genome, metagenome or gene" >&2; exit 2
  elif [[ "${INPUT_TYPE}" != "protein" && "${is_nt}" == 0 ]]; then
    echo "ERROR: ${f} looks like protein sequence; use --type protein" >&2; exit 2
  fi
  # Upload limit on nucleotide input, summed over all files of the job (MAX_INPUT_NT=0: no limit)
  if [[ "${INPUT_TYPE}" != "protein" ]] && (( MAX_INPUT_NT > 0 )); then
    nt_total=$(( ${nt_total:-0} + total ))
    if (( nt_total > MAX_INPUT_NT )); then
      echo "ERROR: input exceeds the limit of ${MAX_INPUT_NT} nucleotides (reached ${nt_total} at ${f})" >&2; exit 2
    fi
  fi

  mode="none"
  case "${INPUT_TYPE}" in
    genome)
      if (( total >= PRODIGAL_SINGLE_MIN_BP )); then mode="single"
      else mode="meta"; echo "${sid}: ${total} bp is too short to train Prodigal; used -p meta" >> "${WARN}"; fi ;;
    metagenome) mode="meta" ;;
    gene)       mode="six_frame" ;;
  esac
  printf "%s\t%s\t%s\t%s\t%s\t%s\n" "${sid}" "${f}" "${INPUT_TYPE}" "${n_seq}" "${total}" "${mode}" >> "${WORK}/samples.tsv"
done
echo "[$(date +%H:%M:%S)] $(( $(wc -l < "${WORK}/samples.tsv") - 1 )) sample(s), type ${INPUT_TYPE}"

# ---- 2. Gene calling --------------------------------------------------------------------
# Prodigal-style protein header -> renamed protein + genes.tsv row
#   >contig_N # start # end # strand # ID=..;partial=xy;...
rename_prodigal() {  # sample_id  faa  fna(or "")  out_prefix
  awk -v S="$1" -v PROT="$4.faa" -v GENES="$4.genes.tsv" -v CDS="$4.cds.fna" '
    FILENAME == ARGV[1] && /^>/ {
      n = split($0, h, / # /)
      gene = substr(h[1], 2); sub(/[ \t].*/, "", gene); gsub(/\|/, "_", gene)
      contig = gene; if (n >= 5) sub(/_[0-9]+$/, "", contig)
      id = S "|" contig "|" gene
      print ">" id > PROT
      if (n >= 5) {
        partial = h[5]; sub(/.*partial=/, "", partial); sub(/;.*/, "", partial)
        print id "\t" S "\t" S "|" contig "\t" h[2] "\t" h[3] "\t" (h[4] == "1" ? "+" : "-") "\t" partial > GENES
      }
      next
    }
    FILENAME == ARGV[1] { sub(/\*$/, ""); print > PROT; next }
    /^>/ { gene = substr($1, 2); gsub(/\|/, "_", gene); contig = gene; sub(/_[0-9]+$/, "", contig)
           print ">" S "|" contig "|" gene > CDS; next }
    { print > CDS }
  ' "$2" ${3:+"$3"}
  touch "$4.genes.tsv" "$4.cds.fna"
}
export -f rename_prodigal

run_prodigal() {  # sample_id  fasta  mode  out_prefix
  "${PRODIGAL}" -q -p "$3" -i "$2" -a "$4.raw.faa" -d "$4.raw.fna" -o /dev/null
  rename_prodigal "$1" "$4.raw.faa" "$4.raw.fna" "$4"
  rm -f "$4.raw.faa" "$4.raw.fna"
}
export -f run_prodigal

# Best stop-free frame of the 6 (translation table 11): a complete ORF (start codon ..
# terminal stop over the whole record) wins, else the longest. Longest alone is not enough:
# in GC-rich genes the antisense frame is often stop-free and one codon longer (30/400
# global CDS in testing). partial = 00 only for a complete ORF, as Prodigal flags it.
six_frame() {  # sample_id  fasta  out_prefix  warnings_file
  awk -v S="$1" -v PROT="$3.faa" -v GENES="$3.genes.tsv" -v CDS="$3.cds.fna" -v WARN="$4" '
    BEGIN {
      b = "TCAG"; aa = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"; k = 0
      for (i = 1; i <= 4; i++) for (j = 1; j <= 4; j++) for (l = 1; l <= 4; l++)
        code[substr(b, i, 1) substr(b, j, 1) substr(b, l, 1)] = substr(aa, ++k, 1)
      split("A C G T", f, " "); split("T G C A", t, " "); for (i in f) comp[f[i]] = t[i]
    }
    function revcomp(s,   i, r, c) { r = ""; for (i = length(s); i > 0; i--) { c = substr(s, i, 1); r = r ((c in comp) ? comp[c] : "N") }; return r }
    function translate(s,   i, p, c) { p = ""; for (i = 1; i + 2 <= length(s); i += 3) { c = substr(s, i, 3); p = p ((c in code) ? code[c] : "X") }; return p }
    function complete(nt, p) {
      return substr(nt, 1, 3) ~ /^(ATG|GTG|TTG)$/ && substr(p, length(p), 1) == "*" && 3 * length(p) >= length(seq) - 2
    }
    function flush(   strand, fr, s, nt, p, core, score, best, bp, bnt, bstr, bfr, ok, id, len) {
      if (name == "") return
      gsub(/U/, "T", seq); best = -1
      for (strand = 1; strand <= 2; strand++) {
        s = (strand == 1) ? seq : revcomp(seq)
        for (fr = 0; fr < 3; fr++) {
          nt = substr(s, fr + 1); nt = substr(nt, 1, int(length(nt) / 3) * 3)
          p = translate(nt); core = p; sub(/\*$/, "", core)
          if (index(core, "*") > 0 || length(core) == 0) continue
          score = length(core) + (complete(nt, p) ? 1e7 : 0)
          if (score > best) { best = score; bp = p; bnt = nt; bstr = strand; bfr = fr }
        }
      }
      if (best < 1) { print S ": " name ": no stop-free reading frame; skipped" >> WARN; return }
      ok = complete(bnt, bp) ? "00" : "11"
      sub(/\*$/, "", bp); id = S "|" name "|" name
      print ">" id > PROT; print bp > PROT
      print ">" id > CDS; print bnt > CDS
      len = length(seq)
      print id "\t" S "\t" S "|" name "\t" (bstr == 1 ? bfr + 1 : 1) "\t" (bstr == 1 ? len : len - bfr) "\t" (bstr == 1 ? "+" : "-") "\t" ok > GENES
    }
    /^>/ { flush(); name = substr($1, 2); seq = ""; next }
    { seq = seq $0 }
    END { flush() }' "$2"
  touch "$3.genes.tsv" "$3.cds.fna"
}

: > "${CALL_DIR}/jobs.tsv"
while IFS=$'\t' read -r sid _ _ _ total mode; do
  fa="${IN_DIR}/${sid}.fa"
  case "${mode}" in
    none)      rename_prodigal "${sid}" "${fa}" "" "${CALL_DIR}/${sid}" ;;
    six_frame) six_frame "${sid}" "${fa}" "${CALL_DIR}/${sid}" "${WARN}" ;;
    single)    printf "%s\t%s\tsingle\t%s\n" "${sid}" "${fa}" "${CALL_DIR}/${sid}" >> "${CALL_DIR}/jobs.tsv" ;;
    meta)
      # Prodigal -p meta scores each contig on its own, so chunking changes nothing but
      # the wall time; gene IDs (contig_N) do not depend on chunks. Chunk size: the
      # sample spread over the threads, at least 1 Mb, and at most 1,000 chunks per sample.
      chunk_bp=$(( total / THREADS )); (( chunk_bp < 1000000 )) && chunk_bp=1000000
      (( chunk_bp < total / 1000 )) && chunk_bp=$(( total / 1000 ))
      awk -v P="${CALL_DIR}/${sid}.chunk" -v MAX="${chunk_bp}" '
        /^>/ { if (bp >= MAX) { c++; close(P (c - 1) ".fa"); bp = 0 } ; print > (P c ".fa"); next }
        { bp += length($0); print > (P c ".fa") }' c=0 "${fa}"
      for chunk in "${CALL_DIR}/${sid}".chunk*.fa; do
        printf "%s\t%s\tmeta\t%s\n" "${sid}" "${chunk}" "${chunk%.fa}" >> "${CALL_DIR}/jobs.tsv"
      done ;;
  esac
done < <(tail -n +2 "${WORK}/samples.tsv")

if [[ -s "${CALL_DIR}/jobs.tsv" ]]; then
  echo "[$(date +%H:%M:%S)] Prodigal: $(wc -l < "${CALL_DIR}/jobs.tsv") job(s) on ${THREADS} threads"
  "${GNU_PARALLEL}" -j "${THREADS}" --colsep '\t' --halt now,fail=1 \
    run_prodigal {1} {2} {3} {4} :::: "${CALL_DIR}/jobs.tsv"
fi

# ---- 3. Merge ---------------------------------------------------------------------------
cat "${CALL_DIR}"/*.faa > "${WORK}/proteins.faa"
cat "${CALL_DIR}"/*.cds.fna > "${WORK}/cds.fna"
{ printf "gene_id\tsample_id\tcontig\tstart\tend\tstrand\tpartial\n"; cat "${CALL_DIR}"/*.genes.tsv; } > "${WORK}/genes.tsv"
if [[ "${INPUT_TYPE}" == "genome" || "${INPUT_TYPE}" == "metagenome" ]]; then
  for fa in "${IN_DIR}"/*.fa; do
    sid="$(basename "${fa}" .fa)"
    awk -v S="${sid}" '/^>/ { print ">" S "|" substr($0, 2); next } { print }' "${fa}"
  done > "${WORK}/contigs.fna"
fi
touch "${WORK}/contigs.fna"
awk -v OFS='\t' 'BEGIN { print "contig", "contig_length" }
  /^>/ { if (name != "") print name, len; name = substr($1, 2); len = 0; next }
  { len += length($0) } END { if (name != "") print name, len }' "${WORK}/contigs.fna" > "${WORK}/contig_lengths.tsv"

n_prot=$(grep -c '^>' "${WORK}/proteins.faa" || true)
(( n_prot > 0 )) || { echo "ERROR: no proteins after gene calling" >&2; exit 3; }
echo "  proteins: ${n_prot} | genes with coordinates: $(( $(wc -l < "${WORK}/genes.tsv") - 1 ))"
[[ -s "${WARN}" ]] && sed 's/^/  warning: /' "${WARN}" | head -20
echo "[$(date +%H:%M:%S)] Step 01 done"

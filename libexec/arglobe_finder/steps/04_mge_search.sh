#!/usr/bin/env bash
# Step 04 (optional, --mge): MGE marker search on every protein of the ARG-carrying
# contigs, against MobileElementFinder and the ICEberg mobility subset, with the
# search-time settings of the ARGlobe global run. The
# 70/80/50 acceptance rule and the +-5 kb window are applied in 04_mge_context.R.
# Needs gene coordinates: genome / metagenome input, or protein input with Prodigal headers.
# Usage: 04_mge_search.sh <work_dir> <threads>
# Writes <work_dir>/mge_hits_raw.tsv, arg_contig_proteins.faa
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/../config.sh"

WORK="$1"; THREADS="$2"
QUERY="${WORK}/arg_contig_proteins.faa"

# Proteins of every gene on a contig that carries an ARG
awk -F'\t' '
  FILENAME == ARGV[1] { if (FNR == 1) { for (i = 1; i <= NF; i++) col[$i] = i; next }
                        if ($col["arg_scaffold"] != "NA") want[$col["arg_scaffold"]] = 1; next }
  FILENAME == ARGV[2] { if (FNR > 1 && ($3 in want)) keep_gene[$1] = 1; next }
  /^>/ { keep = (substr($1, 2) in keep_gene) }
  keep' "${WORK}/query_args.tsv" "${WORK}/genes.tsv" "${WORK}/proteins.faa" > "${QUERY}"

n_query=$(grep -c '^>' "${QUERY}" || true)
printf "qseqid\tsseqid\tpident\taln_length\tqlen\tslen\tqcovhsp\tscovhsp\tevalue\tbitscore\tsource_db\n" > "${WORK}/mge_hits_raw.tsv"
if (( n_query == 0 )); then echo "  no ARG on a contig with coordinates; MGE search skipped"; exit 0; fi

search() {
  local label="$1" db="$2"
  echo "[$(date +%H:%M:%S)] MGE markers: ${label} (${n_query} proteins on ARG contigs)"
  "${DIAMOND}" blastp --query "${QUERY}" --db "${db}" --out "${WORK}/mge_${label}.tsv" \
    --outfmt 6 qseqid sseqid pident length qlen slen qcovhsp scovhsp evalue bitscore \
    --threads "${THREADS}" --id "${MGE_SEARCH_ID}" --query-cover "${MGE_SEARCH_QCOV}" \
    --sensitive --algo 1 --evalue "${MGE_SEARCH_EVALUE}" --max-target-seqs 1 --tmpdir "${WORK}/tmp" \
    2> "${WORK}/logs/04_${label}.log"
  awk -v OFS='\t' -v DB="$3" '{ print $0, DB }' "${WORK}/mge_${label}.tsv" >> "${WORK}/mge_hits_raw.tsv"
}
search mefinder "${REF_DIR}/db/mefinder" MobileElementFinder
search iceberg  "${REF_DIR}/db/iceberg"  ICEberg
echo "  $(( $(wc -l < "${WORK}/mge_hits_raw.tsv") - 1 )) raw MGE hits"

#!/usr/bin/env bash
# Step 02: DIAMOND every query protein against the FULL nr100 AMR database (9,049
# proteins, excluded families included), as in the ARGlobe global run.
# Excluded families are named later (step 03), so a protein whose best hit is, e.g., an
# efflux pump cannot fall through to a weaker hit on a kept family.
# --max-target-seqs 1 is fixed: each protein keeps its single best reference.
# User options (config.sh): DIAMOND_SENSITIVITY, DIAMOND_EVALUE; the search identity and
# coverage are the catalog's 50 %, lowered when the user asks for lower thresholds.
# Usage: 02_amr_search.sh <work_dir> <threads>
# Writes <work_dir>/amr_hits_raw.tsv
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/../config.sh"

WORK="$1"; THREADS="$2"
mkdir -p "${WORK}/tmp"

# DIAMOND's "default" mode has no flag of its own
MODE=()
[[ "${DIAMOND_SENSITIVITY}" != "default" ]] && MODE=("--${DIAMOND_SENSITIVITY}")

echo "[$(date +%H:%M:%S)] DIAMOND vs nr100 ($(grep -c '^>' "${WORK}/proteins.faa") proteins;" \
     "${DIAMOND_SENSITIVITY}, --id ${AMR_SEARCH_ID}, coverage ${AMR_SEARCH_COV}, e-value ${DIAMOND_EVALUE})"
"${DIAMOND}" blastp \
  --query           "${WORK}/proteins.faa" \
  --db              "${REF_DIR}/db/nr100_amr" \
  --out             "${WORK}/amr_hits.part" \
  --outfmt          6 qseqid sseqid pident length qlen slen evalue bitscore \
  --threads         "${THREADS}" \
  --id              "${AMR_SEARCH_ID}" \
  --query-cover     "${AMR_SEARCH_COV}" \
  --subject-cover   "${AMR_SEARCH_COV}" \
  --evalue          "${DIAMOND_EVALUE}" \
  "${MODE[@]}" \
  --max-target-seqs 1 \
  --tmpdir          "${WORK}/tmp" \
  2> "${WORK}/logs/02_diamond.log"
{
  printf "qseqid\tsseqid\tpident\taln_length\tqlen\tslen\tevalue\tbitscore\n"
  cat "${WORK}/amr_hits.part"
} > "${WORK}/amr_hits_raw.tsv"
rm -f "${WORK}/amr_hits.part"
echo "  $(( $(wc -l < "${WORK}/amr_hits_raw.tsv") - 1 )) raw hits"

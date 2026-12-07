#!/usr/bin/env bash
# Run arglobe_finder on the 7 example inputs and compare each result with examples/expected/.
#
#   bash examples/run_examples.sh DB_DIR [OUT_DIR] [THREADS]
#
# DB_DIR   the reference database (arglobe_finder download-db)
#          The protein example also runs --tree, with the ARGFAM database shipped in argfam_db/
# OUT_DIR  where to write the 7 result folders (default: ./arglobe_examples; must not exist)
# THREADS  threads per run (default 4)
#
# The expected results were made with database release 2026-12-07; another release can
# change the global placement columns, so a difference is not always an error.
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
TOOL="${HERE}/../bin/arglobe_finder"
command -v arglobe_finder > /dev/null && [[ ! -x "${TOOL}" ]] && TOOL=arglobe_finder
DB="${1:?usage: run_examples.sh DB_DIR [OUT_DIR] [THREADS]}"
OUT="${2:-./arglobe_examples}"
THREADS="${3:-4}"

[[ -e "${OUT}" ]] && { echo "ERROR: ${OUT} exists; give a new folder" >&2; exit 2; }
mkdir -p "${OUT}"

# result folder                  type        option input file                         what it is
EXAMPLES="
1_clinical_isolate_Cjejuni       genome      --mge  Cjejuni_81-176.fna                 Campylobacter jejuni 81-176 (NC_008787.1, NC_008770.1, NC_008790.1)
2_clinical_plasmids_Kpneumoniae  genome      --mge  Kpneumoniae_HS11286_plasmids.fna   Klebsiella pneumoniae HS11286 plasmids (GCF_000240185.1)
3_env_isolate_Ccoli              genome      --mge  Ccoli_GCA_039518275.1.fna          Campylobacter coli (GCA_039518275.1)
4_MAG_Streptococcus              genome      --mge  MAG_MGYG000001289.fna              Streptococcus MAG (MGnify MGYG000001289)
5_sewage_metagenome              metagenome  --mge  sewage_CAN_longest_scaffolds.fna   longest scaffolds of a sewage metagenome
6_proteins                       protein     --tree selected_proteins.faa              6 resistance proteins + 4 housekeeping controls
7_genes_pOXA48                   gene        -      pOXA-48_JN626286_cds.fna           all CDS of plasmid pOXA-48 (JN626286)
"

printf "%-34s %6s %8s %8s  %s\n" "example" "time" "curated" "excluded" "same as examples/expected"
fail=0
while read -r name type mge file _; do
  [[ -z "${name}" ]] && continue
  opts=(search -t "${type}" -i "${HERE}/${file}" -d "${DB}" -j "${THREADS}" -o "${OUT}/${name}")
  [[ "${mge}" != "-" ]] && opts+=("${mge}")
  t0=$(date +%s)
  if ! "${TOOL}" "${opts[@]}" > "${OUT}/${name}.log" 2>&1; then
    printf "%-34s FAILED, see %s\n" "${name}" "${OUT}/${name}.log"; fail=1; continue
  fi
  n_cur=$(( $(wc -l < "${OUT}/${name}/arg_hits.tsv") - 1 ))
  n_exc=$(( $(wc -l < "${OUT}/${name}/excluded_hits.tsv") - 1 ))
  same=yes
  for f in arg_hits.tsv excluded_hits.tsv; do
    cmp -s "${OUT}/${name}/${f}" "${HERE}/expected/${name}/${f}" || same="NO (${f} differs)"
  done
  # --tree: every column but placement_lwr (11), a float that can differ in the last digits
  if [[ -s "${HERE}/expected/${name}/arg_argfam90.tsv" ]]; then
    cmp -s <(cut -f1-10,12- "${OUT}/${name}/arg_argfam90.tsv") <(cut -f1-10,12- "${HERE}/expected/${name}/arg_argfam90.tsv") \
      || same="NO (arg_argfam90.tsv differs)"
  fi
  [[ "${same}" == yes ]] || fail=1
  printf "%-34s %5ss %8s %8s  %s\n" "${name}" "$(( $(date +%s) - t0 ))" "${n_cur}" "${n_exc}" "${same}"
done <<< "${EXAMPLES}"

echo "results: ${OUT}/<example>/   logs: ${OUT}/<example>.log"
exit "${fail}"

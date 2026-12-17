#!/usr/bin/env bash
# arglobe_finder search: search genomes, MAGs, metagenomes, genes or proteins for ARGs with the
# rules of the ARGlobe catalog, and place every hit among the 126,938 global ARGs.
# Run `arglobe_finder search --help` for usage. Research use; results are predictions.
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/config.sh"
BIN="${QUERY_HOME}/steps"
VERSION="$(cat "${QUERY_HOME}/VERSION")"
PROG="${ARGLOBE_PROG:-arglobe_finder} search"

usage() {
  cat <<EOF
arglobe_finder ${VERSION}

Usage: ${PROG} -t TYPE -i FASTA [-i FASTA ...] -d DB_DIR -o OUT_DIR [options]

Every FASTA file (.gz OK) is one sample.

  -t, --type TYPE     protein     protein sequences (Prodigal headers keep contig/coordinates)
                      genome      isolate genome or MAG, nucleotide (Prodigal -p single)
                      metagenome  metagenome assembly, nucleotide (Prodigal -p meta)
                      gene        nucleotide gene sequences, one gene per record
  -i, --input FASTA   input file; repeat for more samples (positional files also work)
  -d, --db DIR        reference database (arglobe_finder download-db); default \$ARGLOBE_DB
  -o, --out DIR       output directory (must not exist, or be empty)
  -j, --threads N     threads (default 8)
      --mge           MGE markers within 5 kb of each ARG + gene neighbourhood
                      (genome / metagenome, or protein with Prodigal headers)
      --tree          put every curated ARG in its ARGFAM90 family and build a family tree
                      with the ARG placed on it (EPA-ng)
      --argfam DIR    ARGFAM database folder (SEQUENCES.tsv, trees/, families/);
                      default \$ARGFAM_DB, else argfam_db/ shipped with the tool
      --keep-work     keep intermediate files in OUT_DIR/work
  -h, --help

Thresholds for a curated ARG (defaults = the ARGlobe catalog definition):
      --min-identity PCT       identity to the reference, at least PCT (default ${CATALOG_MIN_PID})
      --min-coverage PCT       sets both coverages below (default ${CATALOG_MIN_COV})
      --min-query-cover PCT    the alignment must cover MORE than PCT of the query protein
      --min-subject-cover PCT  ... and MORE than PCT of the reference protein
DIAMOND:
      --sensitivity MODE       fast, default, mid-sensitive, sensitive, more-sensitive,
                               very-sensitive or ultra-sensitive (default ${CATALOG_SENSITIVITY})
      --evalue X               maximum e-value (default 0.001)
  The search always uses the full nr100 reference set and keeps each protein's single best
  hit. Hits that miss the thresholds are reported in excluded_hits.tsv, not dropped.
  meets_catalog_definition says whether a hit would be an ARGlobe ARG under the defaults.

Outputs (OUT_DIR): arg_hits.tsv (curated ARGs), excluded_hits.tsv, arg_global_distribution.tsv,
arg_global_members.tsv, arg_class_summary.tsv, sample_summary.tsv, summary.json,
arg_neighbourhood.tsv + arg_mge_markers.tsv (--mge),
arg_argfam90.tsv + trees/ (--tree), logs/
EOF
}

TYPE=""; OUT=""; THREADS=8; MGE=0; TREE=0; KEEP=0; FILES=()
while (( $# )); do
  case "$1" in
    -t|--type)    TYPE="$2"; shift 2 ;;
    -i|--input)   FILES+=("$2"); shift 2 ;;
    -d|--db)      REF_DIR="$2"; shift 2 ;;
    -o|--out)     OUT="$2"; shift 2 ;;
    -j|--threads) THREADS="$2"; shift 2 ;;
    --mge)        MGE=1; shift ;;
    --tree)       TREE=1; shift ;;
    --argfam)     ARGFAM_DIR="$2"; shift 2 ;;
    --keep-work)  KEEP=1; shift ;;
    --min-identity)      AMR_MIN_PID="$2"; shift 2 ;;
    --min-coverage)      AMR_MIN_QCOV="$2"; AMR_MIN_SCOV="$2"; shift 2 ;;
    --min-query-cover)   AMR_MIN_QCOV="$2"; shift 2 ;;
    --min-subject-cover) AMR_MIN_SCOV="$2"; shift 2 ;;
    --sensitivity)       DIAMOND_SENSITIVITY="$2"; shift 2 ;;
    --evalue)            DIAMOND_EVALUE="$2"; shift 2 ;;
    -h|--help)    usage; exit 0 ;;
    -*)           echo "unknown option: $1" >&2; usage >&2; exit 2 ;;
    *)            FILES+=("$1"); shift ;;
  esac
done

[[ "${TYPE}" =~ ^(protein|genome|metagenome|gene)$ ]] || { echo "ERROR: --type must be protein, genome, metagenome or gene" >&2; exit 2; }
[[ -n "${OUT}" ]] || { echo "ERROR: --out is required" >&2; exit 2; }
(( ${#FILES[@]} > 0 )) || { echo "ERROR: no input FASTA given (-i FASTA)" >&2; exit 2; }
for f in "${FILES[@]}"; do [[ -s "${f}" ]] || { echo "ERROR: input ${f} does not exist or is empty" >&2; exit 2; }; done
# The reference: -d, else $ARGLOBE_DB. Every step reads REF_DIR from the
# environment (config.sh keeps an exported value), so the steps follow -d too.
[[ -n "${REF_DIR}" ]] || { echo "ERROR: no reference database: give -d DIR (or set ARGLOBE_DB); the database is available from the authors on request" >&2; exit 2; }
[[ -d "${REF_DIR}" ]] || { echo "ERROR: database directory ${REF_DIR} not found" >&2; exit 2; }
REF_DIR="$(readlink -f "${REF_DIR}")"
export REF_DIR
[[ "${THREADS}" =~ ^[1-9][0-9]*$ ]] || { echo "ERROR: --threads must be a positive integer" >&2; exit 2; }
if [[ -d "${OUT}" && -n "$(ls -A "${OUT}")" ]]; then echo "ERROR: ${OUT} exists and is not empty" >&2; exit 2; fi
if (( TREE )); then
  [[ -s "${ARGFAM_DIR}/SEQUENCES.tsv" ]] || { echo "ERROR: --tree needs the ARGFAM database: give --argfam DIR (arglobe_finder make-argfam-db) or set ARGFAM_DB" >&2; exit 2; }
  ARGFAM_DIR="$(readlink -f "${ARGFAM_DIR}")"
  for tool in "${MAFFT}" "${FASTTREE}" "${EPA_NG}" "${GAPPA}"; do
    command -v "${tool}" > /dev/null || { echo "ERROR: --tree needs ${tool} (conda install -c bioconda mafft fasttree epa-ng gappa)" >&2; exit 2; }
  done
fi
if (( MGE )) && [[ "${TYPE}" == "gene" ]]; then echo "ERROR: --mge needs contigs; not available for --type gene" >&2; exit 2; fi
is_pct() { [[ "$1" =~ ^[0-9]+([.][0-9]+)?$ ]] && awk -v x="$1" -v hi="$2" 'BEGIN { exit !(x >= 0 && x <= hi) }'; }
is_pct "${AMR_MIN_PID}" 100  || { echo "ERROR: --min-identity must be a number from 0 to 100" >&2; exit 2; }
is_pct "${AMR_MIN_QCOV}" 99.99 || { echo "ERROR: --min-coverage / --min-query-cover must be a number from 0 to 99.99 (coverage must be MORE than it)" >&2; exit 2; }
is_pct "${AMR_MIN_SCOV}" 99.99 || { echo "ERROR: --min-coverage / --min-subject-cover must be a number from 0 to 99.99 (coverage must be MORE than it)" >&2; exit 2; }
[[ "${DIAMOND_SENSITIVITY}" =~ ^(fast|default|mid-sensitive|sensitive|more-sensitive|very-sensitive|ultra-sensitive)$ ]] || \
  { echo "ERROR: --sensitivity must be fast, default, mid-sensitive, sensitive, more-sensitive, very-sensitive or ultra-sensitive" >&2; exit 2; }
[[ "${DIAMOND_EVALUE}" =~ ^[0-9]*[.]?[0-9]+([eE][-+]?[0-9]+)?$ ]] && awk -v x="${DIAMOND_EVALUE}" 'BEGIN { exit !(x > 0) }' || \
  { echo "ERROR: --evalue must be a positive number, e.g. 1e-5" >&2; exit 2; }
# Re-read the config with the user's values: it derives the DIAMOND search cut-offs from them
export AMR_MIN_PID AMR_MIN_QCOV AMR_MIN_SCOV DIAMOND_SENSITIVITY DIAMOND_EVALUE
source "${QUERY_HOME}/config.sh"
CATALOG_SETTINGS=$(awk -v p="${AMR_MIN_PID}" -v q="${AMR_MIN_QCOV}" -v s="${AMR_MIN_SCOV}" -v e="${DIAMOND_EVALUE}" \
  -v cp="${CATALOG_MIN_PID}" -v cc="${CATALOG_MIN_COV}" -v m="${DIAMOND_SENSITIVITY}" -v cm="${CATALOG_SENSITIVITY}" \
  'BEGIN { print (p == cp && q == cc && s == cc && e == 0.001 && m == cm) ? "true" : "false" }')

for tool in "${DIAMOND}" "${MMSEQS}" "${PRODIGAL}" "${PYTHON}" "${GNU_PARALLEL}"; do
  command -v "${tool}" > /dev/null || { echo "ERROR: ${tool} not found (conda activate arglobe_finder)" >&2; exit 2; }
done
[[ "$("${DIAMOND}" version)" == *"${EXPECTED_DIAMOND}"* ]] || \
  { echo "ERROR: DIAMOND ${EXPECTED_DIAMOND} required (global run version)" >&2; exit 2; }
for f in ${DB_REQUIRED_FILES}; do
  [[ -s "${REF_DIR}/${f}" ]] || { echo "ERROR: ${REF_DIR} is not an arglobe_finder database (missing ${f}); give it with -d; the database is available from the authors on request" >&2; exit 2; }
done

mkdir -p "${OUT}"
OUT="$(cd "${OUT}" && pwd)"
WORK="${OUT}/work"
mkdir -p "${WORK}/logs" "${WORK}/tmp"
ln -sfn work/logs "${OUT}/logs"
FILES_ABS=()
for f in "${FILES[@]}"; do FILES_ABS+=("$(readlink -f "${f}")"); done

START=$(date +%s)
# --tree: the tree tools and the ARGFAM release go into summary.json
TREE_TOOLS=""; TREE_INFO='"tree": false'
# the ARGFAM release goes into summary.json whenever it is used: --tree, or the ARGFAM family of the
# matched global ARGs (GLOBAL_ARGS.tsv, read by step 06 on every run)
if [[ -s "${ARGFAM_DIR}/GLOBAL_ARGS.tsv" ]]; then
  TREE_INFO="\"tree\": false, \"argfam\": {\"release\": \"$(head -1 "${ARGFAM_DIR}/RELEASE" 2>/dev/null)\", \"dir\": \"$(readlink -f "${ARGFAM_DIR}")\"}"
fi
if (( TREE )); then
  TREE_TOOLS=",
           \"mafft\": \"$("${MAFFT}" --version 2>&1 | awk '{print $1; exit}')\",
           \"fasttree\": \"$("${FASTTREE}" -expert 2>&1 | grep -o 'FastTree [0-9.]*' | head -1 | awk '{print $2}')\",
           \"epa-ng\": \"$("${EPA_NG}" --version 2>&1 | grep -o 'v[0-9.]*' | head -1)\",
           \"gappa\": \"$("${GAPPA}" --version 2>&1 | grep -o 'v[0-9.]*' | head -1)\""
  TREE_INFO="\"tree\": true, \"argfam\": {\"release\": \"$(head -1 "${ARGFAM_DIR}/RELEASE" 2>/dev/null)\", \"dir\": \"${ARGFAM_DIR}\"}"
fi
num() { awk -v x="$1" 'BEGIN { print x + 0 }'; }   # 070 -> 70, valid JSON
cat > "${WORK}/run_info.json" <<EOF
{"tool": "arglobe_finder", "version": "${VERSION}", "started": "$(date -Iseconds)",
 "input_type": "${TYPE}", "mge": $( (( MGE )) && echo true || echo false ), ${TREE_INFO}, "threads": ${THREADS},
 "tools": {"diamond": "$("${DIAMOND}" version | awk '{print $3}')",
           "prodigal": "$("${PRODIGAL}" -v 2>&1 | grep -o 'V[0-9.]*' | head -1)",
           "mmseqs": "$("${MMSEQS}" version)"${TREE_TOOLS}},
 "catalog_settings": ${CATALOG_SETTINGS},
 "thresholds": {"min_identity": $(num "${AMR_MIN_PID}"), "min_query_cover": $(num "${AMR_MIN_QCOV}"), "min_subject_cover": $(num "${AMR_MIN_SCOV}"),
                "diamond_sensitivity": "${DIAMOND_SENSITIVITY}", "diamond_evalue": "${DIAMOND_EVALUE}"},
 "rules": {"amr_search": "DIAMOND blastp, ${DIAMOND_SENSITIVITY} mode, --id ${AMR_SEARCH_ID} --query-cover ${AMR_SEARCH_COV} --subject-cover ${AMR_SEARCH_COV} --evalue ${DIAMOND_EVALUE} --max-target-seqs 1 vs the full nr100",
           "curated": "identity >= ${AMR_MIN_PID}, query coverage > ${AMR_MIN_QCOV}, reference coverage > ${AMR_MIN_SCOV}, identity-gated resistance mechanism",
           "catalog_definition": "identity >= ${CATALOG_MIN_PID}, query and reference coverage > ${CATALOG_MIN_COV} (DIAMOND --sensitive, e-value 0.001)",
           "mge_marker": "identity >= ${MGE_MIN_PIDENT}, qcov >= ${MGE_MIN_QCOV}, scov >= ${MGE_MIN_SCOV}, within ${MGE_DISTANCE_WINDOW_BP} bp",
           "placement": "L100/L99 nt and P100 aa, >= ${PLACE_COV}% coverage of both sequences"}}
EOF

step() { local name="$1"; shift; echo "== ${name}"; "$@" 2>&1 | tee -a "${WORK}/logs/run.log" | sed 's/^/   /'; }

step "01 prepare input"     "${BIN}/01_prepare_input.sh" "${TYPE}" "${WORK}" "${THREADS}" "${FILES_ABS[@]}"
step "02 AMR search"        "${BIN}/02_amr_search.sh" "${WORK}" "${THREADS}"
if [[ "${CATALOG_SETTINGS}" == false ]]; then
  echo "Settings differ from the ARGlobe catalog definition: 'curated' follows your thresholds;" \
       "meets_catalog_definition shows which hits are ARGlobe ARGs." | tee -a "${WORK}/prepare_warnings.txt"
fi
step "03 annotate"          "${BIN}/03_annotate.sh" "${WORK}"
if (( MGE )); then
  if (( $(wc -l < "${WORK}/genes.tsv") > 1 )); then
    step "04 MGE markers"     "${BIN}/04_mge_search.sh" "${WORK}" "${THREADS}"
    step "04 MGE context"     "${BIN}/04_mge_context.sh" "${WORK}"
  else
    echo "   protein input without Prodigal headers: no coordinates, MGE step skipped" | tee -a "${WORK}/prepare_warnings.txt"
  fi
fi
step "05 global placement"  "${BIN}/05_place.sh" "${WORK}" "${THREADS}"
step "06 report"            "${PYTHON}" "${BIN}/06_report.py" "${WORK}" "${OUT}" "${WORK}/run_info.json"
if (( TREE )); then
  step "07 ARGFAM90 trees"  "${PYTHON}" "${BIN}/07_tree.py" "${WORK}" "${OUT}" "${THREADS}" "${ARGFAM_DIR}"
fi

if (( ! KEEP )); then
  find "${WORK}" -mindepth 1 -maxdepth 1 ! -name logs -exec rm -rf {} +
fi
echo "== done in $(( $(date +%s) - START )) s -> ${OUT}"

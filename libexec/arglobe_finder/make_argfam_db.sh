#!/usr/bin/env bash
# arglobe_finder make-argfam-db: copy from the full ARGFAM database folder only the files that
# `search --tree` reads, into a small folder (~70 MB instead of ~0.6 GB):
#   SEQUENCES.tsv                         every ARGFAM protein, its ARGFAM90 / ARGFAM80
#   trees/<ARGFAM90>.nwk                  the ARGFAM90 trees (pruned from the ARGFAM80 IQ-TREE trees)
#   families/<ARGFAM80>/aln.trim.faa      the alignment IQ-TREE was run on
#   families/<ARGFAM80>/iq.iqtree         the IQ-TREE report (model LG+G4 and its gamma shape)
#   GLOBAL_ARGS.tsv  (with -g)            every global ARGlobe ARG -> its ARGFAM90 / ARGFAM80, by
#                                         identical sequence: the family of each matched variant in
#                                         arg_hits.tsv (global_argfam90 / global_argfam80)
# Usage: make-argfam-db -i ARGFAM_DATABASE_DIR -o OUT_DIR [-g GLOBAL_ARG_PROTEINS.faa]
#   -g: one protein per global ARG, header = its ARGlobe accession (ARGL...)
set -euo pipefail
PROG="${ARGLOBE_PROG:-arglobe_finder} make-argfam-db"
usage() { echo "Usage: ${PROG} -i ARGFAM_DATABASE_DIR -o OUT_DIR [-g GLOBAL_ARG_PROTEINS.faa]"; }
SRC=""; OUT=""; GLOBAL_FAA=""
while (( $# )); do
  case "$1" in
    -i|--in)  SRC="$2"; shift 2 ;;
    -o|--out) OUT="$2"; shift 2 ;;
    -g|--global-args) GLOBAL_FAA="$2"; shift 2 ;;
    -h|--help) usage; exit 0 ;;
    *) usage >&2; exit 2 ;;
  esac
done
[[ -n "${SRC}" && -n "${OUT}" ]] || { usage >&2; exit 2; }
for f in SEQUENCES.tsv trees families; do
  [[ -e "${SRC}/${f}" ]] || { echo "ERROR: ${SRC}/${f} not found: give the ARGFAM database folder" >&2; exit 2; }
done
if [[ -d "${OUT}" && -n "$(ls -A "${OUT}")" ]]; then echo "ERROR: ${OUT} exists and is not empty" >&2; exit 2; fi

mkdir -p "${OUT}/trees" "${OUT}/families"
cp "${SRC}/SEQUENCES.tsv" "${OUT}/"
cp "${SRC}"/trees/ARGFAM90_*.nwk "${OUT}/trees/"
n=0
for d in "${SRC}"/families/ARGFAM80_*/; do
  f80="$(basename "${d}")"
  [[ -s "${d}/aln.trim.faa" && -s "${d}/iq.iqtree" ]] || { echo "WARNING: ${f80} lacks aln.trim.faa or iq.iqtree, skipped" >&2; continue; }
  mkdir -p "${OUT}/families/${f80}"
  cp "${d}/aln.trim.faa" "${d}/iq.iqtree" "${OUT}/families/${f80}/"
  n=$(( n + 1 ))
done
release="$(awk -F'\t' 'NR == 2 { print $1; exit }' "${OUT}/SEQUENCES.tsv")"
echo "${release}" > "${OUT}/RELEASE"
if [[ -n "${GLOBAL_FAA}" ]]; then
  "${PYTHON:-python3}" "$(dirname "${BASH_SOURCE[0]}")/argfam_global_map.py" "${GLOBAL_FAA}" \
    "${OUT}/SEQUENCES.tsv" "${OUT}/GLOBAL_ARGS.tsv"
fi
echo "ARGFAM database for --tree: release ${release}, $(ls "${OUT}/trees" | wc -l) ARGFAM90 trees, ${n} ARGFAM80 alignments -> ${OUT}"

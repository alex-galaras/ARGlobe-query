#!/usr/bin/env bash
# arglobe_finder download-db: download and unpack the ARGlobe reference database.
# Run `arglobe_finder download-db --help` for usage.
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/config.sh"
PROG="${ARGLOBE_PROG:-arglobe_finder} download-db"

usage() {
  cat <<EOF
arglobe_finder $(cat "${QUERY_HOME}/VERSION")

Usage: ${PROG} -o DB_DIR [options]

Checks and unpacks the ARGlobe reference database (release ${DB_RELEASE}, ~1.1 GB unpacked)
into DB_DIR. Then search with: arglobe_finder search -d DB_DIR ...

The database is not public yet: it is available from the authors on request. Unpack the
archive you received with --archive.

  -o, --out DIR       database directory (must not exist, or be empty)
      --url URL       download from URL instead of the default release:
                      ${DB_URL}
      --md5 MD5       expected MD5 of the archive (the default release is always checked)
      --archive FILE  unpack an archive you already downloaded instead of downloading
      --keep-archive  keep the downloaded .tar.gz in DB_DIR
  -h, --help

Needs curl or wget (download), tar, gzip and md5sum.
EOF
}

OUT=""; URL="${DB_URL}"; MD5="${DB_MD5}"; ARCHIVE=""; KEEP=0; URL_SET=0; MD5_SET=0
while (( $# )); do
  case "$1" in
    -o|--out)      OUT="$2"; shift 2 ;;
    --url)         URL="$2"; URL_SET=1; shift 2 ;;
    --md5)         MD5="$2"; MD5_SET=1; shift 2 ;;
    --archive)     ARCHIVE="$2"; URL_SET=1; shift 2 ;;
    --keep-archive) KEEP=1; shift ;;
    -h|--help)     usage; exit 0 ;;
    *)             echo "unknown option: $1" >&2; usage >&2; exit 2 ;;
  esac
done

[[ -n "${OUT}" ]] || { echo "ERROR: -o DB_DIR is required" >&2; exit 2; }
# the built-in MD5 belongs to the default release only
(( URL_SET && ! MD5_SET )) && MD5=""
if [[ -d "${OUT}" && -n "$(ls -A "${OUT}")" ]]; then echo "ERROR: ${OUT} exists and is not empty" >&2; exit 2; fi
mkdir -p "${OUT}"
OUT="$(cd "${OUT}" && pwd)"
log() { echo "[$(date +%H:%M:%S)] $*"; }

if [[ -n "${ARCHIVE}" ]]; then
  [[ -s "${ARCHIVE}" ]] || { echo "ERROR: archive ${ARCHIVE} not found" >&2; exit 2; }
  ARCHIVE="$(readlink -f "${ARCHIVE}")"
else
  [[ "${URL}" != *ARGLOBE_WEBSITE* ]] || \
    { echo "ERROR: the ARGlobe database is not public yet; it is available from the authors on request." >&2
      echo "       Unpack the archive you received with: ${PROG} -o DB_DIR --archive arglobe_finder_db_${DB_RELEASE}.tar.gz" >&2; exit 2; }
  ARCHIVE="${OUT}/$(basename "${URL%%\?*}")"
  log "downloading ${URL}"
  # both resume an interrupted download when run again on the same DB_DIR
  if command -v curl > /dev/null; then
    curl -fL --retry 5 --retry-delay 10 -C - -o "${ARCHIVE}" "${URL}"
  elif command -v wget > /dev/null; then
    wget -c --tries=5 -O "${ARCHIVE}" "${URL}"
  else
    echo "ERROR: curl or wget is needed to download" >&2; exit 2
  fi
fi

if [[ -n "${MD5}" ]]; then
  log "checking archive MD5"
  got=$(md5sum "${ARCHIVE}" | cut -d' ' -f1)
  [[ "${got}" == "${MD5}" ]] || { echo "ERROR: MD5 mismatch: expected ${MD5}, got ${got}" >&2; exit 1; }
fi

log "unpacking into ${OUT}"
tar -xzf "${ARCHIVE}" -C "${OUT}"
if [[ -s "${OUT}/MD5SUMS" ]]; then
  log "checking file checksums"
  ( cd "${OUT}" && md5sum --quiet -c MD5SUMS ) || { echo "ERROR: database files do not match MD5SUMS" >&2; exit 1; }
fi
for f in ${DB_REQUIRED_FILES}; do
  [[ -s "${OUT}/${f}" ]] || { echo "ERROR: unpacked database is missing ${f}" >&2; exit 1; }
done
if (( ! KEEP )) && [[ "${ARCHIVE}" == "${OUT}/"* ]]; then rm -f "${ARCHIVE}"; fi

log "database ready: ${OUT}"
sed 's/^/  /' "${OUT}/RELEASE" 2>/dev/null || true
echo "Search with: arglobe_finder search -d ${OUT} -t genome -i genome.fna -o results"

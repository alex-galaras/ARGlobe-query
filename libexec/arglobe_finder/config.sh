#!/usr/bin/env bash
# arglobe_finder configuration. Sourced by search.sh, download_db.sh and every step.
# SITE values can be overridden from the environment; leave the FROZEN block alone.

QUERY_HOME="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

# ---------------------------------------------------------------- SITE ----------
DIAMOND="${DIAMOND:-diamond}"
MMSEQS="${MMSEQS:-mmseqs}"
PRODIGAL="${PRODIGAL:-prodigal}"
# The active conda environment's Python first: another python3 earlier on PATH may lack pandas
_conda_py="${CONDA_PREFIX:+${CONDA_PREFIX}/bin/python3}"
[[ -n "${_conda_py}" && -x "${_conda_py}" ]] || _conda_py=python3
PYTHON="${PYTHON:-${_conda_py}}"
GNU_PARALLEL="${GNU_PARALLEL:-parallel}"   # not $PARALLEL: GNU parallel reads that as options
# --tree only. The active conda environment's copy first, as for Python: another FastTree or
# mafft earlier on PATH (e.g. ~/.local/bin) could be a different version.
_conda_tool() { local t="${CONDA_PREFIX:+${CONDA_PREFIX}/bin/$1}"; [[ -n "${t}" && -x "${t}" ]] && echo "${t}" || echo "$1"; }
MAFFT="${MAFFT:-$(_conda_tool mafft)}"
FASTTREE="${FASTTREE:-$(_conda_tool FastTree)}"
EPA_NG="${EPA_NG:-$(_conda_tool epa-ng)}"
GAPPA="${GAPPA:-$(_conda_tool gappa)}"
# ARGFAM family database: `--argfam DIR`, else $ARGFAM_DB, else argfam_db/ shipped with the tool. --tree only.
ARGFAM_DIR="${ARGFAM_DIR:-${ARGFAM_DB:-$(cd "${QUERY_HOME}/../.." && pwd)/argfam_db}}"
# Reference database: `-d DIR`, else $ARGLOBE_DB (the Docker image sets /db).
REF_DIR="${REF_DIR:-${ARGLOBE_DB:-}}"
# Reference release that `arglobe_finder download-db` fetches by default, from the ARGlobe
# website (as CAnDi does from candi-db.org). DB_URL can point anywhere else, e.g. a mirror.
DB_RELEASE="${DB_RELEASE:-2026-12-07}"
DB_SITE="${DB_SITE:-https://ARGLOBE_WEBSITE}"
DB_URL="${DB_URL:-${DB_SITE}/datasets/arglobe_finder_db_${DB_RELEASE}.tar.gz}"
DB_MD5="${DB_MD5:-de91ba7a4ad3ba15b8a8b8d33bc11a5e}"   # MD5 of the default release archive
# Files every database must have (checked by search and download-db)
DB_REQUIRED_FILES="amr/nr100_reference_names.tsv amr/accession_to_nr90_representative.tsv amr/nr90_mechanisms.tsv
  amr/drug_class_reference.tsv amr/gene_family_context_requirements.tsv mge/iceberg_mobility_filtered_v2.fas
  global/global_args.tsv.gz global/global_datasets.tsv.gz global/clusters_P100.tsv.gz global/clusters_L100.tsv.gz
  global/clusters_L99.tsv.gz db/nr100_amr.dmnd db/mefinder.dmnd db/iceberg.dmnd db/global_P100.dmnd
  db/global_L100.idx db/global_L99.idx PROVENANCE.txt"
# Optional limit on total nucleotides per job (all files together), e.g. for a web service;
# 0 = no limit (default). Protein input is never limited.
MAX_INPUT_NT="${MAX_INPUT_NT:-0}"

# ---------------------------------------------------------------- CATALOG -------
# The ARGlobe catalog definition (the rules that built the ARGlobe global ARGs).
# These are the DEFAULTS of the user options below, and the fixed yardstick for the
# `meets_catalog_definition` column, which says whether a hit would be an ARGlobe ARG.
CATALOG_MIN_PID=70           # identity >= 70 on every identity-gated mechanism
CATALOG_MIN_COV=90           # query AND subject coverage > 90
CATALOG_SEARCH_ID=50         # DIAMOND --id / --query-cover / --subject-cover of the global run
CATALOG_SENSITIVITY=sensitive

# ---------------------------------------------------------------- USER OPTIONS ---
# Set by search.sh from its command-line options; these are the defaults.
AMR_MIN_PID="${AMR_MIN_PID:-${CATALOG_MIN_PID}}"      # curated: identity >= this
AMR_MIN_QCOV="${AMR_MIN_QCOV:-${CATALOG_MIN_COV}}"    # curated: query coverage > this
AMR_MIN_SCOV="${AMR_MIN_SCOV:-${CATALOG_MIN_COV}}"    # curated: reference coverage > this
DIAMOND_SENSITIVITY="${DIAMOND_SENSITIVITY:-${CATALOG_SENSITIVITY}}"
DIAMOND_EVALUE="${DIAMOND_EVALUE:-0.001}"             # DIAMOND's own default
# The search keeps every hit the classification could use: at most the catalog's 50 %, and
# lower when the user asks for lower thresholds. The search DB is always the FULL nr100.
_config_min() { (( $1 < $2 )) && echo "$1" || echo "$2"; }   # integers
AMR_SEARCH_ID=$(_config_min "${CATALOG_SEARCH_ID}" "${AMR_MIN_PID%.*}")
AMR_SEARCH_COV=$(_config_min "${CATALOG_SEARCH_ID}" "$(_config_min "${AMR_MIN_QCOV%.*}" "${AMR_MIN_SCOV%.*}")")
export CATALOG_MIN_PID CATALOG_MIN_COV AMR_MIN_PID AMR_MIN_QCOV AMR_MIN_SCOV \
       DIAMOND_SENSITIVITY DIAMOND_EVALUE AMR_SEARCH_ID AMR_SEARCH_COV

# ---------------------------------------------------------------- FROZEN --------
# These reproduce the ARGlobe global run and are not user options.

# MGE markers within +-5 kb of the ARG
export MGE_SEARCH_ID=30 MGE_SEARCH_QCOV=30 MGE_SEARCH_EVALUE=1e-5
export MGE_MIN_PIDENT=70 MGE_MIN_QCOV=80 MGE_MIN_SCOV=50
export MGE_DISTANCE_WINDOW_BP=5000

# Placement against the global catalog
export PLACE_NEAREST_ID=50 PLACE_NEAREST_COV=50   # nearest global protein relative
export PLACE_COV=95                               # P100 / L100 / L99: >= 95% of both sequences
# Nucleotide k-mer for L100/L99. Must match the prebuilt index in the reference database, else
# MMseqs2 rebuilds it per run. k=11 needs ~0.6 GB RAM; the MMseqs2 default k=15 needs ~9 GB.
export PLACE_NUC_KMER=11

# Prodigal -p single needs this much sequence to train; smaller genomes fall back to -p meta
export PRODIGAL_SINGLE_MIN_BP=20000

EXPECTED_DIAMOND="2.1.17"
EXPECTED_PRODIGAL="2.6.3"

export QUERY_HOME REF_DIR DB_RELEASE DB_URL DB_MD5 DB_REQUIRED_FILES MAX_INPUT_NT DIAMOND MMSEQS PRODIGAL PYTHON GNU_PARALLEL MAFFT FASTTREE EPA_NG GAPPA ARGFAM_DIR

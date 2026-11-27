#!/usr/bin/env bash
# Step 03: annotate every AMR hit and give it a category (`call`), with the rules of the
# ARGlobe global catalog.
#
# How a DIAMOND hit becomes an annotated hit:
#   1. DIAMOND (step 02, --max-target-seqs 1) gives ONE nr100 reference protein per query
#      protein: the best-scoring one (sseqid, e.g. AAK70220.1). That is the exact protein matched.
#   2. reference_* columns name that exact protein (ref/amr/nr100_reference_names.tsv:
#      allele KPC-2, the name in each database, product, ARO, identical copies in CARD /
#      ResFinder / AMRFinderPlus). allele_match = "exact" when the query is identical to it
#      over its full length, otherwise the hit is the closest known allele at `pident` identity.
#   3. sseqid -> its nr90 cluster representative (accession_to_nr90_representative.tsv) ->
#      gene_family, mechanism, curation flag (nr90_mechanisms.tsv) and drug class
#      (drug_class_reference.tsv). Family-level, as in the global run.
#   4. call (definitions in share/hit_categories.tsv):
#        families the curation excludes, whatever the identity: permeability_gene,
#          multidrug_efflux_pump, resistance_regulator, biocide_resistance, pathway_component,
#          housekeeping_gene_variant, shared_transport_component, intrinsic_core_gene, unannotated_reference
#        identity-gated resistance families: curated (identity >= AMR_MIN_PID, query coverage
#          > AMR_MIN_QCOV, reference coverage > AMR_MIN_SCOV), else low_identity_homolog
#          (identity too low) or partial_match (identity fine, coverage too low)
#      meets_catalog_definition = curated under the catalog's own 70 / 90 / 90, whatever
#      thresholds the user chose: TRUE means "would be one of the 126,938 ARGlobe ARGs".
#   5. system_complete_on_contig (curated, needs a contig): operon partners / van ligase +
#      (vanH and vanX, or vanXY and vanT) on the same contig. Flag, not a filter.
# Usage: 03_annotate.sh <work_dir>
# Reads : amr_hits_raw.tsv, genes.tsv, ref/amr/*, share/hit_categories.tsv
# Writes: amr_hits_all.tsv (every hit), query_args.tsv (curated), excluded_hits.tsv (the rest)
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/../config.sh"

WORK="$1"
AMR="${REF_DIR}/amr"

awk -F'\t' -v OFS='\t' -v MIN_PID="${AMR_MIN_PID}" -v MIN_QCOV="${AMR_MIN_QCOV}" -v MIN_SCOV="${AMR_MIN_SCOV}" \
    -v CAT_PID="${CATALOG_MIN_PID}" -v CAT_COV="${CATALOG_MIN_COV}" \
    -v ALL="${WORK}/amr_hits_all.tsv" -v ARGS="${WORK}/query_args.tsv" -v EXCL="${WORK}/excluded_hits.tsv" '
  function na(x) { return (x == "" || x == "NA" || x == "\"\"") }   # the drug-class reference has literal "" cells
  function v(x)  { return na(x) ? "NA" : x }
  BEGIN {
    split("antibiotic inactivation|antibiotic target replacement|antibiotic target protection|antibiotic target alteration|antibiotic efflux|multi-mechanism", g, "|")
    for (i in g) gated[g[i]] = 1
    # curation flag of an excluded family -> its category
    split("broad_spectrum_efflux=multidrug_efflux_pump regulatory=resistance_regulator non_antibiotic_biocide=biocide_resistance pathway_context_required=pathway_component housekeeping_paralog=housekeeping_gene_variant essential_or_generic_component=shared_transport_component intrinsic_core_efflux=intrinsic_core_gene intrinsic_core_lipidA=intrinsic_core_gene intrinsic_core_unsupported=intrinsic_core_gene", m, " ")
    for (i in m) { split(m[i], kv, "="); flag_call[kv[1]] = kv[2] }
  }
  FILENAME ~ /hit_categories/ { if (FNR > 1) definition[$1] = $3; next }
  FILENAME ~ /nr100_reference_names/ { if (FNR > 1) refname[$1] = $2 OFS $3 OFS $4 OFS $5 OFS $6 OFS $7; next }
  FILENAME ~ /accession_to_nr90/ { if (FNR > 1) nr90[$1] = $2; next }
  FILENAME ~ /nr90_mechanisms/ {
    if (FNR > 1) { fam[$1] = $2; prod[$1] = $3; mech[$1] = $4; comp[$1] = $5
                   src[$1] = $6; conf[$1] = $7; flag[$1] = $8 }
    next
  }
  FILENAME ~ /drug_class_reference/ {
    if (FNR > 1) { if ($1 in cls) { print "duplicate ID in drug_class_reference: " $1 > "/dev/stderr"; exit 1 }
                   cls[$1] = $6; cls_src[$1] = $7; subcls[$1] = $4 }
    next
  }
  FILENAME ~ /context_requirements/ {
    if (FNR > 1) { creq[$1] = $4; csys[$1] = $2; ccomp[$1] = $5
                   if ($4 == "operon_partner_required") n_needed[$2]++ }
    next
  }
  FILENAME ~ /genes.tsv$/ { if (FNR > 1) contig[$1] = $3; next }
  FNR == 1 { next }                              # amr_hits_raw.tsv header
  {
    if ($1 in seen) { print "duplicate query in DIAMOND output: " $1 > "/dev/stderr"; exit 1 }
    seen[$1] = 1; n++
    q[n] = $1; raw[n] = $2 OFS $3 OFS $4 OFS $5 OFS $6 OFS $7 OFS $8
    split($1, id, "|"); sample[n] = id[1]
    scaf[n] = ($1 in contig) ? contig[$1] : "NA"
    qcov = 100 * $4 / $5; if (qcov > 100) qcov = 100
    scov = 100 * $4 / $6; if (scov > 100) scov = 100
    covs[n] = qcov OFS scov
    # the exact reference protein: identical over the full length of both, or the closest allele
    exact = ($3 == 100 && $4 == $5 && $5 == $6)
    refcols[n] = (($2 in refname) ? refname[$2] : "NA" OFS "NA" OFS "NA" OFS "NA" OFS "NA" OFS $2) OFS (exact ? "exact" : "closest")
    r = ($2 in nr90) ? nr90[$2] : "NA"; rep[n] = r
    f = (r in fam) ? fam[r] : "NA"; family[n] = f
    mh = (r in mech && !na(mech[r])) ? mech[r] : "unclassified"
    fl = (r in flag) ? flag[r] : "NA"
    annot[n] = v(comp[r]) OFS v(prod[r]) OFS v(src[r]) OFS v(conf[r]) OFS v(fl) OFS mh OFS \
               v(cls[r]) OFS v(cls_src[r]) OFS v(subcls[r])
    if      (mh == "reduced permeability to antibiotic") t = "permeability_gene"
    else if (mh == "unclassified")                       t = (fl in flag_call) ? flag_call[fl] : "unannotated_reference"
    else if (!(mh in gated))                             t = "unannotated_reference"
    else if ($3 < MIN_PID)                               t = "low_identity_homolog"
    else if (qcov <= MIN_QCOV || scov <= MIN_SCOV)       t = "partial_match"
    else                                                 t = "curated"
    if (!(t in definition)) { print "category without a definition: " t > "/dev/stderr"; exit 1 }
    catalog = (t == "curated" && $3 >= CAT_PID && qcov > CAT_COV && scov > CAT_COV) ? "TRUE" : "FALSE"
    call[n] = t; calls[n] = t OFS definition[t] OFS catalog
    req[n] = (f in creq) ? creq[f] : "standalone"
    sys[n] = (f in csys) ? csys[f] : "NA"
    cmp[n] = (f in ccomp) ? ccomp[f] : "NA"
    # curated ARGs on a known contig feed the completeness check
    if (t == "curated" && scaf[n] != "NA") {
      if (req[n] == "operon_partner_required" && !((scaf[n], sys[n], f) in fam_seen)) {
        fam_seen[scaf[n], sys[n], f] = 1; n_found[scaf[n], sys[n]]++
      }
      if (sys[n] == "van_cluster") van[scaf[n], cmp[n]] = 1
    }
  }
  END {
    header = "qseqid\tsample_id\targ_scaffold\tsseqid\tpident\taln_length\tqlen\tslen\tevalue\tbitscore\tqcov\tscov\treference_allele\treference_names_by_db\treference_product\treference_aro\treference_databases\treference_identical_ids\tallele_match\tnr90_representative_id\tgene_family\tmechanism_components\tproduct_name\tannot_source\tannot_confidence\tcuration_flag\tmechanism_harmonized\tamr_class\tamr_class_source\tsubclass\tcall\tcall_definition\tmeets_catalog_definition\tcontext_requirement\tcontext_system\tcontext_component\tsystem_complete_on_contig"
    print header > ALL; print header > ARGS; print header > EXCL
    for (i = 1; i <= n; i++) {
      s = scaf[i]
      if (call[i] != "curated" || s == "NA") complete = "NA"
      else if (req[i] == "operon_partner_required") complete = (n_found[s, sys[i]] == n_needed[sys[i]]) ? "TRUE" : "FALSE"
      else if (sys[i] == "van_cluster")
        complete = (((s, "ligase") in van) && ((((s, "vanH") in van) && ((s, "vanX") in van)) ||
                                               (((s, "vanXY") in van) && ((s, "vanT") in van)))) ? "TRUE" : "FALSE"
      else complete = "NA"
      line = q[i] OFS sample[i] OFS s OFS raw[i] OFS covs[i] OFS refcols[i] OFS rep[i] OFS family[i] OFS annot[i] OFS \
             calls[i] OFS req[i] OFS sys[i] OFS cmp[i] OFS complete
      print line > ALL
      if (call[i] == "curated") print line > ARGS; else print line > EXCL
      count[call[i]]++
    }
    printf "Curated ARGs: %d; excluded hits: %d (%d raw hits)\n", count["curated"], n - count["curated"], n
    for (c in count) if (c != "curated") printf "  excluded as %s: %d\n", c, count[c]
  }
' "${QUERY_HOME}/share/hit_categories.tsv" "${AMR}/nr100_reference_names.tsv" \
  "${AMR}/accession_to_nr90_representative.tsv" "${AMR}/nr90_mechanisms.tsv" \
  "${AMR}/drug_class_reference.tsv" "${AMR}/gene_family_context_requirements.tsv" \
  "${WORK}/genes.tsv" "${WORK}/amr_hits_raw.tsv"

#!/usr/bin/env bash
# Step 04b: MGE marker context of every query ARG, with the rules of the global run
# (as in the ARGlobe global run):
#   - marker = hit with identity >= 70, qcovhsp >= 80, scovhsp >= 50
#   - distance ARG -> nearest marker on the same contig (overlap = 0); associated if <= 5 kb
#   - the ARG's own ORF is not excluded as a marker (nearest_marker_is_arg_itself shows it)
#   - marker names / categories from the same regexes as the global run
# No geNomad here, so there is no plasmid / phage call: has_mge_marker is comparable to
# the global `mge_within_5kb`, not to the global `mobile_context`.
# Added for users: flank_complete = the contig extends >= 5 kb on both sides of the ARG.
# upstream / downstream follow the ARG's own strand (upstream = 5' of the gene), so on a
# minus-strand ARG upstream is the higher-coordinate side.
# arg_mge_markers.tsv lists every marker hit within the window: one row per marker gene and
# database, with its distance, side (upstream / downstream / overlapping) and orientation.
# Without it, "no marker" on a short contig means "not assessable", not "chromosomal".
# Usage: 04_mge_context.sh <work_dir>
# Writes: query_args_mge.tsv (one row per ARG on a contig), arg_mge_markers.tsv (ARG x marker hit
#         within 5 kb), arg_neighbourhood.tsv (genes within 5 kb)
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/../config.sh"

WORK="$1"

# ICEberg v2 (2026-11-12): one ID per protein (">ICEberg|1010|ref|ATB17827.1| Integrase [...]");
# first word of the header -> description without the trailing [organism]. (v1 headers shared
# the element-level first word, so the first protein of an element named every hit.)
grep '^>' "${REF_DIR}/mge/iceberg_mobility_filtered_v2.fas" | gawk -v OFS='\t' '
  { id = substr($1, 2); if (id in seen) next; seen[id] = 1
    d = $0; sub(/^>[^ \t]+[ \t]+/, "", d); sub(/[ \t]*\[[^][]*\][ \t]*$/, "", d)
    print id, d }' > "${WORK}/iceberg_descriptions.tsv"

: > "${WORK}/arg_neighbourhood.unsorted.tsv"; : > "${WORK}/arg_mge_markers.unsorted.tsv"   # stays empty when no ARG sits on a contig
gawk -F'\t' -v OFS='\t' -v W="${MGE_DISTANCE_WINDOW_BP}" \
     -v MIN_PID="${MGE_MIN_PIDENT}" -v MIN_QCOV="${MGE_MIN_QCOV}" -v MIN_SCOV="${MGE_MIN_SCOV}" \
     -v OUT_MGE="${WORK}/query_args_mge.tsv" -v OUT_NB="${WORK}/arg_neighbourhood.unsorted.tsv" \
     -v OUT_PAIRS="${WORK}/arg_mge_markers.unsorted.tsv" '
  function mef_class(sseqid,   fam) {
    if (!match(sseqid, /^[0-9]{1,6}_[^_]+/)) { mname = "NA"; return "other" }
    fam = substr(sseqid, RSTART, RLENGTH); sub(/^[0-9]+_/, "", fam); mname = fam
    if (fam ~ /Tn916/)                                return "ICE (Tn916)"
    if (fam ~ /^(rep|Rep|Inc|Col|p[A-Z0-9]|P1$)/)     return "plasmid"
    if (fam ~ /^int/ || fam == "qacEdelta")           return "integron"
    if (fam ~ /^(tnp|IS|ist|tni|delta|orf513)|tnpA/)  return "transposon/IS"
    return "other"
  }
  # ICEberg classes, as in the global run (ICEberg v2): resolvase first
  # ("recombinase family protein; resolvase,TnpR" is a Tn3 resolvase), "mobiliz" ->
  # relaxase/mobilization, RAST "mobile element protein" -> transposon/IS, gene symbols only
  # at a word start (\y = \b in R; "trac" must not match "tetracycline")
  function ice_class(d,   l) {
    l = tolower(d)
    if (l ~ /resolvase/) return "resolvase"
    if (l ~ /integrase|recombinase|excisionase/) return "integration/excision"
    if (l ~ /relaxase|mobiliz|\y(moba|tcpa)|mob[a-z_] family/) return "relaxase/mobilization"
    if (l ~ /conjuga|type iv secretion|t4ss|t4cp|coupling protein|pilus|\y(trag|trad|trai|trac|trae|vird|virb)/) return "conjugation/transfer"
    if (l ~ /transposase|mobile element protein/) return "transposon/IS"
    return "other"
  }
  function ci(i1, v1, i2, v2) { return (tolower(i1) < tolower(i2)) ? -1 : (tolower(i1) > tolower(i2)) }   # R collation
  function join(arr, n,   s, i) { s = arr[1]; for (i = 2; i <= n; i++) s = s ";" arr[i]; return s }
  # 3-valued AND, as R: FALSE wins over NA
  function and3(a, b) { return (a == "FALSE" || b == "FALSE") ? "FALSE" : (a == "NA" || b == "NA") ? "NA" : "TRUE" }

  FILENAME ~ /iceberg_descriptions/ { ice_desc[$1] = $2; next }
  FILENAME ~ /amr_hits_all.tsv$/ {   # every AMR hit, curated or excluded, labels the neighbourhood
    if (FNR == 1) { for (i = 1; i <= NF; i++) h[$i] = i; next }
    hitfam[$1] = $h["gene_family"]; hitcall[$1] = $h["call"]
    next
  }
  FILENAME ~ /query_args.tsv$/ {
    if (FNR == 1) { for (i = 1; i <= NF; i++) c[$i] = i; next }
    if ($c["arg_scaffold"] != "NA") { na++; arg[na] = $1; ascaf[$1] = $c["arg_scaffold"]; want[$c["arg_scaffold"]] = 1 }
    next
  }
  FILENAME ~ /contig_lengths/ { if (FNR > 1) clen[$1] = $2; next }
  FILENAME ~ /genes.tsv$/ {
    if (FNR == 1 || !($3 in want)) next
    gs[$1] = $4 + 0; ge[$1] = $5 + 0; gstr[$1] = $6; gpart[$1] = $7; gcontig[$1] = $3
    ng[$3]++; cgene[$3, ng[$3]] = $1
    next
  }
  FILENAME ~ /mge_hits_raw/ {
    if (FNR == 1 || $3 < MIN_PID || $7 < MIN_QCOV || $8 < MIN_SCOV) next
    if (!($1 in gcontig)) { print "MGE marker without coordinates: " $1 > "/dev/stderr"; exit 1 }
    if ($11 == "MobileElementFinder") cat = mef_class($2)
    else { mname = ($2 in ice_desc) ? ice_desc[$2] : "NA"; cat = (mname == "NA") ? "other" : ice_class(mname) }
    nm++; mq[nm] = $1; mdb[nm] = $11; mn[nm] = mname; mc[nm] = cat
    s = gcontig[$1]; nmc[s]++; cmark[s, nmc[s]] = nm
    # best-scoring marker hit per gene, for the neighbourhood table
    if (!($1 in gbest) || $10 > gbits[$1]) { gbest[$1] = nm; gbits[$1] = $10 }
    if (!(($1, $11) in gdb_seen)) { gdb_seen[$1, $11] = 1; gdb_n[$1]++; gdb[$1, gdb_n[$1]] = $11; gdb_bits[$1, gdb_n[$1]] = $10 }
    next
  }
  END {
    print "arg_qseqid", "arg_scaffold", "arg_start", "arg_end", "arg_strand", "arg_partial", "contig_length",
          "mef_mge_name", "mef_mge_category", "mef_distance_bp", "ice_mge_name", "ice_mge_category", "ice_distance_bp",
          "n_mge_markers", "mge_source_db", "mge_major_category", "mge_name", "nearest_marker_is_arg_itself",
          "mef_associated", "ice_associated", "corroboration", "has_mge_marker", "mge_min_distance_bp",
          "upstream_bp", "downstream_bp", "flank_complete", "mge_context" > OUT_MGE
    n_with = 0; n_flank = 0
    for (a = 1; a <= na; a++) {
      q = arg[a]; s = ascaf[q]
      if (!(q in gs)) { print "ARG without coordinates: " q > "/dev/stderr"; exit 1 }
      as = gs[q]; ae = ge[q]
      delete best_d; delete best_s; delete best_m
      n_in = 0; self = "FALSE"; delete dbs; delete cats; delete names; ndb = 0; ncat = 0; nname = 0
      for (k = 1; k <= nmc[s]; k++) {
        m = cmark[s, k]; ms = gs[mq[m]]; me = ge[mq[m]]
        d = ms - ae; if (as - me > d) d = as - me; if (d < 0) d = 0
        db = mdb[m]
        if (!(db in best_d) || d < best_d[db] || (d == best_d[db] && ms < best_s[db])) { best_d[db] = d; best_s[db] = ms; best_m[db] = m }
        if (d <= W) {
          n_in++
          if (mq[m] == q && d == 0) self = "TRUE"
          if (!(db in dbs)) { dbs[db] = 1; ndb++ }
          if (!(mc[m] in cats)) { cats[mc[m]] = 1; ncat++ }
          if (!(mn[m] in names)) { names[mn[m]] = 1; nname++; name_list[nname] = mn[m] }
          # side relative to the strand of the ARG: upstream = before its start codon
          if (d == 0) side = "overlapping"
          else { left = (me < as); side = ((gstr[q] == "-") ? !left : left) ? "upstream" : "downstream" }
          print q, mq[m], db, mn[m], mc[m], ms, me, gstr[mq[m]], d, side,
                (gstr[mq[m]] == gstr[q] ? "same" : "opposite") > OUT_PAIRS
        }
      }
      mef = ("MobileElementFinder" in best_m); ice = ("ICEberg" in best_m)
      mef_assoc = (mef && best_d["MobileElementFinder"] <= W) ? "TRUE" : "FALSE"
      ice_assoc = (ice && best_d["ICEberg"] <= W) ? "TRUE" : "FALSE"
      corr = (mef_assoc == "TRUE" && ice_assoc == "TRUE") ? "corroborated" : (mef_assoc == "TRUE" || ice_assoc == "TRUE") ? "single_database" : "none"
      has = (mef_assoc == "TRUE" || ice_assoc == "TRUE") ? "TRUE" : "FALSE"
      mind = "NA"
      if (mef) mind = best_d["MobileElementFinder"]
      if (ice && (mind == "NA" || best_d["ICEberg"] < mind)) mind = best_d["ICEberg"]
      src_s = ""; if ("ICEberg" in dbs) src_s = "ICEberg"; if ("MobileElementFinder" in dbs) src_s = src_s (src_s == "" ? "" : ";") "MobileElementFinder"
      ncs = asorti(cats, cs, "ci"); cat_s = (ncs ? join(cs, ncs) : "NA")
      name_s = (nname ? join(name_list, nname) : "NA")
      left_bp = as - 1
      right_bp = (s in clen) ? clen[s] - ae : "NA"
      if (gstr[q] == "-") { up = right_bp; down = left_bp } else { up = left_bp; down = right_bp }
      up_ok = (up == "NA") ? "NA" : (up >= W) ? "TRUE" : "FALSE"
      down_ok = (down == "NA") ? "NA" : (down >= W) ? "TRUE" : "FALSE"
      flank = and3(up_ok, down_ok)
      ctx = (has == "TRUE") ? "MGE marker within 5 kb" : (flank == "NA") ? "no marker (contig length unknown)" : \
            (flank == "TRUE") ? "no marker" : "no marker (contig edge within 5 kb)"
      print q, s, as, ae, gstr[q], gpart[q], ((s in clen) ? clen[s] : "NA"),
            (mef ? mn[best_m["MobileElementFinder"]] : "NA"), (mef ? mc[best_m["MobileElementFinder"]] : "NA"), (mef ? best_d["MobileElementFinder"] : "NA"),
            (ice ? mn[best_m["ICEberg"]] : "NA"), (ice ? mc[best_m["ICEberg"]] : "NA"), (ice ? best_d["ICEberg"] : "NA"),
            n_in, (n_in ? src_s : "NA"), (n_in ? cat_s : "NA"), (n_in ? name_s : "NA"), self,
            mef_assoc, ice_assoc, corr, has, mind, up, down, flank, ctx > OUT_MGE
      n_with += (has == "TRUE"); n_flank += (flank == "TRUE")

      # Neighbourhood: every gene overlapping ARG +- 5 kb
      for (k = 1; k <= ng[s]; k++) {
        g = cgene[s, k]
        if (ge[g] < as - W || gs[g] > ae + W) continue
        src_g = ""
        if (g in gdb_n) {   # databases ordered by bitscore, best first
          if (gdb_n[g] == 2 && gdb_bits[g, 2] > gdb_bits[g, 1]) src_g = gdb[g, 2] ";" gdb[g, 1]
          else { src_g = gdb[g, 1]; if (gdb_n[g] == 2) src_g = src_g ";" gdb[g, 2] }
        }
        b = (g in gbest) ? gbest[g] : 0
        print q, g, gs[g], ge[g], gs[g] - as, ge[g] - as, gstr[g], gpart[g], (g == q ? "TRUE" : "FALSE"),
              ((g in hitfam) ? hitfam[g] : ""), ((g in hitcall) ? hitcall[g] : ""),
              src_g, (b ? mn[b] : ""), (b ? mc[b] : "") > OUT_NB
      }
    }
    printf "MGE marker within %d bp: %d / %d ARGs (flank complete for %d)\n", W, n_with, na, n_flank
  }
' "${WORK}/iceberg_descriptions.tsv" "${WORK}/amr_hits_all.tsv" "${WORK}/query_args.tsv" "${WORK}/contig_lengths.tsv" \
  "${WORK}/genes.tsv" "${WORK}/mge_hits_raw.tsv"

{
  printf "arg_qseqid\tgene_id\tstart\tend\toffset_start\toffset_end\tstrand\tpartial\tis_focal_arg\thit_gene_family\thit_call\tmge_source_db\tmge_name\tmge_major_category\n"
  LC_ALL=C sort -t$'\t' -k1,1 -k3,3n "${WORK}/arg_neighbourhood.unsorted.tsv"
} | sed -e ":a" -e "s/\tNA\t/\t\t/" -e "ta" -e "s/\tNA$/\t/" > "${WORK}/arg_neighbourhood.tsv"
rm -f "${WORK}/arg_neighbourhood.unsorted.tsv"
{
  printf "arg_qseqid\tmarker_gene_id\tsource_db\tmge_name\tmge_major_category\tmarker_start\tmarker_end\tmarker_strand\tdistance_bp\tside\torientation\n"
  LC_ALL=C sort -t$'\t' -k1,1 -k9,9n -k3,3 "${WORK}/arg_mge_markers.unsorted.tsv"
} > "${WORK}/arg_mge_markers.tsv"
rm -f "${WORK}/arg_mge_markers.unsorted.tsv"

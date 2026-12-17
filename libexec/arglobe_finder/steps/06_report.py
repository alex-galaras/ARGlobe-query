"""Step 06: final tables for the user / frontend.

Each query ARG is summarised over the global ARGs it shares a cluster with, at the finest
level it reaches: L100 (identical ORF) > L99 > P100 (identical protein) > nearest relative
(>= 50% identity; identity and family only, no cluster). A query can match the
representatives of several clusters at one level (identical ORFs that differ a little in
length can sit in different clusters), so it is placed in the UNION of every cluster it
matches. Wording is "shared with" / "also found in", never "came from".
Global ARGs are named by their ARGlobe database accession (global_arg_id / arg_id in
ref/global, e.g. ARGL0052123) and family name (arg_name, e.g. blaTEM_412); risk is the
ARGlobe evidence tier (tier_block I-IV, evidence_tier Ia..IVc, or Not assessable), plus the
published ranks of the matched global ARGs: arg_ranker (Zhang A.-N. 2021) and Zhang et al. 2022.

Usage: python 06_report.py <work_dir> <out_dir> <run_info.json>
Writes <out_dir>/: arg_hits.tsv (curated ARGs), excluded_hits.tsv, arg_global_distribution.tsv,
                   arg_global_members.tsv, arg_class_summary.tsv, sample_summary.tsv, summary.json, arg_neighbourhood.tsv and arg_mge_markers.tsv (if --mge)
"""
import json
import os
import shutil
import sys
from pathlib import Path

import pandas as pd

WORK, OUT, RUN_INFO = (Path(p) for p in sys.argv[1:4])
REF = Path(os.environ["REF_DIR"])
TOP_N = 5
LEVELS = ["L100", "L99", "P100"]


def read(path):
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False, na_values=["", "NA"],
                       quoting=3)


samples = read(WORK / "samples.tsv")
genes = read(WORK / "genes.tsv")
args = read(WORK / "query_args.tsv")
global_args = (read(REF / "global" / "global_args.tsv.gz")
               .rename(columns={"arg_id": "global_arg_id", "arg_name": "global_arg_name"}))
for col in ["arg_ranker_rank", "zhang2022_rank", "zhang2022_aro"]:
    if col not in global_args:           # database release without ranks (before 2026-12-07)
        global_args[col] = None   # -> empty rank columns
global_datasets = read(REF / "global" / "global_datasets.tsv.gz")
clusters = pd.concat([read(REF / "global" / f"clusters_{lv}.tsv.gz").assign(level=lv) for lv in LEVELS])

# ---- Placement ----------------------------------------------------------------------
nearest = (read(WORK / "place_nearest.tsv")
           .merge(global_args[["global_arg_id", "global_arg_name", "gene_family"]], how="left",
                  left_on="rep", right_on="global_arg_id")
           .rename(columns={"rep": "nearest_global_arg", "global_arg_name": "nearest_global_arg_name",
                            "pident": "nearest_global_pident", "gene_family": "nearest_global_family"})
           [["qseqid", "nearest_global_arg", "nearest_global_arg_name", "nearest_global_pident",
             "nearest_global_family"]])

matched = pd.concat([read(WORK / f"place_{lv}.tsv")[["qseqid", "rep"]].assign(level=lv)
                     for lv in LEVELS]).drop_duplicates()
matched["rank"] = matched.level.map(LEVELS.index)
matched = matched[matched["rank"] == matched.groupby("qseqid")["rank"].transform("min")]
placed = (matched.sort_values("rep").groupby("qseqid")
          .agg(placement_level=("level", "first"),
               placement_clusters=("rep", ";".join),
               placement_n_clusters=("rep", "size"))
          .reset_index())

placement = args[["qseqid"]].merge(nearest, how="left", on="qseqid").merge(placed, how="left", on="qseqid")
placement["placement_level"] = placement.placement_level.fillna(
    placement.nearest_global_arg.notna().map({True: "nearest_relative", False: "no_global_relative"}))

# Query ARG -> every global ARG of every matched cluster at its placement level
members = (matched.merge(clusters, on=["level", "rep"])[["qseqid", "member"]].drop_duplicates()
           .merge(global_args, how="left", left_on="member", right_on="global_arg_id"))


# ---- Summaries over the shared global ARGs ----------------------------------------------
def top_values(df, col, unit):
    """'a (12); b (5)': the TOP_N values of col by number of distinct units."""
    n = df[[col, unit]].dropna(subset=[col]).drop_duplicates().groupby(col).size()
    n = sorted(n.items(), key=lambda kv: (-kv[1], kv[0].lower()))[:TOP_N]
    return "; ".join(f"{k} ({v})" for k, v in n) or None


def pct(mask):
    mask = mask.dropna()
    return round(100 * mask.mean(), 1) if len(mask) else None


def summarise(g):
    mobile = g.mobile_context.where(g.mobile_context.isna(), g.mobile_context != "none")
    return pd.Series({
        "global_n_args": len(g),
        "global_n_datasets": g.dataset_id.nunique(),
        "global_n_studies": g.gold_study_id.nunique(),
        "global_biomes": top_values(g, "Ecosystem Type", "dataset_id"),
        "global_countries": top_values(g, "country", "dataset_id"),
        "global_continents": top_values(g, "continent", "dataset_id"),
        "global_host_genera": top_values(g, "host_genus", "member"),
        "global_pct_mge_within_5kb": pct(g.mge_within_5kb.where(g.mge_within_5kb.isna(), g.mge_within_5kb == "TRUE")),
        "global_pct_plasmid": pct(g.mobile_context.where(g.mobile_context.isna(), g.mobile_context == "plasmid")),
        "global_pct_mobile": pct(mobile),
        "global_n_who_pathogen_hosts": int(g.human_pathogen_tier.fillna("").str.startswith("WHO_BPPL").sum()),
        "global_evidence_tiers": top_values(g, "evidence_tier", "member"),
    })


def per_group(df, key, fn, columns):
    """groupby-apply that still returns the right columns when df is empty (no ARGs found)."""
    if df.empty:
        return pd.DataFrame(columns=[key] + columns)
    return df.groupby(key).apply(fn, include_groups=False).reset_index()


VARIANT_COLS = ["global_n_args", "global_n_datasets", "global_n_studies", "global_biomes",
                "global_countries", "global_continents", "global_host_genera",
                "global_pct_mge_within_5kb", "global_pct_plasmid", "global_pct_mobile",
                "global_n_who_pathogen_hosts", "global_evidence_tiers"]
variant_summary = per_group(members, "qseqid", summarise, VARIANT_COLS)

# ---- Published risk ranks of the matched global ARGs --------------------------------------
# arg_ranker (Zhang A.-N. et al. 2021) and Zhang et al. 2022, as scored for each global ARG in the
# reference database (global_args columns arg_ranker_rank, zhang2022_*). Taken over the global ARGs
# the query shares a cluster with; for a nearest_relative placement, from the nearest global ARG.
# Shown: the most frequent value (ties go to the higher rank) and the count of each value.
# zhang2022_allele_match says whether the ARO term scored is the query's own allele: "identical
# protein" for L100 / P100; for L99 and nearest_relative, "same allele name" when the ARO term equals
# one of the query's reference names (case, punctuation and a leading "bla" ignored), else
# "relative's allele" (e.g. a query OXA-48 whose >= 99 % matches are OXA-252: Zhang scores alleles).
AR_ORDER = ["Rank I", "Rank II", "Rank III", "Rank IV", "Not assessed", "No arg_ranker match"]
Z_ORDER = ["Q1", "Q2", "Q3", "Q4", "RI=0"]
RANK_COLS = ["global_arg_ranker", "global_arg_ranker_counts", "global_zhang2022",
             "global_zhang2022_counts", "global_zhang2022_aro", "zhang2022_allele_match"]
rank_src = pd.concat([
    members[["qseqid", "arg_ranker_rank", "zhang2022_rank", "zhang2022_aro"]],
    placement.loc[placement.placement_level == "nearest_relative", ["qseqid", "nearest_global_arg"]]
    .merge(global_args, left_on="nearest_global_arg", right_on="global_arg_id")
    [["qseqid", "arg_ranker_rank", "zhang2022_rank", "zhang2022_aro"]]])


def most_frequent(values, order):
    """('Rank I', 'Rank I 31; Not assessed 2') over the values in order; ('', '') if none."""
    n = values[values.isin(order)].value_counts()
    if n.empty:
        return "", ""
    top = min(n.index, key=lambda v: (-n[v], order.index(v)))
    return top, "; ".join(f"{v} {n[v]}" for v in order if v in n)


def ranks(g):
    ar, ar_n = most_frequent(g.arg_ranker_rank, AR_ORDER)
    z, z_n = most_frequent(g.zhang2022_rank, Z_ORDER)
    aro = g.zhang2022_aro.dropna()
    aro = aro[aro != ""]
    return pd.Series({"global_arg_ranker": ar, "global_arg_ranker_counts": ar_n,
                      "global_zhang2022": z, "global_zhang2022_counts": z_n,
                      "global_zhang2022_aro": aro.mode().iloc[0] if len(aro) else ""})


rank_summary = per_group(rank_src, "qseqid", ranks, RANK_COLS[:-1])


def name_key(x):
    k = "".join(ch for ch in str(x).lower() if ch.isalnum())
    return k[3:] if k.startswith("bla") and len(k) >= 6 else k


def allele_match(row):
    if not row.global_zhang2022_aro:
        return ""
    # The scored ARO term is compared with this ARG's reference names at every level: since database
    # release 2026-12-16 a global ARG takes its best SCORED CARD hit, which for an allele that Zhang et
    # al. 2022 did not score is a relative's (an identical KPC-2 is scored as KPC-1).
    names = [row.reference_allele] + [p.split(": ", 1)[-1] for p in str(row.reference_names_by_db).split("; ")]
    if name_key(row.global_zhang2022_aro) not in {name_key(n) for n in names if n}:
        return "relative's allele"
    return "identical protein" if row.placement_level in ("L100", "P100") else "same allele name"


# ---- ARGFAM family of the matched global ARGs --------------------------------------------
# ARGFAM_DIR/GLOBAL_ARGS.tsv (make-argfam-db -g): every global ARG -> its ARGFAM90 / ARGFAM80 by
# identical sequence. Over the global ARGs the query shares a cluster with (the nearest global ARG
# for nearest_relative): the most frequent ARGFAM90, its ARGFAM80, and the count of each ARGFAM90
# ("ARGFAM90_000579 31"; matched variants rarely span more than one). Valid only with the ARGFAM
# release recorded in summary.json. Without the file the columns are empty.
FAM_COLS = ["global_argfam90", "global_argfam80", "global_argfam90_counts"]
fam_file = Path(os.environ.get("ARGFAM_DIR", "")) / "GLOBAL_ARGS.tsv"
if os.environ.get("ARGFAM_DIR") and fam_file.is_file():
    fam_map = read(fam_file)[["arg_id", "ARGFAM90", "ARGFAM80"]]
    fam_src = pd.concat([
        members[["qseqid", "member"]].rename(columns={"member": "arg_id"}),
        placement.loc[placement.placement_level == "nearest_relative", ["qseqid", "nearest_global_arg"]]
        .rename(columns={"nearest_global_arg": "arg_id"})]).merge(fam_map, on="arg_id")

    def families(g):
        n = g.ARGFAM90.value_counts()
        top = min(n.index, key=lambda f: (-n[f], f))
        return pd.Series({"global_argfam90": top,
                          "global_argfam80": g.loc[g.ARGFAM90 == top, "ARGFAM80"].iloc[0],
                          "global_argfam90_counts": "; ".join(f"{f} {n[f]}" for f in sorted(n.index, key=lambda f: (-n[f], f)))})

    fam_summary = per_group(fam_src, "qseqid", families, FAM_COLS)
else:
    fam_summary = pd.DataFrame(columns=["qseqid"] + FAM_COLS)

family_args = global_args[global_args.gene_family.isin(args.gene_family)]
family_summary = per_group(
    family_args, "gene_family",
    lambda g: pd.Series({"family_global_n_args": len(g),
                         "family_global_n_datasets": g.dataset_id.nunique(),
                         "family_global_biomes": top_values(g, "Ecosystem Type", "dataset_id")}),
    ["family_global_n_args", "family_global_n_datasets", "family_global_biomes"])

# ---- Long distribution table (variant scope + family scope) ------------------------------
DIMS = {"biome": "Ecosystem Type", "biome_category": "Ecosystem Category", "country": "country",
        "continent": "continent", "host_phylum": "host_phylum", "host_family": "host_family",
        "host_genus": "host_genus", "host_species": "host_species", "mobile_context": "mobile_context",
        "tier_block": "tier_block", "evidence_tier": "evidence_tier", "human_pathogen_tier": "human_pathogen_tier",
        "arg_ranker_rank": "arg_ranker_rank", "zhang2022_rank": "zhang2022_rank"}


def distribution(df, key, scope):
    parts = []
    for dim, col in DIMS.items():
        d = (df[df[col].fillna("").astype(str).str.strip() != ""].groupby([key, col])
             .agg(global_n_args=("dataset_id", "size"), global_n_datasets=("dataset_id", "nunique"))
             .reset_index().rename(columns={col: "value"}))
        parts.append(d.assign(dimension=dim))
    return pd.concat(parts).assign(scope=scope)


var_dist = distribution(members, "qseqid", "variant")
fam_dist = (distribution(family_args, "gene_family", "family")
            .merge(args[["qseqid", "gene_family"]], on="gene_family").drop(columns="gene_family"))
screened = global_datasets.groupby("Ecosystem Type").size().rename("n_screened_datasets")
long = pd.concat([var_dist, fam_dist]).merge(screened, how="left", left_on="value", right_index=True)
long.loc[long.dimension != "biome", "n_screened_datasets"] = None
long["n_screened_datasets"] = long.n_screened_datasets.astype("Int64")
long["pct_of_screened_datasets"] = (100 * long.global_n_datasets / long.n_screened_datasets).round(2)
long = (long[["qseqid", "scope", "dimension", "value", "global_n_args", "global_n_datasets",
              "n_screened_datasets", "pct_of_screened_datasets"]]
        .sort_values(["qseqid", "scope", "dimension", "global_n_datasets"],
                     ascending=[True, True, True, False]))

# ---- arg_hits.tsv (curated) and excluded_hits.tsv ----------------------------------------
# amr_class: the 30-class ARGlobe vocabulary of the global ARGs (share/amr_class_map.tsv, from
# database_arglobe amr_class_map.tsv); the source database's own label stays in amr_class_raw.
CLASS_MAP = dict(read(Path(os.environ["QUERY_HOME"]) / "share" / "amr_class_map.tsv")
                 [["amr_class_raw", "amr_class"]].values)
def hit_table(df, id_col):
    """Identifiers, the exact reference protein matched and its family annotation."""
    id_parts = df.qseqid.str.split("|", n=2, expand=True).reindex(columns=[0, 1, 2])   # 3 columns even when empty
    df = df.merge(genes[["gene_id", "start", "end", "strand", "partial"]], how="left",
                  left_on="qseqid", right_on="gene_id")
    return pd.DataFrame({
        id_col: df.qseqid, "sample_id": df.sample_id,
        "contig": id_parts[1].where(df.arg_scaffold.notna()), "gene": id_parts[2],
        "start": df.start, "end": df.end, "strand": df.strand, "partial": df.partial,
        "call": df.call, "call_definition": df.call_definition,
        "meets_catalog_definition": df.meets_catalog_definition,
        # the exact reference protein matched (one nr100 protein, DIAMOND best hit)
        "reference_id": df.sseqid, "reference_allele": df.reference_allele,
        "reference_names_by_db": df.reference_names_by_db,
        "reference_product": df.reference_product, "allele_match": df.allele_match,
        "pident": df.pident, "qcov": df.qcov, "scov": df.scov,
        "evalue": df.evalue, "bitscore": df.bitscore,
        "reference_aro": df.reference_aro, "reference_databases": df.reference_databases,
        "reference_identical_ids": df.reference_identical_ids,
        # family-level annotation (nr90 cluster of the reference), as in the global catalog
        "gene_family": df.gene_family,
        "family_representative_product": df.product_name, "mechanism": df.mechanism_harmonized,
        "mechanism_components": df.mechanism_components,
        "amr_class": df.amr_class.map(lambda c: CLASS_MAP.get(c, c)), "amr_class_raw": df.amr_class,
        "amr_class_source": df.amr_class_source, "subclass": df.subclass,
        "curation_flag": df.curation_flag,
        "context_requirement": df.context_requirement, "context_system": df.context_system,
        "system_complete_on_contig": df.system_complete_on_contig,
    })


def sort_hits(df, id_col, first=()):
    df = df.assign(_start=pd.to_numeric(df.start))
    return df.sort_values([*first, "sample_id", "contig", "_start", id_col]).drop(columns="_start")


excluded = hit_table(read(WORK / "excluded_hits.tsv"), "hit_id").drop(
    columns=["context_requirement", "context_system", "system_complete_on_contig"])
sort_hits(excluded, "hit_id", ["call"]).to_csv(OUT / "excluded_hits.tsv", sep="\t", index=False)

hits = hit_table(args, "arg_id")
hits = (hits.merge(placement[["qseqid", "placement_level", "placement_clusters", "placement_n_clusters",
                              "nearest_global_arg", "nearest_global_arg_name", "nearest_global_pident",
                              "nearest_global_family"]],
                   how="left", left_on="arg_id", right_on="qseqid").drop(columns="qseqid")
        .merge(fam_summary, how="left", left_on="arg_id", right_on="qseqid").drop(columns="qseqid")
        .merge(variant_summary, how="left", left_on="arg_id", right_on="qseqid").drop(columns="qseqid")
        .merge(rank_summary, how="left", left_on="arg_id", right_on="qseqid").drop(columns="qseqid")
        .merge(family_summary, how="left", on="gene_family"))
hits[RANK_COLS[:-1] + FAM_COLS] = hits[RANK_COLS[:-1] + FAM_COLS].fillna("")
hits.insert(hits.columns.get_loc("global_zhang2022_aro") + 1, "zhang2022_allele_match",
            hits.apply(allele_match, axis=1) if len(hits) else pd.Series(dtype=str))

mge_file = WORK / "query_args_mge.tsv"
if mge_file.exists():
    mge = read(mge_file)[["arg_qseqid", "contig_length", "upstream_bp", "downstream_bp", "flank_complete",
                          "mge_context", "has_mge_marker", "corroboration", "n_mge_markers",
                          "mge_min_distance_bp", "mge_major_category", "mge_name",
                          "nearest_marker_is_arg_itself"]]
    hits = hits.merge(mge, how="left", left_on="arg_id", right_on="arg_qseqid").drop(columns="arg_qseqid")
    shutil.copy(WORK / "arg_neighbourhood.tsv", OUT)
    shutil.copy(WORK / "arg_mge_markers.tsv", OUT)
    # Per side of the ARG (its own strand), every marker gene within the window, nearest first:
    # "tnpA / TraC (35 bp); ISEcp1 transposase (1125 bp)". Both databases' names are kept.
    markers = read(WORK / "arg_mge_markers.tsv")
    if not markers.empty:
        markers["distance_bp"] = markers.distance_bp.astype(int)
        # ICEberg names start with "gi|<n>|ref|<acc>|" (or emb, gb, dbj): keep the description only
        markers["short_name"] = markers.mge_name.str.replace(r"^gi\|\d+\|[a-z]+\|[^|]+\|\s*", "", regex=True)
        per_gene = (markers.groupby(["arg_qseqid", "side", "marker_gene_id"])
                    .agg(distance_bp=("distance_bp", "min"),
                         names=("short_name", lambda x: " / ".join(dict.fromkeys(x))))
                    .reset_index().sort_values(["arg_qseqid", "distance_bp"]))
        per_gene["label"] = per_gene.names + " (" + per_gene.distance_bp.astype(str) + " bp)"
        sides = (per_gene.groupby(["arg_qseqid", "side"]).label.agg("; ".join)
                 .unstack("side").reindex(columns=["upstream", "downstream", "overlapping"])
                 .add_prefix("mge_").reset_index())
        hits = hits.merge(sides, how="left", left_on="arg_id", right_on="arg_qseqid").drop(columns="arg_qseqid")
    else:
        hits = hits.assign(mge_upstream=None, mge_downstream=None, mge_overlapping=None)

for col in ["placement_n_clusters", "global_n_args", "global_n_datasets", "global_n_studies",
            "global_n_who_pathogen_hosts", "family_global_n_args", "family_global_n_datasets"]:
    hits[col] = hits[col].astype("Int64")
hits = sort_hits(hits, "arg_id")
hits.to_csv(OUT / "arg_hits.tsv", sep="\t", index=False)
long.to_csv(OUT / "arg_global_distribution.tsv", sep="\t", index=False)

# ---- arg_global_members.tsv: every global ARG behind the summaries ------------------------
# One row per (query ARG, global ARG): the members of every matched cluster (relation = the
# placement level), or the single nearest global ARG for a nearest_relative placement (no cluster).
MEMBER_COLS = ["global_arg_id", "global_arg_name", "dataset_id", "scaffold_id", "protein_id", "data_type",
               "gene_family", "mechanism_harmonized", "amr_class", "Ecosystem", "Ecosystem Category",
               "Ecosystem Type", "Ecosystem Subtype", "gold_study_id", "country", "continent", "latitude",
               "longitude", "coord_trusted", "host_phylum", "host_family", "host_genus", "host_species",
               "human_pathogen_tier", "genomad_plasmid", "plasmid_mobility", "genomad_virus",
               "mge_within_5kb", "mge_categories_5kb", "mobile_context", "tier_block", "evidence_tier",
               "arg_ranker_rank", "arg_ranker_pident", "zhang2022_aro", "zhang2022_accession",
               "zhang2022_rank", "zhang2022_pident"]
MEMBER_COLS = [c for c in MEMBER_COLS if c in global_args]
near = (placement.loc[placement.placement_level == "nearest_relative", ["qseqid", "nearest_global_arg"]]
        .merge(global_args, how="left", left_on="nearest_global_arg", right_on="global_arg_id")
        .assign(relation="nearest_relative"))
member_rows = (members.merge(placement[["qseqid", "placement_level"]], on="qseqid")
               .rename(columns={"placement_level": "relation"}))
member_table = (pd.concat([member_rows, near])[["qseqid", "relation"] + MEMBER_COLS]
                .rename(columns={"qseqid": "arg_id", "Ecosystem": "biome_ecosystem",
                                 "Ecosystem Category": "biome_category", "Ecosystem Type": "biome",
                                 "Ecosystem Subtype": "biome_subtype"})
                .sort_values(["arg_id", "global_arg_id"]))
member_table.to_csv(OUT / "arg_global_members.tsv", sep="\t", index=False)

# ---- arg_class_summary.tsv: curated ARGs per sample and drug class --------------------------
def class_row(g):
    fams = g.gene_family.value_counts()
    return pd.Series({
        "n_args": len(g),
        "n_exact_reference_alleles": int((g.allele_match == "exact").sum()),
        "n_gene_families": len(fams),
        "gene_families": "; ".join(f"{f} ({n})" for f, n in sorted(fams.items(), key=lambda kv: (-kv[1], kv[0]))),
        "mechanisms": "; ".join(sorted(g.mechanism.dropna().unique())),
        "n_identical_to_global": int(g.placement_level.isin(["L100", "P100"]).sum()),
        **({"n_args_with_mge_marker": int((g.has_mge_marker == "TRUE").sum())} if "has_mge_marker" in g else {}),
    })


class_cols = ["n_args", "n_exact_reference_alleles", "n_gene_families", "gene_families", "mechanisms",
              "n_identical_to_global"] + (["n_args_with_mge_marker"] if "has_mge_marker" in hits else [])
class_summary = (hits.assign(amr_class=hits.amr_class.fillna("unclassified"))
                 .pipe(lambda d: per_group(d.assign(_k=d.sample_id + "\t" + d.amr_class), "_k", class_row, class_cols)))
class_summary[["sample_id", "amr_class"]] = class_summary._k.str.split("\t", expand=True) if len(class_summary) \
    else pd.DataFrame(columns=["sample_id", "amr_class"])
class_summary = (class_summary[["sample_id", "amr_class"] + class_cols]
                 .sort_values(["sample_id", "n_args", "amr_class"], ascending=[True, False, True]))
class_summary.to_csv(OUT / "arg_class_summary.tsv", sep="\t", index=False)

# ---- Per sample + run summary --------------------------------------------------------------
with open(WORK / "proteins.faa") as fh:
    prot = pd.Series([line[1:].split("|", 1)[0] for line in fh if line.startswith(">")])
per_sample = pd.DataFrame({
    "n_proteins": prot.value_counts(),
    "n_curated_args": hits.groupby("sample_id").size(),
    "n_meeting_catalog_definition": hits[hits.meets_catalog_definition == "TRUE"].groupby("sample_id").size(),
    "n_exact_reference_alleles": hits[hits.allele_match == "exact"].groupby("sample_id").size(),
    "n_excluded_hits": excluded.groupby("sample_id").size(),
    "n_gene_families": hits.groupby("sample_id").gene_family.nunique(),
    "n_drug_classes": hits.groupby("sample_id").amr_class.nunique(),
    "n_identical_to_global": hits[hits.placement_level.isin(["L100", "P100"])].groupby("sample_id").size(),
    "n_no_global_cluster": hits[hits.placement_level.isin(["nearest_relative", "no_global_relative"])]
                           .groupby("sample_id").size(),
})
if "has_mge_marker" in hits:
    per_sample["n_args_with_mge_marker"] = hits[hits.has_mge_marker == "TRUE"].groupby("sample_id").size()
sample_summary = samples.merge(per_sample, how="left", left_on="sample_id", right_index=True)
sample_summary[per_sample.columns] = sample_summary[per_sample.columns].fillna(0).astype(int)
sample_summary.to_csv(OUT / "sample_summary.tsv", sep="\t", index=False)

run_info = json.loads(RUN_INFO.read_text())
placement_counts = hits.placement_level.value_counts()
summary = {
    **run_info,
    "reference": (REF / "PROVENANCE.txt").read_text().splitlines(),
    "warnings": (WORK / "prepare_warnings.txt").read_text().splitlines(),
    "totals": {
        "samples": len(samples),
        "curated_args": len(hits),
        "meeting_catalog_definition": int((hits.meets_catalog_definition == "TRUE").sum()),
        "exact_reference_alleles": int((hits.allele_match == "exact").sum()),
        "excluded_hits": {c: int(n) for c, n in excluded.call.value_counts().items()},
        "placement": {lv: int(placement_counts.get(lv, 0))
                      for lv in LEVELS + ["nearest_relative", "no_global_relative"]},
    },
    "samples": json.loads(sample_summary.to_json(orient="records")),
}
(OUT / "summary.json").write_text(json.dumps(summary, indent=2))

print("Report: {} curated ARGs ({} identical to a reference allele), {} excluded hits, in {} sample(s); placement {}".format(
    summary["totals"]["curated_args"], summary["totals"]["exact_reference_alleles"], len(excluded), len(samples),
    " ".join(f"{k}={v}" for k, v in summary["totals"]["placement"].items())))

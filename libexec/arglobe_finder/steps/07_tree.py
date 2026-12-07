#!/usr/bin/env python3
"""Step 07 (--tree): put every curated ARG into its ARGFAM90 family and build a tree of the
family's proteins with the user's ARG(s) inside.
  1. An ARG identical to an ARGFAM sequence joins its ARGFAM90. Otherwise DIAMOND blastp
     (--sensitive, up to 50 targets) against all ARGFAM sequences (SEQUENCES.tsv): the ARG joins
     the ARGFAM90 of its best hit that has >= 90% identity and covers > 90% of both proteins, the
     ARGFAM90 clustering rule (MMseqs2 --min-seq-id 0.90 -c 0.9 --cov-mode 0).
  2. Per family, with every query ARG of the run that joined it:
     a) the family has an ARGFAM90 tree (trees/<ARGFAM90>.nwk, pruned from the ARGFAM80
        IQ-TREE tree): the ARGs are placed on it, without re-inferring anything.
        MAFFT --add --keeplength into the family's rows of the ARGFAM80 alignment IQ-TREE used
        (families/<ARGFAM80>/aln.trim.faa) -> EPA-ng under that run's model (LG+G4, alpha from
        iq.iqtree) -> gappa graft. The IQ-TREE supports (SH-aLRT/UFBoot) are kept.
     b) no ARGFAM90 tree (< 3 tips, or the parent was not treed): family proteins + ARGs ->
        MAFFT -> FastTree (LG), when there are >= 3 sequences.
Tips are named as in the ARGFAM trees (s_<seq_md5>); the user's ARGs are QUERY_<arg_id>.
Usage: 07_tree.py <work_dir> <out_dir> <threads> <argfam_dir>
Writes OUT/arg_argfam90.tsv and OUT/trees/<ARGFAM90>.nwk, .aln.faa, _tips.tsv
"""
import hashlib, json, os, re, subprocess, sys
from pathlib import Path
import pandas as pd

WORK, OUT, THREADS, ARGFAM = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3], Path(sys.argv[4])
DIAMOND, MAFFT, FASTTREE, EPA, GAPPA = (os.environ.get(k, d) for k, d in
    [("DIAMOND", "diamond"), ("MAFFT", "mafft"), ("FASTTREE", "FastTree"), ("EPA_NG", "epa-ng"), ("GAPPA", "gappa")])
MIN_ID, MIN_COV = 90, 90
TDIR = WORK / "tree"; TDIR.mkdir(exist_ok=True)
(OUT / "trees").mkdir(exist_ok=True)
LOG = open(WORK / "logs" / "07_tree.log", "a")


def run(cmd, stdout=None):
    subprocess.run(cmd, check=True, stdout=stdout or LOG, stderr=LOG)


def read_fasta(path):
    seqs, name = {}, None
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            name = line[1:].split()[0]; seqs[name] = []
        elif name:
            seqs[name].append(line)
    return {k: "".join(v).rstrip("*") for k, v in seqs.items()}


def write_fasta(path, seqs):
    with open(path, "w") as f:
        for k, v in seqs.items():
            f.write(f">{k}\n{v}\n")


tip_name = lambda arg_id: "QUERY_" + re.sub(r"[^A-Za-z0-9_.|-]", "_", arg_id)   # Newick-safe

def place(f90, f80, q, d):
    """Place the query proteins q on the family's IQ-TREE tree.
    Returns ({query tip: like_weight_ratio}, gamma alpha, the family tips present in the tree)."""
    d.mkdir(exist_ok=True)
    tree = ARGFAM / "trees" / f"{f90}.nwk"
    tips = set(re.findall(r"s_[0-9a-f]{32}", tree.read_text()))
    ref = {k: v for k, v in read_fasta(ARGFAM / "families" / f80 / "aln.trim.faa").items() if k in tips}
    write_fasta(d / "ref.faa", ref); write_fasta(d / "q.faa", q)
    with open(d / "all.faa", "w") as fh:
        run([MAFFT, "--quiet", "--keeplength", "--thread", THREADS, "--add", str(d / "q.faa"), str(d / "ref.faa")], stdout=fh)
    write_fasta(d / "qaln.faa", {k: v for k, v in read_fasta(d / "all.faa").items() if k in q})
    alpha = re.search(r"Gamma shape alpha: ([0-9.eE+-]+)", (ARGFAM / "families" / f80 / "iq.iqtree").read_text()).group(1)
    run([EPA, "--redo", "--tree", str(tree), "--ref-msa", str(d / "ref.faa"), "--query", str(d / "qaln.faa"),
         "--model", f"LG+G4{{{alpha}}}", "-w", str(d), "-T", THREADS])
    run([GAPPA, "examine", "graft", "--jplace-path", str(d / "epa_result.jplace"), "--out-dir", str(d),
         "--allow-file-overwriting"])
    jp = json.loads((d / "epa_result.jplace").read_text())
    lwr = jp["fields"].index("like_weight_ratio")
    return ({n: p["p"][0][lwr] for p in jp["placements"] for n in (p.get("n") or [x[0] for x in p.get("nm", [])])},
            alpha, tips)


cols = ["arg_id", "ARGFAM90", "ARGFAM80", "closest_sequence", "pident", "qcov", "scov",
        "family_sequences", "tree_file", "tree_method", "placement_lwr", "tree_note"]
queries = read_fasta(WORK / "place" / "args.faa")
if not queries:
    pd.DataFrame(columns=cols).to_csv(OUT / "arg_argfam90.tsv", sep="\t", index=False)
    print("Tree: no curated ARGs"); sys.exit(0)

seqs = pd.read_csv(ARGFAM / "SEQUENCES.tsv", sep="\t", dtype=str, keep_default_na=False, quoting=3)
seqs["tip"] = "s_" + seqs.seq_md5
release = seqs.release.iloc[0]
write_fasta(TDIR / "argfam.faa", dict(zip(seqs.tip, seqs.sequence)))
run([DIAMOND, "makedb", "--in", str(TDIR / "argfam.faa"), "--db", str(TDIR / "argfam"), "--threads", THREADS])
# Search loosely so unassigned ARGs still report their closest family. --sensitive and up to 50
# targets: --fast with a single target missed the identical ARGFAM sequence (an ARG then fell below
# 90/90/90 against a longer relative) or returned a 90% hit in another family.
run([DIAMOND, "blastp", "--query", str(WORK / "place" / "args.faa"), "--db", str(TDIR / "argfam"),
     "--out", str(TDIR / "hits.tsv"), "--outfmt", "6", "qseqid", "sseqid", "pident", "qcovhsp", "scovhsp", "bitscore",
     "--id", "50", "--query-cover", "50", "--subject-cover", "50", "--max-target-seqs", "50",
     "--sensitive", "--threads", THREADS, "--tmpdir", str(WORK / "tmp")])
hits = pd.read_csv(TDIR / "hits.tsv", sep="\t", header=None,
                   names=["arg_id", "closest_sequence", "pident", "qcov", "scov", "bitscore"], dtype={"arg_id": str})
# An identical ARGFAM sequence (same MD5 as seq_md5) is the ARG's own: it wins whatever DIAMOND reports.
md5_tip = set(seqs.tip)
exact = pd.DataFrame([{"arg_id": a, "closest_sequence": "s_" + hashlib.md5(q.encode()).hexdigest(),
                       "pident": 100.0, "qcov": 100.0, "scov": 100.0, "bitscore": float("inf")}
                      for a, q in queries.items() if "s_" + hashlib.md5(q.encode()).hexdigest() in md5_tip])
hits = pd.concat([exact, hits]) if len(exact) else hits
# Best hit that meets the ARGFAM90 rule; an ARG with none keeps its best hit as the closest family
hits["passes"] = (hits.pident >= MIN_ID) & (hits.qcov > MIN_COV) & (hits.scov > MIN_COV)
hits = (hits.sort_values(["arg_id", "passes", "bitscore", "pident"], ascending=[True, False, False, False])
        .drop_duplicates("arg_id").drop(columns=["passes", "bitscore"]))
fam = seqs.set_index("tip")[["ARGFAM90", "ARGFAM80"]]
res = pd.DataFrame({"arg_id": list(queries)}).merge(hits, how="left", on="arg_id")
res = res.join(fam, on="closest_sequence")
assigned = (res.pident >= MIN_ID) & (res.qcov > MIN_COV) & (res.scov > MIN_COV)
res["tree_file"], res["tree_method"], res["family_sequences"], res["placement_lwr"] = "", "", pd.NA, pd.NA
res["tree_note"] = res.ARGFAM90.map(lambda f: f"no ARGFAM90: closest family {f} below 90/90/90"
                                    if isinstance(f, str) else "no ARGFAM sequence at >= 50% identity and coverage")
# Unassigned: the closest family is kept for information, but is not the ARG's family
res.loc[~assigned, ["ARGFAM90", "ARGFAM80"]] = pd.NA

for f90, grp in res[assigned].groupby("ARGFAM90"):
    members = seqs[seqs.ARGFAM90 == f90]
    q = {tip_name(a): queries[a] for a in grp.arg_id}
    n = len(members) + len(q)
    res.loc[grp.index, "family_sequences"] = len(members)
    f80 = grp.ARGFAM80.iloc[0]
    aln, nwk = OUT / "trees" / f"{f90}.aln.faa", OUT / "trees" / f"{f90}.nwk"
    if all((ARGFAM / x).is_file() for x in [f"trees/{f90}.nwk", f"families/{f80}/aln.trim.faa", f"families/{f80}/iq.iqtree"]):
        d = TDIR / f90
        lwr, alpha, in_tree = place(f90, f80, q, d)
        # Some ARGFAM90 trees lack family members (dropped before IQ-TREE): count and list
        # only the sequences that are in the tree
        dropped = len(members) - int(members.tip.isin(in_tree).sum())
        members = members[members.tip.isin(in_tree)]
        res.loc[grp.index, "family_sequences"] = len(members)
        (d / "epa_result.newick").replace(nwk); (d / "all.faa").replace(aln)
        (d / "epa_result.jplace").replace(OUT / "trees" / f"{f90}.jplace")
        res.loc[grp.index, "placement_lwr"] = grp.arg_id.map(lambda a: lwr.get(tip_name(a)))
        res.loc[grp.index, "tree_method"] = "placement"
        res.loc[grp.index, "tree_note"] = (f"placed with EPA-ng (LG+G4, alpha {alpha}) on the ARGFAM90 IQ-TREE tree "
                                           f"({len(members)} family sequences"
                                           + (f"; {dropped} other family sequences are not in this tree" if dropped else "")
                                           + "); supports SH-aLRT/UFBoot")
    elif n >= 3:
        write_fasta(TDIR / f"{f90}.faa", {**dict(zip(members.tip, members.sequence)), **q})
        with open(aln, "w") as fh:
            run([MAFFT, "--auto", "--thread", THREADS, str(TDIR / f"{f90}.faa")], stdout=fh)
        with open(nwk, "w") as fh:
            run([FASTTREE, "-lg", "-quiet", str(aln)], stdout=fh)
        res.loc[grp.index, "tree_method"] = "de_novo"
        res.loc[grp.index, "tree_note"] = (f"family has no ARGFAM90 tree: FastTree LG on MAFFT alignment, {n} tips "
                                           f"({len(q)} query); supports are FastTree local supports")
    else:
        res.loc[grp.index, "tree_note"] = f"no tree: {n} sequences (a tree needs 3)"; continue
    tips = members[["tip", "seq_md5", "variant_99", "hits", "samples", "studies", "top_biome",
                    "top_genus", "top_mobility", "year_min", "year_max"]].assign(is_query=False, arg_id="")
    tips = pd.concat([pd.DataFrame({"tip": list(q), "is_query": True, "arg_id": list(grp.arg_id)}), tips])
    tips.insert(1, "ARGFAM90", f90); tips.insert(2, "release", release)
    tips.to_csv(OUT / "trees" / f"{f90}_tips.tsv", sep="\t", index=False)
    res.loc[grp.index, "tree_file"] = f"trees/{f90}.nwk"

res["release"] = release
res[cols + ["release"]].to_csv(OUT / "arg_argfam90.tsv", sep="\t", index=False)
# Tree totals into summary.json (written by step 06)
summ_path = OUT / "summary.json"
if summ_path.is_file():
    summ = json.loads(summ_path.read_text())
    summ.setdefault("totals", {})["tree"] = {
        "argfam_release": release,
        "assigned_to_argfam90": int(assigned.sum()),
        "placed_on_argfam90_tree": int((res.tree_method == "placement").sum()),
        "de_novo_tree": int((res.tree_method == "de_novo").sum()),
        "no_tree": int((res.tree_method == "").sum()),
        "families_with_tree": int(res.loc[res.tree_file != "", "ARGFAM90"].nunique()),
    }
    summ_path.write_text(json.dumps(summ, indent=2))
print(f"Tree: {assigned.sum()} of {len(res)} ARGs in an ARGFAM90 ({release}); "
      f"{(res.tree_method == 'placement').sum()} placed on an ARGFAM90 tree, {(res.tree_method == 'de_novo').sum()} in a de novo tree")

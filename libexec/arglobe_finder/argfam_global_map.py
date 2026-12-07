#!/usr/bin/env python3
"""Map every global ARGlobe ARG to its ARGFAM family, for make-argfam-db -g.

Usage: argfam_global_map.py <global_args_proteins.faa> <SEQUENCES.tsv> <out GLOBAL_ARGS.tsv>
  global_args_proteins.faa  one protein per global ARG, header = its ARGlobe accession (ARGL...)
Each protein is matched to the ARGFAM protein with the same sequence (MD5 of the sequence
without a trailing stop, the seq_md5 of SEQUENCES.tsv). Writes release, arg_id, seq_md5,
ARGFAM90, ARGFAM80; stops if any global ARG has no ARGFAM sequence, because ARGFAM was built
from exactly these proteins and a miss means the two do not belong together.
"""
import hashlib
import sys

faa, seqs_tsv, out = sys.argv[1:4]

fam = {}
release = ""
with open(seqs_tsv) as fh:
    head = fh.readline().rstrip("\n").split("\t")
    i_rel, i_md5, i_80, i_90 = (head.index(c) for c in ("release", "seq_md5", "ARGFAM80", "ARGFAM90"))
    for line in fh:
        f = line.rstrip("\n").split("\t")
        fam[f[i_md5]] = (f[i_90], f[i_80])
        release = f[i_rel]


def records(path):
    name, parts = None, []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                if name:
                    yield name, "".join(parts)
                name, parts = line[1:].split()[0], []
            elif line:
                parts.append(line)
    if name:
        yield name, "".join(parts)


n, missing = 0, []
with open(out, "w") as fo:
    fo.write("release\targ_id\tseq_md5\tARGFAM90\tARGFAM80\n")
    for arg_id, seq in records(faa):
        md5 = hashlib.md5(seq.rstrip("*").encode()).hexdigest()
        if md5 not in fam:
            missing.append(arg_id)
            continue
        fo.write(f"{release}\t{arg_id}\t{md5}\t{fam[md5][0]}\t{fam[md5][1]}\n")
        n += 1
if missing:
    sys.exit(f"ERROR: {len(missing)} global ARGs have no ARGFAM sequence (e.g. {', '.join(missing[:3])}): "
             f"the proteins and the ARGFAM release {release} do not belong together")
print(f"GLOBAL_ARGS.tsv: {n} global ARGs in {len({v[0] for v in fam.values()})} ARGFAM90 families ({release})")

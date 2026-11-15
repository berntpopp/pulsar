#!/usr/bin/env python3
"""Score the records that differ between two BAMs (samdiff.sh output) against truth_reads.tsv:
records whose (chrom, pos, CIGAR) equals the simulator truth, old (<) vs new (>).
    python3 -I sdscore.py <diff> <sim_sample_dir>"""
import sys
diff, sim = sys.argv[1:3]
recs = {"<": [], ">": []}
for line in open(diff):
    if line[:1] in recs:
        f = line[2:].rstrip("\n").split("\t")
        recs[line[0]].append((f[0], int(f[1]), f[2], int(f[3]), f[5]))
names = {r[0] for v in recs.values() for r in v}
truth = {}
with open(f"{sim}/truth_reads.tsv") as fh:
    hdr = fh.readline().rstrip("\n").split("\t")
    for line in fh:
        q = line.split("\t", 1)[0]
        if q in names:
            r = dict(zip(hdr, line.rstrip("\n").split("\t")))
            truth[q] = r
def ok(q, flag, chrom, pos, cig):
    t = truth.get(q)
    if t is None or chrom != t["chrom"]:
        return False
    m = "r1" if flag & 0x40 else "r2"
    return pos == int(t[f"{m}_pos_0b"]) + 1 and cig == t[f"{m}_cigar"]
print(diff, *(f"{k}:{sum(ok(*r) for r in v)}/{len(v)}" for k, v in recs.items()))

"""Review #5: per read, main vs fix primary SAM record. sam_ident.py <main.sam> <fix.sam>
-> reads, switched (other chrom/strand or no overlap), and of the rest: identical / MAPQ only / other fields."""
import re
import sys
from collections import Counter

CIG = re.compile(r"(\d+)([MIDNSHP=X])")


def prim(p):
    out = {}
    for l in open(p):
        if l[0] == "@":
            continue
        f = l.rstrip("\n").split("\t")
        if int(f[1]) & 0x900:
            continue
        end = int(f[3]) + sum(int(n) for n, op in CIG.findall(f[5]) if op in "MDN=X")
        out[f[0]] = (f, int(f[3]), end)
    return out


a, b = prim(sys.argv[1]), prim(sys.argv[2])
t = Counter()
for q, (fa, sa, ea) in a.items():
    fb, sb, eb = b[q]
    if fa[2] != fb[2] or (int(fa[1]) & 0x14) != (int(fb[1]) & 0x14) or not (sa < eb and sb < ea):
        t["switched / other locus"] += 1
    elif fa == fb:
        t["identical"] += 1
    elif fa[:4] + fa[5:] == fb[:4] + fb[5:]:
        t["MAPQ only"] += 1
    else:
        ta = {x[:2]: x for x in fa[11:]}
        tb = {x[:2]: x for x in fb[11:]}
        diff = [n for n, i in (("POS", 3), ("FLAG", 1), ("CIGAR", 5)) if fa[i] != fb[i]]
        diff += sorted(k for k in set(ta) | set(tb) if ta.get(k) != tb.get(k))
        t["other: " + "+".join(diff or ["SEQ/QUAL"])] += 1
print(sys.argv[2], len(a), dict(sorted(t.items())))

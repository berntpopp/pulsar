"""Compare a fix binary's subset placements with main's. cmp2.py <plat> <main dir> <fix dir> <nr>
-> per set x gene class: reads, called (main -> fix), +gained / -lost, processed-pseudogene placements, other-locus."""
import sys
from pathlib import Path

plat, dm, df, nr = sys.argv[1], Path(sys.argv[2]), Path(sys.argv[3]), sys.argv[4]
CALLED = "junction called (subset run)"


def cls(p):
    return {f[0]: (f[1], f[2], f[3]) for f in (l.rstrip("\n").split("\t") for l in open(p))}


for set_ in ("truth", "ctrl"):
    a = cls(dm / f"{plat}.{set_}.nr{nr}.base.class.tsv")
    b = cls(df / f"{plat}.{set_}.nr{nr}.base.class.tsv")
    for g in ("gene absent", "gene in aligner.gtf"):
        qs = [q for q in a if a[q][0] == g]
        ca, cb = sum(a[q][2] == CALLED for q in qs), sum(b[q][2] == CALLED for q in qs)
        gain = sum(a[q][2] != CALLED and b[q][2] == CALLED for q in qs)
        lost = sum(a[q][2] == CALLED and b[q][2] != CALLED for q in qs)
        ps = sum("pseudogene" in a[q][2] for q in qs), sum("pseudogene" in b[q][2] for q in qs)
        ol = sum(a[q][1].startswith("(a)") for q in qs), sum(b[q][1].startswith("(a)") for q in qs)
        print(f"| {plat} | nr{nr} | {set_} | {g} | {len(qs)} | {ca} -> {cb} | +{gain} | -{lost} | "
              f"{ps[0]} -> {ps[1]} | {ol[0]} -> {ol[1]} |")

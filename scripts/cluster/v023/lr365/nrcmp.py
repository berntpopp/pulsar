"""Item 6: neutral_rank on vs off (base arms). nrcmp.py <plat> <dir> [arm=base] -> reads whose class changes
between nr0 and nr1, by gene class and destination kind."""
import sys
from collections import Counter
from pathlib import Path

plat, d = sys.argv[1], Path(sys.argv[2])
arm = sys.argv[3] if len(sys.argv) > 3 else "base"
CALLED = "junction called (subset run)"


def cls(p):
    return {f[0]: (f[1], f[2], f[3]) for f in (l.rstrip("\n").split("\t") for l in open(p))}


for set_ in ("ctrl", "truth"):
    a, b = cls(d / f"{plat}.{set_}.nr0.{arm}.class.tsv"), cls(d / f"{plat}.{set_}.nr1.{arm}.class.tsv")
    t = Counter()
    for q in a:
        x, y = a[q], b[q]
        if (x[2] == CALLED) != (y[2] == CALLED):
            way = "nr1 gains" if y[2] == CALLED else "nr1 loses"
            to = y if way == "nr1 loses" else x
            t[(x[0], way, f"{to[1]}: {to[2]}")] += 1
    print(f"\n#### {plat} {set_} ({arm}) nr0 -> nr1, n={len(a)}\n\n| gene | change | nr-loser placement | reads |\n|---|---|---|---|")
    for k, v in sorted(t.items(), key=lambda x: (x[0][0], x[0][1], -x[1])):
        print(f"| {k[0]} | {k[1]} | {k[2]} | {v} |")

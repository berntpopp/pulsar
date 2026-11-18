"""Cost-gap distribution of arbiter switches (base -> alt when alt cost is strictly lower).
margin.py <plat> <dir> <base arm> <alt arm>  -> per set: gap bins x (gain, loss, other)"""
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from nm_arb import CALLED, INF, cls, prim  # noqa: E402

plat, d, base, alt = sys.argv[1], Path(sys.argv[2]), sys.argv[3], sys.argv[4]
for set_ in ("truth", "ctrl"):
    cb, ca = prim(d / f"{plat}.{set_}.{base}.sam"), prim(d / f"{plat}.{set_}.{alt}.sam")
    kb, ka = cls(d / f"{plat}.{set_}.{base}.class.tsv"), cls(d / f"{plat}.{set_}.{alt}.class.tsv")
    t = Counter()
    for q in kb:
        x, y = cb.get(q, INF), ca.get(q, INF)
        if y >= x or x >= INF:
            continue
        gap = x - y
        rel = 100 * gap / max(1, x)
        b = "1" if gap <= 1 else "2-3" if gap <= 3 else "4-10" if gap <= 10 else ">10"
        r = "<5%" if rel < 5 else "5-20%" if rel < 20 else ">=20%"
        o = "gain" if ka[q][2] == CALLED and kb[q][2] != CALLED else (
            "loss" if kb[q][2] == CALLED and ka[q][2] != CALLED else "other")
        t[(kb[q][0], b, r, o)] += 1
    print(f"\n{plat} {set_} {base}->{alt}")
    for k, v in sorted(t.items()):
        print(" ", k, v)

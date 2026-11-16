"""#367: evaluate q-selection rules on scores.tsv (score.py) + gd.json (prep.py).

Usage: python rules.py <qsel dir> (reads scores_c*.tsv). Regret = AUPRC(best q on the real truth) - AUPRC(rule's q).
Runtime of a search rule = sum of its fits' wall times on the injected copy.
"""
import json, sys
from collections import defaultdict

Q = sys.argv[1]
S = defaultdict(dict)  # (cohort, mode) -> q -> row
import glob
for line in (l for p in sorted(glob.glob(f"{Q}/scores_c*.tsv")) for l in open(p)):
    f = line.rstrip("\n").split("\t")
    if f[0] == "cohort":
        h = f
        continue
    r = dict(zip(h, f))
    S[(r["cohort"], r["mode"])][int(r["q"])] = r
GRID = [2, 3, 4, 5, 6, 7, 8, 10, 12, 15, 20, 30]


def search(inj, cands):
    cands = [q for q in cands if q in inj]
    best = max(cands, key=lambda q: (float(inj[q]["auprc"]), -q))
    return best, sum(float(inj[q]["wall_s"]) for q in cands)


def coarse_refine(inj, coarse):
    c, _ = search(inj, coarse)
    i = GRID.index(c)
    cands = sorted(set(coarse) | {GRID[j] for j in (i - 1, i + 1) if 0 <= j < len(GRID)})
    return search(inj, cands)


def climb(inj, start):
    """Evaluate start and its grid neighbours; step towards the better one until no gain."""
    i = min(range(len(GRID)), key=lambda j: abs(GRID[j] - start))
    seen = {}
    def f(j):
        if j not in seen:
            seen[j] = float(inj[GRID[j]]["auprc"])
        return seen[j]
    while True:
        nb = [j for j in (i - 1, i + 1) if 0 <= j < len(GRID)]
        j = max(nb, key=f)
        if f(j) <= f(i):
            break
        i = j
    return GRID[i], sum(float(inj[GRID[j]]["wall_s"]) for j in seen)


def rules(c, n, inj):
    gd = max(json.load(open(f"{Q}/{c}/gd.json"))["gd_rank"], 1)
    out = {"a n/5": (min(max(n // 5, 5), 20), 0.0), "b GD": (gd, 0.0), "q7 fixed": (7, 0.0)}
    if inj:
        out["c inj grid(12)"] = search(inj, GRID)
        out["d1 inj 2..10"] = search(inj, [q for q in GRID if q <= 10])
        out["d2 inj coarse{3,6,10,20}+-1"] = coarse_refine(inj, [3, 6, 10, 20])
        out["d3 inj GD+-2"] = search(inj, [q for q in range(gd - 2, gd + 3) if q >= 2])
        out["d4 inj {4,7,10}"] = search(inj, [4, 7, 10])
        out["d5 inj GD+-1"] = search(inj, [q for q in range(gd - 1, gd + 2) if q >= 2])
        out["d6 inj hill-climb from GD"] = climb(inj, max(gd, 2))
    return out


rows = []
for (c, mode), real in sorted(S.items(), key=lambda x: int(x[0][0][1:])):
    if mode != "real":
        continue
    n = int(next(iter(real.values()))["n"])
    best = max(real, key=lambda q: float(real[q]["auprc"]))
    ab = float(real[best]["auprc"])
    for inj_mode in sorted(m for (cc, m) in S if cc == c and m != "real") or [None]:
        inj = S.get((c, inj_mode), {})
        for name, (q, rt) in rules(c, n, inj).items():
            a = float(real[q]["auprc"]) if q in real else float("nan")
            rows.append((c, n, inj_mode, name, q, a, ab - a, rt, best, ab))
print("cohort\tn\tinj\trule\tq\tauprc\tregret\tsearch_wall_s\tbest_q\tbest_auprc")
for r in rows:
    print("\t".join(f"{v:.4f}" if isinstance(v, float) else str(v) for v in r))
print("\n# mean / max regret per rule (inj1 rows, one per cohort)")
agg = defaultdict(list)
for r in rows:
    if r[2] in ("inj1", None):
        agg[r[3]].append(r[6])
for k, v in agg.items():
    print(f"{k}\tmean {sum(v) / len(v):.4f}\tmax {max(v):.4f}\tn {len(v)}")

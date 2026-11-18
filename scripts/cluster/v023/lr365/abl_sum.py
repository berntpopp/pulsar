"""Ablation summary. abl_sum.py <plat> <dir>: per neutral_rank setting and arm, case reads in class (a) of that
setting's base arm that reach the true locus / call the junction, and control reads correct in the base arm that
lose the junction / move to another locus."""
import sys
from pathlib import Path

plat, d = sys.argv[1], Path(sys.argv[2])
CALLED = "junction called (subset run)"


def load(set_, nr, arm):
    p = d / f"{plat}.{set_}.nr{nr}.{arm}.class.tsv"
    if not p.exists():
        return None
    return {f[0]: (f[1], f[2], f[3]) for f in (l.rstrip("\n").split("\t") for l in open(p))}


print(f"\n### {plat}\n\n| nr | arm | gene | case (a) in base | (a) -> true locus | (a) -> junction called "
      "| case total called | ctrl correct in base | ctrl lost junction | ctrl -> other locus |\n"
      "|---|---|---|---|---|---|---|---|---|---|")
for nr in ("1", "0"):
    cb, kb = load("truth", nr, "base"), load("ctrl", nr, "base")
    for arm in ("base", "i", "ii", "iii"):
        c, k = load("truth", nr, arm), load("ctrl", nr, arm)
        if not (c and k and cb and kb):
            continue
        for g in ("gene absent", "gene in aligner.gtf"):
            a0 = [q for q, v in cb.items() if v[0] == g and v[1].startswith("(a)")]
            mv = sum(c[q][1].startswith("(b)") for q in a0)
            cl = sum(c[q][2] == CALLED for q in a0)
            tot = sum(v[0] == g and v[2] == CALLED for v in c.values())
            ok = [q for q, v in kb.items() if v[0] == g and v[2] == CALLED]
            lost = sum(k[q][2] != CALLED for q in ok)
            away = sum(k[q][1].startswith("(a)") for q in ok)
            print(f"| {nr} | {arm} | {g} | {len(a0)} | {mv} | {cl} | {tot} | {len(ok)} | {lost} | {away} |")

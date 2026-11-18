"""Offline policy check: per read keep the first arm's primary unless another arm's primary has a strictly lower
cost (NM + soft-clipped bases; first strict minimum wins).
  nm_arb.py <plat> <dir> <arm> [<arm> ...]   arm = nr<0|1>.<base|i|ii|iii>   -> effect vs the first arm"""
import re
import sys
from pathlib import Path

CALLED = "junction called (subset run)"
INF = 10**9


def prim(sam):
    out = {}
    for l in open(sam):
        if l[0] == "@":
            continue
        f = l.rstrip("\n").split("\t")
        if int(f[1]) & 0x900:
            continue
        if int(f[1]) & 4:
            out[f[0]] = INF
            continue
        nm = next((int(t[5:]) for t in f[11:] if t.startswith("NM:i:")), 0)
        out[f[0]] = nm + sum(int(n) for n, op in re.findall(r"(\d+)([SH])", f[5]))
    return out


def cls(p):
    return {f[0]: (f[1], f[2], f[3]) for f in (l.rstrip("\n").split("\t") for l in open(p))}


if __name__ == "__main__":
    plat, d, arms = sys.argv[1], Path(sys.argv[2]), sys.argv[3:]
    for set_ in ("truth", "ctrl"):
        cost = [prim(d / f"{plat}.{set_}.{a}.sam") for a in arms]
        kl = [cls(d / f"{plat}.{set_}.{a}.class.tsv") for a in arms]
        for g in ("gene absent", "gene in aligner.gtf"):
            qs = [q for q in kl[0] if kl[0][q][0] == g]
            pick = {}
            for q in qs:
                best = 0
                for i in range(1, len(arms)):
                    if cost[i].get(q, INF) < cost[best].get(q, INF):
                        best = i
                pick[q] = kl[best][q]
            base = sum(kl[0][q][2] == CALLED for q in qs)
            lost = sum(kl[0][q][2] == CALLED and pick[q][2] != CALLED for q in qs)
            gained = sum(kl[0][q][2] != CALLED and pick[q][2] == CALLED for q in qs)
            pseudo = sum("pseudogene" in pick[q][2] for q in qs), sum("pseudogene" in kl[0][q][2] for q in qs)
            print(f"| {plat} | {'+'.join(arms)} | {set_} | {g} | {len(qs)} | {base} | +{gained} | -{lost} | "
                  f"{pseudo[1]} -> {pseudo[0]} |")

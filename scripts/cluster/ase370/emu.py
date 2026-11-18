"""Emulate PULSAR's phased gene ASE on GATK ASEReadCounter site counts (panel arm), two site->gene rules:
exon: every gene with an exon over the site (--ase-overlap all); span: every gene whose span covers it.
Per phase block: best site per 300-bp window, summed; beta-binomial rho 0.005 two-sided; depth >= 5; BH.
Scored with the B7 rules (recall per event kind, precision vs skewed|event genes)."""
import bisect
import functools
import sys
from collections import defaultdict
from pathlib import Path
sys.path.insert(0, "/data/cephfs-1/scratch/groups/scholl/users/poppb_c/b7/scripts/score")
import b7lib as L
import numpy as np
from scipy.stats import betabinom

B = Path("/data/cephfs-1/scratch/groups/scholl/users/poppb_c/b7")
SIM = B / "sim/sr/sim"
RHO = 0.005
A = 0.5 * (1 - RHO) / RHO
nsamp = int(sys.argv[1]) if len(sys.argv) > 1 else 100

ex = defaultdict(list)  # chrom -> [(start0, end0, gene)]
span = {}
for l in open(SIM / "cohort/aligner.gtf"):
    if l[0] == "#":
        continue
    f = l.split("\t")
    if f[2] != "exon":
        continue
    g = L.gid(f[8].split('gene_id "')[1].split('"')[0])
    s, e = int(f[3]) - 1, int(f[4])
    ex[f[0]].append((s, e, g))
    a, b = span.get((f[0], g), (s, e))
    span[(f[0], g)] = (min(a, s), max(b, e))
spans = defaultdict(list)
for (c, g), (s, e) in span.items():
    spans[c].append((s, e, g))
idx = {}
for name, d in (("exon", ex), ("span", spans)):
    idx[name] = {}
    for c, v in d.items():
        v.sort()
        mx, run = [], 0
        for s, e, _ in v:
            run = max(run, e)
            mx.append(run)
        idx[name][c] = (v, [s for s, _, _ in v], mx)


def genes_at(rule, c, p0):
    v = idx[rule].get(c)
    if v is None:
        return set()
    iv, starts, mx = v
    i = bisect.bisect_right(starts, p0) - 1
    out = set()
    while i >= 0 and mx[i] > p0:
        s, e, g = iv[i]
        if s <= p0 < e:
            out.add(g)
        i -= 1
    return out


@functools.lru_cache(maxsize=None)
def pval(k, n):
    ks = np.arange(n + 1)
    pm = betabinom.pmf(ks, n, A, A)
    return float(min(1.0, pm[pm <= pm[k] * (1 + 1e-7)].sum()))


def gene_counts(sites):
    sites.sort(key=lambda x: (x[0], -(x[1] + x[2])))
    t1 = t2 = i = 0
    while i < len(sites):
        anchor, best = sites[i][0], sites[i]
        i += 1
        while i < len(sites) and sites[i][0] < anchor + 300:
            x = sites[i]
            if (x[1] + x[2], abs(x[1] - x[2])) > (best[1] + best[2], abs(best[1] - best[2])):
                best = x
            i += 1
        t1, t2 = t1 + best[1], t2 + best[2]
    return t1, t2


ev = [e for e in L.read_tsv(SIM / "cohort/truth_sample_events.tsv")
      if e["kind"] in ("monoallelic", "allelic_imbalance", "ptc_nmd")]
by_kind = defaultdict(set)
for e in ev:
    by_kind[e["kind"]].add((e["sample_id"], L.gid(e["gene_id"])))
samples = [r["sample_id"] for r in L.read_tsv(SIM / "cohort/samples.tsv")]
samples = sorted(set(samples[:nsamp]) | {s for s, _ in set().union(*by_kind.values())})
calls = {"exon": set(), "span": set()}
skewed = set()
for s in samples:
    for r in L.read_tsv(SIM / s / "truth_ase.tsv"):
        if r["is_skewed"].lower() == "true":
            skewed.add((s, L.gid(r["gene_id"])))
    phase = L.read_phased_hets(B / f"runs/gatk_ase/sr/{s}/het.vcf.gz")
    per = {"exon": defaultdict(list), "span": defaultdict(list)}
    for r in L.read_tsv(B / f"runs/gatk_ase/sr/{s}/ase.tsv"):
        k = (r["contig"], int(r["position"]))
        if k not in phase:
            continue
        ref, alt = int(r["refCount"]), int(r["altCount"])
        h1, h2 = (alt, ref) if phase[k] else (ref, alt)
        for rule in per:
            for g in genes_at(rule, k[0], k[1] - 1):
                per[rule][g].append((k[1], h1, h2))
    for rule, d in per.items():
        gs, ps = [], []
        for g, st in d.items():
            a, b = gene_counts(st)
            if a + b >= 5:
                gs.append(g)
                ps.append(pval(a, a + b))
        calls[rule] |= {(s, g) for g, q in zip(gs, L.bh(ps)) if q < 0.05}
for rule, c in calls.items():
    m = L.ase_metrics(c, dict(by_kind), skewed)
    print(rule, m["calls"], f"precision={m['precision']:.3f}", {k: round(v, 3) for k, v in m["recall"].items()},
          "AI hit:", sorted(e for s, e in [(x, y) for x, y in by_kind["allelic_imbalance"]] if (s, e) in c))

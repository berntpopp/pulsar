"""#367 q-selection study: build cohorts, Gavish-Donoho rank, injected-outlier copies.

Usage: python prep.py <out_dir> <cohort_id>
  cohort 0 = all 100 B7 SR samples; 1..9 = N in (30, 50, 70) x seed in (1, 2, 3).
Writes <out>/c<id>/{samples.txt, gd.json, inj<k>/<S>.genes.tsv, inj<k>/truth.tsv}.
Filter and size factors mirror pulsar's quant_outrider (median raw >= 10; median-of-ratios over
all-positive genes). Injection (our spec after Brechtmann 2018): frequency 1e-2 over tested cells,
|z| ~ LogNormal(ln 3, ln 1.6), random sign, x' = mean_g + z * sd_g of x = ln((k+1)/s),
k' = round(s * exp(x') - 1) clipped to [0, 10 * max_g k]; numpy PCG64 seeds are recorded.
"""
import json, os, sys
import numpy as np

B = "/data/cephfs-1/scratch/groups/scholl/users/poppb_c/b7"
R = B + "/runs/cnt368_rdu/sr"
GRID_N = [(30, 1), (30, 2), (30, 3), (50, 1), (50, 2), (50, 3), (70, 1), (70, 2), (70, 3)]
INJ_SEEDS = {0: [1, 2]}  # extra injection seed on the full cohort to see injection noise


def samples_for(cid):
    all_s = [l.split("\t")[0] for l in open(B + "/sim/sr/sim/cohort/samples.tsv").read().splitlines()[1:]]
    if cid == 0:
        return all_s, 100, 0
    n, seed = GRID_N[cid - 1]
    rng = np.random.default_rng([n, seed])
    return sorted(rng.choice(all_s, n, replace=False).tolist()), n, seed


def read_counts(samples):
    per = []
    for s in samples:
        lines = open(f"{R}/{s}/{s}.genes.tsv").read().splitlines()
        h = lines[0].split("\t")
        gi, ri = h.index("gene_id"), h.index("raw_fragments")
        per.append({l.split("\t")[gi]: float(l.split("\t")[ri]) for l in lines[1:]})
    genes = sorted(set().union(*per))  # union; a gene absent from a sample counts 0 (as pulsar)
    present = np.array([[g in d for d in per] for g in genes])
    return genes, np.array([[d.get(g, 0.0) for d in per] for g in genes]), present  # genes x samples


def gd_rank(x):
    """Gavish-Donoho 2014 optimal hard threshold, unknown noise: tau = omega(beta) * median sv."""
    xc = x - x.mean(axis=1, keepdims=True)
    sv = np.linalg.svd(xc, compute_uv=False)
    m, n = xc.shape
    beta = min(m, n) / max(m, n)
    omega = 0.56 * beta**3 - 0.95 * beta**2 + 1.82 * beta + 1.43
    sv_eff = sv[: min(m, n) - 1]  # centring removes one dimension
    tau = omega * np.median(sv_eff)
    return int((sv_eff > tau).sum()), float(omega), [float(v) for v in sv_eff[:40]], float(tau)


def main():
    out, cid = sys.argv[1], int(sys.argv[2])
    samples, n, seed = samples_for(cid)
    d = f"{out}/c{cid}"
    os.makedirs(d, exist_ok=True)
    open(f"{d}/samples.txt", "w").write("\n".join(samples) + "\n")
    genes, k, present = read_counts(samples)
    keep = np.median(k, axis=1) >= 10
    kk = k[keep]
    pos = kk[(kk > 0).all(axis=1)]
    lg = np.log(pos)
    sf = np.exp(np.median(lg - lg.mean(axis=1, keepdims=True), axis=0))
    x = np.log((kk + 1) / sf)
    rank, omega, sv, tau = gd_rank(x)
    json.dump(dict(cohort=cid, n=n, seed=seed, genes_tested=int(keep.sum()), gd_rank=rank,
                   omega=omega, tau=tau, sv=sv), open(f"{d}/gd.json", "w"), indent=1)
    print(cid, n, seed, "tested", int(keep.sum()), "GD rank", rank, flush=True)
    idx = np.flatnonzero(keep)
    row = {g: i for i, g in enumerate(genes)}
    mu, sd = x.mean(axis=1), x.std(axis=1, ddof=1)
    for inj in INJ_SEEDS.get(cid, [1]):
        rng = np.random.default_rng([n, seed, 367, inj])
        hit = rng.random(x.shape) < 1e-2
        z = rng.lognormal(np.log(3), np.log(1.6), x.shape) * rng.choice([-1.0, 1.0], x.shape)
        new = np.round(sf * np.exp(mu[:, None] + z * sd[:, None]) - 1)
        new = np.clip(new, 0, 10 * kk.max(axis=1, keepdims=True))
        hit &= (new != kk) & present[keep]  # absent rows (count 0) are not written back
        k2 = k.copy()
        k2[idx] = np.where(hit, new, kk)
        di = f"{d}/inj{inj}"
        os.makedirs(di, exist_ok=True)
        with open(f"{di}/truth.tsv", "w") as fh:
            fh.write("sample_id\tgene_id\tz\n")
            for gi, sj in zip(*np.nonzero(hit)):
                fh.write(f"{samples[sj]}\t{genes[idx[gi]]}\t{z[gi, sj]:.4f}\n")
        for j, s in enumerate(samples):
            lines = open(f"{R}/{s}/{s}.genes.tsv").read().splitlines()
            h = lines[0].split("\t")
            gi, ri = h.index("gene_id"), h.index("raw_fragments")
            with open(f"{di}/{s}.genes.tsv", "w") as fh:
                fh.write(lines[0] + "\n")
                for l in lines[1:]:
                    f = l.split("\t")
                    f[ri] = str(int(k2[row[f[gi]], j]))
                    fh.write("\t".join(f) + "\n")
        print(cid, "inj", inj, "cells", int(hit.sum()), flush=True)


main()

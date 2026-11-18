#!/usr/bin/env python3
"""#368: per-gene agreement of PULSAR gene counts with featureCounts (B7 SR, -p --countReadPairs -s 2,
no -O / -M: ambiguous and multi-mapped pairs dropped) for each arm over every sample.
Per sample, over genes with featureCounts >= 10: Pearson r of log2(c + 1) and the fraction with
|PULSAR - FC| / FC > 0.05; reported as the median over samples, plus pooled totals.
usage: fc_concord.py <arm> [<arm> ...]   (arm = runs/<arm>/sr/<s>/<s>.genes.tsv)"""
import csv
import math
import statistics as st
import sys

B = "/data/cephfs-1/scratch/groups/scholl/users/poppb_c/b7"
SAMPLES = f"{B}/sim/sr/sim/cohort/samples.tsv"


def tsv(p):
    with open(p) as f:
        yield from csv.DictReader(f, delimiter="\t")


def pearson(x, y):
    mx, my = st.fmean(x), st.fmean(y)
    sxy = sum((a - mx) * (b - my) for a, b in zip(x, y))
    sxx = sum((a - mx) ** 2 for a in x)
    syy = sum((b - my) ** 2 for b in y)
    return sxy / math.sqrt(sxx * syy)


def main():
    ids = [r["sample_id"] for r in tsv(SAMPLES)]
    fc = {s: {r["gene_id"]: int(r["count"]) for r in tsv(f"{B}/runs/featurecounts/sr/{s}/genes.tsv")} for s in ids}
    print("arm\tsamples\tmedian_r_log2\tmedian_frac_diff_gt5pct\tpooled_pulsar/fc\tgenes_fc>=10")
    for arm in sys.argv[1:]:
        rs, fr, tp, tf, ng = [], [], 0, 0, 0
        for s in ids:
            p = {r["gene_id"]: int(r["raw_fragments"]) for r in tsv(f"{B}/runs/{arm}/sr/{s}/{s}.genes.tsv")}
            genes = sorted(g for g, c in fc[s].items() if c >= 10)
            x = [math.log2(p.get(g, 0) + 1) for g in genes]
            y = [math.log2(fc[s][g] + 1) for g in genes]
            rs.append(pearson(x, y))
            fr.append(sum(abs(p.get(g, 0) - fc[s][g]) > 0.05 * fc[s][g] for g in genes) / len(genes))
            tp += sum(p.values())
            tf += sum(fc[s].values())
            ng += len(genes)
        print(f"{arm}\t{len(ids)}\t{st.median(rs):.5f}\t{st.median(fr):.4f}\t{tp / tf:.4f}\t{ng // len(ids)}")


main()

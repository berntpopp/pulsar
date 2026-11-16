"""#367 q-selection study: score every (cohort, mode, q) run.

Usage: python score.py <qsel dir> <cohort id>  -> <qsel>/scores_c<id>.tsv
real: B7 truth outliers of the cohort's samples (private-event cells excluded, as the B7 scorer);
inj<k>: the injected cells are the positives, everything else (real outliers included) negative.
AUPRC: step-wise over p tie groups, untested positives ranked last (= b7lib / lib367.R).
BH/BY per sample at FDR 0.1 from the run's p values; FP at matched recall 0.140.
"""
import glob, os, re, sys
import numpy as np

B = "/data/cephfs-1/scratch/groups/scholl/users/poppb_c/b7"
SIM = B + "/sim/sr/sim/cohort"


def gid(g):
    return re.sub(r"\.\d+(?=(_PAR_Y)?$)", "", g)


def rows(path):
    lines = open(path).read().splitlines()
    h = lines[0].split("\t")
    return [dict(zip(h, l.split("\t"))) for l in lines[1:] if l]


def auprc(score, y, npos):
    o = np.argsort(-score, kind="stable")
    s, yy = score[o], y[o]
    last = np.append(np.abs(np.diff(s)) > 1e-12, True)
    last[:-1] &= ~(np.isinf(s[:-1]) & np.isinf(s[1:]))
    tp, fp = np.cumsum(yy)[last], np.cumsum(~yy)[last]
    r = tp / npos
    return float(np.clip(np.sum(np.diff(np.append(0, r)) * tp / (tp + fp)), 0, 1))


def adjust(p, by):
    m = len(p)
    o = np.argsort(p, kind="stable")
    c = np.sum(1.0 / np.arange(1, m + 1)) if by else 1.0
    q = p[o] * m * c / np.arange(1, m + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(m)
    out[o] = np.minimum(q, 1)
    return out


def score(path, truth, excl):
    d = rows(path)
    keys = [(r["sample"], gid(r["gene_id"])) for r in d]
    p = np.array([float(r["p_value"]) for r in d])
    p[np.isnan(p)] = 1.0
    keep = np.array([k not in excl or k in truth for k in keys])
    keys = [k for k, kp in zip(keys, keep) if kp]
    p = p[keep]
    y = np.array([k in truth for k in keys])
    unt = len(truth - set(keys))
    s = np.append(-np.log10(np.maximum(p, 1e-300)), np.full(unt, -np.inf))
    out = dict(auprc=auprc(s, np.append(y, np.ones(unt, bool)), len(truth)))
    samp = np.array([k[0] for k in keys])
    for name, by in (("bh", False), ("by", True)):
        q = np.ones(len(p))
        for sm in np.unique(samp):
            i = samp == sm
            q[i] = adjust(p[i], by)
        sig = q <= 0.1
        tp, fp = int((sig & y).sum()), int((sig & ~y).sum())
        out.update({f"{name}_recall": tp / len(truth), f"{name}_prec": tp / max(1, tp + fp), f"{name}_fp": fp})
    cy = np.cumsum(y[np.argsort(p, kind="stable")])
    i = int(np.argmax(cy >= 0.140 * len(truth))) if cy[-1] >= 0.140 * len(truth) else -1
    out["fp_at_r140"] = (i + 1 - int(cy[i])) if i >= 0 else -1
    return out


def main():
    Q, cid = sys.argv[1], sys.argv[2]
    tr = rows(SIM + "/truth_expression_outliers.tsv")
    ev = rows(SIM + "/truth_sample_events.tsv")
    truth_all = {(r["sample_id"], gid(r["gene_id"])) for r in tr}
    excl_all = {(r["sample_id"], gid(r["gene_id"])) for r in ev} - truth_all
    out = open(f"{Q}/scores_c{cid}.tsv", "w")
    cols = ["auprc", "bh_recall", "bh_prec", "bh_fp", "by_recall", "by_prec", "by_fp", "fp_at_r140"]
    out.write("cohort\tn\tmode\tq\t" + "\t".join(cols) + "\twall_s\n")
    for cdir in [f"{Q}/c{cid}/"]:
        c = os.path.basename(cdir.rstrip("/"))
        samples = set(open(cdir + "samples.txt").read().split())
        for mdir in sorted(glob.glob(cdir + "*.out")):
            mode = os.path.basename(mdir)[:-4]
            if mode == "real":
                truth = {k for k in truth_all if k[0] in samples}
                excl = {k for k in excl_all if k[0] in samples}
            else:
                truth = {(r["sample_id"], gid(r["gene_id"])) for r in rows(f"{cdir}{mode}/truth.tsv")}
                excl = set()
            runs = [f for f in glob.glob(mdir + "/q*.tsv") if re.search(r"/q\d+\.tsv$", f)]
            for f in sorted(runs, key=lambda x: int(re.findall(r"q(\d+)\.tsv$", x)[0])):
                if not os.path.exists(f + ".time"):
                    continue
                q = int(re.findall(r"q(\d+)\.tsv$", f)[0])
                m = score(f, truth, excl)
                wall = open(f + ".time").read().split()[0]
                line = f"{c}\t{len(samples)}\t{mode}\t{q}\t" + "\t".join(f"{m[k]:.4f}" if isinstance(m[k], float) else str(m[k]) for k in cols) + f"\t{wall}"
                out.write(line + "\n")
                print(line, flush=True)


main()

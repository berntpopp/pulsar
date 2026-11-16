"""Paired sample bootstrap of the B7 splicing / expression outlier metrics (b7lib.outlier_metrics, same
truth sets and exclusions as score.py score_splicing / score_expression) for two PULSAR arms.
Usage: b7_outlier_boot.py <b7 score dir> <cohort sim dir> <runs/arm A>/sr <runs/arm B>/sr <out.json> [reps]"""
import json
import random
import sys
from pathlib import Path

sys.path.insert(0, sys.argv[1])
import b7lib as L  # noqa: E402

score_dir, sim, arm_a, arm_b, out = sys.argv[1:6]
reps = int(sys.argv[6]) if len(sys.argv) > 6 else 200
sim = Path(sim)
SPLICE_KINDS = {"exon_skip", "alt_ss", "pseudoexon", "poison_exon", "intron_retention"}
samples = [r["sample_id"] for r in L.read_tsv(sim / "cohort/samples.tsv")]
tgtf = L.Gtf(sim / "cohort/transcripts.gtf")
events = L.read_tsv(sim / "cohort/truth_sample_events.tsv")
assoc = {(e["sample_id"], L.gid(e["gene_id"])) for e in events}
t_ev = {(e["sample_id"], L.gid(e["gene_id"])) for e in events if e["kind"] in SPLICE_KINDS}
t_co = {(r["sample_id"], L.gid(r["gene_id"])) for r in L.read_tsv(sim / "cohort/truth_splicing_outliers.tsv")}
t_ex = {(r["sample_id"], L.gid(r["gene_id"])) for r in L.read_tsv(sim / "cohort/truth_expression_outliers.tsv")}
SETS = {  # metric family -> (truth, exclude), as in score.py
    "splicing_events": (t_ev, (assoc | t_co) - t_ev),
    "splicing_cohort_outliers": (t_co, assoc - t_co),
    "splicing_pooled": (t_ev | t_co, assoc - t_ev),
    "expression": (t_ex, assoc - t_ex),
}


def load(arm):
    sp = L.gene_level(L.read_splice_screen(Path(arm) / "_cohort/splice_screen.tsv"), tgtf)
    ex = L.read_pulsar_outrider(Path(arm) / "_cohort/outrider_all.tsv")
    return {"splicing": sp, "expression": ex}


def metrics(data, draw):
    """outlier_metrics on the drawn samples (a sample drawn twice counts twice)."""
    res = {}
    for name, (truth, excl) in SETS.items():
        pv, q = data["expression" if name == "expression" else "splicing"]
        idx = {}
        for j, s in enumerate(draw):
            idx.setdefault(s, []).append(j)
        rk = lambda d: {(f"{s}#{j}", g): v for (s, g), v in d.items() for j in idx.get(s, [])}  # noqa: E731
        rs = lambda ks: {(f"{s}#{j}", g) for s, g in ks for j in idx.get(s, [])}  # noqa: E731
        m = L.outlier_metrics(rk(pv), rk(q), rs(truth), exclude=rs(excl))
        res[name] = {k: m[k] for k in ("auprc", "recall_at_fdr", "precision_at_fdr", "n_truth", "calls", "tp")}
    return res


arms = {"a": load(arm_a), "b": load(arm_b)}
point = {k: metrics(v, samples) for k, v in arms.items()}
rng = random.Random(21)
boot = []
for _ in range(reps):
    draw = [samples[rng.randrange(len(samples))] for _ in samples]
    boot.append({k: metrics(v, draw) for k, v in arms.items()})


def q95(xs):
    xs = sorted(x for x in xs if x is not None)
    return (xs[int(0.025 * len(xs))], xs[int(0.975 * len(xs)) - 1]) if xs else (None, None)


summary = {}
for name in SETS:
    for k in ("auprc", "recall_at_fdr", "precision_at_fdr"):
        a, b = point["a"][name][k], point["b"][name][k]
        lo_a, hi_a = q95([r["a"][name][k] for r in boot])
        dl, dh = q95([None if r["b"][name][k] is None or r["a"][name][k] is None
                      else r["b"][name][k] - r["a"][name][k] for r in boot])
        hw = None if lo_a is None else (hi_a - lo_a) / 2
        summary[f"{name}.{k}"] = dict(a=a, b=b, delta=None if a is None or b is None else b - a, a_ci_hw=hw,
                                      delta_ci=(dl, dh),
                                      gate_ok=None if a is None or b is None or hw is None else b - a >= -hw)
json.dump(dict(reps=reps, point=point, summary=summary), open(out, "w"), indent=1)
for k, v in summary.items():
    print(k, json.dumps(v))

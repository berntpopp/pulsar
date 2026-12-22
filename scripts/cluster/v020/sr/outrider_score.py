#!/usr/bin/env python3
"""Score `pulsar outrider` calls with the H7c gate-7 rules (rebuild of the purged $SCR/int191/acc/outrider_score.py
from its description in results/v0.19.1_integration.md): truth = truth_expression_outliers.tsv (all; and cohort
median >= 100 for recall), false positives exclude genes of the sample's private events. Uses h7c_events.py
(pulsar-sim 1cb14ac, $SCR/h7c/scripts) private_events() and outlier_score() unchanged.
    python3 -I outrider_score.py <setup_dir> <outrider.tsv>"""
import json
import sys
from pathlib import Path

sys.path.insert(0, "/data/cephfs-1/scratch/groups/scholl/users/poppb_c/h7c/scripts")
import h7c_events as ev  # noqa: E402

setup, calls_p = Path(sys.argv[1]), Path(sys.argv[2])
sim = setup / "sim"
assoc = {(e["sample"], e["gene"]) for e in ev.private_events(sim)}
eo = ev.tsv(sim / "cohort/truth_expression_outliers.tsv")
c = ev.tsv(calls_p)
calls = {(r.sample, r.gene_id) for r in c.itertuples()}
res = {"calls": len(calls)}
for name, mm in (("all", 0), ("median_ge_100", 100)):
    t = {(r.sample_id, r.gene_id) for r in eo.itertuples() if r.cohort_median_count >= mm}
    res[name] = ev.outlier_score(calls, t, assoc)
ab = Path(f"{calls_p}.aberrant.tsv")
# STANDS_APART samples keep their calls (`calls = kept`); older tables list removed samples only.
rows = [line.split("\t") for line in ab.read_text().splitlines()[1:]] if ab.exists() else []
res["aberrant_samples"] = sum(r[-1] != "kept" for r in rows) if ab.exists() else None
print(json.dumps(res, indent=1, default=float))

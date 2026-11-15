#!/usr/bin/env python3
"""One-line-per-tag digest of sumcmp.py JSON on stdin (for quick reads)."""
import json
import sys

d = json.load(sys.stdin)
r = lambda xs: [round(x, 4) if isinstance(x, float) else x for x in xs]
for t, v in d.items():
    c = v["callers"]
    cl = {k: (x["calls"], round(x["precision"], 4)) for k, x in c.items() if x}
    print(t, v["pooled"][:2] if v["pooled"] else None, r(v["CASE_01"]), r(v["CTRL_01"]),
          "med", v["ann_recall"], v["jx_precision"], v["split_pearson"], v["gene_pearson"], "ncalls", v["n_calls_med"],
          v.get("detected"), cl, "expr", v["expr"] and (v["expr"]["calls"], round(v["expr"]["precision"], 4)),
          "cpu", round(v["cpu_h"][0], 2), v["cpu_h"][1])

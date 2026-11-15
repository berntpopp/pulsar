#!/usr/bin/env python3
"""Compare H11 runs of one setup across tags (rebuild of v0.19.1 sumcmp3.py from the report's tables).

    python3 -I sumcmp.py <h7c_root> <setup> <tag>...

Prints: pooled created/novel junction fragments (event_junction_reads.tsv TOTAL rows), CASE_01/CTRL_01
alignment rows, per-sample medians (short reads), event callers (events.json), detected events, CPU-h
(GNU time user+sys over align_<tag>/*.time.log).
"""
import csv
import json
import re
import statistics as st
import sys
from pathlib import Path

ALN = ("mapping_f1", "junction_f1_0bp", "read_junction_recall_0bp", "read_junction_precision_0bp", "cigar_indel_recall")


def load(p):
    return json.loads(p.read_text()) if p.exists() else None


def pooled(s):
    p = s / "event_junction_reads.tsv"
    if not p.exists():
        return None
    with open(p) as fh:
        r = list(csv.reader(fh, delimiter="\t"))
    i = r[0].index("pulsar")
    tot = [x for x in r[1:] if x[0] == "TOTAL"]
    return sum(int(x[4]) for x in tot), sum(int(x[i].split("/")[0]) for x in tot), {x[1]: x[i] for x in tot}


def cpu_h(a):
    tot, n = 0.0, 0
    for p in sorted(a.glob("*.time.log")):
        t = p.read_text()
        u, s = re.search(r"User time \(seconds\): (\S+)", t), re.search(r"System time \(seconds\): (\S+)", t)
        if u and s:
            tot, n = tot + float(u.group(1)) + float(s.group(1)), n + 1
    return tot / 3600, n


def med(xs):
    return f"{st.median(xs):.4f}" if xs else "-"


def main():
    root, setup, tags = Path(sys.argv[1]), sys.argv[2], sys.argv[3:]
    d = root / setup
    out = {}
    for t in tags:
        s, a = d / f"scores_{t}", d / f"align_{t}"
        r = out[t] = {}
        r["pooled"] = pooled(s)
        for smp in ("CASE_01", "CTRL_01"):
            j = load(s / f"{smp}.pulsar_{t}.alignment.json") or {}
            r[smp] = [j.get(k) for k in ALN]
        jx = [load(p) for p in sorted(s.glob("*.junctions.json"))]
        cn = [load(p) for p in sorted(s.glob("*.counts.json"))]
        r["n_jx"] = len(jx)
        r["ann_recall"] = med([j["annotated"]["recall"] for j in jx])
        r["jx_precision"] = med([j["precision"] for j in jx])
        r["split_pearson"] = med([j["annotated"]["split"]["pearson_log1p"] for j in jx])
        r["gene_pearson"] = med([c["genes"]["pearson_log1p"] for c in cn])
        r["n_calls_med"] = med([j["n_calls"] for j in jx])
        ev = load(s / "events.json") or {}
        r["callers"] = {k: ev.get(k) for k in ("ase_caller", "ir_caller", "dog_caller", "junction_caller")}
        r["expr"] = ev.get("expr_pulsar_all")
        evt = s / "events.events.tsv"
        if evt.exists():
            rows = list(csv.DictReader(open(evt), delimiter="\t"))
            r["detected"] = f"{sum(x['detected'] == 'True' for x in rows)}/{len(rows)}"
        r["cpu_h"] = cpu_h(a)
    print(json.dumps(out, indent=1, default=str))


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Score one `pulsar splice-screen` output against H7c truth (event junction matching as in
pulsar-sim scripts/cluster/h7c_events.py: a private event is found when its sample has a reported
cell on one of the event's novel junctions, exact 0-based intron coordinates).

    python3 -I score_screen.py <setup_dir> <screen.tsv> <reported_samples.txt> > score.json
"""
import json
import statistics
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import h7c_events as ev  # noqa: E402

JUNCTION_KINDS = {"EXON_SKIP", "A5SS", "A3SS", "READTHROUGH_CHIMERA"}


def main():
    setup, screen, rep = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
    sim = setup / "sim"
    reported = [l.strip() for l in rep.read_text().splitlines() if l.strip()]
    events = [e for e in ev.private_events(sim) if e["sample"] in set(reported)]
    _, introns, _ = ev.gtf_models(sim / "cohort/transcripts.gtf", {e["parent"] for e in events})
    ev.event_junctions(sim, events, introns)
    lines = screen.read_text().splitlines()
    head = lines[0].split("\t")
    cells = {}
    for l in lines[1:]:
        f = dict(zip(head, l.split("\t")))
        cells[(f["sample"], f["chrom"], int(f["donor_0b"]), int(f["acceptor_0b"]))] = f
    per = {s: 0 for s in reported}
    for k in cells:
        per[k[0]] += 1
    res = {"mode": head[-1], "reported": len(reported), "cells": len(cells),
           "per_sample_median": statistics.median(per.values()), "per_sample_max": max(per.values()),
           "qc_fail_gt50": sum(v > 50 for v in per.values())}
    rows, by_kind = [], {}
    for e in events:
        hit = [cells[(e["sample"], e["chrom"], a, b)] for a, b in e["junctions"]
               if (e["sample"], e["chrom"], a, b) in cells]
        kind = "junction" if e["label"] in JUNCTION_KINDS else "pe" if e["label"].startswith("PE_") else None
        if kind is None:
            continue
        k = by_kind.setdefault(e["label"], [0, 0])
        k[0] += bool(hit)
        k[1] += 1
        rows.append(dict(sample=e["sample"], event=e["event_id"], kind=e["label"],
                         truth_jaccard=round(e["truth_jaccard"], 4), found=bool(hit),
                         best=min((h[head[-1]] for h in hit), default=None, key=float)))
    jk = [r for r in rows if r["kind"] in JUNCTION_KINDS]
    res["junction_events_found"] = f"{sum(r['found'] for r in jk)}/{len(jk)}"
    pe = [r for r in rows if r["kind"].startswith("PE_")]
    res["pe_events_found_by_junction"] = f"{sum(r['found'] for r in pe)}/{len(pe)}"
    res["by_kind"] = {k: f"{v[0]}/{v[1]}" for k, v in sorted(by_kind.items())}
    res["events"] = rows
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()

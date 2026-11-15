#!/usr/bin/env python3
"""H7c pre-registered gates (pulsar-sim experiments/HYPOTHESES.md H7c) + created-junction table + alignment
rows + caller totals from h7c_score.sh outputs (<setup>/scores_<tag>/). Rebuild of the purged sumcmp3.py.
    python3 -I h7c_gates.py <setup_dir> <tag>...        -> markdown on stdout"""
import csv
import json
import statistics as st
import sys
from pathlib import Path

KINDS = ["A3SS", "A5SS", "EXON_SKIP", "PE_ACCEPTOR", "PE_DONOR", "PE_HOM", "READTHROUGH_CHIMERA"]
JK = {"EXON_SKIP", "A5SS", "A3SS", "READTHROUGH_CHIMERA"}
ALN = ["mapping_f1", "junction_f1_0bp", "read_junction_recall_0bp", "read_junction_precision_0bp", "cigar_indel_recall"]


def frac(rows):
    n = len(rows)
    k = sum(r["detected"] == "True" for r in rows)
    return k, n


def gates(sd):
    jx = [json.loads(p.read_text()) for p in sorted(sd.glob("*.junctions.json"))]
    cn = [json.loads(p.read_text()) for p in sorted(sd.glob("*.counts.json"))]
    ev = json.loads((sd / "events.json").read_text())
    rows = list(csv.DictReader(open(sd / "events.events.tsv"), delimiter="\t"))
    sup = lambda r: float(r["support"])
    rec = [j["annotated"]["recall"] for j in jx]
    spl = [j["annotated"]["split"]["pearson_log1p"] for j in jx]
    gp = [c["genes"]["pearson_log1p"] for c in cn]
    g = {}
    g[1] = (f"{st.median(rec):.4f} / {min(rec):.4f}; {st.median(spl):.4f} / {min(spl):.4f} (n={len(jx)})",
            min(rec) >= 0.95 and min(spl) >= 0.95)
    g[2] = (f"{st.median(gp):.4f} (n={len(cn)})", st.median(gp) >= 0.95)
    pe = [r for r in rows if r["kind"].startswith("PE_") and sup(r) >= 5]
    k, n = frac(pe)
    pc, pt = ev["pe_screen_calls"], ev["pe_screen_true_calls"]
    g[3] = (f"{k}/{n}; {pt}/{pc}", k / n >= 0.75 and pt / max(pc, 1) >= 0.5)
    jr = [r for r in rows if r["kind"] in JK and sup(r) >= 10]
    k, n = frac(jr)
    per = {kd: frac([r for r in jr if r["kind"] == kd]) for kd in sorted(JK)}
    jp = ev["junction_caller"]["precision"]
    ok = k / n >= 0.8 and jp >= 0.5 and all(a / b >= 0.6 for a, b in per.values() if b >= 3)
    g[4] = (f"{k}/{n} (" + ", ".join(f"{kd} {a}/{b}" for kd, (a, b) in per.items()) + f"); precision {jp:.5f}", ok)
    ir, dog = (frac([r for r in rows if r["kind"] == kd and float(r["event_mols"]) >= 50])
               for kd in ("INTRON_RETENTION", "READTHROUGH_DOG"))
    g[5] = (f"IR {ir[0]}/{ir[1]}, DoG {dog[0]}/{dog[1]}", ir[0] / ir[1] >= 0.5 and dog[0] / dog[1] >= 0.5)
    ase = {kd: frac([r for r in rows if r["kind"] == kd and sup(r) >= 20]) for kd in ("MONOALLELIC", "ALLELIC_IMBALANCE", "PTC_NMD")}
    asa = {kd: frac([r for r in rows if r["kind"] == kd]) for kd in ase}
    ap = ev.get("ase_caller", {}).get("precision", 0.0)
    m, a, p = (ase[x] for x in ("MONOALLELIC", "ALLELIC_IMBALANCE", "PTC_NMD"))
    g[6] = (f"mono {m[0]}/{m[1]}, AI {a[0]}/{a[1]}, PTC {p[0]}/{p[1]} (all events: "
            + ", ".join(f"{x[0]}/{x[1]}" for x in asa.values()) + f"); precision {ap:.4f}",
            m[0] / m[1] >= 0.8 and a[0] / a[1] >= 0.5 and p[0] / max(p[1], 1) >= 0.5 and ap >= 0.8)
    ep, et = ev["expr_pulsar_all"], ev["expr_truth_counts_all"]
    g[7] = (f"recall {ep['recall']:.4f} vs {et['recall']:.4f}; precision {ep['precision']:.4f} vs {et['precision']:.4f}",
            ep["recall"] >= et["recall"] - 0.05 and ep["precision"] >= et["precision"] - 0.05)
    tot = kind_totals(sd)
    pp = sum(tot[x][0] for x in ("PE_ACCEPTOR", "PE_DONOR", "PE_HOM"))
    pt_ = sum(tot[x][3] for x in ("PE_ACCEPTOR", "PE_DONOR", "PE_HOM"))
    best = max(sum(tot[x][i] for x in ("PE_ACCEPTOR", "PE_DONOR", "PE_HOM")) for i in (1, 2)) / pt_
    g[8] = (f"{pp}/{pt_} = {pp / pt_:.3f} (best comparator {best:.3f})", pp / pt_ >= best)
    return g, ev, tot


def kind_totals(sd):
    out = {}
    for r in csv.DictReader(open(sd / "event_junction_reads.tsv"), delimiter="\t"):
        if r["sample"] == "TOTAL":
            vals = [int(r[t].split("/")[0]) for t in ("pulsar", "star", "hisat2")]
            out[r["event_id"]] = vals + [int(r["truth"])]
    return out


def main():
    setup, tags = Path(sys.argv[1]), sys.argv[2:]
    res = {t: gates(setup / f"scores_{t}") for t in tags}
    print("| # | " + " | ".join(tags) + " |\n|---|" + "---|" * len(tags))
    for i in range(1, 9):
        print(f"| {i} | " + " | ".join(f"{res[t][0][i][0]} **{'PASS' if res[t][0][i][1] else 'FAIL'}**" for t in tags) + " |")
    print("\n| kind | truth | " + " | ".join(tags) + " | STAR | HISAT2 |\n|---|---|" + "---|" * (len(tags) + 2))
    t0 = res[tags[0]][2]
    for k in KINDS + ["pooled"]:
        get = (lambda tot, i: sum(v[i] for v in tot.values())) if k == "pooled" else (lambda tot, i: tot[k][i])
        print(f"| {k} | {get(t0, 3)} | " + " | ".join(str(get(res[t][2], 0)) for t in tags)
              + f" | {get(t0, 1)} | {get(t0, 2)} |")
    print("\n| alignment | " + " | ".join(tags) + " |\n|---|" + "---|" * len(tags))
    for s in ("CASE_01", "CTRL_01"):
        for m in ALN:
            vals = []
            for t in tags:
                p = setup / f"scores_{t}" / f"{s}.pulsar_{t}.alignment.json"
                vals.append(f"{json.loads(p.read_text()).get(m, float('nan')):.4f}" if p.exists() else "-")
            print(f"| {s} {m} | " + " | ".join(vals) + " |")
    print("\n| caller | " + " | ".join(tags) + " |\n|---|" + "---|" * len(tags))
    for key in ("expr_pulsar_all", "junction_caller", "ase_caller", "ir_caller", "dog_caller"):
        print(f"| {key} | " + " | ".join(json.dumps(res[t][1].get(key)) for t in tags) + " |")


main()

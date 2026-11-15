#!/usr/bin/env python3
"""H7b table in the v0.19.1 format from h7b_score.sh outputs.
    python3 -I h7b_table.py <h7b_dir> <arm>...      (reads <h7b_dir>/{<arm>,scores_<arm>}/)"""
import json
import re
import statistics as st
import sys
from pathlib import Path

BAMS = ["CTRL_01", "CASE_01", "CASE_02", "CASE_03", "CASE_04"]


def tsv(p):
    lines = p.read_text().splitlines()
    h = lines[0].split("\t")
    return [dict(zip(h, l.split("\t"))) for l in lines[1:]]


def cpu_h(ad):
    tot = 0.0
    for p in ad.glob("*.time.log"):
        t = p.read_text()
        tot += sum(float(x) for x in re.findall(r"(?:User|System) time \(seconds\): ([\d.]+)", t))
    return tot / 3600, len(list(ad.glob("*.time.log")))


def arm(h, a):
    s = h / f"scores_{a}"
    fj = {r["sample"]: r for r in tsv(s / "fj.tsv")}
    pe = sum(int(x.split("=")[1]) for r in fj.values() for x in r.get("pe_frags", "").split(",") if "=" in x)
    nfj = {r["sample"]: r for r in tsv(s / "nfj.tsv")}["TOTAL"]
    di = json.loads((s / "deep_intronic.json").read_text())
    jx = [json.loads(p.read_text()) for p in sorted(s.glob("*.junctions.json")) if ".bam." not in p.name]
    cn = [json.loads(p.read_text()) for p in sorted(s.glob("*.counts.json"))]
    bj = [json.loads((s / f"{b}.bam.junctions.json").read_text()) for b in BAMS]
    al = {b: json.loads((s / f"{b}.alignment.json").read_text()) for b in ("CASE_01", "CTRL_01")}
    med = lambda xs: f"{st.median(xs):.4f}"
    cpu, n = cpu_h(h / a)
    return {
        "pseudoexon junction fragments /348": str(pe),
        "deep-intronic": f"{di['recovered']}/{di['truth_pseudoexons']}, {di['calls']} calls",
        "native false jx ≥ 3, all / non-canonical": f"{int(nfj['false3']):,} / {nfj['nc3']}",
        "BAM false jx ≥ 3, all / non-canonical": f"{fj['TOTAL']['false_frag3']} / {fj['TOTAL']['nc_frag3']}",
        "native ann. recall / precision (median)": f"{med([j['annotated']['recall'] for j in jx])} / {med([j['precision'] for j in jx])}",
        "native split / gene Pearson (median)": f"{med([j['annotated']['split']['pearson_log1p'] for j in jx])} / {med([c['genes']['pearson_log1p'] for c in cn])}",
        "BAM ann. recall / precision (median)": f"{med([j['annotated']['recall'] for j in bj])} / {med([j['precision'] for j in bj])}",
        "mapping F1 CASE_01 / CTRL_01": f"{al['CASE_01']['mapping_f1']:.4f} / {al['CTRL_01']['mapping_f1']:.4f}",
        f"align CPU-h ({n} samples)": f"{cpu:.1f}",
        "_n": (len(jx), len(cn)),
    }


h, arms = Path(sys.argv[1]), sys.argv[2:]
res = {a: arm(h, a) for a in arms}
print("| | " + " | ".join(arms) + " |\n|---|" + "---|" * len(arms))
for k in res[arms[0]]:
    if not k.startswith("_"):
        print(f"| {k} | " + " | ".join(res[a].get(k, next(v for kk, v in res[a].items() if kk.startswith(k[:9]))) for a in arms) + " |")
print("\n(n native junction / count scores per arm: " + ", ".join(f"{a} {res[a]['_n']}" for a in arms) + ")")

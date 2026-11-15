"""H9A odd/even autosome split (v0.19.1 protocol). Usage: h9split.py <run_dir>...

Query rows: QUERY BD in {TP, FP} with FILTER PASS (or '.'), grouped by QUERY BVT (SNP/INDEL) and chromosome
parity (odd autosomes / even autosomes + X). Truth denominator: TRUTH BD in {TP, FN} (filter-independent).
hom-ALT TP: QUERY TP whose TRUTH BLT is homalt. Prints one markdown row per run and half, then the whole-run table (h9.json, whatshap TSV, /usr/bin/time, md5s).
"""

import gzip
import hashlib
import json
import re
import sys
from collections import Counter
from pathlib import Path


def half(chrom):
    c = chrom.removeprefix("chr")
    return ("odd" if int(c) % 2 else "even") if c.isdigit() else "even"  # X/Y with the even (held-out) half


def split(vcf):
    n = Counter()
    with gzip.open(vcf, "rt") as f:
        for ln in f:
            if ln.startswith("#"):
                continue
            c = ln.rstrip("\n").split("\t")
            keys = c[8].split(":")
            tr, qu = dict(zip(keys, c[9].split(":"))), dict(zip(keys, c[10].split(":")))
            h = half(c[0])
            if tr.get("BD") in ("TP", "FN"):
                n[h, tr["BVT"], "truth"] += 1
            if qu.get("BD") in ("TP", "FP") and c[6] in ("PASS", "."):
                n[h, qu["BVT"], qu["BD"]] += 1
                if qu["BD"] == "TP" and tr.get("BLT") == "homalt":
                    n[h, qu["BVT"], "homTP"] += 1
    return n


def main():
    print("| run | half | SNP TP / FP | SNP prec | SNP recall | hom-ALT TP | Indel TP / FP | Indel recall |")
    print("|---|---|---:|---:|---:|---:|---:|---:|")
    for run in sys.argv[1:]:
        n = split(Path(run) / "results/raw/HG002_happy.vcf.gz")
        for h in ("odd", "even"):
            s = lambda v, k: n[h, v, k]  # noqa: E731
            tp, fp = s("SNP", "TP"), s("SNP", "FP")
            prec = tp / (tp + fp) if tp + fp else 0
            print(f"| {Path(run).name} | {h} | {tp} / {fp} | {prec:.3f} | {tp / max(s('SNP', 'truth'), 1):.4f} "
                  f"(of {s('SNP', 'truth')}) | {s('SNP', 'homTP')} | {s('INDEL', 'TP')} / {s('INDEL', 'FP')} | "
                  f"{s('INDEL', 'TP') / max(s('INDEL', 'truth'), 1):.4f} (of {s('INDEL', 'truth')}) |")
    print("\n| run | SNP TP / FP | SNP prec / recall | Indel TP / FP | PS / phased reads / ASJ | whatshap blocks / pairs"
          " / switches | A-to-I / C-to-U filtered | Align+phase | Wall | Peak RSS | phased VCF md5 | ASJ md5 |")
    print("|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---|")
    for run in sys.argv[1:]:
        whole(run)



def whole(run):
    r = Path(run)
    h = json.loads((r / "h9.json").read_text())["hg002_truth"]
    ws = [ln.split("\t") for ln in (r / "results/raw/HG002_whatshap.tsv").read_text().splitlines()]
    col = {k: i for i, k in enumerate(ws[0])}
    wsum = lambda k: sum(int(x[col[k]]) for x in ws[1:])  # noqa: E731
    t = (r / "time").read_text()
    wall = re.search(r"Elapsed \(wall clock\).*: (\S+)", t)[1]
    rss = int(re.search(r"Maximum resident set size \(kbytes\): (\d+)", t)[1]) / 1024**2
    md5 = lambda f: hashlib.md5((r / "results/raw" / f).read_bytes()).hexdigest()[:12]  # noqa: E731
    tp, fp = h["true_positive_snps"], h["false_positive_snps"]
    print(f"| {r.name} | {tp} / {fp} | {h['snp_precision']:.3f} / {h['snp_recall']:.3f} | "
          f"{h['true_positive_indels']} / {h['false_positive_indels']} | {h['phase_sets']} / {h['phased_reads']} / "
          f"{h['asj_loci']} | {wsum('intersection_blocks')} / {wsum('all_assessed_pairs')} / {wsum('all_switches')} "
          f"(covered {wsum('covered_variants')}) | {h['rna_edit_atoi_filtered']} / {h['rna_edit_ctou_filtered']} | "
          f"{h['ont_align_phase_ms'] / 1000:.2f} s | {wall} | {rss:.1f} GiB | `{md5('HG002_pulsar_phased.vcf')}` | "
          f"`{md5('HG002_pulsar_asj.tsv')}` |")


if __name__ == "__main__":
    main()

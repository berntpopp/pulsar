#!/usr/bin/env python3
"""#368 regress: per cell, genes whose raw_fragments differ and sum |delta| (a = base, b = new)."""
import csv
import glob
import os
import sys

L = sys.argv[1]
for a in sorted(glob.glob(f"{L}/a/*/*c.tsv")):
    b = a.replace(f"{L}/a/", f"{L}/b/")
    with open(a) as fa, open(b) as fb:
        ra = {r["gene_id"]: int(r["raw_fragments"]) for r in csv.DictReader(fa, delimiter="\t")}
        rb = {r["gene_id"]: int(r["raw_fragments"]) for r in csv.DictReader(fb, delimiter="\t")}
    d = [abs(ra[g] - rb.get(g, 0)) for g in ra if ra[g] != rb.get(g, 0)]
    ta = sum(ra.values())
    print(f"{os.path.relpath(a, L + '/a')}\tgenes={len(ra)}\tdiff_genes={len(d)}\tsum_abs_delta={sum(d)}"
          f"\tfrac={sum(d) / max(ta, 1):.5f}\ttotal_a={ta}\ttotal_b={sum(rb.values())}")

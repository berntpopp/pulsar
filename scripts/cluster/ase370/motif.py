"""Same-strand C>T (+ gene) / G>A (- gene) genotyper het SNVs (rc2 VCF-free arm, first N samples): truth class x
transcript-oriented trinucleotide context (5' base, C, 3' base). How well does a motif rule separate APOBEC
editing from true hets? Also the same for ADAR A>G / T>C."""
import sys
from collections import Counter
from pathlib import Path
sys.path.insert(0, "/data/cephfs-1/scratch/groups/scholl/users/poppb_c/b7/scripts/score")
import b7lib as L
import pysam

B = Path("/data/cephfs-1/scratch/groups/scholl/users/poppb_c/b7")
SIM = B / "sim/sr/sim"
n = int(sys.argv[1]) if len(sys.argv) > 1 else 10
fa = pysam.FastaFile(str(SIM / "cohort/reference.fa"))
agtf = L.Gtf(SIM / "cohort/aligner.gtf")
strand = {}
for l in open(SIM / "cohort/aligner.gtf"):
    f = l.split("\t")
    if len(f) > 8 and f[2] == "exon":
        strand[L.gid(f[8].split('gene_id "')[1].split('"')[0])] = f[6]
COMP = str.maketrans("ACGT", "TGCA")
tab = Counter()
samples = [r["sample_id"] for r in L.read_tsv(SIM / "cohort/samples.tsv")][:n]
for s in samples:
    gt = {}
    for l in open(SIM / s / "truth_variants.vcf"):
        if l[0] != "#":
            f = l.split("\t")
            gt[(f[0], int(f[1]))] = f[9].split(":")[0]
    edit = {(r["chrom"], int(r["pos_0b"]) + 1): r["enzyme"] for r in L.read_tsv(SIM / s / "truth_editing.tsv")}
    for l in open(B / f"runs/v022rc2/sr/{s}/{s}.vcf"):
        if l[0] == "#":
            continue
        f = l.rstrip("\n").split("\t")
        if f[9].split(":")[0] != "0/1" or len(f[3]) != 1 or len(f[4]) != 1:
            continue
        k = (f[0], int(f[1]))
        st = {strand.get(g) for g in agtf.genes_at(k[0], k[1] - 1)}
        if len(st) != 1:
            continue
        st = st.pop()
        ra = (f[3] + f[4]) if st == "+" else (f[3] + f[4]).translate(COMP)
        if ra not in ("CT", "AG"):
            continue
        ctx = fa.fetch(k[0], k[1] - 2, k[1] + 1).upper()
        if st == "-":
            ctx = ctx.translate(COMP)[::-1]
        c = gt.get(k)
        cls = ("het" if c in ("0|1", "1|0", "0/1") else "hom") if c else ("edit_" + edit[k] if k in edit else "absent")
        tab[("APOBEC-like C>U" if ra == "CT" else "ADAR-like A>I", cls, ctx[0] + "N" + ctx[2])] += 1
for kind in ("APOBEC-like C>U", "ADAR-like A>I"):
    print("==", kind)
    ctxs = sorted({c for k, _, c in tab if k == kind}, key=lambda c: -sum(v for (k, _, x), v in tab.items() if x == c and k == kind))
    print("ctx\t" + "\t".join(["het", "edit_ADAR", "edit_APOBEC", "absent", "hom"]))
    for c in ctxs:
        print(c + "\t" + "\t".join(str(tab[(kind, cl, c)]) for cl in ["het", "edit_ADAR", "edit_APOBEC", "absent", "hom"]))

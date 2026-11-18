"""VCF-free ASE false positives (B7 rule: call padj < 0.05, true = skewed truth gene or ASE event gene).
Per FP gene: truth pi / reads, PULSAR h1/h2, and the genotyper het sites in the gene's exons classified
against truth_variants.vcf (het / hom-alt / absent) and truth_editing.tsv."""
import sys
from collections import Counter, defaultdict
from pathlib import Path
sys.path.insert(0, "/data/cephfs-1/scratch/groups/scholl/users/poppb_c/b7/scripts/score")
import b7lib as L

B = Path("/data/cephfs-1/scratch/groups/scholl/users/poppb_c/b7")
SIM = B / "sim/sr/sim"
arm = sys.argv[1] if len(sys.argv) > 1 else "v022rc2"
nsamp = int(sys.argv[2]) if len(sys.argv) > 2 else 100
agtf = L.Gtf(SIM / "cohort/aligner.gtf")
ev = {(e["sample_id"], L.gid(e["gene_id"])) for e in L.read_tsv(SIM / "cohort/truth_sample_events.tsv")
      if e["kind"] in ("monoallelic", "allelic_imbalance", "ptc_nmd")}
samples = [r["sample_id"] for r in L.read_tsv(SIM / "cohort/samples.tsv")][:nsamp]
tot = Counter()
cls_genes = Counter()
used_cls = Counter()
rows = []
for s in samples:
    truth = {L.gid(r["gene_id"]): r for r in L.read_tsv(SIM / s / "truth_ase.tsv")}
    gt = {}
    for l in open(SIM / s / "truth_variants.vcf"):
        if l[0] == "#":
            continue
        f = l.split("\t")
        gt[(f[0], int(f[1]))] = (f[9].split(":")[0], f[3], f[4])
    edit = {(r["chrom"], int(r["pos_0b"]) + 1): r["enzyme"] for r in L.read_tsv(SIM / s / "truth_editing.tsv")}
    hets = defaultdict(list)
    for l in open(B / f"runs/{arm}/sr/{s}/{s}.vcf"):
        if l[0] == "#":
            continue
        f = l.rstrip("\n").split("\t")
        g = f[9].split(":")[0]
        if g not in ("0/1", "0|1", "1|0") or len(f[3]) != 1 or len(f[4]) != 1:
            continue
        k = (f[0], int(f[1]))
        t = gt.get(k)
        c = (("editing_" + edit[k]) if k in edit else "absent") if t is None else (
            "truth_het" if t[0] in ("0|1", "1|0", "0/1") else "truth_" + t[0])
        for gid in agtf.genes_at(k[0], k[1] - 1):
            ad = f[9].split(":")[2].split(",")
            hets[gid].append((k[1], f[3] + ">" + f[4], c, int(ad[0]), int(ad[1])))
    for r in L.read_tsv(B / f"runs/{arm}/sr/{s}/{s}.genes.tsv"):
        if L.fnum(r["ase_padj_fdr"], 1.0) >= 0.05:
            continue
        g = L.gid(r["gene_id"])
        t = truth.get(g)
        ok = (t is not None and t["is_skewed"].lower() == "true") or (s, g) in ev
        tot["TP" if ok else "FP"] += 1
        if ok:
            continue
        cs = Counter(x[2] for x in hets.get(g, []))
        used = [x for x in hets.get(g, []) if x[4] == int(r["h1_alt_count"]) and x[3] == int(r["h2_ref_count"])]
        ukey = used[0][2] if len(used) >= 1 else "unmatched"
        used_cls[ukey] += 1
        n_truth_het = int(t["h1_reads"]) + int(t["h2_reads"]) if t else -1
        frac = float(r["ase_alt_fraction"])
        n = int(r["h1_alt_count"]) + int(r["h2_ref_count"])
        if not cs:
            key = "no_genotyper_het_in_gene"
        elif cs.get("truth_het", 0) == 0:
            key = "only_false_het(" + "+".join(sorted(k for k in cs)) + ")"
        elif len(cs) > 1:
            key = "mixed_true_and_false_het"
        else:
            key = "true_het_only"
        if key == "true_het_only":
            key += ("|bal_truth" if t is not None else "|no_truth_row") + ("|abs(f-0.5)<0.1" if abs(frac - 0.5) < 0.1 else "|abs(f-0.5)>=0.1")
        cls_genes[key] += 1
        rows.append((s, g, t["regime"] if t else "-", t["pi_truth"] if t else "-", n_truth_het, n, f"{frac:.3f}",
                     r["ase_padj_fdr"], key, ukey, ";".join(f"{x[0]}{x[1]}:{x[2]}:{x[3]},{x[4]}" for x in hets.get(g, [])[:6])))
print("# calls", dict(tot), "precision", tot["TP"] / max(1, tot["TP"] + tot["FP"]))
for k, v in cls_genes.most_common():
    print("#", v, k)
for k, v in used_cls.most_common():
    print("# used_site", v, k)
print("sample\tgene\tregime\tpi_truth\ttruth_het_reads\tP_n\tP_frac\tP_q\tclass\tused\tsites")
for r in rows:
    print("\t".join(map(str, r)))

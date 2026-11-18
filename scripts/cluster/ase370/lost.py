"""Truth ASE events called by arm A but not arm B: both gene rows + rc2 genotyper het SNVs in the gene, classified."""
import sys
from pathlib import Path
sys.path.insert(0, "/data/cephfs-1/scratch/groups/scholl/users/poppb_c/b7/scripts/score")
import b7lib as L

B = Path("/data/cephfs-1/scratch/groups/scholl/users/poppb_c/b7")
SIM = B / "sim/sr/sim"
a, b = sys.argv[1], sys.argv[2]
agtf = L.Gtf(SIM / "cohort/aligner.gtf")
strand = {}
for l in open(SIM / "cohort/aligner.gtf"):
    f = l.split("\t")
    if len(f) > 8 and f[2] == "exon":
        strand[L.gid(f[8].split('gene_id "')[1].split('"')[0])] = f[6]
ev = [e for e in L.read_tsv(SIM / "cohort/truth_sample_events.tsv")
      if e["kind"] in ("monoallelic", "allelic_imbalance", "ptc_nmd")]


def row(arm, s, g):
    for r in L.read_tsv(B / f"runs/{arm}/sr/{s}/{s}.genes.tsv"):
        if L.gid(r["gene_id"]) == g:
            return r
    return {}


for e in ev:
    s, g = e["sample_id"], L.gid(e["gene_id"])
    ra, rb = row(a, s, g), row(b, s, g)
    ca, cb = (L.fnum(r.get("ase_padj_fdr", "1"), 1.0) < 0.05 for r in (ra, rb))
    if ca == cb:
        continue
    gt = {}
    for l in open(SIM / s / "truth_variants.vcf"):
        if l[0] != "#":
            f = l.split("\t")
            gt[(f[0], int(f[1]))] = f[9].split(":")[0]
    edit = {(r["chrom"], int(r["pos_0b"]) + 1): r["enzyme"] for r in L.read_tsv(SIM / s / "truth_editing.tsv")}
    sites = []
    for l in open(B / f"runs/v022rc2/sr/{s}/{s}.vcf"):
        if l[0] == "#":
            continue
        f = l.rstrip("\n").split("\t")
        if f[9].split(":")[0] != "0/1" or len(f[3]) != 1 or len(f[4]) != 1:
            continue
        k = (f[0], int(f[1]))
        if g in agtf.genes_at(k[0], k[1] - 1):
            c = gt.get(k) or ("edit_" + edit[k] if k in edit else "absent")
            sites.append(f"{k[1]}{f[3]}>{f[4]}:{c}:{f[9].split(':')[2]}")
    print(e["event_id"], s, g, strand.get(g), f"truth {e['gene_mols_h1']}/{e['gene_mols_h2']}",
          f"A {ra.get('h1_alt_count')}/{ra.get('h2_ref_count')} q={ra.get('ase_padj_fdr')}",
          f"B {rb.get('h1_alt_count')}/{rb.get('h2_ref_count')} q={rb.get('ase_padj_fdr')}", "|", " ".join(sites[:12]))

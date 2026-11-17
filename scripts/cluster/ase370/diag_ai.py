"""Per truth ASE event: PULSAR gene row vs GATK ASEReadCounter per-gene sums (B7 scorer rules)."""
import sys
from collections import defaultdict
from pathlib import Path
sys.path.insert(0, "/data/cephfs-1/scratch/groups/scholl/users/poppb_c/b7/scripts/score")
import b7lib as L
from scipy.stats import binomtest

B = Path("/data/cephfs-1/scratch/groups/scholl/users/poppb_c/b7")
SIM = B / "sim/sr/sim"
arm = sys.argv[1] if len(sys.argv) > 1 else "v022rc2_panel"
kinds = set(sys.argv[2].split(",")) if len(sys.argv) > 2 else {"allelic_imbalance"}
tgtf = L.Gtf(SIM / "cohort/transcripts.gtf")
ev = [e for e in L.read_tsv(SIM / "cohort/truth_sample_events.tsv") if e["kind"] in kinds]
samples = sorted({e["sample_id"] for e in ev})
print("event\tsample\tgene\ttruth_h1/h2\tP_h1\tP_h2\tP_frac\tP_p\tP_q\tP_call\tG_h1\tG_h2\tG_nsites\tG_p\tG_q\tG_call\tG_sites(pos:h1:h2)")
for s in samples:
    phase = L.read_phased_hets(SIM / s / "truth_variants.vcf")
    h = defaultdict(lambda: [0, 0])
    sites = defaultdict(list)
    for r in L.read_tsv(B / f"runs/gatk_ase/sr/{s}/ase.tsv"):
        k = (r["contig"], int(r["position"]))
        if k not in phase:
            continue
        ref, alt = int(r["refCount"]), int(r["altCount"])
        h1, h2 = (alt, ref) if phase[k] else (ref, alt)
        for g in tgtf.genes_at(k[0], k[1] - 1):
            h[g][0] += h1
            h[g][1] += h2
            sites[g].append((k[1], h1, h2))
    genes = [g for g, (a, b) in h.items() if a + b > 0]
    p = [binomtest(h[g][0], h[g][0] + h[g][1], 0.5).pvalue for g in genes]
    gq = dict(zip(genes, L.bh(p)))
    gp = dict(zip(genes, p))
    prow = {L.gid(r["gene_id"]): r for r in L.read_tsv(B / f"runs/{arm}/sr/{s}/{s}.genes.tsv")}
    for e in ev:
        if e["sample_id"] != s:
            continue
        g = L.gid(e["gene_id"])
        r = prow.get(g, {})
        pq = L.fnum(r.get("ase_padj_fdr", "1"), 1.0)
        site_s = ",".join(f"{q}:{a}:{b}" for q, a, b in sorted(sites.get(g, []))[:30])
        print("\t".join(map(str, [e["event_id"], s, g, f"{e['gene_mols_h1']}/{e['gene_mols_h2']}",
              r.get("h1_alt_count"), r.get("h2_ref_count"), r.get("ase_alt_fraction"), r.get("ase_p_value"), pq, pq < 0.05,
              h[g][0], h[g][1], len(sites.get(g, [])), f"{gp.get(g, 1):.3g}", f"{gq.get(g, 1):.3g}", gq.get(g, 1) < 0.05, site_s])))

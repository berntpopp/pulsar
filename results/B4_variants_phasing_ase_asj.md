# B4_variants_phasing_ase_asj — Cluster Benchmark Report

- **Gate Verdict:** `PASS`
- **Git SHA:** `82bedbc`
- **Binary SHA-256:** `d64ed0fc5613a66ff7834a2f02881a97a62e6e4a339219f56fcc95dd6021a146`
- **Cluster Node:** `hpc-cpu-5` (`--exclusive`)
- **Seed:** `42`

## Raw Metrics Summary

```json
{
  "hypothesis_id": "B4_variants_phasing_ase_asj",
  "git_sha": "82bedbc",
  "seed": 42,
  "gate_passed": true,
  "hg002_giab_benchmark": {
    "asj_loci": 1133,
    "blockwise_hamming_rate": 0.0,
    "callable_bases_dp10": 2412725,
    "callable_bases_dp4": 6862059,
    "called_germline_snps": 438,
    "called_indels": 251,
    "expressed_truth_variants": 10135,
    "external_oracle_verified": true,
    "false_negative_indels": 1639,
    "false_negative_snps": 10083,
    "false_positive_indels": 0,
    "false_positive_snps": 386,
    "gate_passed": true,
    "indel_f1": 0.0,
    "indel_precision": 0.0,
    "indel_recall": 0.0,
    "ont_align_phase_ms": 1189.052717,
    "ont_mapped_reads": 50717,
    "ont_mbp_per_sec": 51.0951323952107,
    "ont_reads_per_sec": 63075.420397866175,
    "ont_replicates": 3,
    "ont_spliced_reads": 14701,
    "ont_total_bases": 60754806,
    "ont_total_reads": 75000,
    "phase_sets": 65,
    "phased_adjacent_pairs": 17,
    "phased_reads": 3380,
    "recovered_microexons": 0,
    "rescued_softclips": 25,
    "rna_edit_atoi_filtered": 55,
    "rna_edit_ctou_filtered": 192,
    "snapped_junctions": 8,
    "snp_f1": 0.009836,
    "snp_precision": 0.11872100000000001,
    "snp_recall": 0.005131,
    "switch_error_rate": 0.0,
    "switch_errors": 0,
    "switch_flip_rate": 0.0,
    "true_positive_indels": 0,
    "true_positive_snps": 52
  },
  "happy_summary_csv": "Type,Filter,TRUTH.TOTAL,TRUTH.TP,TRUTH.FN,QUERY.TOTAL,QUERY.FP,QUERY.UNK,FP.gt,FP.al,METRIC.Recall,METRIC.Precision,METRIC.Frac_NA,METRIC.F1_Score,TRUTH.TOTAL.TiTv_ratio,QUERY.TOTAL.TiTv_ratio,TRUTH.TOTAL.het_hom_ratio,QUERY.TOTAL.het_hom_ratio\nINDEL,ALL,1639,0,1639,0,0,0,0,0,0.0,0.0,0.0,,,,1.838289962825279,\nINDEL,PASS,1639,0,1639,0,0,0,0,0,0.0,0.0,0.0,,,,1.838289962825279,\nSNP,ALL,10135,52,10083,438,386,0,6,5,0.005131,0.11872100000000001,0.0,0.009836,2.1243076923076925,3.38,2.032093581283743,13.6\nSNP,PASS,10135,52,10083,438,386,0,6,5,0.005131,0.11872100000000001,0.0,0.009836,2.1243076923076925,3.38,2.032093581283743,13.6\n",
  "whatshap_compare_tsv": "#sample\tchromosome\tdataset_name0\tdataset_name1\tfile_name0\tfile_name1\tintersection_blocks\tcovered_variants\tall_assessed_pairs\tall_switches\tall_switch_rate\tall_switchflips\tall_switchflip_rate\tblockwise_hamming\tblockwise_hamming_rate\tblockwise_diff_genotypes\tblockwise_diff_genotypes_rate\tlargestblock_assessed_pairs\tlargestblock_switches\tlargestblock_switch_rate\tlargestblock_switchflips\tlargestblock_switchflip_rate\tlargestblock_hamming\tlargestblock_hamming_rate\tlargestblock_diff_genotypes\tlargestblock_diff_genotypes_rate\thet_variants0\tonly_snvs\nHG002\tchr1\tfile0\tfile1\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large/HG002_GRCh38_v4.2.1_phased.vcf.gz\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/results/raw/HG002_pulsar_phased.vcf\t0\t0\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t189949\t0\nHG002\tchr10\tfile0\tfile1\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large/HG002_GRCh38_v4.2.1_phased.vcf.gz\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/results/raw/HG002_pulsar_phased.vcf\t0\t0\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t125607\t0\nHG002\tchr11\tfile0\tfile1\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large/HG002_GRCh38_v4.2.1_phased.vcf.gz\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/results/raw/HG002_pulsar_phased.vcf\t0\t0\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t114893\t0\nHG002\tchr12\tfile0\tfile1\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large/HG002_GRCh38_v4.2.1_phased.vcf.gz\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/results/raw/HG002_pulsar_phased.vcf\t0\t0\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t119817\t0\nHG002\tchr13\tfile0\tfile1\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large/HG002_GRCh38_v4.2.1_phased.vcf.gz\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/results/raw/HG002_pulsar_phased.vcf\t0\t0\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t91003\t0\nHG002\tchr14\tfile0\tfile1\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large/HG002_GRCh38_v4.2.1_phased.vcf.gz\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/results/raw/HG002_pulsar_phased.vcf\t0\t0\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t81221\t0\nHG002\tchr15\tfile0\tfile1\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large/HG002_GRCh38_v4.2.1_phased.vcf.gz\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/results/raw/HG002_pulsar_phased.vcf\t0\t0\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t72266\t0\nHG002\tchr16\tfile0\tfile1\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large/HG002_GRCh38_v4.2.1_phased.vcf.gz\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/results/raw/HG002_pulsar_phased.vcf\t0\t0\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t73989\t0\nHG002\tchr17\tfile0\tfile1\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large/HG002_GRCh38_v4.2.1_phased.vcf.gz\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/results/raw/HG002_pulsar_phased.vcf\t0\t0\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t64432\t0\nHG002\tchr18\tfile0\tfile1\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large/HG002_GRCh38_v4.2.1_phased.vcf.gz\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/results/raw/HG002_pulsar_phased.vcf\t0\t0\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t67035\t0\nHG002\tchr19\tfile0\tfile1\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large/HG002_GRCh38_v4.2.1_phased.vcf.gz\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/results/raw/HG002_pulsar_phased.vcf\t0\t0\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t58892\t0\nHG002\tchr2\tfile0\tfile1\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large/HG002_GRCh38_v4.2.1_phased.vcf.gz\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/results/raw/HG002_pulsar_phased.vcf\t0\t0\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t189713\t0\nHG002\tchr20\tfile0\tfile1\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large/HG002_GRCh38_v4.2.1_phased.vcf.gz\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/results/raw/HG002_pulsar_phased.vcf\t0\t0\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t53448\t0\nHG002\tchr21\tfile0\tfile1\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large/HG002_GRCh38_v4.2.1_phased.vcf.gz\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/results/raw/HG002_pulsar_phased.vcf\t0\t0\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t31479\t0\nHG002\tchr22\tfile0\tfile1\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large/HG002_GRCh38_v4.2.1_phased.vcf.gz\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/results/raw/HG002_pulsar_phased.vcf\t0\t0\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t32366\t0\nHG002\tchr3\tfile0\tfile1\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large/HG002_GRCh38_v4.2.1_phased.vcf.gz\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/results/raw/HG002_pulsar_phased.vcf\t1\t2\t1\t0\t0.0\t0/0\t0.0\t0\t0.0\t0\t0.0\t1\t0\t0.0\t0/0\t0.0\t0\t0.0\t0\t0.0\t173811\t0\nHG002\tchr4\tfile0\tfile1\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large/HG002_GRCh38_v4.2.1_phased.vcf.gz\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/results/raw/HG002_pulsar_phased.vcf\t0\t0\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t178308\t0\nHG002\tchr5\tfile0\tfile1\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large/HG002_GRCh38_v4.2.1_phased.vcf.gz\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/results/raw/HG002_pulsar_phased.vcf\t0\t0\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t167927\t0\nHG002\tchr6\tfile0\tfile1\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large/HG002_GRCh38_v4.2.1_phased.vcf.gz\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/results/raw/HG002_pulsar_phased.vcf\t4\t20\t16\t0\t0.0\t0/0\t0.0\t0\t0.0\t0\t0.0\t9\t0\t0.0\t0/0\t0.0\t0\t0.0\t0\t0.0\t163955\t0\nHG002\tchr7\tfile0\tfile1\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large/HG002_GRCh38_v4.2.1_phased.vcf.gz\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/results/raw/HG002_pulsar_phased.vcf\t0\t0\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t145928\t0\nHG002\tchr8\tfile0\tfile1\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large/HG002_GRCh38_v4.2.1_phased.vcf.gz\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/results/raw/HG002_pulsar_phased.vcf\t0\t0\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t139705\t0\nHG002\tchr9\tfile0\tfile1\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large/HG002_GRCh38_v4.2.1_phased.vcf.gz\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/results/raw/HG002_pulsar_phased.vcf\t0\t0\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t108001\t0\n"
}
```

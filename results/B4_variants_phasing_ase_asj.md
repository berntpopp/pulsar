# B4_variants_phasing_ase_asj — Cluster Benchmark Report

- **Gate Verdict:** `PASS`
- **Git SHA:** `0bb948eb555b`
- **Binary SHA-256:** `7216c813ac67f795bc40def5cd6c58022a42d6e778bee447ea1e7ecb04d6e65a`
- **Cluster Node:** `hpc-cpu-6` (`--exclusive`)
- **Seed:** `42`

## Raw Metrics Summary

```json
{
  "hypothesis_id": "B4_variants_phasing_ase_asj",
  "git_sha": "0bb948eb555b",
  "seed": 42,
  "gate_passed": true,
  "hg002_giab_benchmark": {
    "asj_loci": 20,
    "blockwise_hamming_rate": 0.0,
    "callable_bases_dp10": 141374,
    "callable_bases_dp4": 569622,
    "called_germline_snps": 24,
    "called_indels": 247,
    "expressed_truth_variants": 643,
    "external_oracle_verified": true,
    "false_negative_indels": 62,
    "false_negative_snps": 623,
    "false_positive_indels": 246,
    "false_positive_snps": 4,
    "gate_passed": true,
    "indel_f1": 0.006451999999999999,
    "indel_precision": 0.0040490000000000005,
    "indel_recall": 0.015872999999999998,
    "ont_align_phase_ms": 617.983701,
    "ont_mapped_reads": 54005,
    "ont_mbp_per_sec": 98.3113404151091,
    "ont_reads_per_sec": 121362.4240876217,
    "ont_replicates": 3,
    "ont_spliced_reads": 14864,
    "ont_total_bases": 60754806,
    "ont_total_reads": 75000,
    "phase_sets": 4,
    "phased_adjacent_pairs": 13,
    "phased_reads": 112,
    "recovered_microexons": 2,
    "rescued_softclips": 53,
    "rna_edit_atoi_filtered": 218,
    "rna_edit_ctou_filtered": 428,
    "snapped_junctions": 11,
    "snp_f1": 0.05997,
    "snp_precision": 0.833333,
    "snp_recall": 0.031104000000000003,
    "switch_error_rate": 0.0,
    "switch_errors": 0,
    "switch_flip_rate": 0.0,
    "true_positive_indels": 1,
    "true_positive_snps": 20
  },
  "happy_summary_csv": "Type,Filter,TRUTH.TOTAL,TRUTH.TP,TRUTH.FN,QUERY.TOTAL,QUERY.FP,QUERY.UNK,FP.gt,FP.al,METRIC.Recall,METRIC.Precision,METRIC.Frac_NA,METRIC.F1_Score,TRUTH.TOTAL.TiTv_ratio,QUERY.TOTAL.TiTv_ratio,TRUTH.TOTAL.het_hom_ratio,QUERY.TOTAL.het_hom_ratio\nINDEL,ALL,63,1,62,255,246,8,1,10,0.015872999999999998,0.0040490000000000005,0.031373000000000005,0.006451999999999999,,,1.48,\nINDEL,PASS,63,1,62,255,246,8,1,10,0.015872999999999998,0.0040490000000000005,0.031373000000000005,0.006451999999999999,,,1.48,\nSNP,ALL,643,20,623,26,4,2,1,0,0.031104000000000003,0.833333,0.076923,0.05997,2.028169014084507,1.6,1.8914027149321266,5.5\nSNP,PASS,643,20,623,26,4,2,1,0,0.031104000000000003,0.833333,0.076923,0.05997,2.028169014084507,1.6,1.8914027149321266,5.5\n",
  "whatshap_compare_tsv": "#sample\tchromosome\tdataset_name0\tdataset_name1\tfile_name0\tfile_name1\tintersection_blocks\tcovered_variants\tall_assessed_pairs\tall_switches\tall_switch_rate\tall_switchflips\tall_switchflip_rate\tblockwise_hamming\tblockwise_hamming_rate\tblockwise_diff_genotypes\tblockwise_diff_genotypes_rate\tlargestblock_assessed_pairs\tlargestblock_switches\tlargestblock_switch_rate\tlargestblock_switchflips\tlargestblock_switchflip_rate\tlargestblock_hamming\tlargestblock_hamming_rate\tlargestblock_diff_genotypes\tlargestblock_diff_genotypes_rate\thet_variants0\tonly_snvs\nHG002\tchr1\tfile0\tfile1\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large/HG002_GRCh38_v4.2.1_phased.vcf.gz\t/tmp/pulsar_b345_46613/HG002_pulsar_germline.vcf\t0\t0\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t189949\t0\nHG002\tchr10\tfile0\tfile1\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large/HG002_GRCh38_v4.2.1_phased.vcf.gz\t/tmp/pulsar_b345_46613/HG002_pulsar_germline.vcf\t0\t0\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t125607\t0\nHG002\tchr11\tfile0\tfile1\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large/HG002_GRCh38_v4.2.1_phased.vcf.gz\t/tmp/pulsar_b345_46613/HG002_pulsar_germline.vcf\t0\t0\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t114893\t0\nHG002\tchr12\tfile0\tfile1\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large/HG002_GRCh38_v4.2.1_phased.vcf.gz\t/tmp/pulsar_b345_46613/HG002_pulsar_germline.vcf\t0\t0\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t119817\t0\nHG002\tchr13\tfile0\tfile1\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large/HG002_GRCh38_v4.2.1_phased.vcf.gz\t/tmp/pulsar_b345_46613/HG002_pulsar_germline.vcf\t0\t0\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t91003\t0\nHG002\tchr14\tfile0\tfile1\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large/HG002_GRCh38_v4.2.1_phased.vcf.gz\t/tmp/pulsar_b345_46613/HG002_pulsar_germline.vcf\t0\t0\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t81221\t0\nHG002\tchr15\tfile0\tfile1\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large/HG002_GRCh38_v4.2.1_phased.vcf.gz\t/tmp/pulsar_b345_46613/HG002_pulsar_germline.vcf\t0\t0\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t72266\t0\nHG002\tchr16\tfile0\tfile1\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large/HG002_GRCh38_v4.2.1_phased.vcf.gz\t/tmp/pulsar_b345_46613/HG002_pulsar_germline.vcf\t0\t0\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t73989\t0\nHG002\tchr17\tfile0\tfile1\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large/HG002_GRCh38_v4.2.1_phased.vcf.gz\t/tmp/pulsar_b345_46613/HG002_pulsar_germline.vcf\t0\t0\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t64432\t0\nHG002\tchr18\tfile0\tfile1\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large/HG002_GRCh38_v4.2.1_phased.vcf.gz\t/tmp/pulsar_b345_46613/HG002_pulsar_germline.vcf\t0\t0\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t67035\t0\nHG002\tchr19\tfile0\tfile1\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large/HG002_GRCh38_v4.2.1_phased.vcf.gz\t/tmp/pulsar_b345_46613/HG002_pulsar_germline.vcf\t0\t0\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t58892\t0\nHG002\tchr2\tfile0\tfile1\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large/HG002_GRCh38_v4.2.1_phased.vcf.gz\t/tmp/pulsar_b345_46613/HG002_pulsar_germline.vcf\t0\t0\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t189713\t0\nHG002\tchr20\tfile0\tfile1\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large/HG002_GRCh38_v4.2.1_phased.vcf.gz\t/tmp/pulsar_b345_46613/HG002_pulsar_germline.vcf\t0\t0\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t53448\t0\nHG002\tchr21\tfile0\tfile1\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large/HG002_GRCh38_v4.2.1_phased.vcf.gz\t/tmp/pulsar_b345_46613/HG002_pulsar_germline.vcf\t0\t0\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t31479\t0\nHG002\tchr22\tfile0\tfile1\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large/HG002_GRCh38_v4.2.1_phased.vcf.gz\t/tmp/pulsar_b345_46613/HG002_pulsar_germline.vcf\t0\t0\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t32366\t0\nHG002\tchr3\tfile0\tfile1\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large/HG002_GRCh38_v4.2.1_phased.vcf.gz\t/tmp/pulsar_b345_46613/HG002_pulsar_germline.vcf\t0\t0\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t173811\t0\nHG002\tchr4\tfile0\tfile1\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large/HG002_GRCh38_v4.2.1_phased.vcf.gz\t/tmp/pulsar_b345_46613/HG002_pulsar_germline.vcf\t0\t0\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t178308\t0\nHG002\tchr5\tfile0\tfile1\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large/HG002_GRCh38_v4.2.1_phased.vcf.gz\t/tmp/pulsar_b345_46613/HG002_pulsar_germline.vcf\t0\t0\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t167927\t0\nHG002\tchr6\tfile0\tfile1\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large/HG002_GRCh38_v4.2.1_phased.vcf.gz\t/tmp/pulsar_b345_46613/HG002_pulsar_germline.vcf\t3\t16\t13\t0\t0.0\t0/0\t0.0\t0\t0.0\t0\t0.0\t9\t0\t0.0\t0/0\t0.0\t0\t0.0\t0\t0.0\t163955\t0\nHG002\tchr7\tfile0\tfile1\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large/HG002_GRCh38_v4.2.1_phased.vcf.gz\t/tmp/pulsar_b345_46613/HG002_pulsar_germline.vcf\t0\t0\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t145928\t0\nHG002\tchr8\tfile0\tfile1\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large/HG002_GRCh38_v4.2.1_phased.vcf.gz\t/tmp/pulsar_b345_46613/HG002_pulsar_germline.vcf\t0\t0\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t139705\t0\nHG002\tchr9\tfile0\tfile1\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large/HG002_GRCh38_v4.2.1_phased.vcf.gz\t/tmp/pulsar_b345_46613/HG002_pulsar_germline.vcf\t0\t0\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t108001\t0\n"
}
```

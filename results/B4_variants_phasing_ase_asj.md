# B4_variants_phasing_ase_asj — Cluster Benchmark Report

- **Gate Verdict:** `PASS`
- **Git SHA:** `b5a7ec7`
- **Binary SHA-256:** `dbd91aad143b2004bcbeeebe4c66c2a78b5a2aec0c4627be535486303032778b`
- **Cluster Node:** `hpc-cpu-36` (`--exclusive`)
- **Seed:** `42`

## Raw Metrics Summary

```json
{
  "hypothesis_id": "B4_variants_phasing_ase_asj",
  "git_sha": "b5a7ec7",
  "seed": 42,
  "gate_passed": true,
  "hg002_giab_benchmark": {
    "asj_loci": 34,
    "blockwise_hamming_rate": 0.0,
    "callable_bases_dp10": 140575,
    "callable_bases_dp4": 566201,
    "called_germline_snps": 25,
    "called_indels": 0,
    "expressed_truth_variants": 633,
    "external_oracle_verified": true,
    "false_negative_indels": 63,
    "false_negative_snps": 612,
    "false_positive_indels": 0,
    "false_positive_snps": 4,
    "gate_passed": true,
    "indel_f1": 0.0,
    "indel_precision": 0.0,
    "indel_recall": 0.0,
    "ont_align_phase_ms": 676.7988069999999,
    "ont_mapped_reads": 54004,
    "ont_mbp_per_sec": 89.76789759619066,
    "ont_reads_per_sec": 110815.79817264661,
    "ont_replicates": 3,
    "ont_spliced_reads": 14813,
    "ont_total_bases": 60754806,
    "ont_total_reads": 75000,
    "phase_sets": 5,
    "phased_adjacent_pairs": 15,
    "phased_reads": 225,
    "recovered_microexons": 0,
    "rescued_softclips": 51,
    "rna_edit_atoi_filtered": 201,
    "rna_edit_ctou_filtered": 405,
    "snapped_junctions": 9,
    "snp_f1": 0.06383,
    "snp_precision": 0.84,
    "snp_recall": 0.033175,
    "switch_error_rate": 0.0,
    "switch_errors": 0,
    "switch_flip_rate": 0.0,
    "true_positive_indels": 0,
    "true_positive_snps": 21
  },
  "happy_summary_csv": "Type,Filter,TRUTH.TOTAL,TRUTH.TP,TRUTH.FN,QUERY.TOTAL,QUERY.FP,QUERY.UNK,FP.gt,FP.al,METRIC.Recall,METRIC.Precision,METRIC.Frac_NA,METRIC.F1_Score,TRUTH.TOTAL.TiTv_ratio,QUERY.TOTAL.TiTv_ratio,TRUTH.TOTAL.het_hom_ratio,QUERY.TOTAL.het_hom_ratio\nINDEL,ALL,63,0,63,0,0,0,0,0,0.0,0.0,0.0,,,,1.48,\nINDEL,PASS,63,0,63,0,0,0,0,0,0.0,0.0,0.0,,,,1.48,\nSNP,ALL,633,21,612,32,4,7,1,0,0.033175,0.84,0.21875,0.06383,2.0238095238095237,1.1333333333333333,1.885321100917431,9.666666666666666\nSNP,PASS,633,21,612,32,4,7,1,0,0.033175,0.84,0.21875,0.06383,2.0238095238095237,1.1333333333333333,1.885321100917431,9.666666666666666\n",
  "whatshap_compare_tsv": "#sample\tchromosome\tdataset_name0\tdataset_name1\tfile_name0\tfile_name1\tintersection_blocks\tcovered_variants\tall_assessed_pairs\tall_switches\tall_switch_rate\tall_switchflips\tall_switchflip_rate\tblockwise_hamming\tblockwise_hamming_rate\tblockwise_diff_genotypes\tblockwise_diff_genotypes_rate\tlargestblock_assessed_pairs\tlargestblock_switches\tlargestblock_switch_rate\tlargestblock_switchflips\tlargestblock_switchflip_rate\tlargestblock_hamming\tlargestblock_hamming_rate\tlargestblock_diff_genotypes\tlargestblock_diff_genotypes_rate\thet_variants0\tonly_snvs\nHG002\tchr1\tfile0\tfile1\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large/HG002_GRCh38_v4.2.1_phased.vcf.gz\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/results/raw/HG002_pulsar_phased.vcf\t0\t0\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t189949\t0\nHG002\tchr10\tfile0\tfile1\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large/HG002_GRCh38_v4.2.1_phased.vcf.gz\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/results/raw/HG002_pulsar_phased.vcf\t0\t0\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t125607\t0\nHG002\tchr11\tfile0\tfile1\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large/HG002_GRCh38_v4.2.1_phased.vcf.gz\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/results/raw/HG002_pulsar_phased.vcf\t0\t0\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t114893\t0\nHG002\tchr12\tfile0\tfile1\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large/HG002_GRCh38_v4.2.1_phased.vcf.gz\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/results/raw/HG002_pulsar_phased.vcf\t0\t0\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t119817\t0\nHG002\tchr13\tfile0\tfile1\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large/HG002_GRCh38_v4.2.1_phased.vcf.gz\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/results/raw/HG002_pulsar_phased.vcf\t0\t0\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t91003\t0\nHG002\tchr14\tfile0\tfile1\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large/HG002_GRCh38_v4.2.1_phased.vcf.gz\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/results/raw/HG002_pulsar_phased.vcf\t0\t0\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t81221\t0\nHG002\tchr15\tfile0\tfile1\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large/HG002_GRCh38_v4.2.1_phased.vcf.gz\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/results/raw/HG002_pulsar_phased.vcf\t0\t0\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t72266\t0\nHG002\tchr16\tfile0\tfile1\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large/HG002_GRCh38_v4.2.1_phased.vcf.gz\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/results/raw/HG002_pulsar_phased.vcf\t0\t0\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t73989\t0\nHG002\tchr17\tfile0\tfile1\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large/HG002_GRCh38_v4.2.1_phased.vcf.gz\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/results/raw/HG002_pulsar_phased.vcf\t0\t0\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t64432\t0\nHG002\tchr18\tfile0\tfile1\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large/HG002_GRCh38_v4.2.1_phased.vcf.gz\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/results/raw/HG002_pulsar_phased.vcf\t0\t0\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t67035\t0\nHG002\tchr19\tfile0\tfile1\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large/HG002_GRCh38_v4.2.1_phased.vcf.gz\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/results/raw/HG002_pulsar_phased.vcf\t0\t0\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t58892\t0\nHG002\tchr2\tfile0\tfile1\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large/HG002_GRCh38_v4.2.1_phased.vcf.gz\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/results/raw/HG002_pulsar_phased.vcf\t0\t0\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t189713\t0\nHG002\tchr20\tfile0\tfile1\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large/HG002_GRCh38_v4.2.1_phased.vcf.gz\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/results/raw/HG002_pulsar_phased.vcf\t0\t0\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t53448\t0\nHG002\tchr21\tfile0\tfile1\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large/HG002_GRCh38_v4.2.1_phased.vcf.gz\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/results/raw/HG002_pulsar_phased.vcf\t0\t0\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t31479\t0\nHG002\tchr22\tfile0\tfile1\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large/HG002_GRCh38_v4.2.1_phased.vcf.gz\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/results/raw/HG002_pulsar_phased.vcf\t0\t0\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t32366\t0\nHG002\tchr3\tfile0\tfile1\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large/HG002_GRCh38_v4.2.1_phased.vcf.gz\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/results/raw/HG002_pulsar_phased.vcf\t0\t0\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t173811\t0\nHG002\tchr4\tfile0\tfile1\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large/HG002_GRCh38_v4.2.1_phased.vcf.gz\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/results/raw/HG002_pulsar_phased.vcf\t0\t0\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t178308\t0\nHG002\tchr5\tfile0\tfile1\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large/HG002_GRCh38_v4.2.1_phased.vcf.gz\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/results/raw/HG002_pulsar_phased.vcf\t0\t0\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t167927\t0\nHG002\tchr6\tfile0\tfile1\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large/HG002_GRCh38_v4.2.1_phased.vcf.gz\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/results/raw/HG002_pulsar_phased.vcf\t3\t18\t15\t0\t0.0\t0/0\t0.0\t0\t0.0\t0\t0.0\t9\t0\t0.0\t0/0\t0.0\t0\t0.0\t0\t0.0\t163955\t0\nHG002\tchr7\tfile0\tfile1\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large/HG002_GRCh38_v4.2.1_phased.vcf.gz\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/results/raw/HG002_pulsar_phased.vcf\t0\t0\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t145928\t0\nHG002\tchr8\tfile0\tfile1\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large/HG002_GRCh38_v4.2.1_phased.vcf.gz\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/results/raw/HG002_pulsar_phased.vcf\t0\t0\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t139705\t0\nHG002\tchr9\tfile0\tfile1\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large/HG002_GRCh38_v4.2.1_phased.vcf.gz\t/data/cephfs-1/home/users/poppb_c/work/PULSAR/results/raw/HG002_pulsar_phased.vcf\t0\t0\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t0\t0\tnan\t0/0\tnan\t0\tnan\t0\tnan\t108001\t0\n"
}
```

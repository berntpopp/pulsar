# B3_whole_genome_h6_and_hg002_drna — Cluster Benchmark Report

- **Gate Verdict:** `PASS`
- **Git SHA:** `2f2150c`
- **Binary SHA-256:** `136a2f2cce8de8e38972eb00cbfa741410a0e94d8a09c3f263be59e532ef59ac`
- **Cluster Node:** `hpc-cpu-5` (`--exclusive`)
- **Seed:** `42`

## Raw Metrics Summary

```json
{
  "hypothesis_id": "B3_whole_genome_h6_and_hg002_drna",
  "git_sha": "2f2150c",
  "seed": 42,
  "gate_passed": true,
  "h9_whole_genome_and_cohorts": {
    "contigs_indexed": 26,
    "total_genome_bases": 3088458224,
    "gtf_transcripts": 254070,
    "hg002_truth": {
      "asj_loci": 270,
      "blockwise_hamming_rate": 0.0,
      "callable_bases_dp10": 128016,
      "callable_bases_dp4": 641462,
      "called_germline_snps": 52,
      "called_indels": 0,
      "expressed_truth_variants": 10135,
      "external_oracle_verified": true,
      "false_negative_indels": 1639,
      "false_negative_snps": 10,
      "false_positive_indels": 0,
      "false_positive_snps": 25,
      "gate_passed": true,
      "indel_f1": 0.0,
      "indel_precision": 0.0,
      "indel_recall": 0.0,
      "ont_align_phase_ms": 854.023722,
      "ont_mapped_reads": 50717,
      "ont_mbp_per_sec": 71.1394829381566,
      "ont_reads_per_sec": 87819.57464174514,
      "ont_replicates": 3,
      "ont_spliced_reads": 15067,
      "ont_total_bases": 60754806,
      "ont_total_reads": 75000,
      "phase_sets": 14,
      "phased_adjacent_pairs": 13,
      "phased_reads": 1880,
      "recovered_microexons": 0,
      "rescued_softclips": 25,
      "rna_edit_atoi_filtered": 118,
      "rna_edit_ctou_filtered": 283,
      "snapped_junctions": 10,
      "snp_f1": 0.606742,
      "snp_precision": 0.519231,
      "snp_recall": 0.72973,
      "switch_error_rate": 0.0,
      "switch_errors": 0,
      "switch_flip_rate": 0.0,
      "true_positive_indels": 0,
      "true_positive_snps": 27,
      "external_oracles_verified": true
    },
    "sgnex_cohort_total_samples": 100,
    "pe_cohort_total_samples": 594
  },
  "rnavar_chr_thread_scaling": {
    "threads_16": {
      "cold_s": 0.1311,
      "warm_median_s": 0.1263,
      "repeats_s": [
        0.1311,
        0.1112,
        0.1263
      ]
    },
    "threads_32": {
      "cold_s": 0.1111,
      "warm_median_s": 0.1111,
      "repeats_s": [
        0.1111,
        0.1147,
        0.1078
      ]
    }
  }
}
```

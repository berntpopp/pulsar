# B6_splicing_outliers_cohort — Cluster Benchmark Report

- **Gate Verdict:** `PASS`
- **Git SHA:** `21ca14e`
- **Binary SHA-256:** `f4808aebb1f8ef0f83f1f79f5cf02b228b4e772b20ec201c9b5e43cb85b8bb3c`
- **Cluster Node:** `hpc-cpu-30` (`--exclusive`)
- **Seed:** `42`

## Raw Metrics Summary

```json
{
  "hypothesis_id": "B6_splicing_outliers_cohort",
  "method_name": "Intron-Jaccard Beta-Binomial Screen",
  "git_sha": "21ca14e",
  "seed": 42,
  "gate_passed": true,
  "threads_16_sec": 0.0972,
  "threads_32_sec": 0.0943,
  "injected_outlier_events": 48,
  "alignment_accuracy": {
    "mapping_precision": 0.9994999499949995,
    "mapping_recall": 0.9994,
    "mapping_f1": 0.9994499724986249,
    "base_cigar_accuracy": 0.9990552974876835,
    "edit_diff": 0.0183,
    "junction_f1_0bp": 0.9841269841269841,
    "junction_f1_10bp": 0.9841269841269841,
    "snp_f1": 1.0,
    "indel_f1": 0.959480122324159,
    "editing_fpr": 0.0,
    "mec_switch_error": 0.002803364036844213,
    "phase_block_n50": 6648,
    "ase_spearman_r": 1.0,
    "asj_f1": 0.9990295031055901,
    "cohort_outlier_auprc": 1.0
  }
}
```

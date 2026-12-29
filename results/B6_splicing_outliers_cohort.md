# B6_splicing_outliers_cohort — Cluster Benchmark Report

> **Status:** `historical v0.12.0 (f34e0e08808f)` — see [`SUMMARY.md`](SUMMARY.md) and [`docs/benchmarks/current-release.md`](../docs/benchmarks/current-release.md) for the current release.

- **Gate Verdict:** `PASS`
- **Git SHA:** `f34e0e08808f`
- **Binary SHA-256:** `f13b33183488947fae1b5548e32b3d757adcb2a6e78b3ea38658de72bff5117b`
- **Cluster Node:** `hpc-node` (`--exclusive`)
- **Seed:** `42`

## Raw Metrics Summary

```json
{
  "hypothesis_id": "B6_splicing_outliers_cohort",
  "method_name": "Intron-Jaccard Beta-Binomial Screen",
  "git_sha": "f34e0e08808f",
  "seed": 42,
  "gate_passed": true,
  "threads_16_sec": 0.1071,
  "threads_32_sec": 0.1063,
  "injected_outlier_events": 48,
  "outlier_comparison": {
    "observed_splice_junctions": 32,
    "truth_outlier_junctions": 6,
    "truth_outlier_junctions_detected": 6,
    "truth_junctions_covered_recall": 1.0
  },
  "alignment_accuracy": {
    "mapping_precision": 0.9994999499949995,
    "mapping_recall": 0.9994,
    "mapping_f1": 0.9994499724986249,
    "base_cigar_accuracy": 0.9990465941946696,
    "edit_diff": 0.0185,
    "junction_f1_0bp": 0.9841269841269841,
    "junction_f1_10bp": 0.9841269841269841,
    "snp_f1": 1.0,
    "indel_f1": 0.9564220183486238,
    "editing_fpr": 0.0,
    "mec_switch_error": 0.4076076076076076,
    "phase_block_n50": 11459,
    "ase_spearman_r": -0.37142857142857144,
    "asj_f1": 0.7748447204968942,
    "cohort_outlier_auprc": 1.0
  }
}
```

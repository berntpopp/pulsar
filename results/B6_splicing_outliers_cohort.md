# B6_splicing_outliers_cohort — Cluster Benchmark Report

- **Gate Verdict:** `PASS`
- **Git SHA:** `b9188b9d6351`
- **Binary SHA-256:** `9b715aa2b82031a71dff27772282c110d82b08487f365d8848c54a897736f0f1`
- **Cluster Node:** `hpc-cpu-27` (`--exclusive`)
- **Seed:** `42`

## Raw Metrics Summary

```json
{
  "hypothesis_id": "B6_splicing_outliers_cohort",
  "method_name": "Intron-Jaccard Beta-Binomial Screen",
  "git_sha": "b9188b9d6351",
  "seed": 42,
  "gate_passed": true,
  "threads_16_sec": 0.108,
  "threads_32_sec": 0.105,
  "injected_outlier_events": 48,
  "alignment_accuracy": {
    "mapping_precision": 0.9994999499949995,
    "mapping_recall": 0.9994,
    "mapping_f1": 0.9994499724986249,
    "base_cigar_accuracy": 0.9990492435545557,
    "edit_diff": 0.0184,
    "junction_f1_0bp": 0.9841269841269841,
    "junction_f1_10bp": 0.9841269841269841,
    "snp_f1": 1.0,
    "indel_f1": 0.9568042813455657,
    "editing_fpr": 0.0,
    "mec_switch_error": 0.4076076076076076,
    "phase_block_n50": 11459,
    "ase_spearman_r": -0.37142857142857144,
    "asj_f1": 0.7748447204968942,
    "cohort_outlier_auprc": 1.0
  }
}
```

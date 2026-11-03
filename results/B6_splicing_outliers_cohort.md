# B6_splicing_outliers_cohort — Cluster Benchmark Report

- **Gate Verdict:** `PASS`
- **Git SHA:** `82bedbc`
- **Binary SHA-256:** `d64ed0fc5613a66ff7834a2f02881a97a62e6e4a339219f56fcc95dd6021a146`
- **Cluster Node:** `hpc-cpu-55` (`--exclusive`)
- **Seed:** `42`

## Raw Metrics Summary

```json
{
  "hypothesis_id": "B6_splicing_outliers_cohort",
  "method_name": "Intron-Jaccard Beta-Binomial Screen",
  "git_sha": "82bedbc",
  "seed": 42,
  "gate_passed": true,
  "threads_16_sec": 0.0952,
  "threads_32_sec": 0.095,
  "injected_outlier_events": 48,
  "alignment_accuracy": {
    "mapping_precision": 0.9295302013422819,
    "mapping_recall": 0.8864,
    "mapping_f1": 0.9074529074529075,
    "base_cigar_accuracy": 0.7457,
    "edit_diff": 0.4525,
    "junction_f1_0bp": 0.9696969696969697,
    "junction_f1_10bp": 1.0,
    "snp_f1": 1.0,
    "indel_f1": 0.5283440379782184,
    "editing_fpr": 0.0,
    "mec_switch_error": 0.1256,
    "phase_block_n50": 11458,
    "ase_spearman_r": -0.8285714285714286,
    "asj_f1": 0.0,
    "cohort_outlier_auprc": 1.0
  }
}
```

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
  "threads_16_sec": 0.149,
  "threads_32_sec": 0.1614,
  "injected_outlier_events": 48,
  "alignment_accuracy": {
    "mapping_precision": 0.9985988791032826,
    "mapping_recall": 0.9978,
    "mapping_f1": 0.9981992797118847,
    "base_cigar_accuracy": 0.9979715274510188,
    "edit_diff": 0.0572,
    "junction_f1_0bp": 1.0,
    "junction_f1_10bp": 1.0,
    "snp_f1": 1.0,
    "indel_f1": 0.9542027366657359,
    "editing_fpr": 0.0,
    "mec_switch_error": 0.0034703683929524828,
    "phase_block_n50": 6659,
    "ase_spearman_r": 1.0,
    "asj_f1": 0.9970952749806352,
    "cohort_outlier_auprc": 1.0
  }
}
```

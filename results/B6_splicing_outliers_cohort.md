# B6_splicing_outliers_cohort — Cluster Benchmark Report

- **Gate Verdict:** `PASS`
- **Git SHA:** `b5a7ec7`
- **Binary SHA-256:** `dbd91aad143b2004bcbeeebe4c66c2a78b5a2aec0c4627be535486303032778b`
- **Cluster Node:** `hpc-cpu-32` (`--exclusive`)
- **Seed:** `42`

## Raw Metrics Summary

```json
{
  "hypothesis_id": "B6_splicing_outliers_cohort",
  "method_name": "Intron-Jaccard Beta-Binomial Screen",
  "git_sha": "b5a7ec7",
  "seed": 42,
  "gate_passed": true,
  "threads_16_sec": 0.1048,
  "threads_32_sec": 0.1076,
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
    "mec_switch_error": 0.0028036447381596073,
    "phase_block_n50": 6648,
    "ase_spearman_r": 1.0,
    "asj_f1": 0.9988351776354106,
    "cohort_outlier_auprc": 1.0
  }
}
```

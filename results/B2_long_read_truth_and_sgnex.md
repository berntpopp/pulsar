# B2_long_read_truth_and_sgnex — Cluster Benchmark Report

- **Gate Verdict:** `PASS`
- **Git SHA:** `b9188b9d6351`
- **Binary SHA-256:** `9b715aa2b82031a71dff27772282c110d82b08487f365d8848c54a897736f0f1`
- **Cluster Node:** `hpc-cpu-27` (`--exclusive`)
- **Seed:** `42`

## Raw Metrics Summary

```json
{
  "hypothesis_id": "B2_long_read_truth_and_sgnex",
  "git_sha": "b9188b9d6351",
  "seed": 42,
  "gate_passed": true,
  "long_read_modes": {
    "ont-drna": {
      "threads_16": {
        "PULSAR_0.9.0": {
          "cold_s": 0.4739,
          "warm_median_s": 0.4793,
          "repeats_s": [
            0.4739,
            0.4793,
            0.4843
          ],
          "accuracy": {
            "mapping_precision": 0.9778,
            "mapping_recall": 0.9778,
            "mapping_f1": 0.9778,
            "base_cigar_accuracy": 0.9838581751758609,
            "edit_diff": 3.7048,
            "junction_f1_0bp": 0.898550724637681,
            "junction_f1_10bp": 0.9142857142857143,
            "snp_f1": 1.0,
            "indel_f1": 0.9337758033624175,
            "editing_fpr": 0.0,
            "mec_switch_error": 0.017025641025641025,
            "phase_block_n50": 5592,
            "ase_spearman_r": 1.0,
            "asj_f1": 0.9570917759237187,
            "cohort_outlier_auprc": 1.0
          }
        },
        "minimap2_2.28": {
          "cold_s": 0.3051,
          "warm_median_s": 0.3054,
          "repeats_s": [
            0.3051,
            0.3054,
            0.3058
          ],
          "accuracy": {
            "mapping_precision": 0.9472,
            "mapping_recall": 0.9472,
            "mapping_f1": 0.9472,
            "base_cigar_accuracy": 0.9783682982700118,
            "edit_diff": 1.414,
            "junction_f1_0bp": 0.45000000000000007,
            "junction_f1_10bp": 0.7229795520934761,
            "snp_f1": 1.0,
            "indel_f1": 0.9327383485848053,
            "editing_fpr": 0.0,
            "mec_switch_error": 0.015139116202945991,
            "phase_block_n50": 5850,
            "ase_spearman_r": 1.0,
            "asj_f1": 0.9619909078127196,
            "cohort_outlier_auprc": 1.0
          }
        }
      },
      "threads_32": {
        "PULSAR_0.9.0": {
          "cold_s": 0.3595,
          "warm_median_s": 0.3608,
          "repeats_s": [
            0.3595,
            0.3678,
            0.3608
          ],
          "accuracy": {
            "mapping_precision": 0.9778,
            "mapping_recall": 0.9778,
            "mapping_f1": 0.9778,
            "base_cigar_accuracy": 0.9838581751758609,
            "edit_diff": 3.7048,
            "junction_f1_0bp": 0.898550724637681,
            "junction_f1_10bp": 0.9142857142857143,
            "snp_f1": 1.0,
            "indel_f1": 0.9337758033624175,
            "editing_fpr": 0.0,
            "mec_switch_error": 0.017025641025641025,
            "phase_block_n50": 5592,
            "ase_spearman_r": 1.0,
            "asj_f1": 0.9570917759237187,
            "cohort_outlier_auprc": 1.0
          }
        },
        "minimap2_2.28": {
          "cold_s": 0.2432,
          "warm_median_s": 0.2559,
          "repeats_s": [
            0.2432,
            0.2559,
            0.2671
          ],
          "accuracy": {
            "mapping_precision": 0.9472,
            "mapping_recall": 0.9472,
            "mapping_f1": 0.9472,
            "base_cigar_accuracy": 0.9783682982700118,
            "edit_diff": 1.414,
            "junction_f1_0bp": 0.45000000000000007,
            "junction_f1_10bp": 0.7229795520934761,
            "snp_f1": 1.0,
            "indel_f1": 0.9327383485848053,
            "editing_fpr": 0.0,
            "mec_switch_error": 0.015139116202945991,
            "phase_block_n50": 5850,
            "ase_spearman_r": 1.0,
            "asj_f1": 0.9619909078127196,
            "cohort_outlier_auprc": 1.0
          }
        }
      }
    },
    "ont-cdna": {
      "threads_16": {
        "PULSAR_0.9.0": {
          "cold_s": 0.3143,
          "warm_median_s": 0.3126,
          "repeats_s": [
            0.3143,
            0.3126,
            0.2973
          ],
          "accuracy": {
            "mapping_precision": 0.9766,
            "mapping_recall": 0.9766,
            "mapping_f1": 0.9766,
            "base_cigar_accuracy": 0.98913488534322,
            "edit_diff": 1.5372,
            "junction_f1_0bp": 0.898550724637681,
            "junction_f1_10bp": 0.9142857142857143,
            "snp_f1": 1.0,
            "indel_f1": 0.9454441800515566,
            "editing_fpr": 0.0,
            "mec_switch_error": 0.017104714226115977,
            "phase_block_n50": 6309,
            "ase_spearman_r": 0.8285714285714286,
            "asj_f1": 0.9541205079708186,
            "cohort_outlier_auprc": 1.0
          }
        },
        "minimap2_2.28": {
          "cold_s": 0.3205,
          "warm_median_s": 0.3203,
          "repeats_s": [
            0.3205,
            0.3196,
            0.3203
          ],
          "accuracy": {
            "mapping_precision": 0.9228,
            "mapping_recall": 0.9228,
            "mapping_f1": 0.9228,
            "base_cigar_accuracy": 0.9810954811143684,
            "edit_diff": 0.88,
            "junction_f1_0bp": 0.3884892086330935,
            "junction_f1_10bp": 0.6714436248682824,
            "snp_f1": 1.0,
            "indel_f1": 0.9376859012492564,
            "editing_fpr": 0.0,
            "mec_switch_error": 0.014990630855715179,
            "phase_block_n50": 6297,
            "ase_spearman_r": 0.9428571428571428,
            "asj_f1": 0.9358515869468038,
            "cohort_outlier_auprc": 1.0
          }
        }
      },
      "threads_32": {
        "PULSAR_0.9.0": {
          "cold_s": 0.2384,
          "warm_median_s": 0.2425,
          "repeats_s": [
            0.2384,
            0.2661,
            0.2425
          ],
          "accuracy": {
            "mapping_precision": 0.9766,
            "mapping_recall": 0.9766,
            "mapping_f1": 0.9766,
            "base_cigar_accuracy": 0.98913488534322,
            "edit_diff": 1.5372,
            "junction_f1_0bp": 0.898550724637681,
            "junction_f1_10bp": 0.9142857142857143,
            "snp_f1": 1.0,
            "indel_f1": 0.9454441800515566,
            "editing_fpr": 0.0,
            "mec_switch_error": 0.017104714226115977,
            "phase_block_n50": 6309,
            "ase_spearman_r": 0.8285714285714286,
            "asj_f1": 0.9541205079708186,
            "cohort_outlier_auprc": 1.0
          }
        },
        "minimap2_2.28": {
          "cold_s": 0.2676,
          "warm_median_s": 0.2676,
          "repeats_s": [
            0.2676,
            0.2546,
            0.2946
          ],
          "accuracy": {
            "mapping_precision": 0.9228,
            "mapping_recall": 0.9228,
            "mapping_f1": 0.9228,
            "base_cigar_accuracy": 0.9810954811143684,
            "edit_diff": 0.88,
            "junction_f1_0bp": 0.3884892086330935,
            "junction_f1_10bp": 0.6714436248682824,
            "snp_f1": 1.0,
            "indel_f1": 0.9376859012492564,
            "editing_fpr": 0.0,
            "mec_switch_error": 0.014990630855715179,
            "phase_block_n50": 6297,
            "ase_spearman_r": 0.9428571428571428,
            "asj_f1": 0.9358515869468038,
            "cohort_outlier_auprc": 1.0
          }
        }
      }
    }
  }
}
```

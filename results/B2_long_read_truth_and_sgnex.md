# B2_long_read_truth_and_sgnex — Cluster Benchmark Report

- **Gate Verdict:** `PASS`
- **Git SHA:** `21ca14e`
- **Binary SHA-256:** `f4808aebb1f8ef0f83f1f79f5cf02b228b4e772b20ec201c9b5e43cb85b8bb3c`
- **Cluster Node:** `hpc-cpu-30` (`--exclusive`)
- **Seed:** `42`

## Raw Metrics Summary

```json
{
  "hypothesis_id": "B2_long_read_truth_and_sgnex",
  "git_sha": "21ca14e",
  "seed": 42,
  "gate_passed": true,
  "long_read_modes": {
    "ont-drna": {
      "threads_16": {
        "PULSAR_0.6.0": {
          "cold_s": 0.3226,
          "warm_median_s": 0.3345,
          "repeats_s": [
            0.3226,
            0.336,
            0.3345
          ],
          "accuracy": {
            "mapping_precision": 0.9778,
            "mapping_recall": 0.9778,
            "mapping_f1": 0.9778,
            "base_cigar_accuracy": 0.9838635592696171,
            "edit_diff": 3.7006,
            "junction_f1_0bp": 0.898550724637681,
            "junction_f1_10bp": 0.9142857142857143,
            "snp_f1": 1.0,
            "indel_f1": 0.9337758033624175,
            "editing_fpr": 0.0,
            "mec_switch_error": 0.017025641025641025,
            "phase_block_n50": 5592,
            "ase_spearman_r": 1.0,
            "asj_f1": 0.9570439646082611,
            "cohort_outlier_auprc": 1.0
          }
        },
        "minimap2_2.28": {
          "cold_s": 0.2457,
          "warm_median_s": 0.2462,
          "repeats_s": [
            0.2457,
            0.2462,
            0.2462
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
        "PULSAR_0.6.0": {
          "cold_s": 0.2674,
          "warm_median_s": 0.2662,
          "repeats_s": [
            0.2674,
            0.2662,
            0.2513
          ],
          "accuracy": {
            "mapping_precision": 0.9778,
            "mapping_recall": 0.9778,
            "mapping_f1": 0.9778,
            "base_cigar_accuracy": 0.9838635592696171,
            "edit_diff": 3.7006,
            "junction_f1_0bp": 0.898550724637681,
            "junction_f1_10bp": 0.9142857142857143,
            "snp_f1": 1.0,
            "indel_f1": 0.9337758033624175,
            "editing_fpr": 0.0,
            "mec_switch_error": 0.017025641025641025,
            "phase_block_n50": 5592,
            "ase_spearman_r": 1.0,
            "asj_f1": 0.9570439646082611,
            "cohort_outlier_auprc": 1.0
          }
        },
        "minimap2_2.28": {
          "cold_s": 0.1527,
          "warm_median_s": 0.1535,
          "repeats_s": [
            0.1527,
            0.1535,
            0.1544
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
        "PULSAR_0.6.0": {
          "cold_s": 0.2209,
          "warm_median_s": 0.222,
          "repeats_s": [
            0.2209,
            0.222,
            0.2256
          ],
          "accuracy": {
            "mapping_precision": 0.9768,
            "mapping_recall": 0.9768,
            "mapping_f1": 0.9768,
            "base_cigar_accuracy": 0.9891510471927282,
            "edit_diff": 1.5344,
            "junction_f1_0bp": 0.898550724637681,
            "junction_f1_10bp": 0.9142857142857143,
            "snp_f1": 1.0,
            "indel_f1": 0.945493753718025,
            "editing_fpr": 0.0,
            "mec_switch_error": 0.017104714226115977,
            "phase_block_n50": 6309,
            "ase_spearman_r": 0.8285714285714286,
            "asj_f1": 0.9541205079708186,
            "cohort_outlier_auprc": 1.0
          }
        },
        "minimap2_2.28": {
          "cold_s": 0.2556,
          "warm_median_s": 0.2548,
          "repeats_s": [
            0.2556,
            0.2548,
            0.2544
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
        "PULSAR_0.6.0": {
          "cold_s": 0.2013,
          "warm_median_s": 0.1852,
          "repeats_s": [
            0.2013,
            0.1727,
            0.1852
          ],
          "accuracy": {
            "mapping_precision": 0.9768,
            "mapping_recall": 0.9768,
            "mapping_f1": 0.9768,
            "base_cigar_accuracy": 0.9891510471927282,
            "edit_diff": 1.5344,
            "junction_f1_0bp": 0.898550724637681,
            "junction_f1_10bp": 0.9142857142857143,
            "snp_f1": 1.0,
            "indel_f1": 0.945493753718025,
            "editing_fpr": 0.0,
            "mec_switch_error": 0.017104714226115977,
            "phase_block_n50": 6309,
            "ase_spearman_r": 0.8285714285714286,
            "asj_f1": 0.9541205079708186,
            "cohort_outlier_auprc": 1.0
          }
        },
        "minimap2_2.28": {
          "cold_s": 0.1551,
          "warm_median_s": 0.1562,
          "repeats_s": [
            0.1551,
            0.1562,
            0.1562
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

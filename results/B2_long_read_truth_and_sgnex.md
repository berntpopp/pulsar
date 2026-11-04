# B2_long_read_truth_and_sgnex — Cluster Benchmark Report

- **Gate Verdict:** `PASS`
- **Git SHA:** `b5a7ec7`
- **Binary SHA-256:** `dbd91aad143b2004bcbeeebe4c66c2a78b5a2aec0c4627be535486303032778b`
- **Cluster Node:** `hpc-cpu-32` (`--exclusive`)
- **Seed:** `42`

## Raw Metrics Summary

```json
{
  "hypothesis_id": "B2_long_read_truth_and_sgnex",
  "git_sha": "b5a7ec7",
  "seed": 42,
  "gate_passed": true,
  "long_read_modes": {
    "ont-drna": {
      "threads_16": {
        "PULSAR_0.8.0": {
          "cold_s": 0.4941,
          "warm_median_s": 0.4941,
          "repeats_s": [
            0.4941,
            0.4782,
            0.5123
          ],
          "accuracy": {
            "mapping_precision": 0.9778,
            "mapping_recall": 0.9778,
            "mapping_f1": 0.9778,
            "base_cigar_accuracy": 0.9838654111214692,
            "edit_diff": 3.7006,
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
          "cold_s": 0.3527,
          "warm_median_s": 0.3527,
          "repeats_s": [
            0.3527,
            0.3073,
            0.353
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
        "PULSAR_0.8.0": {
          "cold_s": 0.4716,
          "warm_median_s": 0.4716,
          "repeats_s": [
            0.4716,
            0.5154,
            0.4465
          ],
          "accuracy": {
            "mapping_precision": 0.9778,
            "mapping_recall": 0.9778,
            "mapping_f1": 0.9778,
            "base_cigar_accuracy": 0.9838654111214692,
            "edit_diff": 3.7006,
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
          "warm_median_s": 0.2687,
          "repeats_s": [
            0.3051,
            0.2687,
            0.2634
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
        "PULSAR_0.8.0": {
          "cold_s": 0.3283,
          "warm_median_s": 0.3295,
          "repeats_s": [
            0.3283,
            0.3364,
            0.3295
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
          "cold_s": 0.4022,
          "warm_median_s": 0.37,
          "repeats_s": [
            0.4022,
            0.3457,
            0.37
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
        "PULSAR_0.8.0": {
          "cold_s": 0.3093,
          "warm_median_s": 0.2917,
          "repeats_s": [
            0.3093,
            0.2718,
            0.2917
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
          "cold_s": 0.2832,
          "warm_median_s": 0.305,
          "repeats_s": [
            0.2832,
            0.305,
            0.3221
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

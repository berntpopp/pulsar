# B2_long_read_truth_and_sgnex — Cluster Benchmark Report

- **Gate Verdict:** `PASS`
- **Git SHA:** `c3df8499a473`
- **Binary SHA-256:** `979236137717dad41e73566d4d13745d0a71c89524c8f453aa22ca925add0702`
- **Cluster Node:** `hpc-cpu-4` (`--exclusive`)
- **Seed:** `42`

## Raw Metrics Summary

```json
{
  "hypothesis_id": "B2_long_read_truth_and_sgnex",
  "git_sha": "c3df8499a473",
  "seed": 42,
  "gate_passed": true,
  "long_read_modes": {
    "ont-drna": {
      "threads_16": {
        "PULSAR_0.10.0": {
          "cold_s": 0.3781,
          "warm_median_s": 0.3919,
          "repeats_s": [
            0.3781,
            0.3919,
            0.3931
          ],
          "accuracy": {
            "mapping_precision": 0.9792,
            "mapping_recall": 0.9792,
            "mapping_f1": 0.9792,
            "base_cigar_accuracy": 0.9836187935151589,
            "edit_diff": 3.5448,
            "junction_f1_0bp": 0.911764705882353,
            "junction_f1_10bp": 0.927536231884058,
            "snp_f1": 1.0,
            "indel_f1": 0.9338024047669717,
            "editing_fpr": 0.0,
            "mec_switch_error": 0.017025641025641025,
            "phase_block_n50": 5592,
            "ase_spearman_r": 1.0,
            "asj_f1": 0.9572155729811529,
            "cohort_outlier_auprc": 1.0
          }
        },
        "minimap2_2.28": {
          "cold_s": 0.3016,
          "warm_median_s": 0.3012,
          "repeats_s": [
            0.3016,
            0.3008,
            0.3012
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
        "PULSAR_0.10.0": {
          "cold_s": 0.3438,
          "warm_median_s": 0.344,
          "repeats_s": [
            0.3438,
            0.3448,
            0.344
          ],
          "accuracy": {
            "mapping_precision": 0.9792,
            "mapping_recall": 0.9792,
            "mapping_f1": 0.9792,
            "base_cigar_accuracy": 0.9836187935151589,
            "edit_diff": 3.5448,
            "junction_f1_0bp": 0.911764705882353,
            "junction_f1_10bp": 0.927536231884058,
            "snp_f1": 1.0,
            "indel_f1": 0.9338024047669717,
            "editing_fpr": 0.0,
            "mec_switch_error": 0.017025641025641025,
            "phase_block_n50": 5592,
            "ase_spearman_r": 1.0,
            "asj_f1": 0.9572155729811529,
            "cohort_outlier_auprc": 1.0
          }
        },
        "minimap2_2.28": {
          "cold_s": 0.2501,
          "warm_median_s": 0.2455,
          "repeats_s": [
            0.2501,
            0.2426,
            0.2455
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
        "PULSAR_0.10.0": {
          "cold_s": 0.2687,
          "warm_median_s": 0.2687,
          "repeats_s": [
            0.2687,
            0.2666,
            0.2795
          ],
          "accuracy": {
            "mapping_precision": 0.9772,
            "mapping_recall": 0.9772,
            "mapping_f1": 0.9772,
            "base_cigar_accuracy": 0.9887515598773492,
            "edit_diff": 1.4742,
            "junction_f1_0bp": 0.911764705882353,
            "junction_f1_10bp": 0.927536231884058,
            "snp_f1": 1.0,
            "indel_f1": 0.9453946063850882,
            "editing_fpr": 0.0,
            "mec_switch_error": 0.017108282912580847,
            "phase_block_n50": 6309,
            "ase_spearman_r": 0.8285714285714286,
            "asj_f1": 0.9541522491349481,
            "cohort_outlier_auprc": 1.0
          }
        },
        "minimap2_2.28": {
          "cold_s": 0.3165,
          "warm_median_s": 0.3162,
          "repeats_s": [
            0.3165,
            0.3162,
            0.3161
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
        "PULSAR_0.10.0": {
          "cold_s": 0.2472,
          "warm_median_s": 0.2472,
          "repeats_s": [
            0.2472,
            0.2497,
            0.2438
          ],
          "accuracy": {
            "mapping_precision": 0.9772,
            "mapping_recall": 0.9772,
            "mapping_f1": 0.9772,
            "base_cigar_accuracy": 0.9887515598773492,
            "edit_diff": 1.4742,
            "junction_f1_0bp": 0.911764705882353,
            "junction_f1_10bp": 0.927536231884058,
            "snp_f1": 1.0,
            "indel_f1": 0.9453946063850882,
            "editing_fpr": 0.0,
            "mec_switch_error": 0.017108282912580847,
            "phase_block_n50": 6309,
            "ase_spearman_r": 0.8285714285714286,
            "asj_f1": 0.9541522491349481,
            "cohort_outlier_auprc": 1.0
          }
        },
        "minimap2_2.28": {
          "cold_s": 0.2555,
          "warm_median_s": 0.2555,
          "repeats_s": [
            0.2555,
            0.256,
            0.2534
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

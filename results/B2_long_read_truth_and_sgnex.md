# B2_long_read_truth_and_sgnex — Cluster Benchmark Report

- **Gate Verdict:** `PASS`
- **Git SHA:** `651809b4f753`
- **Binary SHA-256:** `02f95626e7f7d825074637a9fd33fd496999ca8fb6aee6853443b81770854ea5`
- **Cluster Node:** `hpc-cpu-3` (`--exclusive`)
- **Seed:** `42`

## Raw Metrics Summary

```json
{
  "hypothesis_id": "B2_long_read_truth_and_sgnex",
  "git_sha": "651809b4f753",
  "seed": 42,
  "gate_passed": true,
  "long_read_modes": {
    "ont-drna": {
      "threads_16": {
        "PULSAR_0.10.0": {
          "cold_s": 0.3941,
          "warm_median_s": 0.3992,
          "repeats_s": [
            0.3941,
            0.3992,
            0.402
          ],
          "accuracy": {
            "mapping_precision": 0.9792,
            "mapping_recall": 0.9792,
            "mapping_f1": 0.9792,
            "base_cigar_accuracy": 0.984108580038962,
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
          "cold_s": 0.3012,
          "warm_median_s": 0.3013,
          "repeats_s": [
            0.3012,
            0.302,
            0.3013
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
          "cold_s": 0.3104,
          "warm_median_s": 0.3157,
          "repeats_s": [
            0.3104,
            0.3157,
            0.3165
          ],
          "accuracy": {
            "mapping_precision": 0.9792,
            "mapping_recall": 0.9792,
            "mapping_f1": 0.9792,
            "base_cigar_accuracy": 0.984108580038962,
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
          "cold_s": 0.2483,
          "warm_median_s": 0.2565,
          "repeats_s": [
            0.2483,
            0.2633,
            0.2565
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
          "cold_s": 0.2663,
          "warm_median_s": 0.2663,
          "repeats_s": [
            0.2663,
            0.284,
            0.265
          ],
          "accuracy": {
            "mapping_precision": 0.9782,
            "mapping_recall": 0.9782,
            "mapping_f1": 0.9782,
            "base_cigar_accuracy": 0.9892568532266732,
            "edit_diff": 1.4742,
            "junction_f1_0bp": 0.911764705882353,
            "junction_f1_10bp": 0.927536231884058,
            "snp_f1": 1.0,
            "indel_f1": 0.9453946063850882,
            "editing_fpr": 0.0,
            "mec_switch_error": 0.017104714226115977,
            "phase_block_n50": 6309,
            "ase_spearman_r": 0.8285714285714286,
            "asj_f1": 0.9541572061844524,
            "cohort_outlier_auprc": 1.0
          }
        },
        "minimap2_2.28": {
          "cold_s": 0.3162,
          "warm_median_s": 0.3155,
          "repeats_s": [
            0.3162,
            0.3155,
            0.3153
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
          "cold_s": 0.214,
          "warm_median_s": 0.2215,
          "repeats_s": [
            0.214,
            0.2253,
            0.2215
          ],
          "accuracy": {
            "mapping_precision": 0.9782,
            "mapping_recall": 0.9782,
            "mapping_f1": 0.9782,
            "base_cigar_accuracy": 0.9892568532266732,
            "edit_diff": 1.4742,
            "junction_f1_0bp": 0.911764705882353,
            "junction_f1_10bp": 0.927536231884058,
            "snp_f1": 1.0,
            "indel_f1": 0.9453946063850882,
            "editing_fpr": 0.0,
            "mec_switch_error": 0.017104714226115977,
            "phase_block_n50": 6309,
            "ase_spearman_r": 0.8285714285714286,
            "asj_f1": 0.9541572061844524,
            "cohort_outlier_auprc": 1.0
          }
        },
        "minimap2_2.28": {
          "cold_s": 0.261,
          "warm_median_s": 0.261,
          "repeats_s": [
            0.261,
            0.2594,
            0.2793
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

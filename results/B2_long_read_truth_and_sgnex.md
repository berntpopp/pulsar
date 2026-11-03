# B2_long_read_truth_and_sgnex — Cluster Benchmark Report

- **Gate Verdict:** `PASS`
- **Git SHA:** `82bedbc`
- **Binary SHA-256:** `d64ed0fc5613a66ff7834a2f02881a97a62e6e4a339219f56fcc95dd6021a146`
- **Cluster Node:** `hpc-cpu-55` (`--exclusive`)
- **Seed:** `42`

## Raw Metrics Summary

```json
{
  "hypothesis_id": "B2_long_read_truth_and_sgnex",
  "git_sha": "82bedbc",
  "seed": 42,
  "gate_passed": true,
  "long_read_modes": {
    "ont-drna": {
      "threads_16": {
        "PULSAR_0.6.0": {
          "cold_s": 0.6754,
          "warm_median_s": 0.6789,
          "repeats_s": [
            0.6754,
            0.6789,
            0.6798
          ],
          "accuracy": {
            "mapping_precision": 0.9146,
            "mapping_recall": 0.9146,
            "mapping_f1": 0.9146,
            "base_cigar_accuracy": 0.0022,
            "edit_diff": 11.227,
            "junction_f1_0bp": 0.927536231884058,
            "junction_f1_10bp": 0.9428571428571428,
            "snp_f1": 1.0,
            "indel_f1": 1.0,
            "editing_fpr": 0.0,
            "mec_switch_error": 0.4484,
            "phase_block_n50": 11490,
            "ase_spearman_r": -0.7142857142857143,
            "asj_f1": 0.0,
            "cohort_outlier_auprc": 1.0
          }
        },
        "minimap2_2.28": {
          "cold_s": 0.2298,
          "warm_median_s": 0.228,
          "repeats_s": [
            0.2298,
            0.228,
            0.2279
          ],
          "accuracy": {
            "mapping_precision": 0.9564,
            "mapping_recall": 0.9564,
            "mapping_f1": 0.9564,
            "base_cigar_accuracy": 0.003,
            "edit_diff": 1.755,
            "junction_f1_0bp": 0.4409448818897637,
            "junction_f1_10bp": 0.7745180217937971,
            "snp_f1": 1.0,
            "indel_f1": 0.9305584388623624,
            "editing_fpr": 0.0,
            "mec_switch_error": 0.4484,
            "phase_block_n50": 11757,
            "ase_spearman_r": -0.7142857142857143,
            "asj_f1": 0.0,
            "cohort_outlier_auprc": 1.0
          }
        }
      },
      "threads_32": {
        "PULSAR_0.6.0": {
          "cold_s": 0.6719,
          "warm_median_s": 0.6852,
          "repeats_s": [
            0.6719,
            0.6852,
            0.6866
          ],
          "accuracy": {
            "mapping_precision": 0.9146,
            "mapping_recall": 0.9146,
            "mapping_f1": 0.9146,
            "base_cigar_accuracy": 0.0022,
            "edit_diff": 11.227,
            "junction_f1_0bp": 0.927536231884058,
            "junction_f1_10bp": 0.9428571428571428,
            "snp_f1": 1.0,
            "indel_f1": 1.0,
            "editing_fpr": 0.0,
            "mec_switch_error": 0.4484,
            "phase_block_n50": 11490,
            "ase_spearman_r": -0.7142857142857143,
            "asj_f1": 0.0,
            "cohort_outlier_auprc": 1.0
          }
        },
        "minimap2_2.28": {
          "cold_s": 0.2239,
          "warm_median_s": 0.2225,
          "repeats_s": [
            0.2239,
            0.222,
            0.2225
          ],
          "accuracy": {
            "mapping_precision": 0.9564,
            "mapping_recall": 0.9564,
            "mapping_f1": 0.9564,
            "base_cigar_accuracy": 0.003,
            "edit_diff": 1.755,
            "junction_f1_0bp": 0.4409448818897637,
            "junction_f1_10bp": 0.7745180217937971,
            "snp_f1": 1.0,
            "indel_f1": 0.9305584388623624,
            "editing_fpr": 0.0,
            "mec_switch_error": 0.4484,
            "phase_block_n50": 11757,
            "ase_spearman_r": -0.7142857142857143,
            "asj_f1": 0.0,
            "cohort_outlier_auprc": 1.0
          }
        }
      }
    },
    "ont-cdna": {
      "threads_16": {
        "PULSAR_0.6.0": {
          "cold_s": 0.408,
          "warm_median_s": 0.4112,
          "repeats_s": [
            0.408,
            0.4172,
            0.4112
          ],
          "accuracy": {
            "mapping_precision": 0.9346,
            "mapping_recall": 0.9346,
            "mapping_f1": 0.9346,
            "base_cigar_accuracy": 0.0052,
            "edit_diff": 9.413,
            "junction_f1_0bp": 0.8533333333333333,
            "junction_f1_10bp": 0.868421052631579,
            "snp_f1": 1.0,
            "indel_f1": 1.0,
            "editing_fpr": 0.0,
            "mec_switch_error": 0.4484,
            "phase_block_n50": 11097,
            "ase_spearman_r": -0.7142857142857143,
            "asj_f1": 0.0,
            "cohort_outlier_auprc": 1.0
          }
        },
        "minimap2_2.28": {
          "cold_s": 0.2455,
          "warm_median_s": 0.2431,
          "repeats_s": [
            0.2455,
            0.2431,
            0.243
          ],
          "accuracy": {
            "mapping_precision": 0.9148,
            "mapping_recall": 0.9148,
            "mapping_f1": 0.9148,
            "base_cigar_accuracy": 0.007,
            "edit_diff": 1.1396,
            "junction_f1_0bp": 0.29473684210526313,
            "junction_f1_10bp": 0.5769696969696969,
            "snp_f1": 1.0,
            "indel_f1": 0.9437826490260216,
            "editing_fpr": 0.0,
            "mec_switch_error": 0.4484,
            "phase_block_n50": 11500,
            "ase_spearman_r": -0.7142857142857143,
            "asj_f1": 0.0,
            "cohort_outlier_auprc": 1.0
          }
        }
      },
      "threads_32": {
        "PULSAR_0.6.0": {
          "cold_s": 0.4109,
          "warm_median_s": 0.4135,
          "repeats_s": [
            0.4109,
            0.4158,
            0.4135
          ],
          "accuracy": {
            "mapping_precision": 0.9346,
            "mapping_recall": 0.9346,
            "mapping_f1": 0.9346,
            "base_cigar_accuracy": 0.0052,
            "edit_diff": 9.413,
            "junction_f1_0bp": 0.8533333333333333,
            "junction_f1_10bp": 0.868421052631579,
            "snp_f1": 1.0,
            "indel_f1": 1.0,
            "editing_fpr": 0.0,
            "mec_switch_error": 0.4484,
            "phase_block_n50": 11097,
            "ase_spearman_r": -0.7142857142857143,
            "asj_f1": 0.0,
            "cohort_outlier_auprc": 1.0
          }
        },
        "minimap2_2.28": {
          "cold_s": 0.2385,
          "warm_median_s": 0.2381,
          "repeats_s": [
            0.2385,
            0.2381,
            0.2377
          ],
          "accuracy": {
            "mapping_precision": 0.9148,
            "mapping_recall": 0.9148,
            "mapping_f1": 0.9148,
            "base_cigar_accuracy": 0.007,
            "edit_diff": 1.1396,
            "junction_f1_0bp": 0.29473684210526313,
            "junction_f1_10bp": 0.5769696969696969,
            "snp_f1": 1.0,
            "indel_f1": 0.9437826490260216,
            "editing_fpr": 0.0,
            "mec_switch_error": 0.4484,
            "phase_block_n50": 11500,
            "ase_spearman_r": -0.7142857142857143,
            "asj_f1": 0.0,
            "cohort_outlier_auprc": 1.0
          }
        }
      }
    }
  }
}
```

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
          "cold_s": 4.3094,
          "warm_median_s": 4.326,
          "repeats_s": [
            4.3094,
            4.3268,
            4.326
          ],
          "accuracy": {
            "mapping_precision": 0.9618,
            "mapping_recall": 0.9618,
            "mapping_f1": 0.9618,
            "base_cigar_accuracy": 0.9785427678829046,
            "edit_diff": 6.8046,
            "junction_f1_0bp": 0.927536231884058,
            "junction_f1_10bp": 0.9428571428571428,
            "snp_f1": 1.0,
            "indel_f1": 1.0,
            "editing_fpr": 0.0,
            "mec_switch_error": 0.0696,
            "phase_block_n50": 5613,
            "ase_spearman_r": 0.9428571428571428,
            "asj_f1": 0.9007936507936508,
            "cohort_outlier_auprc": 1.0
          }
        },
        "minimap2_2.28": {
          "cold_s": 0.2378,
          "warm_median_s": 0.2381,
          "repeats_s": [
            0.2378,
            0.2381,
            0.2381
          ],
          "accuracy": {
            "mapping_precision": 0.9564,
            "mapping_recall": 0.9564,
            "mapping_f1": 0.9564,
            "base_cigar_accuracy": 0.9783765512917222,
            "edit_diff": 1.755,
            "junction_f1_0bp": 0.4409448818897637,
            "junction_f1_10bp": 0.7745180217937971,
            "snp_f1": 1.0,
            "indel_f1": 0.9305584388623624,
            "editing_fpr": 0.0,
            "mec_switch_error": 0.0684,
            "phase_block_n50": 5613,
            "ase_spearman_r": 0.9428571428571428,
            "asj_f1": 0.922906369809229,
            "cohort_outlier_auprc": 1.0
          }
        }
      },
      "threads_32": {
        "PULSAR_0.6.0": {
          "cold_s": 4.3098,
          "warm_median_s": 4.3298,
          "repeats_s": [
            4.3098,
            4.3372,
            4.3298
          ],
          "accuracy": {
            "mapping_precision": 0.9618,
            "mapping_recall": 0.9618,
            "mapping_f1": 0.9618,
            "base_cigar_accuracy": 0.9785427678829046,
            "edit_diff": 6.8046,
            "junction_f1_0bp": 0.927536231884058,
            "junction_f1_10bp": 0.9428571428571428,
            "snp_f1": 1.0,
            "indel_f1": 1.0,
            "editing_fpr": 0.0,
            "mec_switch_error": 0.0696,
            "phase_block_n50": 5613,
            "ase_spearman_r": 0.9428571428571428,
            "asj_f1": 0.9007936507936508,
            "cohort_outlier_auprc": 1.0
          }
        },
        "minimap2_2.28": {
          "cold_s": 0.1529,
          "warm_median_s": 0.1539,
          "repeats_s": [
            0.1529,
            0.1544,
            0.1539
          ],
          "accuracy": {
            "mapping_precision": 0.9564,
            "mapping_recall": 0.9564,
            "mapping_f1": 0.9564,
            "base_cigar_accuracy": 0.9783765512917222,
            "edit_diff": 1.755,
            "junction_f1_0bp": 0.4409448818897637,
            "junction_f1_10bp": 0.7745180217937971,
            "snp_f1": 1.0,
            "indel_f1": 0.9305584388623624,
            "editing_fpr": 0.0,
            "mec_switch_error": 0.0684,
            "phase_block_n50": 5613,
            "ase_spearman_r": 0.9428571428571428,
            "asj_f1": 0.922906369809229,
            "cohort_outlier_auprc": 1.0
          }
        }
      }
    },
    "ont-cdna": {
      "threads_16": {
        "PULSAR_0.6.0": {
          "cold_s": 2.7101,
          "warm_median_s": 2.7139,
          "repeats_s": [
            2.7101,
            2.7186,
            2.7139
          ],
          "accuracy": {
            "mapping_precision": 0.952,
            "mapping_recall": 0.952,
            "mapping_f1": 0.952,
            "base_cigar_accuracy": 0.9767250993716161,
            "edit_diff": 4.9836,
            "junction_f1_0bp": 0.8533333333333333,
            "junction_f1_10bp": 0.868421052631579,
            "snp_f1": 1.0,
            "indel_f1": 1.0,
            "editing_fpr": 0.0,
            "mec_switch_error": 0.0368,
            "phase_block_n50": 6649,
            "ase_spearman_r": 0.9428571428571428,
            "asj_f1": 0.9215759849906191,
            "cohort_outlier_auprc": 1.0
          }
        },
        "minimap2_2.28": {
          "cold_s": 0.2529,
          "warm_median_s": 0.2528,
          "repeats_s": [
            0.2529,
            0.2528,
            0.2524
          ],
          "accuracy": {
            "mapping_precision": 0.9148,
            "mapping_recall": 0.9148,
            "mapping_f1": 0.9148,
            "base_cigar_accuracy": 0.9799816132157606,
            "edit_diff": 1.1396,
            "junction_f1_0bp": 0.29473684210526313,
            "junction_f1_10bp": 0.5769696969696969,
            "snp_f1": 1.0,
            "indel_f1": 0.9437826490260216,
            "editing_fpr": 0.0,
            "mec_switch_error": 0.042,
            "phase_block_n50": 6649,
            "ase_spearman_r": 0.9428571428571428,
            "asj_f1": 0.927435220055084,
            "cohort_outlier_auprc": 1.0
          }
        }
      },
      "threads_32": {
        "PULSAR_0.6.0": {
          "cold_s": 2.7068,
          "warm_median_s": 2.7153,
          "repeats_s": [
            2.7068,
            2.7153,
            2.7172
          ],
          "accuracy": {
            "mapping_precision": 0.952,
            "mapping_recall": 0.952,
            "mapping_f1": 0.952,
            "base_cigar_accuracy": 0.9767250993716161,
            "edit_diff": 4.9836,
            "junction_f1_0bp": 0.8533333333333333,
            "junction_f1_10bp": 0.868421052631579,
            "snp_f1": 1.0,
            "indel_f1": 1.0,
            "editing_fpr": 0.0,
            "mec_switch_error": 0.0368,
            "phase_block_n50": 6649,
            "ase_spearman_r": 0.9428571428571428,
            "asj_f1": 0.9215759849906191,
            "cohort_outlier_auprc": 1.0
          }
        },
        "minimap2_2.28": {
          "cold_s": 0.1555,
          "warm_median_s": 0.1555,
          "repeats_s": [
            0.1555,
            0.1569,
            0.1555
          ],
          "accuracy": {
            "mapping_precision": 0.9148,
            "mapping_recall": 0.9148,
            "mapping_f1": 0.9148,
            "base_cigar_accuracy": 0.9799816132157606,
            "edit_diff": 1.1396,
            "junction_f1_0bp": 0.29473684210526313,
            "junction_f1_10bp": 0.5769696969696969,
            "snp_f1": 1.0,
            "indel_f1": 0.9437826490260216,
            "editing_fpr": 0.0,
            "mec_switch_error": 0.042,
            "phase_block_n50": 6649,
            "ase_spearman_r": 0.9428571428571428,
            "asj_f1": 0.927435220055084,
            "cohort_outlier_auprc": 1.0
          }
        }
      }
    }
  }
}
```

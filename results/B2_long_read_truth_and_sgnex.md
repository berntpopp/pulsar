# B2_long_read_truth_and_sgnex — Cluster Benchmark Report

> **Status:** `historical v0.12.0 (f34e0e08808f)` — see [`SUMMARY.md`](SUMMARY.md) and [`docs/benchmarks/current-release.md`](../docs/benchmarks/current-release.md) for the current release.

- **Gate Verdict:** `PASS`
- **Git SHA:** `f34e0e08808f`
- **Binary SHA-256:** `f13b33183488947fae1b5548e32b3d757adcb2a6e78b3ea38658de72bff5117b`
- **Cluster Node:** `hpc-node` (`--exclusive`)
- **Seed:** `42`

## Raw Metrics Summary

```json
{
  "hypothesis_id": "B2_long_read_truth_and_sgnex",
  "git_sha": "f34e0e08808f",
  "seed": 42,
  "gate_passed": true,
  "long_read_modes": {
    "ont-drna": {
      "threads_16": {
        "PULSAR_0.10.0": {
          "cold_s": 0.6231,
          "warm_median_s": 0.6169,
          "repeats_s": [
            0.6231,
            0.6169,
            0.5572
          ],
          "accuracy": {
            "mapping_precision": 0.9796,
            "mapping_recall": 0.9796,
            "mapping_f1": 0.9796,
            "base_cigar_accuracy": 0.9840055757643975,
            "edit_diff": 3.5548,
            "junction_f1_0bp": 0.898550724637681,
            "junction_f1_10bp": 0.9142857142857143,
            "snp_f1": 1.0,
            "indel_f1": 0.9342014258352841,
            "editing_fpr": 0.0,
            "mec_switch_error": 0.016608570842731187,
            "phase_block_n50": 5592,
            "ase_spearman_r": 1.0,
            "asj_f1": 0.9574507106831728,
            "cohort_outlier_auprc": 1.0
          }
        },
        "minimap2_2.28": {
          "cold_s": 0.3,
          "warm_median_s": 0.3003,
          "repeats_s": [
            0.3,
            0.3005,
            0.3003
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
          "cold_s": 0.5143,
          "warm_median_s": 0.5241,
          "repeats_s": [
            0.5143,
            0.5241,
            0.5254
          ],
          "accuracy": {
            "mapping_precision": 0.9796,
            "mapping_recall": 0.9796,
            "mapping_f1": 0.9796,
            "base_cigar_accuracy": 0.9840055757643975,
            "edit_diff": 3.5548,
            "junction_f1_0bp": 0.898550724637681,
            "junction_f1_10bp": 0.9142857142857143,
            "snp_f1": 1.0,
            "indel_f1": 0.9342014258352841,
            "editing_fpr": 0.0,
            "mec_switch_error": 0.016608570842731187,
            "phase_block_n50": 5592,
            "ase_spearman_r": 1.0,
            "asj_f1": 0.9574507106831728,
            "cohort_outlier_auprc": 1.0
          }
        },
        "minimap2_2.28": {
          "cold_s": 0.253,
          "warm_median_s": 0.253,
          "repeats_s": [
            0.253,
            0.2541,
            0.251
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
          "cold_s": 0.3933,
          "warm_median_s": 0.3933,
          "repeats_s": [
            0.3933,
            0.4134,
            0.3818
          ],
          "accuracy": {
            "mapping_precision": 0.9774,
            "mapping_recall": 0.9774,
            "mapping_f1": 0.9773999999999999,
            "base_cigar_accuracy": 0.9888542576820383,
            "edit_diff": 1.4812,
            "junction_f1_0bp": 0.898550724637681,
            "junction_f1_10bp": 0.9142857142857143,
            "snp_f1": 1.0,
            "indel_f1": 0.9454689668847908,
            "editing_fpr": 0.0,
            "mec_switch_error": 0.01669100771959107,
            "phase_block_n50": 6309,
            "ase_spearman_r": 0.8285714285714286,
            "asj_f1": 0.9542087906146943,
            "cohort_outlier_auprc": 1.0
          }
        },
        "minimap2_2.28": {
          "cold_s": 0.316,
          "warm_median_s": 0.315,
          "repeats_s": [
            0.316,
            0.3146,
            0.315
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
          "cold_s": 0.3567,
          "warm_median_s": 0.3587,
          "repeats_s": [
            0.3567,
            0.3587,
            0.3588
          ],
          "accuracy": {
            "mapping_precision": 0.9774,
            "mapping_recall": 0.9774,
            "mapping_f1": 0.9773999999999999,
            "base_cigar_accuracy": 0.9888542576820383,
            "edit_diff": 1.4812,
            "junction_f1_0bp": 0.898550724637681,
            "junction_f1_10bp": 0.9142857142857143,
            "snp_f1": 1.0,
            "indel_f1": 0.9454689668847908,
            "editing_fpr": 0.0,
            "mec_switch_error": 0.01669100771959107,
            "phase_block_n50": 6309,
            "ase_spearman_r": 0.8285714285714286,
            "asj_f1": 0.9542087906146943,
            "cohort_outlier_auprc": 1.0
          }
        },
        "minimap2_2.28": {
          "cold_s": 0.2513,
          "warm_median_s": 0.2633,
          "repeats_s": [
            0.2513,
            0.2739,
            0.2633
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

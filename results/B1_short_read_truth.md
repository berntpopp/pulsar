# B1_short_read_truth — Cluster Benchmark Report

- **Gate Verdict:** `PASS`
- **Git SHA:** `82bedbc`
- **Binary SHA-256:** `d64ed0fc5613a66ff7834a2f02881a97a62e6e4a339219f56fcc95dd6021a146`
- **Cluster Node:** `hpc-cpu-55` (`--exclusive`)
- **Seed:** `42`

## Raw Metrics Summary

```json
{
  "hypothesis_id": "B1_short_read_truth",
  "git_sha": "82bedbc",
  "seed": 42,
  "gate_passed": true,
  "index_build_sec": {
    "PULSAR_0.6.0": 0.0487,
    "STAR_2.7.11b": 0.1151,
    "HISAT2_2.2.1": 0.8292
  },
  "scaling_and_accuracy": {
    "threads_16": {
      "PULSAR_0.6.0": {
        "cold_s": 1.6753,
        "warm_median_s": 1.701,
        "repeats_s": [
          1.6753,
          1.703,
          1.701
        ],
        "accuracy": {
          "mapping_precision": 0.9990196862996159,
          "mapping_recall": 0.9987,
          "mapping_f1": 0.9988598175708114,
          "base_cigar_accuracy": 0.998773109249572,
          "edit_diff": 0.0282,
          "junction_f1_0bp": 0.9142857142857143,
          "junction_f1_10bp": 0.9142857142857143,
          "snp_f1": 1.0,
          "indel_f1": 0.9556561085972851,
          "editing_fpr": 0.0,
          "mec_switch_error": 0.004668658627681144,
          "phase_block_n50": 6661,
          "ase_spearman_r": 1.0,
          "asj_f1": 0.9972183858857399,
          "cohort_outlier_auprc": 1.0
        }
      },
      "STAR_2.7.11b": {
        "cold_s": 6.0639,
        "warm_median_s": 6.0639,
        "repeats_s": [
          6.0639,
          6.0766,
          6.0584
        ],
        "accuracy": {
          "mapping_precision": 0.9878141507923803,
          "mapping_recall": 0.98734,
          "mapping_f1": 0.9875770184844364,
          "base_cigar_accuracy": 0.9975588933886251,
          "edit_diff": 1.06178,
          "junction_f1_0bp": 0.5,
          "junction_f1_10bp": 0.7924528301886793,
          "snp_f1": 1.0,
          "indel_f1": 0.9896681749622926,
          "editing_fpr": 0.0,
          "mec_switch_error": 0.011580745010139823,
          "phase_block_n50": 6677,
          "ase_spearman_r": 1.0,
          "asj_f1": 0.9838403792967206,
          "cohort_outlier_auprc": 1.0
        }
      },
      "HISAT2_2.2.1": {
        "cold_s": 0.8874,
        "warm_median_s": 0.8617,
        "repeats_s": [
          0.8874,
          0.832,
          0.8617
        ],
        "accuracy": {
          "mapping_precision": 0.9614371208562267,
          "mapping_recall": 0.94142,
          "mapping_f1": 0.9513232752958296,
          "base_cigar_accuracy": 0.9733555311997425,
          "edit_diff": 0.18894,
          "junction_f1_0bp": 0.34285714285714286,
          "junction_f1_10bp": 0.9194583036350678,
          "snp_f1": 1.0,
          "indel_f1": 0.7851432880844645,
          "editing_fpr": 0.0,
          "mec_switch_error": 0.029704599687320005,
          "phase_block_n50": 6659,
          "ase_spearman_r": 1.0,
          "asj_f1": 0.9154493138556884,
          "cohort_outlier_auprc": 1.0
        }
      },
      "minimap2_2.28": {
        "cold_s": 0.2172,
        "warm_median_s": 0.1996,
        "repeats_s": [
          0.2172,
          0.1996,
          0.1989
        ],
        "accuracy": {
          "mapping_precision": 0.73578,
          "mapping_recall": 0.73578,
          "mapping_f1": 0.73578,
          "base_cigar_accuracy": 0.8710268301761063,
          "edit_diff": 0.19792,
          "junction_f1_0bp": 0.0,
          "junction_f1_10bp": 0.0,
          "snp_f1": 1.0,
          "indel_f1": 0.8609351432880845,
          "editing_fpr": 0.0,
          "mec_switch_error": 0.2667733333333333,
          "phase_block_n50": 6660,
          "ase_spearman_r": 0.9428571428571428,
          "asj_f1": 0.0,
          "cohort_outlier_auprc": 1.0
        }
      }
    },
    "threads_32": {
      "PULSAR_0.6.0": {
        "cold_s": 1.6718,
        "warm_median_s": 1.694,
        "repeats_s": [
          1.6718,
          1.7044,
          1.694
        ],
        "accuracy": {
          "mapping_precision": 0.9990196862996159,
          "mapping_recall": 0.9987,
          "mapping_f1": 0.9988598175708114,
          "base_cigar_accuracy": 0.998773109249572,
          "edit_diff": 0.0282,
          "junction_f1_0bp": 0.9142857142857143,
          "junction_f1_10bp": 0.9142857142857143,
          "snp_f1": 1.0,
          "indel_f1": 0.9556561085972851,
          "editing_fpr": 0.0,
          "mec_switch_error": 0.004668658627681144,
          "phase_block_n50": 6661,
          "ase_spearman_r": 1.0,
          "asj_f1": 0.9972183858857399,
          "cohort_outlier_auprc": 1.0
        }
      },
      "STAR_2.7.11b": {
        "cold_s": 6.9277,
        "warm_median_s": 6.9345,
        "repeats_s": [
          6.9277,
          6.9472,
          6.9345
        ],
        "accuracy": {
          "mapping_precision": 0.9878141507923803,
          "mapping_recall": 0.98734,
          "mapping_f1": 0.9875770184844364,
          "base_cigar_accuracy": 0.9975588933886251,
          "edit_diff": 1.06178,
          "junction_f1_0bp": 0.5,
          "junction_f1_10bp": 0.7924528301886793,
          "snp_f1": 1.0,
          "indel_f1": 0.9896681749622926,
          "editing_fpr": 0.0,
          "mec_switch_error": 0.011580745010139823,
          "phase_block_n50": 6677,
          "ase_spearman_r": 1.0,
          "asj_f1": 0.9838403792967206,
          "cohort_outlier_auprc": 1.0
        }
      },
      "HISAT2_2.2.1": {
        "cold_s": 0.9595,
        "warm_median_s": 0.9323,
        "repeats_s": [
          0.9595,
          0.9323,
          0.9318
        ],
        "accuracy": {
          "mapping_precision": 0.9479868175956441,
          "mapping_recall": 0.92624,
          "mapping_f1": 0.9369872436850677,
          "base_cigar_accuracy": 0.9702452178318145,
          "edit_diff": 0.19312,
          "junction_f1_0bp": 0.3076923076923077,
          "junction_f1_10bp": 0.9256574860219507,
          "snp_f1": 1.0,
          "indel_f1": 0.7714932126696833,
          "editing_fpr": 0.0,
          "mec_switch_error": 0.042719995598712625,
          "phase_block_n50": 6659,
          "ase_spearman_r": 1.0,
          "asj_f1": 0.8832595293913346,
          "cohort_outlier_auprc": 1.0
        }
      },
      "minimap2_2.28": {
        "cold_s": 0.1667,
        "warm_median_s": 0.167,
        "repeats_s": [
          0.1667,
          0.1671,
          0.167
        ],
        "accuracy": {
          "mapping_precision": 0.73578,
          "mapping_recall": 0.73578,
          "mapping_f1": 0.73578,
          "base_cigar_accuracy": 0.8710268301761063,
          "edit_diff": 0.19792,
          "junction_f1_0bp": 0.0,
          "junction_f1_10bp": 0.0,
          "snp_f1": 1.0,
          "indel_f1": 0.8609351432880845,
          "editing_fpr": 0.0,
          "mec_switch_error": 0.2667733333333333,
          "phase_block_n50": 6660,
          "ase_spearman_r": 0.9428571428571428,
          "asj_f1": 0.0,
          "cohort_outlier_auprc": 1.0
        }
      }
    }
  },
  "adversarial_scenarios": {
    "short-indel-grid": {
      "mapping_precision": 0.9897084048027445,
      "mapping_recall": 0.9616666666666667,
      "mapping_f1": 0.9754860524091294,
      "base_cigar_accuracy": 0.9639758510839556,
      "edit_diff": 0.5216666666666666,
      "junction_f1_0bp": 0.9846153846153847,
      "junction_f1_10bp": 0.9846153846153847,
      "snp_f1": 1.0,
      "indel_f1": 0.7709696609161214,
      "editing_fpr": 0.0,
      "mec_switch_error": 0.025866050808314087,
      "phase_block_n50": 6654,
      "ase_spearman_r": 1.0,
      "asj_f1": 0.9755461362895337,
      "cohort_outlier_auprc": 1.0
    },
    "short-discordant-mates": {
      "mapping_precision": 0.9979993331110371,
      "mapping_recall": 0.9976666666666667,
      "mapping_f1": 0.997832972162027,
      "base_cigar_accuracy": 0.9980424450226716,
      "edit_diff": 0.03666666666666667,
      "junction_f1_0bp": 1.0,
      "junction_f1_10bp": 1.0,
      "snp_f1": 1.0,
      "indel_f1": 0.9692144373673036,
      "editing_fpr": 0.0,
      "mec_switch_error": 0.004446420631391729,
      "phase_block_n50": 6651,
      "ase_spearman_r": 1.0,
      "asj_f1": 0.9971969166082691,
      "cohort_outlier_auprc": 1.0
    },
    "short-nm-semantics": {
      "mapping_precision": 0.9993331110370124,
      "mapping_recall": 0.999,
      "mapping_f1": 0.9991665277546258,
      "base_cigar_accuracy": 0.9984050023054609,
      "edit_diff": 0.03766666666666667,
      "junction_f1_0bp": 1.0,
      "junction_f1_10bp": 1.0,
      "snp_f1": 1.0,
      "indel_f1": 0.9630369630369631,
      "editing_fpr": 0.0,
      "mec_switch_error": 0.005780346820809248,
      "phase_block_n50": 6646,
      "ase_spearman_r": 1.0,
      "asj_f1": 0.9954896907216495,
      "cohort_outlier_auprc": 1.0
    },
    "adar-editing-strand": {
      "mapping_precision": 0.9976651100733822,
      "mapping_recall": 0.997,
      "mapping_f1": 0.9973324441480493,
      "base_cigar_accuracy": 0.998331350206098,
      "edit_diff": 0.028,
      "junction_f1_0bp": 0.9846153846153847,
      "junction_f1_10bp": 0.9846153846153847,
      "snp_f1": 1.0,
      "indel_f1": 0.9744897959183674,
      "editing_fpr": 0.0,
      "mec_switch_error": 0.004448398576512456,
      "phase_block_n50": 6653,
      "ase_spearman_r": 1.0,
      "asj_f1": 0.9954604409857327,
      "cohort_outlier_auprc": 1.0
    },
    "ase-fdr-null": {
      "mapping_precision": 0.999,
      "mapping_recall": 0.999,
      "mapping_f1": 0.999,
      "base_cigar_accuracy": 0.9988057739984622,
      "edit_diff": 0.042,
      "junction_f1_0bp": 1.0,
      "junction_f1_10bp": 1.0,
      "snp_f1": 1.0,
      "indel_f1": 0.9528857479387515,
      "editing_fpr": 0.0,
      "mec_switch_error": 0.0026666666666666666,
      "phase_block_n50": 6636,
      "ase_spearman_r": 1.0,
      "asj_f1": 0.9929123711340206,
      "cohort_outlier_auprc": 1.0
    },
    "mec-hub-phase": {
      "mapping_precision": 0.998998998998999,
      "mapping_recall": 0.998,
      "mapping_f1": 0.9984992496248123,
      "base_cigar_accuracy": 0.9981469901272405,
      "edit_diff": 0.02033333333333333,
      "junction_f1_0bp": 1.0,
      "junction_f1_10bp": 1.0,
      "snp_f1": 1.0,
      "indel_f1": 0.9670886075949368,
      "editing_fpr": 0.0,
      "mec_switch_error": 0.004895416110369382,
      "phase_block_n50": 6654,
      "ase_spearman_r": 1.0,
      "asj_f1": 0.99376026272578,
      "cohort_outlier_auprc": 1.0
    }
  }
}
```

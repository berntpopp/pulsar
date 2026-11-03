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
    "PULSAR_0.6.0": 0.8181,
    "STAR_2.7.11b": 0.0896,
    "HISAT2_2.2.1": 0.8477
  },
  "scaling_and_accuracy": {
    "threads_16": {
      "PULSAR_0.6.0": {
        "cold_s": 1.074,
        "warm_median_s": 0.629,
        "repeats_s": [
          1.074,
          0.629,
          0.6157
        ],
        "accuracy": {
          "mapping_precision": 0.9439481773358365,
          "mapping_recall": 0.91512,
          "mapping_f1": 0.9293105724411769,
          "base_cigar_accuracy": 0.7916,
          "edit_diff": 0.24372,
          "junction_f1_0bp": 0.8311688311688311,
          "junction_f1_10bp": 0.888888888888889,
          "snp_f1": 1.0,
          "indel_f1": 0.5598039215686275,
          "editing_fpr": 0.0,
          "mec_switch_error": 0.15261333333333332,
          "phase_block_n50": 11859,
          "ase_spearman_r": -0.7714285714285715,
          "asj_f1": 0.0,
          "cohort_outlier_auprc": 1.0
        }
      },
      "STAR_2.7.11b": {
        "cold_s": 5.881,
        "warm_median_s": 5.9725,
        "repeats_s": [
          5.881,
          5.9758,
          5.9725
        ],
        "accuracy": {
          "mapping_precision": 0.9877541219785497,
          "mapping_recall": 0.98728,
          "mapping_f1": 0.9875170040809794,
          "base_cigar_accuracy": 0.8611,
          "edit_diff": 1.06178,
          "junction_f1_0bp": 0.3033175355450237,
          "junction_f1_10bp": 0.5387755102040817,
          "snp_f1": 1.0,
          "indel_f1": 0.9896681749622926,
          "editing_fpr": 0.0,
          "mec_switch_error": 0.15255096595154233,
          "phase_block_n50": 11823,
          "ase_spearman_r": -0.7714285714285715,
          "asj_f1": 0.0,
          "cohort_outlier_auprc": 1.0
        }
      },
      "HISAT2_2.2.1": {
        "cold_s": 0.8276,
        "warm_median_s": 0.7903,
        "repeats_s": [
          0.8276,
          0.7834,
          0.7903
        ],
        "accuracy": {
          "mapping_precision": 0.9613554198410915,
          "mapping_recall": 0.94134,
          "mapping_f1": 0.9512424337351831,
          "base_cigar_accuracy": 0.76252,
          "edit_diff": 0.18894,
          "junction_f1_0bp": 0.34090909090909094,
          "junction_f1_10bp": 0.9161931818181818,
          "snp_f1": 1.0,
          "indel_f1": 0.7851432880844645,
          "editing_fpr": 0.0,
          "mec_switch_error": 0.15261333333333332,
          "phase_block_n50": 11859,
          "ase_spearman_r": -0.7714285714285715,
          "asj_f1": 0.0,
          "cohort_outlier_auprc": 1.0
        }
      },
      "minimap2_2.28": {
        "cold_s": 0.2353,
        "warm_median_s": 0.1997,
        "repeats_s": [
          0.2353,
          0.1997,
          0.1982
        ],
        "accuracy": {
          "mapping_precision": 0.73548,
          "mapping_recall": 0.73548,
          "mapping_f1": 0.73548,
          "base_cigar_accuracy": 0.43292,
          "edit_diff": 0.257,
          "junction_f1_0bp": 0.0,
          "junction_f1_10bp": 0.0,
          "snp_f1": 1.0,
          "indel_f1": 0.8609351432880845,
          "editing_fpr": 0.0,
          "mec_switch_error": 0.15261333333333332,
          "phase_block_n50": 11459,
          "ase_spearman_r": -0.7714285714285715,
          "asj_f1": 0.0,
          "cohort_outlier_auprc": 1.0
        }
      }
    },
    "threads_32": {
      "PULSAR_0.6.0": {
        "cold_s": 0.5834,
        "warm_median_s": 0.6068,
        "repeats_s": [
          0.5834,
          0.6191,
          0.6068
        ],
        "accuracy": {
          "mapping_precision": 0.9439481773358365,
          "mapping_recall": 0.91512,
          "mapping_f1": 0.9293105724411769,
          "base_cigar_accuracy": 0.7916,
          "edit_diff": 0.24372,
          "junction_f1_0bp": 0.8311688311688311,
          "junction_f1_10bp": 0.888888888888889,
          "snp_f1": 1.0,
          "indel_f1": 0.5598039215686275,
          "editing_fpr": 0.0,
          "mec_switch_error": 0.15261333333333332,
          "phase_block_n50": 11859,
          "ase_spearman_r": -0.7714285714285715,
          "asj_f1": 0.0,
          "cohort_outlier_auprc": 1.0
        }
      },
      "STAR_2.7.11b": {
        "cold_s": 6.9095,
        "warm_median_s": 6.9198,
        "repeats_s": [
          6.9095,
          6.9198,
          6.9323
        ],
        "accuracy": {
          "mapping_precision": 0.9877541219785497,
          "mapping_recall": 0.98728,
          "mapping_f1": 0.9875170040809794,
          "base_cigar_accuracy": 0.8611,
          "edit_diff": 1.06178,
          "junction_f1_0bp": 0.3033175355450237,
          "junction_f1_10bp": 0.5387755102040817,
          "snp_f1": 1.0,
          "indel_f1": 0.9896681749622926,
          "editing_fpr": 0.0,
          "mec_switch_error": 0.15255096595154233,
          "phase_block_n50": 11823,
          "ase_spearman_r": -0.7714285714285715,
          "asj_f1": 0.0,
          "cohort_outlier_auprc": 1.0
        }
      },
      "HISAT2_2.2.1": {
        "cold_s": 0.9119,
        "warm_median_s": 0.9377,
        "repeats_s": [
          0.9119,
          0.9412,
          0.9377
        ],
        "accuracy": {
          "mapping_precision": 0.9479458784516815,
          "mapping_recall": 0.9262,
          "mapping_f1": 0.9369467795615711,
          "base_cigar_accuracy": 0.74126,
          "edit_diff": 0.19312,
          "junction_f1_0bp": 0.30612244897959184,
          "junction_f1_10bp": 0.9227910817506193,
          "snp_f1": 1.0,
          "indel_f1": 0.7714932126696833,
          "editing_fpr": 0.0,
          "mec_switch_error": 0.15261333333333332,
          "phase_block_n50": 11859,
          "ase_spearman_r": -0.7714285714285715,
          "asj_f1": 0.0,
          "cohort_outlier_auprc": 1.0
        }
      },
      "minimap2_2.28": {
        "cold_s": 0.1898,
        "warm_median_s": 0.1898,
        "repeats_s": [
          0.1898,
          0.188,
          0.1914
        ],
        "accuracy": {
          "mapping_precision": 0.73548,
          "mapping_recall": 0.73548,
          "mapping_f1": 0.73548,
          "base_cigar_accuracy": 0.43292,
          "edit_diff": 0.257,
          "junction_f1_0bp": 0.0,
          "junction_f1_10bp": 0.0,
          "snp_f1": 1.0,
          "indel_f1": 0.8609351432880845,
          "editing_fpr": 0.0,
          "mec_switch_error": 0.15261333333333332,
          "phase_block_n50": 11459,
          "ase_spearman_r": -0.7714285714285715,
          "asj_f1": 0.0,
          "cohort_outlier_auprc": 1.0
        }
      }
    }
  },
  "adversarial_scenarios": {
    "short-indel-grid": {
      "mapping_precision": 0.8080808080808081,
      "mapping_recall": 0.6933333333333334,
      "mapping_f1": 0.7463222102619305,
      "base_cigar_accuracy": 0.39466666666666667,
      "edit_diff": 1.2623333333333333,
      "junction_f1_0bp": 0.9411764705882353,
      "junction_f1_10bp": 0.9859154929577464,
      "snp_f1": 1.0,
      "indel_f1": 0.35901249256395,
      "editing_fpr": 0.0,
      "mec_switch_error": 0.1431111111111111,
      "phase_block_n50": 11847,
      "ase_spearman_r": -0.8857142857142857,
      "asj_f1": 0.0,
      "cohort_outlier_auprc": 1.0
    },
    "short-discordant-mates": {
      "mapping_precision": 0.9478260869565217,
      "mapping_recall": 0.9083333333333333,
      "mapping_f1": 0.9276595744680851,
      "base_cigar_accuracy": 0.788,
      "edit_diff": 0.42933333333333334,
      "junction_f1_0bp": 1.0,
      "junction_f1_10bp": 1.0,
      "snp_f1": 1.0,
      "indel_f1": 0.5456475583864119,
      "editing_fpr": 0.0,
      "mec_switch_error": 0.15022222222222223,
      "phase_block_n50": 11860,
      "ase_spearman_r": -0.6571428571428571,
      "asj_f1": 0.0,
      "cohort_outlier_auprc": 1.0
    },
    "short-nm-semantics": {
      "mapping_precision": 0.9276065119501212,
      "mapping_recall": 0.8926666666666667,
      "mapping_f1": 0.9098012570069646,
      "base_cigar_accuracy": 0.7756666666666666,
      "edit_diff": 0.36966666666666664,
      "junction_f1_0bp": 1.0,
      "junction_f1_10bp": 1.0,
      "snp_f1": 1.0,
      "indel_f1": 0.5494505494505495,
      "editing_fpr": 0.0,
      "mec_switch_error": 0.15733333333333333,
      "phase_block_n50": 11856,
      "ase_spearman_r": -0.7714285714285715,
      "asj_f1": 0.0,
      "cohort_outlier_auprc": 1.0
    },
    "adar-editing-strand": {
      "mapping_precision": 0.9444255028980566,
      "mapping_recall": 0.9233333333333333,
      "mapping_f1": 0.9337603236136862,
      "base_cigar_accuracy": 0.8243333333333334,
      "edit_diff": 0.232,
      "junction_f1_0bp": 0.9846153846153847,
      "junction_f1_10bp": 0.9846153846153847,
      "snp_f1": 1.0,
      "indel_f1": 0.6007653061224489,
      "editing_fpr": 0.0,
      "mec_switch_error": 0.1351111111111111,
      "phase_block_n50": 11445,
      "ase_spearman_r": -0.4857142857142857,
      "asj_f1": 0.0,
      "cohort_outlier_auprc": 1.0
    },
    "ase-fdr-null": {
      "mapping_precision": 0.9428472462764115,
      "mapping_recall": 0.9073333333333333,
      "mapping_f1": 0.9247494479361305,
      "base_cigar_accuracy": 0.7953333333333333,
      "edit_diff": 0.2653333333333333,
      "junction_f1_0bp": 1.0,
      "junction_f1_10bp": 1.0,
      "snp_f1": 1.0,
      "indel_f1": 0.541813898704358,
      "editing_fpr": 0.0,
      "mec_switch_error": 0.1511111111111111,
      "phase_block_n50": 11860,
      "ase_spearman_r": -0.6,
      "asj_f1": 0.0,
      "cohort_outlier_auprc": 1.0
    },
    "mec-hub-phase": {
      "mapping_precision": 0.9493150684931507,
      "mapping_recall": 0.924,
      "mapping_f1": 0.9364864864864866,
      "base_cigar_accuracy": 0.8133333333333334,
      "edit_diff": 0.24666666666666667,
      "junction_f1_0bp": 1.0,
      "junction_f1_10bp": 1.0,
      "snp_f1": 1.0,
      "indel_f1": 0.589873417721519,
      "editing_fpr": 0.0,
      "mec_switch_error": 0.13466666666666666,
      "phase_block_n50": 11832,
      "ase_spearman_r": -0.9428571428571428,
      "asj_f1": 0.0,
      "cohort_outlier_auprc": 1.0
    }
  }
}
```

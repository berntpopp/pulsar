# B1_short_read_truth — Cluster Benchmark Report

- **Gate Verdict:** `PASS`
- **Git SHA:** `b5a7ec7`
- **Binary SHA-256:** `dbd91aad143b2004bcbeeebe4c66c2a78b5a2aec0c4627be535486303032778b`
- **Cluster Node:** `hpc-cpu-32` (`--exclusive`)
- **Seed:** `42`

## Raw Metrics Summary

```json
{
  "hypothesis_id": "B1_short_read_truth",
  "git_sha": "b5a7ec7",
  "seed": 42,
  "gate_passed": true,
  "index_build_sec": {
    "PULSAR_0.8.0": 0.1536,
    "STAR_2.7.11b": 0.0455,
    "HISAT2_2.2.1": 0.6265
  },
  "scaling_and_accuracy": {
    "threads_16": {
      "PULSAR_0.8.0": {
        "cold_s": 0.4688,
        "warm_median_s": 0.5387,
        "repeats_s": [
          0.4688,
          0.5521,
          0.5387
        ],
        "accuracy": {
          "mapping_precision": 0.9995999279870377,
          "mapping_recall": 0.99942,
          "mapping_f1": 0.9995099558960306,
          "base_cigar_accuracy": 0.9988783439801416,
          "edit_diff": 0.01702,
          "junction_f1_0bp": 0.898550724637681,
          "junction_f1_10bp": 0.898550724637681,
          "snp_f1": 1.0,
          "indel_f1": 0.9515495017826127,
          "editing_fpr": 0.0,
          "mec_switch_error": 0.004923742043953404,
          "phase_block_n50": 6660,
          "ase_spearman_r": 1.0,
          "asj_f1": 0.9976141917112402,
          "cohort_outlier_auprc": 1.0
        }
      },
      "STAR_2.7.11b": {
        "cold_s": 4.8274,
        "warm_median_s": 4.8485,
        "repeats_s": [
          4.8274,
          4.9247,
          4.8485
        ],
        "accuracy": {
          "mapping_precision": 0.9874389951196095,
          "mapping_recall": 0.98736,
          "mapping_f1": 0.9873994959798391,
          "base_cigar_accuracy": 0.9978074056199582,
          "edit_diff": 0.8056,
          "junction_f1_0bp": 0.512396694214876,
          "junction_f1_10bp": 0.8235294117647058,
          "snp_f1": 1.0,
          "indel_f1": 0.9148002559648962,
          "editing_fpr": 0.0,
          "mec_switch_error": 0.0036824960038848308,
          "phase_block_n50": 6660,
          "ase_spearman_r": 1.0,
          "asj_f1": 0.9810381978452497,
          "cohort_outlier_auprc": 1.0
        }
      },
      "HISAT2_2.2.1": {
        "cold_s": 0.8646,
        "warm_median_s": 0.9334,
        "repeats_s": [
          0.8646,
          0.9334,
          0.9599
        ],
        "accuracy": {
          "mapping_precision": 0.9517609477983098,
          "mapping_recall": 0.94152,
          "mapping_f1": 0.946612776738855,
          "base_cigar_accuracy": 0.9830182201930435,
          "edit_diff": 0.11994,
          "junction_f1_0bp": 0.29743589743589743,
          "junction_f1_10bp": 0.9090909090909091,
          "snp_f1": 1.0,
          "indel_f1": 0.7979705640369321,
          "editing_fpr": 0.0,
          "mec_switch_error": 0.003017232220640418,
          "phase_block_n50": 6658,
          "ase_spearman_r": 0.9428571428571428,
          "asj_f1": 0.9000719211405848,
          "cohort_outlier_auprc": 1.0
        }
      },
      "minimap2_2.28": {
        "cold_s": 0.2349,
        "warm_median_s": 0.2349,
        "repeats_s": [
          0.2349,
          0.2305,
          0.2349
        ],
        "accuracy": {
          "mapping_precision": 0.72834,
          "mapping_recall": 0.72834,
          "mapping_f1": 0.7283400000000001,
          "base_cigar_accuracy": 0.867222781326891,
          "edit_diff": 0.1503,
          "junction_f1_0bp": 0.0,
          "junction_f1_10bp": 0.0,
          "snp_f1": 1.0,
          "indel_f1": 0.7801444373343084,
          "editing_fpr": 0.0,
          "mec_switch_error": 0.003995299647473561,
          "phase_block_n50": 6660,
          "ase_spearman_r": 0.8285714285714286,
          "asj_f1": 0.0,
          "cohort_outlier_auprc": 0.05555555555555555
        }
      }
    },
    "threads_32": {
      "PULSAR_0.8.0": {
        "cold_s": 0.5109,
        "warm_median_s": 0.4147,
        "repeats_s": [
          0.5109,
          0.4133,
          0.4147
        ],
        "accuracy": {
          "mapping_precision": 0.9995999279870377,
          "mapping_recall": 0.99942,
          "mapping_f1": 0.9995099558960306,
          "base_cigar_accuracy": 0.9988783439801416,
          "edit_diff": 0.01702,
          "junction_f1_0bp": 0.898550724637681,
          "junction_f1_10bp": 0.898550724637681,
          "snp_f1": 1.0,
          "indel_f1": 0.9515495017826127,
          "editing_fpr": 0.0,
          "mec_switch_error": 0.004923742043953404,
          "phase_block_n50": 6660,
          "ase_spearman_r": 1.0,
          "asj_f1": 0.9976141917112402,
          "cohort_outlier_auprc": 1.0
        }
      },
      "STAR_2.7.11b": {
        "cold_s": 5.9143,
        "warm_median_s": 5.832,
        "repeats_s": [
          5.9143,
          5.8204,
          5.832
        ],
        "accuracy": {
          "mapping_precision": 0.9874389951196095,
          "mapping_recall": 0.98736,
          "mapping_f1": 0.9873994959798391,
          "base_cigar_accuracy": 0.9978074056199582,
          "edit_diff": 0.8056,
          "junction_f1_0bp": 0.512396694214876,
          "junction_f1_10bp": 0.8235294117647058,
          "snp_f1": 1.0,
          "indel_f1": 0.9148002559648962,
          "editing_fpr": 0.0,
          "mec_switch_error": 0.0036824960038848308,
          "phase_block_n50": 6660,
          "ase_spearman_r": 1.0,
          "asj_f1": 0.9810381978452497,
          "cohort_outlier_auprc": 1.0
        }
      },
      "HISAT2_2.2.1": {
        "cold_s": 0.8857,
        "warm_median_s": 0.9212,
        "repeats_s": [
          0.8857,
          0.9425,
          0.9212
        ],
        "accuracy": {
          "mapping_precision": 0.9486333933520807,
          "mapping_recall": 0.9378,
          "mapping_f1": 0.9431855897172857,
          "base_cigar_accuracy": 0.9820887289930224,
          "edit_diff": 0.12038,
          "junction_f1_0bp": 0.2801932367149758,
          "junction_f1_10bp": 0.9102615694164989,
          "snp_f1": 1.0,
          "indel_f1": 0.7949538349026419,
          "editing_fpr": 0.0,
          "mec_switch_error": 0.003032244287849669,
          "phase_block_n50": 6658,
          "ase_spearman_r": 1.0,
          "asj_f1": 0.8914424593868588,
          "cohort_outlier_auprc": 1.0
        }
      },
      "minimap2_2.28": {
        "cold_s": 0.1996,
        "warm_median_s": 0.2143,
        "repeats_s": [
          0.1996,
          0.2397,
          0.2143
        ],
        "accuracy": {
          "mapping_precision": 0.72834,
          "mapping_recall": 0.72834,
          "mapping_f1": 0.7283400000000001,
          "base_cigar_accuracy": 0.867222781326891,
          "edit_diff": 0.1503,
          "junction_f1_0bp": 0.0,
          "junction_f1_10bp": 0.0,
          "snp_f1": 1.0,
          "indel_f1": 0.7801444373343084,
          "editing_fpr": 0.0,
          "mec_switch_error": 0.003995299647473561,
          "phase_block_n50": 6660,
          "ase_spearman_r": 0.8285714285714286,
          "asj_f1": 0.0,
          "cohort_outlier_auprc": 0.05555555555555555
        }
      }
    }
  },
  "adversarial_scenarios": {
    "short-indel-grid": {
      "mapping_precision": 0.9903813122638269,
      "mapping_recall": 0.961,
      "mapping_f1": 0.9754694637117239,
      "base_cigar_accuracy": 0.9622084420110311,
      "edit_diff": 0.6133333333333333,
      "junction_f1_0bp": 0.9841269841269841,
      "junction_f1_10bp": 0.9841269841269841,
      "snp_f1": 1.0,
      "indel_f1": 0.7711571675302246,
      "editing_fpr": 0.0,
      "mec_switch_error": 0.021512838306731435,
      "phase_block_n50": 6626,
      "ase_spearman_r": 1.0,
      "asj_f1": 0.9696772089990219,
      "cohort_outlier_auprc": 1.0
    },
    "short-discordant-mates": {
      "mapping_precision": 1.0,
      "mapping_recall": 0.9996666666666667,
      "mapping_f1": 0.9998333055509252,
      "base_cigar_accuracy": 0.9988609507861327,
      "edit_diff": 0.014666666666666666,
      "junction_f1_0bp": 0.9841269841269841,
      "junction_f1_10bp": 0.9841269841269841,
      "snp_f1": 1.0,
      "indel_f1": 0.9604430379746836,
      "editing_fpr": 0.0,
      "mec_switch_error": 0.006028131279303416,
      "phase_block_n50": 6645,
      "ase_spearman_r": 1.0,
      "asj_f1": 0.9968695652173913,
      "cohort_outlier_auprc": 1.0
    },
    "short-nm-semantics": {
      "mapping_precision": 1.0,
      "mapping_recall": 0.999,
      "mapping_f1": 0.9994997498749374,
      "base_cigar_accuracy": 0.9980214618164607,
      "edit_diff": 0.024,
      "junction_f1_0bp": 1.0,
      "junction_f1_10bp": 1.0,
      "snp_f1": 1.0,
      "indel_f1": 0.94655704008222,
      "editing_fpr": 0.0,
      "mec_switch_error": 0.0023427041499330657,
      "phase_block_n50": 6644,
      "ase_spearman_r": 1.0,
      "asj_f1": 0.9977812995245643,
      "cohort_outlier_auprc": 1.0
    },
    "adar-editing-strand": {
      "mapping_precision": 0.998,
      "mapping_recall": 0.998,
      "mapping_f1": 0.998,
      "base_cigar_accuracy": 0.9990583524914848,
      "edit_diff": 0.013666666666666667,
      "junction_f1_0bp": 1.0,
      "junction_f1_10bp": 1.0,
      "snp_f1": 1.0,
      "indel_f1": 0.9520807061790668,
      "editing_fpr": 0.0,
      "mec_switch_error": 0.0006695681285570807,
      "phase_block_n50": 6611,
      "ase_spearman_r": 1.0,
      "asj_f1": 0.998403066113063,
      "cohort_outlier_auprc": 1.0
    },
    "ase-fdr-null": {
      "mapping_precision": 1.0,
      "mapping_recall": 0.9996666666666667,
      "mapping_f1": 0.9998333055509252,
      "base_cigar_accuracy": 0.99875128925335,
      "edit_diff": 0.018666666666666668,
      "junction_f1_0bp": 1.0,
      "junction_f1_10bp": 1.0,
      "snp_f1": 1.0,
      "indel_f1": 0.9557867360208062,
      "editing_fpr": 0.0,
      "mec_switch_error": 0.0033444816053511705,
      "phase_block_n50": 6621,
      "ase_spearman_r": 1.0,
      "asj_f1": 0.9983782030489784,
      "cohort_outlier_auprc": 1.0
    },
    "mec-hub-phase": {
      "mapping_precision": 0.9986662220740247,
      "mapping_recall": 0.9983333333333333,
      "mapping_f1": 0.9984997499583264,
      "base_cigar_accuracy": 0.9983795347733792,
      "edit_diff": 0.043,
      "junction_f1_0bp": 0.9841269841269841,
      "junction_f1_10bp": 0.9841269841269841,
      "snp_f1": 1.0,
      "indel_f1": 0.9358533791523482,
      "editing_fpr": 0.0,
      "mec_switch_error": 0.005360134003350084,
      "phase_block_n50": 6599,
      "ase_spearman_r": 1.0,
      "asj_f1": 0.9961661341853034,
      "cohort_outlier_auprc": 1.0
    }
  }
}
```

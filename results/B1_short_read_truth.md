# B1_short_read_truth — Cluster Benchmark Report

- **Gate Verdict:** `PASS`
- **Git SHA:** `c3df8499a473`
- **Binary SHA-256:** `979236137717dad41e73566d4d13745d0a71c89524c8f453aa22ca925add0702`
- **Cluster Node:** `hpc-cpu-4` (`--exclusive`)
- **Seed:** `42`

## Raw Metrics Summary

```json
{
  "hypothesis_id": "B1_short_read_truth",
  "git_sha": "c3df8499a473",
  "seed": 42,
  "gate_passed": true,
  "index_build_sec": {
    "PULSAR_0.10.0": 0.0462,
    "STAR_2.7.11b": 0.0811,
    "HISAT2_2.2.1": 0.7959
  },
  "scaling_and_accuracy": {
    "threads_16": {
      "PULSAR_0.10.0": {
        "cold_s": 0.3868,
        "warm_median_s": 0.4055,
        "repeats_s": [
          0.3868,
          0.4105,
          0.4055
        ],
        "accuracy": {
          "mapping_precision": 0.9994398991818527,
          "mapping_recall": 0.99926,
          "mapping_f1": 0.9993499414947346,
          "base_cigar_accuracy": 0.9988741566515832,
          "edit_diff": 0.01712,
          "junction_f1_0bp": 0.911764705882353,
          "junction_f1_10bp": 0.911764705882353,
          "snp_f1": 1.0,
          "indel_f1": 0.9509095895420057,
          "editing_fpr": 0.0,
          "mec_switch_error": 0.43699731903485256,
          "phase_block_n50": 11461,
          "ase_spearman_r": -0.5428571428571428,
          "asj_f1": 0.7990688368155758,
          "cohort_outlier_auprc": 1.0
        }
      },
      "STAR_2.7.11b": {
        "cold_s": 4.4457,
        "warm_median_s": 4.5004,
        "repeats_s": [
          4.4457,
          4.5004,
          4.5017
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
        "cold_s": 0.8039,
        "warm_median_s": 0.8039,
        "repeats_s": [
          0.8039,
          0.8173,
          0.7932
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
        "cold_s": 0.2172,
        "warm_median_s": 0.2098,
        "repeats_s": [
          0.2172,
          0.2098,
          0.2026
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
      "PULSAR_0.10.0": {
        "cold_s": 0.3794,
        "warm_median_s": 0.4054,
        "repeats_s": [
          0.3794,
          0.4054,
          0.4306
        ],
        "accuracy": {
          "mapping_precision": 0.9994398991818527,
          "mapping_recall": 0.99926,
          "mapping_f1": 0.9993499414947346,
          "base_cigar_accuracy": 0.9988741566515832,
          "edit_diff": 0.01712,
          "junction_f1_0bp": 0.911764705882353,
          "junction_f1_10bp": 0.911764705882353,
          "snp_f1": 1.0,
          "indel_f1": 0.9509095895420057,
          "editing_fpr": 0.0,
          "mec_switch_error": 0.43699731903485256,
          "phase_block_n50": 11461,
          "ase_spearman_r": -0.5428571428571428,
          "asj_f1": 0.7990688368155758,
          "cohort_outlier_auprc": 1.0
        }
      },
      "STAR_2.7.11b": {
        "cold_s": 5.2996,
        "warm_median_s": 5.3244,
        "repeats_s": [
          5.2996,
          5.4012,
          5.3244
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
        "cold_s": 0.8587,
        "warm_median_s": 0.9144,
        "repeats_s": [
          0.8587,
          0.9144,
          0.9145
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
        "cold_s": 0.193,
        "warm_median_s": 0.192,
        "repeats_s": [
          0.193,
          0.192,
          0.1869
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
      "mapping_precision": 0.9896942631398145,
      "mapping_recall": 0.9603333333333334,
      "mapping_f1": 0.9747927592623922,
      "base_cigar_accuracy": 0.9621728048167402,
      "edit_diff": 0.615,
      "junction_f1_0bp": 0.9841269841269841,
      "junction_f1_10bp": 0.9841269841269841,
      "snp_f1": 1.0,
      "indel_f1": 0.770293609671848,
      "editing_fpr": 0.0,
      "mec_switch_error": 0.35148173673328736,
      "phase_block_n50": 11454,
      "ase_spearman_r": 0.08571428571428572,
      "asj_f1": 0.8412129116400391,
      "cohort_outlier_auprc": 1.0
    },
    "short-discordant-mates": {
      "mapping_precision": 0.9996665555185061,
      "mapping_recall": 0.9993333333333333,
      "mapping_f1": 0.9994999166527755,
      "base_cigar_accuracy": 0.9988475279673409,
      "edit_diff": 0.015,
      "junction_f1_0bp": 0.9841269841269841,
      "junction_f1_10bp": 0.9841269841269841,
      "snp_f1": 1.0,
      "indel_f1": 0.9588607594936709,
      "editing_fpr": 0.0,
      "mec_switch_error": 0.42441471571906353,
      "phase_block_n50": 11458,
      "ase_spearman_r": -0.7142857142857143,
      "asj_f1": 0.7477414871438498,
      "cohort_outlier_auprc": 1.0
    },
    "short-nm-semantics": {
      "mapping_precision": 1.0,
      "mapping_recall": 0.999,
      "mapping_f1": 0.9994997498749374,
      "base_cigar_accuracy": 0.9980170173720162,
      "edit_diff": 0.024,
      "junction_f1_0bp": 1.0,
      "junction_f1_10bp": 1.0,
      "snp_f1": 1.0,
      "indel_f1": 0.94655704008222,
      "editing_fpr": 0.0,
      "mec_switch_error": 0.464190093708166,
      "phase_block_n50": 11451,
      "ase_spearman_r": -0.8285714285714286,
      "asj_f1": 0.8547875713379834,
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
      "mec_switch_error": 0.32965563356736877,
      "phase_block_n50": 11441,
      "ase_spearman_r": -0.14285714285714285,
      "asj_f1": 0.8751994893073731,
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
      "mec_switch_error": 0.45117056856187293,
      "phase_block_n50": 11421,
      "ase_spearman_r": -0.37142857142857144,
      "asj_f1": 0.7324035030814143,
      "cohort_outlier_auprc": 1.0
    },
    "mec-hub-phase": {
      "mapping_precision": 0.9986662220740247,
      "mapping_recall": 0.9983333333333333,
      "mapping_f1": 0.9984997499583264,
      "base_cigar_accuracy": 0.9983730831604759,
      "edit_diff": 0.044,
      "junction_f1_0bp": 0.9841269841269841,
      "junction_f1_10bp": 0.9841269841269841,
      "snp_f1": 1.0,
      "indel_f1": 0.9358533791523482,
      "editing_fpr": 0.0,
      "mec_switch_error": 0.4133779264214047,
      "phase_block_n50": 11421,
      "ase_spearman_r": -0.08571428571428572,
      "asj_f1": 0.949249920204277,
      "cohort_outlier_auprc": 1.0
    }
  }
}
```

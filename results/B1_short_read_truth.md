# B1_short_read_truth — Cluster Benchmark Report

> **Status:** `historical v0.12.0 (f34e0e08808f)` — see [`SUMMARY.md`](SUMMARY.md) and [`docs/benchmarks/current-release.md`](../docs/benchmarks/current-release.md) for the current release.

- **Gate Verdict:** `PASS`
- **Git SHA:** `f34e0e08808f`
- **Binary SHA-256:** `f13b33183488947fae1b5548e32b3d757adcb2a6e78b3ea38658de72bff5117b`
- **Cluster Node:** `hpc-node` (`--exclusive`)
- **Seed:** `42`

## Raw Metrics Summary

```json
{
  "hypothesis_id": "B1_short_read_truth",
  "git_sha": "f34e0e08808f",
  "seed": 42,
  "gate_passed": true,
  "index_build_sec": {
    "PULSAR_0.10.0": 0.1292,
    "STAR_2.7.11b": 0.0451,
    "HISAT2_2.2.1": 0.5415
  },
  "scaling_and_accuracy": {
    "threads_16": {
      "PULSAR_0.10.0": {
        "cold_s": 0.5247,
        "warm_median_s": 0.5247,
        "repeats_s": [
          0.5247,
          0.5195,
          0.5505
        ],
        "accuracy": {
          "mapping_precision": 0.9993398811786122,
          "mapping_recall": 0.99916,
          "mapping_f1": 0.9992499324939246,
          "base_cigar_accuracy": 0.9988663105820075,
          "edit_diff": 0.01702,
          "junction_f1_0bp": 0.911764705882353,
          "junction_f1_10bp": 0.911764705882353,
          "snp_f1": 1.0,
          "indel_f1": 0.9508181735076332,
          "editing_fpr": 0.0,
          "mec_switch_error": 0.4370373334400384,
          "phase_block_n50": 11461,
          "ase_spearman_r": -0.5428571428571428,
          "asj_f1": 0.7990919409761634,
          "cohort_outlier_auprc": 1.0
        }
      },
      "STAR_2.7.11b": {
        "cold_s": 4.5483,
        "warm_median_s": 4.5791,
        "repeats_s": [
          4.5483,
          4.5791,
          4.5819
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
        "cold_s": 0.7486,
        "warm_median_s": 0.8079,
        "repeats_s": [
          0.7486,
          0.8079,
          0.8128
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
        "cold_s": 0.2056,
        "warm_median_s": 0.2067,
        "repeats_s": [
          0.2056,
          0.209,
          0.2067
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
        "cold_s": 2.0049,
        "warm_median_s": 0.427,
        "repeats_s": [
          2.0049,
          0.4065,
          0.427
        ],
        "accuracy": {
          "mapping_precision": 0.9993398811786122,
          "mapping_recall": 0.99916,
          "mapping_f1": 0.9992499324939246,
          "base_cigar_accuracy": 0.9988663105820075,
          "edit_diff": 0.01702,
          "junction_f1_0bp": 0.911764705882353,
          "junction_f1_10bp": 0.911764705882353,
          "snp_f1": 1.0,
          "indel_f1": 0.9508181735076332,
          "editing_fpr": 0.0,
          "mec_switch_error": 0.4370373334400384,
          "phase_block_n50": 11461,
          "ase_spearman_r": -0.5428571428571428,
          "asj_f1": 0.7990919409761634,
          "cohort_outlier_auprc": 1.0
        }
      },
      "STAR_2.7.11b": {
        "cold_s": 5.2918,
        "warm_median_s": 5.3192,
        "repeats_s": [
          5.2918,
          5.3416,
          5.3192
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
        "cold_s": 0.8621,
        "warm_median_s": 0.914,
        "repeats_s": [
          0.8621,
          0.9318,
          0.914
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
        "cold_s": 0.1952,
        "warm_median_s": 0.1924,
        "repeats_s": [
          0.1952,
          0.1874,
          0.1924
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
      "mapping_precision": 0.9890147614143495,
      "mapping_recall": 0.9603333333333334,
      "mapping_f1": 0.9744630475224083,
      "base_cigar_accuracy": 0.9625464122881349,
      "edit_diff": 0.6116666666666667,
      "junction_f1_0bp": 0.9841269841269841,
      "junction_f1_10bp": 0.9841269841269841,
      "snp_f1": 1.0,
      "indel_f1": 0.7705814622913069,
      "editing_fpr": 0.0,
      "mec_switch_error": 0.35192837465564736,
      "phase_block_n50": 11454,
      "ase_spearman_r": 0.08571428571428572,
      "asj_f1": 0.841419732985998,
      "cohort_outlier_auprc": 1.0
    },
    "short-discordant-mates": {
      "mapping_precision": 0.9996665555185061,
      "mapping_recall": 0.9993333333333333,
      "mapping_f1": 0.9994999166527755,
      "base_cigar_accuracy": 0.9988279201242035,
      "edit_diff": 0.013666666666666667,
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
      "base_cigar_accuracy": 0.9990516858248181,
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
      "base_cigar_accuracy": 0.9987293594287886,
      "edit_diff": 0.01633333333333333,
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
      "base_cigar_accuracy": 0.9983686681494386,
      "edit_diff": 0.044333333333333336,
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

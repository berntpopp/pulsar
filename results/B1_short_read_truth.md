# B1_short_read_truth — Cluster Benchmark Report

- **Gate Verdict:** `PASS`
- **Git SHA:** `21ca14e`
- **Binary SHA-256:** `f4808aebb1f8ef0f83f1f79f5cf02b228b4e772b20ec201c9b5e43cb85b8bb3c`
- **Cluster Node:** `hpc-cpu-30` (`--exclusive`)
- **Seed:** `42`

## Raw Metrics Summary

```json
{
  "hypothesis_id": "B1_short_read_truth",
  "git_sha": "21ca14e",
  "seed": 42,
  "gate_passed": true,
  "index_build_sec": {
    "PULSAR_0.6.0": 0.048,
    "STAR_2.7.11b": 0.104,
    "HISAT2_2.2.1": 0.726
  },
  "scaling_and_accuracy": {
    "threads_16": {
      "PULSAR_0.6.0": {
        "cold_s": 0.3689,
        "warm_median_s": 0.3906,
        "repeats_s": [
          0.3689,
          0.4079,
          0.3906
        ],
        "accuracy": {
          "mapping_precision": 0.9995999279870377,
          "mapping_recall": 0.99942,
          "mapping_f1": 0.9995099558960306,
          "base_cigar_accuracy": 0.9988898483038415,
          "edit_diff": 0.017,
          "junction_f1_0bp": 0.898550724637681,
          "junction_f1_10bp": 0.898550724637681,
          "snp_f1": 1.0,
          "indel_f1": 0.9564859676387238,
          "editing_fpr": 0.0,
          "mec_switch_error": 0.004883809371309621,
          "phase_block_n50": 6660,
          "ase_spearman_r": 1.0,
          "asj_f1": 0.9976333865661016,
          "cohort_outlier_auprc": 1.0
        }
      },
      "STAR_2.7.11b": {
        "cold_s": 4.4771,
        "warm_median_s": 4.5097,
        "repeats_s": [
          4.4771,
          4.5097,
          4.5125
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
        "cold_s": 0.8656,
        "warm_median_s": 0.8656,
        "repeats_s": [
          0.8656,
          0.8469,
          0.8932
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
        "cold_s": 0.2127,
        "warm_median_s": 0.2054,
        "repeats_s": [
          0.2127,
          0.1982,
          0.2054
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
      "PULSAR_0.6.0": {
        "cold_s": 0.3389,
        "warm_median_s": 0.3705,
        "repeats_s": [
          0.3389,
          0.3751,
          0.3705
        ],
        "accuracy": {
          "mapping_precision": 0.9995999279870377,
          "mapping_recall": 0.99942,
          "mapping_f1": 0.9995099558960306,
          "base_cigar_accuracy": 0.9988898483038415,
          "edit_diff": 0.017,
          "junction_f1_0bp": 0.898550724637681,
          "junction_f1_10bp": 0.898550724637681,
          "snp_f1": 1.0,
          "indel_f1": 0.9564859676387238,
          "editing_fpr": 0.0,
          "mec_switch_error": 0.004883809371309621,
          "phase_block_n50": 6660,
          "ase_spearman_r": 1.0,
          "asj_f1": 0.9976333865661016,
          "cohort_outlier_auprc": 1.0
        }
      },
      "STAR_2.7.11b": {
        "cold_s": 5.3307,
        "warm_median_s": 5.3676,
        "repeats_s": [
          5.3307,
          5.3677,
          5.3676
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
        "cold_s": 0.9195,
        "warm_median_s": 0.9585,
        "repeats_s": [
          0.9195,
          1.003,
          0.9585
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
        "cold_s": 0.1678,
        "warm_median_s": 0.1676,
        "repeats_s": [
          0.1678,
          0.1676,
          0.1657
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
      "mapping_precision": 0.9900377877018207,
      "mapping_recall": 0.9606666666666667,
      "mapping_f1": 0.9751311114870581,
      "base_cigar_accuracy": 0.9622124040728656,
      "edit_diff": 0.6143333333333333,
      "junction_f1_0bp": 0.9841269841269841,
      "junction_f1_10bp": 0.9841269841269841,
      "snp_f1": 1.0,
      "indel_f1": 0.7725964306275187,
      "editing_fpr": 0.0,
      "mec_switch_error": 0.02220680083275503,
      "phase_block_n50": 6626,
      "ase_spearman_r": 1.0,
      "asj_f1": 0.9703293120313009,
      "cohort_outlier_auprc": 1.0
    },
    "short-discordant-mates": {
      "mapping_precision": 1.0,
      "mapping_recall": 0.9996666666666667,
      "mapping_f1": 0.9998333055509252,
      "base_cigar_accuracy": 0.9988631879225982,
      "edit_diff": 0.014666666666666666,
      "junction_f1_0bp": 0.9841269841269841,
      "junction_f1_10bp": 0.9841269841269841,
      "snp_f1": 1.0,
      "indel_f1": 0.9620253164556962,
      "editing_fpr": 0.0,
      "mec_switch_error": 0.0053583389149363695,
      "phase_block_n50": 6645,
      "ase_spearman_r": 1.0,
      "asj_f1": 0.9968695652173913,
      "cohort_outlier_auprc": 1.0
    },
    "short-nm-semantics": {
      "mapping_precision": 1.0,
      "mapping_recall": 0.999,
      "mapping_f1": 0.9994997498749374,
      "base_cigar_accuracy": 0.9980281732258567,
      "edit_diff": 0.024,
      "junction_f1_0bp": 1.0,
      "junction_f1_10bp": 1.0,
      "snp_f1": 1.0,
      "indel_f1": 0.9496402877697842,
      "editing_fpr": 0.0,
      "mec_switch_error": 0.0016733601070950468,
      "phase_block_n50": 6644,
      "ase_spearman_r": 1.0,
      "asj_f1": 0.9984152139461173,
      "cohort_outlier_auprc": 1.0
    },
    "adar-editing-strand": {
      "mapping_precision": 0.998,
      "mapping_recall": 0.998,
      "mapping_f1": 0.998,
      "base_cigar_accuracy": 0.9990628267644153,
      "edit_diff": 0.013666666666666667,
      "junction_f1_0bp": 1.0,
      "junction_f1_10bp": 1.0,
      "snp_f1": 1.0,
      "indel_f1": 0.9546027742749055,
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
      "edit_diff": 0.019,
      "junction_f1_0bp": 1.0,
      "junction_f1_10bp": 1.0,
      "snp_f1": 1.0,
      "indel_f1": 0.9557867360208062,
      "editing_fpr": 0.0,
      "mec_switch_error": 0.004013377926421404,
      "phase_block_n50": 6621,
      "ase_spearman_r": 1.0,
      "asj_f1": 0.9977294842685696,
      "cohort_outlier_auprc": 1.0
    },
    "mec-hub-phase": {
      "mapping_precision": 0.9986662220740247,
      "mapping_recall": 0.9983333333333333,
      "mapping_f1": 0.9984997499583264,
      "base_cigar_accuracy": 0.9983772087440742,
      "edit_diff": 0.042666666666666665,
      "junction_f1_0bp": 0.9841269841269841,
      "junction_f1_10bp": 0.9841269841269841,
      "snp_f1": 1.0,
      "indel_f1": 0.9369988545246277,
      "editing_fpr": 0.0,
      "mec_switch_error": 0.0053583389149363695,
      "phase_block_n50": 6599,
      "ase_spearman_r": 1.0,
      "asj_f1": 0.9964867454487385,
      "cohort_outlier_auprc": 1.0
    }
  }
}
```

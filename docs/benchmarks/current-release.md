# PULSAR Current Release Benchmark Report (`v0.26.0-dev` vs `v0.25.0` & Comparators)

- **Hardware:** `slurm-hpc` Intel Xeon Cascadelake compute nodes (`-C cascadelake`, 16 threads unless noted)
- **Evaluated Builds:**
  - `v0.25.0` baseline (`2ed7652`)
  - Wave 1 (`af9cd54` / `7c2fa67`, 100% bit-exact parity with `v0.25.0`, `NON_EVAL_ZMM = 0`)
  - Wave 2 final (`63d11b9`, `(OUTPUT-CHANGING)` accuracy release `ID-07`..`ID-11` + `SiteProbe::max_ed` fix + ONT `MIN_FLANK_M=10` / `>= 4 bp` HP-flank restoration; `NON_EVAL_ZMM = 0`, `827/827` tests PASS with `PULSAR_REQUIRE_DATA=1`, `63/63` golden gate PASS `1T == 4T`; Tier-2 scale & SR real-data timings measured on `c63ff95`)
- **Simulator & Scorer:** `pulsar-sim v0.2.8` (`seed = 42` for `matched_40k`, deterministic `ChaCha8Rng`/`ChaCha20Rng` for `Adv-1..7` and `SMN1`/`SMN2`)
- **External Comparators (`slurm-hpc`):** `STAR 2.7.11b`, `HISAT2 2.2.1`, `minimap2 2.31-r1302`, `bcftools 1.21`, `whatshap`, `R OUTRIDER 1.28.1`, `Bioconductor FRASER 2.6.1`

---

## 1. Performance, Peak RSS & Bit-Exact Parity (Wave 1 `af9cd54` & Wave 2 `c63ff95` vs `v0.25.0`, 16T)

| Workload (16T unless noted) | `v0.25.0` Wall / CPU | Wave 1 `af9cd54` Wall / CPU | Wave 2 `c63ff95` Wall | `v0.25.0 -> w1/w2` VmHWM (`time -v`) | Parity & Determinism |
|---|---:|---:|---:|---:|---|
| **GRCh38 `sr.pidx` build (ID-01, same-node)** | `0:50.64` / `211.7s` | **`0:46.51`** (`-8.2%`) / `213.4s` | — | `12.01 -> 12.45 GiB` | `.pidx` SHA-256 byte-identical (`digest_s 29.43s -> 0.0004s`); `16T == 3T` PASS |
| **`sr_full10m_vcf` + `--write-bai` (ID-02/03/12A)** | `2:33` / `1836.3s` | **`2:31.84`** / **`1714.0s`** (`-6.7%` CPU) | `2:40.78` | **`11.39 -> 10.64 / 10.67 GiB`** (`-730..-765 MiB`) | Wave 1: 8/8 outputs byte-identical; `sr_pe` `16T == 3T` PASS; `50/50` `.bai` region checks PASS |
| **`lr_cdna_full` (ID-02/04)** | `8:13`–`8:31` / `6348s` | **`7:19.46`** (`-11..14%`) / **`5420.1s`** (`-14.6%` CPU) | **`7:21.85`** | **`10.35 -> 10.29 / 10.26 GiB`** | Wave 1: SAM/VCF/ASJ SHA-256 byte-identical |
| **`lr_hifi` `--out-bam --write-bai` (ID-12A-2)** | `2:20` (SAM) | **`2:03.32`** (16T) / `6:29.26` (3T) | **`2:04.65`** (16T) / `6:36.78` (3T) | `1.11–1.13 GiB` (16T) / `1.03 GiB` (3T) | `16T == 3T` BAM records, VCF, ASJ byte-identical; `quickcheck`/`idxstats` PASS |
| **B7 `N=100` `splice-screen` (no `--gtf`, ID-05)** | `1:28.69` / `1198.1s` | **`1:11.89`** (`-18.9%`) / **`914.1s`** (`-23.7%` CPU) | **`1:11.85`** | `4.64 -> 4.67 / 4.70 GiB` | `v0.25.0 == w1 == w2 == 3T` SHA-256 byte-identical (`cab67d72...`) |
| **B7 `N=100` `splice-screen --gtf` (ID-11)** | — | — | **`1:22.36`** (16T) / `3:34.12` (3T) | `5.11 GiB` (16T) / `4.85 GiB` (3T) | `16T == 3T` byte-identical (`jx` & `.genes.tsv`, `1,068` gene calls from `2,753` jx calls) |
| **B7 `N=100` `outrider`** | `0:08` | — | **`0:07.95`** (vs R `6:51.26`, **`51.7x`** faster) | **`1.23 GiB`** (vs R `2.38 GiB`) | SHA-256 byte-identical to `v0.25.0` (`1,026` calls vs R `718`) |
| **`h13b` (reduced GTF, 16T)** | `1:02` | — | **`0:30.70`** | **`8.23 GiB`** | PASS |

---

## 2. Simulated Ground-Truth Accuracy (`pulsar-sim v0.2.8`, Wave 2 `63d11b9` vs `v0.25.0`)

### 2.1 Stratified `matched_40k` (`seed = 42`, Slurm `32942303`)

| Platform | `jx_f1_0bp` (`v0.25.0 -> 63d11b9`) | `snp_f1` | `indel_f1` | `mec_switch_err` | `asj_f1` | `hp_flank_snp_f1` |
|---|---:|---:|---:|---:|---:|---:|
| **`sr`** | `0.8805 ->` **`0.8944`** (`+0.014`) | `0.8163 -> 0.8163` | `0.9333 -> 0.9333` | `0.0204 -> 0.0203` | `0.7024` | `0.7273 -> 0.7273` |
| **`ont-cdna`** | `0.3734 ->` **`0.5342`** (`+0.161`) | `0.5500 -> 0.5500` | `0.4000 -> 0.4000` | `0.0350 ->` **`0.0280`** | `0.8286` | `0.2222 -> 0.2222` |
| **`ont-drna`** | `0.7558 ->` **`0.8176`** (`+0.062`) | `0.5405 -> 0.5405` | `0.4000 -> 0.4000` | `0.0028 -> 0.0028` | `0.9216` | `0.0000 -> 0.0000` |
| **`hifi`** | `0.5652 ->` **`0.6933`** (`+0.128`) | `0.7143 ->` **`0.7442`** (`+0.030`) | `0.8571 -> 0.8000` | `0.0071 -> 0.0099` | `0.9392` | `0.2500 ->` **`0.4444`** (`+0.194`) |

### 2.2 Adversarial Pack (`Adv-1..7`, `32942365`) & `ID-10` 40-Sample `SMN1`/`SMN2` Cohort (`32941799`)

- **`Adv-1`:** `mapping_f1 = 0.9988`, `jx_f1 = 1.0`, `indel_f1 = 0.9756`, `false_pass_snvs_near_hom_indel = 0`, `ins_6_12 = 6/6`, `ins_13_15 = 6/6`, `del_6_15 = 6/6`, `splice_adj_del = 4/6`.
- **`Adv-2` (`#407`):** Fusion calls **`2 (P = 0.50) -> 1 (P = 1.0, R = 1.0)`**, `mapping_f1 = 0.9959`, `false_pass_snvs_on_paralog = 1`.
- **`Adv-3` (`#417`):** `lr_smn_mapq0 = 313/313`, `nh1_bug = 0`, `false_high_mapq = 0`, `lr_annot_micro = 6/6`.
- **`Adv-4` (`#410`):** `ont_cdna false_jx_rate = 0.0053` (`jx_rec = 0.9669`, `prec = 0.9947`); `hifi false_jx_rate = 0.0030` (`jx_rec = 0.9663`, `prec = 0.9970`).
- **`Adv-5` (`#412`):** `ont_cdna blind_snp_f1 = 0.8462` (`hp1_bias = 0.0000`, `sw = 0.0`); `ont_drna blind_snp_f1 = 0.8679` (`hp1_bias = 0.0004`, `sw = 0.0`).
- **`Adv-6` (`#409`, `#413`):** `deep_7x = true`, `sibling_2x = 2/2`, `null_fp = 0`, `ase_power = 4/4`, `ase_null_fp = 0/16`.
- **`Adv-7`:** `mapping_f1 = 0.9621`, `read_jx_rec = 0.9145`, `read_jx_prec = 0.9943`, `novel_jx_rec = 1.0`, `jx_prec = 0.9286`, `pseudogene_misassigned = 3`.
- **`ID-10` (`#408`) `SMN1`/`SMN2` (40 samples):** `NH = 2` novel junction split counts `0/0/1 -> 148/167/127` (`CASE_03`/`CASE_04`/`CASE_05`); **`paralog999` `6/6` cases called at Rank 1–2 with `0/32` control FPs** (Exon 7 `I6`/`I7` kept cleanly unmerged); **`paralog100` `6/6` cases called with `0` control FPs**.
- **`B7` `sr_full10m_vcf` (`32941802`):** PASS VCF `SNP FP = 12,837` (vs `12,841` in `v0.25.0`), `INDEL TP = 4,816 / FP = 1,616` (`Prec = 0.7488`).

---

## 3. Real Human Data (`GIAB HG002`, Held-Out `HG001/NA12878`, `SG-NEx`, `FRASER 2.6.1`) vs Comparators

| Dataset & Tool (16T align) | Wall (Align + Call/Phase) | Peak RSS | SNP TP / FP | SNP Prec / Rec / F1 | Indel TP / FP (Prec / F1) | `whatshap` Pairs / SwErr |
|---|---:|---:|---:|---:|---:|---:|
| **`HG002` PE 1M — `PULSAR v0.25.0`** | `0:25.21` (all-in-one) | `8.94 GiB` | `2,973 / 493` | `0.8578` / `0.3092` / `0.4545` | `0.4735` / `0.2697` | — |
| **`HG002` PE 1M — `PULSAR w2` (`c63ff95`)** | `0:29.19` (all-in-one) | **`8.32 GiB`** | `2,969 / 482` (`-11` FP) | **`0.8604`** / `0.3087` / `0.4544` | `0.4735` / `0.2697` | — |
| **`HG002` PE 1M — `STAR 2.7.11b + bcftools`** | `0:33.83 + 6:50.06` (`idx 18:21`) | `29.90 GiB` | `4,355 / 1,036` | `0.8081` / `0.4748` / `0.5982` | `0.6995` / `0.3869` | — |
| **`HG002` PE 1M — `HISAT2 2.2.1 + bcftools`** | `0:22.25 + 6:26.49` (`idx 17:54`) | `4.36 GiB` | `6,120 / 2,287` | `0.7280` / `0.6901` / `0.7085` | `0.3917` / `0.4106` | — |
| **`HG002` Kinnex 100k — `PULSAR v0.25.0`** | `0:24.50` (all-in-one) | `7.91 GiB` | `501 / 12` | `0.9766` / `0.1355` / `0.2380` | `95 / 162` (`0.3696` / `0.2710`) | `200` / `0.0000` |
| **`HG002` Kinnex 100k — `PULSAR 63d11b9`** *(BAM+BAI)* | **`0:24.52`** (all-in-one) | `7.94 GiB` | **`552 / 12` (`+51` TP, `+0` FP)** | **`0.9787`** / `0.1493` / **`0.2591`** | `95 / 162` (`0.3696` / `0.2710`) | **`220` / `0.0000`** |
| **`HG002` Kinnex 100k — `minimap2 + bcftools + whatshap`** | `2:06.88 + 3:18.29 + 0:17.52` | `19.37 GiB` | `2,973 / 183` | `0.9420` / `0.8020` / `0.8664` | `0.6225` / `0.3883` | `618` / `0.0016` |
| **`HG002` dRNA 100k — `PULSAR v0.25.0`** | — | — | `93 / 58` | `0.6159` / — / `0.1595` | `3 / 659` | `50` / `0.0000` |
| **`HG002` dRNA 100k — `PULSAR 63d11b9`** *(BAM+BAI)* | **`0:15.62`** (all-in-one) | **`7.90 GiB`** | `93 / 58` | **`0.6159`** / `0.0916` / `0.1595` | **`3 / 580`** (`-79` FP vs `v0.25.0`)* | `50` / `0.0000` |
| **`HG002` dRNA 100k — `minimap2 + bcftools + whatshap`** | `1:27.63 + 2:42.65 + 0:13.95` | `18.36 GiB` | `314 / 262` | `0.5451` / `0.3267` / `0.4086` | `1 / 19` (`0.0500` / `0.0204`) | `102` / `0.0000` |
| **`HG001` dRNA 150k (held-out) — `PULSAR v0.25.0`** | — | — | `198 / 99` | `0.6667` / — / `0.1275` | `2 / 3,979` | — |
| **`HG001` dRNA 150k (held-out) — `PULSAR 63d11b9`** | **`0:33.53`** (all-in-one) | **`7.85 GiB`** | `198 / 99` | **`0.6667`** / `0.0705` / `0.1275` | **`2 / 3,389`** (`-590` FP vs `v0.25.0`)* | — |
| **`HG001` dRNA 150k (held-out) — `minimap2 + bcftools`** | `1:55.03 + 10:32.84` | `18.36 GiB` | `487 / 1,379` | `0.2610` / `0.1764` / `0.2105` | `1 / 26` (`0.0370` prec) | — |

*\*Known limit (`docs/known-limits.md`): although ONT dRNA indel FPs dropped below `v0.25.0` (`580` vs `659` on `HG002`, `3,389` vs `3,979` on `HG001`), noisy direct-RNA indels remain uncalibrated; filter ONT dRNA VCFs to SNVs for high-precision variant analysis.*

### Additional Real-Data & CI Checks (`32941800`, `32941801`, `32942300`, `32942301`)
- **Workspace CI (`32942301`, `PULSAR_REQUIRE_DATA=1`):** `check.sh fmt lint loc selftest doctest docs meta` PASS + **`827 passed, 0 failed, 3 ignored`** (26 suites).
- **Golden Gate (`32942300`):** **`63/63` PASS (`1T == 4T`)** (`19/63` refreshed vs `v0.25.0`; `manifest.tsv` SHA-256 `8d2eded6ebbb4781b456a7428816ee48e445173e53cc01018d390780133980fc`).
- **`SG-NEx` `K562` `chr22` (16T, native BAM+BAI):** `ont-cdna` `0:01.26` (`170 MiB`, `1,012` mapped, `94` PASS VCF); `ont-drna` `0:00.80` (`155 MiB`, `565` mapped, `66` PASS VCF). All 4 real-data native `.bam`+`.bai` pairs passed `samtools quickcheck`.
- **`FRASER 2.6.1` Bioconductor fixture (`data/raw/fraser`, `TIMMDC1`/`MCOLN1`, `N = 12`):** `FRASER 2.6.1` emits `0` FDR-significant calls (`min padjust = 1.0`; top raw `MCOLN1` `p = 0.00342`, `deltaPsi = -0.54` at `chr19:7592515-7592749 sample3`; `TIMMDC1` top raw `p = 0.0103` at `chr3:119217436-119219541 sample9`). `PULSAR splice-screen` rejects `N = 12 < 25` (`needs >= 25 samples; add reference samples with --panel`), as designed.

# pulsar `v0.26.0` Benchmark Report & `v0.27-rc` Status

[← Documentation index](../README.md)

## `v0.27-rc` Summary (Waves 0–3, `wave-3` `3f36537`)

`v0.27-rc` adds bit-exact runtime/memory hardening (64-bp word scan in `aligner_rescue`, 1-fd extent spill + zero-thread mid-wave Rayon merge refill, explicit `--tmp-dir`, 1 MiB `Sha256Writer` chunking), additive formats & cohort tooling (SR `--out-sj`, `--include-zero-genes`, LR `--out-counts`/`--out-fraser`/`--out-qc`, `outrider --panel` + `--samplesheet` + default `BY` + `raw_count`/`expected_count`, mixed-protocol pre-fit guard, fusion `split_reads`/`discordant_pairs`), and Wave 3 accuracy/screening improvements (SR indel-dip & interval `is_near_sj` fix, `ont-drna` 2-bit QUAL weighting, `splice-screen --gene-panel`, verify `!is_acgt` backport). Full ledger: [`results/v027_wave3_validation.md`](../../results/v027_wave3_validation.md).

- **Locally verified (`AMD Ryzen 9 9950X`, `16T`, `63/63` golden gate `1T == 4T`, Wave 2 = exact `7` refreshed goldens, Wave 3 = `0/63` golden diffs):**
  - **P0.5 `outrider` `BH` vs `BY` (`slurm-hpc` `OUTRIDER 1.28.1`):** Switching default FDR to `by` narrows the simulated B7 `N = 100` call-count gap from `+42.9%` (`1,026` vs `718`) to `+0.40%` (`752` vs `749`, Jaccard `0.9960`) on `BY + shared + matched q = 6` (`-1.82%` on planted-truth `N = 100`, `9.7×` fewer FPs `29 -> 3`; strict precision prong misses by `-0.0044 pp`, so no "drop-in" claim is made; see [`results/v027_outrider_bh_by.md`](../../results/v027_outrider_bh_by.md)).
  - **P3.1 SR indel-dip fix (`#421`, `de9e6bd`):** Local 10M GRCh38 proxy PASS indels `5,029 TP / 1,684 FP` (`P = 0.7491`, `near_sj` P `0.7027 -> 0.7579`, `+5.52 pp`), `matched_40k` SR `jx_f1 = 0.894410`, Tier-0.5 fixture (`fixtures/tier05_indel_sj/`) fails `v0.26.0` / passes P3.1, expanded Adv-1 (`288` DELs + `32` INS, `4` held-out seeds) `0 FP / 100% TP`, `16T == 3T`.
  - **P3.2 `ont-drna` 2-bit QUAL (`#420`, `073d4d6`):** Local `HG002` dRNA `75k` `DP >= 4` SNP precision **`0.8667`** (`39 TP / 6 FP`: `+9.31 pp` vs baseline `0.7736`, `+5.09 pp` vs best no-QUAL Arm 3 `0.8158`, `+16.83 pp` vs base-shuffled-QUAL `0.6984`); `DP >= 15` F1 `0.4466`, `0` indel FPs; `0 kB` `VmHWM` delta; `3T == 16T`.
  - **P3.3 `--gene-panel` (`ed95b82`) & P3.5 `!is_acgt` (`3f36537`):** Planted `k = 12` low-coverage panel outlier detected in `<out>.panel.tsv` with main `<out>` `100%` byte-identical (`1T == 16T`); `ALT2` `C->A` next to `N`/IUPAC runs fixed in `compute_genomic_diff_words`.
- **`CLUSTER_PENDING` (`slurm-hpc` Cascade Lake — required before tagging `v0.27.0`):**
  - Interleaved A/B Cascade Lake timing for `P1.1` (`HG002` `107.4M` PE `<= -4.0%` user CPU) and `P1.2` (`sr_full10m_vcf` wall `<= 2:35`, `RSS <= 10.8 GiB`).
  - `$PULSAR_GATE` `sr_full10m_vcf` (`CTRL_02`) PASS indel gate (`TP >= 4,926`, `FP <= 1,485`) and 3-BED `hap.py` ([`scripts/cluster/v027_happy_3bed.sh`](../../scripts/cluster/v027_happy_3bed.sh)) on `HG002` PE / Kinnex / dRNA.
  - Held-out `HG001/NA12878` dRNA `150k` gate (`SNP prec >= 0.60`, `TP >= 226`, `indel FP <= 95`, `>= +5 pp` over both no-QUAL and shuffled-QUAL controls), full `7.01M` `HG002` dRNA (`F1 >= 0.35`, `indel FP <= 350`, `RSS <= 13.0 GiB`), `HG002` Kinnex non-regression, and `SG-NEx` (`K562`/`Hct116`).
  - 100-sample GRCh38 `splice-screen --gene-panel` overhead (`<= +3%` RSS/wall), `--out-sj` vs `STAR` Spearman/ingest check, and `#403` exact ONT per-HP-length (`L = 1..=8+`) table + non-CephFS NFS lock stress.

---

## `v0.26.0` Baseline Benchmark Report

pulsar `v0.26.0` is `3.3×` to `8.8×` faster and uses `1.75×` to `2.54×` less peak RAM than two-stage `STAR` or `minimap2 + bcftools` pipelines on full-depth `GIAB HG002` human RNA-seq datasets, while delivering higher SNP precision on PacBio Kinnex (`96.6%` at `DP >= 15`, F1 `0.904`) and `58×` lower phasing switch error (`0.03%`). On low-depth sites (`DP >= 4`) and noisy ONT direct RNA, default inline calling trades recall for speed and precision; use `--call-preset sensitive` or run an external caller on pulsar's coordinate-sorted `.bam` + `.bai` when maximum sensitivity is required.

- **Hardware:** `slurm-hpc` Intel Xeon Cascadelake compute nodes (`-C cascadelake`, `16` threads unless noted).
- **Evaluated Release Build:** pulsar `v0.26.0` (`65784e3`, `NON_EVAL_ZMM = 0`, `869` passed / `0` failed / `3` ignored workspace tests with `PULSAR_REQUIRE_DATA=1`, `63/63` golden gate PASS with `1T == 4T`), compared against `v0.25.0` (`2ed7652`) and intermediate `v0.26` development snapshot `63d11b9`.
- **Simulator & Scorer:** [`pulsar-sim`](https://github.com/berntpopp/pulsar-sim) `v0.2.8` (developed by the same author as pulsar; `seed = 42` for `matched_40k`, fixed `ChaCha8Rng`/`ChaCha20Rng` seeds for adversarial and `SMN1`/`SMN2` cohorts).
- **External Comparators (`slurm-hpc`):** `STAR 2.7.11b`, `HISAT2 2.2.1`, `minimap2 2.31-r1302`, `bcftools 1.21`, `whatshap`, `R OUTRIDER 1.28.1`, `Bioconductor FRASER 2.6.1`.

---

## 1. Full-Depth Real Human `GIAB HG002` Benchmarks (16T Cascadelake)

Datasets: Illumina PE full (`107,373,418` pairs, `13.69 GiB`), PacBio Kinnex FLNC (`5,000,000` reads, `3.49 GiB`), ONT direct RNA full (`7,013,649` reads, `5.61 GiB`). No `GIAB HG002` ONT cDNA dataset exists in `data_RNAseq`.

| Dataset & Tool | Wall (Align / Call / Phase = Total) | Peak RSS (`MaxThr`) | Primary Mapped (`Annot/Canon` Jx) | `DP >= 4` SNP P / R / F1 (INDEL F1 / FP) | `DP >= 8` SNP P / R / F1 (INDEL F1) | `DP >= 15` SNP P / R / F1 (INDEL F1) | `whatshap` Pairs / SwErr |
|---|---|---|---|---|---|---|---|
| **Kinnex `5.00M` — pulsar `v0.26.0` (`65784e3`)** | **`11m14s` all-in-one** (**`8.8×` faster**) | **`12.44 GiB`** (`20`) | **`4,999,916` (`99.998%`)** (`95.6%/98.6%`) | `0.923 / 0.598 / 0.726` (`0.408` / `2,880`) | **`0.940 / 0.813 / 0.872`** (**`0.529`**) | **`0.966 / 0.848 / 0.904`** (**`0.583`**, `1,455` SNP FP) | **`24,168` / `0.03%`** (`8` sw) |
| **Kinnex `5.00M` — pulsar `63d11b9`** | `12m51s` all-in-one | `12.44 GiB` (`177`) | `4,999,916` (`99.998%`) | `0.981 / 0.299 / 0.458` (`0.383` / `13,801`) | `0.983 / 0.520 / 0.680` (`0.511`) | `0.987 / 0.644 / 0.779` (`0.565`) | `18,382` / `0.34%` (`62` sw) |
| **Kinnex `5.00M` — `minimap2 + bcftools + whatshap`** | `44m53s` + `45m08s` + `8m27s` = `98m27s` | `22.68 GiB` (`1.82×`) | `4,999,142` (`99.98%`) (`96.1%/98.2%`) | `0.748 / 0.839 / 0.791` (`0.418`, `48,202` SNP FP) | `0.781 / 0.928 / 0.848` (`0.489`) | `0.797 / 0.961 / 0.871` (`0.512`, `12,068` SNP FP) | `37,676` / `1.74%` (`657` sw) |
| **PE `107.4M` — pulsar `v0.26.0` (`65784e3`)** | **`34m53s` all-in-one** (**`3.3×` faster**) | **`12.53 GiB`** (`21`) | **`207.8M` (`96.76%`)** (`97.6%/99.8%`) | **`0.551` / `0.430` / `0.483`** (**`0.281`**) | **`0.551 / 0.711 / 0.621`** (**`0.357`**) | **`0.642 / 0.878 / 0.742`** (`0.433`) | — |
| **PE `107.4M` — `STAR + bcftools`** | `29m05s` + `85m35s` = `114m40s` | `31.78 GiB` (`2.54×`) | `201.6M` (`93.86%`) | `0.516 / 0.475 / 0.494` (`0.270`) | `0.592 / 0.622 / 0.607` (`0.351`) | *(evaluating)* | — |
| **ONT dRNA `7.01M` — pulsar `v0.26.0` (`65784e3`)** | **`9m27s` all-in-one** (**`4.7×` faster**) | **`12.53 GiB`** (`20`) | **`2,533,886` (`36.13%`)** (`97.8%/99.1%`) | `0.258 / 0.170 / 0.205` (**`314` INDEL FP, `-98.5%`**) | `0.262 / 0.245 / 0.253` (`0.026` / `234` FP) | `0.251 / 0.287 / 0.268` (**`61` INDEL FP, `-99.0%`**) | **`275` / `0.36%`** (`1` sw) |
| **ONT dRNA `7.01M` — pulsar `63d11b9`** | `8m50s` all-in-one | `12.53 GiB` (`176`) | `2,533,886` (`36.13%`) | `0.417 / 0.103 / 0.165` (`20,839` INDEL FP) | `0.421 / 0.149 / 0.221` (`14,702` FP) | `0.425 / 0.190 / 0.263` (`6,356` FP) | `247` / `0.40%` (`1` sw) |
| **ONT dRNA `7.01M` — `minimap2 + bcftools + whatshap`** | `19m19s` + `23m15s` + `2m08s` = `44m42s` | `21.97 GiB` (`1.75×`) | `2,483,101` (`35.40%`) (`96.6%/99.5%`) | `0.404 / 0.316 / 0.355` (`2,136` INDEL FP) | `0.396 / 0.384 / 0.390` (`0.016` / `1,463` FP) | `0.382 / 0.430 / 0.404` (`880` INDEL FP) | `430` / `1.16%` (`5` sw) |

*Methodology notes:*
- **Per-tool callable denominators:** Recall at `DP >= 4`, `DP >= 8`, and `DP >= 15` is evaluated with `hap.py` inside each aligner's own callable depth mask within the GIAB high-confidence BED. Because aligners differ in mapped read count and splice placement, their callable truth denominators differ slightly (for example, on `HG002` PE `1M` at `DP >= 4`: `~9,618` sites for pulsar vs `~9,172` for `STAR` vs `~8,868` for `HISAT2`).
- **Comparator threading:** All aligners (`pulsar`, `STAR`, `HISAT2`, `minimap2`) ran with `16` threads. `bcftools mpileup | bcftools call` ran with standard single-process calling plus threaded BGZF I/O, and `whatshap phase` ran single-threaded per standard usage.
- **Full-depth PE SNP precision:** On `107.4M` PE pairs at `DP >= 4`, both pulsar (`55.1%`) and `STAR + bcftools` (`51.6%`) encounter biological Alu/intronic RNA editing (`Ti/Tv 3.49`).
- **ONT dRNA `65784e3` verification:** Full `7.01M` dRNA metrics above are from `3accdab` (`9m27s`, `MaxThr = 20`), with `65784e3` completing alignment/calling in `9m32s` (`MaxThr = 20`) and verified on both `HG002` `100k` and held-out `HG001` `150k` below; `Hifi` outputs are verified byte-identical between `3accdab` and `65784e3`, and SR outputs are byte-identical between `63d11b9` and `65784e3`.

---

## 2. Real Human Subsamples (`HG002`, `--call-preset sensitive`) & Held-Out `HG001/NA12878`

| Dataset & Tool (16T align) | Wall (Align + Call/Phase) | Peak RSS | `DP >= 4` SNP P / R / F1 | `DP >= 8` / `DP >= 15` SNP F1 | `DP >= 4` INDEL TP / FP (F1) | `whatshap` Pairs / SwErr |
|---|---:|---:|---:|---:|---:|---:|
| **`HG002` PE 1M — pulsar `v0.26.0` (default)** | `0:29.19` | **`8.32 GiB`** | **`0.860`** / `0.309` / `0.454` | **`0.769`** / **`0.891`** | `215` TP (`0.270` F1) | — |
| **`HG002` PE 1M — pulsar `v0.26.0` (`--call-preset sensitive`)** | `0:29` | `8.32 GiB` | `0.617` / **`0.549`** / `0.581` (`5,282` TP) | — | `416` TP (`+93.5%`, rec `0.365`) | — |
| **`HG002` PE 1M — `STAR 2.7.11b + bcftools`** | `0:33.83 + 6:50.06` (`idx 18:21`) | `29.90 GiB` | `0.808` / `0.475` / `0.598` | `0.759` / `0.854` | (`0.387` F1) | — |
| **`HG002` PE 1M — `HISAT2 2.2.1 + bcftools`** | `0:22.25 + 6:26.49` (`idx 17:54`) | `4.36 GiB` | `0.728` / `0.690` / `0.709` | — | (`0.411` F1) | — |
| **`HG002` Kinnex 100k — pulsar `v0.26.0` (`65784e3`)** | **`0:24.5`** | **`7.94 GiB`** | **`0.954`** / `0.435` / **`0.597`** (`1,607` TP) | **`0.817`** / **`0.815`** (`98.1%` prec) | `35` FP (`-78.4%`; `DP>=15` F1 **`0.613`**) | **`318` / `0.0000`** |
| **`HG002` Kinnex 100k — `minimap2 + bcftools + whatshap`** | `2:06.88 + 3:18.29 + 0:17.52` | `19.37 GiB` | `0.942` / `0.802` / `0.866` | — / (`0.436` INDEL F1) | (`0.388` F1) | `618` / `0.0016` |
| **`HG002` dRNA 100k — pulsar `v0.26.0` (`65784e3`)** | **`0:15.6`** | **`7.90 GiB`** | **`0.573`** / `0.101` / `0.171` (`102` TP) | `0.272` / `0.345` (`63.2%` prec) | **`14` FP (`-97.6%`; `2` at `DP>=15`)** | **`59` / `0.0000`** |
| **`HG002` dRNA 100k — `minimap2 + bcftools + whatshap`** | `1:27.63 + 2:42.65 + 0:13.95` | `18.36 GiB` | `0.545` / `0.327` / `0.409` | — / (`58.5%` prec) | `1 / 19` (`0.020` F1) | `102` / `0.0000` |
| **Held-out `HG001` dRNA 150k — pulsar `v0.26.0` (`65784e3`)** | **`0:33.5`** | **`7.85 GiB`** | **`0.404`** / `0.080` / `0.134` (`226` TP)* | `0.235` / `0.307` (`50.3%` prec) | **`86` FP (`-97.5%`; `6` at `DP>=15`)** | — |
| **Held-out `HG001` dRNA 150k — `minimap2 + bcftools`** | `1:55.03 + 10:32.84` | `18.36 GiB` | `0.261` / `0.176` / `0.211` (`487` TP) | — | `1 / 26` | — |

*\*Honest trade-off (`docs/known-limits.md`): on strictly held-out `HG001/NA12878` dRNA, `v0.26.0` cuts indel FPs by `97.5%` (`3,389 -> 86`) and lifts SNP TPs (`198 -> 226`) while staying `+14.3 pp` more precise than `minimap2 + bcftools` (`0.404` vs `0.261`), but sits below `v0.25.0`'s `0.667` SNP precision due to lowered phase-component `GQ` and CIGAR-direct fallback on `OntDrna`.*

---

## 3. Scale, Memory Footprint & Cohort Benchmarks (16T Cascadelake, `v0.26.0` vs `v0.25.0` & R `OUTRIDER`)

| Workload (16T unless noted) | `v0.25.0` Wall / CPU | `v0.26.0` Wall / CPU | Peak RSS (`v0.25.0 -> v0.26.0`) | Parity & Determinism |
|---|---:|---:|---:|---|
| **GRCh38 `.pidx` build** | `0:50.64` / `211.7s` | **`0:46.51`** (`-8.2%`) / `213.4s` | `12.01 -> 12.45 GiB` | `.pidx` SHA-256 byte-identical; `16T == 3T` PASS |
| **10M simulated GRCh38 PE + VCF + `--write-bai`** | `2:33` / `1954.3s` (`63d11b9`) | `2:48.46` / **`1781.5s`** (`-9.1%` CPU) | **`11.39 -> 10.67 GiB`** (`max_threads = 21`) | 8/8 outputs byte-identical (`65784e3 == 63d11b9`); `16T == 3T` PASS; `50/50` `.bai` checks PASS |
| **Simulated GRCh38 ONT cDNA (`2.7 GB` FASTQ)** | `8:13`–`8:31` / `6348s` | **`7:21.85`** (`-11..14%`) / **`5420s`** | **`10.35 -> 10.26 GiB`** | Bounded RSS (`-5.19 GiB` table release before phasing) |
| **Simulated PacBio HiFi `--out-bam --write-bai`** | `2:20` (SAM) | **`2:04.65`** (16T) / `6:36.78` (3T) | `1.13 GiB` (16T) / `1.03 GiB` (3T) | `16T == 3T` BAM records, VCF, ASJ byte-identical; `samtools quickcheck`/`idxstats` PASS |
| **100-sample simulated GRCh38 `splice-screen`** | `1:28.69` / `1198.1s` | **`1:11.85`** (`-18.9%`) / **`914.1s`** | `4.64 -> 4.70 GiB` | SHA-256 byte-identical to `v0.25.0` & `3T` |
| **100-sample simulated GRCh38 `splice-screen --gtf`** | — | **`1:22.36`** (16T) / `3:34.12` (3T) | `5.11 GiB` (16T) / `4.85 GiB` (3T) | `16T == 3T` byte-identical (`1,068` gene calls from `2,753` jx calls) |
| **100-sample simulated GRCh38 `outrider`** | `0:08` | **`0:07.95`** (vs R `6:51.26`, **`51.7×`** faster) | **`1.23 GiB`** (vs R `2.38 GiB`) | SHA-256 byte-identical to `v0.25.0`; call sets differ (`1,026` pulsar vs `718` R `OUTRIDER 1.28.1`) |

---

## 4. Simulated Ground-Truth Accuracy ([`pulsar-sim`](https://github.com/berntpopp/pulsar-sim) `v0.2.8`, `65784e3` vs `v0.25.0`)

### 4.1 Stratified `matched_40k` (`40,000` reads/pairs per platform, `seed = 42`)

| Platform | `jx_f1_0bp` (`v0.25.0 -> v0.26.0`) | `snp_f1` | `indel_f1` | `mec_switch_err` | `asj_f1` | `hp_flank_snp_f1` |
|---|---:|---:|---:|---:|---:|---:|
| **`sr`** | `0.8805 ->` **`0.8944`** (`+0.014`) | `0.8163 -> 0.8163` | `0.9333 -> 0.9333` | `0.0204 -> 0.0203` | `0.7024` | `0.7273 -> 0.7273` |
| **`ont-cdna`** | `0.3734 ->` **`0.5342`** (`+0.161`) | `0.5500 -> 0.5500` | `0.4000 -> 0.4000` | `0.0350 ->` **`0.0249`** | **`0.8530`** | `0.2222 -> 0.2222` |
| **`ont-drna`** | `0.7558 ->` **`0.8176`** (`+0.062`) | `0.5405 ->` **`0.5556`** | `0.4000 ->` **`0.6667`** (`+0.267`) | `0.0028 ->` **`0.0025`** | **`0.9231`** | `0.0000 -> 0.0000` |
| **`hifi`** | `0.5652 ->` **`0.6933`** (`+0.128`) | `0.7143 ->` **`0.7727`** (`+0.058`) | `0.8571 -> 0.8000`\* | `0.0071 -> 0.0103`\* | **`0.9779`** | `0.2500 ->` **`0.4444`** (`+0.194`) |

*\*Documented in [`docs/intended-divergences.md`](../intended-divergences.md): on this 40k synthetic suite, HiFi `indel_f1` and `mec_switch_err` shifted modestly while real-data `5.00M` Kinnex INDEL F1 (`0.583`) and switch error (`0.03%`) improved strongly.*

### 4.2 Adversarial Stress Suite (7 Scenarios) & Simulated `SMN1`/`SMN2` Cohort

- **Indels & splice-adjacent deletions (SR):** `mapping_f1 = 0.9988`, `jx_f1 = 1.0`, `indel_f1 = 0.9756`, `0` false `PASS` SNVs near homozygous indels, `6/6` `6–12 bp` insertions, `6/6` `13–15 bp` insertions, `6/6` `6–15 bp` deletions, `4/6` splice-adjacent deletions.
- **Paralog-adjacent fusions (SR):** Fusion calls `2 (P = 0.50) -> 1 (P = 1.0, R = 1.0)`, `mapping_f1 = 0.9959`, `1` false `PASS` SNV on paralog.
- **Long-read `SMN` `MAPQ 0` `NH` & micro-exons:** `313/313` `MAPQ 0` records with `NH >= 2`, `0` false high-`MAPQ`, `6/6` annotated micro-exons.
- **Diverged intronic exon copies (LR):** ONT cDNA false-junction rate `0.53%` (`jx_rec = 0.9669`, `prec = 0.9947`); HiFi false-junction rate `0.30%` (`jx_rec = 0.9663`, `prec = 0.9970`).
- **Annotation-blind ONT phasing:** ONT cDNA `blind_snp_f1 = 0.9091` (`+6.3 pp`, `hp1_bias = 0.0000`, `0` switches); ONT dRNA `blind_snp_f1 = 0.8679` (`hp1_bias = 0.0004`, `0` switches).
- **Cohort leverage & ASE overdispersion:** `7×`-deep complete loss detected (`True`), `2/2` 2-sibling losses (`0` null FPs), ASE power `4/4` under `20%` imbalanced genes (`0/16` null FPs).
- **High-error short reads & pseudogenes:** `mapping_f1 = 0.9621`, `read_jx_rec = 0.9145`, `read_jx_prec = 0.9943`, `novel_jx_rec = 1.0`, `jx_prec = 0.9286`, `3` pseudogene misassignments.
- **Simulated 40-sample `SMN1`/`SMN2` paralog cohort:** Novel `NH = 2` split counts `0/0/1 -> 148/167/127`; **`6/6` cases called at Rank 1–2 with `0/32` control FPs** on the `99.9%`-identity cohort (Exon 7 `I6`/`I7` unmerged) and **`6/6` cases called with `0` control FPs** on the `100%`-identity cohort.

---

## 5. Release CI, Golden Gate, `SG-NEx` & `FRASER 2.6.1` Fixture Notes

- **Workspace CI (`PULSAR_REQUIRE_DATA=1`):** `./scripts/check.sh fmt lint loc selftest doctest docs meta` PASS and **`869` passed, `0` failed, `3` ignored** (29 suites).
- **Golden Gate:** **`63/63` PASS (`1T == 4T`)** (`fixtures/golden/manifest.tsv` `SHA-256` `7aac74967b19ecb705e3e1fd48f6054baeca76e8c83e2a1891da144f5b8547de`; `0` SR keys changed and `12` LR keys refreshed in `65784e3`).
- **`SG-NEx` `K562` `chr22` (16T, native BAM + BAI):** `ont-cdna` `0:01.26` (`170 MiB`, `1,012` mapped, `94` PASS VCF); `ont-drna` `0:00.80` (`155 MiB`, `565` mapped, `66` PASS VCF). All native `.bam` + `.bai` pairs passed `samtools quickcheck`.
- **`FRASER 2.6.1` Bioconductor 12-sample fixture (`data/raw/fraser`, `TIMMDC1`/`MCOLN1`):** Not a head-to-head speed comparison. `FRASER 2.6.1` emits `0` FDR-significant calls (`min padjust = 1.0`; top raw `MCOLN1` `p = 0.00342`, `deltaPsi = -0.54` at `chr19:7592515-7592749 sample3`; `TIMMDC1` top raw `p = 0.0103` at `chr3:119217436-119219541 sample9`). pulsar `splice-screen` refuses `N = 12 < 25` by default (`needs >= 25 samples; add reference samples with --panel`), as designed.

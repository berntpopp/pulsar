# H9 — Whole-Human-Genome (`GRCh38` `3.09 Gbp` + `GENCODE v46` `252K+` Transcripts) & 20-Sample Open RNA-seq Cohort Benchmark (`GIAB HG002` + `SG-NEx` + `Geuvadis`)

- **Gate Verdict:** `PASS`
- **Scale:** `Full`
- **Git SHA:** `unknown`
- **Seed / Determinism:** `Deterministic single-index 20-sample cohort + GIAB HG002 v4.2.1 StrandSeq+Trio truth`
- **Command:** `RUSTFLAGS="-C target-cpu=native" scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h9`

## 1. Whole-Genome `GRCh38` (`24` Primary Chromosomes) + `GENCODE v46` Index

- **Reference:** `26` chromosomes (`3088458224` bp), `254070` GTF transcripts, `611826` virtual splice windows
- **Hash Table:** `430293899` syncmer seeds (`67108864` primary 64B buckets, `11433540` overflow buckets)
- **Build Speed & Memory:** `17795.49 ms` (`173.55 Mbp/s`), Peak RSS `37967.4 MiB`

## 2. `H9A` — NIST GIAB `HG002` (`NA24385`) v4.2.1 Phased Truth Benchmark (`3` ONT dRNA Replicates)

| Metric | Value |
|---|---:|
| ONT `directRNA` Reads (Mapped / Spliced) | `75000` (`54184` / `15591`) |
| Throughput (`Align + Refine + Phase`) | `60988 reads/s` (`49.40 Mbp/s`, `1229.76 ms`) |
| GIAB `HG002` Truth-Matched / High-Conf Called SNPs | `74 / 74` |
| Germline SNP Precision / Recall / `F1` | `100.00%` / `92.50%` / `96.10%` |
| Phased Indels (`TP / Called`, Precision) | `4 / 7` (`57.14%`) |
| `ADAR` `A-to-I` / `APOBEC` `C-to-U` Filtered | `121` / `270` |
| Multi-SNP Phase Sets (`PS`) / Phased Reads | `59` / `2577` |
| GIAB StrandSeq+Trio Switch Errors (`SER`) | `0 / 15` (`0.00%`) |
| `ESPRESSO_C` Snapped / `1.1-Pass` Rescued / `ASJ` | `209` / `20` / `1010` |

## 3. `H9B` — `SG-NEx` & `1000G` Whole-Genome Long-Read Cohort (`1308890` Reads, `7680 reads/s`, `16.32 Mbp/s`)

| Sample | Protocol | Reads (Mapped / Spliced) | Het SNPs (Indels) | `A-to-I` | `PS` (Phased Reads) | Snapped / `1.1-Pass` | `ASJ` (`Cis`) | Time (`ms`) | Throughput |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `A549` | ONT directcDNA | 25000 (24904 / 18240) | 131 (107) | 36 | 20 (799) | 672 / 8 | 600 (81) | 1952.8 | 12802 r/s (19.29 Mbp/s) |
| `H9` | ONT directcDNA | 25000 (24874 / 16397) | 154 (84) | 37 | 26 (958) | 762 / 36 | 377 (62) | 1858.9 | 13449 r/s (19.80 Mbp/s) |
| `Hct116` | ONT directcDNA | 25000 (24746 / 20289) | 85 (43) | 33 | 14 (3704) | 1633 / 6 | 769 (53) | 1879.1 | 13305 r/s (21.19 Mbp/s) |
| `HepG2` | ONT cDNA | 25000 (24788 / 18582) | 142 (41) | 39 | 21 (1338) | 676 / 7 | 561 (102) | 1341.5 | 18636 r/s (15.58 Mbp/s) |
| `K562` | ONT cDNA | 25000 (24825 / 18800) | 156 (90) | 50 | 16 (1259) | 399 / 7 | 721 (127) | 1495.0 | 16723 r/s (17.78 Mbp/s) |
| `MCF7` | ONT cDNA | 25000 (24527 / 18296) | 95 (64) | 33 | 12 (874) | 405 / 2 | 366 (63) | 1081.2 | 23123 r/s (17.40 Mbp/s) |
| `1000G_HG00512_Full` | PacBio HiFi Iso-Seq | 100000 (100000 / 12030) | 16576 (1413) | 1546 | 358 (5589) | 950 / 3 | 4843 (99) | 48578.1 | 2059 r/s (31.65 Mbp/s) |
| `PromethION_Full_dRNA` | ONT PromethION directRNA | 1058890 (902689 / 264129) | 6672 (3592) | 2502 | 1259 (84563) | 5602 / 254 | 20398 (2960) | 112234.8 | 9435 r/s (9.48 Mbp/s) |

## 4. `H9C` — `Geuvadis` 464-Sample `1000 Genomes` + `HG002` Illumina PE Cohort (`N = 494`, `124150967` PE Frags, `201431 frags/s`)

- **Multi-Sample `FRASER 2.0` Beta-Binomial Cohort Outliers (`padj_fdr <= 0.05`, `|dJ| >= 0.15`):** `483` significant aberrant splicing outliers across `423463` unique splice junctions

### Population-Stratified Cohort Summary

| Cohort Stratum | Samples (`N`) | PE Fragments | Mapped | Spliced | Mean `FRASER 2.0` SJs | Mean `Outrigger` `SE` / `MXE` | Total Align (`ms`) | Throughput (`frags/s`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `HG002` (GIAB Reference) | 1 | 250000 | 245740 | 93438 | 41071.0 | 462.0 / 12.0 | 2189.0 | 114209 |
| `MAGE` 2024 NovaSeq `2x150bp` (100% Full-Depth) | 3 | 66900967 | 62632636 | 31709486 | 238150.0 | 62959.7 / 19895.7 | 277916.0 | 240724 |
| `MAGE` 2024 NovaSeq `2x150bp` (26 Global Pops) | 26 | 2600000 | 2467385 | 1211935 | 26943.7 | 223.8 / 6.5 | 23563.8 | 110339 |
| `Geuvadis` European/African `HG00*` | 190 | 23400000 | 23210690 | 8901031 | 23709.7 | 84.8 / 2.2 | 132791.6 | 176216 |
| `Geuvadis` European/Yoruba `NA*` | 274 | 31000000 | 30653725 | 11731064 | 22528.1 | 68.4 / 1.6 | 179884.0 | 172333 |
| **All PE Cohort Total** | 494 | 124150967 | 119210176 | 53646954 | 24562.0 | 465.6 / 122.9 | 616344.4 | 201431 |

### Per-Sample Paired-End Table

| Sample ID | PE Fragments | Mapped | Spliced | `FRASER 2.0` SJs | `Outrigger` `SE` / `MXE` | Align (`ms`) | Throughput (`frags/s`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `HG002_GM24385` | 250000 | 245740 | 93438 | 41071 | 462 / 12 | 2189.0 | 114209 |
| `GEUV_HG00096` | 500000 | 498010 | 179050 | 57500 | 535 / 16 | 2220.3 | 225190 |
| `GEUV_HG00097` | 100000 | 99483 | 37070 | 22016 | 48 / 0 | 583.9 | 171263 |
| `GEUV_HG00099` | 100000 | 99750 | 21713 | 15030 | 30 / 0 | 461.7 | 216583 |
| `GEUV_HG00100` | 100000 | 98846 | 39806 | 22045 | 62 / 2 | 556.2 | 179805 |
| `GEUV_HG00101` | 500000 | 498005 | 172193 | 60418 | 541 / 15 | 2216.3 | 225597 |
| `GEUV_HG00102` | 100000 | 98132 | 34585 | 20599 | 51 / 0 | 563.6 | 177440 |
| `GEUV_HG00103` | 500000 | 497921 | 181061 | 51291 | 553 / 18 | 2261.8 | 221063 |
| `GEUV_HG00104` | 100000 | 94127 | 32178 | 19788 | 47 / 1 | 616.9 | 162109 |
| `GEUV_HG00105` | 500000 | 485445 | 192749 | 53641 | 460 / 15 | 2289.6 | 218382 |
| `GEUV_HG00106` | 100000 | 99372 | 39495 | 21356 | 52 / 2 | 544.5 | 183647 |
| `GEUV_HG00108` | 100000 | 99556 | 36410 | 20486 | 51 / 2 | 532.0 | 187959 |
| `GEUV_HG00109` | 100000 | 99465 | 34363 | 20315 | 58 / 1 | 561.6 | 178057 |
| `GEUV_HG00110` | 500000 | 493778 | 206976 | 57587 | 579 / 23 | 2277.4 | 219550 |
| `GEUV_HG00111` | 100000 | 99501 | 33807 | 18717 | 46 / 0 | 517.9 | 193102 |
| `MAGE_PJL-HG02660` | 100000 | 94561 | 46081 | 27873 | 287 / 13 | 849.8 | 117677 |
| `MAGE_PUR-HG01170` | 100000 | 96107 | 48394 | 22158 | 205 / 2 | 840.8 | 118930 |
| `MAGE_STU-HG04075` | 100000 | 92816 | 43768 | 26612 | 178 / 3 | 1003.9 | 99613 |
| `MAGE_TSI-NA20792` | 100000 | 96526 | 50197 | 31230 | 191 / 4 | 848.3 | 117884 |
| `MAGE_YRI-NA19143` | 100000 | 90279 | 52389 | 24840 | 136 / 2 | 875.3 | 114246 |
| `MAGE_FULL-AFR-NA19143` (100% Uncut) | 21464893 | 19410098 | 11263907 | 210769 | 37830 / 9222 | 89336.6 | 240270 |
| `MAGE_FULL-AMR-HG01251` (100% Uncut) | 24656041 | 23834428 | 11840354 | 269519 | 92066 / 33584 | 100117.6 | 246271 |
| `MAGE_FULL-EUR-NA12874` (100% Uncut) | 20780033 | 19388110 | 8605225 | 234162 | 58983 / 16881 | 88461.7 | 234904 |

_Showing representative samples + all 3 uncut full-depth MAGE samples out of 494; all 494 per-sample records are stored in `results/raw/H9_large_scale_cohorts.json`._

## 5. `PULSAR` vs. `Salmon 2.10.0` (`piscem_rs` + `sshash`) & `CRAM` v3.0 Compression (`slurm-hpc`, `32` Cores)

### 5.1 Throughput & Capabilities Comparison (`Slurm Job 30786185` & `Job 30787438`)

| Benchmark Stage (`32` Cores on `slurm-hpc`) | `Salmon 2.10.0` (`piscem_rs` Rust) | `PULSAR` (`VariantSplicedIndex` + `GeneQuantIndex`) | `PULSAR` Advantage |
| :--- | :--- | :--- | :--- |
| **100% Full-Depth `MAGE` `2x150bp` (`AFR-NA19143`: `21.46M` PE frags / `42.93M` reads)** | `102.77 s` (`208,863 PE frags/s`, `577 MB` `.rad` disk spill) | **`89.34 s` (`240,270 PE frags/s`**, `0 B` disk spill) | **`1.15x` faster** (+ full spliced alignment, `FRASER 2.0`, `Outrigger`, `ASE`) |
| **21-Sample `Geuvadis` + `HG002` Cohort (`10.25M` PE frags / `20.50M` reads)** | `88.43 s` (`115,911 PE frags/s`) | **`56.69 s` (`180,823 PE frags/s`)** | **`1.56x` faster** |
| **Full 494-Sample PE Cohort (`124.15M` PE frags / `248.30M` reads)** | `~1,071 s` (projected at `115.9K/s`) | **`616.34 s` (`201,431 PE frags/s`)** | **`1.74x` faster** |
| **Gene Fragment Count Concordance (`MAGE_YRI-NA19143`, `N = 3,513` genes)** | Reference (`quant.sf`) | **`Pearson r = 0.9791`** (`log1p` counts), **`r = 0.8471`** (`log1p` `TPM`) | Near-exact gene abundance parity alongside base-level alignment |

### 5.2 Alignment & Quantification Output File Sizes (`SAM` vs. Coordinate-Sorted `BAM` vs. Columnar `CRAM` v3.0)

| Dataset | `--out-sam` | `--out-bam` (Coord-Sorted BGZF) | `--out-cram` (Columnar `CRAM` v3.0) | `--out-counts` (Gene `TPM`/`ASE` TSV) | `CRAM` Compression Gain |
| :--- | ---: | ---: | ---: | ---: | :--- |
| **`Geuvadis ERR188383 chrX` (`10K` PE frags)** | `2.98 MB` (`2,981,754 B`) | `506.5 KB` (`506,530 B`, beats `STAR` `511.4 KB`) | **`140.1 KB` (`140,067 B`)** | `3.8 KB` (`48` genes) | **`21.29x` vs `SAM` (`3.62x` vs `BAM`)** |
| **Whole-Genome `MAGE_YRI-NA19143` (`100K` `2x150bp` PE frags)** | `43.78 MiB` (`45,905,813 B`) | `7.66 MiB` (`8,029,894 B`, `5.72x` vs `SAM`) | **`2.56 MiB` (`2,686,173 B`)** | `830.4 KiB` (`9,292` genes) | **`17.09x` vs `SAM` (`2.99x` vs `BAM`)** |

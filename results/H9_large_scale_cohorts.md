# H9 — Whole-Human-Genome (`GRCh38` `3.09 Gbp` + `GENCODE v46` `252K+` Transcripts) & 20-Sample Open RNA-seq Cohort Benchmark (`GIAB HG002` + `SG-NEx` + `Geuvadis`)

- **Gate Verdict:** `PASS`
- **Scale:** `Full`
- **Git SHA:** `b5a7ec7c9385`
- **Seed / Determinism:** `Deterministic single-index 20-sample cohort + GIAB HG002 v4.2.1 StrandSeq+Trio truth`
- **Command:** `RUSTFLAGS="-C target-cpu=native" scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h9`

## 1. Whole-Genome `GRCh38` (`24` Primary Chromosomes) + `GENCODE v46` Index

- **Reference:** `25` chromosomes (`3088286401` bp), `254070` GTF transcripts, `611826` virtual splice windows
- **Hash Table:** `439575285` syncmer seeds (`134217728` primary 64B buckets, `5601020` overflow buckets)
- **Build Speed & Memory:** `21609.09 ms` (`142.92 Mbp/s`), Peak RSS `30767.9 MiB`

## 2. `H9A` — NIST GIAB `HG002` (`NA24385`) v4.2.1 `hap.py` + `whatshap compare` Benchmark (`3` ONT dRNA Replicates)

| Metric | Value |
|---|---:|
| ONT `directRNA` Reads (Mapped / Spliced) | `75000` (`54004` / `14813`) |
| External `hap.py` + `whatshap` Verified (`Gate`) | `true` (`true`) |
| Callable RNA-seq Bases (`DP >= 4` / `DP >= 10`) | `566201` / `140575` |
| Throughput (`Align + Refine + Phase`) | `110816 reads/s` (`89.77 Mbp/s`, `676.80 ms`) |
| GIAB `hap.py` Truth-Matched / Called SNPs | `21 / 25` |
| Germline SNP Precision / Recall / `F1` | `84.00%` / `3.32%` / `6.38%` |
| Phased Indels (`TP / Called`, Precision) | `0 / 0` (`0.00%`) |
| `ADAR` `A-to-I` / `APOBEC` `C-to-U` Filtered | `201` / `405` |
| Multi-SNP Phase Sets (`PS`) / Phased Reads | `5` / `225` |
| `whatshap compare` Switch Errors (`SER`) | `0 / 15` (`0.00%`) |
| `ESPRESSO_C` Snapped / `1.1-Pass` Rescued / `ASJ` | `9` / `51` / `34` |

## 3. `H9B` — `SG-NEx` & `1000G` Whole-Genome Long-Read Cohort (`N = 100`, `3587742` Reads, `48102 reads/s`, `60.77 Mbp/s`)

| Sample | Protocol | Reads (Mapped / Spliced) | Het SNPs (Indels) | `A-to-I` | `PS` (Phased Reads) | Snapped / `1.1-Pass` | `ASJ` (`Cis`) | Time (`ms`) | Throughput |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `A549` | ONT directcDNA | 25000 (24897 / 15361) | 16 (115) | 76 | 4 (114) | 52 / 1 | 26 (0) | 831.8 | 30055 r/s (45.29 Mbp/s) |
| `H9` | ONT directcDNA | 25000 (24877 / 13558) | 14 (95) | 55 | 4 (281) | 40 / 0 | 39 (0) | 796.0 | 31408 r/s (46.24 Mbp/s) |
| `Hct116` | ONT directcDNA | 25000 (24737 / 17502) | 0 (39) | 49 | 0 (0) | 148 / 5 | 0 (0) | 900.7 | 27755 r/s (44.21 Mbp/s) |
| `HepG2` | ONT cDNA | 25000 (24730 / 14838) | 6 (45) | 73 | 3 (192) | 18 / 2 | 24 (0) | 484.0 | 51648 r/s (43.19 Mbp/s) |
| `K562` | ONT cDNA | 25000 (24813 / 17160) | 2 (97) | 87 | 1 (35) | 26 / 2 | 8 (0) | 673.2 | 37135 r/s (39.48 Mbp/s) |
| `MCF7` | ONT cDNA | 25000 (24485 / 15937) | 2 (62) | 65 | 1 (56) | 26 / 2 | 5 (0) | 446.9 | 55938 r/s (42.10 Mbp/s) |
| `1000G_HG00512_Full` | PacBio HiFi Iso-Seq | 100000 (99999 / 11828) | 2823 (1131) | 1413 | 107 (2593) | 326 / 0 | 3860 (0) | 24760.0 | 4039 r/s (62.09 Mbp/s) |
| `PromethION_Full_dRNA` | ONT PromethION directRNA | 1058890 (904025 / 254060) | 411 (3773) | 3596 | 115 (12700) | 196 / 634 | 1333 (3) | 14349.7 | 73792 r/s (74.12 Mbp/s) |
| `A549_ERR6053016` | ONT cDNA | 25000 (14001 / 1955) | 0 (0) | 5 | 0 (0) | 5 / 0 | 0 (0) | 410.4 | 60909 r/s (33.96 Mbp/s) |
| `A549_ERR6053017` | ONT cDNA | 25000 (13742 / 3160) | 4 (2) | 12 | 2 (54) | 0 / 0 | 8 (0) | 487.7 | 51258 r/s (20.44 Mbp/s) |
| `A549_ERR6053018` | ONT cDNA | 25000 (16493 / 5668) | 8 (60) | 51 | 2 (164) | 2 / 0 | 17 (0) | 204.2 | 122433 r/s (45.84 Mbp/s) |
| `A549_ERR6053019` | ONT dcDNA | 25000 (20333 / 13290) | 7 (93) | 165 | 2 (148) | 18 / 1 | 36 (0) | 548.0 | 45619 r/s (56.11 Mbp/s) |
| `A549_ERR6053020` | ONT dcDNA | 25000 (21305 / 14347) | 7 (175) | 180 | 2 (55) | 25 / 1 | 18 (0) | 703.6 | 35532 r/s (49.25 Mbp/s) |
| `A549_ERR6053021` | ONT dcDNA | 25000 (17882 / 6644) | 5 (17) | 77 | 2 (26) | 1 / 0 | 12 (0) | 306.0 | 81692 r/s (63.77 Mbp/s) |
| `A549_ERR6053022` | ONT dcDNA | 25000 (20153 / 12632) | 3 (99) | 163 | 1 (183) | 11 / 0 | 32 (0) | 630.6 | 39644 r/s (46.28 Mbp/s) |
| `HEYA8_ERR12185733` | ONT dcDNA | 25000 (23939 / 11194) | 0 (10) | 30 | 0 (0) | 3 / 3 | 0 (0) | 437.0 | 57206 r/s (59.78 Mbp/s) |
| `HEYA8_ERR12185737` | ONT cDNA | 25000 (23130 / 11830) | 0 (1) | 23 | 0 (0) | 10 / 1 | 0 (0) | 369.3 | 67693 r/s (58.98 Mbp/s) |
| `HEYA8_ERR12185738` | ONT cDNA | 25000 (23415 / 12168) | 0 (3) | 19 | 0 (0) | 5 / 0 | 0 (0) | 382.9 | 65297 r/s (55.96 Mbp/s) |
| `HEYA8_ERR12185739` | ONT cDNA | 25000 (23294 / 12442) | 0 (0) | 28 | 0 (0) | 7 / 0 | 0 (0) | 371.5 | 67299 r/s (57.61 Mbp/s) |
| `K562_ERR6053079` | ONT cDNA | 25000 (16276 / 3178) | 0 (2) | 6 | 0 (0) | 5 / 1 | 0 (0) | 191.9 | 130266 r/s (90.79 Mbp/s) |

_Showing 20 representative samples out of 100; all 100 per-sample records are stored in `results/raw/H9_large_scale_cohorts.json`._

## 4. `H9C` — `Geuvadis` 464-Sample `1000 Genomes` + `HG002` Illumina PE Cohort (`N = 595`, `134250967` PE Frags, `101965 frags/s`)

- **Multi-Sample `Intron-Jaccard Beta-Binomial Screen` Outliers (`padj_fdr <= 0.05`, `|dJ| >= 0.15`):** `6440` significant aberrant splicing outliers across `452373` unique splice junctions

### Population-Stratified Cohort Summary

| Cohort Stratum | Samples (`N`) | PE Fragments | Mapped | Spliced | Mean Jaccard SJs | Mean `Outrigger` `SE` / `MXE` | Total Align (`ms`) | Throughput (`frags/s`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `HG002` (GIAB Reference) | 1 | 250000 | 244178 | 95814 | 41325.0 | 452.0 / 7.0 | 1566.9 | 159547 |
| `MAGE` 2024 NovaSeq `2x150bp` (100% Full-Depth) | 3 | 66900967 | 62538375 | 32939214 | 243842.3 | 50956.7 / 4397.0 | 907141.1 | 73749 |
| `MAGE` 2024 NovaSeq `2x150bp` (26 Global Pops) | 127 | 12700000 | 12011491 | 6145244 | 26757.9 | 219.0 / 3.6 | 182056.3 | 69759 |
| `Geuvadis` European/African `HG00*` | 190 | 23400000 | 23132177 | 9572098 | 23909.4 | 79.3 / 1.6 | 99146.4 | 236015 |
| `Geuvadis` European/Yoruba `NA*` | 274 | 31000000 | 30534198 | 12632550 | 22737.9 | 64.2 / 1.4 | 126721.4 | 244631 |
| **All PE Cohort Total** | 595 | 134250967 | 128460419 | 61384920 | 25116.1 | 359.3 / 24.1 | 1316632.0 | 101965 |

### Per-Sample Paired-End Table

| Sample ID | PE Fragments | Mapped | Spliced | Jaccard SJs | `Outrigger` `SE` / `MXE` | Align (`ms`) | Throughput (`frags/s`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `GEUV_HG00096` | 500000 | 497152 | 193984 | 57840 | 492 / 10 | 1710.3 | 292340 |
| `GEUV_HG00097` | 100000 | 99260 | 40110 | 22297 | 46 / 1 | 1531.1 | 65311 |
| `GEUV_HG00099` | 100000 | 99691 | 23176 | 15179 | 29 / 1 | 1503.2 | 66523 |
| `GEUV_HG00100` | 100000 | 98692 | 42793 | 22218 | 54 / 2 | 1349.7 | 74089 |
| `GEUV_HG00101` | 500000 | 496836 | 185172 | 60776 | 508 / 11 | 2237.2 | 223498 |
| `GEUV_HG00102` | 100000 | 97970 | 37285 | 20750 | 49 / 0 | 1261.5 | 79268 |
| `GEUV_HG00103` | 500000 | 496086 | 196058 | 51445 | 495 / 9 | 1512.3 | 330622 |
| `GEUV_HG00104` | 100000 | 93939 | 34823 | 20001 | 44 / 1 | 980.7 | 101971 |
| `GEUV_HG00105` | 500000 | 484384 | 207043 | 53884 | 435 / 6 | 965.8 | 517717 |
| `GEUV_HG00106` | 100000 | 99186 | 42530 | 21489 | 47 / 1 | 1015.2 | 98507 |
| `GEUV_HG00108` | 100000 | 99284 | 39246 | 20700 | 42 / 1 | 1136.9 | 87960 |
| `GEUV_HG00109` | 100000 | 98917 | 37205 | 20575 | 55 / 2 | 967.6 | 103344 |
| `GEUV_HG00110` | 500000 | 492433 | 223371 | 57987 | 542 / 10 | 1020.2 | 490079 |
| `GEUV_HG00111` | 100000 | 99159 | 36706 | 18960 | 43 / 0 | 964.6 | 103668 |
| `GEUV_HG00112` | 100000 | 98933 | 42648 | 22104 | 54 / 1 | 1036.9 | 96441 |
| `MAGE_YRI-NA18877_SRR19762198` | 100000 | 95809 | 53294 | 27600 | 294 / 1 | 1226.9 | 81509 |
| `MAGE_YRI-NA19129_SRR19762184` | 100000 | 96287 | 48740 | 26876 | 253 / 0 | 1230.1 | 81293 |
| `MAGE_YRI-NA19143_SRR19762180` | 100000 | 95406 | 45611 | 29983 | 231 / 3 | 1490.5 | 67094 |
| `MAGE_YRI-NA19143_SRR19762181` | 100000 | 90245 | 54209 | 25138 | 139 / 2 | 1224.4 | 81670 |
| `MAGE_YRI-NA19238_SRR19762179` | 100000 | 94518 | 55521 | 29825 | 262 / 3 | 1229.4 | 81341 |

_Showing 20 representative samples out of 595; all 595 per-sample records are stored in `results/raw/H9_large_scale_cohorts.json`._

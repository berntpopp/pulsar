# H9 — Whole-Human-Genome (`GRCh38` `3.09 Gbp` + `GENCODE v46` `252K+` Transcripts) & 20-Sample Open RNA-seq Cohort Benchmark (`GIAB HG002` + `SG-NEx` + `Geuvadis`)

- **Gate Verdict:** `CHECK`
- **Scale:** `Full`
- **Git SHA:** `764cb8d`
- **Seed / Determinism:** `Deterministic single-index 20-sample cohort + GIAB HG002 v4.2.1 StrandSeq+Trio truth`
- **Command:** `RUSTFLAGS="-C target-cpu=native" scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h9`

## 1. Whole-Genome `GRCh38` (`24` Primary Chromosomes) + `GENCODE v46` Index

- **Reference:** `26` chromosomes (`3088458224` bp), `254070` GTF transcripts, `611826` virtual splice windows
- **Hash Table:** `438630022` syncmer seeds (`134217728` primary 64B buckets, `12626999` overflow buckets)
- **Build Speed & Memory:** `15901.16 ms` (`194.23 Mbp/s`), Peak RSS `52152.1 MiB`

## 2. `H9A` — NIST GIAB `HG002` (`NA24385`) v4.2.1 `hap.py` + `whatshap compare` Benchmark (`3` ONT dRNA Replicates)

| Metric | Value |
|---|---:|
| ONT `directRNA` Reads (Mapped / Spliced) | `75000` (`51063` / `15306`) |
| External `hap.py` + `whatshap` Verified (`Gate`) | `true` (`true`) |
| Callable RNA-seq Bases (`DP >= 4` / `DP >= 10`) | `698619` / `132218` |
| Throughput (`Align + Refine + Phase`) | `81583 reads/s` (`66.09 Mbp/s`, `919.31 ms`) |
| GIAB `hap.py` Truth-Matched / Called SNPs | `22 / 25` |
| Germline SNP Precision / Recall / `F1` | `88.00%` / `91.67%` / `89.80%` |
| Phased Indels (`TP / Called`, Precision) | `0 / 0` (`0.00%`) |
| `ADAR` `A-to-I` / `APOBEC` `C-to-U` Filtered | `127` / `304` |
| Multi-SNP Phase Sets (`PS`) / Phased Reads | `10` / `508` |
| `whatshap compare` Switch Errors (`SER`) | `0 / 13` (`0.00%`) |
| `ESPRESSO_C` Snapped / `1.1-Pass` Rescued / `ASJ` | `11` / `21` / `60` |

## 3. `H9B` — `SG-NEx` & `1000G` Whole-Genome Long-Read Cohort (`N = 100`, `3587742` Reads, `31935 reads/s`, `40.35 Mbp/s`)

| Sample | Protocol | Reads (Mapped / Spliced) | Het SNPs (Indels) | `A-to-I` | `PS` (Phased Reads) | Snapped / `1.1-Pass` | `ASJ` (`Cis`) | Time (`ms`) | Throughput |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `A549` | ONT directcDNA | 25000 (24831 / 18984) | 17 (93) | 49 | 5 (184) | 208 / 3 | 53 (0) | 2264.2 | 11041 r/s (16.64 Mbp/s) |
| `H9` | ONT directcDNA | 25000 (24804 / 17277) | 29 (90) | 42 | 8 (389) | 180 / 13 | 83 (0) | 3335.9 | 7494 r/s (11.03 Mbp/s) |
| `Hct116` | ONT directcDNA | 25000 (24586 / 20317) | 7 (36) | 37 | 1 (1146) | 268 / 4 | 157 (1) | 2643.5 | 9457 r/s (15.06 Mbp/s) |
| `HepG2` | ONT cDNA | 25000 (24614 / 19296) | 9 (28) | 29 | 4 (170) | 147 / 5 | 26 (0) | 1826.3 | 13689 r/s (11.45 Mbp/s) |
| `K562` | ONT cDNA | 25000 (24712 / 19287) | 12 (83) | 65 | 5 (84) | 76 / 2 | 38 (0) | 2310.2 | 10821 r/s (11.51 Mbp/s) |
| `MCF7` | ONT cDNA | 25000 (24186 / 18685) | 5 (53) | 55 | 2 (101) | 94 / 2 | 19 (0) | 1538.6 | 16249 r/s (12.23 Mbp/s) |
| `1000G_HG00512_Full` | PacBio HiFi Iso-Seq | 100000 (100000 / 11615) | 9208 (879) | 1300 | 191 (4299) | 670 / 1 | 8896 (0) | 29176.6 | 3427 r/s (52.69 Mbp/s) |
| `PromethION_Full_dRNA` | ONT PromethION directRNA | 1058890 (873335 / 262510) | 911 (3528) | 2406 | 289 (43298) | 1328 / 298 | 3698 (0) | 21470.1 | 49319 r/s (49.54 Mbp/s) |
| `A549_ERR6053016` | ONT cDNA | 25000 (10837 / 1801) | 0 (2) | 0 | 0 (0) | 6 / 0 | 0 (0) | 277.5 | 90091 r/s (50.24 Mbp/s) |
| `A549_ERR6053017` | ONT cDNA | 25000 (11780 / 4207) | 0 (0) | 5 | 0 (0) | 19 / 2 | 0 (0) | 307.2 | 81379 r/s (32.45 Mbp/s) |
| `A549_ERR6053018` | ONT cDNA | 25000 (15741 / 6601) | 9 (45) | 26 | 2 (139) | 5 / 0 | 24 (0) | 572.1 | 43696 r/s (16.36 Mbp/s) |
| `A549_ERR6053019` | ONT dcDNA | 25000 (19673 / 13352) | 12 (73) | 110 | 3 (119) | 13 / 0 | 49 (0) | 801.5 | 31190 r/s (38.36 Mbp/s) |
| `A549_ERR6053020` | ONT dcDNA | 25000 (20897 / 14566) | 21 (140) | 145 | 7 (133) | 18 / 1 | 64 (0) | 907.9 | 27535 r/s (38.16 Mbp/s) |
| `A549_ERR6053021` | ONT dcDNA | 25000 (16475 / 7533) | 2 (16) | 47 | 1 (10) | 2 / 2 | 8 (0) | 348.4 | 71763 r/s (56.02 Mbp/s) |
| `A549_ERR6053022` | ONT dcDNA | 25000 (19679 / 12830) | 13 (71) | 104 | 4 (196) | 11 / 0 | 60 (0) | 743.8 | 33610 r/s (39.24 Mbp/s) |
| `HEYA8_ERR12185733` | ONT dcDNA | 25000 (23198 / 13789) | 0 (9) | 11 | 0 (0) | 79 / 2 | 0 (0) | 741.4 | 33718 r/s (35.23 Mbp/s) |
| `HEYA8_ERR12185737` | ONT cDNA | 25000 (21952 / 12627) | 2 (0) | 10 | 1 (9) | 43 / 0 | 4 (0) | 611.3 | 40897 r/s (35.64 Mbp/s) |
| `HEYA8_ERR12185738` | ONT cDNA | 25000 (22364 / 13269) | 0 (1) | 6 | 0 (0) | 34 / 0 | 0 (0) | 644.7 | 38777 r/s (33.23 Mbp/s) |
| `HEYA8_ERR12185739` | ONT cDNA | 25000 (22198 / 13282) | 0 (0) | 13 | 0 (0) | 41 / 0 | 0 (0) | 567.8 | 44032 r/s (37.69 Mbp/s) |
| `K562_ERR6053079` | ONT cDNA | 25000 (13162 / 2673) | 0 (1) | 0 | 0 (0) | 6 / 0 | 0 (0) | 189.9 | 131624 r/s (91.74 Mbp/s) |

_Showing 20 representative samples out of 100; all 100 per-sample records are stored in `results/raw/H9_large_scale_cohorts.json`._

## 4. `H9C` — `Geuvadis` 464-Sample `1000 Genomes` + `HG002` Illumina PE Cohort (`N = 594`, `134150967` PE Frags, `190867 frags/s`)

- **Multi-Sample `Intron-Jaccard Beta-Binomial Screen` Outliers (`padj_fdr <= 0.05`, `|dJ| >= 0.15`):** `6030` significant aberrant splicing outliers across `420142` unique splice junctions

### Population-Stratified Cohort Summary

| Cohort Stratum | Samples (`N`) | PE Fragments | Mapped | Spliced | Mean Jaccard SJs | Mean `Outrigger` `SE` / `MXE` | Total Align (`ms`) | Throughput (`frags/s`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `HG002` (GIAB Reference) | 1 | 250000 | 245418 | 94284 | 40817.0 | 458.0 / 12.0 | 1163.5 | 214872 |
| `MAGE` 2024 NovaSeq `2x150bp` (100% Full-Depth) | 3 | 66900967 | 62607481 | 32307420 | 231587.7 | 60809.0 / 18263.0 | 452229.3 | 147936 |
| `MAGE` 2024 NovaSeq `2x150bp` (26 Global Pops) | 126 | 12600000 | 11993683 | 5960261 | 26297.1 | 219.0 / 6.7 | 97593.2 | 129107 |
| `Geuvadis` European/African `HG00*` | 190 | 23400000 | 23121503 | 9149140 | 23701.3 | 82.0 / 2.1 | 66158.4 | 353697 |
| `Geuvadis` European/Yoruba `NA*` | 274 | 31000000 | 30534143 | 12070711 | 22538.0 | 65.9 / 1.6 | 85705.1 | 361706 |
| **All PE Cohort Total** | 594 | 134150967 | 128502228 | 59581816 | 24794.1 | 411.0 / 95.1 | 702849.4 | 190867 |

### Per-Sample Paired-End Table

| Sample ID | PE Fragments | Mapped | Spliced | Jaccard SJs | `Outrigger` `SE` / `MXE` | Align (`ms`) | Throughput (`frags/s`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `HG002_GM24385` | 250000 | 245418 | 94284 | 40817 | 458 / 12 | 1163.5 | 214872 |
| `GEUV_HG00096` | 500000 | 496186 | 184777 | 57373 | 530 / 14 | 1315.1 | 380202 |
| `GEUV_HG00097` | 100000 | 99114 | 38265 | 22088 | 51 / 0 | 1093.0 | 91492 |
| `GEUV_HG00099` | 100000 | 99494 | 22221 | 15002 | 29 / 0 | 1057.3 | 94580 |
| `GEUV_HG00100` | 100000 | 98470 | 40967 | 22039 | 54 / 2 | 1057.3 | 94577 |
| `GEUV_HG00101` | 500000 | 495800 | 176518 | 60247 | 532 / 17 | 1099.3 | 454838 |
| `GEUV_HG00102` | 100000 | 97744 | 35684 | 20576 | 50 / 0 | 811.3 | 123263 |
| `GEUV_HG00103` | 500000 | 496204 | 186949 | 51052 | 528 / 16 | 994.5 | 502783 |
| `GEUV_HG00104` | 100000 | 93763 | 32925 | 19805 | 46 / 1 | 962.2 | 103925 |
| `GEUV_HG00105` | 500000 | 483556 | 198027 | 53444 | 455 / 14 | 1067.8 | 468249 |
| `GEUV_HG00106` | 100000 | 99066 | 40736 | 21336 | 49 / 2 | 505.2 | 197956 |
| `GEUV_HG00108` | 100000 | 99137 | 37357 | 20527 | 47 / 2 | 500.8 | 199697 |
| `GEUV_HG00109` | 100000 | 99090 | 35437 | 20372 | 55 / 1 | 361.9 | 276290 |
| `GEUV_HG00110` | 500000 | 491840 | 213674 | 57534 | 571 / 22 | 1127.6 | 443436 |
| `GEUV_HG00111` | 100000 | 99166 | 34956 | 18774 | 43 / 0 | 494.4 | 202248 |
| `MAGE_TSI-NA20815` | 100000 | 96593 | 50074 | 29548 | 282 / 14 | 857.7 | 116586 |
| `MAGE_YRI-NA18877` | 100000 | 96201 | 52251 | 27134 | 282 / 7 | 432.3 | 231341 |
| `MAGE_YRI-NA19129` | 100000 | 96497 | 47809 | 26432 | 249 / 2 | 530.7 | 188439 |
| `MAGE_YRI-NA19143` | 100000 | 95821 | 44817 | 29507 | 244 / 7 | 859.7 | 116318 |
| `MAGE_YRI-NA19238` | 100000 | 94977 | 54439 | 29339 | 271 / 15 | 530.9 | 188363 |

_Showing 20 representative samples out of 594; all 594 per-sample records are stored in `results/raw/H9_large_scale_cohorts.json`._


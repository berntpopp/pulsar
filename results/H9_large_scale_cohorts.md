# H9 — Whole-Human-Genome (`GRCh38` `3.09 Gbp` + `GENCODE v46` `254K+` Transcripts) & 700-Sample Open RNA-seq Cohort Benchmark (`GIAB HG002` + `SG-NEx` + `1000G` + `Geuvadis` + `MAGE`)

- **Gate Verdict:** `PASS`
- **Scale:** `Full`
- **Git SHA:** `0bb948eb555b`
- **Seed / Determinism:** `Deterministic single-index 700-sample cohort (3 HG002 dRNA + 100 Long-Read + 595 Short-Read) + GIAB HG002 v4.2.1 StrandSeq+Trio truth`
- **Command:** `RUSTFLAGS="-C target-cpu=native" scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h9`

## 1. Whole-Genome `GRCh38` (`24` Primary Chromosomes) + `GENCODE v46` Index

- **Reference:** `25` chromosomes (`3088286401` bp), `254070` GTF transcripts, `611826` virtual splice windows
- **Hash Table:** `443014398` syncmer seeds (`134217728` primary 64B buckets, `6047205` overflow buckets)
- **Build Speed & Memory:** `16493.74 ms` (`187.24 Mbp/s`), Peak RSS `54866.6 MiB`

## 2. `H9A` — NIST GIAB `HG002` (`NA24385`) v4.2.1 `hap.py` + `whatshap compare` Benchmark (`3` ONT dRNA Replicates)

| Metric | Value |
|---|---:|
| ONT `directRNA` Reads (Mapped / Spliced) | `75000` (`54005` / `14864`) |
| External `hap.py` + `whatshap` Verified (`Gate`) | `true` (`true`) |
| Callable RNA-seq Bases (`DP >= 4` / `DP >= 10`) | `569622` / `141374` |
| Throughput (`Align + Refine + Phase`) | `121362 reads/s` (`98.31 Mbp/s`, `617.98 ms`) |
| GIAB `hap.py` Truth-Matched / Called SNPs | `20 / 24` |
| Germline SNP Precision / Recall / `F1` | `83.33%` / `3.11%` / `6.00%` |
| Phased Indels (`TP / Called`, Precision) | `1 / 247` (`0.40%`) |
| `ADAR` `A-to-I` / `APOBEC` `C-to-U` Filtered | `218` / `428` |
| Multi-SNP Phase Sets (`PS`) / Phased Reads | `4` / `112` |
| `whatshap compare` Switch Errors (`SER`) | `0 / 13` (`0.00%`) |
| `ESPRESSO_C` Snapped / `1.1-Pass` Rescued / `ASJ` | `11` / `53` / `20` |

## 3. `H9B` — `SG-NEx` & `1000G` Whole-Genome Long-Read Cohort (`N = 100`, `3587742` Reads, `54380 reads/s`, `68.70 Mbp/s`)

| Sample | Protocol | Reads (Mapped / Spliced) | Het SNPs (Indels) | `A-to-I` | `PS` (Phased Reads) | Snapped / `1.1-Pass` | `ASJ` (`Cis`) | Time (`ms`) | Throughput |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `A549` | ONT directcDNA | 25000 (24897 / 15380) | 19 (217) | 109 | 5 (264) | 52 / 1 | 45 (2) | 840.9 | 29730 r/s (44.80 Mbp/s) |
| `H9` | ONT directcDNA | 25000 (24877 / 13574) | 18 (190) | 93 | 4 (219) | 44 / 1 | 25 (0) | 803.3 | 31123 r/s (45.82 Mbp/s) |
| `Hct116` | ONT directcDNA | 25000 (24737 / 17519) | 10 (87) | 93 | 3 (2055) | 163 / 5 | 237 (0) | 937.9 | 26656 r/s (42.46 Mbp/s) |
| `HepG2` | ONT cDNA | 25000 (24733 / 14895) | 8 (54) | 72 | 3 (195) | 17 / 2 | 25 (0) | 413.5 | 60453 r/s (50.55 Mbp/s) |
| `K562` | ONT cDNA | 25000 (24814 / 17212) | 3 (111) | 95 | 1 (37) | 21 / 2 | 11 (0) | 565.0 | 44251 r/s (47.05 Mbp/s) |
| `MCF7` | ONT cDNA | 25000 (24486 / 15983) | 3 (81) | 64 | 1 (55) | 19 / 2 | 5 (0) | 366.2 | 68267 r/s (51.38 Mbp/s) |
| `1000G_HG00512_Full` | PacBio HiFi Iso-Seq | 100000 (99999 / 10019) | 3244 (1259) | 2088 | 116 (2708) | 327 / 0 | 3674 (3) | 17993.5 | 5558 r/s (85.44 Mbp/s) |
| `PromethION_Full_dRNA` | ONT PromethION directRNA | 1058890 (904030 / 254343) | 489 (4016) | 3894 | 119 (11541) | 193 / 641 | 1109 (0) | 15683.8 | 67515 r/s (67.82 Mbp/s) |
| `A549_ERR6053016` | ONT cDNA | 25000 (14007 / 1993) | 0 (0) | 6 | 0 (0) | 4 / 0 | 0 (0) | 311.8 | 80186 r/s (44.71 Mbp/s) |
| `A549_ERR6053017` | ONT cDNA | 25000 (13742 / 3209) | 2 (3) | 19 | 1 (38) | 0 / 0 | 3 (0) | 178.1 | 140357 r/s (55.96 Mbp/s) |
| `A549_ERR6053018` | ONT cDNA | 25000 (16494 / 5688) | 8 (83) | 51 | 2 (82) | 4 / 0 | 14 (0) | 195.6 | 127816 r/s (47.86 Mbp/s) |
| `A549_ERR6053019` | ONT dcDNA | 25000 (20336 / 13323) | 10 (203) | 269 | 2 (102) | 16 / 1 | 18 (0) | 606.5 | 41219 r/s (50.69 Mbp/s) |
| `A549_ERR6053020` | ONT dcDNA | 25000 (21306 / 14378) | 14 (356) | 305 | 5 (182) | 24 / 1 | 48 (0) | 705.3 | 35448 r/s (49.13 Mbp/s) |
| `A549_ERR6053021` | ONT dcDNA | 25000 (17884 / 6688) | 8 (32) | 129 | 3 (57) | 1 / 0 | 23 (0) | 391.4 | 63871 r/s (49.86 Mbp/s) |
| `A549_ERR6053022` | ONT dcDNA | 25000 (20152 / 12651) | 12 (202) | 240 | 3 (105) | 11 / 0 | 20 (0) | 562.9 | 44413 r/s (51.85 Mbp/s) |
| `HEYA8_ERR12185733` | ONT dcDNA | 25000 (23941 / 11296) | 2 (18) | 55 | 0 (0) | 2 / 3 | 0 (0) | 404.9 | 61740 r/s (64.52 Mbp/s) |
| `HEYA8_ERR12185737` | ONT cDNA | 25000 (23132 / 12011) | 0 (0) | 24 | 0 (0) | 11 / 1 | 0 (0) | 326.6 | 76556 r/s (66.71 Mbp/s) |
| `HEYA8_ERR12185738` | ONT cDNA | 25000 (23417 / 12329) | 0 (3) | 23 | 0 (0) | 4 / 0 | 0 (0) | 328.1 | 76206 r/s (65.31 Mbp/s) |
| `HEYA8_ERR12185739` | ONT cDNA | 25000 (23300 / 12595) | 0 (1) | 28 | 0 (0) | 4 / 0 | 0 (0) | 318.2 | 78570 r/s (67.25 Mbp/s) |
| `K562_ERR6053079` | ONT cDNA | 25000 (16278 / 3252) | 0 (3) | 9 | 0 (0) | 8 / 1 | 0 (0) | 191.1 | 130813 r/s (91.18 Mbp/s) |

_Showing 20 representative samples out of 100; all 100 per-sample records are stored in `results/raw/H9_large_scale_cohorts.json`._

## 4. `H9C` — `Geuvadis` 464-Sample `1000 Genomes` + `HG002` Illumina PE Cohort (`N = 595`, `134250967` PE Frags, `306368 frags/s`)

- **Multi-Sample `Intron-Jaccard Beta-Binomial Screen` Outliers (`padj_fdr <= 0.05`, `|dJ| >= 0.15`):** `6834` significant aberrant splicing outliers across `453380` unique splice junctions

### Population-Stratified Cohort Summary

| Cohort Stratum | Samples (`N`) | PE Fragments | Mapped | Spliced | Mean Jaccard SJs | Mean `Outrigger` `SE` / `MXE` | Total Align (`ms`) | Throughput (`frags/s`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `HG002` (GIAB Reference) | 1 | 250000 | 244243 | 95857 | 41362.0 | 456.0 / 9.0 | 650.8 | 384172 |
| `MAGE` 2024 NovaSeq `2x150bp` (100% Full-Depth) | 3 | 66900967 | 62577229 | 32972119 | 244136.0 | 51097.3 / 4459.7 | 282280.4 | 237002 |
| `MAGE` 2024 NovaSeq `2x150bp` (26 Global Pops) | 127 | 12700000 | 12019091 | 6151519 | 26791.5 | 220.2 / 3.6 | 64170.3 | 197911 |
| `Geuvadis` European/African `HG00*` | 190 | 23400000 | 23146727 | 9591798 | 23965.2 | 81.0 / 1.6 | 39917.7 | 586206 |
| `Geuvadis` European/Yoruba `NA*` | 274 | 31000000 | 30552238 | 12659604 | 22791.6 | 65.8 / 1.3 | 51182.4 | 605677 |
| **All PE Cohort Total** | 595 | 134250967 | 128539528 | 61470897 | 25167.3 | 361.6 / 24.4 | 438201.5 | 306368 |

### Per-Sample Paired-End Table

| Sample ID | PE Fragments | Mapped | Spliced | Jaccard SJs | `Outrigger` `SE` / `MXE` | Align (`ms`) | Throughput (`frags/s`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `GEUV_HG00096` | 500000 | 497376 | 194392 | 57943 | 499 / 10 | 882.5 | 566582 |
| `GEUV_HG00097` | 100000 | 99313 | 40171 | 22340 | 46 / 0 | 742.4 | 134693 |
| `GEUV_HG00099` | 100000 | 99724 | 23215 | 15214 | 31 / 0 | 774.9 | 129054 |
| `GEUV_HG00100` | 100000 | 98759 | 42866 | 22255 | 56 / 3 | 607.1 | 164706 |
| `GEUV_HG00101` | 500000 | 497034 | 185506 | 60887 | 513 / 13 | 713.6 | 700717 |
| `GEUV_HG00102` | 100000 | 98036 | 37371 | 20811 | 51 / 0 | 513.5 | 194756 |
| `GEUV_HG00103` | 500000 | 496443 | 196430 | 51560 | 505 / 9 | 673.6 | 742313 |
| `GEUV_HG00104` | 100000 | 93989 | 34923 | 20055 | 45 / 1 | 469.3 | 213085 |
| `GEUV_HG00105` | 500000 | 484736 | 207464 | 53976 | 442 / 6 | 352.8 | 1417154 |
| `GEUV_HG00106` | 100000 | 99255 | 42596 | 21558 | 51 / 1 | 450.0 | 222208 |
| `GEUV_HG00108` | 100000 | 99341 | 39338 | 20761 | 46 / 1 | 282.3 | 354266 |
| `GEUV_HG00109` | 100000 | 98978 | 37313 | 20628 | 56 / 2 | 425.6 | 234986 |
| `GEUV_HG00110` | 500000 | 492861 | 224010 | 58091 | 547 / 10 | 516.4 | 968289 |
| `GEUV_HG00111` | 100000 | 99202 | 36841 | 19013 | 45 / 0 | 444.3 | 225065 |
| `GEUV_HG00112` | 100000 | 99004 | 42749 | 22148 | 54 / 1 | 246.2 | 406190 |
| `MAGE_YRI-NA18877_SRR19762198` | 100000 | 95866 | 53343 | 27630 | 296 / 1 | 361.6 | 276544 |
| `MAGE_YRI-NA19129_SRR19762184` | 100000 | 96330 | 48764 | 26896 | 253 / 0 | 576.4 | 173497 |
| `MAGE_YRI-NA19143_SRR19762180` | 100000 | 95473 | 45660 | 30033 | 237 / 4 | 357.3 | 279883 |
| `MAGE_YRI-NA19143_SRR19762181` | 100000 | 90309 | 54266 | 25167 | 138 / 2 | 350.8 | 285031 |
| `MAGE_YRI-NA19238_SRR19762179` | 100000 | 94574 | 55571 | 29862 | 262 / 3 | 362.4 | 275933 |

_Showing 20 representative samples out of 595; all 595 per-sample records are stored in `results/raw/H9_large_scale_cohorts.json`._

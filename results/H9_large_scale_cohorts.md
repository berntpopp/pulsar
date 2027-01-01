# H9 — Whole-Human-Genome (`GRCh38` `3.09 Gbp` + `GENCODE v46` `254K+` Transcripts) & 700-Sample Open RNA-seq Cohort Benchmark (`GIAB HG002` + `SG-NEx` + `1000G` + `Geuvadis` + `MAGE`)

> **Correction (2027-01-01):** one of the three pooled "HG002" ONT direct RNA files on this page (GM24385) holds HG004 reads, so the accuracy scores mix mother and son. See [`giab_ont_labels.md`](giab_ont_labels.md); the numbers below are unchanged.

> **Status:** `historical v0.12.0 (f34e0e08808f)` — see [`SUMMARY.md`](SUMMARY.md) and [`docs/benchmarks/current-release.md`](../docs/benchmarks/current-release.md) for the current release.

- **Gate Verdict:** `PASS` at this SHA only; the `H9A` SNP gate fails in the latest recorded runs, `v0.19.1` and `v0.20` (`32` TP / `10` FP = `0.762` against `>= 0.80`, [`H9A_issue346.md`](H9A_issue346.md)). Note of 2026-12-22, numbers below unchanged: thresholds were tuned on this sample, `hap.py` ran with `--engine xcmp` ([`v0.19.1_integration.md`](v0.19.1_integration.md)), and the short-read cohort had `724` samples, not `595`
- **Scale:** `Full`
- **Git SHA:** `f34e0e08808f`
- **Seed / Determinism:** `Deterministic single-index 700-sample cohort (3 HG002 dRNA + 100 Long-Read + 595 Short-Read) + GIAB HG002 v4.2.1 StrandSeq+Trio truth`
- **Command:** `RUSTFLAGS="-C target-cpu=native" scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h9`

## 1. Whole-Genome `GRCh38` (`24` Primary Chromosomes) + `GENCODE v46` Index

- **Reference:** `25` chromosomes (`3088286401` bp), `254070` GTF transcripts, `611826` virtual splice windows
- **Hash Table:** `443014398` syncmer seeds (`268435456` primary 64B buckets, `4452745` overflow buckets)
- **Build Speed & Memory:** `22237.49 ms` (`138.88 Mbp/s`), Peak RSS `38230.2 MiB`

## 2. `H9A` — NIST GIAB `HG002` (`NA24385`) v4.2.1 `hap.py` + `whatshap compare` Benchmark (`3` ONT dRNA Replicates)

| Metric | Value |
|---|---:|
| ONT `directRNA` Reads (Mapped / Spliced) | `75000` (`54004` / `14866`) |
| External `hap.py` + `whatshap` Verified (`Gate`) | `true` (`true`) |
| Callable RNA-seq Bases (`DP >= 4` / `DP >= 10`) | `569867` / `141472` |
| Throughput (`Align + Refine + Phase`) | `89383 reads/s` (`72.41 Mbp/s`, `839.09 ms`) |
| GIAB `hap.py` Truth-Matched / Called SNPs | `20 / 24` |
| Germline SNP Precision / Recall / `F1` | `83.33%` / `3.11%` / `5.99%` |
| Phased Indels (`TP / Called`, Precision) | `1 / 248` (`0.40%`) |
| `ADAR` `A-to-I` / `APOBEC` `C-to-U` Filtered | `219` / `428` |
| Multi-SNP Phase Sets (`PS`) / Phased Reads | `4` / `112` |
| `whatshap compare` Switch Errors (`SER`) | `0 / 13` (`0.00%`) |
| `ESPRESSO_C` Snapped / `1.1-Pass` Rescued / `ASJ` | `4` / `53` / `20` |

## 3. `H9B` — `SG-NEx` & `1000G` Whole-Genome Long-Read Cohort (`N = 100`, `3587742` Reads, `42627 reads/s`, `53.85 Mbp/s`)

| Sample | Protocol | Reads (Mapped / Spliced) | Het SNPs (Indels) | `A-to-I` | `PS` (Phased Reads) | Snapped / `1.1-Pass` | `ASJ` (`Cis`) | Time (`ms`) | Throughput |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `A549` | ONT directcDNA | 25000 (24897 / 15385) | 19 (216) | 110 | 5 (264) | 41 / 1 | 47 (2) | 915.5 | 27308 r/s (41.15 Mbp/s) |
| `H9` | ONT directcDNA | 25000 (24877 / 13584) | 18 (190) | 93 | 4 (219) | 27 / 1 | 25 (0) | 817.4 | 30586 r/s (45.03 Mbp/s) |
| `Hct116` | ONT directcDNA | 25000 (24737 / 17521) | 5 (87) | 89 | 1 (38) | 165 / 5 | 0 (0) | 1331.9 | 18770 r/s (29.90 Mbp/s) |
| `HepG2` | ONT cDNA | 25000 (24733 / 14896) | 8 (54) | 73 | 3 (195) | 10 / 2 | 25 (0) | 513.7 | 48666 r/s (40.70 Mbp/s) |
| `K562` | ONT cDNA | 25000 (24814 / 17213) | 3 (110) | 94 | 1 (37) | 13 / 2 | 11 (0) | 769.6 | 32485 r/s (34.54 Mbp/s) |
| `MCF7` | ONT cDNA | 25000 (24486 / 15983) | 3 (82) | 64 | 1 (55) | 11 / 2 | 5 (0) | 478.7 | 52221 r/s (39.30 Mbp/s) |
| `1000G_HG00512_Full` | PacBio HiFi Iso-Seq | 100000 (99999 / 10021) | 3121 (1256) | 2274 | 121 (2999) | 327 / 0 | 4201 (1) | 24570.8 | 4070 r/s (62.57 Mbp/s) |
| `PromethION_Full_dRNA` | ONT PromethION directRNA | 1058890 (904028 / 254381) | 490 (3989) | 3929 | 118 (6193) | 178 / 641 | 1109 (2) | 21443.6 | 49380 r/s (49.60 Mbp/s) |
| `A549_ERR6053016` | ONT cDNA | 25000 (14007 / 2002) | 0 (0) | 6 | 0 (0) | 4 / 0 | 0 (0) | 304.3 | 82147 r/s (45.81 Mbp/s) |
| `A549_ERR6053017` | ONT cDNA | 25000 (13742 / 3212) | 2 (3) | 19 | 1 (38) | 0 / 0 | 3 (0) | 202.9 | 123242 r/s (49.14 Mbp/s) |
| `A549_ERR6053018` | ONT cDNA | 25000 (16494 / 5690) | 8 (83) | 50 | 2 (82) | 0 / 0 | 15 (0) | 229.3 | 109006 r/s (40.81 Mbp/s) |
| `A549_ERR6053019` | ONT dcDNA | 25000 (20336 / 13325) | 10 (201) | 270 | 2 (102) | 6 / 1 | 18 (0) | 650.6 | 38428 r/s (47.26 Mbp/s) |
| `A549_ERR6053020` | ONT dcDNA | 25000 (21306 / 14381) | 14 (348) | 306 | 5 (182) | 11 / 1 | 49 (0) | 802.2 | 31165 r/s (43.19 Mbp/s) |
| `A549_ERR6053021` | ONT dcDNA | 25000 (17884 / 6690) | 8 (32) | 130 | 3 (57) | 0 / 0 | 23 (0) | 309.8 | 80686 r/s (62.98 Mbp/s) |
| `A549_ERR6053022` | ONT dcDNA | 25000 (20152 / 12651) | 13 (203) | 240 | 3 (105) | 5 / 0 | 20 (0) | 634.6 | 39392 r/s (45.99 Mbp/s) |
| `HEYA8_ERR12185733` | ONT dcDNA | 25000 (23941 / 11299) | 2 (18) | 55 | 0 (0) | 1 / 3 | 0 (0) | 448.7 | 55715 r/s (58.22 Mbp/s) |
| `HEYA8_ERR12185737` | ONT cDNA | 25000 (23132 / 12012) | 0 (0) | 24 | 0 (0) | 8 / 1 | 0 (0) | 369.1 | 67737 r/s (59.02 Mbp/s) |
| `HEYA8_ERR12185738` | ONT cDNA | 25000 (23417 / 12330) | 0 (3) | 23 | 0 (0) | 3 / 0 | 0 (0) | 375.1 | 66644 r/s (57.12 Mbp/s) |
| `HEYA8_ERR12185739` | ONT cDNA | 25000 (23300 / 12598) | 0 (1) | 28 | 0 (0) | 4 / 0 | 0 (0) | 372.2 | 67172 r/s (57.50 Mbp/s) |
| `K562_ERR6053079` | ONT cDNA | 25000 (16278 / 3257) | 0 (3) | 9 | 0 (0) | 8 / 1 | 0 (0) | 177.8 | 140579 r/s (97.98 Mbp/s) |

_Showing 20 representative samples out of 100; all 100 per-sample records are stored in `results/raw/H9_large_scale_cohorts.json`._

## 4. `H9C` — `Geuvadis` 464-Sample `1000 Genomes` + `HG002` Illumina PE Cohort (`N = 724`, `4120768980` PE Frags, `88989 frags/s`)

- **Multi-Sample `Intron-Jaccard Beta-Binomial Screen` Outliers (`padj_fdr <= 0.05`, `|dJ| >= 0.15`):** `1897` significant aberrant splicing outliers across `2074275` unique splice junctions

### Population-Stratified Cohort Summary

| Cohort Stratum | Samples (`N`) | PE Fragments | Mapped | Spliced | Mean Jaccard SJs | Mean `Outrigger` `SE` / `MXE` | Total Align (`ms`) | Throughput (`frags/s`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `HG002` (GIAB Reference) | 1 | 250000 | 244243 | 95863 | 41362.0 | 456.0 / 9.0 | 2282.1 | 109546 |
| `MAGE` 2024 NovaSeq `2x150bp` (100% Full-Depth) | 6 | 133801934 | 125145856 | 65246634 | 237715.0 | 55882.8 / 11330.0 | 1481053.1 | 90342 |
| `MAGE` 2024 NovaSeq `2x150bp` (26 Global Pops) | 253 | 3932317046 | 3754315846 | 1871694665 | 148402.8 | 47944.5 / 18467.8 | 44594533.8 | 88179 |
| `Geuvadis` European/African `HG00*` | 190 | 23400000 | 23133736 | 9574263 | 23912.1 | 79.5 / 1.6 | 101695.6 | 230098 |
| `Geuvadis` European/Yoruba `NA*` | 274 | 31000000 | 30534198 | 12632550 | 22737.9 | 64.2 / 1.4 | 126721.4 | 244631 |
| **All PE Cohort Total** | 724 | 4120768980 | 3933373879 | 1959243975 | 68766.6 | 17263.0 / 6548.4 | 46306286.1 | 88989 |

### Per-Sample Paired-End Table

| Sample ID | PE Fragments | Mapped | Spliced | Jaccard SJs | `Outrigger` `SE` / `MXE` | Align (`ms`) | Throughput (`frags/s`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `GEUV_HG00096` | 500000 | 497376 | 194389 | 57945 | 500 / 12 | 3114.1 | 160562 |
| `GEUV_HG00097` | 100000 | 99260 | 40110 | 22297 | 46 / 1 | 1531.1 | 65311 |
| `GEUV_HG00099` | 100000 | 99691 | 23176 | 15179 | 29 / 1 | 1503.2 | 66523 |
| `GEUV_HG00100` | 100000 | 98692 | 42793 | 22218 | 54 / 2 | 1349.7 | 74089 |
| `GEUV_HG00101` | 500000 | 497034 | 185507 | 60885 | 513 / 13 | 2023.4 | 247108 |
| `GEUV_HG00102` | 100000 | 97970 | 37285 | 20750 | 49 / 0 | 1261.5 | 79268 |
| `GEUV_HG00103` | 500000 | 496443 | 196424 | 51564 | 505 / 8 | 1626.6 | 307397 |
| `GEUV_HG00104` | 100000 | 93939 | 34823 | 20001 | 44 / 1 | 980.7 | 101971 |
| `GEUV_HG00105` | 500000 | 484736 | 207458 | 53974 | 441 / 6 | 1574.1 | 317643 |
| `GEUV_HG00106` | 100000 | 99186 | 42530 | 21489 | 47 / 1 | 1015.2 | 98507 |
| `GEUV_HG00108` | 100000 | 99284 | 39246 | 20700 | 42 / 1 | 1136.9 | 87960 |
| `GEUV_HG00109` | 100000 | 98917 | 37205 | 20575 | 55 / 2 | 967.6 | 103344 |
| `GEUV_HG00110` | 500000 | 492861 | 224015 | 58091 | 547 / 10 | 1657.0 | 301757 |
| `GEUV_HG00111` | 100000 | 99159 | 36706 | 18960 | 43 / 0 | 964.6 | 103668 |
| `GEUV_HG00112` | 100000 | 98933 | 42648 | 22104 | 54 / 1 | 1036.9 | 96441 |
| `MAGE_YRI-NA19143` | 24073138 | 23113694 | 10864497 | 273122 | 99285 / 36856 | 232798.7 | 103408 |
| `MAGE_YRI-NA19143_SRR19762180` | 100000 | 95406 | 45611 | 29983 | 231 / 3 | 1490.5 | 67094 |
| `MAGE_YRI-NA19143_SRR19762181` | 100000 | 90245 | 54209 | 25138 | 139 / 2 | 1224.4 | 81670 |
| `MAGE_YRI-NA19238` | 35038371 | 33461576 | 19357231 | 286806 | 104395 / 40734 | 403748.8 | 86783 |
| `MAGE_YRI-NA19238_SRR19762179` | 100000 | 94518 | 55521 | 29825 | 262 / 3 | 1229.4 | 81341 |

_Showing 20 representative samples out of 724; all 724 per-sample records are stored in `results/raw/H9_large_scale_cohorts.json`._

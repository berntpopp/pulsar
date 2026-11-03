# H9 — Whole-Human-Genome (`GRCh38` `3.09 Gbp` + `GENCODE v46` `252K+` Transcripts) & 20-Sample Open RNA-seq Cohort Benchmark (`GIAB HG002` + `SG-NEx` + `Geuvadis`)

- **Gate Verdict:** `PASS`
- **Scale:** `Full`
- **Git SHA:** `6df142b`
- **Seed / Determinism:** `Deterministic single-index 20-sample cohort + GIAB HG002 v4.2.1 StrandSeq+Trio truth`
- **Command:** `RUSTFLAGS="-C target-cpu=native" scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h9`

## 1. Whole-Genome `GRCh38` (`24` Primary Chromosomes) + `GENCODE v46` Index

- **Reference:** `26` chromosomes (`3088458224` bp), `254070` GTF transcripts, `611826` virtual splice windows
- **Hash Table:** `438630022` syncmer seeds (`134217728` primary 64B buckets, `12626999` overflow buckets)
- **Build Speed & Memory:** `21175.47 ms` (`145.85 Mbp/s`), Peak RSS `35128.8 MiB`

## 2. `H9A` — NIST GIAB `HG002` (`NA24385`) v4.2.1 `hap.py` + `whatshap compare` Benchmark (`3` ONT dRNA Replicates)

| Metric | Value |
|---|---:|
| ONT `directRNA` Reads (Mapped / Spliced) | `75000` (`51063` / `15306`) |
| External `hap.py` + `whatshap` Verified (`Gate`) | `true` (`true`) |
| Callable RNA-seq Bases (`DP >= 4` / `DP >= 10`) | `698619` / `132218` |
| Throughput (`Align + Refine + Phase`) | `18957 reads/s` (`15.36 Mbp/s`, `3956.24 ms`) |
| GIAB `hap.py` Truth-Matched / Called SNPs | `22 / 25` |
| Germline SNP Precision / Recall / `F1` | `88.00%` / `91.67%` / `89.80%` |
| Phased Indels (`TP / Called`, Precision) | `0 / 0` (`0.00%`) |
| `ADAR` `A-to-I` / `APOBEC` `C-to-U` Filtered | `127` / `304` |
| Multi-SNP Phase Sets (`PS`) / Phased Reads | `10` / `508` |
| `whatshap compare` Switch Errors (`SER`) | `0 / 13` (`0.00%`) |
| `ESPRESSO_C` Snapped / `1.1-Pass` Rescued / `ASJ` | `11` / `21` / `60` |

## 3. `H9B` — `SG-NEx` & `1000G` Whole-Genome Long-Read Cohort (`N = 100`, `3587742` Reads, `11689 reads/s`, `14.77 Mbp/s`)

| Sample | Protocol | Reads (Mapped / Spliced) | Het SNPs (Indels) | `A-to-I` | `PS` (Phased Reads) | Snapped / `1.1-Pass` | `ASJ` (`Cis`) | Time (`ms`) | Throughput |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `A549` | ONT directcDNA | 25000 (24831 / 18984) | 17 (93) | 49 | 5 (184) | 208 / 3 | 53 (0) | 5238.9 | 4772 r/s (7.19 Mbp/s) |
| `H9` | ONT directcDNA | 25000 (24804 / 17277) | 29 (90) | 42 | 8 (389) | 180 / 13 | 83 (0) | 4570.1 | 5470 r/s (8.05 Mbp/s) |
| `Hct116` | ONT directcDNA | 25000 (24586 / 20317) | 7 (36) | 37 | 1 (1146) | 268 / 4 | 157 (1) | 4223.6 | 5919 r/s (9.43 Mbp/s) |
| `HepG2` | ONT cDNA | 25000 (24614 / 19296) | 9 (28) | 29 | 4 (170) | 147 / 5 | 26 (0) | 4677.7 | 5344 r/s (4.47 Mbp/s) |
| `K562` | ONT cDNA | 25000 (24712 / 19287) | 12 (83) | 65 | 5 (84) | 76 / 2 | 38 (0) | 4972.4 | 5028 r/s (5.35 Mbp/s) |
| `MCF7` | ONT cDNA | 25000 (24186 / 18685) | 5 (53) | 55 | 2 (101) | 94 / 2 | 19 (0) | 3636.6 | 6874 r/s (5.17 Mbp/s) |
| `1000G_HG00512_Full` | PacBio HiFi Iso-Seq | 100000 (100000 / 11615) | 9208 (879) | 1300 | 191 (4299) | 670 / 1 | 8896 (0) | 56523.0 | 1769 r/s (27.20 Mbp/s) |
| `PromethION_Full_dRNA` | ONT PromethION directRNA | 1058890 (873335 / 262510) | 911 (3528) | 2406 | 289 (43298) | 1328 / 298 | 3698 (0) | 67055.9 | 15791 r/s (15.86 Mbp/s) |
| `A549_ERR6053016` | ONT cDNA | 25000 (10837 / 1801) | 0 (2) | 0 | 0 (0) | 6 / 0 | 0 (0) | 709.1 | 35256 r/s (19.66 Mbp/s) |
| `A549_ERR6053017` | ONT cDNA | 25000 (11780 / 4207) | 0 (0) | 5 | 0 (0) | 19 / 2 | 0 (0) | 1000.7 | 24983 r/s (9.96 Mbp/s) |
| `A549_ERR6053018` | ONT cDNA | 25000 (15741 / 6601) | 9 (45) | 26 | 2 (139) | 5 / 0 | 24 (0) | 1754.2 | 14252 r/s (5.34 Mbp/s) |
| `A549_ERR6053019` | ONT dcDNA | 25000 (19673 / 13352) | 12 (73) | 110 | 3 (119) | 13 / 0 | 49 (0) | 2371.0 | 10544 r/s (12.97 Mbp/s) |
| `A549_ERR6053020` | ONT dcDNA | 25000 (20897 / 14566) | 21 (140) | 145 | 7 (133) | 18 / 1 | 64 (0) | 2542.8 | 9832 r/s (13.63 Mbp/s) |
| `A549_ERR6053021` | ONT dcDNA | 25000 (16475 / 7533) | 2 (16) | 47 | 1 (10) | 2 / 2 | 8 (0) | 1302.6 | 19192 r/s (14.98 Mbp/s) |
| `A549_ERR6053022` | ONT dcDNA | 25000 (19679 / 12830) | 13 (71) | 104 | 4 (196) | 11 / 0 | 60 (0) | 2211.5 | 11305 r/s (13.20 Mbp/s) |
| `HEYA8_ERR12185733` | ONT dcDNA | 25000 (23198 / 13789) | 0 (9) | 11 | 0 (0) | 79 / 2 | 0 (0) | 2561.7 | 9759 r/s (10.20 Mbp/s) |
| `HEYA8_ERR12185737` | ONT cDNA | 25000 (21952 / 12627) | 2 (0) | 10 | 1 (9) | 43 / 0 | 4 (0) | 2056.8 | 12155 r/s (10.59 Mbp/s) |
| `HEYA8_ERR12185738` | ONT cDNA | 25000 (22364 / 13269) | 0 (1) | 6 | 0 (0) | 34 / 0 | 0 (0) | 2038.8 | 12262 r/s (10.51 Mbp/s) |
| `HEYA8_ERR12185739` | ONT cDNA | 25000 (22198 / 13282) | 0 (0) | 13 | 0 (0) | 41 / 0 | 0 (0) | 2038.6 | 12263 r/s (10.50 Mbp/s) |
| `K562_ERR6053079` | ONT cDNA | 25000 (13162 / 2673) | 0 (1) | 0 | 0 (0) | 6 / 0 | 0 (0) | 790.2 | 31638 r/s (22.05 Mbp/s) |

_Showing 20 representative samples out of 100; all 100 per-sample records are stored in `results/raw/H9_large_scale_cohorts.json`._

## 4. `H9C` — `Geuvadis` 464-Sample `1000 Genomes` + `HG002` Illumina PE Cohort (`N = 594`, `13315058127` PE Frags, `355200 frags/s`)

- **Multi-Sample `Intron-Jaccard Beta-Binomial Screen` Outliers (`padj_fdr <= 0.05`, `|dJ| >= 0.15`):** `7425` significant aberrant splicing outliers across `1904037` unique splice junctions

### Population-Stratified Cohort Summary

| Cohort Stratum | Samples (`N`) | PE Fragments | Mapped | Spliced | Mean Jaccard SJs | Mean `Outrigger` `SE` / `MXE` | Total Align (`ms`) | Throughput (`frags/s`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `HG002` (GIAB Reference) | 1 | 250000 | 245418 | 94284 | 40817.0 | 458.0 / 12.0 | 38238.6 | 6538 |
| `MAGE` 2024 NovaSeq `2x150bp` (100% Full-Depth) | 3 | 66900967 | 62607481 | 32307420 | 231587.7 | 60809.0 / 18263.0 | 573912.1 | 116570 |
| `MAGE` 2024 NovaSeq `2x150bp` (26 Global Pops) | 126 | 12600000 | 11993683 | 5960261 | 26297.1 | 219.0 / 6.7 | 805423.3 | 15644 |
| `Geuvadis` European/African `HG00*` | 190 | 5629947357 | 5558415905 | 2182909314 | 195100.0 | 30940.5 / 5781.3 | 15527632.9 | 362576 |
| `Geuvadis` European/Yoruba `NA*` | 274 | 7605359803 | 7490524609 | 2944705073 | 187301.5 | 27448.6 / 4865.6 | 20540857.8 | 370255 |
| **All PE Cohort Total** | 594 | 13315058127 | 13123787096 | 5165976352 | 155620.6 | 22912.6 / 4187.3 | 37486064.7 | 355200 |

### Per-Sample Paired-End Table

| Sample ID | PE Fragments | Mapped | Spliced | Jaccard SJs | `Outrigger` `SE` / `MXE` | Align (`ms`) | Throughput (`frags/s`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `GEUV_HG00096` | 27256165 | 26998707 | 9973811 | 191606 | 27592 / 4516 | 105567.4 | 258187 |
| `GEUV_HG00097` | 43941108 | 43458588 | 16531623 | 221515 | 42835 / 8921 | 100648.2 | 436581 |
| `GEUV_HG00099` | 39687917 | 39448058 | 8801987 | 180821 | 24293 / 20314 | 85916.4 | 461936 |
| `GEUV_HG00100` | 22341838 | 21977735 | 9086935 | 184132 | 25764 / 4220 | 64486.4 | 346458 |
| `GEUV_HG00101` | 23258231 | 23030261 | 8148335 | 188870 | 27559 / 4342 | 85752.2 | 271226 |
| `GEUV_HG00102` | 21122639 | 20631745 | 7528356 | 169545 | 22003 / 3225 | 67868.9 | 311227 |
| `GEUV_HG00103` | 25685970 | 25424913 | 9372504 | 183023 | 25694 / 4391 | 81721.9 | 314309 |
| `GEUV_HG00104` | 26894803 | 25022928 | 8734393 | 188307 | 28286 / 4623 | 82568.9 | 325726 |
| `GEUV_HG00105` | 45492225 | 43843557 | 17818741 | 204029 | 36455 / 7909 | 89034.2 | 510952 |
| `GEUV_HG00106` | 27795111 | 27517603 | 11076831 | 192419 | 28482 / 4902 | 45304.9 | 613512 |
| `GEUV_HG00108` | 40548322 | 40093346 | 14944052 | 210823 | 39227 / 8404 | 101037.3 | 401320 |
| `GEUV_HG00109` | 20213429 | 19984998 | 7081854 | 175444 | 20935 / 2811 | 96703.9 | 209024 |
| `GEUV_HG00110` | 38636518 | 37970487 | 16365087 | 206598 | 38453 / 8311 | 81836.0 | 472121 |
| `GEUV_HG00111` | 22223989 | 22032396 | 7734693 | 172012 | 21144 / 3135 | 61512.5 | 361292 |
| `GEUV_HG00112` | 25841778 | 25550179 | 10529961 | 196465 | 31207 / 5569 | 79123.4 | 326601 |
| `MAGE_TSI-NA20815` | 100000 | 96593 | 50074 | 29548 | 282 / 14 | 1845.9 | 54173 |
| `MAGE_YRI-NA18877` | 100000 | 96201 | 52251 | 27134 | 282 / 7 | 1891.7 | 52861 |
| `MAGE_YRI-NA19129` | 100000 | 96497 | 47809 | 26432 | 249 / 2 | 1951.3 | 51247 |
| `MAGE_YRI-NA19143` | 100000 | 95821 | 44817 | 29507 | 244 / 7 | 1958.5 | 51059 |
| `MAGE_YRI-NA19238` | 100000 | 94977 | 54439 | 29339 | 271 / 15 | 1817.2 | 55029 |

_Showing 20 representative samples out of 594; all 594 per-sample records are stored in `results/raw/H9_large_scale_cohorts.json`._

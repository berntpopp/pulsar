# H9 — Whole-Human-Genome (`GRCh38` `3.09 Gbp` + `GENCODE v46` `252K+` Transcripts) & 20-Sample Open RNA-seq Cohort Benchmark (`GIAB HG002` + `SG-NEx` + `Geuvadis`)

- **Gate Verdict:** `PASS`
- **Scale:** `Full`
- **Git SHA:** `21ca14e`
- **Seed / Determinism:** `Deterministic single-index 20-sample cohort + GIAB HG002 v4.2.1 StrandSeq+Trio truth`
- **Command:** `RUSTFLAGS="-C target-cpu=native" scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h9`

## 1. Whole-Genome `GRCh38` (`24` Primary Chromosomes) + `GENCODE v46` Index

- **Reference:** `25` chromosomes (`3088286401` bp), `254070` GTF transcripts, `611826` virtual splice windows
- **Hash Table:** `439575285` syncmer seeds (`134217728` primary 64B buckets, `5601020` overflow buckets)
- **Build Speed & Memory:** `19927.45 ms` (`154.98 Mbp/s`), Peak RSS `37411.5 MiB`

## 2. `H9A` — NIST GIAB `HG002` (`NA24385`) v4.2.1 `hap.py` + `whatshap compare` Benchmark (`3` ONT dRNA Replicates)

| Metric | Value |
|---|---:|
| ONT `directRNA` Reads (Mapped / Spliced) | `75000` (`54096` / `16038`) |
| External `hap.py` + `whatshap` Verified (`Gate`) | `true` (`true`) |
| Callable RNA-seq Bases (`DP >= 4` / `DP >= 10`) | `539195` / `131519` |
| Throughput (`Align + Refine + Phase`) | `100415 reads/s` (`81.34 Mbp/s`, `746.90 ms`) |
| GIAB `hap.py` Truth-Matched / Called SNPs | `22 / 26` |
| Germline SNP Precision / Recall / `F1` | `84.62%` / `95.65%` / `89.80%` |
| Phased Indels (`TP / Called`, Precision) | `0 / 0` (`0.00%`) |
| `ADAR` `A-to-I` / `APOBEC` `C-to-U` Filtered | `136` / `282` |
| Multi-SNP Phase Sets (`PS`) / Phased Reads | `5` / `219` |
| `whatshap compare` Switch Errors (`SER`) | `0 / 16` (`0.00%`) |
| `ESPRESSO_C` Snapped / `1.1-Pass` Rescued / `ASJ` | `32` / `19` / `34` |

## 3. `H9B` — `SG-NEx` & `1000G` Whole-Genome Long-Read Cohort (`N = 100`, `3587742` Reads, `32558 reads/s`, `41.13 Mbp/s`)

| Sample | Protocol | Reads (Mapped / Spliced) | Het SNPs (Indels) | `A-to-I` | `PS` (Phased Reads) | Snapped / `1.1-Pass` | `ASJ` (`Cis`) | Time (`ms`) | Throughput |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `A549` | ONT directcDNA | 25000 (24913 / 18886) | 16 (110) | 53 | 4 (110) | 231 / 4 | 27 (0) | 2046.0 | 12219 r/s (18.41 Mbp/s) |
| `H9` | ONT directcDNA | 25000 (24889 / 17198) | 10 (85) | 52 | 3 (152) | 195 / 19 | 24 (0) | 2960.8 | 8444 r/s (12.43 Mbp/s) |
| `Hct116` | ONT directcDNA | 25000 (24746 / 20767) | 0 (35) | 36 | 0 (0) | 269 / 8 | 0 (0) | 2118.9 | 11799 r/s (18.79 Mbp/s) |
| `HepG2` | ONT cDNA | 25000 (24782 / 19287) | 6 (37) | 35 | 3 (176) | 214 / 7 | 22 (0) | 1183.6 | 21122 r/s (17.66 Mbp/s) |
| `K562` | ONT cDNA | 25000 (24833 / 19283) | 0 (81) | 70 | 0 (0) | 106 / 2 | 0 (0) | 1274.2 | 19620 r/s (20.86 Mbp/s) |
| `MCF7` | ONT cDNA | 25000 (24540 / 18996) | 3 (61) | 53 | 1 (95) | 125 / 1 | 13 (0) | 924.5 | 27041 r/s (20.35 Mbp/s) |
| `1000G_HG00512_Full` | PacBio HiFi Iso-Seq | 100000 (99999 / 12116) | 5576 (864) | 1573 | 143 (3851) | 764 / 3 | 8967 (3) | 36539.0 | 2737 r/s (42.07 Mbp/s) |
| `PromethION_Full_dRNA` | ONT PromethION directRNA | 1058890 (905227 / 270919) | 305 (3579) | 2693 | 82 (10830) | 2030 / 219 | 1074 (0) | 22223.9 | 47647 r/s (47.86 Mbp/s) |
| `A549_ERR6053016` | ONT cDNA | 25000 (14136 / 3005) | 0 (2) | 1 | 0 (0) | 24 / 5 | 0 (0) | 322.6 | 77496 r/s (43.21 Mbp/s) |
| `A549_ERR6053017` | ONT cDNA | 25000 (14148 / 4987) | 0 (1) | 7 | 0 (0) | 36 / 1 | 0 (0) | 317.7 | 78681 r/s (31.37 Mbp/s) |
| `A549_ERR6053018` | ONT cDNA | 25000 (16807 / 7302) | 6 (59) | 34 | 1 (133) | 28 / 0 | 13 (0) | 348.0 | 71829 r/s (26.89 Mbp/s) |
| `A549_ERR6053019` | ONT dcDNA | 25000 (20450 / 13791) | 9 (82) | 125 | 3 (135) | 36 / 1 | 45 (0) | 580.6 | 43058 r/s (52.96 Mbp/s) |
| `A549_ERR6053020` | ONT dcDNA | 25000 (21435 / 14898) | 4 (151) | 149 | 1 (42) | 26 / 1 | 10 (0) | 730.6 | 34219 r/s (47.43 Mbp/s) |
| `A549_ERR6053021` | ONT dcDNA | 25000 (18315 / 8332) | 2 (17) | 58 | 1 (14) | 22 / 1 | 6 (0) | 326.8 | 76498 r/s (59.71 Mbp/s) |
| `A549_ERR6053022` | ONT dcDNA | 25000 (20312 / 13228) | 3 (77) | 125 | 1 (148) | 25 / 0 | 26 (0) | 640.8 | 39011 r/s (45.54 Mbp/s) |
| `HEYA8_ERR12185733` | ONT dcDNA | 25000 (23980 / 14917) | 0 (11) | 15 | 0 (0) | 164 / 0 | 0 (0) | 786.7 | 31778 r/s (33.21 Mbp/s) |
| `HEYA8_ERR12185737` | ONT cDNA | 25000 (23224 / 15102) | 0 (0) | 15 | 0 (0) | 125 / 0 | 0 (0) | 403.8 | 61917 r/s (53.95 Mbp/s) |
| `HEYA8_ERR12185738` | ONT cDNA | 25000 (23503 / 15707) | 0 (3) | 8 | 0 (0) | 131 / 1 | 0 (0) | 492.8 | 50734 r/s (43.48 Mbp/s) |
| `HEYA8_ERR12185739` | ONT cDNA | 25000 (23407 / 15832) | 0 (0) | 22 | 0 (0) | 104 / 1 | 0 (0) | 493.4 | 50665 r/s (43.37 Mbp/s) |
| `K562_ERR6053079` | ONT cDNA | 25000 (16421 / 4489) | 0 (1) | 2 | 0 (0) | 23 / 5 | 0 (0) | 177.8 | 140600 r/s (98.00 Mbp/s) |

_Showing 20 representative samples out of 100; all 100 per-sample records are stored in `results/raw/H9_large_scale_cohorts.json`._

## 4. `H9C` — `Geuvadis` 464-Sample `1000 Genomes` + `HG002` Illumina PE Cohort (`N = 595`, `13315158127` PE Frags, `361315 frags/s`)

- **Multi-Sample `Intron-Jaccard Beta-Binomial Screen` Outliers (`padj_fdr <= 0.05`, `|dJ| >= 0.15`):** `8107` significant aberrant splicing outliers across `1917173` unique splice junctions

### Population-Stratified Cohort Summary

| Cohort Stratum | Samples (`N`) | PE Fragments | Mapped | Spliced | Mean Jaccard SJs | Mean `Outrigger` `SE` / `MXE` | Total Align (`ms`) | Throughput (`frags/s`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `HG002` (GIAB Reference) | 1 | 250000 | 245418 | 94284 | 40817.0 | 458.0 / 12.0 | 38238.6 | 6538 |
| `MAGE` 2024 NovaSeq `2x150bp` (100% Full-Depth) | 3 | 66900967 | 62473794 | 32387229 | 244120.0 | 71320.0 / 24450.3 | 559606.1 | 119550 |
| `MAGE` 2024 NovaSeq `2x150bp` (26 Global Pops) | 127 | 12700000 | 11998351 | 6031542 | 26582.3 | 240.0 / 7.7 | 185648.8 | 68409 |
| `Geuvadis` European/African `HG00*` | 190 | 5629947357 | 5558415905 | 2182909314 | 195100.0 | 30940.5 / 5781.3 | 15527632.9 | 362576 |
| `Geuvadis` European/Yoruba `NA*` | 274 | 7605359803 | 7490524609 | 2944705073 | 187301.5 | 27448.6 / 4865.6 | 20540857.8 | 370255 |
| **All PE Cohort Total** | 595 | 13315158127 | 13123658077 | 5166127442 | 155527.3 | 22931.9 / 4211.7 | 36851984.3 | 361315 |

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
| `MAGE_YRI-NA18877_SRR19762198` | 100000 | 95719 | 52401 | 27465 | 312 / 7 | 1629.7 | 61359 |
| `MAGE_YRI-NA19129_SRR19762184` | 100000 | 96180 | 47936 | 26744 | 277 / 2 | 965.2 | 103601 |
| `MAGE_YRI-NA19143_SRR19762180` | 100000 | 95341 | 44919 | 29829 | 260 / 8 | 1729.7 | 57813 |
| `MAGE_YRI-NA19143_SRR19762181` | 100000 | 90099 | 53194 | 24963 | 154 / 4 | 1042.9 | 95889 |
| `MAGE_YRI-NA19238_SRR19762179` | 100000 | 94418 | 54620 | 29650 | 292 / 16 | 1680.6 | 59504 |

_Showing 20 representative samples out of 595; all 595 per-sample records are stored in `results/raw/H9_large_scale_cohorts.json`._

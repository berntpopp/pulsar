# H9 — Whole-Human-Genome (`GRCh38` `3.09 Gbp` + `GENCODE v46` `254K+` Transcripts) & 700-Sample Open RNA-seq Cohort Benchmark (`GIAB HG002` + `SG-NEx` + `1000G` + `Geuvadis` + `MAGE`)

- **Gate Verdict:** `UNVERIFIED — dirty working tree`
- **Scale:** `Full`
- **Git SHA:** `651809b4f753`
- **Cluster Node:** `slurm-hpc` (`hpc-node`, Intel Xeon Gold 6252N Cascade Lake, `--exclusive`, `32` threads)
- **Seed / Determinism:** `Deterministic single-index 700-sample cohort (3 HG002 dRNA + 100 Long-Read + 595 Short-Read) + GIAB HG002 v4.2.1 StrandSeq+Trio truth`
- **Command:** `RUSTFLAGS="-C target-cpu=native" scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h9`

## 1. Whole-Genome `GRCh38` (`25` Primary Chromosomes) + `GENCODE v46` Index

- **Reference:** `25` chromosomes (`3088286401` bp), `254070` GTF transcripts, `611826` virtual splice windows
- **Hash Table:** `443014398` syncmer seeds (`134217728` primary 64B buckets, `6047205` overflow buckets)
- **Build Speed & Memory:** `15449.77 ms` (`199.89 Mbp/s`), Peak RSS `29598.8 MiB`

## 2. `H9A` — NIST GIAB `HG002` (`NA24385`) v4.2.1 `hap.py` + `whatshap compare` Benchmark (`3` ONT dRNA Replicates)

| Metric | Value |
|---|---:|
| ONT `directRNA` Reads (Mapped / Spliced) | `75000` (`54005` / `14865`) |
| External `hap.py` + `whatshap` Verified (`Gate`) | `true` (`true`) |
| Callable RNA-seq Bases (`DP >= 4` / `DP >= 10`) | `569622` / `141374` |
| Throughput (`Align + Refine + Phase`) | `75067 reads/s` (`60.81 Mbp/s`, `999.10 ms`) |
| GIAB `hap.py` Truth-Matched / Called SNPs | `20 / 24` |
| Germline SNP Precision / Recall / `F1` | `83.33%` / `3.11%` / `6.00%` |
| Phased Indels (`TP / Called`, Precision) | `0 / 0` (`0.00%`) |
| `ADAR` `A-to-I` / `APOBEC` `C-to-U` Filtered | `218` / `428` |
| Multi-SNP Phase Sets (`PS`) / Phased Reads | `4` / `535` |
| `whatshap compare` Switch Errors (`SER`) | `0 / 13` (`0.00%`) |
| `ESPRESSO_C` Snapped / `1.1-Pass` Rescued / `ASJ` | `11` / `53` / `37` |

## 3. `H9B` — `SG-NEx` & `1000G` Whole-Genome Long-Read Cohort (`N = 100`, `3587742` Reads, `38185 reads/s`, `48.24 Mbp/s`)

| Sample | Protocol | Reads (Mapped / Spliced) | Het SNPs (Indels) | `A-to-I` | `PS` (Phased Reads) | Snapped / `1.1-Pass` | `ASJ` (`Cis`) | Time (`ms`) | Throughput |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `A549` | ONT directcDNA | 25000 (24897 / 15382) | 19 (224) | 109 | 5 (264) | 52 / 1 | 45 (2) | 1241.6 | 20135 r/s (30.34 Mbp/s) |
| `H9` | ONT directcDNA | 25000 (24877 / 13577) | 18 (199) | 93 | 4 (587) | 44 / 1 | 72 (2) | 1210.4 | 20655 r/s (30.41 Mbp/s) |
| `Hct116` | ONT directcDNA | 25000 (24737 / 17521) | 9 (93) | 93 | 3 (2898) | 163 / 5 | 333 (0) | 1620.0 | 15432 r/s (24.58 Mbp/s) |
| `HepG2` | ONT cDNA | 25000 (24733 / 14897) | 8 (58) | 72 | 3 (246) | 17 / 2 | 33 (0) | 580.3 | 43079 r/s (36.02 Mbp/s) |
| `K562` | ONT cDNA | 25000 (24814 / 17216) | 3 (118) | 95 | 1 (80) | 21 / 2 | 19 (0) | 778.9 | 32096 r/s (34.13 Mbp/s) |
| `MCF7` | ONT cDNA | 25000 (24486 / 15985) | 3 (82) | 64 | 1 (100) | 19 / 2 | 12 (0) | 527.7 | 47376 r/s (35.65 Mbp/s) |
| `1000G_HG00512_Full` | PacBio HiFi Iso-Seq | 100000 (99999 / 11832) | 3083 (1419) | 2065 | 145 (2687) | 327 / 0 | 3497 (3) | 23938.7 | 4177 r/s (64.22 Mbp/s) |
| `PromethION_Full_dRNA` | ONT PromethION directRNA | 1058890 (904030 / 254366) | 490 (4510) | 3894 | 119 (21259) | 193 / 642 | 1766 (0) | 25176.7 | 42058 r/s (42.25 Mbp/s) |
| `A549_ERR6053016` | ONT cDNA | 25000 (14007 / 1993) | 0 (1) | 6 | 0 (0) | 4 / 0 | 0 (0) | 309.6 | 80748 r/s (45.03 Mbp/s) |
| `A549_ERR6053017` | ONT cDNA | 25000 (13742 / 3209) | 2 (4) | 19 | 1 (38) | 0 / 0 | 3 (0) | 347.4 | 71953 r/s (28.69 Mbp/s) |
| `A549_ERR6053018` | ONT cDNA | 25000 (16494 / 5688) | 8 (90) | 51 | 2 (188) | 4 / 0 | 17 (0) | 232.7 | 107454 r/s (40.23 Mbp/s) |
| `A549_ERR6053019` | ONT dcDNA | 25000 (20336 / 13323) | 10 (234) | 269 | 2 (588) | 16 / 1 | 87 (0) | 845.4 | 29573 r/s (36.37 Mbp/s) |
| `A549_ERR6053020` | ONT dcDNA | 25000 (21306 / 14379) | 14 (398) | 305 | 5 (351) | 24 / 1 | 59 (0) | 968.5 | 25813 r/s (35.78 Mbp/s) |
| `A549_ERR6053021` | ONT dcDNA | 25000 (17884 / 6688) | 8 (39) | 129 | 3 (96) | 1 / 0 | 23 (0) | 420.4 | 59472 r/s (46.42 Mbp/s) |
| `A549_ERR6053022` | ONT dcDNA | 25000 (20152 / 12652) | 12 (226) | 240 | 3 (206) | 11 / 0 | 20 (0) | 796.7 | 31380 r/s (36.63 Mbp/s) |
| `HEYA8_ERR12185733` | ONT dcDNA | 25000 (23941 / 11296) | 2 (24) | 55 | 0 (98) | 2 / 3 | 7 (0) | 650.2 | 38449 r/s (40.18 Mbp/s) |
| `HEYA8_ERR12185737` | ONT cDNA | 25000 (23132 / 12011) | 0 (2) | 24 | 0 (0) | 11 / 1 | 0 (0) | 487.2 | 51313 r/s (44.71 Mbp/s) |
| `HEYA8_ERR12185738` | ONT cDNA | 25000 (23417 / 12329) | 0 (3) | 23 | 0 (0) | 4 / 0 | 0 (0) | 486.9 | 51349 r/s (44.01 Mbp/s) |
| `HEYA8_ERR12185739` | ONT cDNA | 25000 (23300 / 12595) | 0 (1) | 28 | 0 (0) | 4 / 0 | 0 (0) | 470.5 | 53140 r/s (45.49 Mbp/s) |
| `K562_ERR6053079` | ONT cDNA | 25000 (16278 / 3252) | 0 (4) | 9 | 0 (0) | 8 / 1 | 0 (0) | 284.6 | 87828 r/s (61.22 Mbp/s) |

_Showing 20 representative samples out of 100; all 100 per-sample records are stored in `results/raw/H9_large_scale_cohorts.json`._

## 4. `H9C` — `Geuvadis` 464-Sample `1000 Genomes` + `130` `MAGE` + `HG002` Illumina PE Cohort (`N = 595`, `134250967` PE Frags, `101833 frags/s`)

- **Multi-Sample `Intron-Jaccard Beta-Binomial Screen` Outliers (`padj_fdr <= 0.05`, `|dJ| >= 0.15`):** `6882` significant aberrant splicing outliers across `452770` unique splice junctions

### Population-Stratified Cohort Summary

| Cohort Stratum | Samples (`N`) | PE Fragments | Mapped | Spliced | Mean Jaccard SJs | Mean `Outrigger` `SE` / `MXE` | Total Align (`ms`) | Throughput (`frags/s`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `HG002` (GIAB Reference) | 1 | 250000 | 244231 | 94430 | 41354.0 | 457.0 / 7.0 | 1979.9 | 126268 |
| `MAGE` 2024 NovaSeq `2x150bp` (100% Full-Depth) | 3 | 66900967 | 62538375 | 32939214 | 243842.3 | 50956.7 / 4397.0 | 907141.1 | 73749 |
| `MAGE` 2024 NovaSeq `2x150bp` (26 Global Pops) | 127 | 12700000 | 12011491 | 6145244 | 26757.9 | 219.0 / 3.6 | 182056.3 | 69759 |
| `Geuvadis` European/African `HG00*` | 190 | 23400000 | 23134469 | 9521543 | 23911.0 | 79.2 / 1.6 | 100447.0 | 232959 |
| `Geuvadis` European/Yoruba `NA*` | 274 | 31000000 | 30534198 | 12632550 | 22737.9 | 64.2 / 1.4 | 126721.4 | 244631 |
| **All PE Cohort Total** | 595 | 134250967 | 128462764 | 61332981 | 25116.6 | 359.3 / 24.1 | 1318345.6 | 101833 |

### Per-Sample Paired-End Table

| Sample ID | PE Fragments | Mapped | Spliced | Jaccard SJs | `Outrigger` `SE` / `MXE` | Align (`ms`) | Throughput (`frags/s`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `GEUV_HG00096` | 500000 | 497498 | 183474 | 57924 | 491 / 11 | 1987.3 | 251591 |
| `GEUV_HG00097` | 100000 | 99260 | 40110 | 22297 | 46 / 1 | 1531.1 | 65311 |
| `GEUV_HG00099` | 100000 | 99691 | 23176 | 15179 | 29 / 1 | 1503.2 | 66523 |
| `GEUV_HG00100` | 100000 | 98692 | 42793 | 22218 | 54 / 2 | 1349.7 | 74089 |
| `GEUV_HG00101` | 500000 | 497157 | 175715 | 60863 | 505 / 11 | 2046.9 | 244275 |
| `GEUV_HG00102` | 100000 | 97970 | 37285 | 20750 | 49 / 0 | 1261.5 | 79268 |
| `GEUV_HG00103` | 500000 | 496641 | 186091 | 51508 | 497 / 8 | 1583.9 | 315680 |
| `GEUV_HG00104` | 100000 | 93939 | 34823 | 20001 | 44 / 1 | 980.7 | 101971 |
| `GEUV_HG00105` | 500000 | 484880 | 197140 | 53900 | 427 / 6 | 1497.7 | 333837 |
| `GEUV_HG00106` | 100000 | 99186 | 42530 | 21489 | 47 / 1 | 1015.2 | 98507 |
| `GEUV_HG00108` | 100000 | 99284 | 39246 | 20700 | 42 / 1 | 1136.9 | 87960 |
| `GEUV_HG00109` | 100000 | 98917 | 37205 | 20575 | 55 / 2 | 967.6 | 103344 |
| `GEUV_HG00110` | 500000 | 493007 | 212653 | 58048 | 539 / 10 | 1630.6 | 306629 |
| `GEUV_HG00111` | 100000 | 99159 | 36706 | 18960 | 43 / 0 | 964.6 | 103668 |
| `GEUV_HG00112` | 100000 | 98933 | 42648 | 22104 | 54 / 1 | 1036.9 | 96441 |
| `MAGE_YRI-NA18877_SRR19762198` | 100000 | 95809 | 53294 | 27600 | 294 / 1 | 1226.9 | 81509 |
| `MAGE_YRI-NA19129_SRR19762184` | 100000 | 96287 | 48740 | 26876 | 253 / 0 | 1230.1 | 81293 |
| `MAGE_YRI-NA19143_SRR19762180` | 100000 | 95406 | 45611 | 29983 | 231 / 3 | 1490.5 | 67094 |
| `MAGE_YRI-NA19143_SRR19762181` | 100000 | 90245 | 54209 | 25138 | 139 / 2 | 1224.4 | 81670 |
| `MAGE_YRI-NA19238_SRR19762179` | 100000 | 94518 | 55521 | 29825 | 262 / 3 | 1229.4 | 81341 |

_Showing 20 representative samples out of 595; all 595 per-sample records are stored in `results/raw/H9_large_scale_cohorts.json`._

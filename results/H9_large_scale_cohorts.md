# H9 — Whole-Human-Genome (`GRCh38` `3.09 Gbp` + `GENCODE v46` `254K` Transcripts) & 696-Sample Open RNA-seq Cohort Benchmark (`GIAB HG002` + `SG-NEx` + `Geuvadis` + `MAGE`)

- **Gate Verdict:** `PASS`
- **Scale:** `Full` (`slurm-hpc` SLURM `--exclusive`, 32 threads)
- **Git SHA:** `b9188b9d6351`
- **Cluster Node:** `hpc-node`
- **Command:** `RUSTFLAGS="-C target-cpu=native" cargo run --release -p pulsar-cli -- smoke h9 --out results/raw/H9_large_scale_cohorts.json`

## 1. Whole-Genome `GRCh38` (`26` Primary Contigs) + `GENCODE v46` Index

- **Reference:** `25` contigs (`3088286401` bp), `254070` GTF transcripts, `611826` virtual splice windows
- **Hash Table:** `439575285` syncmer seeds (`134217728` primary 64B buckets, `5601020` overflow buckets)
- **Build Speed & Memory:** `21578.82 ms` (`143.12 Mbp/s`), Peak RSS `31150.1 MiB`

## 2. `H9A` — NIST GIAB `HG002` (`NA24385`) v4.2.1 Phased Truth Benchmark (`3` ONT dRNA Replicates)

| Metric | Value |
|---|---:|
| ONT `directRNA` Reads (Mapped / Spliced) | `75000` (`54004` / `14836`) |
| Throughput (`Align + Refine + Phase`) | `101643 reads/s` (`82.34 Mbp/s`, `737.87 ms`) |
| Callable Bases (`DP >= 4` / `DP >= 10`) | `567948` / `141144` |
| `hap.py` Germline SNPs (`TP / Called` inside `HG002` v4.2.1) | `19 / 23` (`Precision = 82.61%`, `Recall = 2.98%`, `F1 = 5.75%`) |
| `ADAR` `A-to-I` / `APOBEC` `C-to-U` Filtered | `215` / `422` |
| Multi-SNP Phase Sets (`PS`) / Phased Reads | `4` / `336` |
| `whatshap compare` Switch Errors (`SER`) | `0 / 13` (`0.00%`) |
| `ESPRESSO_C` Snapped / `1.1-Pass` Rescued / `ASJ` | `9` / `53` / `26` |

## 3. `H9B` — `SG-NEx` & `1000G` Whole-Genome Long-Read Cohort (`N = 100`, `3587742` Reads, `48724 reads/s`, `61.56 Mbp/s`)

| Sample | Protocol | Reads (Mapped / Spliced) | Het SNPs (Indels) | `A-to-I` | `PS` (Phased Reads) | Snapped / `1.1-Pass` | `ASJ` (`Cis`) | Time (`ms`) | Throughput |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `A549` | ONT directcDNA | 25000 (24897 / 15372) | 19 (225) | 108 | 5 (259) | 54 / 1 | 43 (2) | 847.2 | 29510 r/s (44.47 Mbp/s) |
| `H9` | ONT directcDNA | 25000 (24877 / 13573) | 15 (200) | 92 | 4 (459) | 46 / 1 | 49 (0) | 763.7 | 32735 r/s (48.19 Mbp/s) |
| `Hct116` | ONT directcDNA | 25000 (24737 / 17510) | 3 (93) | 85 | 1 (78) | 158 / 5 | 10 (0) | 959.9 | 26045 r/s (41.48 Mbp/s) |
| `HepG2` | ONT cDNA | 25000 (24730 / 14870) | 7 (61) | 72 | 3 (195) | 14 / 2 | 25 (0) | 507.9 | 49225 r/s (41.16 Mbp/s) |
| `K562` | ONT cDNA | 25000 (24813 / 17184) | 3 (118) | 94 | 1 (78) | 20 / 2 | 16 (0) | 698.4 | 35798 r/s (38.06 Mbp/s) |
| `MCF7` | ONT cDNA | 25000 (24485 / 15967) | 3 (82) | 64 | 1 (100) | 21 / 2 | 12 (0) | 451.2 | 55410 r/s (41.70 Mbp/s) |
| `1000G_HG00512_Full` | PacBio HiFi Iso-Seq | 100000 (99999 / 11829) | 3032 (1414) | 2007 | 132 (2858) | 344 / 0 | 4016 (3) | 23087.3 | 4331 r/s (66.59 Mbp/s) |
| `PromethION_Full_dRNA` | ONT PromethION directRNA | 1058890 (904025 / 254254) | 463 (4504) | 3833 | 119 (10422) | 193 / 637 | 1590 (3) | 14219.5 | 74467 r/s (74.80 Mbp/s) |
| `A549_ERR6053016` | ONT cDNA | 25000 (14001 / 1981) | 0 (1) | 6 | 0 (0) | 4 / 0 | 0 (0) | 393.1 | 63601 r/s (35.46 Mbp/s) |
| `A549_ERR6053017` | ONT cDNA | 25000 (13742 / 3193) | 2 (4) | 16 | 1 (38) | 0 / 0 | 3 (0) | 228.9 | 109195 r/s (43.54 Mbp/s) |
| `A549_ERR6053018` | ONT cDNA | 25000 (16493 / 5679) | 8 (88) | 52 | 2 (188) | 4 / 0 | 17 (0) | 239.2 | 104522 r/s (39.13 Mbp/s) |
| `A549_ERR6053019` | ONT dcDNA | 25000 (20333 / 13314) | 9 (232) | 269 | 2 (544) | 17 / 1 | 81 (0) | 735.9 | 33972 r/s (41.78 Mbp/s) |
| `A549_ERR6053020` | ONT dcDNA | 25000 (21305 / 14371) | 12 (395) | 306 | 4 (313) | 26 / 1 | 52 (0) | 771.7 | 32396 r/s (44.90 Mbp/s) |
| `A549_ERR6053021` | ONT dcDNA | 25000 (17882 / 6677) | 8 (39) | 133 | 3 (93) | 2 / 0 | 23 (0) | 343.5 | 72773 r/s (56.80 Mbp/s) |
| `A549_ERR6053022` | ONT dcDNA | 25000 (20153 / 12653) | 15 (225) | 236 | 3 (426) | 10 / 0 | 63 (0) | 593.0 | 42155 r/s (49.21 Mbp/s) |
| `HEYA8_ERR12185733` | ONT dcDNA | 25000 (23939 / 11274) | 2 (24) | 55 | 0 (98) | 3 / 3 | 7 (0) | 431.2 | 57974 r/s (60.58 Mbp/s) |
| `HEYA8_ERR12185737` | ONT cDNA | 25000 (23130 / 11976) | 0 (2) | 24 | 0 (0) | 10 / 1 | 0 (0) | 365.0 | 68501 r/s (59.69 Mbp/s) |
| `HEYA8_ERR12185738` | ONT cDNA | 25000 (23415 / 12293) | 0 (3) | 20 | 0 (0) | 5 / 0 | 0 (0) | 417.8 | 59839 r/s (51.28 Mbp/s) |
| `HEYA8_ERR12185739` | ONT cDNA | 25000 (23294 / 12573) | 0 (1) | 26 | 0 (0) | 6 / 0 | 0 (0) | 412.6 | 60586 r/s (51.86 Mbp/s) |
| `K562_ERR6053079` | ONT cDNA | 25000 (16276 / 3221) | 0 (4) | 9 | 0 (0) | 9 / 1 | 0 (0) | 215.2 | 116180 r/s (80.98 Mbp/s) |

_Showing 20 representative samples out of 100; all 100 per-sample records are stored in `results/raw/H9_large_scale_cohorts.json`._

## 4. `H9C` — `Geuvadis` + `MAGE` + `HG002` Illumina PE Cohort (`N = 595`, `134250967` PE Frags, `101965 frags/s`)

- **Multi-Sample Intron-Jaccard Beta-Binomial + Logit-SVD Cohort Outliers (`padj_fdr <= 0.05`, `|dJ| >= 0.15`):** `6444` significant aberrant splicing outliers across `452373` unique splice junctions
- **Total Mapped / Spliced PE Fragments:** `128460419 / 61384920`

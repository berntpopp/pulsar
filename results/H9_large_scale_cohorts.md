# H9 — Whole-Human-Genome (`GRCh38` `3.09 Gbp` + `GENCODE v46` `254K` Transcripts) & 695-Sample Open RNA-seq Cohort Benchmark (`GIAB HG002` + `SG-NEx` + `Geuvadis` + `MAGE`)

- **Gate Verdict:** `PASS`
- **Scale:** `Full` (`slurm-hpc` SLURM `--exclusive`, 32 threads)
- **Git SHA:** `2f2150c45eaa`
- **Cluster Node:** `hpc-node`
- **Command:** `RUSTFLAGS="-C target-cpu=native" cargo run --release -p pulsar-cli -- smoke h9 --out results/raw/H9_large_scale_cohorts.json`

## 1. Whole-Genome `GRCh38` (`26` Primary Contigs) + `GENCODE v46` Index

- **Reference:** `26` contigs (`3088458224` bp), `254070` GTF transcripts, `611826` virtual splice windows
- **Hash Table:** `430239416` syncmer seeds (`134217728` primary 64B buckets, `11432748` overflow buckets)
- **Build Speed & Memory:** `14790.19 ms` (`208.82 Mbp/s`), Peak RSS `40500.2 MiB`

## 2. `H9A` — NIST GIAB `HG002` (`NA24385`) v4.2.1 Phased Truth Benchmark (`3` ONT dRNA Replicates)

| Metric | Value |
|---|---:|
| ONT `directRNA` Reads (Mapped / Spliced) | `75000` (`50717` / `15067`) |
| Throughput (`Align + Refine + Phase`) | `87820 reads/s` (`71.14 Mbp/s`, `854.02 ms`) |
| Callable Bases (`DP >= 4` / `DP >= 10`) | `641462` / `128016` |
| `hap.py` Germline SNPs (`TP / Called` inside `HG002` v4.2.1) | `27 / 52` (`Precision = 51.92%`, `Recall = 72.97%`, `F1 = 60.67%`) |
| `ADAR` `A-to-I` / `APOBEC` `C-to-U` Filtered | `118` / `283` |
| Multi-SNP Phase Sets (`PS`) / Phased Reads | `14` / `1880` |
| `whatshap compare` Switch Errors (`SER`) | `0 / 13` (`0.00%`) |
| `ESPRESSO_C` Snapped / `1.1-Pass` Rescued / `ASJ` | `10` / `25` / `270` |

## 3. `H9B` — `SG-NEx` & `1000G` Whole-Genome Long-Read Cohort (`N = 100`, `3587742` Reads, `37057 reads/s`, `46.82 Mbp/s`)

| Sample | Protocol | Reads (Mapped / Spliced) | Het SNPs (Indels) | `A-to-I` | `PS` (Phased Reads) | Snapped / `1.1-Pass` | `ASJ` (`Cis`) | Time (`ms`) | Throughput |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `A549` | ONT directcDNA | 25000 (24838 / 18919) | 34 (92) | 46 | 9 (314) | 203 / 3 | 144 (0) | 2041.2 | 12248 r/s (18.46 Mbp/s) |
| `H9` | ONT directcDNA | 25000 (24786 / 17209) | 39 (90) | 39 | 9 (540) | 180 / 13 | 104 (0) | 2305.8 | 10842 r/s (15.96 Mbp/s) |
| `Hct116` | ONT directcDNA | 25000 (24577 / 20267) | 29 (38) | 36 | 3 (4353) | 267 / 4 | 616 (1) | 2239.6 | 11163 r/s (17.78 Mbp/s) |
| `HepG2` | ONT cDNA | 25000 (24615 / 19200) | 20 (33) | 29 | 5 (439) | 145 / 5 | 80 (0) | 1238.6 | 20184 r/s (16.88 Mbp/s) |
| `K562` | ONT cDNA | 25000 (24700 / 19212) | 28 (88) | 72 | 7 (342) | 72 / 2 | 123 (0) | 1242.4 | 20122 r/s (21.39 Mbp/s) |
| `MCF7` | ONT cDNA | 25000 (24170 / 18509) | 19 (54) | 52 | 2 (372) | 93 / 2 | 61 (0) | 917.3 | 27252 r/s (20.51 Mbp/s) |
| `1000G_HG00512_Full` | PacBio HiFi Iso-Seq | 100000 (100000 / 11615) | 11514 (879) | 506 | 177 (4445) | 670 / 1 | 9412 (11) | 28411.9 | 3520 r/s (54.11 Mbp/s) |
| `PromethION_Full_dRNA` | ONT PromethION directRNA | 1058890 (868881 / 259152) | 2012 (3559) | 2076 | 418 (121870) | 1260 / 333 | 10030 (0) | 16369.4 | 64687 r/s (64.98 Mbp/s) |
| `A549_ERR6053016` | ONT cDNA | 25000 (10610 / 1609) | 0 (1) | 0 | 0 (0) | 6 / 0 | 0 (0) | 279.8 | 89334 r/s (49.81 Mbp/s) |
| `A549_ERR6053017` | ONT cDNA | 25000 (11638 / 4048) | 1 (0) | 6 | 0 (10) | 18 / 2 | 0 (0) | 263.7 | 94803 r/s (37.80 Mbp/s) |
| `A549_ERR6053018` | ONT cDNA | 25000 (15613 / 6520) | 44 (53) | 29 | 13 (406) | 3 / 0 | 106 (0) | 309.3 | 80834 r/s (30.27 Mbp/s) |
| `A549_ERR6053019` | ONT dcDNA | 25000 (19582 / 13215) | 52 (77) | 90 | 11 (527) | 12 / 0 | 271 (0) | 554.2 | 45109 r/s (55.48 Mbp/s) |
| `A549_ERR6053020` | ONT dcDNA | 25000 (20874 / 14454) | 48 (147) | 131 | 10 (464) | 12 / 1 | 239 (0) | 636.7 | 39263 r/s (54.42 Mbp/s) |
| `A549_ERR6053021` | ONT dcDNA | 25000 (16297 / 7343) | 15 (18) | 40 | 3 (86) | 5 / 2 | 62 (0) | 399.1 | 62647 r/s (48.90 Mbp/s) |
| `A549_ERR6053022` | ONT dcDNA | 25000 (19616 / 12697) | 45 (73) | 92 | 6 (445) | 9 / 0 | 172 (0) | 621.4 | 40230 r/s (46.96 Mbp/s) |
| `HEYA8_ERR12185733` | ONT dcDNA | 25000 (23153 / 13463) | 4 (8) | 10 | 0 (28) | 79 / 2 | 17 (0) | 723.0 | 34576 r/s (36.13 Mbp/s) |
| `HEYA8_ERR12185737` | ONT cDNA | 25000 (21787 / 12217) | 3 (1) | 10 | 1 (15) | 48 / 0 | 9 (0) | 437.8 | 57103 r/s (49.76 Mbp/s) |
| `HEYA8_ERR12185738` | ONT cDNA | 25000 (22304 / 12863) | 1 (0) | 8 | 0 (5) | 36 / 0 | 0 (0) | 554.0 | 45124 r/s (38.67 Mbp/s) |
| `HEYA8_ERR12185739` | ONT cDNA | 25000 (22165 / 12847) | 0 (0) | 12 | 0 (0) | 38 / 0 | 0 (0) | 462.7 | 54028 r/s (46.25 Mbp/s) |
| `K562_ERR6053079` | ONT cDNA | 25000 (12890 / 2475) | 0 (0) | 0 | 0 (0) | 6 / 0 | 0 (0) | 172.8 | 144708 r/s (100.86 Mbp/s) |

_Showing 20 representative samples out of 100; all 100 per-sample records are stored in `results/raw/H9_large_scale_cohorts.json`._

## 4. `H9C` — `Geuvadis` + `MAGE` + `HG002` Illumina PE Cohort (`N = 594`, `134150967` PE Frags, `230104 frags/s`)

- **Multi-Sample Intron-Jaccard Beta-Binomial + Logit-SVD Cohort Outliers (`padj_fdr <= 0.05`, `|dJ| >= 0.15`):** `6018` significant aberrant splicing outliers across `424660` unique splice junctions
- **Total Mapped / Spliced PE Fragments:** `128485187 / 59355866`

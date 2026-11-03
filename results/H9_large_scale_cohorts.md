# H9 — Whole-Human-Genome (`GRCh38` `3.09 Gbp` + `GENCODE v46` `254K` Transcripts) & 505-Sample Open RNA-seq Cohort Benchmark (`GIAB HG002` + `SG-NEx` + `Geuvadis` + `MAGE`)

- **Gate Verdict:** `PASS`
- **Scale:** `Full` (`slurm-hpc` SLURM `--exclusive`, 32 threads)
- **Git SHA:** `82bedbceff17`
- **Cluster Node:** `hpc-node`
- **Command:** `RUSTFLAGS="-C target-cpu=native" cargo run --release -p pulsar-cli -- smoke h9 --out results/raw/H9_large_scale_cohorts.json`

## 1. Whole-Genome `GRCh38` (`26` Primary Contigs) + `GENCODE v46` Index

- **Reference:** `26` contigs (`3088458224` bp), `254070` GTF transcripts, `611826` virtual splice windows
- **Hash Table:** `430239416` syncmer seeds (`134217728` primary 64B buckets, `11432748` overflow buckets)
- **Build Speed & Memory:** `17560.33 ms` (`175.88 Mbp/s`), Peak RSS `44150.5 MiB`

## 2. `H9A` — NIST GIAB `HG002` (`NA24385`) v4.2.1 Phased Truth Benchmark (`3` ONT dRNA Replicates)

| Metric | Value |
|---|---:|
| ONT `directRNA` Reads (Mapped / Spliced) | `75000` (`50717` / `14701`) |
| Throughput (`Align + Refine + Phase`) | `63075 reads/s` (`51.10 Mbp/s`, `1189.05 ms`) |
| Callable Bases (`DP >= 4` / `DP >= 10`) | `6862059` / `2412725` |
| `hap.py` Germline SNPs (`TP / Called` inside `HG002` v4.2.1) | `52 / 438` (`Precision = 11.87%`) |
| `ADAR` `A-to-I` / `APOBEC` `C-to-U` Filtered | `55` / `192` |
| Multi-SNP Phase Sets (`PS`) / Phased Reads | `65` / `3380` |
| `whatshap compare` Switch Errors (`SER`) | `0 / 17` (`0.00%`) |
| `ESPRESSO_C` Snapped / `1.1-Pass` Rescued / `ASJ` | `8` / `25` / `1133` |

## 3. `H9B` — `SG-NEx` & `1000G` Whole-Genome Long-Read Cohort (`1308890` Reads, `7985 reads/s`, `16.97 Mbp/s`)

| Sample | Protocol | Reads (Mapped / Spliced) | Het SNPs (Indels) | `A-to-I` | `PS` (Phased Reads) | Snapped / `1.1-Pass` | `ASJ` (`Cis`) | Time (`ms`) | Throughput |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `A549` | ONT directcDNA | 25000 (24838 / 18394) | 163 (98) | 5 | 21 (976) | 186 / 6 | 732 (0) | 2575.0 | 9709 r/s (14.63 Mbp/s) |
| `H9` | ONT directcDNA | 25000 (24786 / 16491) | 195 (87) | 4 | 24 (1259) | 159 / 26 | 549 (0) | 3432.7 | 7283 r/s (10.72 Mbp/s) |
| `Hct116` | ONT directcDNA | 25000 (24577 / 19904) | 127 (41) | 6 | 22 (6159) | 239 / 5 | 1016 (0) | 2759.3 | 9060 r/s (14.43 Mbp/s) |
| `HepG2` | ONT cDNA | 25000 (24615 / 18660) | 140 (40) | 6 | 17 (1383) | 112 / 6 | 556 (0) | 1585.3 | 15770 r/s (13.19 Mbp/s) |
| `K562` | ONT cDNA | 25000 (24700 / 18798) | 206 (90) | 15 | 24 (1662) | 80 / 2 | 890 (0) | 1592.3 | 15701 r/s (16.69 Mbp/s) |
| `MCF7` | ONT cDNA | 25000 (24170 / 18080) | 136 (57) | 12 | 12 (1142) | 81 / 2 | 435 (0) | 1219.6 | 20499 r/s (15.43 Mbp/s) |
| `1000G_HG00512_Full` | PacBio HiFi Iso-Seq | 100000 (100000 / 11590) | 14118 (893) | 609 | 337 (6042) | 669 / 1 | 9332 (7) | 42802.1 | 2336 r/s (35.92 Mbp/s) |
| `PromethION_Full_dRNA` | ONT PromethION directRNA | 1058890 (868881 / 255258) | 8786 (3592) | 1032 | 1577 (155113) | 1148 / 330 | 26641 (0) | 107951.9 | 9809 r/s (9.85 Mbp/s) |

## 4. `H9C` — `Geuvadis` + `MAGE` + `HG002` Illumina PE Cohort (`N = 494`, `124150967` PE Frags, `254740 frags/s`)

- **Multi-Sample Intron-Jaccard Beta-Binomial + Logit-SVD Cohort Outliers (`padj_fdr <= 0.05`, `|dJ| >= 0.15`):** `6421` significant aberrant splicing outliers across `405379` unique splice junctions
- **Total Mapped / Spliced PE Fragments:** `118962822 / 54647922`

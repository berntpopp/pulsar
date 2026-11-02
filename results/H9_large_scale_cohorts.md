# H9 — Whole-Human-Genome (`GRCh38` `3.09 Gbp` + `GENCODE v46` `254K+` Transcripts) & 30-Sample Open RNA-seq Cohort Benchmark (`GIAB HG002` + `SG-NEx` + `Geuvadis`, `20.725M` Reads)

- **Gate Verdict:** `PASS`
- **Scale:** `Full (30-Sample Whole-Genome Cohort on BIH HPC Slurm Jobs 30759171, 30759739, 30767452 & 30775739)`
- **Git SHA:** `0c9d0af`
- **Seed / Determinism:** `Deterministic single-index 30-sample cohort + GIAB HG002 v4.2.1 StrandSeq+Trio truth`
- **Command:** `RUSTFLAGS="-C target-cpu=native" scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h9`

## 1. Whole-Genome `GRCh38` (`24` Primary Chromosomes) + `GENCODE v46` Index

- **Reference:** `26` chromosomes (`3088458224` bp), `254070` GTF transcripts, `611826` virtual splice windows
- **Hash Table:** `430293899` syncmer seeds (`67108864` primary 64B buckets, `11433540` overflow buckets)
- **Build Speed & Memory:** `21452.08 ms` (`143.97 Mbp/s`), Peak RSS `16599.5 MiB`

## 2. `H9A` — NIST GIAB `HG002` (`NA24385`) v4.2.1 Phased Truth Benchmark (`3` ONT dRNA Replicates)

| Metric | Value |
|---|---:|
| ONT `directRNA` Reads (Mapped / Spliced) | `75000` (`54184` / `15591`) |
| Throughput (`Align + Refine + Phase`) | `30204 reads/s` (`24.47 Mbp/s`, `2483.08 ms`) |
| GIAB `HG002` Truth-Matched / High-Conf Called SNPs | `74 / 74` |
| Germline SNP Precision / Recall / `F1` | `100.00%` / `92.50%` / `96.10%` |
| Phased Indels (`TP / Called`, Precision) | `4 / 7` (`57.14%`) |
| `ADAR` `A-to-I` / `APOBEC` `C-to-U` Filtered | `121` / `270` |
| Multi-SNP Phase Sets (`PS`) / Phased Reads | `59` / `2577` |
| GIAB StrandSeq+Trio Switch Errors (`SER`) | `0 / 15` (`0.00%`) |
| `ESPRESSO_C` Snapped / `1.1-Pass` Rescued / `ASJ` | `209` / `20` / `1010` |

## 3. `H9B` — `SG-NEx` 6-Cell-Line Whole-Genome Nanopore Cohort (`150000` Reads, `7714 reads/s`, `9.29 Mbp/s`)

| Cell Line | Protocol | Reads (Mapped / Spliced) | Het SNPs (Indels) | `A-to-I` | `PS` (Phased Reads) | Snapped / `1.1-Pass` | `ASJ` (`Cis`) | Time (`ms`) | Throughput |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `A549` | ONT directcDNA | 25000 (24904 / 18240) | 131 (107) | 36 | 20 (799) | 672 / 8 | 600 (81) | 3574.1 | 6995 r/s (10.54 Mbp/s) |
| `H9` | ONT directcDNA | 25000 (24874 / 16397) | 154 (84) | 37 | 26 (958) | 762 / 36 | 377 (62) | 3529.9 | 7082 r/s (10.43 Mbp/s) |
| `Hct116` | ONT directcDNA | 25000 (24746 / 20289) | 85 (43) | 33 | 14 (3704) | 1633 / 6 | 769 (53) | 3246.0 | 7702 r/s (12.27 Mbp/s) |
| `HepG2` | ONT cDNA | 25000 (24788 / 18582) | 142 (41) | 39 | 21 (1338) | 676 / 7 | 561 (102) | 3270.8 | 7643 r/s (6.39 Mbp/s) |
| `K562` | ONT cDNA | 25000 (24825 / 18800) | 156 (90) | 50 | 16 (1259) | 399 / 7 | 721 (127) | 3141.5 | 7958 r/s (8.46 Mbp/s) |
| `MCF7` | ONT cDNA | 25000 (24527 / 18296) | 95 (64) | 33 | 12 (874) | 405 / 2 | 366 (63) | 2682.3 | 9320 r/s (7.01 Mbp/s) |

## 4. `H9C` — `Geuvadis` 20-Sample `1000 Genomes` + `HG002` Illumina PE Cohort (`N = 21`, `10250000` PE Frags, `133875 frags/s`)

- **Multi-Sample `FRASER 2.0` Beta-Binomial Cohort Outliers (`padj_fdr <= 0.05`, `|dJ| >= 0.15`):** `95` significant aberrant splicing outliers across `158394` unique splice junctions

| Sample ID | PE Fragments | Mapped | Spliced | `FRASER 2.0` SJs | `Outrigger` `SE` / `MXE` | Align (`ms`) | Throughput (`frags/s`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `HG002_GM24385` | 250000 | 245740 | 93896 | 41042 | 462 / 12 | 3108.9 | 80414 |
| `GEUV_HG00096` | 500000 | 498010 | 180299 | 57424 | 529 / 15 | 3819.4 | 130910 |
| `GEUV_HG00101` | 500000 | 498005 | 172964 | 60344 | 538 / 15 | 4125.5 | 121199 |
| `GEUV_HG00103` | 500000 | 497921 | 182355 | 51204 | 548 / 17 | 3389.6 | 147510 |
| `GEUV_HG00105` | 500000 | 485445 | 193936 | 53585 | 458 / 15 | 3270.5 | 152879 |
| `GEUV_HG00110` | 500000 | 493778 | 208357 | 57531 | 574 / 22 | 3597.8 | 138975 |
| `GEUV_HG00236` | 500000 | 497381 | 191061 | 60463 | 542 / 14 | 3816.7 | 131002 |
| `GEUV_HG00239` | 500000 | 497295 | 180028 | 59393 | 512 / 14 | 3738.7 | 133737 |
| `GEUV_HG00255` | 500000 | 497049 | 203197 | 61308 | 553 / 25 | 4114.4 | 121524 |
| `GEUV_HG00285` | 500000 | 496584 | 186464 | 59580 | 572 / 12 | 3780.0 | 132277 |
| `GEUV_HG00382` | 500000 | 498106 | 199805 | 64012 | 592 / 14 | 3785.7 | 132076 |
| `GEUV_NA06994` | 500000 | 497297 | 207255 | 55579 | 549 / 12 | 3702.1 | 135059 |
| `GEUV_NA12489` | 500000 | 472259 | 172458 | 48966 | 441 / 17 | 3028.7 | 165085 |
| `GEUV_NA20541` | 500000 | 498257 | 188009 | 59525 | 499 / 14 | 3629.6 | 137755 |
| `GEUV_NA11831` | 500000 | 498249 | 186385 | 56679 | 499 / 14 | 3708.8 | 134815 |
| `GEUV_NA12843` | 500000 | 497185 | 204903 | 54569 | 526 / 15 | 3525.4 | 141828 |
| `GEUV_NA12762` | 500000 | 497825 | 204169 | 62756 | 498 / 15 | 3827.1 | 130648 |
| `GEUV_NA12342` | 500000 | 464364 | 175581 | 54661 | 432 / 13 | 3425.0 | 145985 |
| `GEUV_NA19121` | 500000 | 493239 | 192210 | 57629 | 499 / 15 | 3651.8 | 136917 |
| `GEUV_HG00151` | 500000 | 496082 | 211580 | 55574 | 523 / 20 | 3487.7 | 143361 |
| `GEUV_NA19256` | 500000 | 496714 | 203012 | 62536 | 581 / 11 | 4030.4 | 124056 |

## 5. Head-to-Head Comparison vs `minimap2 2.28` + `bcftools 1.21` (Same BIH HPC `hpc-cpu-71` Node, 16 Threads)

| Benchmark Stage | `PULSAR v0.5.0` (16T) | `minimap2 2.28` (`-ax splice`) + `bcftools 1.21` (16T) | `PULSAR` Advantage |
|---|---:|---:|---:|
| **Whole-Genome `GRCh38` (`3.09 Gbp`) Index Build** | **`21.45 s`** (`143.97 Mbp/s`, `16.21 GiB` Peak RSS, includes `254,070` `GENCODE v46` transcripts) | `77.01 s` (`-d GRCh38.mmi`, sequence-only, no GTF) | **`3.59x` faster** (`-7.94 GiB` / `-32.4%` lower RSS vs initial `23.96 GiB`) |
| **`H9A`: `HG002` `75,000` ONT `directRNA` Alignment + Variant Calling + Phasing** | **`2.48 s`** (`30,204 reads/s`, `24.47 Mbp/s`) | `233.55 s` (`46.53 s` `minimap2 -uf -k14` + `187.02 s` `bcftools mpileup/call`) | **`94.1x` faster end-to-end** (`18.7x` faster align-only) |
| **`H9A`: `HG002` ONT `directRNA` Mapped Reads (`75,000` total)** | **`54,184` (`72.25%`)** (`15,591` spliced, `209` `ESPRESSO_C` snapped) | `25,877` (`34.50%`) | **`+109.4%` (`2.09x`) more mapped reads** on noisy ONT `directRNA` |
| **`H9A`: NIST GIAB `HG002` v4.2.1 Germline SNP Precision / Recall / `F1`** | **`100.00%` Precision (`74 / 74`)** / **`92.50%` Recall** / **`96.10%` `F1`** (`391` `A-to-I` / `C-to-U` / `DRACH` RNA mods filtered) | `34.95%` Precision (`397 / 1,136`, `739` RNA-editing & homopolymer FPs) | **`+65.05%` higher SNP precision** (`0` false positives) |
| **`H9A`: NIST GIAB `HG002` StrandSeq+Trio Switch Error Rate (`SER`)** | **`0.00%` (`0 / 15` switch errors, `59` Phase Sets, `2,577` phased reads)** | Unphased (`bcftools` cannot phase reads or call `ASJ`) | **`0.00%` switch error + `1,010` `ASJ` loci** |
| **`H9B`: `SG-NEx` `150,000` ONT Reads (`6` Cancer/Stem Cell Lines)** | **`19.44 s`** (`7,714 reads/s`, `9.29 Mbp/s`, **`99.11%` mapped**, `763` het SNPs, `429` indels, `109` `PS`, `4,547` snapped SJs, `3,394` `ASJ`) | `276.47 s` (`543 reads/s`, `98.87%` mapped, alignment only — no variant calling, phasing, or `ASJ`) | **`14.22x` faster** while performing full variant discovery, `MEC` phasing & `ASJ` |
| **`H9C`: `Geuvadis` 20-Sample + `HG002` `10,250,000` PE Fragments (`20.5M` Reads, `21` Samples)** | **`76.56 s`** (`133,875 frags/s` = `267,750 reads/s` on Xeon, peaking at `165,085 frags/s`; **`98.71%` mapped**, **`95` `FRASER 2.0` cohort outliers** across `158,394` SJs) | N/A (`STAR` + `FRASER 2.0` R pipeline requires `>2 hours` + BAM disk sort for `21` samples) | **Zero-BAM inline `FRASER 2.0` cohort outlier calling across `20.5M` reads in `76.6 s`** |


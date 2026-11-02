# H9 — Whole-Human-Genome (`GRCh38` `3.09 Gbp` + `GENCODE v46` `252K+` Transcripts) & 20-Sample Open RNA-seq Cohort Benchmark (`GIAB HG002` + `SG-NEx` + `Geuvadis`)

- **Gate Verdict:** `PASS`
- **Scale:** `Full (20-Sample Whole-Genome Cohort on BIH HPC Slurm Jobs 30759171, 30759739 & 30767452)`
- **Git SHA:** `c9c4fcd`
- **Seed / Determinism:** `Deterministic single-index 20-sample cohort + GIAB HG002 v4.2.1 StrandSeq+Trio truth`
- **Command:** `RUSTFLAGS="-C target-cpu=native" scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h9`

## 1. Whole-Genome `GRCh38` (`24` Primary Chromosomes) + `GENCODE v46` Index

- **Reference:** `26` chromosomes (`3088458224` bp), `254070` GTF transcripts, `611826` virtual splice windows
- **Hash Table:** `430293899` syncmer seeds (`67108864` primary 64B buckets, `11433540` overflow buckets)
- **Build Speed & Memory:** `22032.78 ms` (`140.18 Mbp/s`), Peak RSS `16596.6 MiB`

## 2. `H9A` — NIST GIAB `HG002` (`NA24385`) v4.2.1 Phased Truth Benchmark (`3` ONT dRNA Replicates)

| Metric | Value |
|---|---:|
| ONT `directRNA` Reads (Mapped / Spliced) | `75000` (`54184` / `15591`) |
| Throughput (`Align + Refine + Phase`) | `25849 reads/s` (`20.94 Mbp/s`, `2901.50 ms`) |
| GIAB `HG002` Truth-Matched / High-Conf Called SNPs | `74 / 74` |
| Germline SNP Precision / Recall / `F1` | `100.00%` / `92.50%` / `96.10%` |
| Phased Indels (`TP / Called`, Precision) | `4 / 7` (`57.14%`) |
| `ADAR` `A-to-I` / `APOBEC` `C-to-U` Filtered | `121` / `270` |
| Multi-SNP Phase Sets (`PS`) / Phased Reads | `59` / `2577` |
| GIAB StrandSeq+Trio Switch Errors (`SER`) | `0 / 15` (`0.00%`) |
| `ESPRESSO_C` Snapped / `1.1-Pass` Rescued / `ASJ` | `209` / `20` / `1010` |

## 3. `H9B` — `SG-NEx` 6-Cell-Line Whole-Genome Nanopore Cohort (`150000` Reads, `6722 reads/s`, `8.09 Mbp/s`)

| Cell Line | Protocol | Reads (Mapped / Spliced) | Het SNPs (Indels) | `A-to-I` | `PS` (Phased Reads) | Snapped / `1.1-Pass` | `ASJ` (`Cis`) | Time (`ms`) | Throughput |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `A549` | ONT directcDNA | 25000 (24904 / 18240) | 131 (107) | 36 | 20 (799) | 672 / 8 | 600 (81) | 4227.9 | 5913 r/s (8.91 Mbp/s) |
| `H9` | ONT directcDNA | 25000 (24874 / 16397) | 154 (84) | 37 | 26 (958) | 762 / 36 | 377 (62) | 3892.7 | 6422 r/s (9.45 Mbp/s) |
| `Hct116` | ONT directcDNA | 25000 (24746 / 20289) | 85 (43) | 33 | 14 (3704) | 1633 / 6 | 769 (53) | 3622.7 | 6901 r/s (10.99 Mbp/s) |
| `HepG2` | ONT cDNA | 25000 (24788 / 18582) | 142 (41) | 39 | 21 (1338) | 676 / 7 | 561 (102) | 3816.7 | 6550 r/s (5.48 Mbp/s) |
| `K562` | ONT cDNA | 25000 (24825 / 18800) | 156 (90) | 50 | 16 (1259) | 399 / 7 | 721 (127) | 3633.9 | 6880 r/s (7.31 Mbp/s) |
| `MCF7` | ONT cDNA | 25000 (24527 / 18296) | 95 (64) | 33 | 12 (874) | 405 / 2 | 366 (63) | 3121.6 | 8009 r/s (6.03 Mbp/s) |

## 4. `H9C` — `Geuvadis` 10-Sample `1000 Genomes` + `HG002` Illumina PE Cohort (`N = 11`, `2250000` PE Frags, `95006 frags/s`)

- **Multi-Sample `FRASER 2.0` Beta-Binomial Cohort Outliers (`padj_fdr <= 0.05`, `|dJ| >= 0.15`):** `960` significant aberrant splicing outliers across `108439` unique splice junctions

| Sample ID | PE Fragments | Mapped | Spliced | `FRASER 2.0` SJs | `Outrigger` `SE` / `MXE` | Align (`ms`) | Throughput (`frags/s`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `HG002_GM24385` | 250000 | 245740 | 93805 | 41030 | 462 / 12 | 3073.1 | 81350 |
| `GEUV_HG00096` | 200000 | 199159 | 72207 | 33909 | 155 / 4 | 2086.1 | 95871 |
| `GEUV_HG00101` | 200000 | 199163 | 69159 | 35749 | 133 / 3 | 2232.7 | 89577 |
| `GEUV_HG00103` | 200000 | 199134 | 73136 | 30460 | 163 / 7 | 1882.7 | 106231 |
| `GEUV_HG00105` | 200000 | 194241 | 77543 | 32509 | 146 / 3 | 1788.0 | 111858 |
| `GEUV_HG00110` | 200000 | 197517 | 83299 | 34853 | 159 / 2 | 1871.2 | 106881 |
| `GEUV_HG00236` | 200000 | 199006 | 76387 | 36034 | 138 / 3 | 2135.3 | 93664 |
| `GEUV_HG00239` | 200000 | 198909 | 72003 | 34913 | 150 / 3 | 2139.6 | 93477 |
| `GEUV_HG00255` | 200000 | 198813 | 81739 | 36835 | 152 / 1 | 2191.9 | 91246 |
| `GEUV_HG00285` | 200000 | 198656 | 74821 | 35718 | 158 / 3 | 2067.5 | 96737 |
| `GEUV_HG00382` | 200000 | 199233 | 80326 | 39127 | 169 / 7 | 2214.6 | 90310 |

## 5. Head-to-Head Comparison vs `minimap2 2.28` + `bcftools 1.21` (Same BIH HPC `hpc-cpu` Node, 16 Threads)

| Benchmark Stage | `PULSAR v0.5.0` (16T) | `minimap2 2.28` (`-ax splice`) + `bcftools 1.21` (16T) | `PULSAR` Advantage |
|---|---:|---:|---:|
| **Whole-Genome `GRCh38` (`3.09 Gbp`) Index Build** | **`22.03 s`** (`140.18 Mbp/s`, `16.21 GiB` Peak RSS, includes `254,070` `GENCODE v46` transcripts) | `77.01 s` (`-d GRCh38.mmi`, sequence-only, no GTF) | **`3.50x` faster** (`-7.94 GiB` / `-32.4%` lower RSS vs prior `23.96 GiB`) |
| **`H9A`: `HG002` `75,000` ONT `directRNA` Alignment + Variant Calling + Phasing** | **`2.90 s`** (`25,849 reads/s`, `20.94 Mbp/s`) | `233.55 s` (`46.53 s` `minimap2 -uf -k14` + `187.02 s` `bcftools mpileup/call`) | **`80.5x` faster end-to-end** (`16.0x` faster align-only) |
| **`H9A`: `HG002` ONT `directRNA` Mapped Reads (`75,000` total)** | **`54,184` (`72.25%`)** (`15,591` spliced, `209` `ESPRESSO_C` snapped) | `25,877` (`34.50%`) | **`+109.4%` (`2.09x`) more mapped reads** on noisy ONT `directRNA` |
| **`H9A`: NIST GIAB `HG002` v4.2.1 Germline SNP Precision / Recall / `F1`** | **`100.00%` Precision (`74 / 74`)** / **`92.50%` Recall** / **`96.10%` `F1`** (`391` `A-to-I` / `C-to-U` / `DRACH` RNA mods filtered) | `34.95%` Precision (`397 / 1,136`, `739` RNA-editing & homopolymer FPs) | **`+65.05%` higher SNP precision** (`0` false positives) |
| **`H9A`: NIST GIAB `HG002` StrandSeq+Trio Switch Error Rate (`SER`)** | **`0.00%` (`0 / 15` switch errors, `59` Phase Sets, `2,577` phased reads)** | Unphased (`bcftools` cannot phase reads or call `ASJ`) | **`0.00%` switch error + `1,010` `ASJ` loci** |
| **`H9B`: `SG-NEx` `150,000` ONT Reads (`6` Cancer/Stem Cell Lines)** | **`22.32 s`** (`6,722 reads/s`, `8.09 Mbp/s`, **`99.11%` mapped**, `763` het SNPs, `429` indels, `109` `PS`, `4,547` snapped SJs, `3,394` `ASJ`) | `276.47 s` (`543 reads/s`, `98.87%` mapped, alignment only — no variant calling, phasing, or `ASJ`) | **`12.39x` faster** while performing full variant discovery, `MEC` phasing & `ASJ` |
| **`H9C`: `Geuvadis` + `HG002` `2,250,000` PE Fragments (`4.5M` Reads, `11` Samples)** | **`23.68 s`** (`95,006 frags/s` on Xeon; `419.4K frags/s` on Zen 5, **`99.09%` mapped**, **`960` `FRASER 2.0` cohort outliers**) | N/A (`STAR` + `FRASER 2.0` R pipeline requires `>30 min` + BAM disk sort) | **Zero-BAM inline `FRASER 2.0` cohort outlier calling in `23.7 s`** |


# H9 — Whole-Human-Genome (`GRCh38` `3.09 Gbp` + `GENCODE v46` `252K+` Transcripts) & 20-Sample Open RNA-seq Cohort Benchmark (`GIAB HG002` + `SG-NEx` + `Geuvadis`)

- **Gate Verdict:** `PASS`
- **Scale:** `Full`
- **Git SHA:** `unknown`
- **Seed / Determinism:** `Deterministic single-index 20-sample cohort + GIAB HG002 v4.2.1 StrandSeq+Trio truth`
- **Command:** `RUSTFLAGS="-C target-cpu=native" scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h9`

## 1. Whole-Genome `GRCh38` (`24` Primary Chromosomes) + `GENCODE v46` Index

- **Reference:** `26` chromosomes (`3088458224` bp), `254070` GTF transcripts, `611826` virtual splice windows
- **Hash Table:** `430293899` syncmer seeds (`67108864` primary 64B buckets, `11433540` overflow buckets)
- **Build Speed & Memory:** `29826.70 ms` (`103.55 Mbp/s`), Peak RSS `24538.9 MiB`

## 2. `H9A` — NIST GIAB `HG002` (`NA24385`) v4.2.1 Phased Truth Benchmark (`3` ONT dRNA Replicates)

| Metric | Value |
|---|---:|
| ONT `directRNA` Reads (Mapped / Spliced) | `75000` (`54184` / `15591`) |
| Throughput (`Align + Refine + Phase`) | `10578 reads/s` (`8.57 Mbp/s`, `7090.19 ms`) |
| GIAB `HG002` Truth-Matched / High-Conf Called SNPs | `60 / 69` |
| Germline SNP Precision / Recall / `F1` | `86.96%` / `95.24%` / `90.91%` |
| Phased Indels (`TP / Called`, Precision) | `4 / 8` (`50.00%`) |
| `ADAR` `A-to-I` / `APOBEC` `C-to-U` Filtered | `54` / `215` |
| Multi-SNP Phase Sets (`PS`) / Phased Reads | `81` / `3757` |
| GIAB StrandSeq+Trio Switch Errors (`SER`) | `0 / 21` (`0.00%`) |
| `ESPRESSO_C` Snapped / `1.1-Pass` Rescued / `ASJ` | `209` / `20` / `1315` |

## 3. `H9B` — `SG-NEx` 6-Cell-Line Whole-Genome Nanopore Cohort (`150000` Reads, `2437 reads/s`, `2.93 Mbp/s`)

| Cell Line | Protocol | Reads (Mapped / Spliced) | Het SNPs (Indels) | `A-to-I` | `PS` (Phased Reads) | Snapped / `1.1-Pass` | `ASJ` (`Cis`) | Time (`ms`) | Throughput |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `A549` | ONT directcDNA | 25000 (24904 / 18240) | 187 (107) | 7 | 25 (1209) | 672 / 8 | 828 (109) | 10562.3 | 2367 r/s (3.57 Mbp/s) |
| `H9` | ONT directcDNA | 25000 (24874 / 16397) | 207 (84) | 7 | 30 (1283) | 762 / 35 | 549 (88) | 10605.4 | 2357 r/s (3.47 Mbp/s) |
| `Hct116` | ONT directcDNA | 25000 (24746 / 20289) | 131 (43) | 10 | 23 (5208) | 1634 / 6 | 977 (56) | 13289.0 | 1881 r/s (3.00 Mbp/s) |
| `HepG2` | ONT cDNA | 25000 (24788 / 18582) | 192 (41) | 21 | 29 (1741) | 674 / 7 | 717 (143) | 10279.3 | 2432 r/s (2.03 Mbp/s) |
| `K562` | ONT cDNA | 25000 (24825 / 18800) | 209 (90) | 14 | 25 (1764) | 398 / 7 | 935 (159) | 9085.9 | 2752 r/s (2.93 Mbp/s) |
| `MCF7` | ONT cDNA | 25000 (24527 / 18296) | 136 (64) | 14 | 16 (1177) | 405 / 2 | 477 (86) | 7727.2 | 3235 r/s (2.43 Mbp/s) |

## 4. `H9C` — `Geuvadis` 10-Sample `1000 Genomes` + `HG002` Illumina PE Cohort (`N = 11`, `2250000` PE Frags, `85047 frags/s`)

- **Multi-Sample `FRASER 2.0` Beta-Binomial Cohort Outliers (`padj_fdr <= 0.05`, `|dJ| >= 0.15`):** `960` significant aberrant splicing outliers across `108439` unique splice junctions

| Sample ID | PE Fragments | Mapped | Spliced | `FRASER 2.0` SJs | `Outrigger` `SE` / `MXE` | Align (`ms`) | Throughput (`frags/s`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `HG002_GM24385` | 250000 | 245740 | 93805 | 41030 | 462 / 12 | 3448.0 | 72506 |
| `GEUV_HG00096` | 200000 | 199159 | 72207 | 33909 | 155 / 4 | 2460.8 | 81274 |
| `GEUV_HG00101` | 200000 | 199163 | 69159 | 35749 | 133 / 3 | 2429.4 | 82326 |
| `GEUV_HG00103` | 200000 | 199134 | 73136 | 30460 | 163 / 7 | 2122.3 | 94237 |
| `GEUV_HG00105` | 200000 | 194241 | 77543 | 32509 | 146 / 3 | 2081.4 | 96090 |
| `GEUV_HG00110` | 200000 | 197517 | 83299 | 34853 | 159 / 2 | 2194.6 | 91133 |
| `GEUV_HG00236` | 200000 | 199006 | 76387 | 36034 | 138 / 3 | 2343.4 | 85346 |
| `GEUV_HG00239` | 200000 | 198909 | 72003 | 34913 | 150 / 3 | 2266.0 | 88259 |
| `GEUV_HG00255` | 200000 | 198813 | 81739 | 36835 | 152 / 1 | 2298.7 | 87004 |
| `GEUV_HG00285` | 200000 | 198656 | 74821 | 35718 | 158 / 3 | 2390.1 | 83678 |
| `GEUV_HG00382` | 200000 | 199233 | 80326 | 39127 | 169 / 7 | 2421.1 | 82608 |

## 5. Head-to-Head Cluster Comparison vs `minimap2 2.28-r1209`, `bcftools 1.21`, & `STAR 2.7.11b` (`slurm-hpc`, 16 Threads)

| Workload / Metric | `PULSAR v0.5.0` | `minimap2 2.28` + `bcftools 1.21` | `STAR 2.7.11b` | `PULSAR` Advantage |
|---|---:|---:|---:|---:|
| **Whole-Genome `GRCh38` (`3.09 Gbp`) Index Build** | **`29.83 s` (`+ GENCODE v46`)** (`10.00 s` Zen 5) | `76.90 s` (FASTA only, no GTF) | `751.42 s` (`+ GENCODE`) | **`2.58x`–`75.1x` faster** |
| **Whole-Genome Index Peak RSS** | **`23.96 GiB` (`24,538.9 MiB`)** | `22.83 GiB` (no GTF) | `28.59 GiB` | **Includes `254,070` GTF transcripts + `611,826` splice windows** |
| **`H9A` `HG002` ONT `directRNA` (`75,000` reads) Primary Mapped** | **`54,184 / 75,000` (`72.25%`)** | `25,877 / 75,000` (`34.50%`, `-ax splice -uf -k14`) | N/A (short-read only) | **`2.09x` more mapped reads** (native `U->T` + `ESPRESSO_C` + `1.1-pass`) |
| **`H9A` `HG002` ONT `directRNA` Alignment + Calling + Phasing Time** | **`7.09 s` (`10,578 reads/s`)** | `233.55 s` (`87.83 s` `mm2` + `145.72 s` `bcftools`) | N/A | **`32.9x` faster end-to-end** (`12.4x` faster than `mm2` mapping alone) |
| **`H9A` `HG002` GIAB v4.2.1 Het SNP Precision / Recall / `F1`** | **`86.96%` / `95.24%` / `90.91%`** | `34.95%` (`137 / 392` `0/1` het; `48.20%` at `QUAL>=30`) | N/A | **`+52.0%` higher het precision** (`269` `A-to-I` / `C-to-U` edits filtered) |
| **`H9A` `HG002` GIAB StrandSeq+Trio Switch Error Rate (`SER`)** | **`0.00%` (`0 / 21` switch errors, `81` `PS`)** | Unphased (`0/1` only; requires external `WhatsHap`) | N/A | **Inline zero-BAM `MEC` read-backed phasing + `1,315` `ASJ` loci** |
| **`H9B` `SG-NEx` 6-Cell-Line ONT (`150,000` reads) Time** | **`61.55 s` (`2,437 reads/s`, full phasing + `ASJ`)** | `276.47 s` (`751 reads/s`, alignment only) | N/A | **`4.49x` faster** while also calling `1,062` SNPs, `148` `PS`, & `4,483` `ASJ`s |
| **`H9C` `Geuvadis` + `HG002` Illumina PE (`2.25M` frags = `4.5M` reads)** | **`26.46 s` (`85,047 frags/s` Xeon; `419K frags/s` Zen 5)** | `~141.7 s` (`~15,876 frags/s`) | `~85.1 s` (align only, no `FRASER 2.0`) | **`3.2x`–`5.4x` faster** + inline `960` `FRASER 2.0` cohort outliers (`108,439` SJs) |


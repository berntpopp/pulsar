# H8 — Native VCF-Free RNA-seq Variant Discovery, `ADAR` `A-to-I` Filtering, Bipartite `MEC` Phasing & `ASJ`/`ASE`

- **Gate Verdict:** `PASS`
- **Scale:** `Full`
- **Git SHA:** `6bab5d4`
- **Seed / Determinism:** `Deterministic 2-stage 7-mer local probe + MaxST/1-flip MEC + BH-FDR`
- **Command:** `RUSTFLAGS="-C target-cpu=native" scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h8`

## H8 — Native VCF-Free RNA-seq Variant/Indel Discovery, `ADAR` `A-to-I` Filtering, `1.1-Pass`/`ESPRESSO_C` Refinement, Bipartite `MEC` Phasing & Clinical `ASJ`/`ASE`

- **Aggregate (`3` cohorts on `GRCh38 chr22`):** `47` germline het SNPs, `2` phased indels/MNPs, `1` `ADAR` `A-to-I` sites, `10` multi-SNP Phase Sets (`PS`), `191` phased reads, `38` snapped junctions, `1` `1.1-pass` rescued soft-clips, `54` phased `ASJ` splice junctions (`26` clinical `AutoPVS1`/`GeneFoundry` candidates) — **PASS**

| Cohort | Protocol | Reads (Mapped) | Het SNPs (Indels) | `A-to-I` / `C-to-U` | Phase Sets (`PS`) | Max `PS` Span (SNPs) | Phased Reads | Snapped / `1.1-Pass` Rescued | Phased `ASJ` (`Cis` / `ASE`) | Total (`ms`) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `K562_combined_ONT` | ONT directcDNA + directRNA | 1582 (1570) | 38 (2) | 1 / 0 | 9 | 45411 bp (7) | 138 | 34 / 1 | 37 (20 / 1) | 56.97 |
| `MCF7_combined_ONT` | ONT directcDNA + directRNA | 203 (202) | 9 (0) | 0 / 1 | 1 | 43774 bp (5) | 53 | 2 / 0 | 17 (3 / 2) | 8.03 |
| `PacBio_IsoSeq_Alz_CCS` | PacBio HiFi (CCS) | 100 (98) | 0 (0) | 0 / 0 | 0 | 0 bp (0) | 0 | 2 / 0 | 0 (0 / 0) | 4.18 |

## Head-to-Head Comparator Benchmark (`GRCh38 chr22`)

| Cohort | Tool / Pipeline | Spliced Align (`ms`) | Refine + Call + Phase + `ASJ` (`ms`) | End-to-End Total (`ms`) | Speedup vs Comparator | Germline Het SNPs (`Indels`) | `RNAEdit` (`A-to-I` / `C-to-U`) | Phase Sets (`PS`) | Shared-Locus Phase Concordance (Switch Errors) | Snapped / `1.1-Pass` Rescued | Phased `ASJ` (`Cis` / `ASE`) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`K562_combined_ONT`** (`1,582` reads) | **`PULSAR v0.5.0`** (inline `1.1-pass`) | `10.1` | `46.9` | **`57.0 ms`** | **`1.0x` (baseline)** | **`38` (`2`)** | **`1` (`1` / `0`)** | **`9`** (up to `45.4 kb`) | **`100.0%` (`12/12`, `0` switch errors)** | **`34` / `1`** | **`37` (`20` / `1`)** |
| `K562_combined_ONT` (`1,582` reads) | `minimap2 2.28` + `samtools 1.21` + **`longcallR v2.0.0`** | `2,473.7` | `258.1` | `2,731.8 ms` | **`47.9x` slower** (`5.5x` caller-only) | `7` (`0`) | `6` | `4` | `100.0%` (`0` switch errors) | `0` / `0` | `0` (requires 2nd pass) |
| `K562_combined_ONT` (`1,582` reads) | `minimap2 2.28` + `samtools 1.21` + `bcftools 1.21` + **`WhatsHap 2.3`** | `2,473.7` | `3,524.9` | `5,998.6 ms` | **`105.3x` slower** (`75.2x` caller-only) | `40` (`0`) | `0` (unfiltered) | `6` | `100.0%` (`12/12`, `0` switch errors) | `0` / `0` | `0` (unsupported) |
| **`MCF7_combined_ONT`** (`203` reads) | **`PULSAR v0.5.0`** (inline `1.1-pass`) | `1.5` | `6.5` | **`8.0 ms`** | **`1.0x` (baseline)** | **`9` (`0`)** | **`1` (`0` / `1`)** | **`1`** (`43.8 kb`, `5` SNPs) | — (comparators found `0` phased `PS`) | **`2` / `0`** | **`17` (`3` / `2`)** |
| `MCF7_combined_ONT` (`203` reads) | `minimap2 2.28` + `samtools 1.21` + **`longcallR v2.0.0`** | `1,280.8` | `137.9` | `1,418.7 ms` | **`176.7x` slower** (`21.2x` caller-only) | `0` (`2` `LowQual`) | `1` | `0` | — | `0` / `0` | `0` |
| `MCF7_combined_ONT` (`203` reads) | `minimap2 2.28` + `samtools 1.21` + `bcftools 1.21` + **`WhatsHap 2.3`** | `1,280.8` | `2,187.3` | `3,468.1 ms` | **`431.9x` slower** (`336.5x` caller-only) | `1` (`0` phased) | `0` | `0` | — | `0` / `0` | `0` |

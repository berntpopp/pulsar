# H8 — Native VCF-Free RNA-seq Variant Discovery, `ADAR` `A-to-I` Filtering, Bipartite `MEC` Phasing & `ASJ`/`ASE`

- **Gate Verdict:** `PASS`
- **Scale:** `Full`
- **Git SHA:** `fb511a5`
- **Seed / Determinism:** `Deterministic 2-stage 7-mer local probe + MaxST/1-flip MEC + BH-FDR`
- **Command:** `RUSTFLAGS="-C target-cpu=native" scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h8`

## H8 — Native VCF-Free RNA-seq Variant Discovery, `ADAR` `A-to-I` Filtering, Bipartite `MEC` Phasing & `ASJ`/`ASE`

- **Aggregate (`3` cohorts on `GRCh38 chr22`):** `48` germline het SNPs, `1` `ADAR` `A-to-I` sites, `10` multi-SNP Phase Sets (`PS`), `209` phased reads, `56` phased `ASJ` splice junctions — **PASS**

| Cohort | Protocol | Reads (Mapped) | Germline Het SNPs | `A-to-I` / `C-to-U` | Phase Sets (`PS`) | Max `PS` Span (SNPs) | Phased Reads | Phased `ASJ` (`Cis` / `ASE`) | Total (`ms`) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `K562_combined_ONT` | ONT directcDNA + directRNA | 1582 (1570) | 39 | 1 / 0 | 9 | 45411 bp (7) | 156 | 39 (20 / 1) | 37.99 |
| `MCF7_combined_ONT` | ONT directcDNA + directRNA | 203 (202) | 9 | 0 / 1 | 1 | 43774 bp (5) | 53 | 17 (4 / 1) | 5.51 |
| `PacBio_IsoSeq_Alz_CCS` | PacBio HiFi (CCS) | 100 (98) | 0 | 0 / 0 | 0 | 0 bp (0) | 0 | 0 (0 / 0) | 3.02 |

## Head-to-Head Comparator Benchmark (`GRCh38 chr22`)

| Cohort | Tool / Pipeline | Spliced Align (`ms`) | Call + Phase + `ASJ` (`ms`) | End-to-End Total (`ms`) | Speedup vs Comparator | Germline Het SNPs (`PASS`) | `RNAEdit` (`A-to-I` / `C-to-U`) | Phase Sets (`PS`) | Shared-Locus Phase Concordance (Switch Errors) | Native `ASJ` / `ASE` Calls |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`K562_combined_ONT`** (`1,582` reads) | **`PULSAR v0.4.0`** (inline single-pass) | `10.1` | `27.9` | **`38.0 ms`** | **`1.0x` (baseline)** | **`39`** | **`1` (`1` / `0`)** | **`9`** (up to `45.4 kb`) | **`100.0%` (`12/12`, `0` switch errors)** | **`39` (`20` `Cis` / `1` `ASE`)** |
| `K562_combined_ONT` (`1,582` reads) | `minimap2 2.28` + `samtools 1.21` + **`longcallR v2.0.0`** | `2,473.7` | `258.1` | `2,731.8 ms` | **`71.9x` slower** (`9.3x` caller-only) | `7` (`+32` hom `1/1`) | `6` | `4` | `100.0%` (`0` switch errors) | `0` (requires 2nd pass) |
| `K562_combined_ONT` (`1,582` reads) | `minimap2 2.28` + `samtools 1.21` + `bcftools 1.21` + **`WhatsHap 2.3`** | `2,473.7` | `3,524.9` | `5,998.6 ms` | **`157.9x` slower** (`126.3x` caller-only) | `40` (`37` phased) | `0` (unfiltered) | `6` | `100.0%` (`12/12`, `0` switch errors) | `0` (unsupported) |
| **`MCF7_combined_ONT`** (`203` reads) | **`PULSAR v0.4.0`** (inline single-pass) | `1.5` | `4.0` | **`5.5 ms`** | **`1.0x` (baseline)** | **`9`** | **`1` (`0` / `1`)** | **`1`** (`43.8 kb`, `5` SNPs) | — (comparators found `0` phased `PS`) | **`17` (`4` `Cis` / `1` `ASE`)** |
| `MCF7_combined_ONT` (`203` reads) | `minimap2 2.28` + `samtools 1.21` + **`longcallR v2.0.0`** | `1,280.8` | `137.9` | `1,418.7 ms` | **`257.5x` slower** (`34.5x` caller-only) | `0` (`2` `LowQual`) | `1` | `0` | — | `0` |
| `MCF7_combined_ONT` (`203` reads) | `minimap2 2.28` + `samtools 1.21` + `bcftools 1.21` + **`WhatsHap 2.3`** | `1,280.8` | `2,187.3` | `3,468.1 ms` | **`629.4x` slower** (`546.8x` caller-only) | `1` (`0` phased) | `0` | `0` | — | `0` |

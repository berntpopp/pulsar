# PULSAR

<p align="center">
  <a href="https://github.com/berntpopp/PULSAR/actions/workflows/ci.yml"><img src="https://github.com/berntpopp/PULSAR/actions/workflows/ci.yml/badge.svg" alt="CI"></a>
  <a href="LICENSE"><img src="https://img.shields.io/badge/license-MIT-blue.svg" alt="License: MIT"></a>
  <a href="rust-toolchain.toml"><img src="https://img.shields.io/badge/rust-1.99.1-dea584?logo=rust&logoColor=white" alt="Rust 1.99.1"></a>
  <a href="https://github.com/berntpopp/PULSAR/releases/tag/v0.25.0"><img src="https://img.shields.io/badge/version-v0.25.0-informational" alt="Version v0.25.0"></a>
</p>

**PULSAR** is a clean-room, deterministic Rust RNA-seq aligner, quantifier, variant/phasing caller, and cohort outlier engine for short reads (`Illumina PE/SE`) and long reads (`ONT dRNA/cDNA`, `PacBio HiFi`). It produces coordinate-sorted BAMs, gene/exon counts, allele-specific expression, inline SNV/indel VCFs, RNA fusions, and zero-BAM aberrant-splicing (`splice-screen`) and expression-outlier (`outrider`) calls from a single binary.

> **Research software.** PULSAR is not a medical device and is not certified for clinical diagnostic use.

## Install

Download pre-built Linux tarballs (`generic`, `avx2`, `avx512`, `aarch64`) from [GitHub Releases](https://github.com/berntpopp/PULSAR/releases), or build from source with Rust `1.99.1` ([`rust-toolchain.toml`](rust-toolchain.toml)):

```bash
cargo build --release -p pulsar-cli
# Binary: target/release/pulsar
```

## Quick start

```bash
# 1. Build a compact .pidx v3 index (GRCh38 + GTF: ~5.24 GB on disk)
pulsar index --fasta GRCh38.fa --gtf gencode.v46.gtf --threads 16 -o grch38.pidx

# 2. Align short-read PE (for long reads, use --preset ont-cdna|ont-drna|hifi --long reads.fq.gz)
pulsar align --preset sr --fasta GRCh38.fa --gtf gencode.v46.gtf --index grch38.pidx \
  --pair sample_R1.fq.gz sample_R2.fq.gz --threads 16 \
  -o sample.bam --write-bai --out-counts sample.counts.tsv \
  --out-fraser sample.fraser.tsv --out-vcf sample.vcf --out-qc sample.qc.json

# 3. Run zero-BAM cohort aberrant-splicing and expression-outlier screens (N >= 25)
pulsar splice-screen -o splice_outliers.tsv s1=s1.fraser.tsv s2=s2.fraser.tsv ...
pulsar outrider      -o expr_outliers.tsv   s1=s1.counts.tsv s2=s2.counts.tsv ...
```

## Capabilities & Verified Highlights

| Command / Flag | Outputs |
|---|---|
| `pulsar index` | Dense `.pidx` v3 seed index with per-section CRC-32 and FASTA/GTF digests |
| `pulsar align` (`sr`, `ont-cdna`, `ont-drna`, `hifi`) | Coordinate-sorted BGZF `.bam` (+ native `--write-bai`), `.sam`, or `.pcrm` (`NH`, `NM`, `AS`, `HI`, `XS`, `HP`, `PS`) |
| `--out-counts`, `--out-exon-counts`, `--out-fraser`, `--out-ir`, `--out-dog` | Gene/exon counts, `TPM`/`CPM`, `ASE`, Intron-Jaccard splice tables, intron retention, DoG readthrough |
| `--out-vcf`, `--out-phased-vcf`, `--out-asj`, `--out-fusions`, `--out-bedgraph`, `--out-qc` | Inline SNV/indel VCF, `MEC`-phased long-read VCF + RNA-editing tags, ASJ, fusions, BedGraph, QC JSON |
| `pulsar splice-screen`, `pulsar outrider` | Cohort aberrant-splicing (`--null bb-ae`, opt-in `--gtf` gene aggregation) & expression outliers (`--null nb-ae`) |

- **Speed & footprint (`slurm-hpc` Cascadelake, 16T):** `GRCh38` 10M PE + VCF in `2:32–2:41` (`10.6–10.7 GiB` RSS); `GRCh38` ONT cDNA in `7:20` (`10.3 GiB` RSS); `N=100` `outrider` in `8.0 s` (`51.7x` faster than R `OUTRIDER`).
- **Measured accuracy:** High-precision inline variant calling on real `GIAB HG002` (`86.0%` Illumina PE, `97.9%` PacBio Kinnex, `61.6%` ONT dRNA; `0.0000` `whatshap` switch error) and `6/6` `SMN1`/`SMN2` paralog splicing cases called at Rank 1–2 (`0` control FPs).
- **Determinism & safety:** Thread-count-independent outputs (`1T == 4T`, `16T == 3T`), atomic `.partial` publishing with `RetryIo`, and workspace-wide `unsafe_code = "deny"` outside isolated SIMD, HugePage, and signal modules.

Full comparator tables, provenance, and limits: [`docs/benchmarks/current-release.md`](docs/benchmarks/current-release.md) · [`docs/known-limits.md`](docs/known-limits.md) · [`docs/intended-divergences.md`](docs/intended-divergences.md) · [`results/SUMMARY.md`](results/SUMMARY.md).

## Documentation

Start at the **[Documentation Hub (`docs/README.md`)](docs/README.md)**:

- **[CLI & Output Guide](docs/cli-guide.md)** — flags, `.pidx`, BAM/BAI, strandedness, ASE, fusions, cohort screens, exit codes
- **[Current Release Benchmarks](docs/benchmarks/current-release.md)** — `slurm-hpc` timings, RSS, and comparator tables (`STAR`, `HISAT2`, `minimap2`, `FRASER`, `OUTRIDER`)
- **[Known Limits](docs/known-limits.md)** & **[Intended Divergences](docs/intended-divergences.md)** — plain-English scope boundaries and dated output changes
- **[Golden Gate & Comparators](docs/golden-gate-and-comparators.md)** — Tier 0/1/2 regression gates and benchmark harness
- **[Architecture](ARCHITECTURE.md)** & **[Hypotheses](experiments/HYPOTHESES.md)** — 5-pillar systems blueprint and pre-registered validation ledger

## Community, Citation & License

- **Contributing:** Read [`CONTRIBUTING.md`](CONTRIBUTING.md) (clean-room rule, quality gates, and `(OUTPUT-CHANGING)` contract) and [`CODE_OF_CONDUCT.md`](CODE_OF_CONDUCT.md).
- **Security:** Report vulnerabilities privately via [`SECURITY.md`](SECURITY.md).
- **Citation:** See [`CITATION.cff`](CITATION.cff) (CFF v1.2.0).
- **License:** Licensed under the **[MIT License](LICENSE)**. External datasets fetched into `data/` remain governed by their upstream licenses in [`data_manifest.toml`](data_manifest.toml).

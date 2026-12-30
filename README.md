# pulsar

<p align="center">
  <a href="https://github.com/berntpopp/pulsar/actions/workflows/ci.yml"><img src="https://github.com/berntpopp/pulsar/actions/workflows/ci.yml/badge.svg" alt="CI"></a>
  <a href="LICENSE"><img src="https://img.shields.io/badge/license-MIT-blue.svg" alt="License: MIT"></a>
  <a href="rust-toolchain.toml"><img src="https://img.shields.io/badge/rust-1.99.1-dea584?logo=rust&logoColor=white" alt="Rust 1.99.1"></a>
  <a href="https://github.com/berntpopp/pulsar/releases/tag/v0.26.0"><img src="https://img.shields.io/badge/version-v0.26.0-informational" alt="Version v0.26.0"></a>
  <a href="docs/known-limits.md"><img src="https://img.shields.io/badge/use-research%20only-lightgrey" alt="Research use only"></a>
</p>

pulsar aligns short and long RNA-seq reads. In the same run it can count genes and exons, call variants and fusions, and write splice tables. Two cohort commands then find splicing and expression outliers from those tables, without re-reading BAMs. It supports short reads (Illumina PE/SE) and long reads (ONT direct RNA/cDNA, PacBio HiFi), and is developed alongside its companion simulator and scorer [`pulsar-sim`](https://github.com/berntpopp/pulsar-sim).

## Install

Download pre-built Linux tarballs (`generic`, `avx2`, `avx512`, `aarch64`) from [GitHub Releases](https://github.com/berntpopp/pulsar/releases), or build from source with Rust `1.99.1` ([`rust-toolchain.toml`](rust-toolchain.toml)):

```bash
cargo build --release -p pulsar-cli
# Binary: target/release/pulsar
```

## Quick start

```bash
# 1. Build a compact .pidx v3 index (GRCh38 + GTF: ~5.24 GB on disk)
pulsar index --fasta GRCh38.fa --gtf gencode.v46.gtf --threads 16 -o grch38.pidx

# 2. Align short-read PE (for long reads, use --preset ont-cdna|ont-drna|hifi --long reads.fq.gz)
#    Note: --out-vcf supports short reads up to 192 bp (omit it for 2x250 libraries).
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
| `pulsar align` (`sr`, `ont-cdna`, `ont-drna`, `hifi`) | Coordinate-sorted BGZF `.bam` (+ native `--write-bai`), `.sam`, or pulsar's own `.pcrm` (`--out-cram`, not standard CRAM); tags `NH`, `NM`, `AS`, `HI`, `XS`, `HP`, `PS` |
| `--out-counts`, `--out-exon-counts`, `--out-fraser`, `--out-ir`, `--out-dog` | Gene/exon counts, `TPM`/`CPM`, `ASE`, Intron-Jaccard splice tables, intron retention, DoG readthrough |
| `--out-vcf`, `--out-phased-vcf`, `--out-asj`, `--out-fusions`, `--out-bedgraph`, `--out-qc` | Inline SNV/indel VCF (`--call-preset balanced\|sensitive\|strict`), phased long-read VCF + RNA-editing tags, ASJ, fusions, BedGraph, QC JSON |
| `pulsar splice-screen`, `pulsar outrider` | Cohort aberrant-splicing (`--null bb-ae`, opt-in `--gtf` gene aggregation) & expression outliers (`--null nb-ae`) |

- **Full-depth human RNA-seq (`GIAB HG002`, 16 threads, Intel Xeon Cascadelake):**
  - **PacBio Kinnex (`5.00M` FLNC reads):** `11m14s` all-in-one (`12.4 GiB` RSS), `8.8×` faster than `minimap2 + bcftools + whatshap` (`98m27s`, `22.7 GiB`), with `DP >= 15` SNP F1 `0.904` (`96.6%` precision / `84.8%` recall; `DP >= 4`: `92.3%` / `59.8%` / `0.726` F1) and `0.03%` phasing switch error (`24,168` phased pairs, `8` switches vs `1.74%`).
  - **Illumina PE (`107.4M` pairs):** `34m53s` all-in-one (`12.5 GiB` RSS), `3.3×` faster and `2.5×` less RAM than `STAR + bcftools` (`114m40s`, `31.8 GiB`), with `DP >= 8` SNP F1 `0.621` (`55.1%` precision / `71.1%` recall; `DP >= 4`: `55.1%` / `43.0%` / `0.483` F1). Use `--call-preset sensitive` or run an external caller on `.bam` + `.bai` when maximum low-depth recall is required.
  - **ONT direct RNA (`7.01M` reads):** `9m27s` all-in-one (`12.5 GiB` RSS), `4.7×` faster than `minimap2 + bcftools + whatshap` (`44m42s`, `22.0 GiB`), cutting indel false positives by `98.5%` vs `v0.25.0` (`314` vs `20,839` at `DP >= 4`; `DP >= 15` SNP `25.1%` precision / `28.7%` recall, `0.36%` switch error).
- **Cohort screens & simulated paralogs:** On a simulated 100-sample `GRCh38` cohort ([`pulsar-sim`](https://github.com/berntpopp/pulsar-sim)), `outrider` finishes in `8.0 s` (`1.23 GiB`, `51.7×` faster than R `OUTRIDER` at `6m51s` / `2.38 GiB`; call sets differ: `1,026` vs `718`). On a simulated 40-sample `SMN1`/`SMN2` paralog cohort, `splice-screen` calls `6/6` splicing cases at Rank 1–2 with `0` control false positives.
- **Determinism & safety:** Output does not depend on thread count. Files appear only once complete, and `unsafe_code = "deny"` holds workspace-wide outside isolated SIMD, HugePage, and signal modules.

Full comparator tables, provenance, and limits: [`docs/benchmarks/current-release.md`](docs/benchmarks/current-release.md) · [`docs/known-limits.md`](docs/known-limits.md) · [`docs/intended-divergences.md`](docs/intended-divergences.md) · [`results/SUMMARY.md`](results/SUMMARY.md).

## Documentation

Start at the **[Documentation Hub (`docs/README.md`)](docs/README.md)**:

- **[CLI & Output Guide](docs/cli-guide.md)** — `index`, `align`, `.pidx`, BAM/BAI, strandedness, ASE, fusions, cohort screens, config, and exit codes
- **[Current Release Benchmarks](docs/benchmarks/current-release.md)** — full-depth `GIAB HG002`, held-out `HG001`, simulated truth, and comparator tables (`STAR`, `HISAT2`, `minimap2`, `bcftools`, `whatshap`, `OUTRIDER`)
- **[Known Limits](docs/known-limits.md)** & **[Intended Divergences](docs/intended-divergences.md)** — scope boundaries and dated output changes
- **[Golden Gate & Comparators](docs/golden-gate-and-comparators.md)** — Tier 0/1/2 regression gates and benchmark harness
- **[Architecture](ARCHITECTURE.md)** & **[Hypotheses](experiments/HYPOTHESES.md)** — 5-pillar systems blueprint and pre-registered validation ledger

## Community, Citation & License

- **Contributing:** Read [`CONTRIBUTING.md`](CONTRIBUTING.md) (clean-room rule, quality gates, and `(OUTPUT-CHANGING)` contract) and [`CODE_OF_CONDUCT.md`](CODE_OF_CONDUCT.md).
- **Security:** Report vulnerabilities privately via [`SECURITY.md`](SECURITY.md).
- **Citation:** See [`CITATION.cff`](CITATION.cff) (CFF v1.2.0).
- **License:** Licensed under the **[MIT License](LICENSE)**. External datasets fetched into `data/` remain governed by their upstream licenses in [`data_manifest.toml`](data_manifest.toml).

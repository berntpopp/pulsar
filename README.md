# pulsar

<p align="center">
  <a href="https://github.com/berntpopp/pulsar/actions/workflows/ci.yml"><img src="https://github.com/berntpopp/pulsar/actions/workflows/ci.yml/badge.svg" alt="CI"></a>
  <a href="LICENSE"><img src="https://img.shields.io/badge/license-MIT-blue" alt="License: MIT"></a>
  <a href="https://github.com/berntpopp/pulsar/releases/tag/v0.28.0"><img src="https://img.shields.io/badge/version-v0.28.0-informational" alt="Version v0.28.0"></a>
  <a href="#license-and-disclaimer"><img src="https://img.shields.io/badge/use-research%20only-lightgrey" alt="Research use only"></a>
</p>

**pulsar** is an RNA-seq aligner for Illumina, PacBio HiFi/Kinnex, and Oxford Nanopore (ONT) reads. In the same
run it can call variants and fusions, phase long reads, and write gene counts and splice tables. Two cohort
commands then use those tables to find splicing and expression outliers.

## What pulsar does

| | pulsar |
| --- | --- |
| **Input** | FASTQ: Illumina paired-end or single-end, ONT cDNA and direct RNA, PacBio HiFi/Kinnex |
| **Alignments** | Coordinate-sorted BAM with an optional BAI index, or SAM; JSON quality report |
| **Gene expression** | Gene counts with TPM and CPM; exon coverage and allele-specific expression for short reads |
| **Splicing** | Splice tables; also `SJ.out.tab`, intron retention, and readthrough for short reads |
| **Variants and fusions** | SNVs, short indels, and gene fusions; phasing and allele-specific junctions for long reads |
| **Cohorts** | `pulsar splice-screen` for splicing outliers and `pulsar outrider` for expression outliers |
| **Determinism** | Results are identical at any thread count |

## Benchmarks

<!-- BENCHMARKS:START -->
<!-- Generated from docs/benchmarks/benchmarks.toml by scripts/render_readme_benchmarks.py -->

Measured on one human sample, GIAB HG002, with 16 threads on Intel Xeon Cascade Lake nodes. Results are current as of v0.28.0; each pulsar row names the release that was measured. The [benchmark report](docs/benchmarks/current-release.md) has the methods and full results.

### Speed and memory

| Dataset | Pipeline | Total time | Peak RAM |
|---|---|---:|---:|
| PacBio Kinnex, 5.00M reads | **pulsar** v0.26.0 | **11m14s (8.8× faster)** | **12.4 GiB** |
| | `minimap2 + bcftools + whatshap` | 98m27s | 22.7 GiB |
| Illumina, 107.4M pairs | **pulsar** v0.27.0 | **17m30s (6.6× faster)** | **11.0 GiB** |
| | `STAR + bcftools` | 114m40s | 31.8 GiB |
| ONT direct RNA, 7.01M reads | **pulsar** v0.26.0 | **9m27s (4.7× faster)** | **12.5 GiB** |
| | `minimap2 + bcftools + whatshap` | 44m42s | 22.0 GiB |

Times cover alignment, variant calling, and (long reads) phasing. `bcftools` calling ran as a single process and `whatshap` on one thread. The Illumina runs come from separate sessions: the pulsar run had a node to itself, and the v0.26.0 run first compared with `STAR + bcftools` took 34m53s (3.3× faster).

### SNP accuracy

Precision / recall / F1 at sites with at least the given read depth (`DP`). Bold marks the higher F1.

| Dataset | Pipeline | `DP >= 4` | Higher depth |
|---|---|---:|---:|
| PacBio Kinnex | **pulsar** v0.26.0 | 92.3% / 59.8% / 0.726 | 96.6% / 84.8% / **0.904** (`DP >= 15`) |
| | `minimap2 + bcftools` | 74.8% / 83.9% / **0.791** | 79.7% / 96.1% / 0.871 (`DP >= 15`) |
| Illumina | **pulsar** v0.26.0 | 55.1% / 43.0% / 0.483 | 55.1% / 71.1% / **0.621** (`DP >= 8`) |
| | `STAR + bcftools` | 51.6% / 47.5% / **0.494** | 59.2% / 62.2% / 0.607 (`DP >= 8`) |
| ONT direct RNA | **pulsar** v0.28.0 | 43.8% / 26.6% / 0.331 | 42.0% / 37.0% / 0.393 (`DP >= 15`) |
| | `minimap2 + bcftools` | 40.4% / 31.6% / **0.355** | 38.2% / 43.0% / **0.404** (`DP >= 15`) |

Recall is measured within the regions each aligner covers, so the site sets differ slightly. RNA editing lowers Illumina precision for both pipelines. On Kinnex, the phasing switch error is 0.03% (8 of 24,168 pairs), against 1.74% (657 of 37,676) for `whatshap`.

### Simulated data

Measured with v0.22 to v0.27, mostly on reads and cohorts from [`pulsar-sim`](https://github.com/berntpopp/pulsar-sim), a simulator by the same author.

| Capability | Compared with | Result |
|---|---|---|
| Splice junctions | `STAR 2.7.11b` | Exact-position F1: Illumina 0.894 (`STAR` 0.920), ONT direct RNA 0.818, HiFi 0.693, ONT cDNA 0.534 |
| Gene counts | `STAR`, `featureCounts 2.1.1` | Illumina: 99.7% of fragments assigned (both comparators 96.8%) |
| Splicing outliers | `FRASER 2.6.1` | Same 110 calls, all correct; 0.98 s against 211.7 s (100 samples, 2,000 junctions) |
| Expression outliers | `OUTRIDER 1.28.1` | 752 against 749 calls (Jaccard 0.996) with matched settings; 4.2 s against 88.3 s (100 samples) |
| Gene fusions | `Arriba` (Illumina) | Recall / precision: Illumina 0.944 / 0.140 (`Arriba` 1.00 / 0.106), HiFi 1.00 / 0.375, ONT direct RNA 1.00 / 0.305, ONT cDNA 1.00 / 0.164 |
| Allele-specific expression | `GATK ASEReadCounter` | Illumina: precision 0.844 against 0.573, recall of allelic imbalance 0.750 against 0.917 |
<!-- BENCHMARKS:END -->

## Installation

**Prebuilt binaries.** The [Releases](https://github.com/berntpopp/pulsar/releases) page has Linux builds for
x86-64 (`generic`, `avx2`, `avx512`) and aarch64. If you are unsure which x86-64 build to use, take `generic`.

**From source.** Requires Rust 1.99.1, which [rustup](https://rustup.rs/) installs from `rust-toolchain.toml`.

```bash
git clone https://github.com/berntpopp/pulsar.git && cd pulsar
cargo build --release -p pulsar-cli
# Binary at target/release/pulsar
```

## Quick start

### 1. Build an index

Use a reference FASTA file and a matching GTF. For GRCh38, plan for about 12.5 GiB of RAM and 5.24 GB of disk.

```bash
pulsar index --fasta GRCh38.fa --gtf gencode.v46.gtf --threads 16 -o grch38.pidx
```

### 2. Align a sample

Short reads, with gene counts, a splice table, variant calls, and a QC report:

```bash
pulsar align --preset sr --fasta GRCh38.fa --gtf gencode.v46.gtf --index grch38.pidx \
  --pair sample_R1.fq.gz sample_R2.fq.gz --threads 16 -o sample.bam --write-bai \
  --out-counts sample.counts.tsv --out-fraser sample.fraser.tsv \
  --out-vcf sample.vcf --out-qc sample.qc.json
```

Omit `--out-vcf` if reads are longer than 192 bp. For long reads, set the preset to `hifi`, `ont-cdna`, or
`ont-drna`:

```bash
pulsar align --preset hifi --fasta GRCh38.fa --gtf gencode.v46.gtf --index grch38.pidx \
  --long reads.fq.gz --threads 16 -o sample.bam --write-bai \
  --out-phased-vcf sample.phased.vcf --out-asj sample.asj.tsv
```

### 3. Screen a cohort

Pass one table per sample. Both commands need at least 25 samples by default. The
[command-line guide](docs/cli-guide.md) describes all options and output files.

```bash
pulsar splice-screen -o splicing.tsv s1=s1.fraser.tsv s2=s2.fraser.tsv ...
pulsar outrider -o expression.tsv s1=s1.counts.tsv s2=s2.counts.tsv ...
```

## Known limits

Variant calling misses many variants at low read depth, and ONT direct RNA calls need extra care. The cohort
commands do not correct for batch effects. See [known limits](docs/known-limits.md) before you rely on the results.

## Documentation

| Page | Contents |
| --- | --- |
| [Command-line guide](docs/cli-guide.md) | Commands, options, output files, and exit codes |
| [Benchmark report](docs/benchmarks/current-release.md) | Speed, memory, and accuracy in detail |
| [Intended divergences](docs/intended-divergences.md) | Deliberate output changes and differences from other tools |
| [All documentation](docs/README.md) | Full index, including design and development pages |

## Crates

| Crate | Purpose |
| --- | --- |
| [`pulsar-core`](crates/pulsar-core/) | Alignment, splicing, variant calling, phasing, and cohort models, without file I/O |
| [`pulsar-io`](crates/pulsar-io/) | Readers and writers for FASTA, FASTQ, GTF, VCF, BAM, and index files |
| [`pulsar-eval`](crates/pulsar-eval/) | Alignment pipelines, benchmarks, and comparisons with other tools |
| [`pulsar-cli`](crates/pulsar-cli/) | The `pulsar` command |

## Contributing

Read [CONTRIBUTING.md](CONTRIBUTING.md) and the [code of conduct](CODE_OF_CONDUCT.md) first. Report security
problems privately, as described in [SECURITY.md](SECURITY.md).

## Citing pulsar

If you use pulsar in published work, cite the software and the version you used. [CITATION.cff](CITATION.cff) has
the citation metadata, which GitHub also shows under "Cite this repository".

## License and disclaimer

[MIT](LICENSE). External datasets keep their own licenses, listed in [`data_manifest.toml`](data_manifest.toml).

pulsar is for research use only. It is not a medical device and is not certified for clinical diagnostic use.

# pulsar

<p align="center">
  <a href="https://github.com/berntpopp/pulsar/actions/workflows/ci.yml"><img src="https://github.com/berntpopp/pulsar/actions/workflows/ci.yml/badge.svg" alt="CI"></a>
  <a href="LICENSE"><img src="https://img.shields.io/badge/license-MIT-blue" alt="License: MIT"></a>
  <a href="https://github.com/berntpopp/pulsar/releases/tag/v0.30.0"><img src="https://img.shields.io/badge/version-v0.30.0-informational" alt="Version v0.30.0"></a>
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

Measured on GIAB HG002 and, for ONT direct RNA, HG004 (v0.28.0, 16 threads on Intel Xeon Cascade Lake nodes). Per-benchmark run details and release provenance are in the [benchmark report](docs/benchmarks/current-release.md). Only the ONT SNP row was repeated for v0.29.0. The changes since v0.28.0 are measured in the [v0.29 audit](results/v029_audit.md) and the [v0.30 validation](results/v030_release_validation.md).

### Speed and memory

| Dataset | **pulsar** time | Comparator time | Speedup | **pulsar** RAM | Comparator RAM | Comparator |
|---|---:|---:|---:|---:|---:|---|
| PacBio Kinnex (5.00M reads) | **10m35s** | 98m27s | **9.3×** | **11.9 GiB** | 22.7 GiB | `minimap2 + bcftools + whatshap` |
| Illumina (107.4M pairs) | **17m30s** | 114m40s | **6.6×** | **11.0 GiB** | 31.8 GiB | `STAR + bcftools` |
| ONT direct RNA, HG004 (7.01M reads) | **9m27s** | 44m42s | **4.7×** | **12.0 GiB** | 22.0 GiB | `minimap2 + bcftools + whatshap` |

Times cover alignment, variant calling, and (long reads) phasing; `bcftools` ran as a single process and `whatshap` on one thread. Illumina runs were in separate sessions (the same-session pulsar run took 34m53s, 3.3× faster).

### SNP accuracy

F1 with `(Precision / Recall)` at higher depth, plus `DP >= 4` F1. Bold marks the higher F1.

| Dataset | **pulsar** F1 (Prec / Rec) | Comparator F1 (Prec / Rec) | **pulsar** `DP >= 4` | Comparator `DP >= 4` | Compared with |
|---|---:|---:|---:|---:|---|
| PacBio Kinnex (`DP >= 15`) | **0.904** (96.6% / 84.8%) | 0.871 (79.7% / 96.1%) | 0.726 | **0.791** | `minimap2 + bcftools` |
| Illumina (`DP >= 8`) | **0.621** (55.1% / 71.1%) | 0.607 (59.2% / 62.2%) | 0.483 | **0.494** | `STAR + bcftools` |
| ONT direct RNA, HG004, v0.29.0 (`DP >= 15`) | **0.662** (70.0% / 62.7%) | 0.628 (59.3% / 66.9%) | **0.544** | 0.537 | `minimap2 + bcftools` |

Recall is measured within each aligner's covered regions, so site sets differ slightly. RNA editing lowers Illumina precision for both pipelines. For ONT, pulsar's `RNA_EDIT` calls are left out; `bcftools` has no such filter, and giving it one does not raise its F1. GIAB labels the ONT file HG002, but the genotypes of its reads match HG004; earlier releases scored it against the wrong truth ([details](results/giab_ont_labels.md)). Kinnex phasing switch error: 0.04% (10/24,211 pairs) vs 1.74% (657/37,676) for `whatshap`.

### Simulated data

Evaluated on reads and cohorts from [`pulsar-sim`](https://github.com/berntpopp/pulsar-sim) (v0.28.0), a companion simulator by the same author. Bold marks the stronger score.

| Capability | Metric | **pulsar** | Comparator | Compared with |
|---|---|---:|---:|---|
| Splice junctions (Illumina) | Exact-position F1 | 0.894 | **0.920** | `STAR 2.7.11b` |
| Gene counts (Illumina) | Fragments assigned | **99.7%** | 96.8% | `STAR`, `featureCounts 2.1.1` |
| Splicing outliers (N=100) | Correct calls · time | **110/110 · 1.01 s** | 110/110 · 218.7 s | `FRASER 2.6.1` |
| Expression outliers (N=100) | Calls (Jaccard 0.996) · time | **752 · 4.2 s** | 749 · 88.3 s | `OUTRIDER 1.28.1` |
| Gene fusions (Illumina) | Recall / precision | 0.944 / **0.140** | **1.00** / 0.106 | `Arriba` |
| Allele-specific expression (Illumina) | Precision / recall | **0.844** / 0.750 | 0.573 / **0.917** | `GATK ASEReadCounter` |

Long-read simulated scores (no comparator): splice-junction F1 `0.818` (ONT direct RNA), `0.693` (HiFi), `0.534` (ONT cDNA); fusion recall / precision `1.00 / 0.375` (HiFi), `1.00 / 0.305` (ONT direct RNA), `1.00 / 0.164` (ONT cDNA). The junction scores come from a 34 kb simulated genome with chimeric molecules. Both parts of a chimera often fit one gene there and are joined by a false intron, which lowers the ONT cDNA and HiFi scores most.
<!-- BENCHMARKS:END -->

## Installation

**Prebuilt binaries.** The [Releases](https://github.com/berntpopp/pulsar/releases) page has Linux builds for
x86-64 (`generic`, `avx2`, `avx512`) and aarch64. If you are unsure which x86-64 build to use, take `generic`.
Releases from v0.30.0 on need glibc 2.28 or newer (RHEL/Rocky 8, Debian 10, Ubuntu 20.04). v0.29.0 needs glibc 2.39
on aarch64 and 2.34 on x86-64, where it prints a harmless `weak version` notice below 2.39.

**From source.** Requires Rust 1.99.1, which [rustup](https://rustup.rs/) installs from `rust-toolchain.toml`.

```bash
git clone https://github.com/berntpopp/pulsar.git && cd pulsar
RUSTFLAGS="-C target-feature=+sse4.2 -C llvm-args=-x86-branches-within-32B-boundaries" \
  cargo build --release --locked -p pulsar-cli
# Binary at target/release/pulsar
```

The flags save CPU time on some Intel processors (measured on Cascade Lake) and do not change the results. On aarch64, leave
out the `RUSTFLAGS` line.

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

## Use with other tools

Many tools read pulsar's BAM files and tables, among them featureCounts, FRASER, rMATS, and GATK. **Arriba and STAR-Fusion do
not work with them: Arriba reports 0 fusions and gives no error.** Use `--out-fusions` instead. The command-line guide lists
[which tools were tested](docs/cli-guide.md#using-the-output-with-other-tools).

## Known limits

Default calling favors precision (`DP >= 8`) and misses low-depth variants (`DP 4–7`); use `--call-preset sensitive`
for higher recall, `--fusion-min-reads` to tune fusion sensitivity, and `--gene-panel` / `--panel` for low-coverage
or high-outlier probands. ONT direct RNA variant calls need extra care, and cohort commands do not correct for
batch effects. See [known limits](docs/known-limits.md) before you rely on the results.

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

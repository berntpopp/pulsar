# pulsar

<p align="center">
  <a href="https://github.com/berntpopp/pulsar/actions/workflows/ci.yml"><img src="https://github.com/berntpopp/pulsar/actions/workflows/ci.yml/badge.svg" alt="CI"></a>
  <a href="LICENSE"><img src="https://img.shields.io/badge/license-MIT-blue.svg" alt="License: MIT"></a>
  <a href="rust-toolchain.toml"><img src="https://img.shields.io/badge/rust-1.99.1-dea584?logo=rust&logoColor=white" alt="Rust 1.99.1"></a>
  <a href="https://github.com/berntpopp/pulsar/releases/tag/v0.27.0"><img src="https://img.shields.io/badge/version-v0.27.0-informational" alt="Version v0.27.0"></a>
  <a href="docs/known-limits.md"><img src="https://img.shields.io/badge/use-research%20only-lightgrey" alt="Research use only"></a>
</p>

pulsar aligns short and long RNA-seq reads. In the same run, it can also call variants and fusions, phase long reads, and write gene counts and splice tables for short reads. Two cohort commands then use those tables to find splicing and expression outliers, without re-reading BAM files.

A typical RNA-seq analysis chains an aligner, a variant caller, a phasing tool, and separate outlier packages. pulsar covers these steps with one binary and one index. On three full-depth human datasets, it finished 4.7–8.8× faster than the multi-tool pipelines we tested. Variant-calling accuracy depends on the platform and read depth, so see [Benchmarks](#benchmarks) before you rely on the built-in calls.

pulsar supports Illumina paired-end and single-end reads, Oxford Nanopore (ONT) cDNA and direct RNA, and PacBio HiFi/Kinnex.

## Install

Download a Linux build from [GitHub Releases](https://github.com/berntpopp/pulsar/releases). Builds are available for x86-64 (`generic`, `avx2`, `avx512`) and `aarch64`. If you are unsure which x86-64 build your CPU supports, use `generic`.

To build from source, use Rust `1.99.1` (pinned in [`rust-toolchain.toml`](rust-toolchain.toml)):

```bash
git clone https://github.com/berntpopp/pulsar.git
cd pulsar
cargo build --release -p pulsar-cli
# Binary: target/release/pulsar
```

In our benchmarks, building a GRCh38 index and aligning full-depth human samples each used about 12.5 GiB of RAM. The index takes about 5.24 GB on disk.

## Quick start

**1. Build an index.** You need a reference FASTA and a matching GTF.

```bash
pulsar index --fasta GRCh38.fa --gtf gencode.v46.gtf --threads 16 -o grch38.pidx
```

**2. Align a short-read sample.** This also writes gene counts, a splice table, variant calls, and a QC report.

```bash
pulsar align --preset sr --fasta GRCh38.fa --gtf gencode.v46.gtf --index grch38.pidx \
  --pair sample_R1.fq.gz sample_R2.fq.gz --threads 16 \
  -o sample.bam --write-bai --out-counts sample.counts.tsv \
  --out-fraser sample.fraser.tsv --out-vcf sample.vcf --out-qc sample.qc.json
```

`--out-vcf` supports short reads up to 192 bp. Omit it for 2×250 libraries.

For long reads, choose `ont-cdna`, `ont-drna`, or `hifi`:

```bash
pulsar align --preset hifi --fasta GRCh38.fa --gtf gencode.v46.gtf --index grch38.pidx \
  --long reads.fq.gz --threads 16 \
  -o sample.bam --write-bai --out-phased-vcf sample.phased.vcf --out-asj sample.asj.tsv
```

**3. Screen a cohort for outliers.** Pass one table per sample. By default, both commands require at least 25 samples.

```bash
pulsar splice-screen -o splice_outliers.tsv s1=s1.fraser.tsv s2=s2.fraser.tsv ...
pulsar outrider      -o expr_outliers.tsv   s1=s1.counts.tsv s2=s2.counts.tsv ...
```

With 25–99 samples, `splice-screen` ranks the strongest events in each sample. With 100 or more, it reports calls that pass a false discovery rate (FDR) threshold.

The [CLI and output guide](docs/cli-guide.md) describes every option. It follows the `main` branch, so some options may not be in the latest tagged release.

## What pulsar produces

| Task | Command or option | Reads | Output |
|---|---|---|---|
| Build an index | `pulsar index` | – | `.pidx` v3 index with checksums and FASTA/GTF digests |
| Align reads | `pulsar align -o` | Short, long | Coordinate-sorted `.bam`, or `.sam`; add `--write-bai` for a BAM index |
| Save compressed alignments | `--out-cram` | Short | pulsar's own `.pcrm` format, **not standard CRAM** |
| Count genes and exons | `--out-counts`, `--out-exon-counts` | Short, long (`--out-counts`) | Counts, `TPM`/`CPM` (`--include-zero-genes` opt-in), and optional allele-specific expression |
| Measure splicing | `--out-fraser`, `--out-sj`, `--out-ir`, `--out-dog` | Short, long (`--out-fraser`) | Intron-Jaccard splice table, STAR 9-col `SJ.out.tab` (SR), intron retention, and readthrough |
| Call variants | `--out-vcf` | Short | SNVs and 1–15 bp indels |
| Call and phase variants | `--out-phased-vcf` | Long | Phased SNVs and indels, with RNA-editing annotation |
| Find allele-specific junctions | `--out-asj` | Long | Junction use per haplotype |
| Find gene fusions | `--out-fusions` | Short, long | Fusion table with `split_reads` and `discordant_pairs` counts |
| Report coverage and QC | `--out-bedgraph`, `--out-qc` | Short, long (`--out-qc`) | BedGraph (SR) and JSON QC |
| Screen for splicing outliers | `pulsar splice-screen` | Cohort tables | Aberrant splicing (`--null bb-ae`); `--gtf` for gene level, `--gene-panel` for low-coverage targets, `--samplesheet` |
| Screen for expression outliers | `pulsar outrider` | Cohort tables | Expression outliers (`--null nb-ae`, default `--fdr-method by`); `--panel` and `--samplesheet` |

This table describes v0.27.0. Alignments can carry the tags `NH`, `NM`, `AS`, `HI`, `XS`, `HP`, and `PS`. To trade variant precision against recall, set `--call-preset` to `balanced` (default), `sensitive`, or `strict`. Use `--tmp-dir` to route unlinked scratch spills to fast local storage.

**Reproducible output.** Results do not depend on the number of threads. Output files appear under their final names only once they are complete.

**Memory safety.** The workspace denies `unsafe` Rust by default. Exceptions are limited to isolated SIMD, huge-page, and signal-handling modules.

## Benchmarks

<!-- BENCHMARKS:START -->
<!-- Generated from docs/benchmarks/benchmarks.toml by scripts/render_readme_benchmarks.py -->

Measured on GIAB HG002 (v0.27.0, 16 threads on Intel Xeon Cascade Lake cluster nodes).

### Speed and memory

| Dataset | Pipeline | Total time | Peak RAM |
|---|---|---:|---:|
| PacBio Kinnex, 5.00M reads | **pulsar** | **11m14s (8.8× faster)** | **12.4 GiB** |
| | `minimap2 + bcftools + whatshap` | 98m27s | 22.7 GiB |
| Illumina, 107.4M pairs | **pulsar** | **17m30s (6.6× faster)** | **11.0 GiB (2.9× less)** |
| | `STAR + bcftools` | 114m40s | 31.8 GiB |
| ONT direct RNA, 7.01M reads | **pulsar** | **9m27s (4.7× faster)** | **12.5 GiB** |
| | `minimap2 + bcftools + whatshap` | 44m42s | 22.0 GiB |

All aligners used 16 threads; `bcftools` calling ran as a single process and `whatshap` ran on one thread. Illumina `v0.27.0` timing (`17m30s`, `-17.5%` wall and `-10.2%` CPU vs `v0.26.0` on the same exclusive node) covers alignment, BAM+BAI, VCF, gene counts, and splice tables (`STAR` alignment alone took `29m05s`). On `main` (`v0.28` dev), AVX2 `i16x16` banded NW cuts Kinnex CPU another `-18.9%` (`-11.2%` wall) and ONT dRNA CPU `-12.0%` (`-6.2%` wall), while `MaxThr` stays `<= 21` and `Sha256Writer` stall drops `-98.8%`.

### SNP accuracy

Precision / recall / F1 at sites with at least the given read depth (`DP`).

| Dataset | Pipeline | `DP >= 4` | Higher depth |
|---|---|---:|---:|
| PacBio Kinnex | pulsar | 92.3% / 59.8% / 0.726 | 96.6% / 84.8% / **0.904** (`DP >= 15`) |
| | `minimap2 + bcftools` | 74.8% / 83.9% / **0.791** | 79.7% / 96.1% / 0.871 (`DP >= 15`) |
| Illumina | pulsar | 55.1% / 43.0% / 0.483 | 55.1% / 71.1% / **0.621** (`DP >= 8`) |
| | `STAR + bcftools` | 51.6% / 47.5% / **0.494** | 59.2% / 62.2% / 0.607 (`DP >= 8`) |
| ONT direct RNA | pulsar | 43.8% / 26.6% / 0.331 | 42.0% / 37.0% / 0.393 (`DP >= 15`) |
| | `minimap2 + bcftools` | 40.4% / 31.6% / **0.355** | 38.2% / 43.0% / **0.404** (`DP >= 15`) |

Recall is measured within the regions each aligner covers, so evaluated site sets differ slightly. ONT direct RNA reflects the decoupled 2-bit QUAL caller on `main` (`v0.28` dev).

- **Kinnex:** higher precision than `minimap2 + bcftools`, lower low-depth recall; phasing switch error `0.03%` (`8/24,168` pairs) vs `1.74%` for `whatshap` (`657/37,676`).
- **Illumina:** similar SNP F1 to `STAR + bcftools` (plus `-35` to `-43` fewer indel FPs with `0` TP loss on `main`); biological RNA editing lowers precision for both. On a `1M`-pair subset, `HISAT2 + bcftools` used less RAM and had higher recall.
- **ONT direct RNA:** decoupled 2-bit QUAL calling lifts `HG002` `DP >= 15` F1 from `0.268` to `0.393` (higher precision than `minimap2 + bcftools`, `42.0%` vs `38.2%`, `6.7×` fewer indel FPs `320` vs `2,136`, `0.25%` switch error across `408` pairs) and beats `minimap2 + bcftools` on held-out `HG001` `150k` (`545` TP / `52.6%` prec / `0.283` F1 vs `487` / `26.1%` / `0.211`).

### Splicing, expression outliers, fusions, and allele-specific analysis (simulated)

Evaluated on ground-truth cohorts from [`pulsar-sim`](https://github.com/berntpopp/pulsar-sim), a companion simulator and scorer by the same author.

| Capability | Benchmark | Result |
|---|---|---|
| Splice junctions (`--out-sj`) | `matched_40k` (`40k` reads/platform) & `HG002` vs `STAR 2.7.11b` | 0-bp jx F1: SR `0.894` (`STAR` `0.920`; pulsar `map_f1 0.998` vs `0.992`), ONT dRNA `0.818`, HiFi `0.693`, ONT cDNA `0.534`; `HG002` `--out-sj` vs `STAR`: `100%` motif/annot agreement, Spearman `0.988` |
| Gene counts (`--out-counts`) | `matched_40k` SR vs `STAR` / `featureCounts 2.1.1`; LR `TPM = CPM` | SR `99.7%` recovery (`r = 0.999999` vs truth; `r = 0.999991` vs `STAR`/`featureCounts`); HiFi/dRNA/cDNA `r >= 0.999998` (`score-counts`) with exact `TPM = CPM` (`max diff = 0.0`) |
| Splicing outliers (`splice-screen`) | `N=100` vs `FRASER 2.6.1`, `--gene-panel` (`k=8..18`), `k=0` IR, `SMN1/2` | `0.98 s` vs `211.7 s` for `FRASER 2.6.1` (`216.7×` faster, `1.000` Jaccard, `10/10` `k=0` IR); `--gene-panel` rescues `10/10` `k=8..18` (`0` FP, `main` byte-identical); `SMN1/2` `6/6` (`0/32` FPs); GRCh38 `N=100` `1m12s` (`4.7 GiB`) |
| Expression outliers (`outrider`) | `N=100` (`BY` default) & `--panel` proband protection vs `R OUTRIDER 1.28.1` | `4.2 s` vs `88.3 s` (`20.9×` faster, `752` vs `749`, Jaccard `0.996`); `--panel` (`MANY_OUTLIERS_KEPT`) rescues `141/150` proband outliers (`F1 0.963` vs `0.000` unpaneled, `R 0.962` in `28.6 s`) |
| Gene fusions (`--out-fusions`) | Paralog-adjacent stress & B7 multi-platform cohort (`min_reads = 2`) | Stress `1.00` prec / `1.00` rec (`1/1`); B7 SR rec `0.944` / prec `0.140` (`Arriba` `1.00` / `0.106`), HiFi `1.00` / `0.375`, ONT dRNA `1.00` / `0.305`, ONT cDNA `1.00` / `0.164` |
| Allele-specific splicing & expression | `matched_40k` `--out-asj` & `20%`-imbalanced / B7 `N=100` ASE | ASJ F1: HiFi `0.978`, ONT dRNA `0.923`, ONT cDNA `0.853`; ASE power `4/4` (`0/16` null FPs); B7 panel prec `0.844` vs `GATK` `0.573` (VCF-free `0.800`) |

See [`docs/benchmarks/benchmarks.toml`](docs/benchmarks/benchmarks.toml) for the structured data, the [full benchmark report](docs/benchmarks/current-release.md) for methods and tool versions, and the [results summary](results/SUMMARY.md) for earlier releases.
<!-- BENCHMARKS:END -->

## Known limits

- **Low-depth variants:** The default caller misses many. Use `--call-preset sensitive`, or run a dedicated caller on the `.bam` and `.bai` files.
- **ONT direct RNA:** Treat variant calls, especially indels, with caution.
- **Short reads over 192 bp:** `--out-vcf`, `--out-cram`, and `--ase-from-calls` without `--vcf` do not support them.
- **Small cohorts:** P-values are not calibrated below 25 samples.
- **Batch effects:** The cohort screens do not correct for differences in tissue or library protocol.
- **Compressed output:** `samtools`, IGV, and GATK cannot read `.pcrm`. Use BAM instead.

See [Known limits](docs/known-limits.md) for the full list and [Intended divergences](docs/intended-divergences.md) for deliberate differences from other tools and earlier releases.

## Documentation

The [documentation index](docs/README.md) lists every guide.

- [CLI and output guide](docs/cli-guide.md): commands, options, output columns, configuration, and exit codes
- [Benchmarks](docs/benchmarks/current-release.md): speed, memory, and accuracy for the current release
- [Regression tests and comparators](docs/golden-gate-and-comparators.md): how we check each change
- [Architecture](ARCHITECTURE.md): design and algorithms
- [Hypotheses](experiments/HYPOTHESES.md): performance and accuracy targets set before testing
- [Changelog](CHANGELOG.md): release history

## Disclaimer

pulsar is research software. It is not a medical device and is not validated or certified for clinical diagnostic use.

## Contributing

Read [`CONTRIBUTING.md`](CONTRIBUTING.md) before you open a pull request. It covers the clean-room rule, quality checks, and how to declare changes to output. Everyone taking part follows the [code of conduct](CODE_OF_CONDUCT.md). Report security problems privately, as described in [`SECURITY.md`](SECURITY.md).

## Citation

If you use pulsar in your research, cite the version you used. [`CITATION.cff`](CITATION.cff) contains the citation metadata.

```bibtex
@software{popp_pulsar_2026,
  author  = {Popp, Bernt},
  title   = {pulsar: variant-aware and inline splicing RNA-seq aligner},
  year    = {2026},
  version = {0.27.0},
  url     = {https://github.com/berntpopp/pulsar}
}
```

## License

pulsar is available under the [MIT License](LICENSE). External datasets keep their own licenses, listed in [`data_manifest.toml`](data_manifest.toml).

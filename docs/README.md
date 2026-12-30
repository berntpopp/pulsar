# pulsar documentation

pulsar aligns short and long RNA-seq reads and screens cohorts for splicing and expression outliers. To install it and run your first sample, start with the [project README](../README.md).

## Find what you need

| I want to… | Read |
|---|---|
| Install pulsar and run a sample | [Project README](../README.md) |
| Look up an option, output column, or exit code | [CLI and output guide](cli-guide.md) |
| Check whether pulsar suits my data | [Known limits](known-limits.md) |
| Compare speed, memory, and accuracy | [Benchmark report](benchmarks/current-release.md) |
| Understand why results differ from another tool or release | [Intended divergences](intended-divergences.md) |

## Use pulsar

- **[CLI and output guide](cli-guide.md):** `index`, `align`, `splice-screen`, and `outrider`, including BAM output, library strandedness, gene and exon counts, allele-specific expression, fusions, configuration, and exit codes. The guide follows the `main` branch.
- **[Known limits](known-limits.md):** unsupported inputs, edge cases, and situations where results need extra care.
- **[Intended divergences](intended-divergences.md):** deliberate output changes between releases and differences from other tools.

## Check the evidence

- **[Benchmark report](benchmarks/current-release.md):** runtime, peak memory, and accuracy on Intel Xeon Cascade Lake cluster nodes. It covers real human data (GIAB HG002, held-out HG001, and SG-NEx) and data simulated with [`pulsar-sim`](https://github.com/berntpopp/pulsar-sim). Comparators include `STAR`, `HISAT2`, `minimap2`, `bcftools`, `whatshap`, and `OUTRIDER`.
- **[Regression tests and comparators](golden-gate-and-comparators.md):** the checks run on each change and before a release, and the benchmark format.
- **[Results summary](../results/SUMMARY.md):** results from the current and earlier releases.
- **[Hypotheses](../experiments/HYPOTHESES.md):** performance and accuracy targets set before testing.
- **[Dataset manifest](../data_manifest.toml):** sources, SHA-256 checksums, and licenses of the public datasets.

## Develop pulsar

- **[Contributing](../CONTRIBUTING.md):** the clean-room rule, quality checks, and how to declare a change to output.
- **[Architecture](../ARCHITECTURE.md):** design, algorithms, and mathematical specifications.
- **[Repository rules](../AGENTS.md):** coding, testing, and safety rules for contributors and coding agents.
- **[Changelog](../CHANGELOG.md):** release history.
- **[Code of conduct](../CODE_OF_CONDUCT.md)** and **[security policy](../SECURITY.md):** community standards and private vulnerability reporting.
- **[License](../LICENSE):** MIT.

### Code layout

The workspace has four crates. Each depends only on crates above it in this table.

| Crate | Purpose |
|---|---|
| `pulsar-core` | Indexing, alignment, splicing, variant calling, phasing, and cohort models; no file access |
| `pulsar-io` | Reading and writing FASTA, FASTQ, GTF, VCF, BAM, and `.pidx` files |
| `pulsar-eval` | Benchmarks and comparisons with other tools |
| `pulsar-cli` | The `pulsar` binary: `index`, `align`, `splice-screen`, `outrider`, `smoke`, `bench`, and `ga4gh-header` |

The workspace denies `unsafe` Rust by default (see [`Cargo.toml`](../Cargo.toml)). Exceptions are limited to SIMD, huge-page and memory-mapping, and signal-cleanup modules. Each `unsafe` block documents why it is safe, and tests compare every SIMD routine with a scalar version.

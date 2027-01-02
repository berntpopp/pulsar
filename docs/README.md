# Documentation

These pages describe pulsar v0.30.1. For an overview and quick start, see the project [README](../README.md).

## User guide

| Page | Contents |
| --- | --- |
| [Command-line guide](cli-guide.md) | Commands, options, output files, configuration, and exit codes |
| [Compatibility](compatibility.md) | Files in STAR's formats: what was tested, and known differences |
| [Known limits](known-limits.md) | Unsupported inputs, error modes, and cohort requirements |
| [Intended divergences](intended-divergences.md) | Deliberate output changes between releases, and differences from other tools |

## Benchmarks

| Page | Contents |
| --- | --- |
| [Benchmark report](benchmarks/current-release.md) | Speed, memory, and accuracy, with methods and tool versions |
| [Benchmark data](benchmarks/benchmarks.toml) | The numbers shown in the README |
| [Results summary](../results/SUMMARY.md) | Generated summary of v0.26.0 and earlier validation runs |
| [Hypotheses](../experiments/HYPOTHESES.md) | Performance and accuracy targets set before testing |
| [Dataset manifest](../data_manifest.toml) | Sources, checksums, and licenses of the public datasets |

## Design and development

| Page | Contents |
| --- | --- |
| [Architecture](../ARCHITECTURE.md) | Design, algorithms, and mathematical specifications |
| [Regression tests and comparators](golden-gate-and-comparators.md) | Checks run on each change and before a release |
| [Contributing](../CONTRIBUTING.md) | How to propose a change |
| [Agent guidelines](../AGENTS.md) | Engineering rules that every code change must follow |
| [Changelog](../CHANGELOG.md) | Release history |
| [Security policy](../SECURITY.md) | Reporting vulnerabilities |

The [README](../README.md#crates) lists the four crates. `pulsar-core` depends on none of the others, and each of
`pulsar-io`, `pulsar-eval`, and `pulsar-cli` depends only on the crates before it. `unsafe` Rust is denied by
default; the exceptions are isolated modules for SIMD, huge pages, and signal handling.

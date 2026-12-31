# Regression tests and comparators

[← Documentation index](README.md)

This page is for contributors. It describes how pulsar detects unintended output changes and how it is compared
with other tools.

## Regression checks

| Check | When it runs | What it verifies | Typical time |
| --- | --- | --- | --- |
| **Golden gate** (`scripts/golden_gate.sh`) | Every pull request and push to `main`; every release binary | Outputs match the committed record counts and SHA-256 digests | < 90 s |
| **Output-change contract** (`scripts/admission.sh`) | Every pull request and push to `main` | A change to the digests is declared and documented | < 15 s |
| **Whole-genome comparison** (`scripts/cluster/regress/run.sh`) | By hand on a Slurm cluster, before a release or for an output change | Two pulsar binaries give identical output on large inputs | About 15 min |

### Golden gate

The gate runs `index`, `align` (all presets and outputs), `splice-screen`, and `outrider` at 1 and 4 threads. It
fails if:

- a command fails or an output has no records
- the results at 1 and 4 threads differ
- aligning with a prebuilt index differs from aligning with the FASTA and GTF files
- a digest differs from `fixtures/golden/manifest.tsv`
- a planted fusion or cohort outlier is not found at its position

Inputs are small simulated reads in `fixtures/golden/` (under 150 KiB) and data that `scripts/golden_data.py`
generates during the run. The gate detects changes; it does not measure accuracy.

The release workflow runs the gate on every binary it publishes. If the runner's CPU does not support AVX-512, the
`avx512` binary is published untested and the workflow prints a warning.

### Declaring an output change

If a pull request changes `fixtures/golden/manifest.tsv` on purpose:

1. Run `scripts/golden_gate.sh --update`.
2. Add an entry to [Intended divergences](intended-divergences.md) with the reason, the affected outputs, and the
   measured effect.
3. Put `(OUTPUT-CHANGING)` in the pull request title, or in a commit subject for a direct push.

If the change adds or removes a limitation, also update [Known limits](known-limits.md).

### Whole-genome comparison

```bash
scripts/cluster/regress/run.sh <old-pulsar-binary> <new-pulsar-binary> <label> [cell ...]
```

The default run covers 21 cases: short and long reads, two-pass, SAM and PCRM output, index builds, a cohort, the
smoke tests, and 16 against 3 threads. Results are written to `verdict.tsv`.

## Comparisons with other tools

Other tools are run only as black boxes. pulsar is written from published specifications and contains no code from
them.

| Area | pulsar | Compared with | Data |
| --- | --- | --- | --- |
| Short-read alignment | `align --preset sr` | `STAR 2.7.11b`, `HISAT2 2.2.1` | GIAB HG002, simulated reads |
| Long-read alignment | `align --long` | `minimap2 2.31-r1302` | GIAB HG002 and HG001 |
| Variants | `--out-vcf`, `--out-phased-vcf` | `bcftools 1.21`, scored with `hap.py` | GIAB HG002 and HG001 |
| Phasing | `--out-phased-vcf` | `whatshap` | GIAB HG002 |
| Gene counts | `--out-counts` | `STAR`, `featureCounts 2.1.1` | Simulated reads |
| Allele-specific expression | `--out-counts` | `GATK ASEReadCounter` | Simulated cohort |
| Fusions | `--out-fusions` | `Arriba` | Simulated cohort |
| Splicing outliers | `splice-screen` | `FRASER 2.6.1` | Simulated cohort |
| Expression outliers | `outrider` | `OUTRIDER 1.28.1` | Simulated cohort |

Results are in the [benchmark report](benchmarks/current-release.md).

### Running a comparison

`scripts/cluster/bench_comparators.py --spec run_spec.json --out report.json` runs each tool and writes one JSON
record per run:

- **`sizing`:** `dataset`, `tool`, `tool_version`, `cpu_model`, `threads`, `wall_s`, `cpu_s`, `max_rss_mib`,
  `work_disk_mib`, `reads_per_s`, `exit_code`, `git_sha`, and `seed`
- **`accuracy`:** the JSON output of the scorer, for example `pulsar-sim score`

`scripts/render_comparator_report.py` turns these records into a Markdown table and an optional figure. The current
benchmark report is written by hand, so do not render over it.

[`pulsar-sim`](https://github.com/berntpopp/pulsar-sim) v0.2.9 reads the `--out-fraser`, `--out-counts`,
`--out-fusions`, `splice-screen`, and `outrider` tables directly. `crates/pulsar-cli/tests/sim_contract_test.rs`
checks this.

### Updating the README benchmarks

Edit [`benchmarks.toml`](benchmarks/benchmarks.toml), then run `python3 scripts/render_readme_benchmarks.py`.
`scripts/check.sh full` fails if the README and the data file differ.

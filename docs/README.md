# pulsar Documentation

Guides, benchmarks, and known limits for pulsar. For installation and a 3-command quick start, see [`README.md`](../README.md).

## Usage & CLI

- **[CLI & Output Guide](cli-guide.md)** — `index`, `align`, `.pidx` v3 indexes, coordinate-sorted BAM/BAI, strandedness, gene/exon quantification, ASE, RNA fusions, `splice-screen`, `outrider`, layered config, and exit codes.

## Benchmarks & Validation

- **[Current Release Benchmark Report](benchmarks/current-release.md)** — `slurm-hpc` Cascadelake runtime, peak RSS, simulated [`pulsar-sim`](https://github.com/berntpopp/pulsar-sim) accuracy, and head-to-head real human (`GIAB HG002`, held-out `HG001`, `SG-NEx`) comparator tables (`STAR`, `HISAT2`, `minimap2`, `bcftools`, `whatshap`, `OUTRIDER`).
- **[Golden Gate & Comparator Architecture](golden-gate-and-comparators.md)** — Tier 0 offline CI golden gate, Tier 1 `(OUTPUT-CHANGING)` PR admission contract, Tier 2 21-cell cluster gate, and standardized benchmark schema.
- **[Historical Verification Ledger (`results/SUMMARY.md`)](../results/SUMMARY.md)** — `H1`–`H9` and release verification reports.
- **[Pre-Registered Hypotheses (`experiments/HYPOTHESES.md`)](../experiments/HYPOTHESES.md)** — falsifiable performance and accuracy thresholds and comparator configurations.
- **[Dataset Manifest (`data_manifest.toml`)](../data_manifest.toml)** — SHA-256-pinned public datasets and upstream licenses.

## Correctness & Scope

- **[Intended Divergences](intended-divergences.md)** — dated ledger of deliberate output changes across releases and baseline differences vs reference tools.
- **[Known Limits](known-limits.md)** — current restrictions, edge cases, and calibrated failure modes.

## Development & Governance

- **[Architecture Blueprint (`ARCHITECTURE.md`)](../ARCHITECTURE.md)** — hardware-calibrated 5-pillar design and mathematical specifications.
- **[Contributing (`CONTRIBUTING.md`)](../CONTRIBUTING.md)** — clean-room rule, quality gates, and `(OUTPUT-CHANGING)` workflow.
- **[Agent & Safety Rules (`AGENTS.md`)](../AGENTS.md)** — workspace rules and budgets.
- **[Status Ledger (`STATUS.md`)](../STATUS.md)** — workstream tracking and audit history.
- **[Code of Conduct (`CODE_OF_CONDUCT.md`)](../CODE_OF_CONDUCT.md)** & **[Security Policy (`SECURITY.md`)](../SECURITY.md)** — community standards and private vulnerability disclosure.
- **[License (`LICENSE`)](../LICENSE)** — MIT License.

### Workspace Crate DAG & Safety Discipline

```text
pulsar-core  (pure, sync, zero filesystem I/O: seq, index, realign, splicing, aligner, aligner_long, phasing)
    ▲
pulsar-io    (streaming FASTA/FASTQ.gz/GTF/VCF.gz/BAM, parallel BGZF merge, HugePages/.pidx, atomic outputs, GA4GH headers)
    ▲
pulsar-eval  (H1–H4 microbenchmarks, real-data evaluators, cohort/fusion/phasing harnesses)
    ▲
pulsar-cli   (`pulsar` binary: `index`, `align`, `splice-screen`, `outrider`, `smoke`, `bench`, `ga4gh-header`)
```

`unsafe_code = "deny"` is enforced workspace-wide via [`Cargo.toml`](../Cargo.toml). Explicit `#[allow(unsafe_code, reason = "...")]` opt-ins exist strictly in isolated SIMD (`index_simd.rs`, `aligner_long_nw_simd.rs`, and benchmark-only `pulsar-eval/src/kernels/{probe,tier0,myers}_simd.rs`), Linux HugePage/mmap (`hugepage.rs`), and POSIX signal cleanup (`signal_cleanup.rs`) modules, each with per-block `// SAFETY:` proofs and scalar parity tests for every SIMD kernel.

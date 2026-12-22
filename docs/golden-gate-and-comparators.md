# Golden Gate & Comparator Benchmark Architecture for PULSAR

Synthesised from three sibling engineering patterns—**`vep-rs`** (pruned golden corpus + `intended-divergences.md` + PR admission gate + reproducible comparator benchmark runner), **`tralala`** (`(OUTPUT-CHANGING)` commit tags + `docs/user-guide/known-limits.md` + clean `Makefile`/`check.sh` matrix), and **`limin`** (tiered zero-credential synthetic datasets with committed expected snapshots)—adapted to PULSAR and [`pulsar-sim`](https://github.com/berntpopp/pulsar-sim).

---

## 1. Three-Tier Golden Gate

A release or PR should never depend on ad-hoc manual runs to detect silent output drift or accuracy regressions.

| Tier | Where it runs | Inputs | What it verifies | Runtime budget |
|---|---|---|---|---|
| **Tier 0: Offline CI Golden Gate** | Every PR & push (GitHub Actions `ci.yml`) | Committed `< 150 KiB` deterministic `pulsar-sim` fixtures (`fixtures/golden/{sr,ont-cdna,hifi}/`), reads and a 100-sample cohort generated on the fly (`scripts/golden_data.py`), committed manifest of record counts and SHA-256 digests (`fixtures/golden/manifest.tsv`) | Byte-identical SAM/BAM/PCRM body, `.pidx`, VCF, FRASER, counts, IR/DoG, BedGraph, QC, ASJ, fusions, `splice-screen`, `outrider`; no artifact without records; `1T` vs `4T` determinism; `--index` equals `--fasta`/`--gtf`; planted fusions and cohort outliers found at their positions. It does not measure accuracy: no `pulsar-sim score` floors run in CI | `< 90 s` |
| **Tier 1: PR Admission & Output-Change Contract** | Every PR and push to `main` (`admission.yml`, `scripts/admission.sh`) | PR title, or commit subjects on a push | Requires explicit declaration: either **byte-identical** (Tier 0 golden digests unchanged) or **`(OUTPUT-CHANGING)`** (like `tralala`), paired with an entry in `docs/intended-divergences.md` explaining the biological/mathematical reason, affected outputs, and measured metric delta | `< 15 s` |
| **Tier 2: Full Whole-Genome Cluster Gate** | Pre-release / `(OUTPUT-CHANGING)` PRs (`bih-hpc`) | `scripts/cluster/regress/run.sh <prev-tag> <cand> <label>` (21 cells: full `GRCh38` 10M SR + VCF, full `GRCh38` ONT cDNA, `h13b`, pilot SR/LR/CRAM/SAM/2-pass/PE250, 32-sample cohort, index builds, `smoke`, `16T` vs `3T`) | Exact 25/25 `verdict.tsv` byte-identity (or audited diff on `(OUTPUT-CHANGING)` cells) + `sacct` wall / CPU / MaxRSS regression checks | `~15 min` |

### Where the gates run
`scripts/golden_gate.sh` (Tier 0) runs in `ci.yml` and, on every binary that is shipped, in `release.yml`; `publish` needs all of them and `scripts/check.sh release`. The AVX-512 binary is skipped with a warning if the runner's CPU cannot execute it. `scripts/selftest.sh` (part of `check.sh full`) proves that the gate scripts fail on broken tools, empty output and stale files.

---

## 2. Intended-Divergences & Known-Limits Ledger

Following `vep-rs/docs/intended-divergences.md` and `tralala/docs/user-guide/known-limits.md`:
1. **`docs/intended-divergences.md`** records every deliberate output difference vs reference tools (`STAR 2.7.11b`, `HISAT2 2.2.1`, `minimap2 2.28`, `FRASER 2.0`, `OUTRIDER`, `Arriba`) and across PULSAR releases, each backed by a minimal reproducible fixture or locus.
2. **`docs/known-limits.md`** states plainly what the current release gets wrong or leaves out (e.g., short-read VCF indel calling `#380`, ONT homopolymer indels `#381`, chimeric terminal exon clipping `#379`, `--long --vcf` dual-allele second-opinion `#383`, serial R1/R2 FASTQ.gz decompression `#373`).

---

## 3. Reproducible Comparator Benchmark Suite (like `vep-rs/docs/benchmarks/`)

To produce release-grade head-to-head benchmark tables and figures automatically on every release:

### Tool Matrix (Black-Box Oracles Only — Clean-Room Rule 1)
| Domain | PULSAR mode | Comparators | Ground-Truth / Real Datasets |
|---|---|---|---|
| **Short-read alignment & SJ** | `align --preset sr` (+ `--two-pass`, `--vcf`) | `STAR 2.7.11b`, `HISAT2 2.2.1` | B7 `pulsar-sim` `GRCh38` (`10M`/`30M` PE) + `GIAB HG002` + `Geuvadis` |
| **Long-read alignment & SJ** | `align --preset {ont-cdna,ont-drna,hifi}` | `minimap2 2.28 -ax splice` | B7 `pulsar-sim` `GRCh38` + `SG-NEx` (`K562`, `MCF7`, `H9`) + `HG002` Revio HiFi |
| **Aberrant splicing** | `splice-screen --null bb-ae` | `FRASER 2.0` | B7 `N=100` cohort + `FRASER 2.0` clinical BAMs |
| **Expression outliers** | `outrider --null nb-ae` | `OUTRIDER` | B7 `N=100` cohort |
| **Gene quantification & ASE** | `align --out-counts` (+ `--ase-from-calls`) | `STAR --quantMode GeneCounts` / `featureCounts` + `GATK ASEReadCounter` | B7 `N=100` + `HG002` |
| **RNA fusions** | `align --out-fusions` | `Arriba`, `STAR-Fusion` | B7 fusion panel (`H17`) |
| **RNA variants & phasing** | `--out-vcf` / `--out-phased-vcf` | `GATK` / `Clair3-RNA` + `WhatsHap` | `GIAB HG002` (`hap.py`, `whatshap compare`) + `pulsar-sim score` |

### Standardized Runner & `sizing` Provenance Schema
Adapted directly from `vep-rs`'s benchmark runner:
1. **Single entry script** (`scripts/cluster/bench_comparators.py`) invokes pinned container/Pixi versions of each tool on `--exclusive` matched-CPU nodes (`--constraint=broadwell` or Cascade Lake / EPYC recorded in JSON).
2. **Unified `sizing` block** emitted in every `run.json` / `report.json`:
   - `dataset`, `tool`, `tool_version`, `cpu_model`, `threads`, `wall_s`, `cpu_s`, `max_rss_mib`, `work_disk_mib`, `reads_per_s`, `exit_code`, `git_sha`, `seed`.
3. **Unified `accuracy` block**, read from a JSON file of the scorer: `pulsar-sim score`, `score-counts`, or `hap.py`/`whatshap` (for real GIAB data). `pulsar-sim v0.2.6` reads PULSAR's `--out-fraser` and `--out-counts` tables as they are (pinned by `crates/pulsar-cli/tests/sim_contract_test.rs`), but **not** `--out-fusions` (it expects `breakpoint1`/`breakpoint2`, `LeftBreakpoint`/`RightBreakpoint` or `chrom1`/`end1`/`chrom2`/`end2`), `splice-screen` (`sample_id`) or `outrider` output (`sampleID`, `geneID`, `pValue`): rename the columns first.
4. **Auto-rendered release artifacts** (`scripts/render_comparator_report.py`):
   - `docs/benchmarks/current-release.md` (tables + provenance)
   - `docs/assets/comparison.png` (multi-panel speed, peak RSS, and F1/AUPRC figure embedded at the top of `README.md`, identical to `vep-rs`).
5. **Multi-target release binaries** (from `vep-rs` & `tralala`): ship `generic` (`x86_64` SSE4.2 / `aarch64`), `avx2`, and `avx512` Linux release binaries via `.github/workflows/release.yml` with SHA-256 checksums.

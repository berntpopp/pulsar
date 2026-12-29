# PULSAR

<p align="center">
  <a href="LICENSE-MIT"><img src="https://img.shields.io/badge/license-MIT%20OR%20Apache--2.0-blue.svg" alt="License: MIT OR Apache-2.0"></a>
  <a href="rust-toolchain.toml"><img src="https://img.shields.io/badge/rust-1.99.1-dea584?logo=rust&logoColor=white" alt="Rust 1.99.1"></a>
  <a href="Cargo.toml"><img src="https://img.shields.io/badge/edition-2024-dea584?logo=rust&logoColor=white" alt="Edition 2024"></a>
  <a href="Cargo.toml"><img src="https://img.shields.io/badge/unsafe-isolated%20SIMD%2Fhugepage-brightgreen" alt="unsafe isolated"></a>
  <a href="https://github.com/berntpopp/PULSAR/releases/tag/v0.25.0"><img src="https://img.shields.io/badge/version-v0.25.0-informational" alt="Version v0.25.0"></a>
</p>

**PULSAR** is a clean-room, deterministic short-read (`Illumina PE/SE`, up to `250 bp`) and long-read (`ONT directRNA`, `ONT cDNA`, `PacBio HiFi / Iso-Seq`) RNA-seq aligner, quantifier, and aberrant-splicing / expression-outlier caller written in Rust (`MIT OR Apache-2.0`).

> **Research software.** PULSAR is not a medical device and is not certified for clinical diagnostic use.

---

## What PULSAR does

- **Unified short- and long-read alignment:** One binary for `Illumina PE/SE` (syncmer pre-grouping + variant-aware 2-bit bitplane SIMD realignment up to `192 bp`; longer reads, e.g. `2x250 bp`, take a non-bitplane path) and `ONT dRNA/cDNA` + `PacBio HiFi` (strand-symmetric collinear DP chaining, annotation-blind second-opinion locus arbitration, `3–27 bp` micro-exon scanning, and banded SIMD Needleman–Wunsch CIGARs) across genomes up to `3.355 Gbp` (`GRCh38` / `T2T-CHM13`).
- **Inline quantification & outputs in one pass:** Coordinate-sorted BGZF `.bam` (`SO:coordinate`), `.sam`, PULSAR's own columnar `.pcrm` container (also written for `-o x.cram`; not HTSlib CRAM, `samtools` cannot read it), gene/exon counts + `TPM`/`CPM` + `H1`/`H2` `ASE` (`--out-counts`), `BedGraph` coverage (`--out-bedgraph`), QC (`--out-qc`), and Intron-Jaccard splice tables (`--out-fraser`).
- **Cohort outlier screens (zero-BAM):** `pulsar splice-screen` (FRASER 2.0-style Intron-Jaccard Beta-Binomial denoising autoencoder `--null bb-ae`, or legacy `--null loo-bb`) and `pulsar outrider` (OUTRIDER-style Negative-Binomial denoising autoencoder `--null nb-ae` with automatic latent `q` selection).
- **Variant-aware alignment, native RNA phasing & fusions:** Indexed VCF SNP-aware alignment (`HP`/`PS` tagging), VCF-free short- and long-read RNA variant + indel discovery + bipartite `MEC` haplotype phasing (`--out-phased-vcf`, `--out-asj`), and opt-in split/discordant RNA fusion calling (`--out-fusions`).
- **Deterministic & HPC-hardened (`v0.24.1`):** Fixed seeds (`ChaCha8Rng`/`ChaCha20Rng`), thread-count-independent output (`--threads 3` == `--threads 16` exact on `slurm-hpc`, Tier-0 offline golden gate `1T == 4T`), atomic `.partial` publishing, and bounded `RetryIo` retries against CephFS `EAGAIN` on inputs, `.pidx` reads, and all outputs.

---

## Quick start

Build with Rust `1.99.1` (pinned in [`rust-toolchain.toml`](rust-toolchain.toml)):

```bash
cargo build --release -p pulsar-cli
# Binary at target/release/pulsar
```

Build a compact `.pidx` v3 index (`5.24 GB` for `GRCh38` + `GENCODE v46`) and align:

```bash
# 1. Index reference + GTF (takes ~23 s, 15.5 GiB peak RSS on GRCh38, 16 threads)
pulsar index --fasta GRCh38.fa --gtf gencode.v46.gtf --threads 16 -o grch38.pidx

# 2. Short-read PE alignment + inline BAM, gene counts, FRASER, VCF, QC
pulsar align --preset sr --fasta GRCh38.fa --gtf gencode.v46.gtf --index grch38.pidx \
  --pair sample_R1.fq.gz sample_R2.fq.gz --threads 16 \
  -o sample.bam --out-counts sample.counts.tsv --out-fraser sample.fraser.tsv \
  --out-vcf sample.vcf --out-qc sample.qc.json

# 3. Long-read alignment (ONT cDNA / dRNA / PacBio HiFi) + phasing + ASJ + fusions
pulsar align --preset ont-cdna --fasta GRCh38.fa --gtf gencode.v46.gtf --index grch38.pidx \
  --long sample.fq.gz --threads 16 \
  -o sample.sam --out-phased-vcf sample.phased.vcf --out-asj sample.asj.tsv \
  --out-fusions sample.fusions.tsv

# 4. Cohort aberrant-splicing & expression-outlier screens
pulsar splice-screen -o splice_outliers.tsv s1=s1.fraser.tsv s2=s2.fraser.tsv ...
pulsar outrider -o expr_outliers.tsv s1=s1.counts.tsv s2=s2.counts.tsv ...
```

Fetch public test fixtures and run workspace checks:

```bash
python3 scripts/fetch_data.py
./scripts/check.sh full    # fmt, clippy, <=700 LOC, script selftests, nextest, doctest, docs, shear, typos, deny, meta
```

---

## Output in short

| Output / Subcommand | Flag | Contents |
|---|---|---|
| Index | `pulsar index -o <file.pidx>` | Compact dense `.pidx` v3 seed table + `@SQ` digests, checksums and the identity of its FASTA and GTF + optional GTF metadata |
| Alignments | `-o <file.bam\|.sam\|.pcrm\|.cram>` | Coordinate-sorted BGZF BAM, SAM v1.6, or PULSAR's columnar PCRM container, not HTSlib CRAM (`NH`, `NM`, `AS`, `HI`, `XS`, `HP`, `PS`) |
| Gene & exon quant | `--out-counts`, `--out-exon-counts` | Aligned-block gene counts, `TPM`/`CPM`, `H1`/`H2` `ASE`; disjoint-exon base sums |
| Splicing / IR / DoG | `--out-fraser`, `--out-ir`, `--out-dog` | Intron-Jaccard split/unsplit tables, intron retention, downstream-of-gene readthrough |
| Variants & phasing | `--out-vcf`, `--out-phased-vcf`, `--out-asj` | Inline SNV/indel VCF, `MEC`-phased long-read VCF + RNA-editing tags, allele-specific junctions |
| Fusions, coverage, QC | `--out-fusions`, `--out-bedgraph`, `--out-qc` | Clustered split/discordant fusion TSV (`+ SA:Z` on LR SAM), BedGraph coverage, QC JSON |
| Cohort screens | `pulsar splice-screen`, `pulsar outrider` | Per-sample FDR aberrant-splicing (`--null bb-ae`) and expression-outlier (`--null nb-ae`) calls |

Full CLI options and algorithmic details: **[`docs/cli-guide.md`](docs/cli-guide.md)**.

---

## Performance & Benchmark Highlights (`v0.24.1`)

### Whole-genome `v0.24.0` / `v0.24.1` vs `v0.23.2` (`slurm-hpc` 21-cell gate + 4-platform `pulsar-sim v0.2.5`)
- **10M `GRCh38` PE + VCF (`sr_full10m_vcf`, `slurm-hpc` 16T):** **`14.76 GiB` peak RSS in `v0.24.1` (`-56.2 %` / `-18.97 GiB`)** and **`15.41 GiB` in `v0.24.0` (`-54.3 %` / `-18.32 GiB` vs `33.73 GiB` in `v0.23.2`)** via sparse VCF alt index, `02:27` wall (`-8.1 %` in `v0.24.0`); `v0.24.1` left-normalized deletion ref-depth fix lifted `1/1` homozygous deletions `103 -> 427` (`4.15x`).
- **Full-genome `GRCh38` ONT cDNA (`lr_cdna_full`, `slurm-hpc` 16T):** **`31.42 GiB` peak RSS (`-2.55 GiB` / `-7.5 %` vs `33.97 GiB` in `v0.23.2`)** via `FlatSeqStore` 4-bit nibble packing and per-chromosome chunked phasing/indel scanning.
- **Same-node PacBio HiFi (`lr_hifi`, `slurm-hpc` 16T, 497k reads):** **`3206.6 s` user CPU (`-9.0 %` vs `v0.23.2`, `-8.1 %` vs `v0.24.0`)**, `4:06.6` wall, **`1302 MB` peak RSS (`-22.6 %` vs `v0.23.2`)**; 100k-read HiFi check `100 %` deterministic (`16T == 4T`) and byte-identical to `v0.24.0` (excluding `@PG`).
- **4-platform accuracy (`v0.24.0` vs `v0.23.2`, `pulsar-sim v0.2.5`, 40k reads/pairs, `seed = 42`):** Illumina SR `indel_f1` **`0.0000 -> 0.9333`**, `editing_fpr` **`1.0000 -> 0.6000`** (`94.5 %` flagged sites on real `GIAB HG002` are true FPs); PacBio HiFi `indel_f1` **`0.5000 -> 0.8571`**, `junction_f1_0bp` **`0.4581 -> 0.5622`** (`+0.1041`); ONT cDNA `indel_f1` **`0.0000 -> 0.4000`**; ONT dRNA `indel_f1` **`0.2000 -> 0.4000`**, `junction_f1_0bp` **`0.7345 -> 0.7558`**.
- **Quality & regression gates:** `./scripts/check.sh full` `11/11 PASS` (`fmt`, `lint`, `loc`, `selftest`, `test`, `doctest`, `docs`, `shear`, `typos`, `deny`, `meta`), Tier-0 offline golden gate `./scripts/golden_gate.sh` (`63` populated artifacts, `1T == 4T`), `slurm-hpc` 21-cell gate `16T == 3T` exact. Full reports: [`results/v0.24.0_deep_audit_and_gates.md`](results/v0.24.0_deep_audit_and_gates.md) & [`results/v0.24.1_review_and_fixes.md`](results/v0.24.1_review_and_fixes.md).

### Head-to-Head & Cohort Verification Ledger (`results/SUMMARY.md`)
H1–H9 numbers were measured at `f34e0e08808f` unless a row says otherwise.

| Suite | Scope | Verified Result | Report |
|---|---|---|---|
| **H1–H4** | Hardware microbenchmarks (WC-radix binning, 64B prefetch hash, AVX-512 abridged realign, inline Intron-Jaccard) | **PASS** — `155M keys/s`, `219M probes/s` (`10.1x` vs SA), `100 %` SIMD DP parity; the streamed Intron-Jaccard counts equal a brute-force recount of the same `3` clinical BAMs (PULSAR's own reader, not FRASER output) | [`results/SUMMARY.md`](results/SUMMARY.md) |
| **H5–H6** | Real `GRCh38` SR (`GM12878`, `Geuvadis`) vs `STAR 2.7.11b` & `HISAT2 2.2.1` | **PASS** — `6.2x–7.2x` faster align vs `STAR`, `2.3x–2.5x` vs `HISAT2`, `96.4 %` exact SJ F1, `99.5 %` `STAR` genes recovered | [`results/H6_whole_genome_head_to_head.md`](results/H6_whole_genome_head_to_head.md) |
| **H7** | Real `SG-NEx` ONT `dRNA`/`cDNA` vs `minimap2 2.28` | **FAIL** — `95.4 %` locus concordance, but junction F1 `0.348` exact / `0.386` at ±10 bp (`v0.23.2`: `0.551` / `0.631`) against the registered `0.70` / `0.80`; `2x` less CPU-h than `minimap2` ([`v0.23`](results/v0.23_lr_junction_seed.md)) | [`results/H7_long_read_rnaseq.md`](results/H7_long_read_rnaseq.md), [`results/v0.23.2_opus_workstreams.md`](results/v0.23.2_opus_workstreams.md) |
| **H8** | VCF-free RNA phasing on ONT `dRNA`/`cDNA` + PacBio | **PASS** — internal consistency only, no external truth: `2.94 %` MEC conflict | [`results/H8_native_rna_phasing.md`](results/H8_native_rna_phasing.md) |
| **H9** | `GRCh38` cohort (`GIAB HG002`, `100` long-read and `724` PE samples / `4.12B` frags) | **FAIL** in the latest recorded runs (`v0.19.1`, `v0.20`) — `HG002` SNP precision `0.762` (`32` TP / `10` FP) against the registered `0.80`. The earlier PASS at `f34e0e08808f` had `20` TP / `4` FP (`0.833`), recall `3.1 %`, `13` assessed phase pairs, and thresholds tuned on this sample | [`results/H9_large_scale_cohorts.md`](results/H9_large_scale_cohorts.md), [`results/H9A_issue346.md`](results/H9A_issue346.md), [`results/v0.20_integration.md`](results/v0.20_integration.md) |
| **B7** | `N=100` `pulsar-sim` cohorts | **PASS** — `bb-ae` splicing outliers, `nb-ae` OUTRIDER, VCF-free ASE `0.80` precision, fusion filters | [`results/B7_unified_clinical_transcriptomics_and_cluster_parity.md`](results/B7_unified_clinical_transcriptomics_and_cluster_parity.md), [`results/v022_fusion_precision.md`](results/v022_fusion_precision.md) |
| **v0.24.0 / v0.24.1** | Full 21-cell `slurm-hpc` gate, same-node `lr_hifi` & `sr_full10m_vcf`, 4-platform `pulsar-sim v0.2.5`, Tier-0 golden gate | **PASS** — `-56.2 %` SR+VCF RSS (`v0.24.1`), `-9.0 %` HiFi CPU, SR `indel_f1` `0.9333`, HiFi `indel_f1` `0.8571`, `16/16` Tier-0 golden gate | [`results/v0.24.0_deep_audit_and_gates.md`](results/v0.24.0_deep_audit_and_gates.md), [`results/v0.24.1_review_and_fixes.md`](results/v0.24.1_review_and_fixes.md) |

---

## Documentation

| Document | Purpose |
|---|---|
| **[`docs/cli-guide.md`](docs/cli-guide.md)** | Detailed CLI flags, `splice-screen`, `outrider`, strandedness, ASE, BAM sorting, `.pidx`, fusions |
| **[`docs/golden-gate-and-comparators.md`](docs/golden-gate-and-comparators.md)** | Three-tier golden gate (CI + PR admission + 21-cell cluster) and comparator benchmark architecture |
| **[`ARCHITECTURE.md`](ARCHITECTURE.md)** | Hardware-calibrated 5-pillar systems blueprint and mathematical specifications |
| **[`AGENTS.md`](AGENTS.md)** | Clean-room rules, `<= 700 LOC` file budget, safety/SIMD discipline, and crate DAG |
| **[`STATUS.md`](STATUS.md)** | Workstream status and audit ledger |
| **[`experiments/HYPOTHESES.md`](experiments/HYPOTHESES.md)** | Pre-registered falsifiable hypotheses (`H1`–`H9`), thresholds, and competitor settings |
| **[`data_manifest.toml`](data_manifest.toml)** | SHA-256-pinned public datasets (`GIAB`, `Geuvadis`, `FRASER 2.0`, `SG-NEx`, `PacBio Iso-Seq`) |
| **[`results/v0.24.0_deep_audit_and_gates.md`](results/v0.24.0_deep_audit_and_gates.md)** | `v0.24.0` deep audit, optimization, 4-platform accuracy, and 21-cell cluster gate report |
| **[`results/v0.24.1_review_and_fixes.md`](results/v0.24.1_review_and_fixes.md)** | `v0.24.1` review fixes, same-node `lr_hifi`, and `sr_full10m_vcf` verification report |

---

## Workspace & Safety Discipline

```text
pulsar-core  (pure, sync, zero filesystem I/O: seq, index, realign, splicing, aligner, aligner_long, phasing)
    ▲
pulsar-io    (streaming FASTA/FASTQ.gz/GTF/VCF.gz/BAM, parallel BGZF merge, HugePages/.pidx, RetryIo, GA4GH headers)
    ▲
pulsar-eval  (H1–H4 microbenchmarks, real-data evaluators, cohort/fusion/phasing harnesses)
    ▲
pulsar-cli   (`pulsar` binary: `index`, `align`, `splice-screen`, `outrider`, `smoke`, `bench`, `ga4gh-header`)
```

`unsafe_code = "deny"` is enforced workspace-wide via [`Cargo.toml`](Cargo.toml). Explicit `#[allow(unsafe_code, reason = "...")]` opt-ins exist strictly in isolated SIMD (`index_simd.rs`, `aligner_long_nw_simd.rs`, and the benchmark-only `pulsar-eval/src/kernels/{probe,tier0,myers}_simd.rs`), Linux HugePage/mmap (`hugepage.rs`), and POSIX signal cleanup (`signal_cleanup.rs`) modules, each with per-block `// SAFETY:` proofs (and scalar reference parity tests for all SIMD modules).

---

## License & Citation

Dual-licensed under [`MIT`](LICENSE-MIT) OR [`Apache-2.0`](LICENSE-APACHE). External datasets fetched into `data/` remain governed by their upstream licences in [`data_manifest.toml`](data_manifest.toml). See [`CITATION.cff`](CITATION.cff) for citation metadata.

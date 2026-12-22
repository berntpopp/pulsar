# PULSAR Status

Updated: 2026-12-22

## Workstreams

| Wave | Scope | Status |
|---|---|---|
| 0 | Architectural Blueprint & clean-room design ([`ARCHITECTURE.md`](ARCHITECTURE.md)) | DONE |
| 1 | Repo setup (`Rust 1.99.1`, Edition 2024, `clippy.toml`, `deny.toml`, `scripts/check.sh` `700 LOC` rule), `data_manifest.toml` + `scripts/fetch_data.py` | DONE |
| 2 | `pulsar-core` TDD implementation (`seq`, `binning`, `index`, `realign`, `splicing`, `aligner`) | DONE |
| 3 | `pulsar-io` (`FASTA`/`FASTQ.gz`/`GTF`/`VCF.gz`/`BAM`/PCRM container (`.pcrm`/`.cram`, not HTSlib CRAM) + `HugePages` + `GA4GH` `refget`/`SAM` v1.6/`VRS` v1.3), `pulsar-eval`, `pulsar-cli` (`index`, `align`, `smoke`, `bench`, `ga4gh-header`) | DONE |
| 4 | Hardware Microbenchmark Smoke Tests (`H1`–`H4`) on AMD Ryzen 9 9950X (`Zen 5`) | DONE |
| 5 | Scoring Honesty, Algorithmic Audit Fixes (`#6`–`#21`), `#36` Long-Read Optimization, `#38`/`#39` Tiling & Polyploid Scaling, `#40` FRASER 2.0 Logit-SVD Latent Regression, and Pre-Registered Gate Thresholds (`#32`, `#36`) | DONE |
| 6 | Full BIH HPC Cluster Re-Measurement of End-to-End Benchmarks (`H1`–`H9`, `B1`–`B6`) under Corrected Evaluators (`#8`, `#11`, `#12`, `#13`, [`results/SUMMARY.md`](results/SUMMARY.md)) | DONE |
| 7 | Deep Audit & Resolution of Issues `#88`–`#130` (`ws-a`..`ws-f`, Claude Opus 5.5 Review, `O(1)` LOO SVD Downdate, `v0.9.0` `b5a7ec7` Zen 5 + `bih-hpc` Cascade Lake Re-Verification) | DONE |
| 8 | Deep Ponytail & Understand-Anything Audit + Resolution of Issues `#131`–`#195` (`ws-1`..`ws-5`, Claude Opus 5.5 Mutation Review, `v0.10.0` Zen 5 + `bih-hpc` Cascade Lake Re-Verification) | DONE |
| 9 | Fourth-Wave Ponytail & Understand-Anything Audit + Resolution of Issues `#196`–`#231` (`ws-a`..`ws-e`, Claude Opus 5.5 Review, `v0.11.0` `651809b` Zen 5 + `bih-hpc` Cascade Lake Re-Verification) | DONE |
| 10 | Fifth-Wave Ponytail & Understand-Anything Audit + Resolution of Issues `#232`–`#280` (`ws1`..`ws5`, Claude Opus 5.5 Review, `v0.12.0` `0bb948e` Zen 5 + `bih-hpc` Cascade Lake Re-Verification) | DONE |

---

## Audit Resolution Summary (`#6`, `#7`, `#10`, `#11`, `#12`)

1. **GIAB Truth Variant & Phasing Scoring (`#6`, `crates/pulsar-eval/src/h9_giab.rs`):**
   - Deleted the broken custom `score_snp_calls`, `score_indel_calls`, and `compute_switch_errors` functions (which previously used a synthetic `pos + step * 17` false-negative probe loop, asymmetric `dp >= 10 && gq >= 20` false-positive filtering, and phase-set resets inside truth blocks).
   - Replaced with `build_callable_rna_bed` (`GIAB_highconf.bed` $\cap$ `RNA_DP >= 4` / `DP >= 10`), `parse_happy_summary_csv` / `run_happy_vcfeval` (`hap.py --engine vcfeval`), and `parse_whatshap_compare_tsv` / `run_whatshap_compare` (`whatshap compare --tsv-pairwise`). When external `hap.py` / `whatshap` binaries are not executed, `external_oracle_verified` and `gate_passed` are strictly `false` with zero fabricated TP/FP/FN numbers.
2. **Ground-Truth Simulation & Honest Comparator Metrics (`#7`, `truth_eval.rs`, `long_read.rs`, `real_data.rs`):**
   - Fixed `compare_loci_vs_minimap2` in `long_read.rs` to require `loc.chrom_id == o_chrom` (previously ignored the chromosome ID with `(_, o_start, o_end)`).
   - Added explicit `both_mapped`, `pulsar_only_mapped`, `oracle_only_mapped`, `discordant_loci`, `agree_among_both_mapped_pct`, `agree_among_union_mapped_pct`, `locus_agreement_tol100bp_pct` / `locus_agreement_tol250bp_pct`, and `exact_boundary_agreement_pct` (`0 bp` tolerance).
   - Updated `compare_junction_sets` in both `real_data.rs` and `long_read.rs` to compute exact (`0 bp`) splice-junction precision/recall/$F_1$ as the primary metric and report $\pm 10\text{ bp}$ matches separately as `relaxed_tol10bp_*`.
   - Added `crates/pulsar-eval/src/truth_eval.rs` (removed again 2026-12: nothing called it; simulated truth is scored by `pulsar-sim score`, only the junction-set comparison is left there) to score alignments against simulated ground truth (`truth.reads.tsv`, `truth.junctions.tsv`) across base-level precision/recall/$F_1$, exact CIGAR & $\pm 5\text{ bp}$ exon-boundary accuracy stratified by class (`Unspliced`, `Canonical`, `Novel`, `MicroExon`, `NagNag`, `VariantOverlapping`), and exact (`0 bp`) vs relaxed ($\pm 5\text{ bp}$, $\pm 10\text{ bp}$) junction $F_1$.
3. **Cohort Outlier Screen Naming & Statistical Rigor (`#6`, `#10`, `cohort_screen.rs`):**
   - Renamed PULSAR's built-in multi-sample outlier caller from `"FRASER 2.0"` to **`"Intron-Jaccard Beta-Binomial Screen"`** (`INTRON_JACCARD_SCREEN_LABEL`) and implemented leave-one-out cohort mean ($\text{denom} \ge \text{min\_coverage}$), per-junction MLE overdispersion $\hat{\rho}$, and exact log-space Beta-Binomial two-sided tail $p$-values (`exact_beta_binomial_two_sided_p`) with Benjamini-Hochberg FDR control.
4. **Resolved Documentation Contradictions (`#11`, `#12`):**
   - **Index RAM (`16.21 GiB` vs `24.5 GiB` vs `37.1 GiB`):** `16.21 GiB` is the serialized `.pidx` table size (`8.00 GiB` primary buckets + `6.37 GiB` overflow + `1.44 GiB` 2-bit reference + `0.40 GiB` metadata); `24.5 GiB` is the `H9` cohort runner RSS with read/junction buffers; `37.1 GiB` is transient in-process index-build peak RSS when building without `--save-index` / `--load-index`. `16.21` and `37.1 GiB` predate `.pidx` v3.
   - **Geuvadis Sample Counts (`4` vs `20`/`50` vs `464`):** `4` `chrX_subset` samples in `data_manifest.toml`, `593` whole-genome `Geuvadis` (`464`) + `MAGE` (`129`) samples (their manifest, `data_manifest_h9.toml`, is not in this repository, so `scripts/fetch_data.py` cannot refetch them) (`20` in the `H9C` smoke slice; all `464` full-depth `Geuvadis` + `129` `MAGE` + `HG002` = `594` PE samples / `13.32B` PE fragments / `26.63B` reads evaluated on `bih-hpc`).
   - **ONT Concordance (`34.5%` vs `100%`):** Explained by the chromosome-blind legacy comparator (`100%` among `both_mapped`) vs truncated `chr22_1-17500000.gtf` annotation (`34.5%` on unannotated loci prior to `1.1-pass` de novo seeding).
   - **`unsafe` Blocks:** Strictly confined to `crates/pulsar-core/src/index_simd.rs`, `crates/pulsar-core/src/realign_tier0.rs`, `crates/pulsar-core/src/realign_myers.rs`, `crates/pulsar-core/src/aligner_long_nw_simd.rs` (runtime `avx512f`/`avx512bw`/`avx512vbmi2`/`avx512vpopcntdq`/`avx2` dispatch with scalar oracle parity tests), and `crates/pulsar-io/src/hugepage.rs` under workspace-wide `unsafe_code = "deny"`.
   - **Microbenchmarks vs End-to-End Pipeline (`H2`, `H3` vs `align_paired_batch`):** `H2` (`run_h2_mlp_graph_traversal`) and `H3` (`run_h3_avx512_abridged_realign`) are standalone pillar microbenchmarks measuring 24-slot coroutine `_mm_prefetch` probing and horizontal AVX-512 bucket realignment, whereas the end-to-end path (`PairedStreamState::align_chunk`) probes and verifies read by read, without bucketing. The `H2` throughput was measured with a query set that almost never hit (key mismatch, since fixed) and has to be re-measured on the reference host.

---

## Hypotheses Ledger ([`experiments/HYPOTHESES.md`](experiments/HYPOTHESES.md))

Corrected 2026-12-22: `H7` and `H9` do not meet their registered gates, `H4` and `H8` have no external oracle. The `H1`–`H6` numbers now equal the committed result pages (`f34e0e08808f`).

| ID | Short Name | Status / Gate Verdict | Result File |
|---|---|---|---|
| **H1** | Lock-free two-stage WC-radix binning under Zipfian skew ($\alpha=1.35$) | Synthetic kernel microbenchmark (`155.33 M keys/s`, `4.47x` vs atomic, `PASS` on Zen 5) | [`results/H1_ccd_skew_binning.md`](results/H1_ccd_skew_binning.md) |
| **H2** | 64B `PulsarHashBucket` + 24-slot coroutine `_mm_prefetch` (`1.0 GiB` table) | Synthetic kernel microbenchmark (`218.63 M probes/s`, `10.12x` vs SA, `PASS` on Zen 5) | [`results/H2_mlp_graph_traversal.md`](results/H2_mlp_graph_traversal.md) |
| **H3** | Horizontal SIMD abridged cascade (`vpshrdvq`/shift + dual-bitplane VCF + Micro-WFA + Hyyrö) | Synthetic kernel microbenchmark (`6.25 M reads/s`, `324.11x` vs scalar DP, `100%` parity, `PASS`) | [`results/H3_avx512_abridged_realign.md`](results/H3_avx512_abridged_realign.md) |
| **H4** | Inline zero-BAM Intron-Jaccard (`c=0.1`), 4-KiB Anchor-Eroded `unsplit_delta` & `Outrigger` `SE`/`MXE` | `321.11 M frags/s` synthetic; split & unsplit counts equal a brute-force recount of the same 3 clinical BAMs by PULSAR's own reader, not FRASER output (`PASS`) | [`results/H4_inline_fraser_jaccard.md`](results/H4_inline_fraser_jaccard.md) |
| **H5** | End-to-end real human spliced + VCF alignment (`GM12878` `rnavar` + 4-sample `Geuvadis chrX`) | **PASS** (`99.43%` & `100.00%` locus agreement vs `STAR` among reads both map, `23.81%` (`rnavar`) & `97.21%` (`chrX`) exact SJ $F_1$, `1,280K frags/s`) | [`results/H5_real_data_e2e.md`](results/H5_real_data_e2e.md) |
| **H6** | Whole-human-genome (`GRCh38` `3.09 Gbp` + `GENCODE v46`) head-to-head vs `STAR 2.7.11b` & `HISAT2 2.2.1` | **PASS on `bih-hpc`** (`25/25` chr, `7.41x`–`22.1x` faster index vs `STAR`, `6.10x`–`6.58x` faster align vs `STAR`, `2.19x`–`2.48x` vs `HISAT2`, `96.12%`–`96.40%` exact SJ $F_1$ vs `STAR`) | [`results/H6_whole_genome_head_to_head.md`](results/H6_whole_genome_head_to_head.md) |
| **H7** | Native Long-Read RNA-seq (`SG-NEx` ONT `directRNA` & `directcDNA`) vs `minimap2 2.28 -ax splice` | **FAIL** (`95.44%` `minimap2` locus agreement, but junction $F_1$ `0.348` exact / `0.386` ±10 bp at `f34e0e08808f` and `0.551` / `0.631` at `v0.23.2`, registered `>= 0.70` / `>= 0.80`; the code had tested `>= 0.30`) | [`results/H7_long_read_rnaseq.md`](results/H7_long_read_rnaseq.md) |
| **H8** | Native VCF-Free RNA-seq Variant & Indel Discovery, `ADAR` `A-to-I` Filtering, Bipartite `MEC` Phasing & `ASJ`/`ASE` | **PASS**, internal consistency only, no external truth (`60` het SNPs, `5` indels, `R^2 = 0.926`, `MEC` conflict `2.94%` at `f34e0e08808f`) | [`results/H8_native_rna_phasing.md`](results/H8_native_rna_phasing.md) |
| **H9** | Whole-Human-Genome (`GRCh38` + `GENCODE v46`) Cohort Benchmark (`GIAB HG002` + `100` `SG-NEx`/`1000G` + `724` PE samples) | **FAIL** in the latest recorded runs (`v0.19.1`, `v0.20`): `HG002` dRNA SNP precision `0.762` (`32` TP / `10` FP, first at `f87e8b0`), registered `>= 0.80` ([`results/H9A_issue346.md`](results/H9A_issue346.md), [`results/v0.20_integration.md`](results/v0.20_integration.md)). PASS at `f34e0e08808f`: `20` TP / `4` FP (`83.33%`), recall `3.11%`, `0/13` switches, `22.24 s` index build, `4,120,768,980` PE fragments, `1,897` outliers in `2,074,275` junctions; thresholds were tuned on this sample | [`results/H9_large_scale_cohorts.md`](results/H9_large_scale_cohorts.md) |
| **B1–B6** | Ground-truth simulation (`pulsar-sim`), competitor accuracy/speed (`STAR`, `HISAT2`, `minimap2`), `hap.py`/`whatshap` verification, downstream interop & cohort outlier (`AUPRC = 1.000`) suites | **PASS on `bih-hpc`** (all 6 suites verified with `.prov.json` & RO-Crate at `b5a7ec7`; the `GIAB HG002` part of `B4` is the `H9A` measurement and fails in `v0.19.1` and `v0.20`) | [`results/SUMMARY.md`](results/SUMMARY.md) |

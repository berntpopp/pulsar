# `PULSAR` — Clean-Room Variant-Graph & Inline Aberrant-Splicing RNA-seq Aligner in Rust

> **PULSAR** is a clean-room, hardware-sympathetic Rust (`1.99.1`, Edition `2024`) short-read (`Illumina PE`) and long-read (`ONT directRNA`, `ONT directcDNA`, `PacBio Iso-Seq`) RNA-seq aligner and quantifier combining Purine/Pyrimidine (`RY`) centered open syncmer pre-grouping, canonical intron-junction virtual mRNA window deduplication, 64-byte cache-line hash buckets with 24-slot coroutine prefetching and zero-copy `.pidx` `mmap`/`MAP_HUGETLB` serialization, horizontal SIMD abridged VCF/indel realignment with exact `I`/`D` CIGAR & inline `ASE` emission, strand-symmetric long-read collinear DP chaining with `1.1-pass` de novo splice junction discovery & soft-clip rescue, `3–27 bp` gap-bridge micro-exon scanning, and `MaxEnt`/`ESPRESSO_C`-inspired splice junction snapping, native VCF-free RNA variant + indel (`1–15 bp`) discovery + `ADAR` `A-to-I` / `APOBEC` `C-to-U` editing discrimination + bipartite `MEC` haplotype phasing (`--out-phased-vcf`, `--out-asj`), coordinate-sorted `zlib-rs` BGZF `.bam` (`--out-bam`) and reference-delta columnar `CRAM` v3.0 (`--out-cram`), inline gene/transcript read counting + `TPM`/`CPM` + `H1`/`H2` `ASE` (`--out-counts`), and inline zero-BAM **Intron-Jaccard Beta-Binomial Screen** cohort outlier calling (`padj_fdr`) + `Outrigger`-compatible `SE`/`MXE` quantification.

---

## 1. Documentation & Ledger Map

| Document | Description |
|---|---|
| **[`ARCHITECTURE.md`](ARCHITECTURE.md)** | Hardware-calibrated 5-pillar systems blueprint and mathematical specifications |
| **[`AGENTS.md`](AGENTS.md)** | Clean-room rules, `<= 700 LOC` file budget, safety/SIMD discipline, and crate DAG (`CLAUDE.md` imports it) |
| **[`STATUS.md`](STATUS.md)** | Workstream status, resolved audit contradictions (`#6`–`#12`), and benchmark verification ledger |
| **[`experiments/HYPOTHESES.md`](experiments/HYPOTHESES.md)** | Pre-registered falsifiable hypotheses (`H1`–`H9`), metric definitions, pass/fail thresholds (`#32`, `#36`), dataset manifest IDs, and competitor settings (zero post-hoc outcome tables) |
| **[`data_manifest.toml`](data_manifest.toml)** | SHA-256-pinned public datasets (`GIAB GM12878`, `Geuvadis chrX` 4-sample subset, `Ensembl GRCh38 chr22`, `FRASER 2.0` golden BAMs/counts, `SG-NEx` ONT `MCF7`/`K562`, `PacBio Iso-Seq CCS`) |

---

## 2. Crate DAG & Safety Discipline

```text
pulsar-core  (pure, sync, zero filesystem I/O: seq, binning, index, realign, splicing, aligner, aligner_long, phasing)
    ▲
pulsar-io    (streaming FASTA/FASTQ.gz/GTF/VCF.gz/BAM v1, Parallel BGZF BAM writer, HugePages/.pidx mmap, GA4GH refget/SAM/VRS)
    ▲
pulsar-eval  (H1–H4 hardware smoke-test suite, truth_eval ground-truth scorer, H5/H7/H8/H9 evaluators & hap.py/whatshap wrappers)
    ▲
pulsar-cli   (`pulsar` binary: `index`, `align`, `smoke [h1..h5|h7|h8|h9|all]`, `bench [--pair|--long]`, and `ga4gh-header`)
```

- **Safety & `unsafe` Audit (`#12`):** `unsafe_code = "deny"` is enforced workspace-wide via `Cargo.toml`. Explicit `#[allow(unsafe_code, reason = "...")]` opt-ins exist strictly in four isolated SIMD / hugepage modules:
  1. `crates/pulsar-core/src/simd.rs`, `crates/pulsar-core/src/realign_tier0.rs`, and `crates/pulsar-core/src/realign_myers.rs` — runtime `is_x86_feature_detected!("avx2")` / `"popcnt"`-dispatched SIMD intrinsics, each accompanied by `// SAFETY:` invariants and parity tests against a safe scalar reference oracle.
  2. `crates/pulsar-io/src/hugepage.rs` — Linux `mmap` / `MAP_HUGETLB` / `madvise` page allocation and zero-copy `.pidx` index mapping with header magic, version, and byte-length bounds checks before slice construction.
- **Method Naming Honesty (`#10`, `#12`):** PULSAR's built-in multi-sample splicing outlier caller is an **Intron-Jaccard Beta-Binomial Screen** (leave-one-out cohort mean excluding low-coverage samples, per-junction MLE overdispersion $\hat{\rho}$, and exact log-space Beta-Binomial two-sided tail $p$-values with Benjamini-Hochberg FDR control). It does not fit the denoising autoencoder of R/Bioconductor `FRASER 2.0` (Scheller et al., 2023), which is used strictly as an external black-box comparator oracle.

---

## 3. Quickstart & Verification

```bash
# 1. Fetch and SHA-256-verify all public test datasets into gitignored data/raw/
python3 scripts/fetch_data.py

# 2. Run workspace quality gates (fmt, clippy, <=700 LOC, nextest, doctest, docs, shear, typos, deny)
CARGO_BUILD_JOBS=2 RAYON_NUM_THREADS=2 NEXTEST_TEST_THREADS=2 ./scripts/check.sh full

# 3. Execute hardware microbenchmarks (H1..H4) and real-data evaluators (H5, H7, H8, H9)
RUSTFLAGS="-C target-cpu=native" ./scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke all

# 4. Build a reusable whole-genome `.pidx` index once and align samples via zero-copy mmap
cargo run --release -p pulsar-cli -- index \
  --fasta data/raw/rnavar/genome.fasta \
  --gtf data/raw/rnavar/genome.gtf \
  --out /tmp/rnavar.pidx
cargo run --release -p pulsar-cli -- align \
  --index /tmp/rnavar.pidx \
  --fasta data/raw/rnavar/genome.fasta \
  --gtf data/raw/rnavar/genome.gtf \
  --pair data/raw/rnavar/test_rnaseq_1.fastq.gz data/raw/rnavar/test_rnaseq_2.fastq.gz \
  --out-sam /tmp/rnavar.sam
```

---

## 4. Benchmark Status & Resolved Audit Contradictions (`#6`–`#12`)

> [!WARNING]
> **End-to-End Benchmark Re-Measurement Status (`#8`, `#11`, `#12`):**
> Following the scoring and algorithmic audit (`#6`, `#7`, `#8`, `#9`, `#10`, `#11`, `#12`), all end-to-end real-data and whole-genome benchmark numbers (`H5`–`H9`) are **pending re-measurement on the BIH cluster (`see #8, #11, #12`)** under the corrected evaluators (`truth_eval.rs`, `h9_giab.rs` `hap.py`/`whatshap compare` wrappers, chromosome-checked `compare_loci_vs_minimap2`, and `0 bp` exact splice-junction $F_1$). Pre-fix numbers from earlier commits are retracted and must not be cited as settled results.

| ID | Pillar / Benchmark | Status & Gate Definition | Report |
|---|---|---|---|
| **H1** | Lock-free two-stage WC-radix binning (`4M` keys, Zipf $\alpha=1.35$) | Synthetic kernel microbenchmark (`>= 85 M keys/s` on 16C hardware lock, `<= 1.15x` skew slowdown, `>= 3.0x` vs shared `AtomicUsize`) | [`results/H1_ccd_skew_binning.md`](results/H1_ccd_skew_binning.md) |
| **H2** | 64B `PulsarHashBucket` + 24-slot coroutine `_mm_prefetch` (`1.0 GiB` table) | Synthetic kernel microbenchmark (`>= 2.5x` vs synchronous `MLP = 1`, `>= 8.0x` vs `SA` binary search, `0` false negatives) | [`results/H2_mlp_graph_traversal.md`](results/H2_mlp_graph_traversal.md) |
| **H3** | Horizontal SIMD abridged cascade (`vpshrdvq`/shift + VCF mask + Micro-WFA + Hyyrö) | Synthetic kernel microbenchmark (`100%` scalar DP oracle parity across `2,048` reads, `>= 30x` speedup on native SIMD) | [`results/H3_avx512_abridged_realign.md`](results/H3_avx512_abridged_realign.md) |
| **H4** | Zero-BAM 4-KiB Anchor-Eroded `unsplit_delta` & Intron-Jaccard quantification | `0` split/unsplit mismatches vs golden `FRASER 2.0` count tables (`TIMMDC1`/`MCOLN1` BAMs) | [`results/H4_inline_fraser_jaccard.md`](results/H4_inline_fraser_jaccard.md) |
| **H5** | Real human short-read RNA-seq + VCF (`GM12878` `rnavar`, 4-sample `Geuvadis chrX`) | **Pending re-measurement on BIH cluster (see `#8`, `#11`, `#12`)** — gated on same-chromosome `agree_among_union_mapped_pct >= 80%`/`85%` and exact (`0 bp`) SJ $F_1 \ge 0.50$/$0.70$ | [`results/H5_real_data_e2e.md`](results/H5_real_data_e2e.md) |
| **H6** | Whole-human-genome (`GRCh38` + `GENCODE`) head-to-head vs `STAR 2.7.11b` & `minimap2 2.28` | **Pending re-measurement on BIH cluster (see `#8`, `#11`, `#12`)** — gated on ground-truth `truth_eval` `base_f1 >= 0.95`, `exon_tol5bp >= 0.90`, and exact `0 bp` SJ $F_1 \ge 0.90$ | [`results/H6_whole_genome_head_to_head.md`](results/H6_whole_genome_head_to_head.md) |
| **H7** | Native Long-Read RNA-seq (`SG-NEx` ONT `directRNA` & `directcDNA`) vs `minimap2 2.28 -ax splice` | **Pending re-measurement on BIH cluster (see `#8`, `#11`, `#12`)** — gated on mapping rate `>= 85%`, same-chromosome `agree_among_union_mapped_pct >= 80%`, and exact (`0 bp`) SJ $F_1 \ge 0.70$ | [`results/H7_long_read_rnaseq.md`](results/H7_long_read_rnaseq.md) |
| **H8** | Native VCF-Free RNA Variant/Indel Discovery, `ADAR` `A-to-I` Filtering, Bipartite `MEC` Phasing & `ASJ`/`ASE` | **Pending re-measurement on BIH cluster (see `#8`, `#11`, `#12`)** — gated on `mean_linkage_r2 >= 0.60`, `mec_conflict_rate <= 0.15`, `uncalibrated_cis_asj_count == 0`, and external `whatshap` `SER <= 5%` / `hap.py` SNP $F_1 \ge 85\%$ when truth VCF is present | [`results/H8_native_rna_phasing.md`](results/H8_native_rna_phasing.md) |
| **H9** | Whole-Human-Genome (`GRCh38` + `GENCODE v46`) Cohort Benchmark (`GIAB HG002/HG004/HG005` + `SG-NEx` + `Geuvadis`/`MAGE`) | **Pending re-measurement on BIH cluster (see `#8`, `#11`, `#12`)** — gated on `external_oracle_verified == true` (`hap.py` `vcfeval` SNP $F_1 \ge 85\%$, `whatshap compare` `SER <= 5%` & Hamming `<= 5%`), `>= 90%` mapping rate, and exact log-space Beta-Binomial LOO outlier screen | [`results/H9_large_scale_cohorts.md`](results/H9_large_scale_cohorts.md) |

### Resolved Documentation Contradictions (`#12`)

1. **Whole-Genome Index Memory Footprint (`16.21 GiB` vs `24.5 GiB` vs `37.1 GiB`):**
   - **`16.21 GiB` (`.pidx` serialized index tables):** Exact size of the on-disk / `mmap`-backed index structures for `GRCh38` + `GENCODE` (`8.00 GiB` primary $2^{27}$ 64-byte bucket table + `6.37 GiB` overflow bucket array + `1.44 GiB` 2-bit packed reference blocks + `0.40 GiB` transcript/window metadata).
   - **`24.5 GiB` (`H9` cohort runner RSS):** Process RSS when holding the whole-genome index alongside multi-sample FASTQ batches and per-sample splice-junction accumulators.
   - **`37.1 GiB` (in-process index build peak RSS):** Transient peak RSS when building `VariantSplicedIndex` from raw FASTA+GTF in the same process before temporary syncmer radix-sort buffers are dropped. Using `pulsar index --out genome.pidx` followed by `pulsar align --index genome.pidx` avoids rebuilding the index on every alignment run.
2. **Geuvadis Cohort Sample Counts (`4` vs `20` / `50` vs `464`):**
   - `data_manifest.toml` Tier B pins `4` `Geuvadis` `chrX_subset` samples (`ERR188383`, `ERR188428`, `ERR188454`, `ERR204916`) for fast `H5` validation.
   - `data_manifest_h9.toml` pins `50` whole-genome `Geuvadis` paired-end samples (`20` used in the default `H9C` smoke slice).
   - The upstream E-GEUV-1 study comprises `464` samples in total; earlier text referencing `464` / `494` / `505` evaluated samples reflected extrapolated cohort tables and has been retracted pending full BIH cluster re-measurement (`#8`, `#11`, `#12`).
3. **ONT Long-Read Concordance & Mapping (`34.5%` vs `100%`):**
   - Earlier reports simultaneously cited `100%` `minimap2` locus concordance on `chr22` and `34.5%` recall on unannotated loci because: (a) the legacy `compare_loci_vs_minimap2` comparator ignored the chromosome ID (`(_, o_start, o_end)`), used a `±250 bp` window, and divided only by `both_mapped` reads, and (b) `H7` loaded `nanoseq/chr22_1-17500000.gtf` (which only annotates the first `17.5 Mbp` of the `50.8 Mbp` chromosome 22) without de novo genomic syncmer seeding outside GTF exons. Both defects are fixed (`#7`, `#8`) and all long-read accuracy claims are gated on chromosome-checked `agree_among_union_mapped_pct` and exact (`0 bp`) junction $F_1$.

---

## License

Dual-licensed under `MIT OR Apache-2.0`. External datasets fetched into `data/` remain governed by their respective upstream licences recorded in [`data_manifest.toml`](data_manifest.toml).

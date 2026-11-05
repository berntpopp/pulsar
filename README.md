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
  1. `crates/pulsar-core/src/index_simd.rs`, `crates/pulsar-core/src/realign_tier0.rs`, and `crates/pulsar-core/src/realign_myers.rs` — runtime `is_x86_feature_detected!("avx512f")` / `"avx512bw"` / `"avx512vbmi2"` / `"avx512vpopcntdq"` / `"avx2"` / `"popcnt"`-dispatched SIMD intrinsics, each accompanied by `// SAFETY:` invariants and parity tests against a safe scalar reference oracle.
  2. `crates/pulsar-io/src/hugepage.rs` — Linux `mmap` / `MAP_HUGETLB` / `madvise` page allocation and zero-copy `.pidx` index mapping with header magic, version, and byte-length bounds checks before slice construction.
- **Method Naming & Low-Rank Latent Confounder Regression (`#10`, `#12`, `#40`):** PULSAR's built-in multi-sample splicing outlier caller is an **Intron-Jaccard Beta-Binomial Screen** combining leave-one-out cohort mean ($\text{denom} \ge \text{min\_coverage}$), Marchenko–Pastur + inverse-participation auto-rank truncated SVD latent confounder regression in robust pseudocount logit space (`splicing_events.rs`), per-junction MLE overdispersion $\hat{\rho}$, and exact log-space Beta-Binomial two-sided tail $p$-values with Benjamini-Hochberg FDR control.
- **Short-Read Tiling (`<= 250 bp`) & `3.355 Gbp` Coordinate Space (`#131`, `#141`, `#148`):** Short reads in `193..=250 bp` (`2x250 bp` Illumina PE, `PackedRead2Bit` max `250 bp`) are deterministically tiled into overlapping `<= 192 bp` windows (`split_into_packed_tiles`) inside `align_single_mate_into` with `u16` indel/offset coordinates (`r_end_u16`, `indels_u16`) and 21-bp overlap deduplication; reads `> 250 bp` use `--long` mode (`align_long_read`). The 28-bit `flat_coord` index supports references up to **`3.355 Gbp`** (`MAX_TOTAL_GENOME_BASES = 3_355_443_200`, covering `GRCh38`/`T2T-CHM13`) and returns `IndexLimitError::MaxGenomeBasesExceeded` above `3.355 Gbp`.

---

## 3. Quickstart & Verification

```bash
# 1. Fetch and SHA-256-verify all public test datasets into gitignored data/raw/
python3 scripts/fetch_data.py

# 2. Run workspace quality gates (fmt, clippy, <=700 LOC, nextest, doctest, docs, shear, typos, deny)
CARGO_BUILD_JOBS=2 RAYON_NUM_THREADS=2 NEXTEST_TEST_THREADS=2 ./scripts/check.sh full

# 3. Execute hardware microbenchmarks (H1..H4) and real-data evaluators (H5, H7, H8, H9)
RUSTFLAGS="-C target-cpu=native" ./scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke all

# 4. Build a `.pidx` index table and align paired-end RNA-seq reads
cargo run --release -p pulsar-cli -- index \
  --fasta data/raw/rnavar/genome.fasta \
  --gtf data/raw/rnavar/genome.gtf \
  -o /tmp/rnavar.pidx
cargo run --release -p pulsar-cli -- align \
  --fasta data/raw/rnavar/genome.fasta \
  --gtf data/raw/rnavar/genome.gtf \
  --pair data/raw/rnavar/test_rnaseq_1.fastq.gz data/raw/rnavar/test_rnaseq_2.fastq.gz \
  -o /tmp/rnavar.sam
```

---

## 4. Benchmark Status & Resolved Audit Contradictions (`#6`–`#12`)

> [!NOTE]
> **Verified BIH Cluster & Local Benchmarks (`slurm-hpc` SLURM `--exclusive` + `Ryzen 9 9950X`, `v0.10.0`):**
> All synthetic truth benchmarks (`B1`–`B6` via `pulsar-sim`) and real-data/whole-genome suites (`H1`–`H9`) have been executed on exclusive 32–96-core `slurm-hpc` Cascade Lake nodes and verified with `.prov.json` provenance sidecars and [`results/ro-crate-metadata.json`](results/ro-crate-metadata.json). See [`results/SUMMARY.md`](results/SUMMARY.md) for the complete generated ledger.

| ID | Pillar / Benchmark | Status & Verified Cluster Result | Report |
|---|---|---|---|
| **H1** | Lock-free two-stage WC-radix binning (`4M` keys, Zipf $\alpha=1.35$) | **PASS** — `143.20 M keys/s` Zipfian (`4.10x` speedup vs shared `AtomicUsize`, `417` heavy sub-shards) | [`results/H1_ccd_skew_binning.md`](results/H1_ccd_skew_binning.md) |
| **H2** | 64B `PulsarHashBucket` + 24-slot coroutine `_mm_prefetch` (`1.0 GiB` table) | **PASS** — `217.34 M probes/s` (`11.15x` vs `SA` binary search, `3.16x` vs sync, `100%` hit parity) | [`results/H2_mlp_graph_traversal.md`](results/H2_mlp_graph_traversal.md) |
| **H3** | Horizontal SIMD abridged cascade (`vpshrdvq`/shift + VCF mask + Micro-WFA + Hyyrö) | **PASS** — `100%` scalar DP oracle parity across `2,048` reads (`6.18 M reads/s`, `315.63x` speedup) | [`results/H3_avx512_abridged_realign.md`](results/H3_avx512_abridged_realign.md) |
| **H4** | Zero-BAM 4-KiB Anchor-Eroded `unsplit_delta` & Intron-Jaccard quantification | **PASS** — `288.93 M frags/s` synthetic, `100%` split & unsplit parity on 3 clinical `FRASER 2.0` BAMs | [`results/H4_inline_fraser_jaccard.md`](results/H4_inline_fraser_jaccard.md) |
| **H5** | Real human short-read RNA-seq + VCF (`GM12878` `rnavar`, 4-sample `Geuvadis chrX`) | **PASS** — `99.97%` (`rnavar`) & `100.00%` (`Geuvadis chrX`) locus concordance vs `STAR`, `97.09%` exact (`0 bp`) SJ $F_1$, `1.29M frags/s` (`2.58M reads/s`) | [`results/H5_real_data_e2e.md`](results/H5_real_data_e2e.md) |
| **H6** | Whole-human-genome (`GRCh38` `3.09 Gbp` + `GENCODE v46`) head-to-head vs `STAR 2.7.11b` & `HISAT2 2.2.1` | **PASS** — `25 / 25` chromosomes covered (`7.56x`–`31.4x` faster index vs `STAR`, `42.3x` vs `HISAT2`; `6.12x`–`6.74x` faster align vs `STAR`, `2.31x`–`2.41x` vs `HISAT2`; `96.18%` exact SJ $F_1$, `99.49%` `STAR` expressed genes recovered) | [`results/H6_whole_genome_head_to_head.md`](results/H6_whole_genome_head_to_head.md) |
| **H7** | Native Long-Read RNA-seq (`SG-NEx` ONT `directRNA` & `directcDNA`) vs `minimap2 2.28 -ax splice` | **PASS** — `95.84%` `minimap2` locus concordance (`81,190 reads/s`, `102.75 Mbp/s` on `SG-NEx`) | [`results/H7_long_read_rnaseq.md`](results/H7_long_read_rnaseq.md) |
| **H8** | Native VCF-Free RNA Variant/Indel Discovery, `ADAR` `A-to-I` Filtering, Bipartite `MEC` Phasing & `ASJ`/`ASE` | **PASS** — `52` germline het SNPs, `6` phased indels/MNPs, `R^2 = 0.880`, `MEC` conflict `0.31%` | [`results/H8_native_rna_phasing.md`](results/H8_native_rna_phasing.md) |
| **H9** | Whole-Human-Genome (`GRCh38` + `GENCODE v46`) Cohort Benchmark (`GIAB HG002` + `100` `SG-NEx`/`1000G` + `595` `Geuvadis`/`MAGE`/`HG002`) | **PASS** — `21.58 s` cluster `GRCh38` index build (`30.4 GiB` RSS), `82.61%` `hap.py` SNP precision on full `567,948 bp` `DP >= 4` callable BED & `0.00%` `whatshap` switch error on `HG002` dRNA (`101,643 reads/s`), `48,724 reads/s` (`61.56 Mbp/s`) across `3.59M` long reads, `101,965 frags/s` across `595` PE samples (`134.25M` PE fragments, `6,444` Intron-Jaccard Beta-Binomial + Logit-SVD cohort outliers across `452,373` junctions) | [`results/H9_large_scale_cohorts.md`](results/H9_large_scale_cohorts.md) |
| **B1–B6** | Ground-Truth Simulator (`pulsar-sim`), Competitor (`STAR`, `HISAT2`, `minimap2`), Variant/Phasing (`hap.py`, `whatshap`), Interop & Cohort Outlier (`AUPRC = 1.000`) Suites | **PASS** — All 6 cluster suites passed on `slurm-hpc` (`059a3a1`) | [`results/SUMMARY.md`](results/SUMMARY.md) |

### Resolved Documentation Contradictions (`#12`)

1. **Whole-Genome Index Memory Footprint (`16.21 GiB` vs `24.5 GiB` vs `37.1 GiB`):**
   - **`16.21 GiB` (`.pidx` serialized index tables):** Exact size of the on-disk / `mmap`-backed index structures for `GRCh38` + `GENCODE` (`8.00 GiB` primary $2^{27}$ 64-byte bucket table + `6.37 GiB` overflow bucket array + `1.44 GiB` 2-bit packed reference blocks + `0.40 GiB` transcript/window metadata).
   - **`24.5 GiB` (`H9` cohort runner RSS):** Process RSS when holding the whole-genome index alongside multi-sample FASTQ batches and per-sample splice-junction accumulators.
   - **`37.1 GiB` (in-process index build peak RSS):** Transient peak RSS when building `VariantSplicedIndex` from raw FASTA+GTF in the same process before temporary syncmer radix-sort buffers are dropped. Using `pulsar index --out genome.pidx` followed by `pulsar align --index genome.pidx` avoids rebuilding the index on every alignment run.
2. **Geuvadis Cohort Sample Counts (`4` vs `20` / `50` vs `464`):**
   - `data_manifest.toml` Tier B pins `4` `Geuvadis` `chrX_subset` samples (`ERR188383`, `ERR188428`, `ERR188454`, `ERR204916`) for fast `H5` validation.
   - `data_manifest_h9.toml` pins `593` whole-genome `Geuvadis` (`464` samples) and `MAGE` (`129` samples) paired-end runs (`20` used in the default `H9C` smoke slice; all `464 / 464` `Geuvadis` samples at `100%` depth = `13.24B` PE fragments + `129` `MAGE` + `HG002` = `594` PE samples / `13.32B` PE fragments / `26.63B` reads evaluated in the full `slurm-hpc` `H9` benchmark).
3. **ONT Long-Read Concordance & Mapping (`34.5%` vs `100%`):**
   - Earlier reports simultaneously cited `100%` `minimap2` locus concordance on `chr22` and `34.5%` recall on unannotated loci because: (a) the legacy `compare_loci_vs_minimap2` comparator ignored the chromosome ID (`(_, o_start, o_end)`), used a `±250 bp` window, and divided only by `both_mapped` reads, and (b) `H7` loaded `nanoseq/chr22_1-17500000.gtf` (which only annotates the first `17.5 Mbp` of the `50.8 Mbp` chromosome 22) without de novo genomic syncmer seeding outside GTF exons. Both defects are fixed (`#7`, `#8`) and all long-read accuracy claims are gated on chromosome-checked `agree_among_union_mapped_pct` and exact (`0 bp`) junction $F_1$.

---

## License

Dual-licensed under `MIT OR Apache-2.0`. External datasets fetched into `data/` remain governed by their respective upstream licences recorded in [`data_manifest.toml`](data_manifest.toml).

# `PULSAR` — Clean-Room Variant-Graph & Inline Aberrant-Splicing RNA-seq Aligner in Rust

> **PULSAR** is a clean-room, hardware-sympathetic Rust (`1.99.1`, Edition `2024`) short-read (`Illumina PE & SE`) and long-read (`ONT directRNA`, `ONT directcDNA`, `PacBio Iso-Seq`) RNA-seq aligner and quantifier combining Purine/Pyrimidine (`RY`) centered open syncmer pre-grouping, canonical intron-junction virtual mRNA window deduplication, 64-byte cache-line hash buckets with 24-slot coroutine prefetching and zero-copy `.pidx` `mmap`/`MAP_HUGETLB` serialization, horizontal SIMD abridged VCF/indel realignment with exact `I`/`D` CIGAR & inline `ASE` emission, strand-symmetric long-read collinear DP chaining with `1.1-pass` de novo splice junction discovery & soft-clip rescue, `3–27 bp` gap-bridge micro-exon scanning, and `MaxEnt`/`ESPRESSO_C`-inspired splice junction snapping, native VCF-free RNA variant + indel (`1–15 bp`) discovery + `ADAR` `A-to-I` / `APOBEC` `C-to-U` editing discrimination + bipartite `MEC` haplotype phasing (`--out-phased-vcf`, `--out-asj`), coordinate-sorted `zlib-rs` BGZF `.bam` (`--out-bam`) and reference-delta columnar `CRAM` v3.0 (`--out-cram`), inline gene/transcript read counting + `TPM`/`CPM` + `H1`/`H2` `ASE` (`--out-counts`), inline `Megadepth`/`mosdepth` prefix-sum `BedGraph` coverage (`--out-bedgraph`), `recount3` disjoint-exon base-coverage sums (`--out-exon-counts`), and `seqtk fqchk` + `samtools idxstats` + `Monorail` QC (`--out-qc`), and inline zero-BAM **Intron-Jaccard Beta-Binomial Screen** cohort outlier calling (`padj_fdr`) + `Outrigger`-compatible `SE`/`MXE` quantification.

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
  2. `crates/pulsar-io/src/hugepage.rs` — Linux `mmap` / `MAP_HUGETLB` / `madvise` page allocation; `align --index` reads the `.pidx` hash tables into owned, `MADV_HUGEPAGE`-advised buffers (`read_pidx_tables`), while the zero-copy `.pidx` mapping (`MmapFile`, `view_pidx_tables`) is only exercised by tests. Both check header magic, version, and byte lengths before slice construction.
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

Cohort aberrant-splicing screen over per-sample `--out-fraser` tables (`pulsar splice-screen -o out.tsv <sample>=<fraser.tsv>... [--panel <sample>=<fraser.tsv>]...`): with `N >= 100` samples (reported + panel) it writes beta-binomial BH-FDR calls (`padj <= 0.1`, `|dJ| >= 0.1`, denominator `>= 10`) and `out.tsv.samples.tsv` (calls per sample, `qc = FAIL` above 50); with `25 <= N < 100` it writes only the top `--top-k` (default 10) cells per sample by `p` (`rank` column, not calls); below 25 it refuses. `--all` writes every tested cell (denominator `>= 10`) with its `p_value` and `padj_fdr`, without the FDR, `|dJ|` or top-k cut and without `.samples.tsv` (for ranking metrics such as AUPRC); it is streamed in sample batches (about 2x the default run's memory instead of every cell at once), and an `-o` ending in `.gz` is gzip-compressed. Panel samples join the background and are not reported; they must come from the same tissue and library protocol as the reported samples (FRASER 2.0 guidance; the screen does not correct for batch on real cohorts). Calibration: [`results/v0.20_splice_screen.md`](results/v0.20_splice_screen.md). Opt-in `--null bb-ae` (#363) replaces the leave-one-out null by a FRASER-style cohort denoising autoencoder with a beta-binomial likelihood on the Intron-Jaccard ratios (junctions with `k >= 20` in one sample and 25 % quantile denominator `>= 10`; latent `q` by Gavish-Donoho + injected-outlier search unless `--latent-q`; per-junction ML `rho`; per-sample BY FDR, `--fdr-method bh` for BH); only junctions passing that filter are tested.

Stranded libraries: pass `--library-strand reverse` (dUTP-stranded, read 1 antisense to the transcript) or `--library-strand forward` (read 1 sense), or set `align.library_strand` in `--config`. `--out-counts` then assigns a fragment only to genes on its transcript strand (taken from read 1's orientation, or the opposite of read 2's when read 1 is unaligned), so antisense reads from an overlapping opposite-strand gene are no longer counted; a fragment with no same-strand gene stays unassigned. The default `none` counts genes on either strand and leaves every output unchanged ([#368](https://github.com/berntpopp/PULSAR/issues/368)).

Gene ASE options (short reads, `--out-counts` `h1_alt_count`/`h2_ref_count`/`ase_*` columns; both off by default, which leaves every output unchanged; [#370](https://github.com/berntpopp/PULSAR/issues/370)): `--ase-overlap all` (TOML `align.ase_overlap_all = true`) credits each het site to every gene with an exon covering it instead of the one best gene (`--ase-overlap best`, default), so a gene whose het sites sit in an exon shared with an overlapping gene keeps them. `--ase-from-calls` (TOML `align.ase_from_calls = true`) applies when no `--vcf` het sites are loaded: at the end of the run the inline genotyper's `0/1` SNV calls (the `--out-vcf` records; the genotyper runs even without `--out-vcf`) become unphased gene-ASE sites. Sites with the RNA-editing pattern are dropped: A>G unless every gene credited with the site is on `-`, T>C unless every such gene is on `+` (both are dropped where no gene, or genes of both strands, cover the site). With `--vcf` the option is ignored.

Two more opt-in `--out-counts` switches (#368): `--count-ambiguous drop` (TOML `align.count_drop_ambiguous = true`) leaves a fragment unassigned when it overlaps exons of two or more genes after the strand filter. For a spliced or long fragment, only genes touched by its 75 bp ends compete, so a gene nested in its intron does not make it ambiguous. `--count-multimappers unique` (TOML `align.count_unique_only = true`) skips fragments whose alignment has `NH > 1` (MAPQ `<= 3`) in the gene counts and in the mean fragment length; splice, ASE and QC outputs still use them. The defaults `assign` (the max-overlap gene gets the fragment) and `all` (a multi-mapper counts once, at its primary locus) leave every output unchanged.

Cohort expression outliers over per-sample `--out-counts` tables (`pulsar outrider -o out.tsv <sample>=<genes.tsv>...`): since v0.22 the default null is `--null nb-ae`, a two-sided negative-binomial tail under an in-sample NB autoencoder (Brechtmann 2018). Without `--latent-q` its encoding dimension is chosen automatically (Gavish-Donoho start plus an injected-outlier search) and written to `out.tsv.latent_q.tsv`; `--latent-q <q>` reproduces a run. `--null t` keeps the v0.21 Student-`t` caller and its `n/5` default `q`; `--fdr-method by` swaps the per-sample BH adjustment for Benjamini-Yekutieli ([`results/v0.22_outrider_qsel.md`](results/v0.22_outrider_qsel.md)).

Short-read junction recall (`#365`): `align.junction_exact_annot` is on by default since v0.22. An annotated or learned overhang hit then blocks the de novo junction search only when it has 0 edits, and an exact strict-canonical de novo overhang ties a 1-mismatch annotated one and wins on substitutions. Turn it off (v0.21 behaviour) with `junction_exact_annot = false` in `--config` or `PULSAR_JUNCTION_EXACT_ANNOT=0` (the env variable overrides `--config`); `<out>.config.toml` always records the setting. The long-read switch `align.junction_neutral_rank` (`PULSAR_JUNCTION_NEUTRAL_RANK=1`) stays off by default.

Short-read `.bam` output is always coordinate-sorted (`SO:coordinate`) with bounded memory: at most 1M read pairs stay in RAM, and each full batch is written as a gzip-compressed sorted run to `<out>.bam.pulsar-sort.<pid>/` next to the BAM, then merged at the end; plan for about 0.8 GB of free space there per million 2x150 pairs (25 GB at 30M, measured). The BAM is written to `<out>.bam.partial` and renamed when complete, so a failed run never leaves a complete-looking BAM. Both are removed on success or error; a job killed by a signal (e.g. a Slurm timeout or OOM kill) can leave them behind, so delete them by hand.

Short-read SAM/BAM records carry `NH:i`, `NM:i`, `AS:i`, `HI:i`, `XS:A` (spliced) and, with `--vcf`, `HP:i`/`PS:i` in the WhatsHap/IGV/DeepVariant sense: `HP:i:1`/`2` is the haplotype whose phased het alleles the mate carries, `PS:i` its VCF phase set (`FORMAT/PS`; `1` when the VCF has none). No `HP` is written when the mate covers no informative phased het, carries alleles of both haplotypes, or spans two phase sets; unphased (`0/1`) hets never set `HP`. PULSAR's own `--out-cram` stores `HP` but not `PS`.

Long-read fusion calls (`#364`, opt-in): `pulsar align --long <reads.fq> --out-fusions <out.tsv> [--fusion-min-reads <N>]` runs the split-read fusion detector (off by default to save CPU). A read is a candidate when its clipped tail (`>= 35` bp, not poly-A/T) re-aligns with MAPQ `>= 20` within 30 bp of the split to another contig, the opposite strand, or `> 500` kb away, and the 30 bp next to the junction on either partner do not repeat the other partner's own continuation (`>= 80 %` identity: paralogs, repeats). Candidates with the same contigs and strands whose breakpoints are within 10 bp on both sides are joined by single linkage into one call; a call and its reverse-strand twin (same breakpoints, both strands flipped, as unstranded cDNA gives) are merged into the larger one. The call filters below drop calls, and calls with fewer than `--fusion-min-reads` reads (default 2) are dropped. The TSV has one row per call, sorted by contig index and position: `chrom_a  bp_a_0b  strand_a  chrom_b  bp_b_0b  strand_b  n_reads  read_ids  gene_a  gene_b` (0-based lower-median breakpoints, `a` = 5' partner, `read_ids` comma-separated in input order (a read name that itself contains a comma is ambiguous), `gene_a`/`gene_b` the `--gtf` genes containing each breakpoint, comma-separated, `.` for none). With a SAM output, the primary of each read in a reported call gets `SA:Z` and is followed by one supplementary record (flag `0x800`, `SEQ`/`QUAL` `*`) whose `SA:Z` points back at the primary. The supplementary alignment's edit distance is not computed: its record has no `NM` tag and the `NM` field of the primary's `SA:Z` is `0`. Without `--out-fusions` the SAM is unchanged.

Short-read fusion calls (`#364`, opt-in): `pulsar align --pair <r1> <r2> (or --single <reads>) --out-fusions <out.tsv> [--fusion-min-reads <N>]` writes the same TSV from short reads. A mate is a split read when its soft clip of `>= 25` bp (the seeder needs a `k = 21` syncmer inside the clip) re-aligns uniquely (MAPQ `>= 20`, within 10 bp of the split) to another contig, the opposite strand, or `> 200` kb away, or when its own intron is `> 200` kb; a mate left unmapped (typically split near its middle) whose partner is uniquely placed is retried as two halves, the uniquely aligned half acting as the primary. Split reads give exact breakpoints and are grouped like long reads (10 bp single linkage, lower median). A discordant pair (unique mates on different contigs, the same strand, or `> 200` kb apart) adds support to a call when one mate lies on the 5' side of breakpoint `a` and the other on the 3' side of `b`, each within 100 kb and oriented like a fragment of the fused transcript. `n_reads`/`read_ids` count fragments (split or discordant, once each) and `--fusion-min-reads` (default 2) applies to that count. Short-read strands describe the junction-sense sequence with `a` on `+` where possible (the library strand is not used), so `a` is not necessarily the 5' gene. A clipped primary may tie with one other placement (`NH <= 2`: a read split near its middle ties with its other half, and some partners have paralogs) as long as the clip re-aligns uniquely, a spliced end block of `<= 8` bp next to the clip is not taken as the junction (the aligner may splice a few bases into the neighbouring annotated exon), and the paralog test of long reads applies. The short-read SAM/BAM output is unchanged (no `SA:Z`/supplementary records yet) and nothing extra runs without `--out-fusions`.

Fusion call filters (`#364`, both read types): calls with a mitochondrial partner are dropped. With `--gtf`, a call is kept only when both breakpoints lie in genes, the two sides share no gene, at least one breakpoint is within 10 bp of an annotated splice site (an internal exon boundary), a same-strand pair on one contig closer than 1 Mb (read-through, long intron) has both breakpoints at splice sites, and, when a side's gene appears in 3 or more calls of `>= 2` reads (a promiscuous artefact hub), the call has `>= 5` reads. On the B7 simulation (GRCh38, GENCODE v46) these filters cut the calls per sample at 2 reads from about 1,060 to 9 (short reads; recall 0.944, precision 0.140) and from 70 (ONT cDNA), 81 (ONT dRNA) and 1,230 (HiFi) to 15, 9 and 7 (recall 1.0, precision 0.16-0.38); see `results/v022_fusion_precision.md`.

---

## 4. Benchmark Status & Resolved Audit Contradictions (`#6`–`#12`)

> [!NOTE]
> **Verified BIH Cluster & Local Benchmarks (`slurm-hpc` SLURM `--exclusive` + `Ryzen 9 9950X`, `v0.15.0`):**
> All synthetic truth benchmarks (`B1`–`B6` via [`pulsar-sim`](https://github.com/berntpopp/pulsar-sim); score PULSAR v0.20+ output with pulsar-sim v0.2.1 or newer) and real-data/whole-genome suites (`H1`–`H9`) have been executed on exclusive 32–96-core `slurm-hpc` Cascade Lake nodes and verified with `.prov.json` provenance sidecars and [`results/ro-crate-metadata.json`](results/ro-crate-metadata.json). See [`results/SUMMARY.md`](results/SUMMARY.md) for the complete generated ledger.

| ID | Pillar / Benchmark | Status & Verified Cluster Result | Report |
|---|---|---|---|
| **H1** | Lock-free two-stage WC-radix binning (`4M` keys, Zipf $\alpha=1.35$) | **PASS** — `155.33 M keys/s` Zipfian (`4.47x` speedup vs shared `AtomicUsize`, `417` heavy sub-shards) | [`results/H1_ccd_skew_binning.md`](results/H1_ccd_skew_binning.md) |
| **H2** | 64B `PulsarHashBucket` + 24-slot coroutine `_mm_prefetch` (`1.0 GiB` table) | **PASS** — `218.63 M probes/s` (`10.12x` vs `SA` binary search, `3.19x` vs sync, `100%` hit parity) | [`results/H2_mlp_graph_traversal.md`](results/H2_mlp_graph_traversal.md) |
| **H3** | Horizontal SIMD abridged cascade (`vpshrdvq`/shift + VCF mask + Micro-WFA + Hyyrö) | **PASS** — `100%` scalar DP oracle parity across `2,048` reads (`6.25 M reads/s`, `324.11x` Zen 5 / `391.55x` Cascade Lake speedup) | [`results/H3_avx512_abridged_realign.md`](results/H3_avx512_abridged_realign.md) |
| **H4** | Zero-BAM 4-KiB Anchor-Eroded `unsplit_delta` & Intron-Jaccard quantification | **PASS** — `321.11 M frags/s` synthetic, `100%` split & unsplit parity on 3 clinical `FRASER 2.0` BAMs | [`results/H4_inline_fraser_jaccard.md`](results/H4_inline_fraser_jaccard.md) |
| **H5** | Real human short-read RNA-seq + VCF (`GM12878` `rnavar`, 4-sample `Geuvadis chrX`) | **PASS** — `99.43%` (`rnavar`) & `100.00%` (`Geuvadis chrX`) locus concordance vs `STAR`, `97.21%` exact (`0 bp`) SJ $F_1$, `1.28M frags/s` (`2.56M reads/s`) | [`results/H5_real_data_e2e.md`](results/H5_real_data_e2e.md) |
| **H6** | Whole-human-genome (`GRCh38` `3.09 Gbp` + `GENCODE v46`) head-to-head vs `STAR 2.7.11b` & `HISAT2 2.2.1` | **PASS** — `25 / 25` chromosomes covered (`15.10 s` Default / `12.51 s` `--low-mem` index build; `15.02 GiB` Default / `10.92 GiB` `--low-mem` prebuilt align RSS; `6.22x`–`7.19x` faster align vs `STAR`, `2.26x`–`2.48x` vs `HISAT2`; `96.36%` exact SJ $F_1$, `99.51%` `STAR` expressed genes recovered) | [`results/H6_whole_genome_head_to_head.md`](results/H6_whole_genome_head_to_head.md) |
| **H7** | Native Long-Read RNA-seq (`SG-NEx` ONT `directRNA` & `directcDNA`) vs `minimap2 2.28 -ax splice` | **PASS** — `95.44%` `minimap2` locus concordance (`76,197 reads/s`, `96.43 Mbp/s` on `SG-NEx`) | [`results/H7_long_read_rnaseq.md`](results/H7_long_read_rnaseq.md) |
| **H8** | Native VCF-Free RNA Variant/Indel Discovery, `ADAR` `A-to-I` Filtering, Bipartite `MEC` Phasing & `ASJ`/`ASE` | **PASS** — `60` germline het SNPs, `5` phased indels/MNPs, `R^2 = 0.926`, `MEC` conflict `2.94%` | [`results/H8_native_rna_phasing.md`](results/H8_native_rna_phasing.md) |
| **H9** | Whole-Human-Genome (`GRCh38` + `GENCODE v46`) Cohort Benchmark (`GIAB HG002` + `100` `SG-NEx`/`1000G` + `724` `Geuvadis`/`MAGE`/`HG002`) | **PASS** — `15.10 s` (`18.41 GiB` Default) / `12.51 s` (`12.65 GiB` `--low-mem`) cluster `GRCh38` index build, `83.33%` `hap.py` SNP precision on full `569,867 bp` `DP >= 4` callable BED & `0.00%` `whatshap` switch error on `HG002` dRNA (`89,383 reads/s`), `42,627 reads/s` (`53.85 Mbp/s`) across `3.59M` long reads, `88,989 frags/s` across `724` PE samples (`4.12B` PE fragments, `1,897` Intron-Jaccard Beta-Binomial + Logit-SVD cohort outliers across `2,074,275` junctions) | [`results/H9_large_scale_cohorts.md`](results/H9_large_scale_cohorts.md) |
| **B1–B6** | Ground-Truth Simulator (`pulsar-sim`), Competitor (`STAR`, `HISAT2`, `minimap2`), Variant/Phasing (`hap.py`, `whatshap`), Interop & Cohort Outlier (`AUPRC = 0.962`) Suites | **PASS** — All 6 cluster suites passed on `slurm-hpc` (`753ea73`) | [`results/SUMMARY.md`](results/SUMMARY.md) |

### Resolved Documentation Contradictions (`#12`)

1. **Whole-Genome Index Memory Footprint (`9.8 GiB` / `5.7 GiB` `.pidx` & `15.0 GiB` / `10.9 GiB` RSS in `v0.14.0`):**
   - **Default Mode (`b = 27`, `9.8 GiB` `.pidx`):** Uses an `8.00 GiB` primary $2^{27}$ 64-byte bucket table (`443M` seeds, zero seed loss), achieving **`15.02 GiB` peak RSS** when loading a prebuilt `.pidx` and **`18.41 GiB` peak RSS** when building in-memory from raw `GRCh38` FASTA + `GENCODE v46` GTF (`15.10 s`).
   - **`--low-mem` Mode (`b = 26`, `5.7 GiB` `.pidx`):** Preserves 100% of exonic (`±512 bp`), splice-flank, and virtual-transcript syncmers while thinning deep intronic/intergenic seeds by 2x (`264M` seeds, $2^{26}$ primary buckets = `4.00 GiB`), achieving **`10.92 GiB` peak RSS** when loading a prebuilt `.pidx` and **`12.65 GiB` peak RSS** during index build (`12.51 s`) with `100.000%` expressed-gene (`>= 5`) and `99.997%` confident splice-junction recall.
   - **`v0.20.4` dense `.pidx` v3:** the 64-byte buckets are stored as a dense table (records sorted by bucket + a `u32` offset per bucket): the `GRCh38` hash drops from `8.36` to `3.41 GiB` and the `.pidx` from `10.55` to `5.24 GB`, with byte-identical alignments. A v2 `.pidx` still loads (converted exactly at load, with the v2 load peak); rebuild it with `pulsar index` for the smaller file ([`results/v0.21_dense_pidx.md`](results/v0.21_dense_pidx.md)).
   - **`.pidx` and the FASTA:** a `.pidx` stores each contig's sequence and `@SQ` digest; loading it checks the `--fasta` only by contig count and lengths, so the stored sequences and digests are trusted as-is. Pass the FASTA the index was built from.
2. **Geuvadis Cohort Sample Counts (`4` vs `20` / `50` vs `464`):**
   - `data_manifest.toml` Tier B pins `4` `Geuvadis` `chrX_subset` samples (`ERR188383`, `ERR188428`, `ERR188454`, `ERR204916`) for fast `H5` validation.
   - `data_manifest_h9.toml` pins `593` whole-genome `Geuvadis` (`464` samples) and `MAGE` (`129` samples) paired-end runs (`20` used in the default `H9C` smoke slice; all `464 / 464` `Geuvadis` samples at `100%` depth = `13.24B` PE fragments + `129` `MAGE` + `HG002` = `594` PE samples / `13.32B` PE fragments / `26.63B` reads evaluated in the full `slurm-hpc` `H9` benchmark).
3. **ONT Long-Read Concordance & Mapping (`34.5%` vs `100%`):**
   - Earlier reports simultaneously cited `100%` `minimap2` locus concordance on `chr22` and `34.5%` recall on unannotated loci because: (a) the legacy `compare_loci_vs_minimap2` comparator ignored the chromosome ID (`(_, o_start, o_end)`), used a `±250 bp` window, and divided only by `both_mapped` reads, and (b) `H7` loaded `nanoseq/chr22_1-17500000.gtf` (which only annotates the first `17.5 Mbp` of the `50.8 Mbp` chromosome 22) without de novo genomic syncmer seeding outside GTF exons. Both defects are fixed (`#7`, `#8`) and all long-read accuracy claims are gated on chromosome-checked `agree_among_union_mapped_pct` and exact (`0 bp`) junction $F_1$.

---

## License

Dual-licensed under `MIT OR Apache-2.0`. External datasets fetched into `data/` remain governed by their respective upstream licences recorded in [`data_manifest.toml`](data_manifest.toml).

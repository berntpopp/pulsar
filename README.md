# `PULSAR` — Clean-Room Variant-Graph & Inline Aberrant-Splicing RNA-seq Aligner in Rust

> **PULSAR** is a clean-room, hardware-sympathetic Rust (`1.99.1`, Edition `2024`) short-read (`Illumina PE`) and long-read (`ONT directRNA`, `ONT directcDNA`, `PacBio Iso-Seq`) RNA-seq aligner and quantifier combining Purine/Pyrimidine (`RY`) centered open syncmer pre-grouping, canonical intron-junction virtual mRNA window deduplication, 64-byte AVX-512 cache-line hash buckets with 24-slot coroutine prefetching and zero-copy `.pidx` `mmap`/`MAP_HUGETLB` serialization, horizontal AVX-512 abridged VCF/indel realignment with exact `I`/`D` CIGAR & inline `ASE` emission, single-pass strand-symmetric long-read collinear DP chaining with `1.1-pass` deferred soft-clip rescue, `3–27 bp` gap-bridge micro-exon scanning, and `MaxEnt`/`ESPRESSO_C` splice junction snapping, native VCF-free RNA variant + indel (`1–15 bp`) discovery + `ADAR` `A-to-I` / `APOBEC` `C-to-U` editing discrimination + bipartite `MEC` haplotype phasing (`--out-phased-vcf`, `--out-asj`), coordinate-sorted `zlib-rs` BGZF `.bam` (`--out-bam`) and reference-delta columnar `CRAM` v3.0 (`--out-cram`, `17.1x`–`21.3x` smaller than `SAM`), inline zero-overhead gene/transcript read counting + `TPM`/`CPM` + `H1`/`H2` `ASE` (`--out-counts`), and inline zero-BAM `FRASER 2.0` Intron Jaccard + Empirical Bayes Beta-Binomial cohort outlier (`padj_fdr`) + `Outrigger` `SE`/`MXE` quantification.

---

## 1. Documentation & Ledger Map

| Document | Description |
|---|---|
| **[`ARCHITECTURE.md`](ARCHITECTURE.md)** | Hardware-calibrated 5-pillar systems blueprint and smoke-test mathematical specifications |
| **[`AGENTS.md`](AGENTS.md)** | Clean-room rules, `<= 700 LOC` file budget, safety/SIMD discipline, and crate DAG (`CLAUDE.md` imports it) |
| **[`STATUS.md`](STATUS.md)** | Workstream status and measured `Zen 5` (`9950X`) + whole-genome `GRCh38` (`H1`–`H9`) benchmark summary |
| **[`experiments/HYPOTHESES.md`](experiments/HYPOTHESES.md)** | Falsifiable hypotheses (`H1`–`H9`), gates, and exact CLI invocations |
| **[`data_manifest.toml`](data_manifest.toml)** | SHA-256-pinned public datasets (`GIAB GM12878`, `GIAB HG002`, `Geuvadis`, `Ensembl GRCh38`, `FRASER 2.0` BAMs, `SG-NEx` ONT 6-cell-line cohort) |

---

## 2. Crate DAG

```text
pulsar-core  (pure, sync, zero filesystem I/O: seq, binning, index, realign, splicing, aligner, aligner_long, phasing)
    ▲
pulsar-io    (streaming FASTA/FASTQ.gz/GTF/VCF.gz/BAM v1, Parallel BGZF BAM writer, HugePages/.pidx mmap, GA4GH refget/SAM/VRS)
    ▲
pulsar-eval  (H1–H4 hardware smoke-test suite, H5 short-read + STAR/FRASER, H6 whole-genome, H7–H8 ONT phasing, H9 20-sample cohort)
    ▲
pulsar-cli   (`pulsar` binary: `smoke [h1..h5|h7|h8|h9|all]`, `bench [--pair|--long]`, and `ga4gh-header` subcommands)
```

---

## 3. Quickstart & Verification

```bash
# 1. Fetch and SHA-256-verify all 33 public test datasets into gitignored data/raw/
python3 scripts/fetch_data.py

# 2. Run full workspace quality & coverage gates (fmt, clippy, <=700 LOC, nextest, doctest, docs, shear, typos, deny, >=90% cov)
./scripts/check.sh full && ./scripts/check.sh cov

# 3. Execute Zen 5 AVX-512 hardware, short-read, and ONT long-read smoke suite (writes results/H1..H5, H7.md)
RUSTFLAGS="-C target-cpu=native" ./scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke all
RUSTFLAGS="-C target-cpu=native" ./scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h7

# 4. Benchmark paired-end short-read or single-end ONT/Iso-Seq long-read FASTQ(s)
RUSTFLAGS="-C target-cpu=native" cargo run --release -p pulsar-cli -- bench \
  --fasta data/raw/ensembl_grch38/Homo_sapiens.GRCh38.dna.chromosome.22.fa.gz \
  --gtf data/raw/nanoseq/chr22_1-17500000.gtf \
  --long data/raw/nanoseq/K562_directcDNA_replicate4.fastq.gz \
  --primary-only

# 5. Emit GA4GH SAM v1.6 header with refget v2.0 `AN:ga4gh:SQ.<sha512t24u>` identifiers
cargo run --release -p pulsar-cli -- ga4gh-header data/raw/rnavar/genome.fasta
```

---

## 4. Measured Benchmarks (`H1`–`H9` — All `PASS`)

| ID | Pillar / Benchmark | Measured Result | Report |
|---|---|---|---|
| **H1** | Lock-free two-stage WC-radix binning (`4M` keys, Zipf $\alpha=1.35$) | **`133.73 M keys/s`** (`144.19 M/s` uniform), **`3.69x`** vs shared `AtomicUsize`, `1.078x` skew slowdown | [`results/H1_ccd_skew_binning.md`](results/H1_ccd_skew_binning.md) |
| **H2** | 64B `PulsarHashBucket` + 24-slot coroutine `_mm_prefetch` (`1.0 GiB` table) | **`230.49 M probes/s`** (`Huge2M`) / **`227.62 M/s`** (`4K`), **`12.32x`** vs `SA` bsearch, **`3.45x`** vs `Sync`, `100%` parity | [`results/H2_mlp_graph_traversal.md`](results/H2_mlp_graph_traversal.md) |
| **H3** | Horizontal AVX-512 abridged cascade (`vpshrdvq` + VCF mask + Micro-WFA + Hyyrö) | **`6.50 M reads/s`** (`153.93 ns/read`, 1T), **`335.17x`** vs scalar DP, **`100%`** (`2048/2048`) parity | [`results/H3_avx512_abridged_realign.md`](results/H3_avx512_abridged_realign.md) |
| **H4** | Zero-BAM 4-KiB Anchor-Eroded `FRASER 2.0` Jaccard & `Outrigger` `SE`/`MXE` | **`253.67 M PE frags/s`**, **`100%`** split & unsplit parity on 3 clinical `FRASER 2.0` BAMs | [`results/H4_inline_fraser_jaccard.md`](results/H4_inline_fraser_jaccard.md) |
| **H5** | Real human RNA-seq + VCF (`GM12878` `rnavar`, 4-sample `Geuvadis chrX`, `GRCh38 chr22`) | **`99.97%`** (`3515/3516`) & **`100.00%`** (`4000/4000`) `STAR` concordance, **`99.94%`** (`5018/5021`) unclipped split-read recall, **`74.49%`** exact `I`/`D` indel CIGAR match, **`3.75 M PE frags/s`**; `chr22` indexed in **`113.8 ms`** (**`446.6 Mbp/s`**) | [`results/H5_real_data_e2e.md`](results/H5_real_data_e2e.md) |
| **H6** | Whole-human-genome (`GRCh38` `3.09 Gbp` + `GENCODE v33` `227,912` tx) & `1M` PE (`2M` reads) vs `STAR 2.7.11b` & `minimap2 2.28` | `GRCh38` + `GENCODE v33` (`565,897` canonical intron windows, `2.12x` reduction) indexed in **`19.02 s`** (**`4.16x`–`7.10x`** vs `minimap2`, **`> 42x`–`113x`** vs `STAR`); `1M` PE aligned in **`1.545 s`** (**`647.3K frags/s` = `2,330M/hr`** on `GRCh38`, **`527,525` spliced**, **`4.61x`–`11.65x`** kernel / **`14.2x`–`28.0x`** wall vs `STAR 2.7.11b`, **`10.67x`–`20.98x`** vs `minimap2`); **`5.93 M frags/s`** (`168.6 ms` for `1M` PE) on `Zen 5` `chrX` (**`25.9x`** vs `minimap2`) | [`results/H6_whole_genome_head_to_head.md`](results/H6_whole_genome_head_to_head.md) |
| **H7** | Native Long-Read RNA-seq (`SG-NEx` ONT `directRNA` & `directcDNA` `MCF7`/`K562` on `GRCh38 chr22` & whole-genome `GRCh38` + `GENCODE v33`) vs `minimap2 2.31 -ax splice` | **`99.27%`** (`1772/1785`) mapped & **`95.49%`** (`1692/1772`) `minimap2` concordance in **`10.41 ms`** (**`171.4K reads/s`, `216.92 Mbp/s`**, **`237.6x`** vs `minimap2`); `100K` ONT (`126.50 Mbp`) in **`279.22 ms`** (**`358.0K reads/s`, `453.04 Mbp/s`**, **`324.4x`** vs `minimap2` `90.57 s`) on `Zen 5` `chr22` and **`1.239 s`** (**`80.7K reads/s`, `102.07 Mbp/s`, `99.78%` mapped**) on full `3.09 Gbp` `GRCh38` + `GENCODE v33` | [`results/H7_long_read_rnaseq.md`](results/H7_long_read_rnaseq.md) |
| **H8** | Native VCF-Free RNA-seq Variant & Indel (`1–15 bp`) Discovery, `ADAR` `A-to-I` Filtering, `1.1-Pass` Soft-Clip Rescue + `ESPRESSO_C` Junction Snapping + `3–27 bp` Micro-Exons + `circRNA`, Bipartite `MEC` Phasing & Clinical `ASJ`/`ASE` (`v0.5.0`) vs `longcallR v2.0.0` & `WhatsHap 2.3` | **`47` germline het SNPs + `2` phased indels** (**`100%` `12/12` phase concordance / `0` switch errors**), **`1` `ADAR` `A-to-I`** & **`1` `APOBEC` `C-to-U`** sites, **`10` multi-SNP Phase Sets (`PS`)** up to **`45,411 bp`**, **`38` noisy ONT junctions snapped (`ESPRESSO_C`)**, **`1` `1.1-pass` novel-junction overhang rescued**, **`54` phased `ASJ` splice junctions** in **`69.18 ms`** (**`47.9x`–`176.7x` faster** than `minimap2 + longcallR`, **`105.3x`–`431.9x` faster** than `minimap2 + bcftools + WhatsHap`) | [`results/H8_native_rna_phasing.md`](results/H8_native_rna_phasing.md) |
| **H9** | Whole-Human-Genome (`GRCh38` `3.09 Gbp` + `GENCODE v46` `254K+` tx) **505-Sample (`249.69M`-Read)** Open RNA-seq Cohort Benchmark (`GIAB HG002` + `SG-NEx` + `1000G PacBio HiFi Iso-Seq` + `PromethION dRNA` + `464` `Geuvadis` + `29` `MAGE` `2x150bp`) vs `minimap2 2.28`, `bcftools 1.21`, & `Salmon 2.10.0` | `GRCh38` + `GENCODE v46` (`611,826` splice windows) built in **`17.80 s`** (`173.55 Mbp/s`, **`4.34x` faster** than `minimap2`); **`H9A` (`HG002` `75K` ONT `dRNA`):** **`72.25%` (`54,184`) mapped** vs `minimap2` **`34.50%`** (**`2.09x` more**), **`1.23 s`** (**`60,988 reads/s`**, **`189.9x` faster** than `mm2+bcftools`), **`100.00%` Precision (`74/74`) / `92.50%` Recall / `96.10%` `F1`**, **`0 / 15` (`0.00%`) GIAB `SER`**; **`H9B` (`1.31M` Long Reads: `SG-NEx` + `1000G_HG00512_Full` `100K` PacBio HiFi `100.0%` mapped at `31.65 Mbp/s` + `PromethION_Full_dRNA` `1.06M` uncut reads):** `24,011` het SNPs, `5,434` indels, `1,726` `PS` (`98,084` phased reads), `28,635` `ASJ`; **`H9C` (`494` PE Samples = `124.15M` PE frags / `248.30M` reads):** **`96.02%` (`119.21M`) mapped** in **`616.34 s`** (**`201,431 PE frags/s` = `402,862 reads/s`**, peaking at **`240,724 PE frags/s`** on 100% full-depth `MAGE` `2x150bp` — **`1.15x`–`1.74x` faster** than `Salmon 2.10.0` with **`r = 0.9791`** gene-count concordance), **`483` significant `FRASER 2.0` cohort outliers** (`423,463` SJs), and **`17.1x`–`21.3x` smaller** output via Columnar `CRAM` v3.0 (`--out-cram`) | [`results/H9_large_scale_cohorts.md`](results/H9_large_scale_cohorts.md) |

---

## License

Dual-licensed under `MIT OR Apache-2.0`. External datasets fetched into `data/` remain governed by their respective upstream licences recorded in [`data_manifest.toml`](data_manifest.toml).

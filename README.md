# `PULSAR` — Clean-Room Variant-Graph & Inline Aberrant-Splicing RNA-seq Aligner in Rust

> **PULSAR** is a clean-room, hardware-sympathetic Rust (`1.99.1`, Edition `2024`) RNA-seq aligner combining Purine/Pyrimidine (`RY`) centered open syncmer pre-grouping, 64-byte AVX-512 cache-line hash buckets with 24-slot coroutine prefetching, horizontal AVX-512 abridged VCF/indel realignment, and inline zero-BAM `FRASER 2.0` Intron Jaccard + `Outrigger` `SE`/`MXE` splice tensor quantification.

---

## 1. Documentation & Ledger Map

| Document | Description |
|---|---|
| **[`ARCHITECTURE.md`](ARCHITECTURE.md)** | Hardware-calibrated 5-pillar systems blueprint and smoke-test mathematical specifications |
| **[`AGENTS.md`](AGENTS.md)** | Clean-room rules, `<= 700 LOC` file budget, safety/SIMD discipline, and crate DAG (`CLAUDE.md` imports it) |
| **[`STATUS.md`](STATUS.md)** | Workstream status and measured `Zen 5` (`9950X`) + whole-genome `GRCh38` (`H1`–`H6`) benchmark summary |
| **[`experiments/HYPOTHESES.md`](experiments/HYPOTHESES.md)** | Falsifiable hypotheses (`H1`–`H6`), gates, and exact CLI invocations |
| **[`data_manifest.toml`](data_manifest.toml)** | SHA-256-pinned public datasets (`GIAB GM12878`, `Geuvadis chrX`, `Ensembl GRCh38 chr22`, `FRASER 2.0` BAMs) |

---

## 2. Crate DAG

```text
pulsar-core  (pure, sync, zero filesystem I/O: seq, binning, index, realign, splicing, aligner)
    ▲
pulsar-io    (streaming FASTA/FASTQ.gz/GTF/VCF.gz/BAM v1, Linux HugePages, GA4GH refget/SAM v1.6/VRS v1.3)
    ▲
pulsar-eval  (H1–H4 hardware smoke-test suite, H5 real human RNA-seq + STAR/FRASER oracle, H6 whole-genome bench)
    ▲
pulsar-cli   (`pulsar` binary: `smoke`, `bench`, and `ga4gh-header` subcommands)
```

---

## 3. Quickstart & Verification

```bash
# 1. Fetch and SHA-256-verify all 24 public test datasets into gitignored data/raw/
python3 scripts/fetch_data.py

# 2. Run full workspace quality gates (fmt, clippy, <=700 LOC, nextest, doctest, docs, shear, typos, deny)
./scripts/check.sh full

# 3. Execute Zen 5 AVX-512 hardware & real-data smoke suite (writes results/H1..H5.md)
RUSTFLAGS="-C target-cpu=native" ./scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke all

# 4. Benchmark custom / whole-genome FASTA + GTF + VCF + paired-end FASTQ(s)
RUSTFLAGS="-C target-cpu=native" cargo run --release -p pulsar-cli -- bench \
  --fasta data/raw/rnasplice_chrx/X.fa.gz \
  --gtf data/raw/rnasplice_chrx/genes_chrX.gtf \
  --pair data/raw/rnasplice_chrx/ERR188383_chrX_1.fastq.gz data/raw/rnasplice_chrx/ERR188383_chrX_2.fastq.gz

# 5. Emit GA4GH SAM v1.6 header with refget v2.0 `AN:ga4gh:SQ.<sha512t24u>` identifiers
cargo run --release -p pulsar-cli -- ga4gh-header data/raw/rnavar/genome.fasta
```

---

## 4. Measured Benchmarks (`H1`–`H6` — All `PASS`)

| ID | Pillar / Benchmark | Measured Result | Report |
|---|---|---|---|
| **H1** | Lock-free two-stage WC-radix binning (`4M` keys, Zipf $\alpha=1.35$) | **`126.91 M keys/s`** (`143.83 M/s` uniform), **`3.64x`** vs shared `AtomicUsize`, `1.133x` skew slowdown | [`results/H1_ccd_skew_binning.md`](results/H1_ccd_skew_binning.md) |
| **H2** | 64B `PulsarHashBucket` + 24-slot coroutine `_mm_prefetch` (`1.0 GiB` table) | **`218.50 M probes/s`** (`4K`) / **`196.59 M/s`** (`HugePage`), **`11.20x`** vs `SA` bsearch, **`4.04x`** vs `Sync`, `100%` parity | [`results/H2_mlp_graph_traversal.md`](results/H2_mlp_graph_traversal.md) |
| **H3** | Horizontal AVX-512 abridged cascade (`vpshrdvq` + VCF mask + Micro-WFA + Hyyrö) | **`6.46 M reads/s`** (`154.74 ns/read`, 1T), **`352.19x`** vs scalar DP, **`100%`** (`2048/2048`) parity | [`results/H3_avx512_abridged_realign.md`](results/H3_avx512_abridged_realign.md) |
| **H4** | Zero-BAM 4-KiB Anchor-Eroded `FRASER 2.0` Jaccard & `Outrigger` `SE`/`MXE` | **`240.25 M PE frags/s`**, **`100%`** split & unsplit parity on 3 clinical `FRASER 2.0` BAMs | [`results/H4_inline_fraser_jaccard.md`](results/H4_inline_fraser_jaccard.md) |
| **H5** | Real human RNA-seq + VCF (`GM12878` `rnavar`, 4-sample `Geuvadis chrX`, `GRCh38 chr22`) | **`99.97%`** (`3515/3516`) & **`100.00%`** (`4000/4000`) `STAR` concordance at **`3.69 M PE frags/s`** (`1,488` `ALT`-phased); `chr22` indexed in **`104.8 ms`** (**`485.03 Mbp/s`**) | [`results/H5_real_data_e2e.md`](results/H5_real_data_e2e.md) |
| **H6** | Whole-human-genome (`GRCh38` `3.09 Gbp` + `GENCODE v33` `227,912` tx) & `1M` PE (`2M` reads) vs `STAR 2.7.11b` & `minimap2 2.28` | `GRCh38` + `GENCODE v33` indexed in **`33.16 s`** (**`4.16x`** vs `minimap2`, **`> 42x`** vs `STAR`); `1M` PE aligned in **`3.038 s`** (`329.2K` frags/s = `1,185M/hr` on `GRCh38`, **`4.61x`–`5.93x`** kernel / **`12.7x`–`14.2x`** wall vs `STAR 2.7.11b`, **`10.67x`** kernel / **`21.59x`** wall vs `minimap2`); **`6.11 M frags/s`** (`163.5 ms` for `1M` PE) on `Zen 5` `chrX` (**`26.7x`** vs `minimap2`) | [`results/H6_whole_genome_head_to_head.md`](results/H6_whole_genome_head_to_head.md) |

---

## License

Dual-licensed under `MIT OR Apache-2.0`. External datasets fetched into `data/` remain governed by their respective upstream licences recorded in [`data_manifest.toml`](data_manifest.toml).

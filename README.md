# `PULSAR` — Clean-Room Variant-Graph & Inline Aberrant-Splicing RNA-seq Aligner in Rust

> **PULSAR** is a clean-room, hardware-sympathetic Rust (`1.99.1`, Edition `2024`) RNA-seq aligner combining Purine/Pyrimidine (`RY`) centered open syncmer pre-grouping, 64-byte AVX-512 cache-line hash buckets with 24-slot coroutine prefetching, horizontal AVX-512 abridged VCF/indel realignment, and inline zero-BAM `FRASER 2.0` Intron Jaccard + `Outrigger` `SE`/`MXE` splice tensor quantification.

---

## 1. Documentation & Ledger Map

| Document | Description |
|---|---|
| **[`ARCHITECTURE.md`](ARCHITECTURE.md)** | Hardware-calibrated 5-pillar systems blueprint and smoke-test mathematical specifications |
| **[`AGENTS.md`](AGENTS.md)** | Clean-room rules, `<= 700 LOC` file budget, safety/SIMD discipline, and crate DAG (`CLAUDE.md` imports it) |
| **[`STATUS.md`](STATUS.md)** | Workstream status and measured AMD Ryzen 9 9950X (Zen 5) benchmark summary |
| **[`experiments/HYPOTHESES.md`](experiments/HYPOTHESES.md)** | Falsifiable hypotheses (`H1`–`H5`), gates, and exact CLI invocations |
| **[`data_manifest.toml`](data_manifest.toml)** | SHA-256-pinned public datasets (`GIAB GM12878`, `Geuvadis chrX`, `Ensembl GRCh38 chr22`, `FRASER 2.0` BAMs) |

---

## 2. Crate DAG

```text
pulsar-core  (pure, sync, zero filesystem I/O: seq, binning, index, realign, splicing, aligner)
    ▲
pulsar-io    (streaming FASTA/FASTQ.gz/GTF/VCF.gz/BAM v1, Linux HugePages, GA4GH refget/SAM v1.6/VRS v1.3)
    ▲
pulsar-eval  (H1–H4 hardware smoke-test suite & H5 real human RNA-seq + STAR/FRASER oracle harness)
    ▲
pulsar-cli   (`pulsar` binary: smoke benchmarks, JSON/Markdown result emitter, GA4GH SAM header utility)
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

# 4. Emit GA4GH SAM v1.6 header with refget v2.0 `AN:ga4gh:SQ.<sha512t24u>` identifiers
cargo run --release -p pulsar-cli -- ga4gh-header data/raw/rnavar/genome.fasta
```

---

## 4. Measured Benchmarks (AMD Ryzen 9 9950X, Zen 5 AVX-512)

| ID | Pillar | Measured Result | Report |
|---|---|---|---|
| **H1** | Lock-free two-stage WC-radix binning (`4M` keys, Zipf $\alpha=1.35$) | **`112.00 M keys/s`** (`133.20 M/s` uniform), **`3.62x`** vs shared `AtomicUsize` | [`results/H1_ccd_skew_binning.md`](results/H1_ccd_skew_binning.md) |
| **H2** | 64B `PulsarHashBucket` + 24-slot coroutine `_mm_prefetch` (`1.0 GiB` table) | **`156.09 M probes/s`** (1T), **`8.69x`** vs 128-MiB `SA` bsearch, **`2.32x`** vs `Sync`, `100%` parity | [`results/H2_mlp_graph_traversal.md`](results/H2_mlp_graph_traversal.md) |
| **H3** | Horizontal AVX-512 abridged cascade (`vpshrdvq` + VCF mask + Micro-WFA + Hyyrö) | **`6.01 M reads/s`** (`166.40 ns/read`, 1T), **`330.55x`** vs scalar DP, **`100%`** (`2048/2048`) parity | [`results/H3_avx512_abridged_realign.md`](results/H3_avx512_abridged_realign.md) |
| **H4** | Zero-BAM 4-KiB Anchor-Eroded `FRASER 2.0` Jaccard & `Outrigger` `SE`/`MXE` | **`215.32 M PE frags/s`**, **`100%`** split & unsplit parity on 3 clinical `FRASER 2.0` BAMs | [`results/H4_inline_fraser_jaccard.md`](results/H4_inline_fraser_jaccard.md) |
| **H5** | Real human RNA-seq + VCF (`GM12878` `chr22`, 4-sample `Geuvadis chrX`, `GRCh38 chr22`) | **`99.97%`** (`3444/3445`) & **`100.00%`** (`3893/3893`) `STAR` concordance at **`2.04 M PE frags/s`**; `chr22` indexed at **`59.70 Mbp/s`** | [`results/H5_real_data_e2e.md`](results/H5_real_data_e2e.md) |

---

## License

Dual-licensed under `MIT OR Apache-2.0`. External datasets fetched into `data/` remain governed by their respective upstream licences recorded in [`data_manifest.toml`](data_manifest.toml).

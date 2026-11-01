# PULSAR Status

Updated: 2026-11-02

## Workstreams

| Wave | Scope | Status |
|---|---|---|
| 0 | Architectural Blueprint & 30-codebase audit ([`ARCHITECTURE.md`](ARCHITECTURE.md)) | DONE |
| 1 | Repo setup (`Rust 1.99.1`, Edition 2024, `clippy.toml`, `deny.toml`, `scripts/check.sh` `700 LOC` rule), `data_manifest.toml` + `scripts/fetch_data.py` (`24` public files, `19.5 MiB`) | DONE |
| 2 | `pulsar-core` TDD implementation (`seq`, `binning`, `index`, `realign`, `splicing`, `aligner`) | DONE |
| 3 | `pulsar-io` (`FASTA`/`FASTQ.gz`/`GTF`/`VCF.gz`/`BAM` + `HugePages` + `GA4GH` `refget`/`SAM` v1.6/`VRS` v1.3), `pulsar-eval`, `pulsar-cli` | DONE |
| 4 | Hardware Smoke Tests (`H1`–`H5`) execution on AMD Ryzen 9 9950X (Zen 5) & `results/` ledger | DONE |

## Hypotheses Progress (`experiments/HYPOTHESES.md`)

| ID | Short Name | Measured Result (AMD Ryzen 9 9950X, Zen 5) | Verdict | Result File |
|---|---|---|---|---|
| H1 | Lock-free two-stage WC-radix binning under Zipfian skew (`alpha=1.35`) | `112.00 M` keys/s (`133.20 M` uniform), `3.62x` vs shared `AtomicUsize`, `414` sub-shards | `PASS` | [`results/H1_ccd_skew_binning.md`](results/H1_ccd_skew_binning.md) |
| H2 | 64B `PulsarHashBucket` + 24-slot coroutine `_mm_prefetch` (`1.0 GiB` table) | `156.09 M` probes/s (1T), `8.69x` vs 128-MiB `SA` bsearch, `2.32x` vs `Sync` (Zen 5 448-entry ROB overlaps `Sync`), `100%` hit parity | `CHECK` (`8.69x` SA / `2.32x` Sync) | [`results/H2_mlp_graph_traversal.md`](results/H2_mlp_graph_traversal.md) |
| H3 | Horizontal Zen 5 AVX-512 abridged cascade (`vpshrdvq` + dual-bitplane VCF + Micro-WFA + Hyyrö) | `6.01 M` reads/s (`166.40 ns`/read, 1T), `330.55x` vs scalar banded DP, `85.12%` Tier-0 exit, `2048/2048` (`100%`) oracle parity | `PASS` | [`results/H3_avx512_abridged_realign.md`](results/H3_avx512_abridged_realign.md) |
| H4 | Inline zero-BAM `FRASER 2.0` Jaccard (`c=0.1`), 4-KiB Anchor-Eroded `unsplit_delta` & `Outrigger` `SE`/`MXE` | `215.32 M` PE frags/s (16C/32T), `100%` split & unsplit parity on 3 clinical `FRASER 2.0` BAMs (`4,836` frags), `3,072 SE` + `1,024 MXE` | `PASS` | [`results/H4_inline_fraser_jaccard.md`](results/H4_inline_fraser_jaccard.md) |
| H5 | End-to-end real human spliced + VCF alignment (`GM12878` `chr22` + 4-sample `Geuvadis chrX` + `GRCh38 chr22`) | `99.97%` (`3444/3445`) `GM12878` `STAR` concordance (`23` `ALT`-phased); `100.00%` (`3893/3893`) `Geuvadis` `STAR` concordance at `2.04 M` PE frags/s (`553` Jaccard introns, `13` `SE`); `50.8 Mbp` `chr22` indexed at `59.70 Mbp/s` | `PASS` | [`results/H5_real_data_e2e.md`](results/H5_real_data_e2e.md) |

# PULSAR Status

Updated: 2026-11-01

## Workstreams

| Wave | Scope | Status |
|---|---|---|
| 0 | Architectural Blueprint & 30-codebase audit ([`ARCHITECTURE.md`](ARCHITECTURE.md)) | DONE |
| 1 | Repo setup (`Rust 1.99.1`, Edition 2024, `clippy.toml`, `deny.toml`, `scripts/check.sh`), `data_manifest.toml` + `scripts/fetch_data.py` | IN PROGRESS |
| 2 | `pulsar-core` TDD implementation (`seq`, `binning`, `index`, `realign`, `splicing`, `aligner`) | PLANNED |
| 3 | `pulsar-io`, `pulsar-eval`, `pulsar-cli` + Real Human Data (`GM12878` `chr22` RNA+VCF, Geuvadis `chrX`, `FRASER 2.0` BAM oracle) | PLANNED |
| 4 | Hardware Smoke Tests (`H1`–`H5`) execution on AMD Ryzen 9 9950X (Zen 5) & `results/` report | PLANNED |

## Hypotheses Progress (`experiments/HYPOTHESES.md`)

| ID | Short Name | Gate | Status | Result File |
|---|---|---|---|---|
| H1 | Lock-free two-stage WC-radix binning under Zipfian skew (`alpha=1.15`) | `>= 85M` pairs/s (16C), `< 1.15x` skew penalty vs `alpha=0.0`, beats atomic cursor `> 3x` at `alpha=1.35` | PENDING | `results/H1_ccd_skew_binning.md` |
| H2 | 64B `PulsarHashBucket` + 24-slot coroutine `_mm_prefetch` + `MADV_HUGEPAGE` | `RING=24` `>= 2.5x` 1T speedup over `MLP=1` SA/sync probe; HugePage cuts TLB stall | PENDING | `results/H2_mlp_graph_traversal.md` |
| H3 | Horizontal Zen 5 AVX-512 abridged cascade (`vpshrdvq` + dual-bitplane VCF + Micro-WFA + Hyyrö) | 100% parity vs scalar oracle; cascade `< 15` cyc/read & `> 30x` faster than scalar banded Myers | PENDING | `results/H3_avx512_abridged_realign.md` |
| H4 | Inline zero-BAM `FRASER 2.0` Jaccard (`c=0.1`), Anchor-Eroded 1D `unsplit_delta` & `Outrigger` `SE`/`MXE` | `>= 100M` PE frags/s (16C); 100% exact match on adversarial PE/indel/cryptic suite & `FRASER 2.0` BAMs | PENDING | `results/H4_inline_fraser_jaccard.md` |
| H5 | End-to-end real human spliced + VCF alignment (`GM12878` `chr22` + Geuvadis `chrX_subset`) | High mapping rate, recovers annotated GTF introns + dbSNP alt alleles + valid `FRASER 2.0` Jaccard tensors | PENDING | `results/H5_real_data_e2e.md` |

# PULSAR Status

Updated: 2026-11-02

## Workstreams

| Wave | Scope | Status |
|---|---|---|
| 0 | Architectural Blueprint & 30-codebase audit ([`ARCHITECTURE.md`](ARCHITECTURE.md)) | DONE |
| 1 | Repo setup (`Rust 1.99.1`, Edition 2024, `clippy.toml`, `deny.toml`, `scripts/check.sh` `700 LOC` rule), `data_manifest.toml` + `scripts/fetch_data.py` (`24` public files, `19.5 MiB`) | DONE |
| 2 | `pulsar-core` TDD implementation (`seq`, `binning`, `index`, `realign`, `splicing`, `aligner`) | DONE |
| 3 | `pulsar-io` (`FASTA`/`FASTQ.gz`/`GTF`/`VCF.gz`/`BAM` + `HugePages` + `GA4GH` `refget`/`SAM` v1.6/`VRS` v1.3), `pulsar-eval`, `pulsar-cli` (`smoke`, `bench`, `ga4gh-header`) | DONE |
| 4 | Hardware Smoke Tests (`H1`–`H5`) on AMD Ryzen 9 9950X (`Zen 5`) & Whole-Human-Genome (`3.09 Gbp` `GRCh38` + `GENCODE v33`) Head-to-Head (`H6`) vs `STAR 2.7.11b` & `minimap2 2.28` | DONE |

## Hypotheses Progress ([`experiments/HYPOTHESES.md`](experiments/HYPOTHESES.md))

| ID | Short Name | Measured Result | Verdict | Result File |
|---|---|---|---|---|
| H1 | Lock-free two-stage WC-radix binning under Zipfian skew (`alpha=1.35`) | `126.91 M` keys/s (`143.83 M` uniform), `3.64x` vs shared `AtomicUsize`, `1.133x` skew slowdown (`< 1.15x`), `414` sub-shards | `PASS` | [`results/H1_ccd_skew_binning.md`](results/H1_ccd_skew_binning.md) |
| H2 | 64B `PulsarHashBucket` + 24-slot coroutine `_mm_prefetch` (`1.0 GiB` table) | `218.50 M` probes/s (`4K`) / `196.59 M` (`HugePage`), **`11.20x`** vs `SA` binary search (`>= 8.0x`), **`4.04x`** vs `Sync` (`>= 2.5x`), `100%` hit parity | `PASS` | [`results/H2_mlp_graph_traversal.md`](results/H2_mlp_graph_traversal.md) |
| H3 | Horizontal Zen 5 AVX-512 abridged cascade (`vpshrdvq` + dual-bitplane VCF + Micro-WFA + Hyyrö) | `6.46 M` reads/s (`154.74 ns`/read, 1T), **`352.19x`** vs scalar banded DP (`>= 30.0x`), `85.12%` Tier-0 exit, `2048/2048` (`100%`) oracle parity | `PASS` | [`results/H3_avx512_abridged_realign.md`](results/H3_avx512_abridged_realign.md) |
| H4 | Inline zero-BAM `FRASER 2.0` Jaccard (`c=0.1`), 4-KiB Anchor-Eroded `unsplit_delta` & `Outrigger` `SE`/`MXE` | **`240.25 M`** PE frags/s (`16C/32T`), `100%` split & unsplit parity on 3 clinical `FRASER 2.0` BAMs (`4,836` frags), `3,072 SE` + `1,024 MXE` | `PASS` | [`results/H4_inline_fraser_jaccard.md`](results/H4_inline_fraser_jaccard.md) |
| H5 | End-to-end real human spliced + VCF alignment (`GM12878` `rnavar` + 4-sample `Geuvadis chrX` + `GRCh38 chr22`) | **`99.97%`** (`3515/3516`) `GM12878` `STAR` concordance (`1,488` `ALT`-phased, `304.5K` frags/s); **`100.00%`** (`4000/4000`) `Geuvadis` `STAR` concordance & recall at **`3.69 M`** PE frags/s (`571` Jaccard introns, `18` `SE`); `50.8 Mbp` `chr22` indexed in **`104.8 ms`** (**`485.03 Mbp/s`**) | `PASS` | [`results/H5_real_data_e2e.md`](results/H5_real_data_e2e.md) |
| H6 | Whole-human-genome (`GRCh38` `3.09 Gbp` + `GENCODE v33` `227,912` tx) & `1,000,000` PE head-to-head vs `STAR 2.7.11b` & `minimap2 2.28` | `GRCh38` + `GENCODE v33` indexed in **`33.16 s`** (`428.6M` seeds, **`4.16x`** vs `minimap2`, **`> 42x`** vs `STAR`); `1M` PE (`2M` reads) aligned in **`3.038 s`** (`329.2K` frags/s = `1,185M/hr` on `GRCh38`, **`4.61x`–`5.93x`** kernel / **`12.7x`–`14.2x`** wall vs `STAR 2.7.11b`, **`10.67x`** kernel / **`21.59x`** wall vs `minimap2`); **`6.11 M` frags/s** (`163.5 ms` for `1M` PE) on `Zen 5` `chrX` (**`26.7x`** vs `minimap2`) | `PASS` | [`results/H6_whole_genome_head_to_head.md`](results/H6_whole_genome_head_to_head.md) |

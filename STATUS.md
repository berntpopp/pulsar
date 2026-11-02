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
| 5 | GitHub Issues `#1`–`#5`: Canonical Intron-Junction Window Deduplication (`2.12x` on `GENCODE v33`), Short-Overhang (`5..20 bp`) Splice Rescue (`99.94%` recall), Exact Bit-Parallel Indel `I`/`D` CIGAR & Inline `ASE`, Zero-Copy `.pidx` `mmap`/`MAP_HUGETLB` & Parallel `zlib-rs` BGZF `.bam` Writer, and Clinical `FRASER 2.0` Cohort Outlier Caller (`padj_fdr`) + GeneFoundry MCP Records | DONE |
| 6 | Native Long-Read RNA-seq (`H7`, `ONT directRNA` & `ONT directcDNA` / `PacBio Iso-Seq`) spliced aligner (`aligner_long`, `aligner_long_chain`, `pulsar smoke h7`, `pulsar bench --long`) validated on `SG-NEx` `MCF7` & `K562` cancer transcriptomes (`GRCh38 chr22` & whole-genome `GRCh38` + `GENCODE v33`) | DONE |

## Hypotheses Progress ([`experiments/HYPOTHESES.md`](experiments/HYPOTHESES.md))

| ID | Short Name | Measured Result | Verdict | Result File |
|---|---|---|---|---|
| H1 | Lock-free two-stage WC-radix binning under Zipfian skew (`alpha=1.35`) | `133.73 M` keys/s (`144.19 M` uniform), **`3.69x`** vs shared `AtomicUsize`, `1.078x` skew slowdown (`< 1.15x`), `420` sub-shards | `PASS` | [`results/H1_ccd_skew_binning.md`](results/H1_ccd_skew_binning.md) |
| H2 | 64B `PulsarHashBucket` + 24-slot coroutine `_mm_prefetch` (`1.0 GiB` table) | **`230.49 M`** probes/s (`Huge2M`) / `227.62 M` (`4K`), **`12.32x`** vs `SA` binary search (`>= 8.0x`), **`3.45x`** vs `Sync` (`>= 2.5x`), `100%` hit parity | `PASS` | [`results/H2_mlp_graph_traversal.md`](results/H2_mlp_graph_traversal.md) |
| H3 | Horizontal Zen 5 AVX-512 abridged cascade (`vpshrdvq` + dual-bitplane VCF + Micro-WFA + Hyyrö) | **`6.50 M`** reads/s (`153.93 ns`/read, 1T), **`335.17x`** vs scalar banded DP (`>= 30.0x`), `85.12%` Tier-0 exit, `2048/2048` (`100%`) oracle parity | `PASS` | [`results/H3_avx512_abridged_realign.md`](results/H3_avx512_abridged_realign.md) |
| H4 | Inline zero-BAM `FRASER 2.0` Jaccard (`c=0.1`), 4-KiB Anchor-Eroded `unsplit_delta` & `Outrigger` `SE`/`MXE` | **`253.67 M`** PE frags/s (`16C/32T`), `100%` split & unsplit parity on 3 clinical `FRASER 2.0` BAMs (`4,836` frags), `3,072 SE` + `1,024 MXE` | `PASS` | [`results/H4_inline_fraser_jaccard.md`](results/H4_inline_fraser_jaccard.md) |
| H5 | End-to-end real human spliced + VCF alignment (`GM12878` `rnavar` + 4-sample `Geuvadis chrX` + `GRCh38 chr22`) | **`99.97%`** (`3515/3516`) `GM12878` `STAR` concordance (`1,500` `ALT`-phased, **`74.49%`** exact `I`/`D` indel CIGAR match, **`100%`** `4/4` true splice junctions, `439.0K` frags/s); **`100.00%`** (`4000/4000`) `Geuvadis` `STAR` concordance & **`99.94%`** (`5018/5021`) unclipped split-read recall at **`3.75 M`** PE frags/s (`18,492` spliced, `574` Jaccard introns, `18` `SE`); `50.8 Mbp` `chr22` indexed in **`113.8 ms`** (**`446.6 Mbp/s`**) | `PASS` | [`results/H5_real_data_e2e.md`](results/H5_real_data_e2e.md) |
| H6 | Whole-human-genome (`GRCh38` `3.09 Gbp` + `GENCODE v33` `227,912` tx) & `1,000,000` PE head-to-head vs `STAR 2.7.11b` & `minimap2 2.28` | `GRCh38` + `GENCODE v33` (`565,897` canonical intron windows, `2.12x` reduction) indexed in **`19.02 s`** (`431.5M` seeds, **`4.16x`–`7.10x`** vs `minimap2`, **`> 42x`–`113x`** vs `STAR`); `1M` PE (`2M` reads) aligned in **`1.545 s`** (**`647.3K` frags/s = `2,330M/hr`** on `GRCh38`, **`527,525` spliced**, **`4.61x`–`11.65x`** kernel / **`14.2x`–`28.0x`** wall vs `STAR 2.7.11b`, **`10.67x`–`20.98x`** kernel vs `minimap2`); **`5.93 M` frags/s** (`168.6 ms` for `1M` PE) on `Zen 5` `chrX` (**`25.9x`** vs `minimap2`) | `PASS` | [`results/H6_whole_genome_head_to_head.md`](results/H6_whole_genome_head_to_head.md) |
| H7 | Native Long-Read RNA-seq (`SG-NEx` ONT `directRNA` & `directcDNA` `MCF7`/`K562` on `GRCh38 chr22` & whole-genome `GRCh38` + `GENCODE v33`) vs `minimap2 2.31 -ax splice` | **`99.27%`** (`1772/1785`) mapped & **`95.49%`** (`1692/1772`) `minimap2` concordance (`98.18%` `MCF7_directRNA`, `96.24%` `K562_directRNA`, `95.85%` `K562_directcDNA`) in **`10.41 ms`** (**`171.4K reads/s`, `216.92 Mbp/s`**, **`237.6x`** vs `minimap2`); `100K` ONT (`126.50 Mbp`) in **`279.22 ms`** (**`358.0K reads/s`, `453.04 Mbp/s`**, **`324.4x`** vs `minimap2` `90.57 s`) on `Zen 5` `chr22` and **`1.239 s`** (**`80.7K reads/s`, `102.07 Mbp/s`, `99.78%` mapped**) on full `3.09 Gbp` `GRCh38` + `GENCODE v33` | `PASS` | [`results/H7_long_read_rnaseq.md`](results/H7_long_read_rnaseq.md) |

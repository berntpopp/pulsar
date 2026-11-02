# PULSAR Falsifiable Hypotheses & Smoke-Test Ledger

Every architectural pillar in [`ARCHITECTURE.md`](../ARCHITECTURE.md) is gated by an isolated, reproducible experiment executed under `scripts/bench_lock.sh`.

## H1 — Two-Stage CCD Write-Combining Radix Binning (`bench_ccd_skew_binning`)
- **Hypothesis:** Under Zipfian transcriptomic skew ($\alpha \in [1.0, 1.35]$), thread-local 64B write-combining radix scatter + heavy-hitter sub-sharding eliminates cross-CCD atomic cache-line ping-pong, sustaining $\ge 85 \times 10^6$ fragment keys/sec on 16 Zen 5 cores with $< 1.15\times$ skew slowdown from $\alpha = 0.0 \to 1.35$ and outperforming shared `AtomicUsize` bucket cursors by $> 3\times$ at $\alpha = 1.35$.
- **Command:** `RUSTFLAGS="-C target-cpu=native" scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h1`

## H2 — 64B Cache-Line Bucket + 24-Slot Coroutine Prefetch + HugePages (`bench_mlp_graph_traversal`)
- **Hypothesis:** Multiplexing 24 active seed lookups in a coroutine `_mm_prefetch` ring over 64-byte [`PulsarHashBucket`] cache lines (probed in 1 SIMD compare via AVX-512 `_mm512_cmpeq_epi64_mask` + 32-bit inline Bloom chain filter + `MADV_HUGEPAGE`) achieves $\ge 2.5\times$ single-thread throughput over synchronous (`MLP = 1`) bucket probing and $\ge 8\times$ over 33-bit suffix-array binary search across a multi-hundred-MB / multi-GB table exceeding L3 (`64 MiB`).
- **Command:** `RUSTFLAGS="-C target-cpu=native" scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h2`

## H3 — Horizontal Zen 5 AVX-512 Abridged Realignment Cascade (`bench_avx512_abridged_realign`)
- **Hypothesis:** Verifying staggered (`0..63 bp`), VCF-polymorphic, and indel-bearing 150-bp reads against an L1d-resident `SplicedLocusTemplate` via Tier 0 (`u64x8` `vpshrdvq` + dual-bitplane VCF mask + `vpopcntq`), Tier 1A (`u8x64` edit Micro-WFA, $s \le 3$), and Tier 1B (`u32x16` flipped-pattern Hyyrö `vpternlogd`) matches the exact scalar edit/VCF oracle 100% while running $> 30\times$ faster than per-read scalar banded Myers.
- **Command:** `RUSTFLAGS="-C target-cpu=native" scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h3`

## H4 — Streaming Zero-BAM Anchor-Eroded 1D Delta & FRASER 2.0 Jaccard Engine (`bench_inline_fraser_jaccard`)
- **Hypothesis:** Paired-end stack deduplication + per-read symmetric anchor gating + sparse-tiled Anchor-Eroded 1D `unsplit_delta` updates (`delta[s+5] += 1; delta[e-4] -= 1`) + parallel prefix sum reproduces exact split ($n_{d,a}$) and non-split ($u_d, u_a$) counts (including mid-stream novel junctions and real `FRASER 2.0` `inst/extdata` BAMs) while ingesting $\ge 100 \times 10^6$ PE fragments/sec across 16 cores.
- **Command:** `RUSTFLAGS="-C target-cpu=native" scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h4`

## H5 — Real Human Variant-Aware Spliced Alignment (`GM12878` `chr22` + Geuvadis `chrX_subset`)
- **Hypothesis:** PULSAR indexes real human reference FASTA + GTF + dbSNP/Mills VCF (`nf-core/test-datasets` `rnavar` GIAB `GM12878` `2x151 bp` and `rnasplice` Geuvadis `chrX_subset` 4-sample cohort), buckets paired-end FASTQ reads, resolves spliced & SNP-spanning alignments via Layer 1/2 + abridged verification, and emits valid `FRASER 2.0` Intron Jaccard and `Outrigger` `SE`/`MXE` tensors end-to-end.
- **Command:** `RUSTFLAGS="-C target-cpu=native" scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h5`

## H6 — Whole-Human-Genome (`GRCh38` `3.09 Gbp` + `GENCODE v33`) Head-to-Head vs `STAR 2.7.11b` & `minimap2 2.28`
- **Hypothesis:** Scaling `VariantSplicedIndex` to the full `3.09 Gbp` human `GRCh38` primary assembly (`25` canonical chromosomes `chr1..chr22, chrX, chrY, chrM`) + `GENCODE v33` transcriptome (`227,912` multi-exon transcripts, `1,197,718` virtual spliced windows, `428.6M` seeds in `2^26` 64-byte cache-line buckets) builds the whole-human-genome + transcriptome + VCF index $\ge 3.5\times$ faster than `minimap2 -x splice` and $\ge 10\times$ faster than `STAR 2.7.11b --runMode genomeGenerate`, while aligning $1,000,000$ real human paired-end RNA-seq fragments (`2,000,000` reads) with inline `FRASER 2.0` Jaccard quantification significantly faster than both `minimap2 -ax splice` and `STAR 2.7.11b` on 32 threads.
- **Command:** `RUSTFLAGS="-C target-cpu=native" cargo run --release -p pulsar-cli -- bench --fasta <GRCh38.p13.genome.fa> --gtf <gencode.v33.annotation.gtf> --primary-only --pair <geuvadis_1M_1.fq> <geuvadis_1M_2.fq>`

## H7 — Native Long-Read RNA-seq (`SG-NEx` ONT `directRNA` & `directcDNA` on `GRCh38 chr22` & Whole-Genome `GRCh38`)
- **Hypothesis:** A single-pass strand-symmetric `(k=21, s=15, t=4)` open-syncmer seed probe + `16 kbp` exon-cluster density ranking + collinear DP anchor chaining with GTF intron bonuses, unseeded internal exon bridging, 5'/3' short-overhang splice rescue, indel-hopping X-drop extension, and full-gap canonical `GT-AG`/`CT-AC` de novo split refinement aligns real human ONT `directRNA` and `directcDNA` transcriptomic long reads (`SG-NEx` `MCF7` & `K562` cancer cell lines, up to `15.5 kbp`) with $\ge 90\%$ mapping rate and $\ge 85\%$ `minimap2 -ax splice` locus concordance while running $> 100\times$ faster than `minimap2 -ax splice` and emitting inline `FRASER 2.0` Intron Jaccard + differential cancer junctions ($|\Delta J| \ge 0.2$) + `Outrigger` `SE`/`MXE` events.
- **Command:** `RUSTFLAGS="-C target-cpu=native" scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h7`

## H8 — Native VCF-Free RNA-seq Variant Discovery, `ADAR` `A-to-I` Filtering, Bipartite `MEC` Phasing & `ASJ`/`ASE` (`bench_native_rna_phasing`)
- **Hypothesis:** Without any external genomic/exome VCF, a two-stage local 7-mer exon-span pileup (`>= 5 bp` splice overhang margin, homopolymer run `< 4 bp`, ASE-tolerant clamped binomial `GQ >= 12`) + condensed $O(M)$ pairwise SNP linkage graph ($R^2 = ((n_{\text{same}} - n_{\text{flip}})/(n_{\text{same}} + n_{\text{flip}}))^2$) + maximum-weight spanning-tree (`MaxST`) + 1-flip coordinate ascent (`MEC`) solver discovers heterozygous germline SNPs natively from human long-read RNA-seq (`SG-NEx` `K562` & `MCF7` ONT `directcDNA` + `directRNA` and PacBio Iso-Seq `CCS` on `GRCh38 chr22`), discriminates post-transcriptional `ADAR` `A-to-I` (`A>G` on `+`, `T>C` on `-`) and `APOBEC` `C-to-U` RNA-editing sites via haplotype linkage $R^2$, builds multi-SNP read-backed Phase Sets (`PS:i`), haplotags reads (`HP:i:1`/`2`), and calls Allele-Specific Splicing (`ASJ`, $|\Delta\Psi| \ge 0.20$) vs Allele-Specific Expression (`ASE`) in standard Phased VCF v4.3 (`--out-phased-vcf`) and 16-column `ASJ` TSV (`--out-asj`) formats.
- **Command:** `RUSTFLAGS="-C target-cpu=native" scripts/bench_lock.sh cargo run --release -p pulsar-cli -- smoke h8`

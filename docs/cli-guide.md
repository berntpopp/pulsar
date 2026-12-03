# PULSAR CLI & Output Guide

Detailed flag behaviour, cohort screens, quantification options, BAM/CRAM sorting, and fusion calling. For quick-start commands and benchmark highlights, see [`README.md`](../README.md).

---

## Cohort Aberrant-Splicing Screen (`pulsar splice-screen`)

```bash
pulsar splice-screen -o out.tsv <sample>=<fraser.tsv>... [--panel <sample>=<fraser.tsv>]...
```

- **Sample-size tiers:** `N >= 100` (reported + panel) emits FDR calls (`padj <= 0.1`, `|dJ| >= 0.1`, denominator `>= 10`) plus `out.tsv.samples.tsv` (calls per sample, `qc = FAIL` above 50); `25 <= N < 100` emits the top `--top-k` (default `10`) cells per sample by `p` (`rank` column, not calls); `N < 25` is rejected.
- **`--all`:** Writes every tested cell (`denom >= 10`) with `p_value` and `padj_fdr` without FDR/`|dJ|`/`top-k` cuts (for AUPRC ranking). Outputs ending in `.gz` are gzip-compressed automatically.
- **Default null (`--null bb-ae`, since v0.23, #363; streamed in v0.24, #377):** FRASER-style beta-binomial denoising autoencoder on Intron-Jaccard ratios (`k >= 20` in ≥ 1 sample and 25 % quantile denominator `>= 10`; latent `q` via Gavish–Donoho + injected-outlier search unless `--latent-q`; per-junction ML `rho`; per-sample BY FDR, or `--fdr-method bh`). Streams 8 samples per batch without materializing a global `J x N` cell table. A cohort where no junction passes the filter returns an error naming `--null loo-bb`.
- **Legacy null (`--null loo-bb`, v0.22):** Leave-one-out beta-binomial with pooled BH-FDR (~`4.3 GiB` at `N = 100`; `--all` streams in sample batches; rejects `--latent-q` and `--fdr-method`).
- **Panel samples:** Joined to the background and not reported; must match tissue and library protocol (no cross-batch correction on real cohorts). See [`results/v0.20_splice_screen.md`](../results/v0.20_splice_screen.md) and [`results/v0.23_splice_bbae.md`](../results/v0.23_splice_bbae.md).

## Cohort Expression Outliers (`pulsar outrider`)

```bash
pulsar outrider -o out.tsv <sample>=<genes.tsv>...
```

- **Default null (`--null nb-ae`, since v0.22):** Two-sided negative-binomial tail under an in-sample NB denoising autoencoder (Brechtmann 2018). Without `--latent-q`, selects `q` automatically (Gavish–Donoho + injected-outlier search) and writes `out.tsv.latent_q.tsv`.
- **Options:** `--null t` (v0.21 Student-`t`, `q = n/5`), `--fdr-method by` (replaces per-sample BH with Benjamini–Yekutieli). See [`results/v0.22_outrider_qsel.md`](../results/v0.22_outrider_qsel.md).

## Strandedness, Gene Quantification & ASE (`--out-counts`)

- **Stranded libraries (`#368`):** `--library-strand reverse` (dUTP / `fr-firststrand`), `--library-strand forward` (`fr-secondstrand`), or `align.library_strand` in `--config`. Restricts gene counting to same-strand genes; default `none` counts both strands.
- **Block-overlap gene assignment (`#368`, since v0.23):** Both mates' aligned blocks (excluding introns and unsequenced insert) decide gene overlap.
  - `--count-ambiguous assign` (default, most block overlap, tie to lower gene index) vs `drop` (leave multi-gene fragments unassigned).
  - `--count-multimappers all` (default, count once at primary) vs `unique` (skip `NH > 1` / `MAPQ <= 3` in gene counts and mean fragment length).
- **Gene ASE (`#370`, short reads, opt-in):**
  - `--ase-overlap best` (default) vs `all` (credit each het site to every overlapping exon's gene).
  - `--ase-from-calls` (when `--vcf` is not passed): uses inline `0/1` SNV calls as unphased ASE sites, filtering ADAR A-to-I and APOBEC1 `WCA` C-to-U editing patterns (lifts B7 VCF-free ASE precision from `0.594` to `0.800`; rejects reads `> 192 bp` without `--vcf`).

## Splice Junction & Long-Read Locus Rules (`#365`)

- **Short-read `align.junction_exact_annot` (default on since v0.22):** Annotated/learned overhang hits block de novo junction search only at 0 edits; disable with `PULSAR_JUNCTION_EXACT_ANNOT=0`.
- **Long-read annotation-blind second opinion (since v0.23; dual-allele in v0.24, #383):** Compares genomic-seed ranking against the normal winner and switches only on strictly lower exact dual-allele alignment cost (scoring both reference and indexed VCF SNP alleles outside poly(A/T)).

## BAM Sorting, Tags & `.pidx` Notes

- **Coordinate-sorted BAM (`SO:coordinate`):** Bounded memory (≤ 1 M read pairs in RAM), gzip-compressed sorted spill runs in `<out>.bam.pulsar-sort.<pid>/` (~`0.8 GB` per 1 M 2×150 pairs), published atomically via `<out>.bam.partial` with `RetryIo` CephFS `EAGAIN` protection.
- **SAM/BAM tags:** `NH:i`, `NM:i`, `AS:i`, `HI:i`, `XS:A` (spliced), and with `--vcf` phased het SNPs `HP:i:1|2` + `PS:i` (WhatsHap/IGV/DeepVariant convention; `--out-cram` stores `HP` without `PS`).
- **`.pidx` v3 (`v0.20.4+`):** Dense bucket table (`5.24 GB` for `GRCh38` vs `10.55 GB` v2). `--long` skips loading unused short-read 2-bit bitplanes (`-1.55 GB` disk read / `-775 MiB` RAM) and releases search tables before phasing (`-5.19 GiB` on `lr_cdna_full`). Loading verifies `--fasta` by contig count and lengths.

## RNA Fusion Calling (`--out-fusions`, `#364`, opt-in)

- **Long reads:** Re-aligns non-poly(A/T) soft clips `>= 35 bp` (`MAPQ >= 20`, inter-contig / opposite-strand / `> 500 kb`), clusters within `10 bp` single linkage, emits `SA:Z` + `0x800` supplementary SAM records (without `NM` on supplementaries), and filters mitochondrial partners, paralog continuations (`>= 80 %` 30-bp identity), same-gene/non-splice readthroughs, and promiscuous hubs (`>= 3` partner calls require `>= 5` reads).
- **Short reads:** Split-read soft clips `>= 25 bp` (`> 200 kb` or inter-contig/opposite-strand, plus split-in-middle unmapped mate rescue) combined with discordant pairs (`<= 100 kb` of breakpoints); same TSV format and filters (`--fusion-min-reads`, default `2`). See [`results/v022_fusion_precision.md`](../results/v022_fusion_precision.md).

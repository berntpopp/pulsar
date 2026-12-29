# PULSAR CLI & Output Guide

Detailed flag behaviour, cohort screens, quantification options, BAM/CRAM sorting, and fusion calling. See the [Documentation Hub](README.md) or [`README.md`](../README.md) for quick-start commands and benchmark links.

---

## Cohort Aberrant-Splicing Screen (`pulsar splice-screen`)

```bash
pulsar splice-screen -o out.tsv <sample>=<fraser.tsv>... [--panel <sample>=<fraser.tsv>]...
```

- **Sample-size tiers:** The cohort size `N` counts the reported and panel samples that have a tested junction in common with the cohort. The others (no reads, or other contig names, such as `1` instead of `chr1`) are named on stderr and do not count. `N >= 100` emits FDR calls (`padj <= 0.1`, `|dJ| >= 0.1`, denominator `>= 10`); `25 <= N < 100` emits the top `--top-k` (default `10`) cells per sample by `p` (`rank` column, not calls); `N < 25` is rejected.
- **`--all`:** Writes every tested cell (`denom >= 10`) with `p_value` and `padj_fdr` without FDR/`|dJ|`/`top-k` cuts (for AUPRC ranking). Outputs ending in `.gz` are gzip-compressed automatically.
- **Default null (`--null bb-ae`, since v0.23, #363; streamed in v0.24, #377):** FRASER-style beta-binomial denoising autoencoder on Intron-Jaccard ratios (`k >= 20` in ≥ 1 sample and 25 % quantile denominator `>= 10`; latent `q` via Gavish–Donoho + injected-outlier search unless `--latent-q`; per-junction ML `rho`; per-sample BY FDR, or `--fdr-method bh`). Streams 8 samples per batch without materializing a global `J x N` cell table. A cohort where no junction passes the filter returns an error naming `--null loo-bb`.
  Cells that look unusual are refitted without themselves, so a junction private to one sample can be called. Their `p` is the larger one of a beta-binomial and a logit-normal background, each with one spread for losses and gains.
- **`n_split_ambiguous` (last column, also of `--out-fraser`):** The part of `n_split` from reads that fit two loci equally well. If it is close to `n_split`, the counts mix a gene with its copy (`SMN1`/`SMN2`) and a loss looks smaller than it is. Only the copy that gets these reads is marked; the other one has low counts and `0`. `NA`: the input table was written before `v0.25.0`.
- **Sample QC (`out.tsv.samples.tsv`, in every mode):** columns `sample, calls, qc, tested`; `calls` is `NA` for ranks and `--all`. `qc` is the first that applies of `FAIL` (`> 50` calls), `NO_DATA` (no tested cell), `LOW_DATA` (fewer than half the cohort median), `STANDS_APART` (`bb-ae` only: no other sample shares its profile, alone or with one or two others; also on stderr) and `PASS`. `STANDS_APART` changes neither the model nor the table: check whether the library failed, was swapped or has far fewer reads than the others. If more than a quarter of the cohort stands apart, as with replicates or two libraries per person, nobody is marked and one line on stderr says so. For `NO_DATA`, `LOW_DATA` and `STANDS_APART`, few or zero calls are not evidence of normal splicing.
- **Legacy null (`--null loo-bb`, v0.22):** Leave-one-out beta-binomial with pooled BH-FDR (~`4.3 GiB` at `N = 100`; `--all` streams in sample batches; rejects `--latent-q` and `--fdr-method`).
- **Gene-level aggregation (`--gtf <genes.gtf>`, opt-in):** Emits `<out>.genes.tsv` (`padjustGene`) alongside the junction table; runs without `--gtf` remain byte-identical.
- **Panel samples:** Joined to the background and not reported; must match tissue and library protocol (no cross-batch correction on real cohorts). See [`results/v0.20_splice_screen.md`](../results/v0.20_splice_screen.md) and [`results/v0.23_splice_bbae.md`](../results/v0.23_splice_bbae.md).

## Cohort Expression Outliers (`pulsar outrider`)

```bash
pulsar outrider -o out.tsv <sample>=<genes.tsv>...
```

- **Default null (`--null nb-ae`, since v0.22):** Two-sided negative-binomial tail under an in-sample NB denoising autoencoder (Brechtmann 2018). Without `--latent-q`, selects `q` automatically (Gavish–Donoho + injected-outlier search) and writes `out.tsv.latent_q.tsv`.
- **Cohort size and sample QC:** Needs `N >= 25`. `out.tsv.aberrant.tsv` (columns `sample, reason, calls`) lists samples to check, whatever `--max-fdr`, `--min-abs-log2fc` or `--all`; each is also named on stderr. `NO_READS` and `MANY_OUTLIERS` (outliers at adjusted `p <= 0.05` in too many genes): `calls = removed`, not in the table and not in the background. `STANDS_APART` (no other sample shares its profile, alone or with one or two others): `calls = kept`; the model can adapt to such a sample, so few calls there are not evidence of normal expression. If more than a quarter of the cohort stands apart (replicates, two libraries per person), nobody is marked and one line on stderr says so.
- **Options:** `--null t` (v0.21 Student-`t`, `q = n/5`), `--fdr-method by` (replaces per-sample BH with Benjamini–Yekutieli). See [`results/v0.22_outrider_qsel.md`](../results/v0.22_outrider_qsel.md).

## Strandedness, Gene Quantification & ASE (`--out-counts`)

- **Stranded libraries (`#368`):** `--library-strand reverse` (dUTP / `fr-firststrand`), `--library-strand forward` (`fr-secondstrand`), or `align.library_strand` in `--config`. Restricts gene counting to same-strand genes; default `none` counts both strands.
- **Block-overlap gene assignment (`#368`, since v0.23):** Both mates' aligned blocks (excluding introns and unsequenced insert) decide gene overlap.
  - `--count-ambiguous assign` (default, most block overlap, tie to lower gene index) vs `drop` (leave multi-gene fragments unassigned).
  - `--count-multimappers all` (default, count once at primary) vs `unique` (skip fragments with `NH > 1` in gene counts and mean fragment length; a proper pair counts if one mate has `NH 1`).
- **Gene ASE (`#370`, short reads, opt-in):**
  - `--ase-overlap best` (default) vs `all` (credit each het site to every overlapping exon's gene).
  - `--ase-from-calls` (when `--vcf` is not passed): uses inline `0/1` and `1/2` SNV calls as unphased ASE sites, filtering ADAR A-to-I and APOBEC1 `WCA` C-to-U editing patterns (lifts B7 VCF-free ASE precision from `0.594` to `0.800`; rejects reads `> 192 bp` without `--vcf`).

  - Each fragment counts once per gene and phase set (`FORMAT/PS`), by the bases (Phred `>= 20`) it carries. Unphased sites are not pooled: the deepest one is used.
  - ASE from `--vcf` needs genotypes: rows without a sample column (dbSNP, gnomAD) or genotype (`./.`) guide the alignment but give no ASE, with a warning. Without a genotyped VCF, use `--ase-from-calls` and no `--vcf`.
  - `--out-vcf` marks rows with `GQ < 20` as `FILTER=LowGQ`; `--ase-from-calls` ignores them.
  - `--vcf` must match `--fasta`: SNPs with another REF base are skipped with a warning; more than half of them is an error. So is a file without one readable row. Skipped malformed rows and a VCF without a usable SNV give a warning.

## Splice Junction & Long-Read Locus Rules (`#365`)

- **Short-read `align.junction_exact_annot` (default on since v0.22):** Annotated/learned overhang hits block de novo junction search only at 0 edits; disable with `PULSAR_JUNCTION_EXACT_ANNOT=0`.
- **Long-read annotation-blind second opinion (since v0.23; dual-allele in v0.24, #383):** Compares genomic-seed ranking against the normal winner and switches only on strictly lower exact dual-allele alignment cost (scoring both reference and indexed VCF SNP alleles outside poly(A/T)).

## BAM Sorting, Tags & `.pidx` Notes

- **Coordinate-sorted BAM (`SO:coordinate`) & native `.bai` (`--write-bai`):** Bounded memory (≤ 1 M read pairs in RAM), gzip-compressed sorted spill runs in unlinked temporary files next to the output (~`0.8 GB` per 1 M 2×150 pairs), published atomically via `<out>.bam.partial` with `RetryIo` CephFS `EAGAIN` protection. Supported for both short-read and `--long` runs; `--write-bai` emits a standard `.bam.bai` index alongside `.bam`.
- **Outputs are complete or absent:** Every output is written to `<out>.partial` and renamed when finished, so a failed run keeps the previous file. A second run writing the same output stops with an error. `.pcrm` uses the same bounded-memory sort as BAM.
  - A file that is replaced keeps its permissions, group and (for root) owner; access lists are not kept. New files follow the umask.
  - A bind-mounted output file (`docker -v out.sam:/out.sam`) cannot be renamed over: the finished `.partial` is copied into it, so there must be room for both. If the result cannot be put in place, the `.partial` is kept and the error names it.
  - Sidecars and extra tables are not written for `/dev/stdout` and other streams; the cohort commands say so.
- **Reads `> 192 bp` with `--out-cram`, `--out-vcf` or `--ase-from-calls`:** Refused before the run if one is among the first 1,000 reads of a file. If one appears later mid-stream, the run aborts immediately before publishing any output (leaving no `.partial` files and preserving any previous outputs intact) and exits with 1.
  - The directory of an output must be writable: a writable file in a read-only directory is refused before the alignment starts.
- **Inputs that are refused:** an output path that is also an input or another output; a FASTA with an empty or repeated contig (with `--primary-only`, only the contigs it keeps count); a GTF without a usable exon; an empty or damaged `.gz`; `-o x.sam.gz`; `--ase-from-calls` with `--vcf`; paths that are not UTF-8.
- **SAM/BAM tags:** `NH:i`, `NM:i`, `AS:i`, `HI:i`, `XS:A` (spliced), and with `--vcf` phased het SNPs `HP:i:1|2` + `PS:i` (WhatsHap/IGV/DeepVariant convention; `--out-cram` stores `HP` without `PS`).
- **`.pidx` v3 (`v0.20.4+`):** Dense bucket table (`5.24 GB` for `GRCh38` vs `10.55 GB` v2). `--long` skips loading unused short-read 2-bit bitplanes (`-1.55 GB` disk read / `-775 MiB` RAM) and releases search tables before phasing (`-5.19 GiB` on `lr_cdna_full`). Loading verifies the CRC-32 of every section and that the index was built from this `--fasta` (names, lengths, sequence digests) and this `--gtf`; anything else is an error. Indexes from v0.24.1 and earlier load with a warning if their stored `@SQ` digests match the FASTA; without digests they must be rebuilt. Give `align` the same `--vcf` as `index` (the same SNPs; order, compression and phase do not matter).

## RNA Fusion Calling (`--out-fusions`, `#364`, opt-in)

- **Long reads:** Re-aligns non-poly(A/T) soft clips `>= 35 bp` (`MAPQ >= 20`, inter-contig / opposite-strand / `> 500 kb`), clusters within `10 bp` single linkage, emits `SA:Z` + `0x800` supplementary SAM records (without `NM` on supplementaries), and filters mitochondrial partners, paralog continuations (`>= 80 %` 30-bp identity), same-gene/non-splice readthroughs, and promiscuous hubs (`>= 3` partner calls require `>= 5` reads).
- **Short reads:** Split-read soft clips `>= 25 bp` (`> 200 kb` or inter-contig/opposite-strand, plus split-in-middle unmapped mate rescue) combined with discordant pairs (`<= 100 kb` of breakpoints); same TSV format and filters (`--fusion-min-reads`, default `2`). See [`results/v022_fusion_precision.md`](../results/v022_fusion_precision.md).

## Options, Config & Exit Codes

- **Layered config precedence (`align`):** `Default` → `--preset <sr|ont-drna|ont-cdna|hifi>` → `--call-preset <balanced|sensitive|strict>` → `--config <pulsar.toml>` → environment (`PULSAR_OVERHANG_*`, `PULSAR_JUNCTION_*`) → repeatable `--set <section.key=val>` → explicit CLI flags. Cohort commands (`splice-screen`, `outrider`) layer `Default` → `--config <pulsar.toml>` → repeatable `--set <section.key=val>` → explicit CLI flags. Runs without overrides emit byte-identical `<out>.config.toml` provenance.
- **Everyday calling flags (`align`):**
  - `--call-preset balanced|sensitive|strict` (`balanced` = exact default; `sensitive` lowers depth/GQ/AF floors for higher recall; `strict` raises them for higher precision).
  - `--min-dp <N>`, `--min-alt <N>`, `--min-af <F>`, `--min-gq <N>`, `--allow-homopolymer-indels <true|false>`: apply to both short-read `[short_vcf]` (`hp_indel_filter = !allow`) and long-read `[phasing]` (`allow_homopolymer_indels = allow`). On `--long` runs with `<= 200` reads, the automatic `(min_depth=2, min_alt_count=1)` relaxation is suppressed whenever `--call-preset`, `--config`, `--set phasing.*`, or any calling flag customizes `[phasing]`.
  - `--set <section.key=val>` (repeatable): sets any typed key across top-level (`preset`, `call_preset`, `seed`, `threads`), `[align]`, `[splice_tensor]`, `[phasing]`, `[short_vcf]`, `[fusion]` (`min_reads`, `max_stray_anchor`, `merge_shadows`; `--fusion-min-reads` overrides `fusion.min_reads`), `[outlier]`, and `[splice_screen]`, rejecting unknown keys and out-of-range values.
- **Cohort configurability (`splice-screen`, `outrider`):**
  - `splice-screen` accepts `--config`, repeatable `--set`, `--max-fdr <F>`, `--min-delta-jaccard <F>`, `--min-coverage <N>`, `--paralog-ambig-frac <F>` (default `0.50`), and `--min-samples <N>` (default `25`).
  - `outrider` accepts `--config`, repeatable `--set`, and `--min-samples <N>` (default `25`), reading `outlier.fdr_alpha`, `outlier.min_coverage`, and `splice_screen.min_samples` from TOML/`--set` before explicit CLI flags.
  - Setting `--min-samples < 25` prints a warning to stderr and allows running instead of failing at the calibrated 25-sample floor.
- **Paths:** An output that is also an input, another output or one of their sidecars (also through a symlink or hard link) is an error before anything is opened. Use `/dev/stdout`, not `-`, for standard output.
- **Contradictory options are errors:** `--ase-from-calls` excludes `--vcf`; `--vcf-sample` needs `--vcf`; `bench --long` takes no `--index` or `--low-mem`. Gene-count options without `--out-counts` only print a warning.
- **Config keys:** `align.max_edits` caps the alignment score (an indel costs `1 + length/8`); `0` allows exact alignments only. `align.min_splice_anchor` and `splice_tensor.min_anchor` are one setting; different values are an error.
- **`--seed`** is recorded in the sidecars only; alignment uses no random numbers.
- **`pulsar smoke`** exits non-zero when an enforced gate fails (`--no-gate` keeps exit code 0). At `--quick`, timing/footprint gates are print-only while correctness gates stay enforced, and `--quick` never writes under `results/`; use `--output <file>` to keep the JSON.
- **`pulsar --version --verbose`** also prints the git revision of the build.

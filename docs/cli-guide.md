# PULSAR CLI & Output Guide

[← Documentation index](README.md)

Detailed flag behaviour for indexing, alignment, quantification, variant calling, BAM/PCRM sorting, fusion calling, cohort screens, configuration, and exit codes. See [`README.md`](../README.md) for installation and quick-start commands.

---

## Building an Index (`pulsar index`)

```bash
pulsar index --fasta <ref.fa> [--gtf <genes.gtf>] [--vcf <vars.vcf>] [--vcf-sample <SM>] \
  [--threads <N>] [--primary-only] [--low-mem] -o <out.pidx>
```

- **What it writes:** A compact `.pidx` v3 seed index (~`5.24 GB` for `GRCh38` + GTF) with per-section CRC-32 checksums and FASTA/GTF digests, plus `<out.pidx>.config.toml` and `<out.pidx>.prov.json` provenance sidecars.
- **`--gtf`:** Indexes annotated exon–exon junctions and transcript structures. Strongly recommended for both short-read and long-read RNA-seq.
- **`--vcf` / `--vcf-sample`:** Indexes diploid alternate SNPs for a single sample into a sparse variant table (`~27 MB` for `GRCh38` + `HG002`). Pass the same `--vcf` to `pulsar align` when aligning against an index built with `--vcf`.
- **`--primary-only`:** Drops alternate/decoy contigs named with `_`, `HLA-`, or `EBV` while keeping unplaced scaffolds such as `KI270728.1`.
- **`--low-mem`:** Drops roughly half of seeds more than `512 bp` from an annotated exon (or everywhere without a GTF) to lower memory use. Do not mix `--low-mem` and standard indexes inside one cohort.

---

## Aligning Reads (`pulsar align`)

```bash
pulsar align --preset <sr|ont-drna|ont-cdna|hifi> --fasta <ref.fa> [--index <ref.pidx>] \
  [--gtf <genes.gtf>] [--vcf <vars.vcf>] [--vcf-sample <SM>] \
  [--pair <r1> <r2> | --single <reads.fq.gz> | --long <reads.fq.gz>] \
  [--threads <N>] [--tmp-dir <dir>] [-o <out.bam|out.sam|out.pcrm>] [--write-bai] [output & calling flags...]
```

- **Presets (`--preset`):**
  - `sr` (default): Illumina paired-end (`--pair <r1> <r2>` or `--fq1`/`--fq2`, repeatable) or single-end (`--single`, repeatable).
  - `ont-cdna`: Oxford Nanopore cDNA long reads (`--long`). Suppresses homopolymer indels by default.
  - `ont-drna`: Oxford Nanopore direct RNA long reads (`--long`, normalizes `U`/`u` to `T` automatically). Suppresses homopolymer indels by default.
  - `hifi`: PacBio HiFi / Kinnex full-length long reads (`--long`). Enables homopolymer indel and homopolymer-flank SNV calling.
- **Primary alignment output (`-o`):** Writes coordinate-sorted BGZF `.bam` (add `--write-bai` for a native `.bam.bai` index), `.sam`, or PULSAR's own `.pcrm` reference-compressed container (not standard CRAM). Short-read `--two-pass` runs an extra junction-discovery pass when aligning without a GTF.
- **Inline side outputs (all optional, computed in the same pass):**
  - `--out-counts <tsv>` / `--out-exon-counts <tsv>`: gene/exon counts, `TPM`/`CPM`, and gene-level ASE columns when `--vcf` or `--ase-from-calls` is set. Pass `--include-zero-genes` (opt-in) to emit zero-count GTF genes instead of omitting them; default output stays byte-identical. Supported for both short reads and `--long` (with an explicit LR `--preset`: `hifi`, `ont-cdna`, or `ont-drna`); long-read `--out-counts` uses `TPM = CPM` (one full-length read = one molecule), requires a GTF or GTF-annotated `.pidx`, and appends a trailing `protocol` column on LR tables only.
  - `--out-fraser <tsv>`: Intron-Jaccard junction counts ready for `pulsar splice-screen`. Supported for both short reads and `--long` (requires an explicit LR `--preset`; emits covered zero-split GTF introns through the shared SR path and appends a trailing `protocol` column on LR tables only).
  - `--out-sj <tab>`: short-read only (`--preset sr`). Emits STAR's 9-column `SJ.out.tab` (`chrom`, 1-based intron start/end, strand `0/1/2`, motif `0..=6`, annotated `0/1`, unique/multi **fragment-level** counts, `max_overhang`) directly from PULSAR's raw reduced junction tensor for IGV and `STAR --sjdbFileChrStartEnd` ingest; PULSAR's `5 bp` splice-anchor filter and `< 3` non-canonical drop apply.
  - `--out-ir <tsv>` / `--out-dog <tsv>`: intron retention and downstream-of-gene (DoG) readthrough tables.
  - `--out-vcf <vcf>`: short-read inline SNV and `1–15 bp` indel calls (supports short reads up to `192 bp`; omit for `2×250` libraries).
  - `--out-phased-vcf <vcf>` / `--out-asj <tsv>`: long-read inline SNV/indel calling, read-backed phasing (`HP`/`PS`), RNA-editing annotation, and allele-specific junction usage.
  - `--out-fusions <tsv>` (`--fusion-min-reads <N>`, default `2`): chimeric RNA fusion calls (12 columns, including trailing `split_reads` and `discordant_pairs` summing to `n_reads`).
  - `--out-bedgraph <bg>` / `--out-qc <json>`: strand-agnostic coverage track and alignment QC summary. For `--long` (with an explicit LR `--preset`), `--out-qc` writes a dedicated LR QC JSON with `null` for unrun optional steps (e.g. `n_pass_snvs` when `--out-phased-vcf` is omitted), computed while streaming reads without requiring a spill file.

---

## Cohort Aberrant-Splicing Screen (`pulsar splice-screen`)

```bash
pulsar splice-screen -o out.tsv [--samplesheet <sheet.tsv>] [--allow-mixed-protocol] \
  [--gtf <genes.gtf>] [--gene-panel <panel.bed>] \
  <sample>=<fraser.tsv>... [--panel <sample>=<fraser.tsv>]...
```

- **Sample-size tiers:** The cohort size `N` counts the reported and panel samples that share at least one tested junction with the cohort. Samples with no reads or mismatched contig names (such as `1` instead of `chr1`) are reported on stderr and excluded from `N`. Cohorts under `25` samples are rejected by default; `--min-samples` overrides this floor with a warning, though p-values are not calibrated below `25`. With `25 <= N < 100`, `splice-screen` emits the top `--top-k` (default `10`) cells per sample by `p` (`rank` column, not FDR calls). With `N >= 100`, it emits FDR calls (`padj <= 0.1`, `|dJ| >= 0.1`, denominator `>= 10`).
- **`--all`:** Writes every tested cell (`denom >= 10`) with `p_value` and `padj_fdr` without FDR, `|dJ|`, or `top-k` cuts (required when computing AUPRC). Outputs ending in `.gz` are gzip-compressed automatically.
- **Default null (`--null bb-ae`):** Fits a FRASER-style beta-binomial denoising autoencoder on Intron-Jaccard ratios in streaming 8-sample batches (avoiding a full `J × N` matrix in RAM). Unusual cells are refitted without themselves so a junction private to one sample can still be called; each cell receives the larger p-value of a beta-binomial and a logit-normal background. If no junction passes filtering, the command exits with an error suggesting `--null loo-bb`.

  | `bb-ae` component | Default behaviour |
  |---|---|
  | Junction filter | `k >= 20` in at least 1 sample and 25th-percentile denominator `>= 10` |
  | Latent dimension `q` | Chosen automatically (Gavish–Donoho + injected-outlier search) unless `--latent-q` is given |
  | Dispersion & FDR | Per-junction ML `rho`; per-sample Benjamini–Yekutieli FDR (override with `--fdr-method bh`) |

- **`n_split_ambiguous` (last column, also of `--out-fraser`):** The part of `n_split` from reads that fit two loci equally well. If it is close to `n_split`, counts mix a gene with a near-identical copy (`SMN1`/`SMN2`) and a loss looks smaller than it is. Only the copy that receives those reads is marked; the other copy has low counts and `0`. `NA` means the input table was written before `v0.25.0`.
- **Sample QC (`out.tsv.samples.tsv`, in every mode):** Columns `sample, calls, qc, tested`; `calls` is `NA` for ranks and `--all`. `qc` is the first that applies of `FAIL` (`> 50` calls), `NO_DATA` (no tested cell), `LOW_DATA` (fewer than half the cohort median), `STANDS_APART` (`bb-ae` only: no other sample shares its profile, alone or with one or two others; also printed on stderr), and `PASS`. `STANDS_APART` changes neither the model nor the table: inspect whether the library failed, was swapped, or has far fewer reads. If more than a quarter of the cohort stands apart (for example, replicates or two libraries per person), nobody is marked and one line on stderr notes it. For `NO_DATA`, `LOW_DATA`, and `STANDS_APART`, few or zero calls are not evidence of normal splicing.
- **Legacy null (`--null loo-bb`):** Leave-one-out beta-binomial with pooled BH-FDR (~`4.3 GiB` at `N = 100`; `--all` streams in sample batches; rejects `--latent-q` and `--fdr-method`).
- **Gene-level aggregation (`--gtf <genes.gtf>`, opt-in):** Emits `<out>.genes.tsv` (`padjustGene`) alongside the junction table; runs without `--gtf` remain byte-identical.
- **Targeted low-coverage panel (`--gene-panel <panel.bed>`, opt-in):** Accepts a standard 3+-column BED (`chrom`, `start`, `end`, optional name; ignores `#`/`track`/`browser` lines). Leaves the genome-wide `bb-ae` fit (`k >= 20`, 25th-percentile denominator `>= 10`) and main `<out>` / `.samples.tsv` / `.genes.tsv` outputs 100% byte-identical, while scoring BED-overlapping low-coverage junctions (`k >= 5` max split across the cohort) out-of-sample against the frozen fit in a separate per-sample BH FDR family written to `<out>.panel.tsv`.
- **Samplesheets (`--samplesheet <sheet.tsv>`) & protocol guard (`--allow-mixed-protocol`):** `--samplesheet` reads a headered TSV with columns `sample`, `path`, and optional `role` (`case` [default] or `panel`); relative paths resolve against the sheet directory and can be combined with positional `sample=path` and `--panel` arguments (duplicate names/paths and unknown roles are rejected). Cohorts mixing distinct `protocol` values (e.g. `sr` vs `ont-drna`/`hifi`) are refused before fitting unless `--allow-mixed-protocol` is passed.
- **Panel samples:** Joined to the background and not reported; must match tissue and library protocol (no cross-batch correction on real cohorts). See [`results/v0.20_splice_screen.md`](../results/v0.20_splice_screen.md) and [`results/v0.23_splice_bbae.md`](../results/v0.23_splice_bbae.md).

---

## Cohort Expression Outliers (`pulsar outrider`)

```bash
pulsar outrider -o out.tsv [--samplesheet <sheet.tsv>] [--allow-mixed-protocol] \
  <sample>=<genes.tsv>... [--panel <sample>=<genes.tsv>]...
```

- **Default null (`--null nb-ae`):** Two-sided negative-binomial tail under an in-sample NB denoising autoencoder (Brechtmann 2018), with per-sample Benjamini–Yekutieli FDR (`--fdr-method by`, default; pass `--fdr-method bh` for Benjamini–Hochberg). Expressed genes are sorted by `gene_id` before fitting for order- and zero-gene-invariant output, and trailing `raw_count` and size-factor-scaled `expected_count` columns are appended (12 columns total). Without `--latent-q`, selects `q` automatically (Gavish–Donoho + injected-outlier search) and writes `out.tsv.latent_q.tsv`.
- **Reference panel (`--panel <sample>=<genes.tsv>`), samplesheet (`--samplesheet <sheet.tsv>`), & protocol guard (`--allow-mixed-protocol`):** `--panel` appends control samples after cases, fits all samples, and streams/reports only case rows (requiring `>= 1` case). Normal cases produce output byte-identical to their rows in the same-order all-case run; a dysregulated proband case is excluded from the refit so it cannot distort the null model, then projected onto the frozen refit factors and scored with its calls preserved as `MANY_OUTLIERS_KEPT` in `out.tsv.aberrant.tsv`. `--samplesheet` uses the same headered TSV format (`sample`, `path`, optional `role=case|panel`) as `splice-screen`, and mixed-protocol cohorts are refused before fitting unless `--allow-mixed-protocol` is passed.
- **Cohort size and sample QC:** Cohorts under `25` samples are rejected by default; `--min-samples` overrides this floor with a warning, where p-values are not calibrated. `out.tsv.aberrant.tsv` (columns `sample, reason, calls`) lists samples to check regardless of `--max-fdr`, `--min-abs-log2fc`, or `--all`, and each is also named on stderr. `NO_READS` and `MANY_OUTLIERS` (outliers at adjusted `p <= 0.05` in too many genes; in `--panel` mode, aberrant cases are retained as `MANY_OUTLIERS_KEPT`) are removed from the background. `STANDS_APART` samples remain in the table (`calls = kept`); because the model can adapt to them, few calls are not evidence of normal expression. If more than a quarter of the cohort stands apart (replicates or two libraries per person), nobody is marked and one line on stderr notes it.
- **Options:** `--null t` (Student-`t`, `q = n/5`), `--fdr-method bh` (replaces default per-sample BY with Benjamini–Hochberg). See [`results/v0.22_outrider_qsel.md`](../results/v0.22_outrider_qsel.md) and [`results/v027_outrider_bh_by.md`](../results/v027_outrider_bh_by.md).

---

## Strandedness, Gene Quantification & ASE (`--out-counts`)

- **Stranded libraries:** `--library-strand reverse` (dUTP / `fr-firststrand`), `--library-strand forward` (`fr-secondstrand`), or `align.library_strand` in `--config`. Restricts gene counting to same-strand genes; default `none` counts both strands.
- **Block-overlap gene assignment:** Both mates' aligned blocks (excluding introns and unsequenced insert) decide gene overlap.
  - `--count-ambiguous assign` (default, most block overlap, tie to lower gene index) vs `drop` (leave multi-gene fragments unassigned).
  - `--count-multimappers all` (default, count once at primary) vs `unique` (skip fragments with `NH > 1` in gene counts and mean fragment length; a proper pair counts if one mate has `NH 1`).
- **Gene ASE (short reads, opt-in):**
  - `--ase-overlap best` (default) vs `all` (credit each het site to every overlapping exon's gene).
  - `--ase-from-calls` (when `--vcf` is not passed): uses inline `0/1` and `1/2` SNV calls as unphased ASE sites, filtering ADAR A-to-I and APOBEC1 `WCA` C-to-U editing patterns (lifts simulated GRCh38 VCF-free ASE precision from `0.594` to `0.800`; rejects reads `> 192 bp` without `--vcf`).
  - Each fragment counts once per gene and phase set (`FORMAT/PS`), by the bases (Phred `>= 20`) it carries. Unphased sites are not pooled: the deepest one is used.
  - ASE from `--vcf` needs genotypes: rows without a sample column (dbSNP, gnomAD) or with missing genotype (`./.`) guide alignment but give no ASE, with a warning. Without a genotyped VCF, use `--ase-from-calls` and omit `--vcf`.
  - `--out-vcf` marks rows with `GQ < 20` as `FILTER=LowGQ`; `--ase-from-calls` ignores them.
  - `--vcf` must match `--fasta`: SNPs with another REF base are skipped with a warning; more than half mismatching is an error, as is a file with no readable rows. Skipped malformed rows and a VCF with no usable SNVs print a warning.

---

## Splice Junction & Long-Read Locus Rules

- **Short-read `align.junction_exact_annot` (default on):** Annotated/learned overhang hits block de novo junction search only at 0 edits; disable with `PULSAR_JUNCTION_EXACT_ANNOT=0`.
- **Long-read annotation-blind second opinion:** Compares genomic-seed ranking against the normal winner and switches only on strictly lower exact dual-allele alignment cost (scoring both reference and indexed VCF SNP alleles outside poly(A/T)).

---

## BAM/PCRM Sorting, Tags & `.pidx` Notes

- **Coordinate-sorted BAM (`SO:coordinate`) & native `.bai` (`--write-bai`):** Bounded memory (<= 1 M read pairs in RAM), gzip-compressed sorted spill runs in an unlinked temporary file next to the output (~`0.8 GB` per 1 M 2×150 pairs), published atomically via `<out>.bam.partial` with transient filesystem retry protection. Supported for both short-read and `--long` runs; `--write-bai` emits a standard `.bam.bai` index alongside `.bam`.
- **Explicit scratch directory (`--tmp-dir <dir>`):** Routes only unlinked scratch spill files (short-read and long-read BAM/PCRM sort spills and long-read ID/QUAL spills) into `<dir>`. Validated at argument-parse time to exist, be a directory, and be writable. Never falls back implicitly to `$TMPDIR` or `$SLURM_TMPDIR` (preventing multi-GB spills from filling node `tmpfs`). Final `<out>.partial` files always stay beside `<out>` so atomic rename never hits `EXDEV`.
- **Outputs are complete or absent:** Every output is written to `<out>.partial` and renamed when finished, so a failed run keeps the previous file. A second run writing the same output stops with an error. `.pcrm` (`--out-cram`) uses the same bounded-memory sort as BAM.
  - A replaced file keeps its permissions, group, and (for root) owner; access lists are not kept. New files follow the umask.
  - A bind-mounted output file (`docker -v out.sam:/out.sam`) cannot be renamed over: the finished `.partial` is copied into it, so disk space for both is needed. If the result cannot be put in place, the `.partial` is kept and the error names it.
  - Sidecars and extra tables are not written for `/dev/stdout` and other streams; the cohort commands note this on stderr.
- **Reads `> 192 bp` with `--out-cram`, `--out-vcf`, or `--ase-from-calls`:** Refused before the run if one appears among the first 1,000 reads of a file. If one appears later mid-stream, the run aborts immediately before publishing any output (leaving no `.partial` files and preserving any previous outputs intact) and exits with `1`.
  - The directory of an output must be writable: a writable file in a read-only directory is refused before alignment starts.
- **Inputs that are refused:** An output path that is also an input or another output; a FASTA with an empty or repeated contig (with `--primary-only`, only kept contigs count); a GTF without a usable exon; an empty or damaged `.gz`; `-o x.sam.gz`; `--ase-from-calls` combined with `--vcf`; paths that are not valid UTF-8.
- **SAM/BAM tags:** `NH:i`, `NM:i`, `AS:i`, `HI:i`, `XS:A` (spliced), and with `--vcf` phased het SNPs `HP:i:1|2` + `PS:i` (WhatsHap/IGV/DeepVariant convention; `--out-cram` stores `HP` without `PS`).
- **`.pidx` v3:** Dense bucket table (`5.24 GB` for `GRCh38`). `--long` skips loading unused short-read 2-bit bitplanes (`-1.55 GB` disk read / `-775 MiB` RAM) and releases search tables before phasing (`-5.19 GiB` on full-genome ONT cDNA). Loading verifies every section's CRC-32 and checks that the index matches `--fasta` (names, lengths, sequence digests) and `--gtf`; anything else is an error. Indexes from `v0.24.1` and earlier load with a warning if their stored `@SQ` digests match the FASTA; without digests they must be rebuilt. Give `align` the same `--vcf` as `index` (same SNPs; order, compression, and phase do not matter).

---

## RNA Fusion Calling (`--out-fusions`, opt-in)

- **Long reads:** Re-aligns non-poly(A/T) soft clips `>= 35 bp` (`MAPQ >= 20`, inter-contig / opposite-strand / `> 500 kb`), clusters within `10 bp` single linkage, emits `SA:Z` + `0x800` supplementary SAM records (without `NM` on supplementaries), and filters mitochondrial partners, paralog continuations (`>= 80 %` 30-bp identity), same-gene/non-splice readthroughs, and promiscuous hubs (`>= 3` partner calls require `>= 5` reads).
- **Short reads:** Split-read soft clips `>= 25 bp` (`> 200 kb` or inter-contig/opposite-strand, plus split-in-middle unmapped mate rescue) combined with discordant pairs (`<= 100 kb` of breakpoints); same TSV format and filters (`--fusion-min-reads`, default `2`). See [`results/v022_fusion_precision.md`](../results/v022_fusion_precision.md).

---

## Options, Config & Exit Codes

- **Layered config precedence (`align`):** `Default` → `--preset <sr|ont-drna|ont-cdna|hifi>` → `--call-preset <balanced|sensitive|strict>` → `--config <pulsar.toml>` → environment (`PULSAR_OVERHANG_*`, `PULSAR_JUNCTION_*`) → repeatable `--set <section.key=val>` → explicit CLI flags. Cohort commands (`splice-screen`, `outrider`) layer `Default` → `--config <pulsar.toml>` → repeatable `--set <section.key=val>` → explicit CLI flags. Runs without overrides emit byte-identical `<out>.config.toml` provenance.
- **Everyday calling flags (`align`, introduced in `v0.26.0`):**
  - `--call-preset balanced|sensitive|strict`: `balanced` is the default; `sensitive` lowers depth, GQ, and AF floors for higher recall; `strict` raises them for higher precision.
  - `--min-dp <N>`, `--min-alt <N>`, `--min-af <F>`, `--min-gq <N>`, `--allow-homopolymer-indels <true|false>`: apply to both short-read `[short_vcf]` (`hp_indel_filter = !allow`) and long-read `[phasing]` (`allow_homopolymer_indels = allow`). On `--long` runs with `<= 200` reads, the automatic `(min_depth=2, min_alt_count=1)` relaxation is suppressed whenever `--call-preset`, `--config`, `--set phasing.*`, or any calling flag customizes `[phasing]`.
  - `--set <section.key=val>` (repeatable): sets any typed key across top-level (`preset`, `call_preset`, `seed`, `threads`), `[align]`, `[splice_tensor]`, `[phasing]`, `[short_vcf]`, `[fusion]` (`min_reads`, `max_stray_anchor`, `merge_shadows`; `--fusion-min-reads` overrides `fusion.min_reads`), `[outlier]`, and `[splice_screen]`, rejecting unknown keys and out-of-range values.
- **Cohort configurability (`splice-screen`, `outrider`, introduced in `v0.26.0`):**
  - `splice-screen` accepts `--config`, repeatable `--set`, `--max-fdr <F>`, `--min-delta-jaccard <F>`, `--min-coverage <N>`, `--paralog-ambig-frac <F>` (default `0.50`), and `--min-samples <N>` (default `25`).
  - `outrider` accepts `--config`, repeatable `--set`, and `--min-samples <N>` (default `25`), reading `outlier.fdr_alpha`, `outlier.min_coverage`, and `splice_screen.min_samples` from TOML/`--set` before explicit CLI flags.
  - Setting `--min-samples < 25` prints a warning to stderr and allows running instead of stopping at the calibrated 25-sample floor.
- **Paths & contradictory options:** An output that is also an input, another output, or one of their sidecars (including through symlinks or hard links) is an error before anything is opened. Use `/dev/stdout`, not `-`, for standard output. `--ase-from-calls` excludes `--vcf`; `--vcf-sample` requires `--vcf`; `bench --long` takes no `--index` or `--low-mem`. Gene-count options without `--out-counts` print a warning.
- **Config keys:** `align.max_edits` caps the alignment score (an indel costs `1 + length/8`); `0` allows exact alignments only. `align.min_splice_anchor` and `splice_tensor.min_anchor` are one setting; different values are an error.
- **`--seed`:** Recorded in provenance sidecars only; alignment uses no random numbers.
- **`pulsar --version --verbose`:** Prints the PULSAR version, git commit SHA, and dirty-tree status.

### Exit Codes

| Exit code | Meaning |
|---|---|
| `0` | Command succeeded (`index`, `align`, `splice-screen`, `outrider`, `ga4gh-header`, `--help`, `--version`, or `smoke` with passing gates / `--no-gate`). |
| `1` | Error: invalid or contradictory arguments, missing or malformed input files, non-UTF-8 paths, read `> 192 bp` with `--out-vcf`/`--out-cram`/`--ase-from-calls`, cohort below `--min-samples`, I/O failure, or failed enforced `pulsar smoke` gate. |

Note: `pulsar smoke --quick` makes timing and memory gates print-only while keeping correctness gates enforced, and never writes under `results/` unless `--output <file>` is given.

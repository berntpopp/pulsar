# Command-line guide

[← Documentation index](README.md)

This guide describes pulsar v0.29.0 and the unreleased changes on `main`. For installation and first examples, see the [README](../README.md).

- [`pulsar index`](#pulsar-index)
- [`pulsar align`](#pulsar-align)
- [`pulsar splice-screen`](#pulsar-splice-screen)
- [`pulsar outrider`](#pulsar-outrider)
- [Configuration](#configuration)
- [Files and safety checks](#files-and-safety-checks)
- [Using the output with other tools](#using-the-output-with-other-tools)
- [Other commands and exit codes](#other-commands-and-exit-codes)

`pulsar <command> --help` prints a short usage line with all options.

## `pulsar index`

```bash
pulsar index --fasta ref.fa --gtf genes.gtf --threads 16 -o ref.pidx
```

| Option | Description |
| --- | --- |
| `--fasta <ref.fa>` | Reference genome (required) |
| `-o <out.pidx>` | Output index (required); about 5.24 GB for GRCh38 |
| `--gtf <genes.gtf>` | Gene annotation; strongly recommended for short and long reads |
| `--vcf <vars.vcf>` | Known SNPs of one sample, so that reads with these alleles align without penalty |
| `--vcf-sample <name>` | Sample to use from a multi-sample VCF |
| `--primary-only` | Leave out contigs whose names contain `_`, `HLA-`, or `EBV`; scaffolds such as `KI270728.1` stay |
| `--low-mem` | Leave out about half of the seeds far from annotated exons to save memory |
| `--threads <n>` | Number of threads |

Use the same `--vcf` for `index` and `align`. Do not mix `--low-mem` and standard indexes in one cohort.

The index stores checksums and digests of the FASTA and GTF files. `align` checks them and stops if the index is damaged
or does not match. Indexes from v0.24.1 and earlier load with a warning if their stored sequence digests match the FASTA;
without digests, rebuild them.

## `pulsar align`

```bash
# Short reads
pulsar align --preset sr --fasta ref.fa --gtf genes.gtf --index ref.pidx \
  --pair R1.fq.gz R2.fq.gz --threads 16 -o sample.bam --write-bai

# Long reads
pulsar align --preset hifi --fasta ref.fa --gtf genes.gtf --index ref.pidx \
  --long reads.fq.gz --threads 16 -o sample.bam --write-bai
```

Without `--index`, pulsar builds the index in memory for this run.

### Presets

| `--preset` | Reads | Homopolymer indels |
| --- | --- | --- |
| `sr` (default) | Illumina paired-end or single-end | Filtered |
| `ont-cdna` | ONT cDNA | Not called |
| `ont-drna` | ONT direct RNA; `U` is read as `T` | Not called |
| `hifi` | PacBio HiFi and Kinnex | Called |

### Input

| Option | Description |
| --- | --- |
| `--pair <r1> <r2>` | Paired-end FASTQ files; repeatable. `--fq1 <r1> --fq2 <r2>` is equivalent |
| `--single <reads>` | Single-end FASTQ file; repeatable |
| `--long <reads>` | Long-read FASTQ file; repeatable. Cannot be combined with short reads |
| `--fasta`, `--index`, `--gtf`, `--vcf`, `--vcf-sample` | As for `pulsar index` |
| `--rg <line>` | Read group for the BAM header |
| `--two-pass` | Learn junctions in a first pass over the reads; short reads only |
| `--learn-single-fragment` | Learn a new canonical junction from one read instead of three; long introns need more. Short reads only |

### Output files

All of these are optional and are written in the same run. Without any output option, pulsar writes SAM to standard output.

| Option | Reads | Content |
| --- | --- | --- |
| `-o <file>` | Short, long | Alignments; the extension sets the format: `.bam` or `.sam`, and for short reads `.pcrm` or `.cram` |
| `--out-sam`, `--out-bam`, `--out-cram` | Short, long | Alignments in this format, whatever the extension; can be combined. `--out-cram` is for short reads only |
| `--write-bai` | Short, long | Index next to the BAM file (`<out>.bam.bai`). Without this option, the index of a replaced BAM file is removed, because it no longer fits |
| `--out-counts <tsv>` | Short, long | [Gene counts](#gene-counts), TPM, and CPM |
| `--out-exon-counts <tsv>` | Short | Exon coverage |
| `--out-fraser <tsv>` | Short, long | [Splice table](#splice-tables) for `pulsar splice-screen` |
| `--out-sj <tab>` | Short | Junctions in the format of STAR's `SJ.out.tab` |
| `--out-star-counts <tab>` | Short | [Gene counts in the format of STAR's `ReadsPerGene.out.tab`](#files-in-stars-formats) |
| `--out-star-log <file>` | Short | [Summary in the format of STAR's `Log.final.out`](#files-in-stars-formats) |
| `--mapq-unique <n>` | Short | `MAPQ` of uniquely mapped reads in SAM and BAM, 4 to 255. Use `255` only for [tools that expect STAR's value](#files-in-stars-formats). Default: up to 60, by edit distance |
| `--out-ir <tsv>` | Short | Intron retention |
| `--out-dog <tsv>` | Short | Readthrough downstream of genes |
| `--out-vcf <vcf>` | Short, long | SNVs and indels of 1 to 15 bp; with `--long`, the same as `--out-phased-vcf` |
| `--out-phased-vcf <vcf>` | Long | Phased SNVs and indels, with RNA-editing annotation |
| `--out-asj <tsv>` | Long | Junction use per haplotype |
| `--out-fusions <tsv>` | Short, long | [Gene fusions](#fusions) |
| `--out-bedgraph <bg>` | Short | Coverage of both strands combined |
| `--out-qc <json>` | Short, long | Alignment statistics; for long reads, steps that did not run are `null` |

- **GTF:** `--out-counts`, `--out-star-counts`, `--out-exon-counts`, `--out-ir`, and `--out-dog` need `--gtf`. For long-read counts, an
  index built with a GTF is enough.
- **Long-read preset:** `--out-counts` and `--out-fraser` need an explicit long-read `--preset`. Their tables have an extra
  last column, `protocol`.
- **`.pcrm` and `.cram`** are pulsar's own compressed format. Other tools cannot read it.
- **Reads longer than 192 bp:** In short-read mode, `--out-vcf`, `--out-cram`, and `--ase-from-calls` stop with an error.

BAM files are sorted by coordinate. Records can carry the tags `NH`, `NM`, `AS`, `HI`, and `XS`, and, for phased
variants, `HP` and `PS`. PCRM stores `HP` without `PS`.

### Variant calling

| Option | Description |
| --- | --- |
| `--call-preset <name>` | `balanced` (default), `sensitive` for higher recall, or `strict` for higher precision |
| `--min-dp <n>` | Minimum read depth |
| `--min-alt <n>` | Minimum number of reads with the variant |
| `--min-af <f>` | Minimum allele fraction |
| `--min-gq <n>` | Minimum genotype quality |
| `--allow-homopolymer-indels <true\|false>` | Turn homopolymer indel calling on or off |

For short reads, the presets set these limits:

| Preset | Depth | Variant reads | Allele fraction | Genotype quality |
| --- | ---: | ---: | ---: | ---: |
| `sensitive` | 4 | 2 | 0 | 12 |
| `balanced` | 8 | 3 | 0 | 20 |
| `strict` | 12 | 4 | 0.25 | 30 |

- **`FILTER=LowGQ`** marks short-read calls with an uncertain genotype. Keep only `PASS` rows for a confident call set.
- **Very small long-read files:** With 200 reads or fewer, pulsar lowers the limits to a depth of 2 and one variant read. It
  does not do this if you set `--call-preset`, `--config`, `--set phasing.*`, or any option in the first table.

### Gene counts

A fragment is counted for the gene that its aligned bases overlap most. Introns and the gap between mates do not count.

| Option | Description |
| --- | --- |
| `--library-strand <none\|forward\|reverse>` | Count only genes on the matching strand. `reverse` is dUTP (`fr-firststrand`); `forward` is `fr-secondstrand`. Default: `none` |
| `--count-ambiguous <assign\|drop>` | Assign a fragment that overlaps several genes to the best one (default), or drop it |
| `--count-multimappers <all\|unique>` | Count multi-mapped fragments once at their primary position (default), or skip them. A proper pair counts if one mate is unique |
| `--include-zero-genes` | Also list genes without reads |

For long reads, TPM equals CPM, because one read is one molecule.

### Allele-specific expression

`--out-counts` adds allele-specific columns if heterozygous sites are known.

| Option | Description |
| --- | --- |
| `--vcf <vars.vcf>` | Use the genotypes in this file |
| `--ase-from-calls` | Use pulsar's own heterozygous SNV calls instead. Likely RNA-editing sites and `LowGQ` calls are left out. Cannot be combined with `--vcf` |
| `--ase-overlap <best\|all>` | Credit a site to the best gene (default) or to every gene with an exon there |

- Each fragment counts once per gene and phase set, based on bases with a quality of at least 20. Unphased sites are not
  combined; the deepest one is used.
- Rows without a genotype, as in dbSNP or gnomAD, guide the alignment but give no allele-specific counts. pulsar warns
  about them.
- SNPs whose reference base differs from the FASTA are skipped with a warning. If more than half differ, or the file has
  no readable rows, pulsar stops.

### Splice tables

**`--out-fraser`** lists split and unsplit reads per junction and the Intron-Jaccard index. `n_split_ambiguous` is the part
of `n_split` from reads that fit two places equally well. If the two are close, the counts mix a gene with a near-identical
copy, such as *SMN1* and *SMN2*, and a loss looks smaller than it is. Only the copy that receives these reads is marked.
`paralog_group` is the same for the junctions of such copies; `splice-screen` uses it to pool them for the whole cohort.

**`--out-sj`** has the nine columns of STAR's `SJ.out.tab` and can be used with `STAR --sjdbFileChrStartEnd` and IGV.
Counts are per fragment, not per read. Junctions need an overhang of 5 bp, and non-canonical junctions need 3 fragments.

### Files in STAR's formats

```bash
pulsar align ... -o s1.bam --mapq-unique 255 \
  --out-star-counts s1.ReadsPerGene.out.tab --out-star-log s1.Log.final.out --out-sj s1.SJ.out.tab
```

- **File names:** MultiQC finds the files only if the names end in `ReadsPerGene.out.tab` and `Log.final.out`.
- **`--out-star-counts`** lists every gene of the GTF, in the order of the GTF. The columns are: gene, unstranded, read 1 on
  the gene's strand (`--library-strand forward`), and read 2 on the gene's strand (`reverse`). One run fills all three. A
  fragment counts if it has one locus and overlaps exons of exactly one gene; the four `N_` rows hold all others. The
  options under [Gene counts](#gene-counts) do not change this table.
- **`--out-star-log`** has no time stamps and no section for chimeric reads. All unmapped reads are listed as `other`. Its
  first line names pulsar. **Do not compare its mapping rates with those of STAR**, also not in a MultiQC report: pulsar
  counts pairs as mapped that STAR rejects.
- **`--mapq-unique`** replaces the `MAPQ` of every record with `NH:i:1`, so the lower values of reads with many mismatches
  are lost. In the SAM specification, 255 means "not available", and tools may skip such reads. It changes only SAM and BAM
  files: variant calling, counts and all other outputs of the run stay the same.

[Compatibility](compatibility.md) lists what was tested, and how the numbers differ from those of STAR.

### Fusions

`--fusion-min-reads <n>` sets the minimum number of supporting reads (default: 2). The table has 12 columns; `n_reads` is
the sum of `split_reads` and `discordant_pairs`.

| | Long reads | Short reads |
| --- | --- | --- |
| **Evidence** | Clipped ends of 35 bp or more | Clipped ends of 25 bp or more, and discordant pairs within 100 kb of the breakpoints |
| **Minimum distance on one strand of a chromosome** | 250 kb (half of `max_intron_len`) between transcripts of the GTF, else 500 kb. No minimum if the order is reversed, as in a tandem duplication | 200 kb |

pulsar leaves out mitochondrial partners, near-identical genes (80% identity or more over 30 bp), and readthrough between
neighbors that is not at splice sites. Genes with three or more partners need 5 reads. For long reads, the SAM or BAM file
also has supplementary records with `SA` tags.

## `pulsar splice-screen`

```bash
pulsar splice-screen -o splicing.tsv s1=s1.fraser.tsv s2=s2.fraser.tsv ...
```

The inputs are `--out-fraser` tables. The result depends on the number of samples:

| Samples | Result |
| --- | --- |
| Fewer than 25 | Refused, unless you lower `--min-samples`; p-values are then not calibrated |
| 25 to 99 | The `--top-k` strongest events per sample, ranked; these are not significant calls |
| 100 or more | Events with an adjusted p-value of at most 0.1, a change in usage of at least 0.1, and a denominator of at least 10 |

Samples without reads or with other contig names (`1` instead of `chr1`) are reported and do not count.

| Option | Description |
| --- | --- |
| `--panel <sample>=<tsv>` | Background sample: used in the model, not reported; repeatable |
| `--samplesheet <tsv>` | Read samples from a [sample sheet](#sample-sheets) |
| `--gtf <genes.gtf>` | Also write gene-level results to `<out>.genes.tsv` |
| `--gene-panel <bed>` | Also test junctions with low coverage (at least 5 split reads in one sample) in these regions; results go to `<out>.panel.tsv` with separate Benjamini–Hochberg correction. The main output does not change |
| `--all` | Write every tested event without cutoffs |
| `--top-k <n>` | Events per sample below 100 samples (default: 10) |
| `--max-fdr <f>` | Adjusted p-value cutoff (default: 0.1) |
| `--min-delta-jaccard <f>` | Minimum change in usage (default: 0.1) |
| `--min-coverage <n>` | Minimum denominator (default: 10) |
| `--min-samples <n>` | Minimum cohort size (default: 25) |
| `--paralog-ambig-frac <f>` | Share of ambiguous reads in the cohort from which gene copies are pooled (default: 0.5) |
| `--null <bb-ae\|loo-bb>` | Statistical model (default: `bb-ae`) |
| `--latent-q <n>` | Number of latent factors (default: chosen automatically); `bb-ae` only |
| `--fdr-method <by\|bh>` | Benjamini–Yekutieli (default) or Benjamini–Hochberg; `bb-ae` only |
| `--allow-mixed-protocol` | Allow samples from different protocols, such as `sr` and `hifi` |

**Models.** `bb-ae` is a beta-binomial autoencoder in the style of FRASER. It tests junctions with at least 20 split reads
in one sample and a 25th-percentile denominator of at least 10. Unusual values are tested against a model fitted without
them. Each event gets the larger p-value of a beta-binomial and a logit-normal test. `loo-bb` is the older leave-one-out
beta-binomial model with pooled Benjamini–Hochberg correction; it needs about 4.3 GiB of RAM for 100 samples. If no junction passes the filter, pulsar suggests `loo-bb`.

**Sample quality.** `<out>.samples.tsv` has one row per sample with `sample`, `calls`, `qc`, and `tested`. `calls` is `NA`
for ranked results and with `--all`. `qc` is the first status that applies:

| `qc` | Meaning |
| --- | --- |
| `FAIL` | More than 50 calls |
| `NO_DATA` | No tested events |
| `LOW_DATA` | Fewer than half as many tested events as the cohort median |
| `STANDS_APART` | A profile that at most two other samples share (`bb-ae` only). Check for a failed library, a sample swap, or low depth |
| `PASS` | None of the above |

For `NO_DATA`, `LOW_DATA`, and `STANDS_APART`, few or no calls do not mean that splicing is normal.

## `pulsar outrider`

```bash
pulsar outrider -o expression.tsv s1=s1.counts.tsv s2=s2.counts.tsv ...
```

The inputs are `--out-counts` tables. At least 25 samples are needed by default.

| Option | Description |
| --- | --- |
| `--panel <sample>=<tsv>` | Background sample: used in the model, not reported; repeatable |
| `--samplesheet <tsv>` | Read samples from a [sample sheet](#sample-sheets) |
| `--all` | Write every tested gene without cutoffs |
| `--max-fdr <f>` | Adjusted p-value cutoff (default: 0.05) |
| `--min-abs-log2fc <f>` | Minimum absolute log2 fold change |
| `--min-median-count <f>` | Minimum median count of a gene (default: 10) |
| `--min-samples <n>` | Minimum cohort size (default: 25) |
| `--null <nb-ae\|t>` | Negative-binomial autoencoder (default), or Student's t with one latent factor per five samples |
| `--latent-q <n>` | Number of latent factors (default: chosen automatically) |
| `--fdr-method <by\|bh>` | Benjamini–Yekutieli (default) or Benjamini–Hochberg |
| `--allow-mixed-protocol` | Allow samples from different protocols |

The output has 12 columns; the last two are `raw_count` and `expected_count`. The order of input rows does not affect
it. With automatic selection of latent factors, `<out>.latent_q.tsv` shows how the number was chosen.

**Sample quality.** `<out>.aberrant.tsv` lists samples to check, with `sample`, `reason`, and `calls`:

| `reason` | Meaning |
| --- | --- |
| `NO_READS` | Removed: no reads |
| `MANY_OUTLIERS` | Removed: too many genes are outliers, as in a failed library |
| `MANY_OUTLIERS_KEPT` | With `--panel`: left out of the model fit, but still reported |
| `STANDS_APART` | Kept, but the model can adapt to this sample and hide its outliers |

Use `--panel` if a patient sample may have many true outliers. pulsar then does not remove it.

### Sample sheets

`--samplesheet` works for both cohort commands. The file is a TSV with a header and the columns `sample`, `path`, and
optionally `role` (`case`, the default, or `panel`). Relative paths start at the folder of the sheet. You can combine it with
samples on the command line, but names and paths must be unique.

## Configuration

Settings are applied in this order; later ones win:

1. Built-in defaults
2. `--preset`, then `--call-preset` (`align` only)
3. `--config <file.toml>`
4. The environment variables `PULSAR_OVERHANG_*` and `PULSAR_JUNCTION_*` (`align` only)
5. `--set <section.key=value>` (repeatable)
6. All other command-line options

The sections are `[align]`, `[splice_tensor]`, `[phasing]`, `[short_vcf]`, `[fusion]`, `[outlier]`, and `[splice_screen]`.
The top-level keys are `preset`, `call_preset`, `seed`, and `threads`. Unknown keys and values out of range are errors.
`align` writes the settings it used to `<out>.config.toml`.

- **`align.max_edits`** limits the edits in an alignment. An indel costs `1 + length/8`. `0` allows exact matches only.
- **`align.min_splice_anchor`** and **`splice_tensor.min_anchor`** are the same setting. Different values are an error.
- **`align.junction_exact_annot`** (on by default) uses an annotated or learned junction directly only if the overhang
  matches exactly. Otherwise pulsar also searches for new junctions. `PULSAR_JUNCTION_EXACT_ANNOT=0` turns it off.
- **`outrider`** reads `outlier.fdr_alpha`, `outlier.min_coverage` (for `--min-median-count`), and
  `splice_screen.min_samples`.
- **`--seed`** is only recorded. Alignment uses no random numbers.

## Files and safety checks

- **Extra files:** `index` and `align` write the settings and provenance to `<out>.config.toml` and `<out>.prov.json`.
- **Complete or absent:** Output is written to `<out>.partial` and renamed when it is finished. A failed run never leaves a
  half-written file. A second run with the same output stops with an error.
- **Complete sets:** One run publishes its files one after the other, and `<out>.prov.json` last. If a run stops in
  between, for example on a full disk, old and new files lie side by side. `<out>.prov.json` is then empty, or missing if
  there was none before. Use a set of files only if `test -s <out>.prov.json` succeeds, or rerun it. A run that stops before
  it replaces a file, for example on a damaged FASTQ file, usually leaves the old `<out>.prov.json` as it was. If
  the disk is full while the first file is written, `<out>.prov.json` can be empty although all old files are intact.
  `<out>` is the file given with `-o`, or else the first output file. Rerun with the same outputs: files that only an
  earlier run wrote are not touched.
- **Temporary files:** Sorting keeps at most 1 million read pairs in memory and puts the rest on disk, about 0.8 GB per
  million 2×150 bp pairs. By default this is next to the output. Use `--tmp-dir <dir>` to choose another existing, writable
  directory. pulsar never uses `$TMPDIR` by itself. Long-read runs with SAM, BAM or fusion output, and `ont-drna` runs
  with phasing, also put the packed reads there, 0.5 byte per base (3.1-3.3 GB for the full HG002 sets). This lowers the
  peak memory. A `--tmp-dir` in RAM (`/dev/shm`, or `/tmp` on some systems) cancels the saving. With `/dev/stdout` as the
  output, the default is the system temporary directory, which can be in RAM too.
- **Permissions:** A replaced file keeps its permissions and group, but not its access control lists. The output directory
  must be writable.
- **Containers:** If the output is a single bind-mounted file, pulsar copies the finished `.partial` file into it. This
  needs disk space for both.
- **Standard output:** Use `/dev/stdout`, not `-`. No extra files are written in this case.
- **Long short reads:** If a read longer than 192 bp appears with an option that does not support it, the run stops and
  writes no output.

pulsar refuses:

- an output path that is also an input or another output, also through links
- a read file given twice, for example as R1 and R2, also through links; a copy of the file is not noticed
- a FASTA with empty or repeated contigs, a GTF without exons, or a damaged `.gz` file
- compressed SAM output (`-o x.sam.gz`)
- paths that are not valid UTF-8

## Using the output with other tools

**Do not search for fusions in a pulsar BAM with Arriba or STAR-Fusion.** They need the chimeric records or the
`Chimeric.out.junction` file of STAR, which pulsar does not write. Arriba gives no error: it finishes with exit code 0 and
reports 0 fusions. It also missed the BCR::ABL1 fusion in its own test reads, which `--out-fusions` finds. Use
[`--out-fusions`](#fusions), or align with STAR for these tools.

The table shows what was run with the files of v0.29.0 (MultiQC and the `MAPQ` filter: the version after it): one unstranded human sample (HG002, 1 million pairs, GRCh38, GENCODE
46; 100,000 Kinnex reads for IsoQuant). "Works" means that the tool reads the file and gives a result. Counts and alignments
still [differ from those of STAR](intended-divergences.md#differences-from-other-tools).

| Tool | pulsar file | Result |
| --- | --- | --- |
| featureCounts, HTSeq | BAM | Works |
| FRASER 2.6.1 | BAM | Works |
| OUTRIDER | `--out-counts` | Works |
| regtools, LeafCutter, RSeQC, Picard | BAM | Works |
| rMATS | BAM | Works, but leaves out 156,430 reads as `NOT_PAIRED` (none with STAR) |
| GATK `SplitNCigarReads`, `HaplotypeCaller` | BAM | Works; tested on chr22 |
| IsoQuant | Long-read BAM | Works; tested on chr22 |
| STAR, as `--sjdbFileChrStartEnd` | `--out-sj` | Works |
| Arriba 2.5.1 | BAM | **Reports 0 fusions without an error** |
| STAR-Fusion | None | Not run; its input `Chimeric.out.junction` is not written |
| Filters for `MAPQ` 255, such as `samtools view -q 255` | BAM | Work with [`--mapq-unique 255`](#files-in-stars-formats). **Without it, they keep no reads**: unique reads have a `MAPQ` of up to 60 |
| MultiQC | `--out-star-log`, `--out-star-counts` | [Works](#files-in-stars-formats). It finds none of pulsar's other files |
| Salmon with alignments | BAM | Stops with an error: it needs alignments to transcripts |
| Outrigger | BAM | Crashes on unmapped reads; `--out-sj` works with old versions of Python and pandas |

Not tested: DROP, nf-core pipelines, kallisto, and ONT reads.

## Other commands and exit codes

| Command | Purpose |
| --- | --- |
| `pulsar --version --verbose` | Version, git commit, and whether the source had local changes |
| `pulsar ga4gh-header <fasta>` | Print a SAM header with sequence digests |
| `pulsar smoke <test>` | Run the built-in performance and accuracy tests. `--quick` makes speed and memory limits informational and writes no results unless `--output` is given |
| `pulsar bench` | Time an alignment run |

| Exit code | Meaning |
| --- | --- |
| `0` | Success |
| `1` | Error, such as invalid options, unreadable input, a cohort that is too small, or a failed `smoke` test |

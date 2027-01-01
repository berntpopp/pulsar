# Known limits

[← Documentation index](README.md)

This page describes what pulsar v0.29.0 does not support and where its results need care. Unless stated otherwise,
error rates come from simulated data.

## The most important limits

- **Variant recall is low at low read depth.** Use `--call-preset sensitive`, or run a dedicated caller such as
  `bcftools`, `DeepVariant`, or `Clair3` on the BAM file.
- **ONT direct RNA variant calls need care.** For high precision, keep SNVs only.
- **Reads longer than 192 bp** do not work with `--out-vcf`, `--out-cram`, or `--ase-from-calls` in short-read mode.
- **Cohort commands need at least 25 samples.** P-values are not calibrated below that.
- **Batch effects are not corrected.** All samples must match in tissue and library protocol.
- **`--out-cram` does not write standard CRAM.** `samtools`, IGV, and GATK cannot read it. Use BAM.
- **Arriba reports 0 fusions on a pulsar BAM, without an error.** Use `--out-fusions`. See
  [which tools can read pulsar's files](cli-guide.md#using-the-output-with-other-tools).

These features are not available: a per-site allele count table like that of `GATK ASEReadCounter`, `--out-sj` for long
reads, and stable identifiers for groups of near-identical genes.

## Reference and index

- **Reference size:** At most 255 contigs, 3.355 Gbp, and 1,310,720 distinct exon-junction windows from the GTF.
  Larger inputs are an error. `--primary-only` drops contigs whose names contain `_`, `HLA-`, or `EBV`, and keeps
  scaffolds such as `KI270728.1`.
- **One sample per VCF:** `--vcf` uses the genotypes of one sample (`--vcf-sample`). Population or multi-sample graphs
  are not supported.
- **Use the same `--vcf` for `index` and `align`.** An index stores the SNPs it was built with. A short-read run without
  `--vcf` refuses such an index, because known alternative alleles would count as reference. Any other difference prints
  a warning. Indexes from v0.24.1 and earlier are not checked.
- **`--low-mem` changes some alignments:** It leaves out about half of the seeds more than 512 bp from an annotated exon,
  or everywhere without a GTF. This affects repeats: 913 of 40,000 records differed in tandem gene copies without a GTF,
  and none with one. With other repeats, 762 of 60,000 differed without a GTF and 254 with one. Overall accuracy is
  similar, but do not mix `--low-mem` and standard indexes in a cohort.

## Alignment

### Short reads

- **Reads longer than 192 bp** are aligned in overlapping 192 bp tiles and joined (tested up to 2,000 bp). A joined read
  has at most two indels and six exon blocks. The rest is soft-clipped, and up to about 110 aligned bases next to a long
  clip can be lost.
- **Small exons:** Annotated internal exons down to 3 bp are found. Unannotated exons shorter than 12 bp are not.
- **Skipped small exons:** Unannotated skipping of an annotated exon needs at least 8 exact bases on both sides of the
  junction. Reads with 2 or more mismatches on a side shorter than 21 bp are clipped there. Junctions of exons shorter
  than 5 bp are aligned but not counted, so a partial skip of a 3 or 4 bp exon looks complete in the splice table.
- **Read order matters without a GTF:** Junctions learned from earlier reads help later ones. Shuffling the input changed
  1,737 of 100,000 records, 8 with `--two-pass`, and none with a GTF. The thread count never changes the output.
- **High error rates:** Reads with many errors near a splice site can be soft-clipped. In a high-error test, 91.45% of
  junctions in reads were recovered exactly.
- **Deletions next to a splice site** are harder than other deletions; 4 of 6 were found in a stress test.
- **Clipped ends:** A block of 1 to 4 bp between a clip and a junction is clipped too. In rare cases, an alignment with a
  4 bp end block and a 4 to 10 bp insertion scores better and is written instead (6 of 12,000 records in one test).

### Near-identical genes and exons

- **Identical exons:** A read that fits two copies equally well gets `NH 2` and `MAPQ 3`, unless its mate lies within
  3 kb of only one copy. That distance leaves out annotated introns, but a gap over more than 1,024 of them counts as
  longer. The read is written and counted at the copy next to the mate, or at the first copy if the mate does not decide.
  Split counts for exons that are identical over their whole length are therefore not meaningful. At most five equal
  placements are compared.
- **Short overhangs:** One or two bases past a junction are not evidence for either copy, so such reads keep `NH 1`. The
  same applies to 3 to 5 bases that fit two exons by chance (exons that agree in fewer than 12 of their first 16 bases).
  The chosen exon is then a guess, although `MAPQ` is 60.
- **Gene copies such as *SMN1* and *SMN2*:** Short reads cannot tell identical copies apart. `splice-screen` pools them if
  at least half of the cohort's reads fit both. A call is then reported at the first copy in the genome (*HYDIN2* for
  *HYDIN*), but the event can be in either. Exons that differ, such as exon 7, stay separate. The tables of `align` list each copy, and a read that fits both counts at the
  copy it was placed at. Unsplit reads that fit two loci are not shown separately.
- **Many isoforms and short exons:** If a gene has many isoforms with exons of about 35 bp, a read that fits a second copy
  can still get `MAPQ` 60. In simulated reads, this was the case for 0.7% of the mates of *PMS2* and for 0.3% to 0.4% of
  those of *SMN1* and *SMN2*.
- **Gene copies such as *SMN1* and *SMN2*:** Short reads cannot tell identical copies apart. `splice-screen` pools them,
  so a call names the pair of genes, not the affected copy. Exons that differ, such as exon 7, stay separate. If
  `n_split_ambiguous` is close to `n_split`, the counts are pooled. Unsplit reads that fit two loci are not shown
  separately.
- **Mates with many differences:** A mate with 5 or more differences from its own gene is placed at an exact copy
  elsewhere, if there is one. A read moved next to its mate at the cost of extra edits gets `NH >= 2` and `MAPQ <= 3`,
  and cannot support a new junction.

### Long reads

- **Long introns:** A step to the next exon can span an annotated intron of any length, or half of `max_intron_len`
  (250 kb by default). Longer unannotated introns end in a soft clip.
- **Read-through and deletion fusions:** An unannotated read-through transcript over a longer distance is reported as a
  fusion, because it looks the same as a deletion fusion such as *DNAJB1::PRKACA*. A deletion fusion over a shorter
  distance is aligned as an intron and is not in `--out-fusions`.
- **False junctions:** Noisy reads can align to a near-identical intronic copy of an exon. The rate was 0.30% for HiFi and
  0.53% for ONT cDNA in a stress test.
- **Chimeric molecules:** If both parts of a chimeric read align in order within 250 kb, pulsar joins them with an intron
  and reports a false junction.
- **Short end exons:** Poorly supported end exons are clipped. This can remove real end exons shorter than 15 bp next to
  an unannotated non-canonical junction.

## Variant calling

### Accuracy on human data

The [benchmark report](benchmarks/current-release.md#snp-accuracy) compares pulsar with two-step pipelines. In short, on
full-depth HG002 data (ONT: HG004):

- **PacBio Kinnex:** precision is higher and recall lower than with `minimap2 + bcftools`. At `DP >= 4`, recall is 59.8%
  against 83.9%.
- **Illumina:** results are close to `STAR + bcftools`. At `DP >= 4`, SNP precision is 61.3% on HG002 and 53.1% on HG001;
  indel precision is only about 28% on both. Wrong bases at read ends caused 23% (HG002) and 44% (HG001) of the false SNVs
  in v0.29.0 and no longer count. Of the remaining false SNVs on HG002, 44% lie at known RNA-editing sites (REDIportal).
  On 1 million pairs with v0.29.0, `--call-preset sensitive` raised SNP recall at `DP >= 4` from 30.9% to 54.9%, and
  lowered precision from 86.0% to 61.7%.
- **ONT direct RNA:** at `DP >= 15`, SNP precision is 42.0% and recall 37.0%. On HG001, precision at `DP >= 4` is 52.6%.
  pulsar reported 320 false indels on HG002 and 85 on HG001; in v0.26.0, indel F1 on HG002 was 0.026 at `DP >= 8`.
- **Illumina:** results are close to `STAR + bcftools`. RNA editing lowers precision for both at high coverage. On 1
  million pairs, `--call-preset sensitive` raises SNP recall at `DP >= 4` from 30.9% to 54.9%, and lowers precision from
  86.0% to 61.7%.
- **ONT direct RNA:** at `DP >= 15`, SNP precision is 70.0% and recall 62.7% on HG004. On HG001, precision at `DP >= 4` is 52.6%.
  Indels are rarely found: F1 is 0.036 at `DP >= 8` on HG004, with 312 false indels at `DP >= 4` and 85 on HG001.
  GIAB labels the HG004 file as HG002 ([details](../results/giab_ont_labels.md)).

Variants in genes with little or no expression (`DP < 8`) cannot be called reliably from RNA-seq alone.

### All reads

- **RNA editing:** `FILTER=RNA_EDIT` marks clustered `A>G`/`T>C` sites and skewed sites in known ADAR (`UAG`) and APOBEC1
  (`WCA`) motifs. Single edited sites outside these motifs can pass as `PASS`.
- **Variant types:** Complex multi-base and structural variants are not called.

### Short reads (`--out-vcf`)

- **PCR duplicates are neither marked nor removed,** so copies of one molecule count as separate evidence. On full-depth
  HG002, `samtools markdup` flags 68.8% of the pairs. This is an upper limit, because independent RNA molecules can look
  the same. Removing them raises SNP precision at `DP >= 4` (v0.29.0: 55.1% to 82.0%), but loses 44% of the true SNVs.
- **Read ends:** the outermost aligned base at each end of a read is no evidence for an SNV, so `DP` and `AD` can be lower
  than in other tools, and SNVs covered by few reads can be missed.
- **Indel length:** Only insertions and deletions of 1 to 15 bp are called.
- **`FILTER=LowGQ`** marks rows with a `GQ` below `--min-gq` (default 20; 12 with `--call-preset sensitive`, 30 with
  `strict`): an alternative allele is supported, but the genotype is uncertain. This includes every indel with fewer
  informative fragments than `--min-dp` (default 8). SNVs supported mostly by bases next to clipped ends are marked too,
  also with a higher `GQ`. `--min-gq 0` turns the filter off. Keep only `PASS` rows for a confident call set.
- **Heterozygous indels called `1/1`:** Reads that end near an indel cannot tell it from the reference. If most reference
  reads end there, the indel can be called `1/1` with `PASS` (3 of 14,856 heterozygous indels).
- **SNVs next to an indel:** Reads that end close to an indel can show mismatches instead of a gap. Next to complex or
  low-depth indels, this can still give a false `0/1` SNV 1 to 4 bp away.
- **Indels in dense SNV clusters:** Gaps can replace mismatches. In a cluster test, 12 of 1,160 true heterozygous indels
  with 3 to 6 supporting reads were lost, and 153 false indels passed. Listing the SNVs in `--vcf` avoids both.
- **Contamination:** If a third base makes up about 1/8 or more of the reads, a homozygous SNV can become `1/2`, mostly
  with `LowGQ`. With 10% such reads at 15 to 40× depth, 8% of homozygous SNVs became `1/2` with `PASS`. Homopolymers with
  slippage in 10% of reads gave a false `PASS` indel at up to 3% of sites, and at none with 5% slippage.
- **Gaps in repeats:** A sequencing error can move a gap within a repeat. Below 20×, this can lower a homozygous indel to
  `LowGQ`.
- **Overlapping variants:** Two alternative alleles at one position share a record. An SNV opposite a deletion, or
  overlapping indels with different start positions, are genotyped separately and without a `*` allele.

### Long reads (`--out-phased-vcf`)

- **Homopolymer indels:** Only `--preset hifi` calls them by default. The ONT presets leave them out to avoid false
  positives.
- **SNVs next to a homopolymer of 4 bp or more:** `hifi` calls them. The ONT presets do not.
- **SNVs that create or extend a homopolymer (ONT):** Reads often lose a base in such a run. pulsar treats this as read
  error up to 5% of reads per base of the run. Heterozygous sites are recovered if the same reads link them to a phased
  variant. Others can be missed, or called `1/1` with a low `GQ`.
- **Heterozygous SNVs without a linked variant (`hifi`):** need at least 5 reads, or 4 with `--call-preset sensitive`, and
  the variant in half of them (3 reads from a depth of 5). Possible A-to-I editing sites need 6 reads, else they are
  marked `RNA_EDIT`. If the strand of the gene rules out editing, the 6 reads are not needed.
  `GQ` compares genotypes only and does not say how likely the variant is real. At 4 or 5 reads it is 20 to 29, yet 4% to
  7% of these calls are false (HG001, HG002, HG005), and 8% to 14% with `--call-preset sensitive`. Filter by `DP` if this
  matters.
- **RNA editing and `phasing.min_edge_r2`:** links to `A>G`/`T>C` sites need `r² >= 0.65`, also if the setting is lower, as
  with `--call-preset sensitive`. Editing sites on the same reads can still support each other and pass as phased variants.
- **Homozygous calls need evidence:** `1/1` needs at least 5 informative reads with `hifi` and 8 with `ont-cdna`, and no
  sign of a second haplotype. Possible RNA-editing sites inside an editing motif also need 18 reads with `ont-cdna`, all
  showing the variant. Since v0.28.0, `ont-drna` uses base qualities instead of a fixed read count. In simulations with
  earlier versions, the number of 180 homozygous variants found was:

  | Reads | Error rate | Called |
  | ---: | ---: | ---: |
  | 100 | 5% | 153 |
  | 30 | 5% | 127 |
  | 20 | 10% | 102 |

  At 20 to 50 ONT reads with 8% to 10% error, about 1% of homozygous sites were called `0/1`.
- **Do not filter `1/1` calls by `GQ`.** RNA alone cannot rule out a heterozygote with one silent allele, so `GQ` stays
  low: at most 16 at 40 reads, 20 at 100, 23 at 200, and 32 at 1,500. It is capped at 10 if several reads differ from the
  alternative allele by one inserted or deleted base, and an intron over the site can lower it to 1. Use `QUAL` to judge
  whether a variant is present. Exception: homozygous sites with several deviating reads, which v0.29.0 left out.
  They have `GQ` 1, and 15% to 25% of them are false, mostly with `QUAL` 99 too.
- **Heterozygotes called `1/1`:** This happens if RNA does not show the other allele, for example because of a silent
  allele, exon skipping, or a transcript that ends before the site. With ONT, it also happens when two short deletions of
  similar length lie opposite each other at a 75:25 ratio (10 of 36 sites at 40 reads). All such calls had `GQ <= 16`.
- **Homozygous SNV next to a heterozygous indel:** The SNV is called `0/1` if the haplotype with the indel can be written
  without it.
- **Two alternative bases at one site:** These are written as two `0/1` records, not as `1/2`. `AD` counts only reads that
  support the reference or that allele, so it can add up to less than `DP`. With noisy reads, the site can be missed.

## Allele-specific expression

- **Read ends count with a genotyped `--vcf`,** unlike in `--out-vcf` and `--ase-from-calls`. They are 1% (HG002) and 2%
  (HG001) of the allele counts. Ignoring them did not change the mean share of the alternative allele (0.501 and 0.503).
  It moved the share by 0.1 to 0.2 percentage points at SNPs between `A`/`T` and `C`/`G`, in opposite directions, and made
  no gene significant (FDR < 0.05) in either sample.
- **Highly variable genes:** The model allows for imbalance in many genes, but a gene with extreme technical variation can
  still give a false call. Confirm important results with replicates or DNA.
- **Few covered genes:** With fewer than 5 genes at a depth of 5 or more, the dispersion cannot be estimated. pulsar
  assumes 0.005 and prints a warning. This can inflate calls.
- **No VCF:** `--ase-from-calls` rarely finds monoallelic genes, because their reads show no heterozygous site.

## Cohort commands

### Both commands

- **Cohort size:** Fewer than 25 samples are refused. `--min-samples` lowers this limit and prints a warning. The count
  includes `--panel` samples and leaves out empty ones.
- **Samples that stand apart:** `STANDS_APART` marks one to three samples with a profile that no other sample shares. They
  stay in the model, which can adapt to them and hide their calls. A good library with about 1/6 of the usual depth can
  also be marked. Not detected are four or more samples that fail in the same way, mild failures (about 10% of features
  changed), and most failures in tables with fewer than about 200 testable features.
- **Several libraries per person:** If at least half of the samples have a replicate, every sample can look distinct. If
  more than a quarter of the cohort would be marked, pulsar marks nobody and prints a warning, so failed libraries are
  missed. Use one library per person where possible.

### `splice-screen`

- **Fewer than 100 samples:** The output ranks events instead of making calls. In cohorts of 25 to 50 samples without
  outliers, p-values up to 1e-4 occurred up to 3.8 times as often as expected.
- **100 samples:** The same p-values occurred 0.2 to 1.7 times as often as expected, with at most 0.04 false calls per
  sample.
- **Junctions seen in one sample only:** With about 100 reads, most were called at a usage of 0.3 and nearly all from 0.5.
  At 0.2, most were called with 100 samples and few with 25 to 50. At 0.1, none were called.
- **Partial losses:** Detection depends on how much a junction varies between samples. This table shows how many of 120
  losses were called, with 100 samples and one carrier. SD is the standard deviation on the logit scale.

  | Loss | SD 0.15 | SD 0.25 | SD 0.40 |
  | --- | ---: | ---: | ---: |
  | 30% | 77 | 39 | 16 |
  | 50% | 109 | 83 | 49 |
  | 90% | 120 | 119 | 120 |

- **Events shared by several samples** are harder to find. With three carriers, 262 of 285 losses of 90%, 156 of 284
  losses of 60%, and 125 of 287 gains were called.

### `outrider`

- **`--latent-q` set too low:** If it is far below the number of real factors, normal samples show outliers in many genes
  and are removed as `MANY_OUTLIERS`. Automatic selection avoids this.
- **Many outliers in one sample:** Automatic selection can also set `--latent-q` too high and hide them. In one test with
  150 outliers in a single sample, pulsar chose 7 factors instead of 6 and made no calls in that sample.
- **Highly variable genes** can still give false calls in small cohorts.

## File formats and platforms

- **`.pcrm` files:** `--out-cram` writes pulsar's own compressed format, also if the file name ends in `.cram`. Format 2.0
  has checksums and cannot be read by v0.24.1 and earlier. Format 1.0 files are read without a checksum test.
- **BAI indexes** from `--write-bai` work like those from `samtools index`, but are not identical byte for byte and can be
  larger (4.43 MB against 2.35 MB for 10 million pairs).
- **Linux only:** Release builds and memory tuning target Linux on x86-64 and aarch64.

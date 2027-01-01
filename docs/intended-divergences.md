# Intended divergences

[← Documentation index](README.md)

This page lists deliberate changes to pulsar's output between releases, and design differences from other tools. Changes
that only affect speed or memory are in the [changelog](../CHANGELOG.md).

Each entry names the affected outputs, the reason, and the measured effect. `A → B` means before and after. Effects were
measured on simulated data unless a human sample (such as HG002) is named. `DP` is read depth, and F1 values for
junctions require exact positions.

- [Differences from other tools](#differences-from-other-tools)
- [v0.30.0](#v0300) · [v0.29.0](#v0290) · [v0.28.0](#v0280) · [v0.27.0](#v0270) · [v0.26.0](#v0260) · [v0.25.0](#v0250) · [v0.24.1](#v0241) · [v0.24.0](#v0240)

## Differences from other tools

| Tool | Difference in pulsar |
| --- | --- |
| `STAR` | Uniquely mapped reads get a Phred-scaled `MAPQ` of up to 60, not 255 (`--mapq-unique 255` writes STAR's value). Ties are resolved by score, then by distance to a uniquely placed mate within 3 kb, then by coordinate. A mate near only one copy makes the read unique |
| `STAR` | `--out-sj` counts fragments, not reads. It needs a 5 bp overhang, and 3 fragments for non-canonical junctions. Annotated junctions use the strand from the GTF, so 176 of 286,620 shared junctions differ in strand on HG002 |
| `STAR` | `--out-star-counts` and `--out-star-log` use STAR's formats, but count pulsar's alignments. See [compatibility](compatibility.md) |
| `minimap2` | Long-read alignment uses the SNP alleles from `--vcf`, and variants are called and phased in the same run |
| `FRASER` | `splice-screen` reads the Intron-Jaccard tables from `align` and does not need BAM files. The number of latent factors is chosen with a fixed random seed |
| `OUTRIDER` | `outrider` tests only genes with a median count of at least 10 and removes samples with very many outliers unless `--panel` is used |

## v0.30.0

Measurements of all changes together are in the [release validation](../results/v030_release_validation.md).

### Short reads: `LowGQ` in the VCF header

- **Affected:** one header line of `--out-vcf`, only if `--min-gq`, `--call-preset` or a config file changes the limit.
- **Reason:** The line always said that `GQ` is below 20. It now names the limit that was used. The rows do not change.

### Short reads: read ends are no evidence for SNVs

- **Affected:** SNVs, `DP`, `AD`, `GQ` and `PL` in `--out-vcf`, also at `--vcf` sites, and the allele counts of
  `--ase-from-calls`. Alignments do not change.
- **Reason:** The first sequenced base is often wrong. On HG002, 14 to 19 of 1,000 first bases differ from the reference,
  against about 1 inside the read; on HG001, 108 of 1,000 in the first mate. The outermost aligned base at both ends of a
  read now counts neither for the reference nor for an alternative allele. Where mates overlap, an inner base of the other
  mate still counts.
- **Effect** (`PASS` SNVs without `RNA_EDIT`, GIAB truth):

  | Sample | Depth | True | False | F1 |
  | --- | --- | ---: | ---: | ---: |
  | HG002, 107 million pairs | `DP >= 4` | 98,293 → 97,620 | 80,079 → 61,595 | 0.483 → 0.503 |
  | HG002 | `DP >= 15` | 73,018 → 72,923 | 40,728 → 31,382 | 0.742 → 0.778 |
  | HG001, 40 million pairs, held out | `DP >= 4` | 52,119 → 51,440 | 81,028 → 45,443 | 0.404 → 0.463 |
  | HG001 | `DP >= 15` | 33,685 → 33,638 | 32,927 → 17,800 | 0.647 → 0.756 |

- **Trade-off:** `DP` and `AD` are slightly lower at most sites. Sites that fall below 8 fragments are lost: 0.7% (HG002)
  and 1.3% (HG001) of the true SNVs at `DP >= 4`.
- **Indels** keep their own rule for read ends. At `DP >= 4` on HG002, true indels 10,722 → 10,721 and false ones 28,152 →
  28,218.
- **Unchanged:** allele-specific counts with a genotyped `--vcf` still use read ends. This adds no reference bias; see
  [known limits](known-limits.md#allele-specific-expression).

### Files in STAR's formats

- **Affected:** nothing by default. `--out-star-counts`, `--out-star-log` and `--mapq-unique` are new and optional; the
  golden manifest only gains the three `sr_star` rows.
- **Reason:** MultiQC and scripts for STAR look for `ReadsPerGene.out.tab`, `Log.final.out` and `MAPQ` 255. See
  [compatibility](compatibility.md).

### Near-identical genes: pooled for the cohort, not for the sample

- **Affected:** `--out-fraser` (short and long reads), `splice-screen`, and allele counts in `--out-counts` of long reads.
- **Reason:** `align` pooled the copies of a junction if at least half of its reads fit both. Near that limit, the junction
  was at *HYDIN* in one sample and at *HYDIN2* in the next, which looks like a splicing event. `align` now writes both
  copies and a common label in the new last column `paralog_group` (before `protocol` for long reads). `splice-screen`
  pools them once, with the reads of the whole cohort.
- **Effect** on 30 simulated samples: junctions that switch between copies 20 → 0, false *HYDIN* hits with `p < 1e-4`
  2 → 0 samples. The planted events stayed. On 500,000 HG002 Kinnex reads, the allele counts of three genes no longer
  include reads of a copy.
- **Trade-off:** in a single table, the reads of a gene and its copy are no longer added up. Tables of older versions still
  work, but are pooled per sample. Do not mix them with new ones, which can cause false events (`splice-screen` warns):
  run `align` again for the whole cohort.

### Golden gate: a gene with an exact copy on the other strand

- **Affected:** no output. `fixtures/golden/manifest.tsv` gains two rows for a new test, written by the version before the
  speed changes. All other rows are unchanged.

### Short reads: a second gene copy is no longer missed

- **Affected:** `NH` and `MAPQ` of short reads, and all outputs made from them.
- **Reason:** If one copy of a gene has several isoforms, their windows filled the candidate list, or made that strand look
  better than the other one. The second copy was not compared, and the read got `MAPQ` 60. Isoforms that put a read on the
  same bases now count as one candidate, and the other strand is searched if it has as many seeds.
- **Effect on 2 million simulated pairs** (GRCh38, GENCODE v46; a second seed agreed): reads that fit two places but had
  `MAPQ` 60 fell from 7,058 to 390 of 63,407 mates. Wrong places with `MAPQ` 60 fell from 1,159 to 655. The largest changes
  in simulated reads of single genes were in *IKBKG* (23.2% → 0.07% false `MAPQ` 60), *PMS2* (9.3% → 0.7%), *HYDIN*
  (6.5% → 0.07%) and *NCF1* (2.6% → 0.01%).
- **Trade-off:** 473 of 3.9 million correct mates with one possible place lost `MAPQ` 60. On
  full-depth HG002, 0.5% of the records lost it, many in parent genes of processed pseudogenes, and the counts of 1,119
  genes changed. True SNVs in the GIAB regions changed from 103,337 to 103,302, false ones from 74,994 to 74,774.

### Long reads: SNV calls at low depth and editing sites

- **Affected:** `--out-phased-vcf`, and the haplotypes used by `--out-asj`, of all long-read presets.
- **Shallow heterozygous SNVs (`hifi`):** without a linked variant they needed 6 reads, homozygous ones 5. Both now follow
  `phasing.min_hom_depth` (the first up to 6), with the variant in half of the reads, or in 3. Possible A-to-I editing
  still needs 6 reads.
- **Homozygous sites with a few other reads** were missing from the file: too many such reads for `1/1`, too few for `0/1`.
  They are now `1/1` with a low `GQ`, unless a linked variant proves a second haplotype.
- **Editing sites with `--call-preset sensitive`:** the preset accepts links between variants from `r² >= 0.50`. Editing
  sites reach that by chance, joined the phase set of a real variant and became `PASS`. Links to `A>G`/`T>C` sites now
  need the default of 0.65. No default output changes through this rule.
- **`phasing.min_hom_depth = 8` with `hifi`** was silently read as 5 and now means 8. The `hifi` default of 5 is written to
  `<out>.config.toml`, so `config_sha256` of `hifi` runs changes. `--preset ont-cdna --set phasing.platform=hifi` now
  needs 8 reads for `1/1`; add `--set phasing.min_hom_depth=5` for the old value.
- **Effect on SNVs** (`hap.py`, true / false calls and F1, v0.29.0 → now). HG005 was not used to choose the
  rules. `hifi` rows count regions that are also deep enough with `minimap2`. The HG004 reads are the GIAB file labelled
  HG002 GM24385:

  | Sample | `DP` | Default | `sensitive` |
  | --- | ---: | --- | --- |
  | HG002 Kinnex | >= 4 | 104,157 / 5,711, 0.752 → 106,054 / 5,926, 0.759 | 114,577 / 8,092, 0.790 → 119,057 / 8,123, 0.809 |
  | HG002 Kinnex | >= 8 | 76,416 / 2,902, 0.898 → 76,806 / 2,987, 0.900 | 76,425 / 3,164, 0.897 → 76,758 / 2,896, 0.900 |
  | HG002 Kinnex | >= 15 | 42,535 / 920, 0.924 → 42,877 / 961, 0.927 | 42,479 / 903, 0.923 → 42,798 / 914, 0.927 |
  | HG001 Iso-Seq | >= 4 | 18,287 / 875, 0.735 → 18,617 / 921, 0.743 | 20,024 / 1,270, 0.772 → 20,869 / 1,368, 0.790 |
  | HG001 Iso-Seq | >= 8 | 14,448 / 516, 0.880 → 14,517 / 536, 0.882 | 14,442 / 533, 0.879 → 14,493 / 526, 0.881 |
  | HG001 Iso-Seq | >= 15 | 9,718 / 205, 0.904 → 9,784 / 215, 0.907 | 9,708 / 197, 0.904 → 9,756 / 205, 0.906 |
  | HG005 MAS-seq | >= 4 | 53,964 / 2,589, 0.742 → 55,139 / 2,724, 0.751 | 60,999 / 3,884, 0.793 → 63,891 / 3,912, 0.815 |
  | HG005 MAS-seq | >= 8 | 38,069 / 1,349, 0.904 → 38,386 / 1,409, 0.907 | 38,090 / 1,466, 0.903 → 38,358 / 1,384, 0.907 |
  | HG005 MAS-seq | >= 15 | 23,777 / 525, 0.923 → 24,068 / 556, 0.928 | 23,748 / 537, 0.922 → 24,007 / 541, 0.927 |
  | HG004 ONT dRNA | >= 4 | 7,777 / 3,193, 0.544 → 7,902 / 3,234, 0.550 | 7,700 / 4,743, 0.512 → 7,792 / 4,241, 0.526 |
  | HG004 ONT dRNA | >= 8 | 6,807 / 2,843, 0.628 → 6,932 / 2,884, 0.634 | 6,727 / 4,436, 0.580 → 6,815 / 3,940, 0.598 |
  | HG004 ONT dRNA | >= 15 | 5,176 / 2,215, 0.662 → 5,296 / 2,256, 0.670 | 5,087 / 3,649, 0.599 → 5,175 / 3,234, 0.621 |
  | HG001 ONT cDNA | >= 4 | 11,448 / 7,695, 0.380 → 11,754 / 7,755, 0.388 | 14,336 / 8,745, 0.447 → 14,539 / 8,577, 0.453 |
  | HG001 ONT cDNA | >= 8 | 11,207 / 7,212, 0.530 → 11,513 / 7,272, 0.540 | 11,212 / 7,088, 0.532 → 11,398 / 6,967, 0.540 |
  | HG001 ONT cDNA | >= 15 | 8,274 / 3,562, 0.618 → 8,561 / 3,618, 0.632 | 7,499 / 3,254, 0.584 → 7,680 / 3,256, 0.594 |

- **Editing rule alone**, `sensitive`, phased `A>G`/`T>C` calls (true / false): HG002 13,557 / 1,949 → 13,520 / 1,317,
  HG001 2,475 / 93 → 2,468 / 54, HG005 6,969 / 739 → 6,960 / 486.
- **Trade-off:** with the default preset, false calls rise by 1% to 6%, most of them at a depth of 4 to 7 with `hifi`. In a
  simulation, APOBEC1 `C>U` editing in 3 of 5 `hifi` reads now gets `PASS`. The blood cell lines show no excess: of the
  new calls at 4 or 5 reads, 97% of `C>T`/`G>A` and 96% of transversions are true (HG002; HG005 98% and 97%). Other
  tissues were not tested.
- **Indels, speed and memory:** default indel calls stay the same, except one record each in HG002 and
  HG005. Run time and peak memory change by less than 0.5% (HG002 Kinnex, HG004 ONT dRNA).

### Long reads: junctions next to known sites, skipped exons and gene copies

- **Affected:** alignments, `MAPQ`, `--out-asj`, `--out-fusions` and `--out-phased-vcf` of all long-read presets.
- **Novel junctions seen in one read** were moved to any known site within 10 bp. A `GT-AG` junction on the strand of the
  known one now stays if the read matches the 10 bases on both sides exactly. Illumina reads of the same person support
  57% of them on 1,000,000 HG002 Kinnex reads and 34% and 38% on two sets of 1,000,000 HG002 ONT direct RNA reads, against
  27%, 26% and 28% of the other novel `GT-AG` junctions seen in one read and 3-5% of unused `GT-AG` positions next to the
  same sites.
- **Skipped annotated exons** are put back if their bases were aligned to the intron next to the neighbouring exons and the
  two annotated introns fit the read better. On 150,000 HG001 ONT direct RNA reads, 319 unannotated junctions became 655
  annotated ones.
- **Gene copies:** the second opinion on the locus without annotation compared an alignment built from few seeds, so an
  annotated but diverged copy could win over an exact one. It now compares the best alignment of that copy. In a
  simulation with hidden transcripts, 343 HiFi reads had a false 124 kb intron between *TBC1D3* copies; now 17 have it.
- **Effect on simulated reads** (two seeds, 300,000 reads per type and seed), false junctions: 18,006 → 16,176 and
  20,156 → 18,997 (HiFi), 11,094 → 9,780 and 10,139 → 8,271 (ONT cDNA), 9,540 → 8,416 and 8,762 → 7,220 (ONT direct
  RNA). Missed junctions fall as well. Half of these reads come from a simulator with 1% cryptic sites and 1% skipped
  exons.
- **Trade-off:** sequencing errors can also look like a novel site, more often on ONT than on HiFi reads (see the support
  above). Filter novel junctions seen in one read if you need certainty. Real ONT reads do not show a gain from
  the gene copy change: 486 of 3,000,000 reads move, and of those that minimap2 places with `MAPQ` >= 10 it prefers the
  old place for 112 and the new one for 74. Of the moved reads, 77% now have `MAPQ` 0-3.
- **Other outputs:** variant calls hardly change: on full HG002 Kinnex at `DP >= 4`, true SNVs 106,491 → 106,493 and false
  ones 3,856 → 3,861. `--out-asj` has 27 rows less of 49,478 there and 50 less of 12,547 on ONT direct RNA: a few reads
  moved between gene copies, so a SNV lost its phase partner and the rows of that gene went with it. Fusions are the
  same; one immunoglobulin row gains reads in each set.

## v0.29.0

Measurements and commands are in [the v0.29 audit](../results/v029_audit.md).

### Long reads: junctions, exons and alignment ends

- **Affected:** alignments, `--out-asj`, `--out-fusions` and `--out-phased-vcf` of all long-read presets.
- **Annotated middle exons** are also scored without an exact 15-base match, which noisy reads often lack. Before, they
  were reported as exon skipping.
- **Alignment ends:** an alignment no longer starts or ends in a gap (3 of 2.5 million HG004 ONT reads still do), and an end exon without an aligned base is removed
  with its junction.
- **Clipped end exons** are searched again behind annotated introns, with gaps allowed. Noisy ends often have no exact
  15-base match, so the read lost its last exon. On 150,000 simulated ONT cDNA reads, reads without an end exon fell from
  8,270 to 4,691 and junction F1 rose from 0.967 to 0.973 (held-out seed: 0.964 to 0.971). HiFi did not change, and ONT
  direct RNA gained less than 0.001.
- **Poly(A) tails:** seeds inside the clipped tail no longer place a read. More ONT cDNA reads are unmapped as a result
  (285 → 2,361 of 150,000 simulated reads), with no loss of correct placements. Reads with fewer than 16 bases besides the
  tail are unmapped.
- **Effect on HG001** (150,000 ONT direct RNA reads, held out): annotated junctions 370,733 → 382,094, unannotated ones
  9,943 → 5,901, alignments ending in a gap 724 → 0.
- **Effect on simulated ONT cDNA reads:** junction F1 0.953 → 0.967.

### Long reads: `MAPQ` in tandem gene copies

- **Affected:** `MAPQ`, `NH` and gene counts of long reads.
- **Reason:** A second copy within 250 kb was never compared, so equal copies got `MAPQ` 60. They now get `MAPQ` 0.
- **Effect on simulated reads:** wrong placements with `MAPQ` 60 fell from 318 to 62 (ONT cDNA) and 287 to 69 (ONT direct
  RNA). Counts in tandem gene families change, because tied reads are now multi-mapped.

### Fusions: partner order

- **Affected:** the order of the two partners and their strands in `--out-fusions`, for long and short reads.
- **Reason:** The first partner is the 5' partner. Reads on the reverse strand, and unstranded reads of the opposite cDNA
  strand, gave the two in reverse. With `--gtf`, the strands of the genes now decide.
- **Effect on simulated reads** (two seeds): the 5' partner came first in 23 of 41 true long-read calls, now in all 42.
- **Trade-off:** Reads of both strands now share one call and its median breakpoint. In one deep simulation, a true fusion
  whose breakpoint is 14 bases off the splice sites is no longer called; before, 3 of its 49 reads passed as a second call.

### Long reads: read-through is not a fusion

- **Affected:** `--out-fusions` and supplementary records of all long-read presets, with `--gtf`.
- **Reason:** A step of up to 250 kb to a later exon on the same strand is aligned as an intron. The same step was
  reported as a fusion if the read end was too noisy to align across it.
- **Unchanged:** longer steps, tandem duplications and inversions. A deletion fusion such as *DNAJB1::PRKACA* (400 kb) is
  still reported.

### Long reads: variant calls

- **Affected:** `--out-phased-vcf`; the first item also changes `CIGAR` strings.
- **Split gaps** within 16 bases are joined if that adds no mismatch, so one indel is no longer split and lost.
- **Reads that skip a whole gene** no longer count as a second allele of its variants.
- **SNVs explained by an indel** on the same haplotype are removed.
- **Effect on HG002 Kinnex** (5.00 million reads, `DP >= 4`): true SNVs 100,979 → 104,205, false SNVs 8,392 → 6,104, true
  indels 8,223 → 9,825, false indels 2,884 → 2,930.
- **Effect on HG004 ONT direct RNA** (7.01 million reads, `DP >= 4`): SNV F1 0.540 → 0.544, with 48 more true and 5
  more false SNVs. GIAB labels this file as HG002, and earlier versions of this page scored it against that truth
  ([details](../results/giab_ont_labels.md)).

### Long reads: supplementary records of fusions

- **Affected:** the supplementary records and `SA` tags that `--out-fusions` adds to SAM and BAM files. The fusion table and
  all other records are unchanged.
- **`NM` and `CIGAR`:** Supplementary records had no `NM`, their `SA` tag said 0, and their `CIGAR` was a single match
  block, also across introns. They now have the exact `NM` and a `CIGAR` with introns and gaps, as primary records do.
- **Effect on simulated reads:** all 1,426 supplementary records match an `NM` recomputed from the reference.

### Long reads: unannotated end exons need 35 matching bases

- **Affected:** alignments and `--out-asj` of all long-read presets.
- **Reason:** The limit of 35 bases counted mismatches as support. Adapter bases of a chimeric molecule, aligned next to
  its second part, could pass it and gave a false intron.
- **Effect on 20,000 simulated reads** of a 34 kb genome: false junctions 59 → 30 (ONT cDNA), 31 → 20 (HiFi) and 21 → 19
  (ONT direct RNA), with no true junction lost. On chr19-22, results change by less than 0.001.

### Short reads: micro-exons and `XS`

- **Affected:** alignments, `--out-fraser`, `--out-sj`, `--out-exon-counts`, `--out-bedgraph` and `--out-qc`. `--out-vcf` and
  `--out-counts` did not change on 1 million HG002 pairs.
- **Micro-exons** next to a novel junction are aligned as exons, not written as insertions. Exact alignments of simulated
  micro-exon reads: 0 → 1,121 of 1,260.
- **`XS`** comes from the first junction with a known strand, so it is no longer missing if the first junction has none.

### Short reads: false SNVs inside a homozygous deletion

- **Affected:** `--out-vcf`.
- **Reason:** Reads that end just past a deletion can show mismatches on the deleted bases. Such a read end is no longer
  evidence for an SNV on a base that a `1/1` deletion removes. In repeats, this holds only if every placement of the gap
  removes the base. SNVs from `--vcf` stay.
- **Effect on simulated reads** with dense indels: false `PASS` SNVs 338 → 241, with no true call lost.
- **Effect on HG002** (107.4 million pairs): 9 `PASS` calls of 367,858 records are gone. None is in the GIAB truth set, and 8
  lie in its high-confidence regions.

### Inputs and `outrider`

- **`outrider`** adds up the rows of a `gene_id` found on two contigs. Before, it used only the last row.
- **Read names** in SAM output are cut to 254 bytes, as in BAM. **Blanks** inside FASTA sequence lines are ignored.
- **`--write-bai`** is refused before alignment if a contig is longer than 536,870,912 bp.

### Cohort commands: sample order and repeated tables

- **Affected:** `splice-screen` and `outrider`, if the samples are not given in name order.
- **Sample order:** samples and panel samples are now fitted in name order. Before, the automatic number of latent
  factors, and with it p-values and calls, could change with the order of the arguments. Tables that list the samples
  still follow the command line. `outrider` calls with equal p-values are listed in name order.
- **Repeated tables:** the same file under two sample names is now an error, also without `--panel` or `--samplesheet`.
- **Effect:** none for samples given in name order. In other orders, p-values change slightly, and more if the number of
  latent factors changes: up to 1.0 (`outrider`) and 12.4 (`splice-screen`, 33 samples) in log10 on simulated cohorts.

### Insert size of overlapping mates

- **Affected:** the mean, standard deviation and histogram of the insert size in `--out-qc` (short reads).
- **Reason:** if overlapping mates placed the same intron a few bases apart, it was subtracted twice, and the insert size
  fell to 0 or far too low.
- **Effect:** 43 of about 99,000 simulated pairs; mean 250.69 → 250.77, median unchanged.

## v0.28.0

### ONT direct RNA: base qualities in variant calling

- **Affected:** `--out-phased-vcf` with `--preset ont-drna`.
- **Reason:** Fixed read-depth limits rejected many true homozygous sites. Calling now weighs each read by its base
  quality. Phasing still uses plain read counts, and sites are marked `RNA_EDIT` only with an editing motif or a cluster.
- **Effect on HG001** (150,000 reads, held out, `DP >= 4`): true SNPs 226 → 545, precision 0.404 → 0.526, F1 0.134 →
  0.283, false indels 86 → 85.
- **Effect on HG004** (7.01 million reads, labelled HG002 by GIAB): F1 at `DP >= 15` 0.424 → 0.660 and at `DP >= 4`
  0.277 → 0.540. Phased pairs 790 → 1,217, with a switch error of 0.25%.

### Short reads: indels next to splice sites

- **Affected:** `--out-vcf`.
- **Reason:** Indels within 5 bp of a splice site are ignored, because alignment errors there look like indels. The check
  now covers the whole indel, not only its start. Next to well-supported annotated junctions, it lets through 1 bp
  insertions and deletions whose length is not a multiple of 3, unless a shifted splice site explains the insertion.
- **Effect on HG002** (107.4 million pairs): 35 to 43 fewer false indels and no true indel lost.
- **Effect on simulated reads:** 4,927 true and 1,485 false indels (precision 0.768), which restores the accuracy of
  v0.25.0.

## v0.27.0

### `outrider`: new default correction and columns

- **Affected:** the `outrider` output table and `.aberrant.tsv`.
- **Benjamini–Yekutieli correction** (`--fdr-method by`) replaces Benjamini–Hochberg as the default. In a cohort with known
  outliers, false calls fell 29 → 3 and recall fell 0.883 → 0.829. `--fdr-method bh` restores the old behavior.
- **New columns** `raw_count` and `expected_count` at the end of the table.
- **Input order** no longer affects the result, because genes are sorted by ID first.
- **`--panel`** (new option) keeps a sample with many outliers, reported as `MANY_OUTLIERS_KEPT`.

### Cohort commands: mixed protocols are refused

- **Affected:** `splice-screen` and `outrider`.
- **Reason:** Differences between protocols look like outliers. `--allow-mixed-protocol` overrides the check.

### Fusions: two new columns

- **Affected:** `--out-fusions`.
- **Change:** `split_reads` and `discordant_pairs` are added at the end; together they equal `n_reads`.

### Short reads: sites next to unknown bases

- **Affected:** alignments at sites with two alternative alleles next to `N` or other ambiguous bases.
- **Reason:** The second alternative allele could be scored as a mismatch.

## v0.26.0

### Long reads: more accurate junctions

- **Affected:** alignments, `--out-phased-vcf`, `--out-asj`.
- **Reason:** Junctions are moved to nearby annotated or well-supported splice sites, and unsupported read ends are clipped.
- **Effect:** junction F1 for ONT cDNA 0.373 → 0.534, HiFi 0.565 → 0.693, ONT direct RNA 0.756 → 0.818.

### Long reads: variant calling and phasing by platform

- **Affected:** `--out-phased-vcf`, `--out-asj`.
- **Change:** `hifi` now calls SNVs next to homopolymers of 4 bp or more; the ONT presets still do not. The ONT presets have
  stricter indel checks.
- **Effect on simulated reads:** HiFi SNP F1 0.714 → 0.773 and allele-specific junction F1 0.939 → 0.978. ONT direct RNA
  indel F1 0.400 → 0.667.
- **Trade-off for HiFi:** in the same test, indel F1 fell 0.857 → 0.800 and phasing switch error rose 0.0071 → 0.0103. On
  human Kinnex data, the switch error is 0.03%.
- **Trade-off for ONT direct RNA** (HG001, 150,000 reads, `DP >= 4`): false indels 3,389 → 86 and true SNPs 198 → 226, but
  SNP precision 0.667 → 0.404. v0.28.0 raises precision to 0.526.
- **Trade-off for ONT cDNA:** unphased heterozygous SNVs now need a depth of 8 instead of 38. On HG001 cDNA (1.74 million
  reads, `DP >= 4`), true SNVs 2,071 → 3,944, precision 0.879 → 0.640, and F1 0.224 → 0.353.

### Short reads: fusions, splice sites, and indels

- **Affected:** alignments, `--out-vcf`, `--out-fusions`, `--out-fraser`.
- **Fusions:** Shifted duplicates of a fusion are merged into the call at the splice site. In a paralog test, 2 calls became
  1 correct call.
- **Junctions:** Reads with more errors are now aligned across splice sites. Junction F1 0.881 → 0.894.
- **Variants:** Uncertain calls near clipped ends are marked `LowGQ`. On 1 million HG002 pairs, false SNPs fell 493 → 482.
- **Trade-off:** in a simulated set of 10 million pairs, true indels fell 4,926 → 4,816 and false indels rose 1,485 → 1,616.
  v0.28.0 reverses this.

### Near-identical genes such as *SMN1* and *SMN2*

- **Affected:** `--out-fraser`, `splice-screen`.
- **Reason:** New junctions in reads that fit both copies were dropped, which hid disease-causing events. They are now kept,
  and `splice-screen` pools identical copies. Exons that differ, such as exon 7, stay separate.
- **Effect:** in simulated cohorts of 40 samples, all 6 cases were found with no false calls in controls.

## v0.25.0

### Allele-specific expression: each fragment counts once

- **Affected:** allele-specific columns of `--out-counts`.
- **Reason:** A fragment that covered two sites was counted twice, and unphased sites could cancel out. Each fragment now
  gives one vote per gene and phase set. The dispersion estimate allows for truly imbalanced genes.
- **Effect:** dispersion of balanced genes 1.23 → 1.02 (ideal: 1). With 20% of genes imbalanced, 0 of 4 → 4 of 4 events
  found, with no false calls in 16 balanced genes.

### Allele-specific expression: genotypes are required in `--vcf`

- **Affected:** allele-specific columns with a VCF that lacks genotypes.
- **Reason:** Rows without a genotype were treated as heterozygous, so homozygous sites looked monoallelic. They now guide
  the alignment only, with a warning.

### Short-read variants: genotypes and indel depth

- **Affected:** `--out-vcf`; allele-specific expression with a VCF from another genome build.
- **Two alternative alleles** at one site are written as one `1/2` record, not as `1/1`.
- **Uncertain genotypes** (`GQ < 20`) are written with `LowGQ` instead of being dropped.
- **Reference depth for indels** counts only fragments that span the indel. Indels with fewer than 8 such fragments are
  `LowGQ`.
- **False indels** from slippage in homopolymers, and false SNVs next to indels, are filtered.
- **Insertions of 13 to 15 bp** are now found: 0 of 6 → 6 of 6.
- **`RNA_EDIT`** needs three heterozygous calls of the same type within 100 bp.
- **`--vcf` sites:** those without reads are not written. SNPs whose reference base differs from the FASTA are skipped, and
  the run stops if more than half differ.
- **Effect:** homozygous indels called `1/1` with `PASS` 770 → 1,769 of 1,836; those passing with another genotype 665 → 10.
  False SNVs near homozygous indels 5 → 0. In 10 million pairs, indel precision 0.738 → 0.768.

### Readthrough, insert size, and variant names

- **Affected:** `--out-dog`, `--out-qc`, and `vcf_variant` in `--out-fraser`.
- **Change:** Readthrough windows stop at the contig end. Insert size leaves out annotated introns. Homozygous variants no
  longer contain an unreadable character.

### Short-read alignment: small exons and gene copies

- **Affected:** alignments, `--out-fraser`, `--out-counts`, `--out-vcf`, `--out-exon-counts`.
- **Skipped exons of 3 to 7 bp** are recognized instead of being forced into the full transcript. For 3 to 5 bp exons, 0 →
  990 of 990 reads were found; for 6 bp, 207 → 990.
- **Reads that fit two exon copies** get `NH 2`, also if the mates are more than 3 kb apart. The mate decides where
  possible, otherwise the nearest copy is written.
- **Reads that end just past a junction** no longer count as two placements. False `NH 2` records in 60,000 pairs fell 206 →
  4 (2×100 bp) and 270 → 2 (2×150 bp).
- **Of two equally good new introns**, the shorter one is used. In tandem gene copies with 99% identity, reads placed in the
  wrong copy with `MAPQ 60` fell 1,442 → 10.
- **`CIGAR`, `NM`, and `AS`** now agree next to junctions: 1,573 → 0 inconsistent records of 5,863.

### Short-read alignment: mates far apart

- **Affected:** alignments and everything derived from them, for pairs whose mates fit best in different places.
- **Reason:** A read that fits exactly elsewhere was moved next to its mate at the cost of up to 12 extra edits, which hid
  fusions. The limit is now 4, and moved reads get `NH >= 2` and `MAPQ <= 3`.
- **Effect:** for fusions with a similar copy of the partner exon nearby, correctly placed reads rose 1% → 59% (5%
  difference between copies), 10% → 98% (8%), and 39% → 100% (10%).
- **Trade-off:** a mate with 5 or more differences from its own gene now goes to an exact copy elsewhere, if there is one.

### Splice tables: new column `n_split_ambiguous`

- **Affected:** last column of `--out-fraser` and of the `splice-screen` table.
- **Reason:** It shows how many split reads fit two places equally well. `NA` means that the input table is older.
- **Effect:** for a gene and its copy, all split reads are marked at 99.9% to 100% identity, 2 of 216 at 99%, and none at 97%.

### Short reads longer than 192 bp: indels are kept

- **Affected:** alignments and everything derived from them.
- **Reason:** Joining the 192 bp tiles lost indels between them.
- **Effect:** lost deletions fell from 86, 231, and 671 to 0 of 2,000 reads of 512, 600, and 800 bp.

### Long reads: long genes and homozygous calls

- **Affected:** alignments, `--out-phased-vcf`, `--out-asj`.
- **Genes longer than 500 kb:** the share of exons aligned rose from 0.80 (0.5 Mb), 0.75 (1 Mb), and 0.55 (2 Mb) to 1.00.
- **Homozygous variants** are called by likelihood instead of requiring error-free reads: 2,166 → 3,139 of 4,157 sites.
  Heterozygous sites called homozygous fell 546 → 7 of 2,328.
- **Quality values:** `GQ` of `1/1` calls now allows for a silent allele and is much lower (at most 16 at 40 reads). `QUAL`
  is the evidence that a variant is present.
- **Two alternative bases** are written as two `0/1` records. `AD` counts only reads that show the allele.
- **`NH`** reports the number of tied placements. It was always 1.
- **Near-identical intronic copies:** false junctions fell 0.97% → 0.32% (HiFi) and 1.26% → 0.53% (ONT cDNA).
- **SNP F1:** HiFi 0.513 → 0.714, ONT direct RNA 0.359 → 0.541, ONT cDNA 0.450 → 0.550.

### Cohort commands: outliers no longer hide themselves

- **Affected:** p-values, ranks, and calls of `splice-screen`; `.samples.tsv`; `.aberrant.tsv`; the counted cohort size.
- **Reason:** A strong outlier or failed library influenced the model it was tested against. Unusual values are now tested
  against a model fitted without them, and the influence of deep libraries is limited.
- **Sample checks:** Samples with a unique profile are named but stay in the model. Samples with no testable junction do not
  count toward the cohort size. `outrider` refuses fewer than 25 samples.
- **Effect:** for two planted outliers, p = 1.0 → 5.7e-23 and 1.9e-23. Complete losses of a common junction found in a cohort
  of 40: 0 → 29 of 29.

## v0.24.1

- **Short-read indel depth** (`--out-vcf`): Reads with a deletion in a repeat were counted for both alleles, so homozygous
  deletions were called `0/1`. Each read now counts once.
- **Exons of 3 to 4 bp** (short-read alignments): Annotated internal exons of this size are now found. In v0.24.0 a length
  check still blocked them.
- **ONT direct RNA** (long-read phasing and indels): `U` and lowercase bases on the forward strand are now read as `T` and
  uppercase bases.

## v0.24.0

- **Short-read indels** (`--out-vcf`): Indels of 1 to 15 bp are called; before, only SNVs were. Indel F1 0 → 0.933. On HG002,
  67 of 165 indel calls matched GIAB exactly.
- **RNA-editing filter** (`--out-vcf`): Likely ADAR and APOBEC1 sites are marked `RNA_EDIT`; no rows are removed. On HG002, 52
  of 55 marked sites were false positives. SNP precision 0.432 → 0.451, with 0.228% lower recall.
- **Long-read end exons** (alignments, `--out-asj`, `--out-phased-vcf`): Poorly supported end exons are clipped. Junction F1
  for HiFi 0.458 → 0.562, ONT cDNA 0.350 → 0.372, ONT direct RNA 0.735 → 0.756.
- **Long-read indels** (`--out-phased-vcf`): Indels are taken from the alignment, and `hifi` calls them in homopolymers.
  Indel F1 for HiFi 0.500 → 0.857, ONT cDNA 0 → 0.400, ONT direct RNA 0.200 → 0.400. SNVs within 3 bp of a confident indel
  are removed if they have less support.
- **Long reads with `--vcf`** (alignments): Both alleles of known SNPs are scored when pulsar looks for a better placement.
- **Small exons** (short-read alignments): The minimum size for annotated internal exons is 3 bp instead of 8 bp. Pairs that
  span introns longer than 3,072 bp keep `NH 1` if one mate is unique.

## Adding an entry

A pull request that changes `fixtures/golden/manifest.tsv` must add an entry under the next release. Name the affected
outputs, the reason, and the measured effect, including any trade-off. See
[Declaring an output change](golden-gate-and-comparators.md#declaring-an-output-change).

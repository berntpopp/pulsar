# Compatibility

[← Documentation index](README.md)

pulsar can write three of STAR's files and STAR's `MAPQ` for unique reads, so that tools and scripts for STAR find what they
look for. **The formats are STAR's; the numbers come from pulsar's own alignments and differ from those of STAR.** Do not mix
samples from both aligners in one cohort. For the options, see the
[command-line guide](cli-guide.md#files-in-stars-formats).

pulsar does not write chimeric records, so fusion callers for STAR do not work: Arriba 2.5.1 reports 0 fusions without an
error. Use [`--out-fusions`](cli-guide.md#fusions) instead.

## What was tested

The unreleased version after v0.29.0 and STAR 2.7.11b, on the same reads with GRCh38 and GENCODE 46:

- **HG002:** 1 million pairs of 2×150 bp, unstranded
- **Geuvadis:** HG00096, HG00236 and HG00382 (ERR188040, ERR188036, ERR188115), 200,000 pairs of 2×75 bp each, unstranded
- **GM12878:** the first 1 million pairs of SRR3192657 (ENCODE), 2×101 bp, stranded (`reverse`);
  read 1 also as single-end reads

| Used by | Version | pulsar option | Result |
| --- | --- | --- | --- |
| MultiQC | 1.35 | `--out-star-log`, `--out-star-counts` | Finds all five samples and shows the alignment summary and the three gene count plots, next to STAR's own files |
| Readers of `ReadsPerGene.out.tab` | STAR 2.7.11b | `--out-star-counts` | Same columns, same 63,090 rows in the same order. Every column adds up to the number of input reads, as in STAR |
| Readers of `Log.final.out` | STAR 2.7.11b | `--out-star-log` | Same line names and number formats, without the lines listed below |
| `samtools view -q 255` | 1.21 | `--mapq-unique 255` | Keeps exactly the records with `NH:i:1`; without the option, none |

A small data set is stored with its STAR output (`fixtures/star`). On its 96 simple read pairs, the gene table is
byte-identical to that of STAR, and so is every line of the summary except the first, which names pulsar. This is checked on every change.

## How close the gene counts are

Genes with a count in either tool. The last two columns cover genes with 10 or more reads in either tool.

| Sample | Column | Same count | Correlation (log2) | Within 10% | More than 2-fold apart |
| --- | --- | ---: | ---: | ---: | ---: |
| HG002 | Unstranded | 48.4% | 0.987 | 86.6% | 47 of 8,513 |
| GM12878 | Unstranded | 74.9% | 0.992 | 97.7% | 42 of 8,601 |
| GM12878 | Read 1 sense | 87.0% | 0.985 | 95.9% | 7 of 1,128 |
| GM12878 | Read 2 sense | 74.2% | 0.992 | 97.8% | 40 of 8,788 |
| GM12878, single-end | Read 2 sense | 78.2% | 0.991 | 97.5% | 39 of 8,751 |
| HG00096 | Unstranded | 81.3% | 0.987 | 96.0% | 18 of 3,505 |
| HG00236 | Unstranded | 81.5% | 0.990 | 97.1% | 16 of 3,829 |
| HG00382 | Unstranded | 85.9% | 0.991 | 96.9% | 19 of 3,920 |

The rows at the top of the table, pulsar / STAR:

| Row | HG002 | GM12878, read 2 sense | HG00096 |
| --- | ---: | ---: | ---: |
| `N_unmapped` | 15,857 / 64,521 | 25,241 / 34,014 | 830 / 4,019 |
| `N_multimapping` | 44,695 / 39,735 | 92,979 / 82,567 | 17,685 / 14,912 |
| `N_noFeature` | 83,477 / 77,424 | 122,691 / 118,351 | 13,206 / 12,638 |
| `N_ambiguous` | 120,288 / 114,770 | 50,420 / 49,659 | 19,848 / 19,676 |

## Known differences

- **Different mapping rates:** pulsar also counts a pair as mapped if only one mate aligns, if the mates do not fit together
  (for example, on two chromosomes), or if less of the pair aligns than STAR accepts. So it had fewer unmapped pairs than
  STAR in all five samples. Of the 64,521 pairs of HG002 that STAR leaves unmapped, pulsar aligns 14,838 as proper pairs,
  18,477 with mates that do not fit together, and 15,935 with one mate. With single-end reads it had more unmapped reads
  than STAR (34,607 and 30,495). Do not compare the rates of the two tools.
- **Mates that do not fit together:** only the mate with the better alignment is counted, in both files. HG002 has 19,842
  such pairs (2%).
- **No reason for unmapped reads:** pulsar lists all of them as `other`. `too many mismatches`, `too short` and
  `too many loci` are always 0.
- **Missing lines in `Log.final.out`:** the three time stamps and the mapping speed, so that equal runs give equal files, and
  the chimeric reads, which pulsar does not count there.
- **Multi-mapped pairs:** a pair counts as unique if one of its mates has only one place. The other mate keeps its `NH` above
  1 and its low `MAPQ`, so `-q 255` keeps only one of the two records.
- **Indel rates** in the summary are higher than with STAR (HG002: insertions 0.07% and 0.01% of the bases).
- **One gene ID on both strands:** one row, as in STAR, but the stranded counts can differ.
- **Order of genes:** if `--gtf` is a pipe, genes are listed by position instead of in GTF order.
- **Long reads:** these options are for short reads only.

## Not tested

Other annotations than GENCODE 46, and pipelines such as nf-core/rnaseq. pulsar is not a
drop-in replacement for STAR.

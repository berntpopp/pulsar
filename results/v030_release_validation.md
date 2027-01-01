# v0.30.0 release validation: v0.29.0 against the new version

- **Old:** the released v0.29.0 binary. **New:** commit `d1ecea6`, all 13 pull requests (#430 to #442) merged. Later
  commits of the release change only documents and the version number.
- **Build of the new version:** the release flags `-C target-feature=+sse4.2 -C
  llvm-args=-x86-branches-within-32B-boundaries`, Rust 1.99.1. It was built on a system with glibc 2.34, not in the glibc 2.28
  container of the release workflow. v0.29.0 was released without the second flag, which alone can be worth 4-6% of CPU
  time. So the speed gain is the gain between releases, not only the gain of the code.
- **Run:** 16 threads, long-read seed `--seed 42`, GRCh38 with GENCODE v46. Timing on Intel Cascade Lake nodes, everything
  else on mixed Intel nodes. Simulation seeds are in the tables and were not used during development, except the first
  cohort (91001-91030).
- **Release binary:** the `generic` x86-64 build of the release workflow (glibc 2.28) gave the same output as this build on
  1M Illumina pairs, 500k Kinnex and 500k ONT direct RNA reads (12 pairs of runs), with the same CPU and wall time.
- **Raw logs** are not in the repository.

## Verdict

| Check | Result | Verdict |
| --- | --- | --- |
| Faster, no more memory | wall time -23% to -39%, memory 0% to -25% | PASS |
| SNV F1, 8 data sets, `DP >= 4`, 8, 15, default and `sensitive` | higher in all | PASS |
| Indel F1 | within 0.001 (default), 0 to 0.003 higher (`sensitive`) | PASS |
| Junctions, places and gene counts, simulated | better or the same | PASS |
| Planted cohort events found at FDR 0.1 | splicing 7 → 6 of 12, expression 6 → 6 of 12 | see below |
| Valid BAM and VCF, pipes | valid, one old VCF remark | PASS |

## What got worse

- **Cohort, *HYDIN*:** one planted exon skip (60% of the transcripts) in the second cohort is no longer significant: `p`
  1.1e-7 → 1.1e-4, FDR 0.006 → 1. The old value was too good: v0.29.0 had moved all 18 reads of the junction in this sample
  to the copy *HYDIN2*, so it reported a complete loss (0 of 18 reads). The new version reports 18 of 36, which fits the
  simulation. The old version also had *HYDIN* at `p < 1e-4` in 4 samples without this event, the new one in none.
- **Cohort, expression:** *PMS2* at 20% in the first cohort has an FDR of 0.077 instead of 0.039. At 0.1 both versions find
  it. The one false hit changes in the same way. Likely cause: changed counts of genes with copies.
- **True SNVs, Illumina:** -1.4% (HG001) and -0.7% (HG002) at `DP >= 4`, because read ends no longer count as evidence.
  False SNVs fall by 44% and 23%.
- **False SNVs, long reads, default preset:** +1% to +6%, with more true SNVs. Known trade-off of the new depth rules.
- **`MAPQ`, short reads:** 0.07% → 0.08% of the correct mates with one possible place have `MAPQ` below 60.

The trade-offs are described in [Intended divergences](../docs/intended-divergences.md#v0300).

## Speed and memory

Full data sets, 2 runs each, both versions at the same time on one node, one per processor socket.

| Data | Wall time | User CPU | Peak memory |
| --- | ---: | ---: | ---: |
| HG002 Illumina, 107M pairs | 1,206 → 923 s (-23.5%) | 16,116 → 13,271 s (-17.7%) | 11.6 → 11.6 GB |
| HG002 Kinnex, 5.0M reads | 390 → 237 s (-39.2%) | 4,310 → 3,287 s (-23.7%) | 12.6 → 9.4 GB |
| HG004 ONT direct RNA, 7.0M reads | 465 → 284 s (-38.9%) | 4,268 → 3,859 s (-9.6%) | 12.7 → 10.3 GB |

The ONT file is the GIAB file labelled HG002 GM24385; see [`giab_ont_labels.md`](giab_ont_labels.md).

## Variant calls against GIAB

`hap.py`, `PASS` calls without `RNA_EDIT`. True / false calls and F1, v0.29.0 → new. Both versions are scored in the same
regions: covered by v0.29.0, and for HiFi data also by minimap2.

### SNVs, default

| Data | `DP >= 4` | `DP >= 8` | `DP >= 15` |
| --- | --- | --- | --- |
| HG002 Illumina ¹ | 98,293 / 80,079, 0.483 → 97,591 / 61,390, 0.503 | 98,293 / 80,079, 0.621 → 97,587 / 61,378, 0.657 | 73,018 / 40,701, 0.742 → 72,896 / 31,219, 0.779 |
| HG001 Illumina ² | 52,119 / 81,028, 0.404 → 51,414 / 45,213, 0.464 | 52,119 / 81,028, 0.522 → 51,411 / 45,193, 0.630 | 33,685 / 32,927, 0.647 → 33,620 / 17,635, 0.757 |
| HG002 Kinnex | 104,157 / 5,711, 0.752 → 106,057 / 5,925, 0.760 | not repeated | 42,535 / 920, 0.924 → 42,879 / 959, 0.927 |
| HG005 MAS-seq ² | 53,964 / 2,589, 0.742 → 55,140 / 2,717, 0.752 | 38,069 / 1,349, 0.904 → 38,387 / 1,405, 0.907 | 23,777 / 525, 0.923 → 24,069 / 554, 0.929 |
| HG001 Iso-Seq ² | 18,287 / 875, 0.735 → 18,617 / 921, 0.743 | 14,448 / 516, 0.880 → 14,517 / 536, 0.882 | 9,718 / 205, 0.905 → 9,784 / 215, 0.907 |
| HG004 ONT direct RNA | 7,777 / 3,193, 0.544 → 7,901 / 3,236, 0.550 | not repeated | 5,176 / 2,215, 0.662 → 5,294 / 2,257, 0.670 |
| HG001 ONT direct RNA, 150k ² | 549 / 481, 0.286 → 559 / 489, 0.290 | 419 / 401, 0.383 → 429 / 409, 0.389 | 284 / 305, 0.411 → 294 / 313, 0.420 |
| HG001 ONT cDNA ² | 11,448 / 7,695, 0.380 → 11,750 / 7,749, 0.388 | 11,207 / 7,212, 0.530 → 11,510 / 7,266, 0.540 | 8,274 / 3,562, 0.618 → 8,559 / 3,617, 0.632 |

¹ New version with pull requests #430 to #439; the last three change long reads only. ² Held out: a person or library
that is not the HG002 data used for most of the development.

### SNVs, `--call-preset sensitive`

| Data | `DP >= 4` | `DP >= 8` | `DP >= 15` |
| --- | --- | --- | --- |
| HG005 MAS-seq | 60,999 / 3,884, 0.793 → 63,890 / 3,905, 0.816 | 38,090 / 1,466, 0.903 → 38,358 / 1,381, 0.907 | 23,748 / 537, 0.922 → 24,007 / 539, 0.928 |
| HG001 Iso-Seq | 20,024 / 1,270, 0.772 → 20,869 / 1,367, 0.790 | 14,442 / 533, 0.879 → 14,493 / 526, 0.881 | 9,708 / 197, 0.904 → 9,756 / 205, 0.906 |
| HG001 ONT direct RNA, 150k | 548 / 573, 0.279 → 558 / 544, 0.286 | 421 / 513, 0.366 → 431 / 484, 0.378 | 284 / 408, 0.383 → 294 / 385, 0.400 |
| HG001 ONT cDNA | 14,336 / 8,745, 0.447 → 14,545 / 8,559, 0.453 | 11,212 / 7,088, 0.532 → 11,399 / 6,956, 0.540 | 7,499 / 3,254, 0.584 → 7,680 / 3,255, 0.594 |

### Indels, `DP >= 4`

| Data | Default | `sensitive` |
| --- | --- | --- |
| HG002 Illumina ¹ | 10,722 / 28,152, 0.282 → 10,721 / 28,199, 0.282 | |
| HG001 Illumina | 4,541 / 12,027, 0.272 → 4,537 / 12,031, 0.272 | |
| HG005 MAS-seq | 4,442 / 824, 0.527 → 4,440 / 826, 0.527 | 4,562 / 3,732, 0.459 → 4,563 / 3,731, 0.459 |
| HG001 Iso-Seq | 1,352 / 1,673, 0.383 → 1,353 / 1,672, 0.384 | 1,459 / 7,644, 0.222 → 1,460 / 7,629, 0.223 |
| HG001 ONT direct RNA, 150k | 0 / 81, 0 → 0 / 81, 0 | 2 / 582, 0.004 → 2 / 580, 0.004 |
| HG001 ONT cDNA | 300 / 2,201, 0.066 → 299 / 2,205, 0.066 | 423 / 8,588, 0.054 → 424 / 8,599, 0.054 |

Indel calls from ONT reads and from Illumina RNA reads at low depth are not reliable in either version.

## Simulated reads

### Junctions and places, chr19-22

`pulsar-sim`, 1M pairs or 300,000 long reads per type and seed, 10% of the transcripts hidden from the aligner, HG002
variants. Junctions are counted per read. STAR 2.7.11b in one pass; minimap2 with the annotation.

| Data | Seed | Recall | Precision | Wrong place with `MAPQ` 60 | STAR or minimap2: recall, precision, wrong place ³ |
| --- | --- | --- | --- | --- | --- |
| Illumina | 20301 | 0.9809 → 0.9811 | 0.9863 → 0.9864 | 7,730 → 5,913 | 0.9518, 0.9884, 6,161 |
| | 20302 | 0.9858 → 0.9861 | 0.9909 → 0.9910 | 2,198 → 1,393 | 0.9557, 0.9913, 1,811 |
| HiFi | 20301 | 0.9955 → 0.9958 | 0.9968 → 0.9971 | 184 → 184 | 0.9889, 0.9957, 39 |
| | 20302 | 0.9934 → 0.9938 | 0.9943 → 0.9946 | 67 → 67 | 0.9891, 0.9956, 14 |
| ONT cDNA | 20301 | 0.9302 → 0.9335 | 0.9734 → 0.9754 | 301 → 300 | 0.8731, 0.9744, 31 |
| | 20302 | 0.9410 → 0.9438 | 0.9811 → 0.9826 | 204 → 198 | 0.8806, 0.9793, 31 |
| ONT direct RNA | 20301 | 0.9893 → 0.9895 | 0.9928 → 0.9930 | 90 → 90 | 0.9722, 0.9903, 43 |
| | 20302 | 0.9906 → 0.9909 | 0.9938 → 0.9939 | 84 → 83 | 0.9746, 0.9919, 54 |

³ `MAPQ` 255 for STAR, 60 for minimap2.

### Places and gene copies, whole genome

2M pairs of 100 bases per seed from all protein-coding genes. The truth contains every exact copy of a read.

| Mates | Seed | v0.29.0 | New | STAR |
| --- | --- | ---: | ---: | ---: |
| One possible place, correct, `MAPQ` 60 | 20301 | 3,917,212 | 3,917,312 | 3,913,456 |
| | 20302 | 3,927,982 | 3,928,271 | 3,923,177 |
| One possible place, correct, lower `MAPQ` | 20301 | 2,678 | 3,261 | 9,782 |
| | 20302 | 2,474 | 3,139 | 11,204 |
| Several equal places, but `MAPQ` 60 | 20301 | 9,858 | 341 | 1,150 |
| | 20302 | 9,273 | 480 | 1,749 |
| Wrong place, `MAPQ` 60 ⁴ | 20301 | 1,240 | 625 | 222 |
| | 20302 | 1,460 | 629 | 169 |

⁴ Without mates whose sequencing errors make the other place fit as well or better: 158 → 83 and 194 → 91 (STAR 42, 29).

### Gene counts

Correlation of `log2(count + 1)` with the truth (Pearson), and the sum of all differences as a share of the fragments.

| Data | Seed | Correlation | Differences | STAR `GeneCounts` |
| --- | --- | --- | --- | --- |
| Illumina, whole genome | 20301 | 0.9238 → 0.9241 | 6.42% → 6.39% | 0.9149, 12.37% |
| | 20302 | 0.9225 → 0.9228 | 7.41% → 7.37% | 0.9141, 14.44% |
| Illumina, chr19-22 | 20301 | 0.8732 → 0.8733 | 15.15% → 15.11% | 0.7932, 23.73% |
| | 20302 | 0.8741 → 0.8744 | 13.84% → 13.83% | 0.7919, 21.80% |
| HiFi | 20301 | 0.8967 → 0.8967 | 8.73% → 8.73% | |
| | 20302 | 0.9026 → 0.9026 | 6.84% → 6.84% | |
| ONT cDNA | 20301 | 0.8358 → 0.8359 | 16.93% → 16.89% | |
| | 20302 | 0.8489 → 0.8490 | 13.79% → 13.78% | |
| ONT direct RNA | 20301 | 0.8601 → 0.8601 | 10.71% → 10.70% | |
| | 20302 | 0.8683 → 0.8683 | 8.18% → 8.18% | |

STAR leaves out reads that fit several genes, by design.

## Cohort

30 simulated samples of 400,000 pairs, two cohorts (sample seeds 91001-91030 and 95001-95030). Planted per cohort: 6 genes at
20% expression, 6 skipped exons in 60% of the transcripts. Genes with near-identical copies are over-represented on purpose.

| Measure | Cohort | `outrider` | `splice-screen` |
| --- | --- | ---: | ---: |
| Planted events, FDR < 0.1 | 1 | 4 → 4 of 6 | 3 → 3 of 6 |
| | 2 | 2 → 2 of 6 | 4 → 3 of 6 |
| Planted events, FDR < 0.05 | 1 | 3 → 2 of 6 | 3 → 3 of 6 |
| | 2 | 1 → 1 of 6 | 4 → 3 of 6 |
| Other hits, FDR < 0.1 | 1 | 1 → 1 | 0 → 0 |
| | 2 | 0 → 0 | 0 → 0 |
| Other hits, `p < 1e-4` | 1 | 1 → 1 | 3 → 1 |
| | 2 | 2 → 2 | 2 → 1 |

Both versions rank the planted gene first in its sample, except *TIMMDC1* in `splice-screen` (rank 2, and 6 → 4).

Ten Geuvadis samples (200,000 pairs each), among them HG00096, HG00236 and HG00382, run through `align` without error in both
versions. `splice-screen` and `outrider` need at least 25 samples and say so. With the 30 simulated samples as `--panel`,
both also finish for these three; this shows only that the programs run, not that the results are useful.

## Other aligners, same input

Run time of the full data sets, one run each, one after the other on the same node with 16 threads. pulsar also called
variants in this time.

| Data | pulsar, new | Other | pulsar memory | Other memory |
| --- | ---: | ---: | ---: | ---: |
| HG002 Illumina | 775 s | STAR 1,180 s | 10.8 GB | 31.8 GB |
| HG002 Kinnex | 199 s | minimap2 1,759 s | 9.2 GB | 22.5 GB |
| HG004 ONT direct RNA | 240 s | minimap2 782 s | 10.3 GB | 21.4 GB |

SNVs, true / false calls and F1. Calls of the other tools: `bcftools mpileup` and `call` with `QUAL >= 20` and `DP >= 4`, on
alignments from earlier runs on the same reads, scored in the same regions as pulsar. That step took another 23 to 86 minutes
with 16 processes in those runs.

| Data | `DP` | pulsar, new | Other |
| --- | ---: | --- | --- |
| HG002 Illumina, STAR | >= 4 | 97,591 / 61,390, 0.503 | 105,311 / 88,137, 0.499 |
| | >= 8 | 97,587 / 61,378, 0.657 | 84,287 / 52,182, 0.614 |
| | >= 15 | 72,896 / 31,219, 0.779 | 63,004 / 29,999, 0.715 |
| HG002 Kinnex, minimap2 | >= 4 | 106,057 / 5,925, 0.760 | 141,115 / 44,275, 0.800 |
| | >= 15 | 42,879 / 959, 0.927 | 46,795 / 11,263, 0.877 |
| HG005 MAS-seq, minimap2 | >= 4 | 55,140 / 2,717, 0.752 | 73,844 / 15,155, 0.830 |
| | >= 8 | 38,387 / 1,405, 0.907 | 41,768 / 6,898, 0.893 |
| | >= 15 | 24,069 / 554, 0.929 | 26,323 / 3,519, 0.923 |
| HG001 Iso-Seq, minimap2 | >= 4 | 18,617 / 921, 0.743 | 15,649 / 1,942, 0.650 |
| | >= 8 | 14,517 / 536, 0.882 | 11,305 / 1,024, 0.748 |
| | >= 15 | 9,784 / 215, 0.907 | 8,010 / 544, 0.796 |
| HG004 ONT direct RNA, minimap2 | >= 4 | 7,901 / 3,236, 0.550 | 8,270 / 4,422, 0.546 |
| | >= 15 | 5,294 / 2,257, 0.670 | 5,421 / 3,314, 0.638 |

On HG002 and HG005 HiFi reads, minimap2 with bcftools finds more true SNVs than pulsar at every depth, with 5 to 12 times
as many false calls. Its F1 is higher at `DP >= 4` and lower from `DP >= 8`.

Junctions in the alignments of the run time table (real reads have no known truth):

| Data | Tool | Annotated | Not annotated |
| --- | --- | ---: | ---: |
| HG002 Illumina | pulsar, new | 83,912,018 | 2,072,516 |
| | STAR | 78,801,059 | 1,844,293 |
| HG002 Kinnex | pulsar, new | 12,733,444 | 587,599 |
| | minimap2 | 12,629,935 | 517,592 |
| HG004 ONT direct RNA | pulsar, new | 5,890,557 | 94,365 |
| | minimap2 | 5,846,772 | 207,435 |

minimap2 had no annotation here, pulsar and STAR did.

## Output and command line

One run per preset (200,000 pairs or 50,000 to 100,000 long reads):

- `samtools quickcheck`, GATK `ValidateSamFile`, `bcftools view` and `bcftools norm -c e`: no errors.
- GATK `ValidateVariants`: no errors for long reads. For short reads it rejects a few low-quality (`LowGQ`) records that list
  an allele missing from the genotype. v0.29.0 does the same; `bcftools` accepts them.
- Reads from a pipe and SAM to `/dev/stdout` give the same records as files. BAM and SAM differ only in the order of the tags.
- If the reader of `/dev/stdout` stops early (`| head`), pulsar ends with exit code 1 and a clear message, as before.
- `--version` and `--help` of all main commands return 0; an unknown option returns 1 and names it.

## Commands

```bash
pulsar align --preset sr --threads 16 --fasta GRCh38.fa --gtf gencode.v46.gtf --index grch38_gencode_v46.pidx \
  --pair R1.fastq.gz R2.fastq.gz -o x.bam --write-bai --out-vcf v.vcf --out-counts c.tsv --out-fraser f.tsv
pulsar align --preset hifi --seed 42 --threads 16 --fasta GRCh38.fa --gtf gencode.v46.gtf --index grch38_gencode_v46.pidx \
  --long reads.fq.gz -o x.bam --write-bai --out-phased-vcf p.vcf   # ont-drna, ont-cdna; --call-preset sensitive
pulsar splice-screen --all --gtf gencode.v46.gtf -o splice.tsv s1=s1.fraser s2=s2.fraser ...
pulsar outrider --all -o outrider.tsv s1=s1.counts s2=s2.counts ...
pulsar-sim simulate --mode sr --reads 1000000 --seed 20301 --fasta chr19-22.fa --gtf chr19-22.gtf --vcf HG002.vcf.gz \
  --aligner-gtf-hide-fraction 0.1 --no-sam --threads 16 --out-dir sim   # hifi, ont-cdna, ont-drna: 300000 reads
hap.py truth.vcf.gz calls.vcf -f depth_and_confident.bed -r GRCh38.fa -o out   # long reads: --engine vcfeval
STAR --runThreadN 16 --genomeDir star_index --readFilesIn R1.fastq.gz R2.fastq.gz --readFilesCommand zcat \
  --outSAMtype BAM SortedByCoordinate --outSAMattributes NH HI AS nM NM MD
minimap2 -t 16 -ax splice:hq -uf --secondary=no GRCh38.fa reads.fq.gz | samtools sort -@ 4 -m 1G -o mm2.bam -
  # ONT direct RNA: -ax splice -uf -k14; ONT cDNA: -ax splice; simulated reads: --junc-bed annotation.bed
```

## Not checked

- Speed of the `aarch64`, `avx2` and `avx512` builds. All four builds passed the golden gate in a trial run of
  the release workflow.
- AMD and ARM processors.
- Real cohorts of patients, and tissues with C-to-U editing.
- STAR with bcftools on HG001.

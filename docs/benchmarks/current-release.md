# Benchmark report (v0.28.0)

[← Documentation index](../README.md)

This report collects the measurements that are current as of v0.28.0. Not every benchmark is repeated for each
release, so every table names the version that was measured. Between v0.26.0 and v0.28.0, variant calling changed
only for ONT direct RNA, for short-read indels next to splice sites, and at rare sites next to `N` bases.

**Main results**

- pulsar was 4.7 to 9.3 times faster than multi-tool pipelines on three full-depth human datasets, with one caveat
  for [Illumina timing](#illumina-timing).
- On PacBio Kinnex, pulsar has higher SNP precision and lower recall than `minimap2 + bcftools`. Its F1 is higher
  from a read depth of 8, and lower when sites with a depth of 4 to 7 are included.
- On Illumina, SNP F1 is close to `STAR + bcftools` at full depth and lower on a subset of 1 million pairs.
- On ONT direct RNA, pulsar has the higher SNP F1 on HG004 and on held-out HG001. On HG004 at `DP >= 4`, the lead is
  small, and both tools are equal where both cover the site.

**Setup**

| | |
| --- | --- |
| **Hardware** | Intel Xeon Cascade Lake cluster nodes, 16 threads, unless noted |
| **Comparators** | `STAR 2.7.11b`, `HISAT2 2.2.1`, `minimap2 2.31-r1302`, `bcftools 1.21`, `whatshap`, `featureCounts 2.1.1`, `FRASER 2.6.1`, `OUTRIDER 1.28.1`, `Arriba`, `GATK ASEReadCounter` |
| **Truth, human data** | GIAB v4.2.1 for HG002, HG004 and HG001, scored with `hap.py` and `whatshap compare` |
| **Truth, simulated data** | [`pulsar-sim`](https://github.com/berntpopp/pulsar-sim), a simulator and scorer by the same author as pulsar |
| **Reference** | GRCh38 with GENCODE v46 |

## 1. Human data at full depth (GIAB HG002 and HG004)

Kinnex and Illumina reads are from HG002. The ONT direct RNA reads are from **HG004**: GIAB's file is labelled HG002
GM24385, but its genotypes match HG004 at 94.6% of informative sites and HG002 at 56.4%. Up to v0.29.0, this report
compared them with the HG002 truth, which made both pipelines look much worse. See
[GIAB ONT labels](../../results/giab_ont_labels.md).

### Speed and memory

| Dataset | Pipeline | Align + call + phase | Total | Peak RAM |
| --- | --- | --- | ---: | ---: |
| PacBio Kinnex, 5,000,000 reads | pulsar v0.28.0 | One run | **10m35s** | **11.86 GiB** |
| | `minimap2 + bcftools + whatshap` | 44m53s + 45m08s + 8m27s | 98m27s | 22.68 GiB |
| Illumina, 107,373,418 pairs | pulsar v0.28.0 (exclusive median: v0.27.0) | One run | **17m30s** | **11.01 GiB** |
| | pulsar v0.26.0 | One run | 34m53s | 12.53 GiB |
| | `STAR + bcftools` | 29m05s + 85m35s | 114m40s | 31.78 GiB |
| ONT direct RNA (HG004), 7,013,649 reads | pulsar v0.28.0 (shared node: 11m26s) | One run | **9m27s** | **11.96 GiB** |
| | `minimap2 + bcftools + whatshap` | 19m19s + 23m15s + 2m08s | 44m42s | 21.97 GiB |

All aligners used 16 threads. `bcftools mpileup | bcftools call` ran as a single process with threaded compression,
and `whatshap phase` ran on one thread. The Illumina pulsar runs also wrote gene counts and splice tables.

#### Illumina timing

The v0.27.0 time is the median of three runs with a node reserved for them. In that session, v0.26.0 took 21m13s,
so v0.27.0 is 17.5% faster (10.2% less CPU time). `STAR + bcftools` was not repeated there. It was first compared
with the 34m53s run of v0.26.0. The speedup is therefore 3.3 times in the original comparison and 6.6 times with the
newer pulsar time.

#### Later speedups

On subsets of 500,000 reads, v0.28.0 used 18.9% less CPU time than v0.27.0 on Kinnex (11.2% less wall time) and
12.0% less on ONT direct RNA (6.2% less wall time), with identical output. The full datasets were not timed again.

### SNP accuracy

Precision / recall / F1 at sites with at least the given read depth (`DP`).

| Dataset | Pipeline | `DP >= 4` | `DP >= 8` | `DP >= 15` |
| --- | --- | --- | --- | --- |
| PacBio Kinnex | pulsar v0.28.0 | 0.923 / 0.598 / 0.726 | 0.940 / 0.813 / **0.872** | 0.966 / 0.848 / **0.904** |
| | `minimap2 + bcftools` | 0.748 / 0.839 / **0.791** | 0.781 / 0.928 / 0.848 | 0.797 / 0.961 / 0.871 |
| Illumina | pulsar v0.28.0 | 0.551 / 0.430 / 0.483 | 0.551 / 0.711 / **0.621** | 0.642 / 0.878 / 0.742 |
| | `STAR + bcftools` | 0.516 / 0.475 / **0.494** | 0.592 / 0.622 / 0.607 | Not measured |
| ONT direct RNA (HG004) | pulsar v0.29.0 | 0.709 / 0.442 / **0.544** | 0.705 / 0.566 / **0.628** | 0.700 / 0.627 / **0.662** |
| | `minimap2 + bcftools` | 0.611 / 0.479 / 0.537 | 0.609 / 0.593 / 0.601 | 0.593 / 0.669 / 0.628 |

- **Recall denominators differ slightly.** Recall is measured where each aligner reaches the given depth, within the
  GIAB high-confidence regions. On 1 million Illumina pairs at `DP >= 4`, this covers about 9,618 sites for pulsar,
  9,172 for `STAR`, and 8,868 for `HISAT2`.
- **RNA editing lowers Illumina precision** for both pipelines, mostly in Alu repeats and introns.
- **Editing filter on ONT:** pulsar's 4,048 `RNA_EDIT` calls are left out of its scores; `bcftools` has no such filter.
  With them, pulsar's F1 at `DP >= 15` is 0.576. Removing likely editing sites from `bcftools` in three ways does not
  raise its F1 (0.610 to 0.624), so the missing filter does not explain pulsar's lead
  ([details](../../results/giab_ont_labels.md#how-much-of-the-lead-comes-from-the-editing-filter)).
- **Same sites for both on ONT:** where both aligners reach the depth, F1 is 0.556 for pulsar and 0.557 for `bcftools`
  at `DP >= 4`, 0.640 and 0.620 at `DP >= 8`, and 0.676 and 0.648 at `DP >= 15`.

### Indel accuracy

| Dataset | Pipeline | F1 at `DP >= 4` / `8` / `15` | False positives at `DP >= 4` |
| --- | --- | --- | ---: |
| PacBio Kinnex | pulsar v0.28.0 | 0.408 / 0.530 / 0.583 | 2,884 |
| | `minimap2 + bcftools` | 0.418 / 0.489 / 0.512 | Not reported |
| Illumina | pulsar v0.28.0 | 0.281 / 0.357 / 0.433 | 28,210 |
| | `STAR + bcftools` | 0.270 / 0.351 / not measured | Not reported |
| ONT direct RNA (HG004) | pulsar v0.29.0 | 0.025 / 0.036 / 0.024 | 312 |
| | `minimap2 + bcftools` | 0.016 / 0.021 / 0.026 | 2,120 |

On Illumina, v0.28.0 has 35 to 43 fewer indel false positives than v0.27.0 and loses no true positives.

### Phasing and mapping

| Dataset | Pipeline | Phased pairs | Switch errors | Reads mapped | Junctions annotated / canonical |
| --- | --- | ---: | ---: | ---: | --- |
| PacBio Kinnex | pulsar v0.28.0 | 24,211 | 10 (0.04%) | 99.998% | 95.6% / 98.6% |
| | `minimap2 + bcftools + whatshap` | 37,676 | 657 (1.74%) | 99.98% | 96.1% / 98.2% |
| Illumina | pulsar v0.28.0 | – | – | 96.76% | 97.6% / 99.8% |
| | `STAR + bcftools` | – | – | 93.86% | Not reported |
| ONT direct RNA (HG004) | pulsar v0.29.0 (mapping: v0.28.0) | 1,218 | 3 (0.25%) | 36.13% | 97.8% / 99.1% |
| | `minimap2 + bcftools + whatshap` | 1,010 | 5 (0.50%) | 35.40% | 96.6% / 99.5% |

GIAB has no phased truth for HG004. Its phase was derived from HG002, its son: 1,658,293 heterozygous sites where the
inherited allele is known.

### Junction table compared with STAR

The v0.27.0 `--out-sj` table was compared with the `STAR` table on the 286,620 junctions that both report for the
Illumina dataset. Motif and annotation status agree for all of them. Strand agrees for 99.94%; the 176 differences
are at non-canonical or `AT-AC` junctions. Unique counts have a Spearman correlation of 0.988. `STAR` accepts the
table through `--sjdbFileChrStartEnd`.

## 2. Subsets and a held-out sample

SNP columns are precision / recall / F1.

| Dataset | Pipeline | Wall time | Peak RAM | SNPs at `DP >= 4` |
| --- | --- | ---: | ---: | --- |
| HG002 Illumina, 1M pairs | pulsar v0.26.0 | 29 s | 8.32 GiB | 0.860 / 0.309 / 0.454 |
| | pulsar v0.26.0, `--call-preset sensitive` | 29 s | 8.32 GiB | 0.617 / 0.549 / 0.581 |
| | `STAR + bcftools` | 7m24s | 29.90 GiB | 0.808 / 0.475 / 0.598 |
| | `HISAT2 + bcftools` | 6m49s | 4.36 GiB | 0.728 / 0.690 / 0.709 |
| HG002 Kinnex, 100k reads | pulsar v0.26.0 | 25 s | 7.94 GiB | 0.954 / 0.435 / 0.597 |
| | `minimap2 + bcftools + whatshap` | 5m43s | 19.37 GiB | 0.942 / 0.802 / 0.866 |
| HG001 ONT direct RNA, 150k reads | pulsar v0.28.0 | Not reported | Not reported | 0.526 / not reported / 0.283 |
| | `minimap2 + bcftools` | 12m28s | 18.36 GiB | 0.261 / 0.176 / 0.211 |

- **HG001 was held out:** it was not used to set calling thresholds. pulsar found 545 true SNPs and
  `minimap2 + bcftools` found 487. pulsar also reported 85 false indels; `minimap2 + bcftools` reported 26, with 1 true
  indel.
- **`--call-preset sensitive`** raised recall on the Illumina subset from 0.309 to 0.549 for SNPs and from 0.189 to
  0.365 for indels.
- **Index building is not included.** It took 18m21s for `STAR` and 17m54s for `HISAT2` in this session, and 47 s for
  pulsar in a separate run.

## 3. Scale and cohort commands

### pulsar on simulated GRCh38 data

Measured with v0.26.0 unless noted. Output was identical at 3 and 16 threads wherever both were compared.

| Task | Wall time | Peak RAM |
| --- | ---: | ---: |
| Build a GRCh38 index | 47 s | 12.45 GiB |
| Align 10 million short-read pairs with `--vcf` | 2m48s | 10.67 GiB |
| The same data with v0.27.0, on a reserved node | 1m39s | 10.58 GiB |
| Align ONT cDNA (2.7 GB of FASTQ) | 7m22s | 10.26 GiB |
| `splice-screen`, 100 samples | 1m12s | 4.70 GiB |
| `splice-screen --gtf`, 100 samples | 1m22s | 5.11 GiB |
| `outrider`, 100 samples | 8 s | 1.23 GiB |

### Expression outliers compared with OUTRIDER

| Cohort (100 simulated samples) | Tool | Calls | Precision / recall / F1 | Wall time |
| --- | --- | ---: | --- | ---: |
| 37,692 genes, truth no longer available | `pulsar outrider` | 752 | – | 4.2 s |
| | `OUTRIDER 1.28.1` | 749 | – | 88.3 s |
| 15,000 genes, 1,491 planted outliers | `pulsar outrider` | 1,239 | 0.998 / 0.829 / 0.906 | 1.4 s |
| | `OUTRIDER 1.28.1` | 1,262 | 0.998 / 0.844 / 0.915 | 60.7 s |

Both tools used the same genes, the same number of latent factors, and Benjamini–Yekutieli correction. The call sets
overlap with a Jaccard index of 0.996 and 0.979. With default settings the tools differ more: v0.26.0 made 1,026
calls against 718, mostly because it used Benjamini–Hochberg correction. Benjamini–Yekutieli has been the default
since v0.27.0. See [`results/v027_outrider_bh_by.md`](../../results/v027_outrider_bh_by.md).

**One sample with many outliers.** Without `--panel`, `outrider` removes such a sample as a likely failed library. In
a cohort with 150 planted outliers in one sample, `--panel` kept it and found 141 of them with 2 false calls
(F1 0.963, 3.6 s). `OUTRIDER` found 139 with none (F1 0.962, 28.6 s). Both used 6 latent factors, the true number.
With automatic selection, pulsar chose 7 and made no calls in this sample.

### Splicing outliers compared with FRASER

This simulated cohort has 100 samples and 2,000 junctions. It contains 110 outliers at well-covered junctions, 10 of
them complete intron retention, and 10 more at junctions with low coverage (8 to 18 split reads).

| Tool | Well-covered outliers found | Low-coverage outliers found | False calls | Wall time |
| --- | ---: | ---: | ---: | ---: |
| `pulsar splice-screen` | 110 of 110 | 0 of 10 | 0 | 1.01 s |
| `pulsar splice-screen --gene-panel` | 110 of 110 | 10 of 10 | 0 | 1.90 s |
| `FRASER 2.6.1` | 110 of 110 | 0 of 10 | 0 | 218.7 s |

On the public 12-sample `FRASER` example, `FRASER 2.6.1` makes no significant calls and pulsar refuses to run, because
it requires 25 samples.

## 4. Simulated accuracy

### 4.1 Accuracy by platform

Measured with v0.27.0 on 40,000 reads or pairs per platform (seed 42).

| Platform | Mapping F1 | Junction F1 (exact) | SNP F1 | Indel F1 | Phasing switch error | Allele-specific junction F1 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Illumina | 0.998 | 0.894 | 0.816 | 0.933 | 0.0203 | 0.702 |
| ONT cDNA | 0.972 | 0.534 | 0.550 | 0.400 | 0.0249 | 0.853 |
| ONT direct RNA | 0.998 | 0.818 | 0.556 | 0.667 | 0.0025 | 0.923 |
| PacBio HiFi | 0.998 | 0.693 | 0.773 | 0.800 | 0.0103 | 0.978 |

On the same Illumina reads, `STAR` reached a mapping F1 of 0.992 and a junction F1 of 0.920.

### 4.2 Stress tests and SMN1/SMN2

Measured with v0.26.0.

| Test | Result |
| --- | --- |
| Indels, short reads | Indel F1 0.976. All 12 insertions of 6 to 15 bp and all 6 deletions of 6 to 15 bp found; 4 of 6 deletions next to a splice site; no false SNVs near homozygous indels |
| Fusion near a paralog, short reads | The one true fusion was the only call; 1 false SNV on the paralog |
| High-error short reads | Mapping F1 0.962, junction recall per read 0.915, 3 reads assigned to a pseudogene |
| Near-identical intronic exon copies, long reads | False junctions: ONT cDNA 0.53%, HiFi 0.30% |
| Annotated micro-exons, long reads | 6 of 6 found |
| SNP calling without annotation, ONT | SNP F1: cDNA 0.909, direct RNA 0.868; no switch errors |
| Splicing loss shared by two siblings | 2 of 2 found, no false calls |
| Allele-specific expression, 20% of genes imbalanced | 4 of 4 found, no false calls in 16 balanced genes |
| *SMN1*/*SMN2* cohort, 40 samples | 6 of 6 cases found with no false calls in controls, at 99.9% and at 100% sequence identity |

### 4.3 Gene counts

On 40,000 Illumina pairs, v0.27.0 assigned 99.7% of fragments to a gene. `STAR` and `STAR + featureCounts` each
assigned 96.8%. Log-scale correlation with the truth was at least 0.99999 for all three. For long reads, the correlation
was at least 0.999998, and 98.5% (ONT cDNA) to 100% (HiFi) of reads were assigned.

### 4.4 Gene fusions

Measured during v0.22 development on simulated GRCh38 cohorts, with the default minimum of 2 reads.

| Platform | Tool | Recall | Precision | Calls per sample |
| --- | --- | ---: | ---: | ---: |
| Illumina | pulsar | 0.944 | 0.140 | 9.0 |
| | `Arriba` | 1.000 | 0.106 | 14.6 |
| ONT cDNA | pulsar | 1.000 | 0.164 | 15.3 |
| ONT direct RNA | pulsar | 1.000 | 0.305 | 8.8 |
| PacBio HiFi | pulsar | 1.000 | 0.375 | 6.7 |

Most calls are false positives at this setting. `--fusion-min-reads 3` raises precision to between 0.197 (Illumina) and
0.508 (ONT direct RNA), and lowers recall to 0.861 for Illumina and 0.929 for ONT cDNA. See
[`results/v022_fusion_precision.md`](../../results/v022_fusion_precision.md).

### 4.5 Allele-specific expression

Measured during v0.23 development on 100 simulated Illumina samples, with 12 planted events of each kind.

| Tool | Precision | Recall: monoallelic | Recall: allelic imbalance | Recall: premature stop codon |
| --- | ---: | ---: | ---: | ---: |
| pulsar with `--vcf` | 0.844 | 0.917 | 0.750 | 0.583 |
| pulsar with `--ase-from-calls` | 0.800 | 0.083 | 0.500 | 0.750 |
| `GATK ASEReadCounter` | 0.573 | 0.917 | 0.917 | 0.583 |

Without a VCF, monoallelic genes are rarely found, because RNA reads from one allele show no heterozygous site. See
[`results/v0.23_ase.md`](../../results/v0.23_ase.md).

## Sources

- [`results/giab_ont_labels.md`](../../results/giab_ont_labels.md): identity and scores of the ONT direct RNA data
- [`results/v028_capability_benchmarks.md`](../../results/v028_capability_benchmarks.md): comparisons with other tools
- [`results/v027_cluster_sr_validation.md`](../../results/v027_cluster_sr_validation.md): Illumina timing and junction table
- [Changelog](../../CHANGELOG.md): v0.28.0 results for ONT direct RNA, short-read indels, and speed
- [Results summary](../../results/SUMMARY.md): v0.26.0 results on human data, scale, and stress tests

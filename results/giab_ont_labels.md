# GIAB ONT direct RNA: the sample names of two files appear swapped

- **Finding:** by genotype, in the GIAB ONT direct RNA set (Mason lab, 2023-05-26), the file labelled **HG002 GM24385 holds HG004
  reads**, and the file labelled **HG004 GM24143 holds HG002 reads**.
- **Effect:** up to v0.29.0, this project scored the GM24385 file against the HG002 truth. All those accuracy numbers are
  wrong, for pulsar and for `minimap2 + bcftools`. Alignments, calls, speed and memory are not affected.
- **Verdict:** each of the five data sets below agrees with one sample at 93% or more of the sites and with every other
  sample at 57% or less.
- **Build:** v0.29.0 (`0b16c08`), seed 42, 16 threads. **Raw output (gitignored):** `results/raw/giab_ont_labels/`.

## Which sample is it?

Base counts of `minimap2` alignments at 192,894 exonic SNVs where HG001 to HG004 differ and all four are in the GIAB
v4.2.1 high-confidence regions. `A>G` and `T>C` were left out because of RNA editing. The table gives the share of sites
with the expected genotype, at a depth of at least 10.

| File label | HG001 | HG002 | HG003 | HG004 | Reads of 4 chrY genes / *XIST* | Sample |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| ONT "HG002 GM24385" | 0.336 | 0.564 | 0.342 | **0.946** | 0 / 53 | **HG004** |
| ONT "HG002 GM26105" | 0.320 | **0.931** | 0.557 | 0.567 | 486 / 0 | HG002 |
| ONT "HG002 GM27730" | 0.332 | **0.948** | 0.549 | 0.552 | 1,142 / 0 | HG002 |
| ONT "HG004 GM24143" | 0.330 | **0.939** | 0.550 | 0.553 | 1,232 / 0 | **HG002** |
| PacBio Kinnex HG002 | 0.318 | **0.990** | 0.560 | 0.561 | 1,580 / 0 | HG002 |

- **Two independent signs agree:** the genotypes, and the sex (HG002 is male, HG004 is his mother).
- **Not a download error:** the MD5 of our file is the one in GIAB's `checksum.md5`.
- **Not known:** how this came about. This concerns only these two files, not GIAB's truth sets or other data.
- **Not a mixture:** where HG004 has no ALT allele and HG002 has one, only 0.8% of the reads show it, as for other errors.

## Corrected scores

GM24385 file (7,013,649 reads) against GIAB HG004 v4.2.1, `hap.py` (`xcmp` engine), SNVs: precision / recall / F1. Each
tool is scored where its own alignment reaches the depth, inside the high-confidence regions.

| Pipeline | `DP >= 4` | `DP >= 8` | `DP >= 15` |
| --- | --- | --- | --- |
| pulsar v0.29.0 | 0.709 / 0.442 / **0.544** | 0.705 / 0.566 / **0.628** | 0.700 / 0.627 / **0.662** |
| `minimap2 + bcftools` | 0.611 / 0.479 / 0.537 | 0.609 / 0.593 / 0.601 | 0.593 / 0.669 / 0.628 |
| pulsar v0.28.0 | 0.708 / 0.436 / 0.540 | 0.705 / 0.560 / 0.624 | 0.700 / 0.624 / 0.660 |
| pulsar v0.27.0 | 0.529 / 0.187 / 0.277 | 0.543 / 0.267 / 0.358 | 0.594 / 0.330 / 0.424 |
| Same sites: pulsar v0.29.0 | 0.713 / 0.456 / 0.556 | 0.713 / 0.580 / **0.640** | 0.715 / 0.641 / **0.676** |
| Same sites: `minimap2 + bcftools` | 0.655 / 0.485 / 0.557 | 0.645 / 0.597 / 0.620 | 0.625 / 0.673 / 0.648 |

"Same sites" are those where both alignments reach the depth. Indel F1 is low for both: 0.025 / 0.036 / 0.024 for pulsar
and 0.016 / 0.021 / 0.026 for `bcftools`, with 312 and 2,120 false indels at `DP >= 4`.

**Phasing:** 3 switch errors in 1,218 pairs for pulsar and 5 in 1,010 for `whatshap`. GIAB has no phased truth for HG004.
It was derived from HG002: at a heterozygous site of the mother, the allele on the son's maternal haplotype is the
inherited one (1,658,293 sites).

### How much of the lead comes from the editing filter

pulsar marks 4,048 likely RNA editing sites as `RNA_EDIT`, and they are left out of its scores. `bcftools` has no such
filter. F1 in each tool's own regions:

| Calls | `DP >= 4` | `DP >= 8` | `DP >= 15` |
| --- | ---: | ---: | ---: |
| pulsar | 0.544 | 0.628 | 0.662 |
| pulsar with its `RNA_EDIT` calls | 0.495 | 0.556 | 0.576 |
| pulsar without REDIportal sites | 0.539 | 0.622 | 0.656 |
| `bcftools` | 0.537 | 0.601 | 0.628 |
| `bcftools` without the sites pulsar marks `RNA_EDIT` | 0.534 | 0.597 | 0.624 |
| `bcftools` without REDIportal sites | 0.532 | 0.596 | 0.624 |
| `bcftools` without unphased heterozygous `A>G` and `T>C` | 0.522 | 0.584 | 0.610 |

- **The missing filter does not explain the lead.** Each filter costs `bcftools` more recall than it gains in
  precision, so its F1 goes down.
- **pulsar needs its filter.** Without it, pulsar is behind `bcftools` at every depth.
- **Without any `A>G` and `T>C` site**, in calls and truth, the lead is larger: 0.642 against 0.599 at `DP >= 15` (own
  script, which differs from `hap.py` by at most 0.001 in F1 on the calls above).

## Were thresholds tuned on the wrong sample?

Several limits were chosen on a pool of 3 x 25,000 reads that was one third HG004, scored against HG002. They were checked
again on correctly labelled reads: about 1 million reads each of GM26105, GM27730 and GM24143 (all HG002) for choosing, and
of GM24385 (HG004) and 150,000 of HG001 for confirming. For ONT cDNA, the first 8.8 million reads of HG001 (NA12878 consortium,
Guppy 4.2.2) were used, with odd autosomes for choosing and even ones for confirming. Their calls fit HG001 (F1 0.59 at
`DP >= 15`) and not HG002 (0.26). **No threshold was changed here.**

| Threshold | Tested | F1 change at `DP >= 4` (choose; confirm) | Change justified? |
| --- | --- | --- | --- |
| `min_hom_depth = 8`, ONT cDNA | 4 | +0.079; +0.068. HG002 and HG004 direct RNA read with this preset: +0.069, +0.079 | **Yes, lower it** |
| | 5 | +0.053; +0.045 | |
| | 10 | -0.019; -0.016 | |
| Singleton gate 38/12, reads without qualities | 15/5 to 60/20 | -0.001 to +0.004; HG004 -0.001 to +0.006, HG001 +0.001 to +0.002 | No |
| One mismatch allowed next to every SNV | on | direct RNA +0.003; HG004 +0.003, HG001 +0.001; at `DP >= 15` -0.010, -0.011, -0.009 | No |
| Indel `ALT >= 3` | 2 | cDNA: true indels 151 → 171, false 1,262 → 3,806 | No |
| | 4 | cDNA: true indels 151 → 130, false 1,262 → 708 | Open, a trade of recall for precision |
| `ONT_DRNA_BIN_ERROR_RATES` | x 0.8, x 1.25 | 0.000, +0.001; HG004 -0.001, 0.000, HG001 +0.001, -0.002 | No |

- **Homozygous depth:** on HG001 cDNA, going from 8 to 4 adds 3,521 true and 1,287 false SNVs at `DP >= 4`, and precision
  rises from 0.634 to 0.654. At `DP >= 15`, F1 falls by 0.002. Values below 4 were not tested, and the same limit also
  applies to indels (151 → 192 true, 1,262 → 1,291 false). Real ONT cDNA was available from one person only.
  `--call-preset sensitive` already uses 4.
- **Error rates:** the wrong truth did not bias them. In the GM24385 file, the rates of the four quality bins are 0.1113,
  0.0277, 0.0086 and 0.0019 with the HG004 truth and 0.1113, 0.0278, 0.0086 and 0.0020 with the HG002 truth. The values
  in the code are 0.1144, 0.0302, 0.0106 and 0.0037; HG001 has 0.0889, 0.0233, 0.0117 and 0.0051.

## The `H9A` benchmark

`smoke h9` pooled the GM24385 file with two HG002 files. It now uses the GM24143 file instead. With v0.29.0, the gate
(precision of at least 80%) fails on both pools:

| Pool, 3 x 25,000 reads | True / false SNVs | Precision | Switch errors | Verdict |
| --- | ---: | ---: | ---: | --- |
| Old, with HG004 reads | 45 / 117 | 0.278 | 0 of 12 | FAIL |
| New, HG002 only | 38 / 118 | 0.244 | 0 of 6 | FAIL |

Precision was 0.762 in v0.20 on the old pool. The drop is therefore not caused by the labels. `smoke h9` reads these files
with the default ONT cDNA settings and without base qualities, not with `--preset ont-drna`; that is the cause, and it is fixed since ([`H9A_dRNA_preset.md`](H9A_dRNA_preset.md)).

## Commands

```sh
GIAB=https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab   # truth: release/AshkenazimTrio/HG004_NA24143_mother/NISTv4.2.1/GRCh38
pulsar align --preset ont-drna --seed 42 --threads 16 --fasta GRCh38.fa --gtf gencode.v46.gtf \
  --long HG002_GM24385_directRNA_ONT_Mason_20230526.fastq.gz -o p.bam --write-bai --out-phased-vcf p.vcf
grep -v VC=RNA_EDIT p.vcf > p.germline.vcf
minimap2 -ax splice -uf -k14 GRCh38.fa HG002_GM24385_directRNA_ONT_Mason_20230526.fastq.gz | samtools sort -o m.bam -
bcftools mpileup -f GRCh38.fa -q 10 -Q 10 -Ou m.bam | bcftools call -mv -Ou | bcftools filter -i 'QUAL>=20 && DP>=4' -o m.vcf
# region: positions with `samtools depth` >= 4, 8 or 15 in the tool's own BAM, intersected with the HG004 benchmark BED
hap.py HG004_GRCh38_1_22_v4.2.1_benchmark.vcf.gz p.germline.vcf -f region.bed -r GRCh38.fa -o out
# thresholds: --set phasing.min_hom_depth=4, --set phasing.min_indel_alt=4; the others needed a test build
```

Editing sites: REDIportal v3 for GRCh38 (15,680,832 sites).

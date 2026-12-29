# Known Limits

Plain-English ledger of what PULSAR currently leaves out, restricts, or handles
imperfectly (`#384`). Every item is measured and tracked rather than hidden.

## Alignment & Indexing
- **Short reads `> 192 bp`:** Aligned in overlapping `192 bp` tiles and stitched
  (tested to `2000 bp`). A stitched mate holds at most two indels and six exon
  blocks; what lies beyond is soft-clipped, and up to about `110` aligned bases
  next to a long clip can be lost to it. `--out-cram`, `--out-vcf` and
  `--ase-from-calls` without `--vcf` do not support reads `> 192 bp`.
- **Single-sample `--vcf` indexing:** `--vcf` loads diploid alternate bases for
  one sample (`--vcf-sample`) into a sparse `(pos_0b, alt_base)` index (`~27 MB`
  for `GRCh38` + `HG002`). Multi-sample pangenome / population-AF graphs are not
  implemented. An index records the SNPs it was built with: a short-read run
  without `--vcf` refuses an index built with one, because its ALT alleles would
  match as reference; any other difference is a warning (reads over dense SNPs
  can be missed). Indexes from `v0.24.1` and earlier are not checked for this.
- **Unannotated novel micro-exons (`< 12 bp`):** Annotated middle micro-exons
  down to `3 bp` are rescued (`#393`), but *unannotated* de novo micro-exons
  shorter than the seed length remain unrescued.
- **Micro-exon skipping:** Unannotated skipping of an annotated exon needs at
  least `8` exact bases on both sides of the junction. Reads with `2` or more
  mismatches on a side shorter than `21 bp` are clipped there. Junctions of exons
  shorter than the minimum anchor (`5 bp`) are aligned but not counted, so a
  partial skip of a `3–4 bp` exon looks complete in the splice table.
- **Identical exons:** A read that fits two exon copies equally well has `NH 2`
  and `MAPQ 3` unless its mate lies within `3 kb` of only one of them (annotated
  introns not counted; a gap over more than `1024` annotated introns counts as
  longer). Of several copies within reach it is written, and counted in the
  splice table, at the one next to the mate; if the mate does not decide, at the
  first. Neither is evidence: for copies identical over their whole length the
  split counts of the two exons are not meaningful. `1–2` bases past a junction
  are no evidence for either copy; such a read keeps `NH 1`. So do `3–5` bases
  that fit two exons by chance (exons that agree in fewer than `12` of their
  first `16` bases); the exon is then a guess at `MAPQ 60`. At most five equal
  placements are compared.
- **Genes with a near-identical copy (`#408`):** `--out-fraser` retains
  `NH = 2` novel junctions alongside annotated junctions, and `splice-screen`
  pools identical paralog copies (`Site -> Site` sibling denominators),
  recovering Intron 1–5 losses and novel exon-skipping/cryptic junctions in
  `SMN1`/`SMN2` (`6/6` simulated cases at Rank 1–2, `0` control FPs in both
  `99.9 %` and `100 %` identity cohorts) while keeping diverged exons (Exon 7)
  unmerged. `n_split_ambiguous` close to `n_split` marks pooled junctions;
  because reads cannot distinguish identical copies, pooled calls identify the
  locus pair rather than which individual copy carries the event. Unsplit reads
  that fit two loci are not shown separately.
- **Pairs with many differences (`#407`):** A mate with `5` or more differences
  from its own gene is placed at an exact copy elsewhere, if there is one. The
  other way round, a fusion read moved next to its mate with extra edits
  receives `NH >= 2` (`MAPQ <= 3`), novel junctions on moved mates are
  rejected, unannotated paralog cis-junctions whose outer exon aligns strictly
  better elsewhere are pruned or downgraded, and shifted non-splice-site fusion
  shadow rows are absorbed into their canonical splice-site-anchored major
  call (`Adv-2` fusion calls `1/1`, `P = 1.0`, `R = 1.0`; false `PASS` SNVs
  `5 -> 1`).
- **High-error short reads & splice-adjacent deletions (`Adv-1`, `Adv-7`):**
  Secondary disjoint 10-mer fallback rescue and length-scaled
  `denovo_overhang_penalty` (`ed <= 4`, `<= 10 %` error rate, matched in
  `SiteProbe::max_ed`) improve high-error spliced recall (`Adv-7`
  `read_jx_recall_0bp = 0.9145`, `novel_jx_rec = 1.0`, `mapping_f1 = 0.9621`),
  though reads with dense errors across short overhangs can still clip.
  Short-read splice-adjacent deletions recover `4/6` adversarial cases (`Adv-1`,
  `indel_f1 = 0.9756`, `false_snv = 0`).
- **SNVs next to an indel:** A read that ends within a few bases of an indel can
  show mismatches instead of it. End-of-read mismatches explained by a nearby
  called indel are now subtracted (`#406`; adversarial false `PASS` SNVs near
  homozygous indels `5 -> 0`), though unexplained mismatches near low-depth or
  complex indels can still yield a false `0/1` SNV `1–4 bp` away.
- **Clipped ends:** A block of `1–4 bp` between a clip and a junction is clipped
  too. Where a `4 bp` end block with a `4–10 bp` insertion scores better than
  the longer clip, that is written instead (6 of 12000 records in one test set).
- **`--low-mem` changes some alignments:** It leaves out about half of the seeds
  more than `512 bp` from an annotated exon (everywhere without a GTF), so other
  candidates are found in repeats. In simulated genes with `99 %` identical
  tandem copies `913` of `40000` records differed from a run without it (none
  with a GTF); with other repeats `762` of `60000` without a GTF and `254` with
  one. Accuracy was about the same. Do not mix the two modes in a cohort.
- **Reference size:** At most `255` contigs, `3.355 Gbp` and `1,310,720` distinct
  exon-junction windows from the GTF; more is an error. `--primary-only` drops
  contigs named with `_`, `HLA-` or `EBV` and keeps scaffolds named like
  `KI270728.1`.
- **Read order without a GTF:** Junctions learned from earlier reads help later
  ones, so shuffling the input changes some alignments, splice counts and calls
  (`1,737` of `100,000` records in a simulation, `8` with `--two-pass`, none with
  a GTF). The thread count never changes the output.
- **Long-read reach across introns:** A read is chained in a window of about
  `500 kb` that grows along the gene. A step to the next exon can span half of
  `max_intron_len` (`250 kb` by default), or a whole annotated intron; longer
  unannotated introns end in a soft clip. Annotated-exon gap ranking and
  diverged internal exon replacement (`#410`) cut false junctions into intronic
  exon copies (adversarial HiFi `0.97 % -> 0.32 %`, ONT cDNA `1.26 % -> 0.53 %`
  with higher recall), though noisy reads can still occasionally land in a
  near-identical intronic copy.
- **Long-read chimeric/poly(A) terminal noise:** `drop_unsupported_terminal_exons`
  (`#379`) removes low-support chimeric terminal exons, but valid very short
  terminal exons (`< 15 bp`) across unannotated non-canonical splice motifs can
  be soft-clipped.

## Variant Calling & Phasing
- **Short-read indels (`#380`, `#411`):** `--out-vcf` finds deletions and
  insertions of `1–15 bp` (adversarial `13–15 bp` insertions `6/6` called).
  Longer indels (`> 15 bp`), complex MNVs and structural variants are not
  emitted.
- **`FILTER=LowGQ` in `--out-vcf`:** The row has a `GQ` below `20`. At a site
  outside `--vcf` an ALT is certain there, but not the genotype. An indel with fewer
  than `8` fragments that can tell it from REF is always `LowGQ`. Keep only `PASS`
  rows for a confident call set.
- **Heterozygous indels written as `1/1`:** Reads that end near an indel cannot tell
  it from REF. If they are most reads of the REF haplotype, a het can be `1/1`
  `PASS`: `3` of `14856` simulated het indels, `2` of them opposite an insertion of
  `40 bp`.
- **Indels in SNV clusters:** Between SNVs a few bases apart the aligner can place
  gaps instead of mismatches. Such an indel is written only if its share of all
  reads rules out `0/0`. In simulated clusters `12` of `1160` real het indels with
  `3–6` ALT reads were lost, and `153` false indels were `PASS`. SNVs listed in
  `--vcf` avoid both.
- **Contaminated sites:** The genotype model expects few errors. If a third base
  has about `1/8` or more of the reads, a homozygous SNV can become `1/2`,
  mostly `LowGQ`. In simulations with `10 %` such reads at `15–40x`, `8 %` of the
  homozygous SNVs were a `PASS` `1/2`. Homopolymers where `10 %` of the reads
  slip gave a false `PASS` indel at up to `3 %` of the tracts, none at `5 %`.
- **Fuzzy gap placement:** A read whose sequencing error moves the gap inside a
  repeat counts against the indel. Below `20x` this can lower a homozygous
  indel to `LowGQ`.
- **ONT homopolymer indels & real ONT dRNA indel FPs (`#381`):**
  `--preset hifi` calls homopolymer indels (`allow_homopolymer_indels = true`),
  whereas `--preset ont-cdna` and `--preset ont-drna` suppress homopolymer
  indels to avoid systematic nanopore basecaller false positives. Even with
  `MIN_FLANK_M = 10` (`<= 1` mismatch/flank), real ONT direct-RNA reads still
  carry uncalibrated non-homopolymer indel false positives (`GIAB HG002` dRNA
  100k: `3` TP / `580` FP, down from `659` in `v0.25.0`; held-out
  `HG001/NA12878` dRNA 150k: `2` TP / `3,389` FP, down from `3,979`). Filter
  ONT dRNA `--out-phased-vcf` calls to SNVs when high indel precision is
  required.
- **Inline RNA-seq SNP recall vs two-stage aligner + `bcftools` pipelines:**
  PULSAR's single-pass inline callers optimize for high precision and low
  wall/RAM rather than maximum sensitivity on low-depth or noisy exons. On real
  `GIAB HG002` benchmarks (`slurm-hpc` 16T): Illumina PE 1M achieves `86.0 %` SNP
  precision at `30.9 %` recall (`STAR + bcftools`: `80.8 %` prec / `47.5 %`
  rec; `HISAT2 + bcftools`: `72.8 %` prec / `69.0 %` rec); PacBio Kinnex 100k
  achieves `97.9 %` precision at `14.9 %` recall (`minimap2 + bcftools`:
  `94.2 %` prec / `80.2 %` rec); ONT dRNA 100k achieves `61.6 %` precision at
  `9.2 %` recall (`minimap2 + bcftools`: `54.5 %` prec / `32.7 %` rec; held-out
  `HG001` dRNA `66.7 %` vs `26.1 %` prec). When maximum variant recall is
  required, run an external variant caller (`bcftools`, `DeepVariant`, `Clair3`)
  on PULSAR's coordinate-sorted `.bam` + `.bai` output.
- **RNA editing vs somatic SNVs (`#382`):** `FILTER=RNA_EDIT` targets clustered
  ADAR (`A>G`/`T>C`) and skewed canonical `WCA`/`UAG` APOBEC1 sites. Isolated
  single-site ADAR edits without neighboring edits remain `FILTER=PASS`.
- **Overlapping variants in `--out-vcf`:** Two ALTs at one position give one
  multi-allelic record. An SNV opposite a deletion, or overlapping indels that
  start at different positions, are genotyped separately, without a `*` allele.
- **Long-read homozygous calls:** `1/1` needs at least `8` informative reads, a
  likelihood that favours read errors over allele-specific expression, and no
  second haplotype. That needs `3` or more reads that share another sequence, a
  clear length difference, a gap without splice motif, or a clip over the site,
  and not fewer than a skewed heterozygote would have; scattered read errors do
  not count. Of `180` simulated homozygous SNVs and short indels per set, `153`
  were called at `100` reads with `5 %` read error, `127` at `30` reads, and `102`
  at `20` reads with `10 %`. At `20-50` ONT reads with `8-10 %` error, about `1 %`
  of the homozygous sites were written `0/1`. Homozygous transitions that could be
  RNA editing are withheld below `18` reads, and at any depth inside an editing
  motif.
- **Long-read SNVs beside a homopolymer (`#412`):** On `--preset hifi`,
  high-confidence `0/1` and `1/1` SNVs adjacent to `>= 4 bp` reference
  homopolymers are now rescued (`matched_40k` `hp_flank_snp_f1`
  `0.2500 -> 0.4444`; real `GIAB HG002` Kinnex `+51` SNP TPs, `+0` FPs). On ONT
  presets (`ont-cdna`, `ont-drna`), sites directly beside `>= 4 bp`
  homopolymers remain hard-blocked (including `self_run` shifted-homopolymer
  MNVs) to preserve real-data ONT SNP precision (`HG001` dRNA `0.6667`,
  `HG002` dRNA `0.6159`).
- **ONT SNVs that make or extend a homopolymer:** Reads often lose a base of
  such a run. That is taken for read errors up to `5 %` of the reads per base of
  the run. Phase-aware LD confirmation (`#412`) now rescues ONT het SNVs
  opposite a homopolymer deletion when linked on the same reads to a phased
  anchor variant; isolated unlinked sites without a phased anchor remain
  subject to the `5 %` per-base slip allowance (and can stay uncalled or `1/1`
  at low `GQ`). HiFi is not affected.
- **Long-read heterozygotes written `1/1`:** This happens when RNA does not show
  the other allele: it is silent, its exon is skipped, its transcript uses another
  splice site or ends before the site; when it has less than about `15 %` of the
  reads or only one or two of them; when its clip has under `6` bases, resembles
  the ALT sequence or looks like a poly(A) tail; and with ONT when two short
  deletions of similar length lie opposite each other at a `75:25` expression
  ratio (`10` of `36` at `40` reads, `5` of `72` at `100-120`). All these calls had a
  `GQ` of at most `16` in the simulations.
- **Long-read `1/1` has a low `GQ`:** from RNA alone a heterozygote with one
  silent allele looks homozygous. `GQ` is measured against that alternative and
  grows with the logarithm of depth: at most `16` at `40` reads, `20` at `100`,
  `23` at `200`, `32` at `1500`. If several reads share a sequence one inserted or
  deleted base away from ALT, as in homopolymers, it is at most `10`: that can be
  a frequent read error or an allele. An intron over the site that shares an end
  with annotated or observed splicing also lowers it, down to `1`. Do not filter
  `1/1` by the `GQ` used for heterozygotes; `QUAL` tells if there is a variant.
- **Long-read homozygous SNV beside a heterozygous indel:** Where the haplotype
  with the indel can be written without the SNV, the site is `0/1`.
- **Long-read sites with two ALT bases:** They are written as two `0/1` records,
  not as `1/2`. `AD` holds only reads that show REF or that ALT, so it can add up
  to less than `DP`. With noisy reads the site can stay uncalled.
- **RNA-seq variant calling coverage floor:** Germline variants in unexpressed
  or very low-coverage exons (`DP < 8`) cannot be called from RNA-seq alone.

## Gene ASE (`--out-counts` with `--vcf` or `--ase-from-calls`)
- **Hierarchical mixture dispersion (`#413`):** `AseDispersionModel` now
  separates imbalanced genes from balanced ones and integrates over a discrete
  prior on per-gene `rho`, restoring power when many genes are imbalanced
  (adversarial `20 %` imbalance: `4/4` detected with `0/16` null FPs) and
  tightening FDR under per-gene `rho` heterogeneity. Extreme gene-specific
  technical dispersion without replicates should still be confirmed with
  replicates or DNA.
- **Few covered genes (small panels, shallow samples):** With fewer than `5`
  genes at depth `5` or more, `rho` cannot be estimated and `0.005` is assumed,
  with a warning. Calls can then be too many if the library varies more.

## Cohort Splicing (`splice-screen`) & Expression (`outrider`)
- **Minimum cohort size (`N >= 25`):** `splice-screen` and `outrider` refuse
  smaller cohorts (reported + panel). With `25 <= N < 100`, `splice-screen`
  writes per-sample top-`k` ranks, not FDR calls. Samples without data do not
  count. In simulated cohorts of `25–50`, p-values up to `1e-4` occurred `0.3–2.3`
  times as often as expected.
- **`outrider --latent-q` far below the cohort's number of factors:** normal
  samples then have outliers in many genes and are removed as `MANY_OUTLIERS`
  (named on stderr and in `.aberrant.tsv`). The automatic choice avoids this.
- **No cross-batch covariate adjustment:** `--panel` samples must match tissue
  and library protocol.
- **Expression DE hypervariable genes (`#368`):** Block-overlap counting handles
  multi-gene ambiguity cleanly, but extreme dispersion genes in small cohorts
  can still inflate false discoveries if biological replicates are sparse.

- **Private junctions (`splice-screen --null bb-ae`):** A junction used by one
  sample only is tested against a model fitted without that cell. In simulated
  cohorts of `25–100` samples with about `100` reads, most private junctions with
  a usage of `0.3` were called and nearly all from `0.5`; at `0.2` most with
  `100` samples and few with `25–50`, at `0.1` none.
- **Calibration of `splice-screen --null bb-ae`:** The tested `p` is the larger
  one of a beta-binomial and a logit-normal background, because the cohort cannot
  show which one is right. In simulated cohorts of `100` without outliers,
  `p <= 1e-4` occurred `0.2–1.7` times as often as expected, whichever of the two
  the variation followed, and `0.00–0.04` false calls were made per sample; with
  `25–50` samples (ranks only) it was up to `3.8` times. Which one real junctions
  follow is not known.
- **Partial losses:** What can be called depends on how much a junction varies
  between samples. `100` simulated samples, one carrier, `100` or `400` reads,
  variation given as SD on the logit scale (called of tested):

  | loss of the share | SD 0.15 | SD 0.25 | SD 0.4 |
  |---|---|---|---|
  | `30 %` | `77` of `120` | `39` of `120` | `16` of `120` |
  | `50 %` | `109` of `120` | `83` of `120` | `49` of `120` |
  | `90 %` | `120` of `120` | `119` of `120` | `120` of `120` |

  Further carriers make an event harder to call: `262` of `285` losses of `90 %`
  shared by three samples, but `156` of `284` losses of `60 %` and `125` of `287`
  gains. Depth capping (`1.5 * median_pos_n`), delocalized latent factors
  (`n >= 16`), and `held_out` leverage capping (`#409`) now recover `6–10x`
  deeper complete losses and 2-sibling losses (adversarial `7x` loss `True`,
  2-sibling losses `2/2` with `0` null FPs), though events shared by three or
  more carriers remain harder to call.
- **Samples that stand apart:** `splice-screen --null bb-ae` and `outrider` name a
  sample, or two or three together, whose profile no other sample shares
  (`STANDS_APART`). They stay in the model, which can adapt to them, so their
  calls can be missing. A good library with far fewer reads than the others (about
  a sixth) can be named too. Not found: four or more samples that failed the same
  way (they look like a batch), mild failures (about 10 % of the junctions or
  genes changed), and most failures in tables with fewer than about `200` testable
  genes or junctions.
- **Several libraries per person:** If at least half of the samples have a
  replicate or a second library of the same person, every sample can stand apart.
  More than a quarter of the cohort is never marked; one line on stderr reports it
  instead, and failed libraries are then not named. In a narrow range of
  similarity, single samples without a replicate were marked in cohorts made mostly
  of triplets. Use one library per person where possible.
- **Gene-level `splice-screen --gtf` aggregation (`ID-11`):**
  `splicing_gene` is now wired into `pulsar splice-screen --gtf <genes.gtf>`,
  emitting `<out>.genes.tsv` (`padjustGene`) alongside the junction table.
  Cohorts with `N < 25` (including the 12-sample Bioconductor `FRASER` fixture)
  remain rejected unless supplemented with `--panel`.

## Containers & Platforms
- **`.cram` / `.pcrm` format:** PULSAR's `--out-cram` writes its own
  reference-compressed columnar `PCRM` container (round-tripped by `pulsar-io`),
  not HTSlib CRAM v3.1. Use `.bam` for universal downstream tool compatibility
  (`samtools`, `IGV`, `GATK`). Since format 2.0 the header and every slice have
  a CRC-32; files of format 1.0 (`v0.24.1` and earlier) are read without that
  check, and older versions cannot read format 2.0.
- **Native `.bai` index compatibility (`ID-12A`):** `--write-bai` writes valid
  BAI-spec indexes for both short-read and `--long` coordinate-sorted BAMs with
  100% functional parity against `samtools index -b` (`samtools quickcheck`,
  `idxstats`, `flagstat`, and `50/50` random `samtools view -X` regions on 10M
  SR PE and 497k HiFi reads). Byte layouts differ from `htslib` (slightly more
  bins / larger file size, e.g., `4.43 MB` vs `2.35 MB` on 10M PE).
- **Linux-first runtime tuning:** `mmap` and `MADV_HUGEPAGE` optimizations
  target Linux x86_64 and aarch64.

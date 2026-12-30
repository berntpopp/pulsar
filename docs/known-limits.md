# Known Limits

[← Documentation index](README.md)

## Summary (TL;DR)

1. **Inline SNP recall trades sensitivity for speed and precision:** Default inline calling leaves low-depth germline variants uncalled compared with dedicated two-stage callers. Use `--call-preset sensitive` or run an external caller (`bcftools`, `DeepVariant`, `Clair3`) on PULSAR's coordinate-sorted `.bam` + `.bai` when maximum sensitivity is needed.
2. **ONT direct-RNA indels and SNP trade-off:** Indel false positives fell `98.5%` in `v0.26.0` (`314` on full `7.01M` `HG002` dRNA, down from `20,839`), but residual direct-RNA indels remain noisy; filter ONT dRNA VCFs to SNVs for high-precision analysis, and note the dRNA SNP precision/recall trade-off (`0.404` precision on held-out `HG001` at `DP >= 4`, `0.503` at `DP >= 15`, vs `0.261` for `minimap2 + bcftools`).
3. **Short reads `> 192 bp`:** `--out-vcf`, `--out-cram`, and `--ase-from-calls` without `--vcf` reject reads longer than `192 bp` (omit them for `2×250` runs).
4. **Cohort size (`N >= 25`):** `splice-screen` and `outrider` reject cohorts smaller than `25` samples by default (`--min-samples` overrides this floor with a warning, where p-values are uncalibrated).
5. **`.pcrm` is not standard CRAM 3.x:** `--out-cram` writes PULSAR's own reference-compressed columnar container; standard HTSlib CRAM 3.0/3.1 encoding is not implemented (out of scope — use `.bam` + `--write-bai` for `samtools`, `IGV`, or `GATK`).
6. **Deferred format/interop outputs (`v0.28+`):** Per-site GATK `ASEReadCounter`-compatible `--out-ase`, long-read `--out-sj` (`SJ.out.tab`, currently short-read only), and coordinate-anchored paralog group IDs (`--emit-paralog-group`) are deferred.

---

## Alignment & Indexing

- **Short reads `> 192 bp`:** Aligned in overlapping `192 bp` tiles and stitched
  (tested to `2000 bp`). A stitched mate holds at most two indels and six exon
  blocks; what lies beyond is soft-clipped, and up to about `110` aligned bases
  next to a long clip can be lost to it. `--out-cram`, `--out-vcf`, and
  `--ase-from-calls` without `--vcf` do not support reads `> 192 bp`.
- **Single-sample `--vcf` indexing:** `--vcf` loads diploid alternate bases for
  one sample (`--vcf-sample`) into a sparse `(pos_0b, alt_base)` index (`~27 MB`
  for `GRCh38` + `HG002`). Multi-sample pangenome or population-AF graphs are not
  implemented. An index records the SNPs it was built with: a short-read run
  without `--vcf` refuses an index built with one, because its ALT alleles would
  match as reference; any other difference prints a warning (reads over dense
  SNPs can be missed). Indexes from `v0.24.1` and earlier are not checked for
  this.
- **Unannotated novel micro-exons (`< 12 bp`):** Annotated middle micro-exons
  down to `3 bp` are rescued, but *unannotated* de novo micro-exons shorter than
  the seed length remain unrescued.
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
- **Genes with a near-identical copy (`SMN1`/`SMN2`) & deferred paralog groups:** `--out-fraser` retains
  `NH = 2` novel junctions alongside annotated junctions, and `splice-screen`
  pools identical paralog copies for sibling Intron-Jaccard denominators while
  keeping diverged exons (such as Exon 7) unmerged. `n_split_ambiguous` close to
  `n_split` marks pooled junctions; because short reads cannot distinguish
  identical copies, pooled calls identify the locus pair rather than which
  individual copy carries the event. Unsplit reads that fit two loci are not
  shown separately. Stable coordinate-anchored paralog group IDs
  (`--emit-paralog-group` / input `paralog_group` column) are deferred until
  `align` emits coordinate-anchored group identifiers (current `PG_xxxx` labels
  are cohort-relative ordinals).
- **Long-read `--out-sj` deferred:** `--out-sj` (STAR 9-column `SJ.out.tab`) is
  currently short-read (`--preset sr`) only; long-read `--out-sj` is deferred.
- **Pairs with many differences:** A mate with `5` or more differences from its
  own gene is placed at an exact copy elsewhere, if there is one. Conversely, a
  fusion read moved next to its mate with extra edits receives `NH >= 2`
  (`MAPQ <= 3`), novel junctions on moved mates are rejected, unannotated paralog
  cis-junctions whose outer exon aligns strictly better elsewhere are pruned or
  downgraded, and shifted non-splice-site fusion shadows are collapsed into their
  canonical splice-site-anchored call.
- **High-error short reads & splice-adjacent deletions:** Short reads with dense
  errors across short splice overhangs can still soft-clip (`91.45%` exact
  0-bp spliced read recall on high-error simulated reads, `100%` novel junction
  recall, `0.9621` mapping F1). Deletions directly adjacent to a splice site
  remain harder than internal deletions (`4` of `6` adversarial splice-adjacent
  deletions recovered; `indel_f1 = 0.9756`, `0` false SNVs).
- **SNVs next to an indel:** A read ending within a few bases of an indel can
  show mismatches instead of the gap. End-of-read mismatches explained by a
  nearby called indel are subtracted, though unexplained mismatches near
  low-depth or complex indels can still produce a false `0/1` SNV `1–4 bp` away.
- **Clipped ends:** A block of `1–4 bp` between a clip and a junction is clipped
  too. Where a `4 bp` end block with a `4–10 bp` insertion scores better than the
  longer clip, that alignment is written instead (`6` of `12,000` records in one
  test set).
- **`--low-mem` changes some alignments:** It leaves out about half of the seeds
  more than `512 bp` from an annotated exon (everywhere without a GTF), so other
  candidates are found in repeats. In simulated genes with `99 %` identical
  tandem copies `913` of `40,000` records differed from a run without it (none
  with a GTF); with other repeats `762` of `60,000` without a GTF and `254` with
  one. Overall accuracy is similar, but do not mix `--low-mem` and standard
  indexes in one cohort.
- **Reference size:** At most `255` contigs, `3.355 Gbp`, and `1,310,720`
  distinct exon-junction windows from the GTF; more is an error. `--primary-only`
  drops contigs named with `_`, `HLA-`, or `EBV` and keeps scaffolds named like
  `KI270728.1`.
- **Read order without a GTF:** Junctions learned from earlier reads help later
  ones, so shuffling the input changes some alignments, splice counts, and calls
  (`1,737` of `100,000` records in a simulation, `8` with `--two-pass`, none with
  a GTF). The thread count never changes the output.
- **Long-read reach across introns:** A read is chained in a window of about
  `500 kb` that grows along the gene. A step to the next exon can span half of
  `max_intron_len` (`250 kb` by default), or a whole annotated intron; longer
  unannotated introns end in a soft clip. Noisy reads can still occasionally land
  in a near-identical intronic exon copy (adversarial false-junction rate `0.30%`
  on HiFi, `0.53%` on ONT cDNA).
- **Long-read chimeric/poly(A) terminal noise:** Low-support chimeric terminal
  exons are pruned to soft clips, so valid very short terminal exons (`< 15 bp`)
  across unannotated non-canonical splice motifs can also be soft-clipped.

---

## Variant Calling & Phasing

- **Short-read indels:** `--out-vcf` calls deletions and insertions of `1–15 bp`
  only. Longer indels (`> 15 bp`), complex MNVs, and structural variants are not
  emitted.
- **`FILTER=LowGQ` in `--out-vcf`:** The row has `GQ < 20`. At a site outside
  `--vcf` an ALT is supported, but the genotype is uncertain. An indel with fewer
  than `8` fragments distinguishing it from REF is always `LowGQ`. Keep only
  `PASS` rows for a confident call set.
- **Heterozygous indels written as `1/1`:** Reads that end near an indel cannot
  distinguish it from REF. If those are most reads of the REF haplotype, a
  heterozygote can be called `1/1` `PASS` (`3` of `14,856` simulated het indels,
  `2` of them opposite a `40 bp` insertion).
- **Indels in SNV clusters:** Between SNVs a few bases apart the aligner can
  place gaps instead of mismatches. Such an indel is written only if its share of
  all reads rules out `0/0`. In simulated clusters `12` of `1,160` real het
  indels with `3–6` ALT reads were lost and `153` false indels were `PASS`. SNVs
  listed in `--vcf` avoid both.
- **Contaminated sites:** The genotype model expects low error rates. If a third
  base carries roughly `1/8` or more of the reads, a homozygous SNV can become
  `1/2`, mostly `LowGQ`. In simulations with `10 %` such reads at `15–40×`, `8 %`
  of homozygous SNVs became `PASS` `1/2`. Homopolymers where `10 %` of reads slip
  gave a false `PASS` indel at up to `3 %` of tracts (`0 %` at `5 %`).
- **Fuzzy gap placement:** A read whose sequencing error moves a gap inside a
  repeat counts against the indel. Below `20×` this can lower a homozygous indel
  to `LowGQ`.
- **ONT homopolymer indels & residual ONT dRNA indel FPs:** `--preset hifi` calls
  homopolymer indels (`allow_homopolymer_indels = true`), whereas
  `--preset ont-cdna` and `--preset ont-drna` suppress them to avoid systematic
  nanopore basecaller false positives. In `v0.26.0`, real ONT direct-RNA indel
  false positives dropped by `98.5%` on full-depth `GIAB HG002` (`7.01M` reads:
  `20,839 -> 314` at `DP >= 4`, `6,356 -> 61` at `DP >= 15`) and by `97.5%` on
  held-out `HG001/NA12878` (`150k` reads: `3,389 -> 86`, `6` at `DP >= 15`). Even
  so, residual direct-RNA indels remain noisy (`0.026` INDEL F1 at `DP >= 8`);
  filter ONT dRNA `--out-phased-vcf` calls to SNVs when high indel precision is
  required.
- **Inline RNA-seq SNP recall/precision trade-off vs two-stage pipelines:**
  PULSAR's default inline callers prioritize speed, low RAM, and precision over
  low-depth sensitivity. On full-depth `GIAB HG002` (`16` threads):
  - **PacBio Kinnex (`5.00M` reads):** `DP >= 15` SNP F1 `0.904` (`96.6%` prec /
    `84.8%` rec, vs `minimap2 + bcftools` `79.7%` / `96.1%` / `0.871` F1); at
    `DP >= 4`, recall is `59.8%` vs `83.9%` (`92.3%` vs `74.8%` precision).
  - **Illumina PE (`107.4M` pairs):** `DP >= 8` SNP F1 `0.621` (`55.1%` prec /
    `71.1%` rec, vs `STAR + bcftools` `59.2%` / `62.2%` / `0.607` F1); at
    `DP >= 4`, recall is `43.0%` vs `47.5%` (`55.1%` vs `51.6%` prec), and both
    callers see reduced precision from biological Alu/intronic RNA editing at
    deep coverage. On `HG002` PE `1M`, `--call-preset sensitive` lifts `DP >= 4`
    SNP recall from `30.9%` to `54.9%` (`+77.9%` TPs, F1 `0.454 -> 0.581`).
  - **ONT direct RNA:** On full `7.01M` `HG002` dRNA, `DP >= 15` SNP precision /
    recall is `25.1%` / `28.7%` (`0.268` F1 vs `minimap2 + bcftools` `38.2%` /
    `43.0%` / `0.404` F1); on strictly held-out `HG001/NA12878` `150k` dRNA,
    precision is `40.4%` at `DP >= 4` and `50.3%` at `DP >= 15` (above
    `minimap2 + bcftools` at `26.1%`, but below `v0.25.0`'s `66.7%` because
    `v0.26.0` trades some dRNA SNP precision for higher TP recall and `-97.5%`
    fewer indel FPs).
  - When maximum variant recall is required, run `--call-preset sensitive` or an
    external caller (`bcftools`, `DeepVariant`, `Clair3`) on PULSAR's
    coordinate-sorted `.bam` + `.bai` output.
- **RNA editing vs somatic SNVs:** `FILTER=RNA_EDIT` targets clustered ADAR
  (`A>G`/`T>C`) sites and skewed canonical ADAR (`UAG`) and APOBEC1 (`WCA`)
  sites. Isolated single-site ADAR edits outside those motifs remain
  `FILTER=PASS`.
- **Overlapping variants in `--out-vcf`:** Two ALTs at one position give one
  multi-allelic record. An SNV opposite a deletion, or overlapping indels that
  start at different positions, are genotyped separately, without a `*` allele.
- **Long-read homozygous calls:** `1/1` needs at least `8` informative reads, a
  likelihood favouring read errors over allele-specific expression, and no second
  haplotype (`3` or more reads sharing another sequence, a clear length
  difference, a gap without splice motif, or a clip over the site). Of `180`
  simulated homozygous SNVs and short indels per set, `153` were called at `100`
  reads with `5 %` error, `127` at `30` reads, and `102` at `20` reads with
  `10 %` error. At `20–50` ONT reads with `8–10 %` error, about `1 %` of
  homozygous sites were written `0/1`. Homozygous transitions that could be RNA
  editing are withheld below `18` reads, and at any depth inside an editing
  motif.
- **Long-read SNVs beside a homopolymer:** On `--preset hifi`, high-confidence
  `0/1` and `1/1` SNVs adjacent to `>= 4 bp` reference homopolymers are rescued.
  On ONT presets (`ont-cdna`, `ont-drna`), sites directly beside `>= 4 bp`
  homopolymers remain hard-blocked (including shifted-homopolymer MNVs) to
  protect ONT SNP precision.
- **ONT SNVs that make or extend a homopolymer:** Reads often lose a base of such
  a run, which is treated as read error up to `5 %` of reads per base of the run.
  Phase-aware LD confirmation rescues ONT het SNVs opposite a homopolymer
  deletion when linked on the same reads to a phased anchor variant; isolated
  unlinked sites can stay uncalled or `1/1` at low `GQ`. HiFi is not affected.
- **Long-read heterozygotes written `1/1`:** Occurs when RNA does not show the
  other allele (silent allele, exon skipping, alternative splice site, transcript
  end before the site, `< 15 %` share or only 1–2 reads, short `< 6 bp` clip or
  poly(A)-like clip), and with ONT when two short deletions of similar length lie
  opposite each other at a `75:25` ratio (`10` of `36` at `40` reads, `5` of `72`
  at `100–120`). All such calls had `GQ <= 16` in simulations.
- **Long-read `1/1` has a low `GQ`:** From RNA alone, a heterozygote with one
  silent allele looks homozygous. `GQ` is measured against that alternative and
  grows logarithmically with depth: at most `16` at `40` reads, `20` at `100`,
  `23` at `200`, `32` at `1500`. If several reads share a sequence one inserted
  or deleted base away from ALT (as in homopolymers), `GQ` is capped at `10`; an
  intron over the site sharing an annotated or observed end lowers it down to
  `1`. Do not filter `1/1` calls by the `GQ` threshold used for heterozygotes;
  use `QUAL` for variant presence.
- **Long-read homozygous SNV beside a heterozygous indel:** Where the haplotype
  with the indel can be written without the SNV, the site is called `0/1`.
- **Long-read sites with two ALT bases:** Written as two `0/1` records rather
  than `1/2`. `AD` counts only reads supporting REF or that ALT, so `AD` can sum
  to less than `DP`. With noisy reads the site can stay uncalled.
- **RNA-seq variant calling coverage floor:** Germline variants in unexpressed or
  very low-coverage exons (`DP < 8`) cannot be called reliably from RNA-seq
  alone.

---

## Gene ASE (`--out-counts` with `--vcf` or `--ase-from-calls`)

- **Extreme gene-specific dispersion:** `AseDispersionModel` uses a hierarchical
  mixture across balanced and imbalanced genes so pervasive true imbalance does
  not inflate the null dispersion, but extreme gene-specific technical dispersion
  without replicates should still be confirmed with replicates or DNA.
- **Few covered genes (small panels, shallow samples):** With fewer than `5`
  genes at depth `5` or more, `rho` cannot be estimated and `0.005` is assumed
  with a warning, which can inflate calls if the library is more dispersed.
- **Per-site `--out-ase` deferred:** PULSAR emits gene-level ASE in
  `--out-counts` (SR) and allele-specific junction usage in `--out-asj` (LR). A
  GATK `ASEReadCounter`-compatible per-site `--out-ase` table is deferred
  because 5 of the 13 `ASEReadCounter` columns (`lowMAPQDepth`, `lowBaseQDepth`,
  `otherBases`, `improperPairs`, and VCF `ID`) require dedicated 5-bucket depth
  tracking not yet collected by `SiteCounts`.

---

## Cohort Splicing (`splice-screen`) & Expression (`outrider`)

- **Minimum cohort size (`N >= 25`):** Cohorts smaller than `25` samples
  (reported plus `--panel`, excluding empty samples) are rejected by default,
  including small public fixtures such as the 12-sample Bioconductor `FRASER`
  example. `--min-samples` overrides this floor with a warning, where p-values
  are not calibrated. With `25 <= N < 100`, `splice-screen` writes per-sample
  top-`k` ranks rather than FDR calls; in simulated cohorts of `25–50`, p-values
  up to `1e-4` occurred `0.3–2.3` times as often as expected.
- **`outrider --latent-q` far below the cohort's factor count:** Normal samples
  then show outliers in many genes and are removed as `MANY_OUTLIERS` (named on
  stderr and in `.aberrant.tsv`). Automatic `q` selection avoids this.
- **No cross-batch covariate adjustment:** `--panel` samples must match tissue
  and library protocol.
- **Expression hypervariable genes:** Extreme dispersion genes in small cohorts
  can still inflate false discoveries when biological replicates are sparse.
- **Private junctions (`splice-screen --null bb-ae`):** A junction used by one
  sample only is tested against a model fitted without that cell. In simulated
  cohorts of `25–100` samples with ~`100` reads, most private junctions at usage
  `0.3` and nearly all from `0.5` were called; at `0.2`, most with `100` samples
  and few with `25–50`; at `0.1`, none.
- **Calibration of `splice-screen --null bb-ae`:** Each tested `p` is the larger
  of a beta-binomial and a logit-normal background. In simulated cohorts of `100`
  without outliers, `p <= 1e-4` occurred `0.2–1.7` times as often as expected
  under either distribution (`0.00–0.04` false calls per sample); with `25–50`
  samples (ranks only) it was up to `3.8` times. Which distribution real
  junctions follow is not known.
- **Partial losses & shared carriers:** Detection depends on inter-sample
  variation (`100` simulated samples, one carrier, `100` or `400` reads, logit
  SD; called of `120` tested):

  | Loss of share | SD 0.15 | SD 0.25 | SD 0.40 |
  |---|---|---|---|
  | `30 %` | `77` | `39` | `16` |
  | `50 %` | `109` | `83` | `49` |
  | `90 %` | `120` | `119` | `120` |

  Events shared by three or more carriers remain harder to call (`262` of `285`
  losses of `90 %` shared by three samples, `156` of `284` losses of `60 %`, and
  `125` of `287` gains), although depth capping and delocalized latent factors
  recover `6–10×` deeper single-sample losses and 2-sibling losses.
- **Samples that stand apart:** `splice-screen --null bb-ae` and `outrider` flag
  one to three samples whose profile no other sample shares (`STANDS_APART`).
  They remain in the model, which can adapt to them and hide their calls. A good
  library with ~`1/6` the read depth of the cohort can also be flagged. Not
  detected: four or more samples failing the same way (they look like a batch),
  mild failures (~`10 %` of junctions or genes altered), and most failures in
  tables with fewer than ~`200` testable features.
- **Several libraries per person:** If at least half of samples have a replicate
  or second library, every sample can look distinct. More than a quarter of the
  cohort is never marked; a warning line on stderr is printed instead and failed
  libraries are not flagged. Use one library per person where possible.

---

## Containers & Platforms

- **`.cram` / `.pcrm` format:** `--out-cram` writes PULSAR's own
  reference-compressed columnar `PCRM` container (round-tripped by `pulsar-io`),
  not HTSlib CRAM v3.1. Use `.bam` + `--write-bai` for universal compatibility
  (`samtools`, `IGV`, `GATK`). Format 2.0 adds per-header and per-slice CRC-32;
  format 1.0 files (`v0.24.1` and earlier) are read without that check, and older
  versions cannot read format 2.0.
- **Native `.bai` index layout:** `--write-bai` writes valid BAI-spec indexes for
  both short-read and `--long` coordinate-sorted BAMs with full functional parity
  against `samtools index -b`, though byte layouts differ slightly from `htslib`
  (larger file size, e.g., `4.43 MB` vs `2.35 MB` on 10M PE).
- **Linux-first runtime tuning:** `mmap` and `MADV_HUGEPAGE` optimizations target
  Linux `x86_64` and `aarch64`.

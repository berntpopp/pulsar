# Intended Divergences Ledger

This ledger documents every deliberate output divergence between PULSAR and
reference comparators (`STAR`, `HISAT2`, `minimap2`, `FRASER 2.0`, `OUTRIDER`,
`Arriba`) or across PULSAR releases (`#384`). Every `(OUTPUT-CHANGING)` PR that
updates `fixtures/golden/manifest.tsv` adds a dated entry below with its
biological/mathematical rationale and measured metric delta.

---

## Release `v0.26.0` (vs `v0.25.0`, Wave 1 + Wave 2)

Wave 1 (`af9cd54` / `7c2fa67`) preserves **100% bit-exact output parity** with `v0.25.0` across all 63 golden artifacts and real-scale outputs while adding native `--write-bai` and long-read coordinate-sorted `--out-bam`. Wave 2 (`118b0a5`..`63d11b9`) introduces four deliberate `(OUTPUT-CHANGING)` accuracy improvements (`ID-07`, `ID-08`, `ID-09`, `ID-10`) plus opt-in `splice-screen --gtf` gene-level aggregation (`ID-11`), changing `19/63` golden digests (`hifi_sim.{asj,phased-vcf,sam}`, `sr.*`, `sr_bam`, `sr_from_index`, `sr_pcrm`, `sr_sim.*`, `sr_single.*`) with `0` `1T != 4T` mismatches (`63/63` golden gate PASS, `827/827` workspace tests PASS with `PULSAR_REQUIRE_DATA=1`).

### 1. Long-read HiFi homopolymer-flank SNV rescue (`ID-07`, `#412`)
- **Affected outputs:** `--long --preset hifi --out-phased-vcf`, `--out-asj`. Golden: `hifi_sim.{phased-vcf,asj}`.
- **Rationale:** `v0.25.0` rejected any long-read SNV immediately adjacent to a `>= 4 bp` reference homopolymer across all presets, suppressing true germline variants on PacBio HiFi where basecalling error in short homopolymers is low. `--preset hifi` (`allow_homopolymer_indels`) now bypasses the homopolymer-flank SNV block to rescue both `0/1` and `1/1` SNVs, while ONT presets retain the `>= 4 bp` homopolymer-flank hard block (with `self_run` shifted-homopolymer MNV protection) to preserve real-data ONT SNP precision.
- **Measured delta (`slurm-hpc` Cascadelake, `63d11b9`):**
  - `matched_40k` HiFi `hp_flank_snp_f1`: `0.2500 -> 0.4444` (`+0.194`), overall `snp_f1`: `0.7143 -> 0.7442` (`+0.030`).
  - Real `GIAB HG002` Kinnex 100k: **`+51` SNP TPs (`501 -> 552`), `+0` FPs (`12 -> 12`)**, SNP precision `0.9766 -> 0.9787`, F1 `0.2380 -> 0.2591`, `whatshap` phased pairs `200 -> 220` (`0.0000` switch error).
  - Real ONT dRNA precision preserved: `GIAB HG002` dRNA 100k `0.6159` (`93/58`), held-out `HG001/NA12878` dRNA 150k `0.6667` (`198/99`, matching `v0.25.0`).

### 2. Long-read junction precision & splice refinement (`ID-08`)
- **Affected outputs:** `--long` SAM/BAM, `--out-phased-vcf`, `--out-asj`. Golden: `hifi_sim.{sam,phased-vcf,asj}` (all `ont_*` golden artifacts unchanged).
- **Rationale:** Guarded `< 35 bp` terminal soft-clip pruning, `+6` per newly annotated splice-site snapping (preserving `NAGNAG` sites), and `cnt >= 2` / annotated consensus snapping improve exact 0-bp junction F1 across all three long-read platforms while keeping `MIN_FLANK_M = 10` (`<= 1` mismatch/flank) intact for CIGAR indel calling.
- **Measured delta (`slurm-hpc` Cascadelake, `63d11b9`):**
  - `matched_40k` `jx_f1_0bp`: ONT cDNA **`0.3734 -> 0.5342` (`+0.161`)** (`sw_err 0.0350 -> 0.0280`), PacBio HiFi **`0.5652 -> 0.6933` (`+0.128`)**, ONT dRNA **`0.7558 -> 0.8176` (`+0.062`)**.
  - `Adv-4` HiFi false junction rate: `0.0032 -> 0.0030` (`jx_prec = 0.9970`, `jx_rec = 0.9663`).
  - Real ONT dRNA indel FPs improved vs `v0.25.0`: `HG002` dRNA 100k `659 -> 580` (`-79` FPs), held-out `HG001` dRNA 150k `3,979 -> 3,389` (`-590` FPs).

### 3. Short-read fusion shadow collapse, splice-adjacent indels, clipped-end `LowGQ`, and high-error overhang rescue (`ID-09`, `#407`)
- **Affected outputs:** short-read SAM/BAM/PCRM, `--out-vcf`, `--out-fusions`, `--out-fraser`. Golden: `sr.*`, `sr_bam`, `sr_pcrm`, `sr_single.*`, `sr_sim.*`, `sr_from_index`.
- **Rationale:**
  - `merge_sr_shadows` collapses shifted non-splice-site short-read fusion shadow rows into their canonical splice-site-anchored major call within the same gene pair (distinct canonical exon-exon isoforms remain separate), resolving the `#407` duplicate call.
  - De novo overhang rescue adds a secondary disjoint 10-mer fallback when the core carries edits and scales `denovo_overhang_penalty` to `ed <= 4 && (ed <= 1 || ed * 10 <= len)` (matched in `SiteProbe::max_ed`) for high-error short reads (`Adv-7`).
  - Short-read VCF refines splice-adjacent indel discovery and marks clipped-end low-confidence calls as `LowGQ`.
- **Measured delta (`slurm-hpc` Cascadelake, `63d11b9`):**
  - `Adv-2` (`#407`): fusion calls **`2 (P = 0.50) -> 1 (P = 1.0, R = 1.0)`**.
  - `matched_40k` `sr` `jx_f1_0bp`: `0.8805 -> 0.8944` (`+0.014`); `Adv-7` `read_jx_recall_0bp`: `0.9126 -> 0.9145` (`novel_jx_rec = 1.0`, `jx_prec = 0.9286`, `mapping_f1 = 0.9621`).
  - Real `GIAB HG002` PE 1M: SNP FPs `493 -> 482` (`-11` FPs), SNP precision `0.8578 -> 0.8604`.
  - Simulated `B7` `sr_full10m_vcf`: PASS SNP FPs `12,841 -> 12,837` (INDEL TP `4,816` / FP `1,616`, precision `0.7488`).

### 4. Paralog novel-junction retention & `SMN1`/`SMN2` cohort pooling (`ID-10`, `#408`)
- **Affected outputs:** `--out-fraser` (novel junctions with `NH == 2`), `splice-screen` (paralog-pooled sibling counts/denominators).
- **Rationale:** `v0.25.0` dropped `NH = 2` novel junctions in `supports_junction`, hiding pathogenic novel exon-skipping and cryptic-acceptor junctions in near-identical paralogs (`SMN1`/`SMN2`). `v0.26.0` retains `NH = 2` novel junctions in `--out-fraser` and maps absorbed paralog donor/acceptor sites `Site -> Site` for sibling Intron-Jaccard denominators in `splice-screen`, pooling identical paralog copies (Introns 1–5) while keeping diverged exons (Exon 7 / Introns 6–7) unmerged.
- **Measured delta (`slurm-hpc` Cascadelake, 40-sample `SMN1`/`SMN2` cohort):**
  - `CASE_03` / `CASE_04 (CN2=0)` / `CASE_05` novel `NH = 2` split counts: `0 / 0 / 1 -> 148 / 167 / 127`.
  - `paralog999`: **`6/6` cases (`CASE_01..CASE_06`) called at Rank 1–2**, **`0/32` control FPs**, Exon 7 (`I6`/`I7`) kept cleanly unmerged.
  - `paralog100`: **`6/6` cases called** (`15` SMN calls), **`0` control FPs**.

### 5. `splice-screen --gtf` gene-level aggregation (`ID-11`, opt-in)
- **Affected outputs:** opt-in `--gtf <genes.gtf>` writes `<out>.genes.tsv` (`padjustGene` gene-level aggregation); runs without `--gtf` remain **100% SHA-256 byte-identical** to `v0.25.0`.
- **Measured delta (`slurm-hpc` Cascadelake, `B7 N=100`):** collapses `2,753` junction calls (`1,484` across `50/50` CASE, `1,269` CTRL) into `1,068` gene calls (`588` across `50/50` CASE, `480` CTRL); `16T == 3T` byte-identical on both junction and `.genes.tsv` outputs.

---

## Release `v0.25.0` (vs `v0.24.1`)

All deltas below were measured on simulated data unless stated otherwise.

### 1. Gene ASE counts each fragment once per gene and phase set
- **Affected outputs:** `--out-counts` ASE columns with `--vcf` or `--ase-from-calls`.
- **Rationale:** Sites at least `300 bp` apart were summed, so a fragment over
  two exons counted twice (60/40 read as 120/80); the allele was inferred from
  the fragment's ALT hit count, so unphased hets in trans cancelled and `N` or a
  third base counted as REF. Each fragment now gives one majority vote per gene
  and phase set from the bases it carries (Phred `>= 20`). Overdispersion is now
  fitted with a hierarchical mixture `AseDispersionModel` across `n >= 5` genes
  (depth `>= 5`), replacing the single-`rho` fit on `n >= 20` genes so true
  imbalance does not inflate the null dispersion (`#413`).
- **Measured delta:** dispersion of null counts `1.23 -> 1.02` (binomial = 1);
  adversarial power at `20 %` imbalanced genes `0/4 -> 4/4` (`0/16` null FPs).

### 2. Short-read `--out-vcf`: multi-allelic records, indel depth, `LowGQ`, REF check
- **Affected outputs:** `--out-vcf`; ASE with a `--vcf` of another genome build.
  Golden: `sr.vcf`, `sr_sim.vcf`, `sr_sim_vcf.vcf`.
- **Rationale:** A compound het was written as `1/1`, two indels at one position
  as two `1/1` records. A second ALT with at least `3` fragments is now genotyped
  over three alleles (`GT 1/2`) if it could change the genotype: from about `1/9`
  of the reads next to a homozygous ALT and `1/3` next to a het. De novo sites
  with a certain ALT but `GQ < 20` were dropped; they are written with
  `FILTER=LowGQ`, while biallelic `--vcf` target sites stay `PASS` unless
  disrupted by a third allele (`#403-1`). Homopolymer `+1..+3 bp` insertion
  slippage (`< 25 %` spanning / `< 10 %` anchor) and `< 25 %` secondary stutter
  are filtered (`#403-2`), and end-of-read mismatches explained by a nearby
  called indel are subtracted (`#406`). Short-read insertion discovery extends to
  `13–15 bp` (`#411`). An indel's REF depth counted reads that end or are clipped
  near it, so homozygous indels became `0/1` or were lost. REF is now counted
  only for fragments that span the repeat tract plus a margin and have no
  mismatch there that the indel would explain; those with a longer gap or a clip
  that no reported indel explains count as another allele. Indels next to an exon
  start get their REF depth from the reads that go on over the junction; they
  were `1/1`. An indel with fewer than `8` such fragments is `LowGQ`. `--vcf`
  sites without a read are no longer written. `RNA_EDIT` needs three heterozygous
  same-type calls within `100 bp`. `--vcf` SNPs whose REF differs from the FASTA
  are skipped with a warning; if more than half differ the run stops.
- **Measured delta:** homozygous indels (`1–15 bp`, random, tandem and repeat
  units, reads of `75–150 bp`) called `1/1` `PASS` at `30–100x`: `770 -> 1769` of
  `1836`; another genotype with `PASS`: `665 -> 10`. Heterozygous indels called
  `0/1` `PASS`: `1826 -> 1834` of `1836`, mean
  ALT share `0.31–0.49 -> 0.38–0.52`. Homozygous SNVs with `5 %` reads of a third
  base and no row: `55 -> 0` of `540`. No false call at reference sites before or
  after (`300 kb`, `0.2–3 %` errors, `30–100x`). Het indels in repeats, near exon
  ends and with slipped reads written `1/1` `PASS`: `91 -> 0` of `2600`; false `PASS`
  indels in dense SNV clusters: `180 -> 153`. Adversarial `13–15 bp` insertions
  `0/6 -> 6/6` and false `PASS` SNVs near homozygous indels `5 -> 0`. Simulated
  `B7` GRCh38 `sr_full10m_vcf`: `+2,013` PASS SNPs recovered vs pre-`#403`
  `v0.25.0`, PASS indel precision `0.6946 -> 0.7684` (`-30.5 %` FPs).

### 2b. Gene ASE needs genotypes in `--vcf`
- **Affected outputs:** `--out-counts` ASE columns with a site-only `--vcf`; alignments
  with a `--vcf` that has `./.`, no `GT` or `FORMAT` without a sample.
- **Rationale:** Rows without a genotype were used as hets, so a homozygous site
  looked like monoallelic expression. They now give no ASE, with one warning.
  Requiring reads of both alleles instead would hide real monoallelic expression
  and bias the p-values. Alignment and `--out-vcf` targets are unchanged. Rows with a
  missing genotype were skipped without a message and are now treated the same way.

### 3. `--out-dog` windows, `--out-qc` insert size, variant names in the splice table
- **Affected outputs:** `--out-dog`, `--out-qc`, `vcf_variant` of `--out-fraser`.
- **Rationale:** Read-through windows end at the contig end. Annotated introns
  between the mates are subtracted from the insert size. The ALT base of a homozygous
  `--vcf` variant was written as an unreadable character (`chr1-11113-C-�`).

### 4. Short-read alignment: skipped micro-exons, mate placement, `NH`, `NM`
- **Affected outputs:** SAM/BAM/PCRM, splice table, counts, VCF, and the
  `q10` columns of `--out-exon-counts` (reads that are no longer `MAPQ 3` count).
  Golden: 5 records of `sr.sam`.
- **Rationale:** Unannotated skipping of a `3–7 bp` exon was forced into the
  inclusion isoform; a diverged copy on the wrong side could replace an exact
  mate; a read ending `1–16 bp` past a junction, in the next exon or in the
  intron, counted as two loci; `CIGAR`, `NM` and `AS` disagreed next to some
  junctions. Two exon copies are two loci (`NH 2`), also for mates more than
  `3 kb` apart, which used to get `NH 1`. A mate that fits one place keeps
  `NH 1`, so its variants are still called and `--count-multimappers unique`
  still counts the pair. The mate decides if only one copy is
  within its reach, else the nearest copy in reach is written. Of two novel
  introns that fit alike the shorter one is taken; it was the partner with the
  lowest coordinate on one side, which joined tandem gene copies. A `3–5 bp` end
  that fits two exons by chance keeps `NH 1`. An overhang that the annotated
  junction explains with one mismatch is no longer turned into a skip of
  annotated exons. Skip junctions with an exact `8–11 bp` overhang are found at
  any intron length. The ALT on H2 of a phased `1|2` site counts in `NM`.
- **Measured delta:** skip reads found, of 990 per exon size: `0 -> 990` at
  `3–5 bp`, `207 -> 990` at `6 bp`. Records inconsistent with the reference in a
  stress test: `1573 -> 0` of 5863. False `NH = 2` records in 60k pairs: `206 -> 4`
  (`2x100`), `270 -> 2` (`2x150`). Identical `120 bp` exons, 6000 records per set:
  wrong copy at `MAPQ 60` `574 -> 0` and `746 -> 42`. Tandem gene copies of `99 %`
  identity, 40000 records with GTF: placed in the wrong copy `5171 -> 3469`, at
  `MAPQ 60` `1442 -> 10`; without a GTF split reads on junctions that do not exist
  `1593 -> 230`. False skips from a SNV `2–7 bp` into an exon whose first
  `15 bp` recur in the next one: `80 -> 0` of 30120 records.

### 4b. A placement next to the mate may have 4 extra edits, not 12
- **Affected outputs:** SAM/BAM/PCRM and everything derived from them, for pairs
  whose mates fit best far apart. Golden: none.
- **Rationale:** A read that fits exactly elsewhere was moved next to its mate if
  a similar sequence there had up to `12` more edits. At a gene fusion with a
  paralog near one end, that hid the fusion. BWA-MEM's defaults allow about `3`.
  Discordant-mate moves that take extra edits now set `NH >= 2` (`MAPQ <= 3`),
  reject novel junctions on moved mates, and prune or downgrade unannotated
  paralog cis-junctions whose outer exon aligns strictly better elsewhere (`#407`).
- **Measured delta:** simulated fusions with a copy of the partner exon next to
  R1, 600 pairs per row, R2 in the right place: copy with `5 %` differences
  `1 -> 59 %`, `8 %` `10 -> 98 %`, `10 %` `39 -> 100 %`. Pairs with a `3–12 bp`
  deletion in R2 and a `2 %` diverged retrocopy elsewhere: `100 %` before and
  after. The cost: a mate with `5` or more differences from its own gene, whose
  exact copy lies elsewhere, now goes to that copy. Edits of the other mate no
  longer count towards the limit; they made it smaller. Adversarial paralog-adjacent
  fusions: reads touching paralog `251 -> 70`, false cis-junctions `148 -> 18`,
  false `PASS` SNVs `5 -> 1`.

### 4c. New column `n_split_ambiguous` in the splice tables
- **Affected outputs:** last column of `--out-fraser` and of the `splice-screen`
  table. Golden: `sr*.fraser`, `cohort.splice_screen*.tsv`; the other columns are
  unchanged.
- **Rationale:** Reads that fit two loci equally well count at annotated
  junctions, so genes with a near-identical copy (`SMN1`/`SMN2`) stay visible, but
  the counts mix both copies and nothing showed it. The column holds the part of
  `n_split` that comes from such reads (short reads `NH > 1`, long reads
  `MAPQ 0`; a mate that is placed uniquely settles its fragment). `NA` in
  `splice-screen`: the input table was written without the column.
- **Measured delta:** `n_split` / ambiguous for a two-exon gene and its copy: `206
  / 206` at `100 %` identity, `211 / 211` at `99.9 %`, `216 / 2` at `99 %`, `205 /
  0` at `97 %`.

### 5. Short reads `> 192 bp` keep their indels
- **Affected outputs:** SAM/BAM and everything derived from tiled reads.
- **Rationale:** Tiles were stitched without the indel between them, and reads
  whose first aligned base lay past offset `255` were reported unmapped.
  Tiles that disagree near a junction or a read end are joined, and the second
  ALT of a `1/2` site costs nothing in the score, as in shorter reads.
- **Measured delta:** `512 / 600 / 800 bp` reads with one deletion that lost it:
  `86 / 231 / 671 -> 0` of 2000.

### 6. Long reads: locus windows, terminal overhangs, homozygous calls
- **Affected outputs:** long-read SAM, phased VCF, ASJ. Golden: `hifi.sam`,
  `hifi.asj`, `hifi.phased-vcf`, `ont_cdna.phased-vcf`, `hifi_sim.phased-vcf`,
  `ont_cdna_sim.phased-vcf`, `ont_drna_sim.phased-vcf`.
- **Rationale:** Locus windows grow along genes above `500 kb`, also past an exon
  that the read skips; terminal overhangs are clipped where they stop aligning.
  Homozygous SNVs and indels are called by likelihood instead of requiring an
  error-free pileup, also without a known strand, unless several reads share
  another sequence, length, gap or clip at the site: such a site is `0/1` or not
  written. On ONT, another length of a homopolymer is a read error up to `5 %` of
  the reads per base. The `GQ` of `1/1` allows for a heterozygote with skewed
  expression, so it is at most `16` at `40` reads (was up to `99`). `QUAL` is the
  evidence against hom-ref, as in `--out-vcf` (was a copy of `GQ`). `AD` holds only reads that show
  the allele. Sites with two ALT bases are two `0/1` records instead of one `1/1`;
  allele probes ignore nearby reference copies of the ALT context; indels at one
  position are ordered by allele; unmapped reads without bases have `*` as `SEQ`.
  `--long` SAM `NH:i` now reports the tied candidate count (`>= 2` at `MAPQ 0`,
  previously always `1`) (`#417`). Annotated-exon gap ranking and diverged
  internal exon replacement curb false junctions into intronic exon copies
  (`#410`). Phase-aware LD confirmation rescues ONT het SNVs opposite homopolymer
  deletions when linked to a phased anchor (`#412`). High-GQ ASE uses a `0.25`
  AF floor and strand-known non-editing transitions may serve as phase anchors
  (`#403-3`).
- **Measured delta:** exons aligned in genes of `0.5 / 1 / 2 Mb`, with GTF:
  `.80 / .75 / .55 -> 1.00`. Simulated sites, HiFi, cDNA and dRNA, `12-1000`
  reads: `4157` homozygous ones: `2166 -> 3139` as `1/1`, `162 -> 5` as `0/1`;
  `2328` heterozygous ones: `546` (`GQ` up to `99`) `-> 7` (`GQ` at most `13`) as
  `1/1`. With an unseen seed: `4154`: `2161 -> 3169`, `175 -> 5`; `2328`:
  `505 -> 12` (`GQ` at most `15`). Matched `40k` `snp_f1`: HiFi `0.513 -> 0.714`,
  ONT dRNA `0.359 -> 0.541`, ONT cDNA `0.450 -> 0.550`; adversarial `MAPQ 0`
  records with `NH:i:1`: `313 -> 0`; diverged-copy false junctions: HiFi
  `0.97 % -> 0.32 %`, ONT cDNA `1.26 % -> 0.53 %`. Not counted: hets that RNA
  does not show or that ONT homopolymer errors hide, see
  [`known-limits.md`](known-limits.md).

### 7. `splice-screen` and `outrider`: outliers no longer hide in their own model
- **Affected outputs:** `splice-screen` table (`p_value`, FDR, ranks, calls),
  `.samples.tsv` (now in every mode; new last column `tested`, new `qc` values,
  `calls = NA` without FDR calls), cohort size without samples that have no tested
  junction in common with the cohort (empty tables, other contig names; reported
  and panel); `outrider`
  `.aberrant.tsv` (new columns `reason`, `calls`; samples that stand apart are
  listed, their calls stay in the table) and calls in cohorts with an empty
  sample. `outrider` with fewer than `25` samples is an error. Golden:
  `cohort.splice_screen*.tsv`.
- **Rationale:** The fit contained the tested cell and the failed sample, so a
  private junction or a failed library raised its own expectation and was
  reported as normal. Unusual cells are now refitted without themselves
  and get the larger `p` of a beta-binomial and a logit-normal background. Samples
  whose profile no other sample shares are named but stay in the model: leaving
  them out also removed normal samples and their calls in cohorts with many
  latent factors. In a cohort of replicates nobody is marked. BB-AE additionally
  caps depth at `1.5 * median_pos_n`, delocalizes latent factors for cohorts of
  `n >= 16` samples, and caps `held_out` leverage so deep libraries and sibling
  pairs cannot absorb their own outliers (`#409`).
- **Measured delta:** the two planted outliers of the golden cohort: `p = 1.0 ->
  5.7e-23` and `1.9e-23`. Complete loss of a junction that other samples use in
  at least `99.5 %` of the reads, `p < 1e-5` in a simulated cohort of 40: `0 -> 29`
  of 29. Adversarial `7x`-deep complete loss detected (`False -> True`) and
  2-sibling losses `1/2 -> 2/2` (`null_fp = 0`). The cohort numbers in
  [`results/v0.23_splice_bbae.md`](../results/v0.23_splice_bbae.md) come from the
  old null.

## Release `v0.24.1` (vs `v0.24.0`)

### 1. Exact short-read indel `ref_count` across left-normalized deletions and adjacent SNPs (`#380`)
- **Affected outputs:** `--out-vcf` (short-read `DP`, `AF`, `AD`, `GT`, `GQ`, `PL` on indels).
- **Rationale:** `v0.24.0` computed short-read deletion `ref_count` directly from
  `ref_deltas` at `pos + 1` without subtracting left-normalized deletion reads
  whose original CIGAR aligned across `pos + 1`, double-counting homopolymer
  and tandem-repeat deletion reads as both REF and ALT (collapsing `1/1`
  homozygous deletions to `0/1`) and omitting non-ref bases at `pos + 1` from
  non-deletion depth. `v0.24.1` tracks exact per-indel probe overlap
  `(alt_fragments, fragments_counted_at_probe)` in `ShortReadVcfAccumulator` and
  includes non-ref depth at the probe coordinate.

### 2. True `3–4 bp` annotated middle micro-exon rescue (`#393`)
- **Affected outputs:** short-read SAM/BAM (`CIGAR`/`NH` only on reads spanning
  annotated `3–4 bp` middle micro-exons).
- **Rationale:** `v0.24.0` lowered the inner chaining floor in
  `try_chain_second_gtf_{donor,acceptor}` to `3 bp`, but left the outer
  `eval_{right,left}_splice` length guard at `min_req` (`5 bp`), rejecting
  `3–4 bp` micro-exons before chaining ran. `v0.24.1` relaxes the outer guard to
  `min_req.min(3)` when chaining is enabled while keeping `min_req` for
  unchained overhangs.

### 3. Direct-RNA `U`/`u` forward-strand normalization in `FlatSeqStore` (`#378`)
- **Affected outputs:** `--long` phasing/indel/refinement on forward-strand
  direct-RNA FASTQs containing `U`/`u` (or lowercase) bases.
- **Rationale:** `FlatSeqStore::with_oriented_seq` now folds `U`/`u -> T` and
  uppercases ASCII on the `!is_rc` strand, restoring exact parity with
  `orient_seq(raw, false)`.

---

## Release `v0.24.0` (vs `v0.23.2`)

### 1. Short-read inline indel genotyping (`#380`)
- **Affected outputs:** `--out-vcf` (short-read).
- **Rationale:** `v0.23.2` emitted only SNVs in `--out-vcf`. `v0.24.0` extracts
  `1..=15 bp` cigar indels from `MateAlignment::indels_u16()`, applies Tan et al.
  (2015) parsimonious left-normalization, deduplicates overlapping mate pairs,
  and computes exact deletion/insertion `ref_count` against reference depth.
- **Measured delta:**
  - `pulsar-sim` 40k SR: `indel_f1` `0.0000 -> 0.9333` (`snp_f1` unchanged).
  - Real `GIAB HG002` Illumina PE: `0 -> 165` indel calls (`67` exact GIAB TPs).

### 2. Non-destructive `FILTER=RNA_EDIT` annotation in short-read VCF (`#382`)
- **Affected outputs:** `--out-vcf` (short-read `FILTER` column only; no records dropped).
- **Rationale:** RNA-seq germline variant callers suffer false positives from
  clustered ADAR (`A>G` / `T>C`) editing and APOBEC1 (`WCA` / `UAG`) editing.
  `v0.24.0` tags clustered `>= 3` same-strand `A>G`/`T>C` sites within `100 bp`
  (as implemented: within `100 bp` on either side, any genotype; corrected in the
  `v0.25.0` section above)
  and skewed canonical `WCA`/`UAG` sites (`AF < 0.30`, `n >= 20`, two-sided
  `BetaBin(n, 0.5, 0.005) p < 1e-4`) with `FILTER=RNA_EDIT` while preserving all
  records, never tagging `--vcf` target sites or indels.
- **Measured delta:**
  - `pulsar-sim` 40k SR: `editing_fpr` `1.0000 -> 0.6000`.
  - Real `GIAB HG002` Illumina PE: `52/55` (`94.5%`) flagged sites are true FPs;
    SNP precision `0.4315 -> 0.4505` with recall delta `-0.228%` (`< 0.5%` bar).

### 3. Long-read chimeric terminal exon pruning (`#379`)
- **Affected outputs:** `--long` SAM/BAM, `--out-asj`, `--out-phased-vcf`.
- **Rationale:** Long-read DP chains occasionally attached `0M` (deletion-only)
  or short, high-error terminal exons across unannotated introns (canonical
  motifs with `edits / (M + edits) > 1/3` or `M < 8` with `edits >= 2`;
  non-canonical motifs with `M < 15` or `edits / (M + edits) > 1/4`).
  `drop_unsupported_terminal_exons` prunes these artifacts to soft clips.
- **Measured delta (`pulsar-sim` 40k):**
  - HiFi `junction_f1_0bp`: `0.4581 -> 0.5622` (`+0.1041`), `edit_diff`: `44.74 -> 43.49`,
    `read_junction_recall_0bp`: `0.9961` (unchanged).
  - ONT cDNA `junction_f1_0bp`: `0.3501 -> 0.3718` (`+0.0217`).
  - ONT dRNA `junction_f1_0bp`: `0.7345 -> 0.7558` (`+0.0213`).

### 4. Long-read CIGAR-based indel calling, HiFi homopolymers & indel-adjacent SNP masking (`#381`)
- **Affected outputs:** `--long --out-phased-vcf`.
- **Rationale:** `v0.23.2` called long-read indels only from a narrow DP window
  and suppressed all homopolymer indels on HiFi. `v0.24.0` extracts indels
  directly from NW CIGAR strings with clean-flank guards (`>= 10 bp` `M` on each
  side), enables homopolymer indel calling on `--preset hifi`, and masks
  lower-support artifact SNPs within `+-3 bp` of high-confidence indels.
- **Measured delta (`pulsar-sim` 40k):**
  - HiFi `indel_f1`: `0.5000 -> 0.8571` (`+0.3571`), `snp_f1`: `0.5000 -> 0.5128`.
  - ONT cDNA `indel_f1`: `0.0000 -> 0.4000`, `snp_f1`: `0.4390 -> 0.4500`.
  - ONT dRNA `indel_f1`: `0.2000 -> 0.4000`, `snp_f1`: `0.3500 -> 0.3590`.

### 5. Dual-allele scoring in long-read annotation-blind second opinion (`#383`)
- **Affected outputs:** `--long --vcf` SAM/BAM (only at loci carrying indexed VCF SNPs).
- **Rationale:** `v0.23.2` bypassed annotation-blind second opinion whenever a
  candidate locus carried an indexed VCF SNP to avoid reference-bias penalties.
  `v0.24.0` scores both `ref_seq` and sparse `alt_bases` directly inside
  `base_cost` and removes the bypass.

### 6. Short-read micro-exon rescue (`3..=7 bp`) & long-intron `NH=1` preservation (`#393`)
- **Affected outputs:** short-read SAM/BAM (`NH:i` tag and spliced CIGARs at annotated 3–7 bp micro-exons).
- **Rationale:** Lowered the annotated middle micro-exon floor in
  `aligner_rescue.rs` from `8 bp` to `3 bp` so canonical neural micro-exons are
  rescued cleanly, and preserved `NH = 1` for concordant pairs spanning
  `> 3,072 bp` introns when at least one mate maps uniquely (`NH = 1`).

---

## Baseline Comparator Divergences (vs `STAR`, `minimap2`, `FRASER 2.0`, `OUTRIDER`)
- **`STAR` vs PULSAR `NH`/`MAPQ`:** PULSAR uses a deterministic tie-break on
  exact score, distance to a uniquely placed mate within `3 kb`, then
  coordinate; a mate within `3 kb` of only one copy (annotated introns not
  counted) makes the read unique. `STAR` maps `MAPQ = 255` for unique hits whereas PULSAR uses
  Phred-scaled `MAPQ <= 60` (`SAMv1` convention).
- **`FRASER 2.0` vs PULSAR `splice-screen --null bb-ae`:** PULSAR computes
  Intron-Jaccard directly from inline alignment counts without an intermediate
  BAM re-scan, uses deterministic Gavish–Donoho + injected-outlier `q` selection,
  and streams per-sample batches of 8 samples (`#377`) for bounded RSS.
- **`minimap2` vs PULSAR `--long`:** PULSAR incorporates indexed VCF SNP alleles
  during both alignment and annotation-blind second opinion (`#383`) and runs
  inline read-backed phasing (`--out-phased-vcf`).

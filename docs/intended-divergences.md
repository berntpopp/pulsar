# Intended Divergences Ledger

This ledger documents every deliberate output divergence between PULSAR and
reference comparators (`STAR`, `HISAT2`, `minimap2`, `FRASER 2.0`, `OUTRIDER`,
`Arriba`) or across PULSAR releases (`#384`). Every `(OUTPUT-CHANGING)` PR that
updates `fixtures/golden/manifest.tsv` adds a dated entry below with its
biological/mathematical rationale and measured metric delta.

---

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
  exact score + coordinate and preserves `NH = 1` for unique-mate long-intron
  concordant pairs; `STAR` maps `MAPQ = 255` for unique hits whereas PULSAR uses
  Phred-scaled `MAPQ <= 60` (`SAMv1` convention).
- **`FRASER 2.0` vs PULSAR `splice-screen --null bb-ae`:** PULSAR computes
  Intron-Jaccard directly from inline alignment counts without an intermediate
  BAM re-scan, uses deterministic Gavish–Donoho + injected-outlier `q` selection,
  and streams per-sample batches of 8 samples (`#377`) for bounded RSS.
- **`minimap2` vs PULSAR `--long`:** PULSAR incorporates indexed VCF SNP alleles
  during both alignment and annotation-blind second opinion (`#383`) and runs
  inline read-backed phasing (`--out-phased-vcf`).

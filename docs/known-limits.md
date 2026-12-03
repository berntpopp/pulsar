# Known Limits (`v0.24.0`)

Plain-English ledger of what PULSAR currently leaves out, restricts, or handles
imperfectly (`#384`). Every item is measured and tracked rather than hidden.

## Alignment & Indexing
- **Maximum short-read length (`<= 192 bp` for bitplane fast path):** Reads
  longer than `192 bp` (e.g., `2x250 bp` MiSeq) fall back cleanly to the
  non-bitplane path, except `--ase-from-calls` without `--vcf` which rejects
  reads `> 192 bp`.
- **Single-sample `--vcf` indexing:** `--vcf` loads diploid alternate bases for
  one sample (`--vcf-sample`) into a sparse `(pos_0b, alt_base)` index (`~27 MB`
  for `GRCh38` + `HG002`). Multi-sample pangenome / population-AF graphs are not
  implemented.
- **Unannotated novel micro-exons (`< 12 bp`):** Annotated middle micro-exons
  down to `3 bp` are rescued (`#393`), but *unannotated* de novo micro-exons
  shorter than the seed length remain unrescued.
- **Long-read chimeric/poly(A) terminal noise:** `drop_unsupported_terminal_exons`
  (`#379`) removes low-support chimeric terminal exons, but valid very short
  terminal exons (`<= 15 bp`) across non-canonical splice motifs with `> 10%`
  sequencing error can be soft-clipped.

## Variant Calling & Phasing
- **Short-read indels capped at `1..=15 bp` (`#380`):** Indels `> 15 bp`,
  complex MNVs, and structural variants are not emitted by `--out-vcf`.
- **ONT homopolymer indels suppressed by default (`#381`):** `--preset hifi`
  calls homopolymer indels (`allow_homopolymer_indels = true`), whereas
  `--preset ont-cdna` and `--preset ont-drna` suppress homopolymer indels to
  avoid systematic nanopore basecaller false positives.
- **RNA editing vs somatic SNVs (`#382`):** `FILTER=RNA_EDIT` targets clustered
  ADAR (`A>G`/`T>C`) and skewed canonical `WCA`/`UAG` APOBEC1 sites. Isolated
  single-site ADAR edits without neighboring edits remain `FILTER=PASS`.
- **RNA-seq variant calling coverage floor:** Germline variants in unexpressed
  or very low-coverage exons (`DP < 8`) cannot be called from RNA-seq alone.

## Cohort Splicing (`splice-screen`) & Expression (`outrider`)
- **Minimum cohort size (`N >= 25`):** Cohorts with `< 25` samples are rejected
  because autoencoder null calibration breaks down; `25 <= N < 100` emits
  per-sample top-`k` ranks rather than FDR calls (`N >= 100` required for
  calibrated FDR calls).
- **No cross-batch covariate adjustment:** `--panel` samples must match tissue
  and library protocol.
- **Expression DE hypervariable genes (`#368`):** Block-overlap counting handles
  multi-gene ambiguity cleanly, but extreme dispersion genes in small cohorts
  can still inflate false discoveries if biological replicates are sparse.

## Containers & Platforms
- **`.cram` / `.pcrm` format:** PULSAR's `--out-cram` writes its own
  reference-compressed columnar `PCRM` container (round-tripped by `pulsar-io`),
  not HTSlib CRAM v3.1. Use `.bam` for universal downstream tool compatibility
  (`samtools`, `IGV`, `GATK`).
- **Linux-first runtime tuning:** `mmap` and `MADV_HUGEPAGE` optimizations
  target Linux x86_64 and aarch64.

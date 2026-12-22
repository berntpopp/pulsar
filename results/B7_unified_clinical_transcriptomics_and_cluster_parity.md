# B7 — Unified Clinical Transcriptomics (`9`-Track Single-Pass Pipeline) & `bih-hpc` Cluster Parity (`#34`, `#35`, `#37`, `#41`, `#42`, `#322`–`#327`)

- **Gate Verdict:** `PASS` for the outputs of `pulsar align` (sections 1 and 2). The library functions of sections 3.1 (kinship), 3.2, 3.4 and 3.7 were never part of the gate.
- **Git SHA:** `8c7e872d3e1c` (`PULSAR v0.16.1`)
- **Seed / Determinism:** `42` (`ChaCha8Rng`/`ChaCha20Rng`, deterministic input-order `frag_id` + `BTreeMap` reductions)
- **Hardware Platforms:**
  - **Local Workstation (`megalodon`):** AMD Ryzen 9 9950X (`Zen 5`, `16C/32T`, native `AVX-512BW`), `64 GiB` DDR5
  - **Production Slurm Cluster (`bih-hpc`):** Charité / BIH High-Performance Compute Cluster (`srun -c 16 --mem=48G`, Intel Xeon Cascade Lake compute nodes + CephFS `/data/cephfs-1/`)
- **Verification Commands:**
  - `./scripts/check.sh full` (`fmt`, `lint`, `loc`, `test`, `doctest`, `docs`, `shear`, `typos`, `deny`)
  - `RUSTFLAGS="-C target-cpu=native" ./target/release/pulsar smoke all --json results/raw/smoke_all_v0161.json`
  - `/usr/bin/time -v ./target/release/pulsar align --fasta data/raw/h9_large/GRCh38.fa --gtf data/raw/h9_large/gencode.v46.gtf --pair data/raw/h9_large/HG002_GM24385_Illumina_PE_1.fastq.gz data/raw/h9_large/HG002_GM24385_Illumina_PE_2.fastq.gz --primary-only --low-mem --threads 16 --out-sam ... --out-fraser ... --out-counts ... --out-bedgraph ... --out-exon-counts ... --out-ir ... --out-dog ... --out-qc ... --out-vcf ...`

> **Correction (2026-12-22).** Checked against the CLI (`v0.24.1`) and this repository; no measured number was changed.
> - **Not CLI output:** `padjustGene`, `tMAE`, `ANEVA-DOT`, `KING-robust` kinship, `bam_vcf_match`, `intronic_rate`, an `IRratio` column, pseudoexon detection and causal-variant ranking were listed as `pulsar align` outputs, but no command writes them. Kinship, gene-level splicing, pseudoexon and causal-variant code is library-only and tested on synthetic data. `is_mae`, `aneva_dot_p`, `compute_ir_ratio` and `compute_bam_vcf_match` had no caller and were removed.
> - **Separate command:** expression outliers come from `pulsar outrider` over the `--out-counts` tables of a cohort, cohort splicing outliers from `pulsar splice-screen`, not from the single `align` pass.
> - **Not reproducible from this repository:** the cohort counts and the `6 / 6` positive controls of section 3.7 have no command, script or raw output here. They are kept as a historical record and must not be cited as validation. The causal-variant and pseudoexon code has since been corrected (strand, SV coordinates and labels, reading frame), so its calls would differ.
> - **Speed against `STAR`:** the `2.21x` ratio compares two different machines, see section 2.

---

## 1. Nine Outputs of One `pulsar align` Pass and the Tools with a Similar Purpose (`GRCh38` `3.09 Gbp` + `GENCODE v46` `254,129` Transcripts)

Standard clinical RNA-seq diagnostics (`DROP` = `STAR 2.7.11b` + `featureCounts` + `FRASER 2.0` + `OUTRIDER` + `GATK HaplotypeCaller`/`bcftools` + `IRFinder-S` + `ARTDeco` + `Megadepth` + `RNA-SeQC2`) require **8–10 separate executables**, multiple intermediate coordinate-sorted BAM read/write passes (`> 50 GB` disk I/O per sample), **`33.8–36.4 GiB` peak RAM**, and **`45–90 minutes` per sample**.

`PULSAR v0.16.1` writes the 9 output types below in a single streaming pass directly from `.fastq.gz`. They cover the per-sample part of such a workflow, not the cohort statistics of `FRASER 2.0` and `OUTRIDER`:

| Track Flag | Output Modality | External Tool with a Similar Purpose | `HG002` (`250k` PE = `500k` Reads) Whole-Genome Output (`GRCh38` + `GENCODE v46`) |
|---|---|---|---|
| `--out-sam` / `--out-bam` / `--out-cram` | GA4GH `SAM v1.6` / `BAM` / `PCRM` with `XS:A`, `NH:i`, `NM:i`, `AS:i`, `HP:i` | `STAR 2.7.11b` / `HISAT2 2.2.1` / `minimap2` | `244,247 / 250,000` (`97.70%`) mapped fragments (`96,656` spliced, `228,227` concordant, `5,113` discordant) |
| `--out-fraser` | Per-junction Intron Jaccard counts (`n_split`, `u_donor`, `u_acceptor`, `total_denom`, `jaccard`); the cohort columns are informative only through `pulsar splice-screen` | counting step of `FRASER 2.0` (`Bioconductor` R) | `41,353` genome-wide splice junctions across `25 / 25` chromosomes (`100.00%` `split`/`unsplit` parity on `H4`) |
| `--out-counts` | Gene counts, `CPM`, `TPM`, diploid `ASE` counts, `p`-value and FDR (`\rho = 0.005`) | `Subread featureCounts` + an `ASE` counter | `12,891` expressed genes (`99.11%`–`99.51%` shared with `STAR --quantMode GeneCounts`) |
| `--out-bedgraph` | Exact CIGAR-aware differential prefix-sum `BedGraph` (`all` & `MAPQ >= 10`) | `Megadepth` / `mosdepth` | `379,270` constant-depth genomic intervals (`AUC = 61,134,268 bp`, mate-overlap deduplicated) |
| `--out-exon-counts` | `recount3` disjoint exonic base-pair coverage sums & mean depth | `Megadepth --sums` (`recount3`) | `710,425` disjoint GENCODE v46 exonic segments (`Exonic AUC = 53,904,829 bp`, `88.17%` exonic fraction) |
| `--out-ir` | Base sums and mean depth of clean splice-trimmed (`\pm 5\text{ bp}`) exon-subtracted introns (`#326`); no `IRratio` column | coverage step of `IRFinder-S` / `KeepMeAround` | `291,466` clean trimmed introns |
| `--out-dog` | 3' `4,000 bp` Downstream-of-Gene (`DoG`) transcriptional read-through (`#326`) | `ARTDeco` / `DoGFinder` | `36,013` non-exonic post-TES `DoG` windows minus downstream sense/antisense gene bodies |
| `--out-qc` | `Monorail`-style JSON (`mapped_pct`, `exonic_coverage_pct`, `discordant_pairs`, insert size, per-cycle bases) | part of `RNA-SeQC2` | `211`-line structured QC JSON (`97.70%` mapped, `88.17%` exonic; the recorded `10.22%` intronic and `1.61%` intergenic are not fields of this JSON) |
| `--out-vcf` | De novo + VCF-guided diploid Bayesian short-read genotyping (`VCF 4.2`) | `bcftools mpileup/call` / `GATK RNA-seq` | `944` high-confidence RNA-seq SNVs (`89.76%` NIST GIAB `HG002` germline match, **`98.65%` exact `0/1` vs `1/1` `GT` concordance**) |

---

## 2. Resource & Runtime Profiling (`megalodon` Zen 5 vs `bih-hpc` Slurm Compute Nodes vs Reference Tools)

| Benchmark Workload | Platform | Wall-Clock Time | Throughput | Peak RSS (`VmHWM`) | CPU Utilization |
|---|---|---:|---:|---:|---:|
| **`smoke all` (`H1`–`H8` Full Suite)** | `megalodon` (`Ryzen 9 9950X`, `AVX-512`) | **`3.20 s`** | `156.9M keys/s` (`H1`), `196.4M probes/s` (`H2`), `6.33M reads/s` (`H3`), `291.6M frags/s` (`H4`) | **`2.23 GiB` (`2,340,020 KB`)** | `653%` |
| **Cold `GRCh38` (`3.09 Gbp`) + `GENCODE v46` (`254k` tx) + All `9` Tracks (`HG002` `250k` PE)** | `megalodon` (`--low-mem --threads 16`) | **`19.93 s`** (`82.79 s` user CPU; `2.08x` speedup after parallel contig/exon/VRS sweep) | `12,544 frags/s` (end-to-end cold index + all 9 tracks) / `71,003 frags/s` (alignment core) | **`12.45 GiB` (`13,059,096 KB`)** | `436%` |
| **Warm `.pidx` (`PTXC0001` Cached GTF Trailer) + `GRCh38` + `GENCODE v46` + All `9` Tracks (`HG002` `250k` PE)** | `megalodon` (`--low-mem --threads 16`) | **`10.50 s`** (`9.97 s` align+tracks + `0.49 s` prov; `35.56 s` user CPU; **`2.36x` speedup**) | **`25,077 frags/s`** end-to-end across all `9` tracks (`2.21x` the rate of `STAR` on another machine, see below) | **`10.83 GiB` (`11,352,236 KB`)** | `380%` |
| **Warm `.pidx` + `HG002` GIAB VCF (`4.2M` variants) + All `9` Tracks** | `megalodon` (`--low-mem --threads 16`) | **`45.77 s`** | Full 9-track emission + VRS SHA-512 variant linking across `4.2M` GIAB variants | **`13.99 GiB` (`14,669,976 KB`)** | `206%` |
| **Slurm Compute Node `GRCh38` + `GENCODE v46` + `.pidx` + All `9` Tracks** | `bih-hpc` (`srun -c 16 --mem=48G`, `hpc-cpu-73` Xeon E5-2667 v4) | **`36.28 s`** (`34.92 s` align+tracks + `1.28 s` prov; `-32.2%` vs `53.55 s`) | All `9` tracks **100% SHA-256 bit-identical** to `megalodon` (`AVX2` == `AVX-512BW`) | **`10.88 GiB` (`11,410,948 KB`)** | `312%` |
| **`STAR 2.7.11b` (`--quantMode GeneCounts`, 2 tracks only)** | `bih-hpc` (`32` threads) | `724.60 s` index + `23.16 s` align | `10,029 frags/s` (no FRASER/VCF/IR/DoG/BedGraph/QC) | `23.95 GiB` (`sparseD=2`) / `33.8 GiB` (`sparseD=1`) | `1,850%` |
| **`HISAT2 2.2.1` (`hisat2 -p 32`, 1 track only)** | `bih-hpc` (`32` threads) | `903.68 s` index + `7.71 s` align | `32,426 frags/s` (SAM only; no gene/splice/coverage/VCF) | `6.31 GiB` | `1,620%` |

- **Memory:** `PULSAR` `--low-mem` with a warm `.pidx` peaks at `10.83 GiB` across all 9 outputs on `GRCh38` + `GENCODE v46`, `3.1x` less than `STAR` with its default `sparseD=1` index (`33.8 GiB`).
- **Speed:** the `2.21x` ratio divides `STAR` on `bih-hpc` (`23.16 s`, `32` threads) by `PULSAR` on `megalodon` (`10.50 s`, `16` threads), so it is not a comparison of the aligners. On `bih-hpc`, `PULSAR` took `36.28 s` with `16` threads for all 9 outputs, longer than `STAR`'s `23.16 s` alignment with `32` threads for 2 outputs. No run on one machine with equal threads is recorded here.

---

## 3. Scientific Validation Across All Resolved Issues (`#34`, `#35`, `#37`, `#41`, `#42`, `#322`–`#327`)

### 3.1 Short-Read De Novo & Target Genotyping (`--out-vcf`) and `KING-Robust` Kinship (`#322`)
- **Algorithm:** [`ShortReadVcfAccumulator`](file:///home/bernt-popp/development/PULSAR/crates/pulsar-core/src/short_vcf.rs) performs $O(\log M)$ binary-search mate-overlap deduplication (retaining $\max(Q_1, Q_2)$ on concordant overlaps and skipping discordant base calls), terminal splice-junction overhang masking ($\ge 6\text{ bp}$), strand-bias Fisher's exact Phred (`FS <= 30.0`), `ADAR` `A-to-I` / `APOBEC` `C-to-U` tagging, exact diploid genotype likelihoods $L(G \in \{0/0, 0/1, 1/1\})$, and, library-only (no CLI output), `KING-robust` cohort kinship over autosomal target sites (`is_target_site`) that are not tagged as RNA editing.
- **Real-Data Validation on `NIST GIAB HG002` (`NA24385`) Whole-Genome Illumina PE:**
  - Out of `742` de novo SNV calls passing `PASS` (`FS <= 30`, non-editing), **`666 / 742` (`89.76%`)** match NIST GIAB `HG002_GRCh38_v4.2.1` germline truth SNVs (with the remaining `10.24%` enriched for canonical `A>G`/`T>C` `ADAR` RNA editing in lymphoblastoid transcripts).
  - Across the `666` truth-matched germline SNVs, **`657 / 666` (`98.65%`) achieve exact diploid genotype (`0/1` vs `1/1`) agreement** (`387 / 391` = `98.98%` on `0/1` heterozygotes and `270 / 275` = `98.18%` on `1/1` homozygotes).

### 3.2 `FRASER 2.0` Gene-Level Aggregation (`padjustGene`) & Splice Consequence Annotation (`#323`)
> **Library-only:** no command writes these columns; tested on synthetic cohorts.
- **Algorithm:** [`call_fraser2_gene_outliers_from_rows`](file:///home/bernt-popp/development/PULSAR/crates/pulsar-core/src/splicing_gene.rs) maps every tested junction (`split >= 5`, `denom >= 10`) to `GENCODE` genes via an $O(1)$ `FxHashMap` cache, classifies splice consequence (`Annotated`, `ExonSkip`, `NovelDonor`, `NovelAcceptor`, `DeepIntronic`, `ConjoinedReadThrough`, `Intergenic`), computes per-gene `Holm-Bonferroni` minimum $p$-value across $K_{g,s}$ junctions (`gene_holm_min_p`), and applies per-sample `Benjamini-Yekutieli` FDR across tested genes (`padjust_gene`).

### 3.3 `OUTRIDER` Autoencoder-Free Leave-One-Out Expression Outlier Detection (`#324`)
> **Note (2026-12-22):** reached through `pulsar outrider`, not `pulsar align`. The method below is its `--null t` mode; the default is now `--null nb-ae`.
- **Algorithm:** [`detect_cohort_expression_outliers`](file:///home/bernt-popp/development/PULSAR/crates/pulsar-core/src/quant_outrider.rs) filters expressed genes (`90th-percentile TPM >= 1.0`, `>= 25%` samples with `raw_fragments >= 10`), fits $q \in [2, \min(15, \lfloor S/3 \rfloor)]$ latent expression confounders via iterative winsorized SVD (`|z| <= 3`), applies closed-form $O(1)$ leave-one-out hat-matrix downdating $\Delta y_{g,s} = e_{g,s} / (1 - h_s)$ (`h_s = \sum_{k=1}^q u_{s,k}^2`), computes empirical-Bayes shrinkage moderated $t$-statistics ($d_0 = 4.0$), and flags `nmd_mae_coupled` when an expression under-outlier (`z < -2`) coincides with mono-allelic expression (`tMAE`).

### 3.4 Overdispersed `Beta-Binomial` `ASE` Test (`#325`)
- **Algorithm:** [`compute_ase_binomial`](file:///home/bernt-popp/development/PULSAR/crates/pulsar-core/src/quant.rs) replaces naive binomial ASE testing with an exact overdispersed `Beta-Binomial` test ($\mu = 0.5$, technical overdispersion $\rho = 0.005$ via symmetric $O(N)$ log-space recurrence in [`exact_beta_binomial_two_sided_p`](file:///home/bernt-popp/development/PULSAR/crates/pulsar-core/src/stats.rs)), reported in the `ase_*` columns of `--out-counts`. The `is_mae` and `aneva_dot_p` helpers described here earlier were never called by a command and were removed on 2026-12-22.

### 3.5 Inline Intron Coverage (`--out-ir`) & `ARTDeco` 3' `DoG` Read-Through (`--out-dog`) (`#326`)
- **Algorithm:** [`build_chrom_region_targets`](file:///home/bernt-popp/development/PULSAR/crates/pulsar-core/src/coverage_regions.rs) constructs clean $\pm 5\text{ bp}$ splice-trimmed introns with all overlapping sense/antisense exons subtracted (`subtract_sorted_intervals`), plus `4,000 bp` post-TES 3' `DoG` windows minus downstream genes, and sweeps both alongside disjoint exons in a single cache-local linear pass (`accumulate_subinterval_overlaps`).

### 3.6 Short-Read `pair_to_pseudo_long` Phasing, `hom_alt_snps`, & Platform-Calibrated Variant Calling (`#327`, `#34`)
> **Note (2026-11-13):** `pair_to_pseudo_long`, `LearnedVariantModel`/`calibrate_phasing_report` and the paired-end `detect_paired_fusions` were removed as unreachable (`#341`, `#342`); see `results/H9A_phasing_issues.md`. This section is kept as a historical record.
- **Algorithm:** [`pair_to_pseudo_long`](file:///home/bernt-popp/development/PULSAR/crates/pulsar-core/src/phasing.rs) converts concordant paired-end mates into pseudo-long reads (`PSEUDO_LONG_STRANDED = i32::MIN + 1`, `PSEUDO_LONG_UNSTRANDED = i32::MIN`) while [`count_exclusion_reads`](file:///home/bernt-popp/development/PULSAR/crates/pulsar-core/src/phasing_mec.rs) guards unsequenced insert gaps (`!spans.iter().any(|sp| sp.start <= pos && pos < sp.end)`), [`IndexedChrom::hom_alt_snps`](file:///home/bernt-popp/development/PULSAR/crates/pulsar-core/src/aligner.rs) separates `1/1` homozygous ALT variants from `0/1` heterozygous sites, and [`LearnedVariantModel`](file:///home/bernt-popp/development/PULSAR/crates/pulsar-core/src/phasing_model.rs) calibrates indel/homopolymer posteriors across `IlluminaPe`, `PacBioHiFi`, `OntCdna`, and `OntDirectRna`.

### 3.7 Deep-Intronic Cryptic Pseudoexon & Rare `Cis`-Variant Co-Segregation Across `1,243` Real Whole-Genome Samples (`#35`, `#37`, `#41`, `#42`)
> **Library-only, historical numbers:** no command runs this code, and no script or raw output in this repository reproduces the cohort counts or the positive controls below.
- **Algorithm:** [`prioritize_causal_splice_variants`](file:///home/bernt-popp/development/PULSAR/crates/pulsar-core/src/causal_splice.rs) pairs aberrant splice outliers and dual-flank deep-intronic pseudoexons (`detect_dual_flank_pseudoexons`, $25\text{ bp} \le L_{\text{pe}} \le 500\text{ bp}$, reading-frame class such as `FrameshiftNmd` or `InFramePtcNmd`) with rare `VCF` cis-variants (`AF <= 0.02`, including structural `<DEL>`/`<DUP>`/`<INV>`/`<INS>` alleles from [`read_cohort_cis_variants`](file:///home/bernt-popp/development/PULSAR/crates/pulsar-io/src/vcf.rs)), scoring 9-mer 5' donor and 23-mer 3' acceptor PWM log-odds $\Delta S$ and exact hypergeometric carrier co-segregation $P(X \ge k)$.
- **Full-Cohort `bih-hpc` Discovery (`N = 1,243` `GEUVADIS` + `MAGE` + `1kGP` 30x WGS, `6,684,299` Unique Splice Junctions):**
  - Screened `6,684,299` unique splice junctions across `1,243` real human RNA-seq samples on `bih-hpc`, discovering **`3,566` rare deep-intronic pseudoexons**, **`188` one-sided deep-intronic cryptics**, **`999` rare exon-skipping outliers**, and **`54` colocalized rare 30x WGS cis-variants (`AF <= 0.01`, `100%` carrier concordance)**, including `14` de novo cryptic `GT` donor gains (`ERAP1`, `APOL3`, `LAPTM5`, `CHURC1-FNTB`, `ILF3`, `RPL22`, `ASAH1`, `ARPC2`, `COQ2`, `NDUFV1`, `PDK1`, `TSPO`, `CD151`, `MYH9`), `18` extended splice consensus shifts (`ATP6V0E1`, `EIF2D`, `DSTN`, `EXOSC8`, `DNA2`, `H3-3A`, `FHIT`, `ATP5F1C`, `SENP6`, `AIG1`, `ADH5`, `CLIP4`, `CHCHD2`, `THUMPD2`, `LIMD2`, `MX1`, `ANAPC13`), and structural deletion (`<DEL>`) exon-skipping alleles (`HOOK1`, `SLC17A9`).
- **Clinical Rare-Disease Positive Controls (`RNAFirst` `PRJNA1161602` + `SCNM1` + `POMGNT1`):**
  - Recorded `6 / 6` recovery of known pathogenic aberrant splicing and expression outlier mechanisms across `PARK7` (canonical acceptor loss + exon skipping), `MUTYH` (`tMAE` `ALT = 0.895` + under-expression), `P3H1` (intronic retention + NMD drop), `DPYD` (`83 bp` deep-intronic cryptic pseudoexon), `SCNM1` (`48 bp` poison pseudoexon with `TAA` stop codon), and `POMGNT1` (structural `<DEL>` exon skipping).

---

## 4. Adversarial Claude Opus (`claude -p --model opus`) `ponytail-review` & Residual Risk Resolution

Four parallel adversarial `ponytail-review` passes via Claude Opus audited all modified modules (`stats.rs`, `quant.rs`, `splicing.rs`, `splicing_gene.rs`, `quant_outrider.rs`, `causal_splice.rs`, `vcf.rs`, `coverage.rs`, `short_vcf.rs`, `phasing_model.rs`, `qc.rs`, `fusion.rs`, `gtf.rs`, `hugepage.rs`, `index.rs`, `aligner.rs`, `aligner_mate.rs`, `provenance.rs`):

1. **`.pidx` `PTXC0001` Binary GTF Trailer Cache & Provenance Digest Cache (`gtf.rs`, `hugepage.rs`, `pulsar-eval/src/lib.rs`, `provenance.rs`):**
   - Serialized `QuantTranscript` records into the `.pidx` metadata trailer (`PTXC0001` magic + GTF byte-length validation via [`encode_quant_transcripts_meta`](file:///home/bernt-popp/development/PULSAR/crates/pulsar-io/src/gtf.rs) / [`decode_quant_transcripts_meta`](file:///home/bernt-popp/development/PULSAR/crates/pulsar-io/src/gtf.rs) and [`read_pidx_meta_from_file`](file:///home/bernt-popp/development/PULSAR/crates/pulsar-io/src/hugepage.rs)) and reused verified input SHA-256 digests from `<pidx>.prov.json`, cutting warm `.pidx` 9-track wall-clock time from **`24.82 s` to `10.50 s` (`2.36x` speedup)**.
2. **Multiallelic `1/2` SNV Bitplane Encoding (`index.rs`, `aligner.rs`, `aligner_mate.rs`, `vcf.rs`):**
   - Added [`RefAltCacheBlock::set_ref_base`](file:///home/bernt-popp/development/PULSAR/crates/pulsar-core/src/index.rs) and updated [`build_chrom_alt`](file:///home/bernt-popp/development/PULSAR/crates/pulsar-core/src/aligner_mate.rs) and [`try_build_indexed_chroms`](file:///home/bernt-popp/development/PULSAR/crates/pulsar-core/src/aligner.rs) so multiallelic `1/2` heterozygous SNV sites store `ALT1` in the `alt` bitplane and `ALT2` in the `ref` bitplane of `RefAltCacheBlock` (`snp_mask = 1`), giving zero-edit SIMD POPCNT alignment to both `ALT1` and `ALT2` haplotypes while preserving true reference coordinates in `c.ref_seq`.
   - Updated [`parse_cohort_cis_row`](file:///home/bernt-popp/development/PULSAR/crates/pulsar-io/src/vcf.rs) to emit every comma-separated ALT allele with allele-specific `AF` and `1..=N` GT carrier indices.
3. **Statistical, Coverage, & Variant-Calling Hardening (`stats.rs`, `quant_outrider.rs`, `causal_splice.rs`, `coverage.rs`, `short_vcf.rs`, `phasing_model.rs`):**
   - Replaced the discontinuous `k_min > 1_024` normal tail approximation in [`exact_beta_binomial_two_sided_p`](file:///home/bernt-popp/development/PULSAR/crates/pulsar-core/src/stats.rs) with an exact downward recurrence starting at `k_min` (guarded by `r < 1.0 / 3.0` for unimodal symmetry).
   - Fixed the leave-one-out Studentized residual denominator in [`detect_cohort_expression_outliers`](file:///home/bernt-popp/development/PULSAR/crates/pulsar-core/src/quant_outrider.rs) to $\text{SE}_{\text{del}} = \sqrt{s_{\text{mod}}^2 / (1 - h_s)}$ and stored compact `Copy` tuples prior to BH filtering.
   - Annotated sense-strand junction priority in [`GeneQuantIndex::lookup_junc_stranded`](file:///home/bernt-popp/development/PULSAR/crates/pulsar-core/src/quant.rs), used `annotated_donors`/`annotated_acceptors` with `partition_point` binary search in [`causal_splice.rs`](file:///home/bernt-popp/development/PULSAR/crates/pulsar-core/src/causal_splice.rs), deduplicated overlapping inward mate spans in [`CoverageAccumulator::record_mates`](file:///home/bernt-popp/development/PULSAR/crates/pulsar-core/src/coverage.rs), set `QUAL = PL(0/0)` in [`format_short_read_vcf`](file:///home/bernt-popp/development/PULSAR/crates/pulsar-core/src/short_vcf.rs), and guarded indel-containing mates in [`merge_same_chrom_mates`](file:///home/bernt-popp/development/PULSAR/crates/pulsar-core/src/phasing_model.rs).

# Changelog

All notable releases of `pulsar` are summarized here. For detailed output-changing diffs and biological rationale, see [`docs/intended-divergences.md`](docs/intended-divergences.md).

## [0.30.1] — 2027-01-02

The output of pulsar does not change. Results from v0.30.0 stay valid and can be used together with new ones.

- **Downloads:** releases no longer include an `avx512` build. On Cascade Lake, the `avx512` build of v0.29.0 was `6-7%` slower than `generic`; newer CPUs were not measured. Use `avx2` or `generic`.
- **Benchmark:** the SNV precision limit of `smoke h9` (`H9A`, ONT direct RNA) was tuned on its own test reads. It is now the precision of `minimap2 + bcftools` on the same reads, and `scripts/cluster/h9a_hg001_gate.py` checks independent HG001 reads before each release. See [`results/H9A_dRNA_preset.md`](results/H9A_dRNA_preset.md#the-gate).

## [0.30.0] — 2027-01-01

- **Overall** ([`results/v030_release_validation.md`](results/v030_release_validation.md)): wall time on full HG002 data against v0.29.0 `-20%` to `-23%` (Illumina, 107M pairs), `-39%` (Kinnex, 5M reads) and `-39%` (ONT direct RNA, 7M reads), all changes below included. SNV F1 is higher on all eight data sets and at every depth.
- **Files in STAR's formats (opt-in):** `--out-star-counts` (`ReadsPerGene.out.tab` with all three strand columns), `--out-star-log` (`Log.final.out`) and `--mapq-unique 255`. Default output does not change. See [`docs/compatibility.md`](docs/compatibility.md).
- **Short-read SNVs (OUTPUT-CHANGING):** the outermost aligned base at each end of a read no longer counts as evidence. At `DP >= 4`, false SNVs fall by `23%` on HG002 and `44%` on held-out HG001. The cost is `0.7%` and `1.3%` of the true SNVs, and a slightly lower `DP` and `AD`, also at `--vcf` sites and with `--ase-from-calls`. See [`docs/intended-divergences.md`](docs/intended-divergences.md#v0300).
- **Short reads (OUTPUT-CHANGING):** a second copy of a gene is now found when one copy has many isoforms. On 2 million simulated pairs, ties reported as unique fell from 7,058 to 390 mates and wrong places with `MAPQ` 60 from 1,159 to 655.
- **Gene copies in `splice-screen` (OUTPUT-CHANGING):** junctions of near-identical genes are pooled once for the cohort, not per sample in `align`. In 30 simulated samples, 20 junctions switched between copies, now none. `--out-fraser` has a new last column `paralog_group`. Run `align` again for the whole cohort: mixing tables of old and new versions can cause false events.
- **Long-read SNV calls (OUTPUT-CHANGING):** more SNVs at low depth with `hifi`, homozygous sites with a few deviating reads are no longer missing, and `--call-preset sensitive` no longer passes RNA-editing sites because of weak links. SNV F1 at `DP >= 4`, default preset: HG002 Kinnex 0.752 → 0.759, HG001 Iso-Seq 0.735 → 0.743, HG005 MAS-seq 0.742 → 0.751, HG004 ONT dRNA 0.544 → 0.550. See [`docs/intended-divergences.md`](docs/intended-divergences.md#v0300).
- **Long-read junctions (OUTPUT-CHANGING):** a novel `GT-AG` junction that its only read matches exactly is no longer moved to a known site, skipped annotated exons are put back, and an exact gene copy wins over a diverged annotated one. False junctions on simulated reads fall by 6-10% (HiFi), 12-18% (ONT cDNA) and 12-18% (ONT direct RNA). See [`docs/intended-divergences.md`](docs/intended-divergences.md#v0300).
- **VCF header (OUTPUT-CHANGING):** the `LowGQ` line of `--out-vcf` names the limit of the run instead of always 20. Files written with the default limit do not change.
- **`hifi` settings:** `phasing.min_hom_depth = 8` is no longer silently read as 5. The default of 5 is now part of the written configuration, which changes its checksum.
- **Release binaries** now need only glibc 2.28 (RHEL/Rocky 8, Debian 10, Ubuntu 20.04) instead of 2.34 (x86-64) or 2.39 (aarch64), and no longer print `weak version GLIBC_2.39 not found` on older systems. On Intel Skylake to Cascade Lake, the `generic` build uses `4-6%` less CPU than in v0.29.0 (`1M` Illumina pairs, `500k` Kinnex and ONT direct RNA reads; same output).
- **Faster BAM output:** the sorted parts of a BAM are merged on all threads, and unmapped records are kept uncompressed on disk. Wall time on full HG002: `1016 s -> 937 s` (Illumina, 107M pairs) and `402 s -> 387 s` (ONT direct RNA, 7M reads). Same output; unmapped `2×150` pairs need about three times the temporary disk space (`0.64 GB` per million pairs).
- **Speed, same output:** wall time on full HG002 at 16 threads (mean of 2 runs) `-15.8%` for Illumina (1,171 to 986 s), `-14.6%` for Kinnex (362 to 309 s) and `-14.8%` for ONT direct RNA (435 to 370 s), measured with two runs side by side on one node. User CPU falls by 15.0% and 17.4%, and stays the same for ONT.
- **Long-read memory, same output:** peak memory 12.6 to 9.4 GB (Kinnex) and 12.7 to 10.3 GB (ONT direct RNA). Packed reads wait in a temporary file, 0.5 byte per base; see [Files and safety checks](docs/cli-guide.md#files-and-safety-checks).
- **Long-read speed, same output:** read bases are packed with a lookup table and stored next to the alignment, and spill files and indel events are handled in parallel. Wall time on full HG002, on top of the changes above: `-22.9%` for Kinnex and `-18.5%` for ONT direct RNA (mean of 2 runs). With a small genome and reads of 30 kb or more, peak memory rises by 10-25%.
- **Input check:** `align` and `bench` refuse a read file that is given twice. R1 given as R2 left no concordant pair, and a repeated file doubled the counts, both without a message.
- **Incomplete sets:** a rerun that fails while it replaces its files leaves an empty `<out>.prov.json`. Before, the old one stayed next to a mix of old and new files. See the [command-line guide](docs/cli-guide.md#files-and-safety-checks).
- **Help:** `--help` lists every option of each command, among them `--out-sj`, `--tmp-dir`, `--gene-panel` and `--samplesheet` (`#426`).
- **Benchmark correction:** the GIAB ONT direct RNA file labelled HG002 GM24385 appears to hold HG004 reads: its genotypes match HG004, not HG002. All earlier accuracy numbers for it, also those below, used the wrong truth. Against HG004, SNP F1 of v0.29.0 at `DP >= 15` is 0.662 (`minimap2 + bcftools`: 0.628), not 0.393. Alignments and calls do not change. See [`results/giab_ont_labels.md`](results/giab_ont_labels.md).
- **H9A benchmark:** `smoke h9` now pools three files that are all HG002 and calls them as `--preset ont-drna` does. On v0.29.0, this raises its SNV precision from 0.244 to 0.627, still below the gate of 0.80 ([details](results/H9A_dRNA_preset.md)). `data_manifest.toml` has a new entry, `hg004_gm24143_ont_drna`, which must be downloaded for it: a full run now stops if one of the three files is missing, instead of scoring the others.

## [0.29.0] — 2026-12-31

- **Speed and memory** ([`results/v029_audit.md`](results/v029_audit.md)): user CPU on HG002 data `-11%` (Illumina, 107M pairs), `-17%` (Kinnex, 5M reads) and `-2%` (ONT direct RNA, 7M reads), all fixes below included. The GRCh38 index build needs 8.3 GB instead of 12.0 GB. The AVX2 genome scan is now chosen at run time, so default builds use it.
- **Long reads (OUTPUT-CHANGING):** fewer missed and false junctions, exons kept at noisy read ends, honest `MAPQ` for tandem gene copies, better variant calls, and supplementary records with a real `CIGAR` and `NM`. On full HG002 Kinnex at `DP >= 4`, true indels rise by 19% and false SNVs fall by 27%.
- **Fusions (OUTPUT-CHANGING):** the 5' partner comes first, and a same-strand step of up to 250 kb is no longer a long-read fusion.
- **Short reads (OUTPUT-CHANGING):** micro-exons next to novel junctions, `XS`, no false SNVs inside `1/1` deletions, and the insert size of overlapping mates.
- **Cohorts (OUTPUT-CHANGING):** `splice-screen` and `outrider` no longer depend on the order of the samples and refuse one table under two names. `outrider` adds up a `gene_id` found on two contigs.
- **Files:** a new BAM without `--write-bai` removes the outdated index of the BAM it replaces, and several input checks were added. See [`docs/intended-divergences.md`](docs/intended-divergences.md#v0290).

## [0.28.0] — 2026-12-30

- **ONT direct RNA variant calling & phasing breakthrough (`#420`):**
  - Decoupled Li (2011) 2-bit Q-bin genotype likelihoods from phasing, replaced blunt hom-depth walls (`min_hom_depth = 8`, `transition DP >= 18`) with Q-weighted likelihoods, kept raw counts for `r²`/`edge_ok`/`ASE-skew` in `phasing_mec` (QUAL breaks ties/orientation only), and guarded `RNA_EDIT` reclassification behind motif/cluster evidence (`ont-drna` only; `hifi`, `ont-cdna`, and `sr` byte-identical).
  - Cascade Lake verified: held-out `HG001` dRNA `150k` (`DP >= 4`) **`545` TP / `52.6%` Prec / `0.283` F1** (beating `minimap2 + bcftools` `487 / 26.1% / 0.211`), Indel FP `85`; full `HG002` `7.01M` dRNA `DP >= 15` SNP F1 **`0.268 -> 0.393`** (Prec `42.0%`), `DP >= 4` F1 **`0.205 -> 0.331`**, `408` phased pairs (`+48%`, `0.25%` switch err), `16T == 3T` byte-identical.
- **Short-read splice-adjacent indels (`#421`):**
  - Re-landed interval `is_interval_near_sj`, clean-flank non-`3n` deletion margin, and non-alt-splice 1-bp insertion waiver (`is_alt_splice_ins`) with Tier-0.5 + 288-deletion Adv-1 regression suites.
  - Cascade Lake verified: `$PULSAR_GATE` `CTRL_02` **`4,927` TP / `1,485` FP / `0.7684` Prec**; `HG002` `107.4M` PE 3-BED `hap.py` **`0` TP loss** and **`-35` to `-43` Indel FPs** across all 3 BEDs.
- **Bit-exact AVX2 `i16x16` banded NW (`#419.2`), `MaxThr <= 21`, and hardware SHA-256:**
  - AVX2 `i16x16` banded NW + `free_end_rows` (`rows + cols <= 7,500`, `NON_EVAL_ZMM = 0`, `220,000` scalar parity fuzz pairs with `0` diffs): Cascade Lake `HG002` Kinnex `500k` **`-18.85%` CPU** (`-11.23%` wall) and ONT dRNA `500k` **`-11.99%` CPU** (`-6.17%` wall), 100% SHA-256 byte-identical.
  - Eliminated warm-cache `MaxThr = 24 -> 21` overlap via `PreDigestGuard` and cut `Sha256Writer` stall **`7,462 ms -> 89.7 ms` (`-98.8%`)** using `sha2` hardware acceleration.
- **Config-driven `README.md` benchmarks & simulated comparator suite ([`results/v028_capability_benchmarks.md`](results/v028_capability_benchmarks.md)):**
  - Added [`docs/benchmarks/benchmarks.toml`](docs/benchmarks/benchmarks.toml) + [`scripts/render_readme_benchmarks.py`](scripts/render_readme_benchmarks.py) (CI-enforced) and full Cascade Lake simulated comparator benchmarks (`splice-screen` `216.7×` faster than `FRASER 2.6.1`, `outrider --panel` vs `R OUTRIDER 1.28.1`, `--out-counts` vs `STAR`/`featureCounts`, fusions, ASJ/ASE).

## [0.27.0] — 2026-12-30

- **Short-read throughput & spill-merge wins (Cascade Lake verified, [`results/v027_cluster_sr_validation.md`](results/v027_cluster_sr_validation.md)):**
  - Word-level overhang rescue (`P1.1`): `HG002` `107.4M` PE **`-10.15%` user CPU** (`16,238.34 s -> 14,589.89 s`), **`-17.53%` wall** (`21:13.05 -> 17:29.93`), and `perf cycles:u` **`-10.30%`**.
  - Parallel BAM spill-merge (`P1.2`): `sr_full10m_vcf` **`-18.95%` wall** (`2:02 -> 1:39`) and `10.58 GiB` peak RSS (`MaxThr = 24`, unchanged from `v0.26.0`).
- **Additive outputs & interop:**
  - Short-read `--out-sj` (`STAR`-compatible `SJ.out.tab`): verified on `HG002` `107.4M` PE with **`100%` motif and annotation agreement**, unique-count **Spearman `0.9881`**, **`99.94%` strand agreement** (`176 / 286,620` non-canonical/`AT-AC` diffs), `STAR --sjdbFileChrStartEnd` ingest PASS, and `1T == 4T` determinism.
  - `--include-zero-genes` for gene count tables, long-read `--out-counts`/`--out-fraser`/`--out-qc`, `FusionRow` trailing `split_reads` and `discordant_pairs` columns, and opt-in `pulsar splice-screen --gene-panel <bed>` out-of-sample low-coverage screening.
- **Cohort & alignment correctness:**
  - `pulsar outrider`: default FDR adjustment changed to Benjamini–Yekutieli (`--fdr-method by`, opt-in `--fdr-method bh`), gene-ID sorting, `raw_count`/`expected_count` columns, `--panel`, `--samplesheet`, and mixed-protocol cohort guard.
  - Verify-path `!is_acgt` mask backport (`P3.5`) fixing `ALT2` `C->A` scoring at `1/2` sites next to `N`/IUPAC runs.
- **Release polish:** Lowercase `pulsar` naming normalized across CLI, documentation, and companion `pulsar-sim`; public-release documentation rewrite, sanitized paths, complete `Cargo.toml` metadata, and GitHub issue/PR templates.
- **Experimental changes reverted before release:**
  - Short-read splice-adjacent indel margin change (`P3.1`, `#421`) was reverted after failing the Cascade Lake `$PULSAR_GATE` `CTRL_02` gate (`4,809 TP / 1,600 FP` vs `>= 4,926 / <= 1,485`) and `-1` `HG002` Indel TP across all 3 `hap.py` BEDs ([`results/v027_cluster_sr_validation.md`](results/v027_cluster_sr_validation.md)).
  - `ont-drna` 2-bit QUAL weighting (`P3.2`, `#420`) was reverted after failing the held-out `HG001` dRNA `150k` gate (`TP 207 < 226`, `+3.36 pp < +5.00 pp` vs Arm 3) and `HG002` `7.01M` dRNA F1 gate (`0.2826 < 0.35`) ([`results/v027_cluster_lr_403.md`](results/v027_cluster_lr_403.md)).

## [0.26.0] — 2026-12-29

- `pulsar align` (`--preset sr`, `ont-cdna`, `ont-drna`, `hifi`): full-depth `GIAB HG002` validation across Illumina PE, PacBio Kinnex, and ONT direct RNA.
- ONT direct RNA homopolymer indel filtering (`-98.5%` indel false positives vs `v0.25.0`), strand-aware splice scoring, and splice-site SNV/indel calibration (`--call-preset balanced|sensitive|strict`).
- `pulsar splice-screen`: opt-in `--gtf` gene-level aggregation and `SMN1`/`SMN2` paralog cohort validation (`6/6` cases at Rank 1–2, `0` control FPs).
- Native `.bai` writing (`--write-bai`) and streaming coordinate-sorted BGZF `.bam` output.

## [0.25.0] — 2026-12-29

- Long-read phasing (`--out-phased-vcf`) with `HP`/`PS` BAM tags and RNA-editing (`RNA_EDIT`) annotation.
- Inline RNA fusion detection (`--out-fusions`) and allele-specific splicing (`--out-asj`).
- Improved short-read and long-read memory efficiency (`~12.5 GiB` peak RSS on full-depth human RNA-seq).

## [0.24.0] — 2026-12-03

- Sparse VCF alt index (`-54%` RSS), `FlatSeqStore`, streamed `bb-ae` cohort null model, SR/LR indels, `RNA_EDIT` filter, and Tier-0 deterministic golden gate (`1T == 4T`).

## [0.23.0] — 2026-11-18

- Long-read `ont-cdna`, `ont-drna`, and `hifi` presets with banded SIMD Needleman–Wunsch / spliced alignment.
- Gene/exon quantification (`--out-counts`, `--out-exon-counts`), intron retention (`--out-ir`), and DoG readthrough (`--out-dog`).

## [0.22.0] — 2026-11-17

- `.pidx` v3 dense index with per-section CRC-32 checksums and FASTA/GTF digests.
- Zero-BAM cohort outlier commands (`pulsar splice-screen`, `pulsar outrider`).

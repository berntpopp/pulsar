# Changelog

All notable releases of `pulsar` are summarized here. For detailed output-changing diffs and biological rationale, see [`docs/intended-divergences.md`](docs/intended-divergences.md).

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

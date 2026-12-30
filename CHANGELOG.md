# Changelog

All notable releases of `pulsar` are summarized here. For detailed output-changing diffs and biological rationale, see [`docs/intended-divergences.md`](docs/intended-divergences.md).

## Unreleased

- Lowercase `pulsar` naming normalized across CLI, documentation, and companion `pulsar-sim`.
- Public-release documentation rewrite, sanitized cluster/result paths, complete `Cargo.toml` metadata, and GitHub issue/PR templates.
- `pulsar outrider`: default FDR adjustment changed to Benjamini–Yekutieli (`--fdr by`, opt-in `--fdr bh`) and shared-matrix parity improvements.
- Splice-boundary indel recovery, direct-RNA homopolymer indel suppression, and poly-N / strand-aware alignment fixes.
- Experimental `ont-drna` 2-bit QUAL weighting (`P3.2`, `#420`) was evaluated on Cascade Lake and reverted before release after failing the held-out `HG001` dRNA `150k` gate (`TP 207 < 226`, `+3.36 pp < +5.00 pp` vs Arm 3) and `HG002` `7.01M` dRNA F1 gate (`0.2826 < 0.35`) (see [`results/v027_cluster_lr_403.md`](results/v027_cluster_lr_403.md)).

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

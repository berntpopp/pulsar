pulsar v0.22.0 adds fusion calling for short and long reads, an NB-autoencoder expression-outlier caller (now the default), strand- and ambiguity-aware gene counts, VCF-free gene ASE, and junction-recall fixes. Long reads get about 30 % faster. Results are now byte-identical across CPU types.

## Behaviour changes
- **`pulsar outrider` defaults to `--null nb-ae`.** The encoding dimension is chosen automatically when `--latent-q` is not given, and it is written to `<out>.latent_q.tsv`. Output changes relative to v0.21. `--null t` keeps the v0.21 caller with its `n/5` default `q`.
- **`align.junction_exact_annot` is on by default** (short reads, #365). Short-read junctions change slightly. Turn it off with `junction_exact_annot = false` in `--config` or with `PULSAR_JUNCTION_EXACT_ANNOT=0`. `<out>.config.toml` now always records the setting, so the config hash changes for default runs.
- **`.pidx` gains a trailer** that stores the `@SQ` GA4GH digests (#371c). Older indexes still load, and their digests are computed as before.
- **Last-bit float changes** in `splice-screen --all` and `outrider` p-values vs v0.21. These come from the switch to pure-Rust `libm`, described below.
- Every other new option is opt-in and leaves the output unchanged when not set: `junction_neutral_rank`, `--ase-overlap`, `--ase-from-calls`, `--library-strand`, `--count-ambiguous`, `--count-multimappers`, `--out-fusions` and `splice-screen --all`.

## New
- **Fusions (#364):** `align --out-fusions <tsv> [--fusion-min-reads N]` for long reads (split reads, plus `SA:Z` and supplementary records in the SAM) and short reads (split reads plus discordant pairs). The filters drop mitochondrial partners, require genes at both breakpoints when `--gtf` is given, and reject paralogs and repeats. Orientation twins are merged, and the TSV has `gene_a`/`gene_b` columns.
- **Outrider (#367):** `--null nb-ae` adds a count-scale NB autoencoder mean with an ML `theta` (Brechtmann 2018). The automatic `q` is a Gavish-Donoho start plus an injected-outlier search: mean AUPRC regret is 0.0018 vs 0.024 for `n/5`. `--fdr-method bh|by` is also new.
- **Gene counts (#368):** `--library-strand none|forward|reverse`, `--count-ambiguous assign|drop` and `--count-multimappers all|unique`.
- **Gene ASE (#370):** `--ase-overlap best|all`, and `--ase-from-calls`, which uses the inline genotyper's `0/1` SNVs as sites when no `--vcf` is given. Sites with an editing pattern are dropped.
- **Junction switches (#365):** `junction_exact_annot` for short reads (now on by default) and `junction_neutral_rank` for long reads (opt-in). Each is set in TOML as `align.<key>` or with the env variable `PULSAR_<KEY>=0|1`.
- **`splice-screen --all` (#366):** writes every tested cell with `p_value`/`padj_fdr`. It is streamed in sample batches, and an `-o` ending in `.gz` is gzip-compressed.

## Performance
- **Long reads (#369):** wall −30 %, CPU −32–35 %, peak RSS −19–25 %, with byte-identical output. Read IDs and quals are spilled, reads are phased in place, and the banded NW row uses AVX2.
- **`splice-screen --all`:** peak memory at N = 100 drops from 56 to 9.6 GB.
- **Outrider `nb-ae`:** the dispersion fit is faster, and `map_t_df` is faster and bit-exact.

## Robustness (#371)
- Long-read SAM, fusion TSVs and splice-screen outputs are written as `.partial` and renamed into place.
- FASTQ reader threads are spawned fallibly, so a failure is reported as an error.
- `@SQ` digests are stored in the `.pidx` through a backward-compatible trailer.

## Determinism
- `exp`, `ln` and the other transcendental functions now come from the pure-Rust `libm` crate instead of glibc, which picks FMA or non-FMA code per CPU at run time. One binary now gives byte-identical results on Ivy Bridge, Broadwell and Cascade Lake.

## B7 gates (release candidate rc2 `84fcafe`, recommended arm; `results/v022_b7.md`)
| # | gate | v0.21 | v0.22 | verdict |
|---|---|---|---|---|
| 1 | annotated junction F1 (SR / dRNA / cDNA / HiFi) | 0.992 / 0.995 / 0.978 / 0.993 | 0.992 / 0.995 / 0.979 / 0.994 | PASS |
| 2 | hidden-isoform recall | SR 0.862 | SR 0.869 (LR up 1.4–2.0 pp) | PASS |
| 3 | splicing AUPRC, `--all` (FRASER 0.124, bar 0.074) | 0.071 FAIL | 0.080 | PASS |
| 4 | expression AUPRC (OUTRIDER 0.250) | 0.190 FAIL | 0.264 | PASS |
| 5 | DE TPR / FDR ≤ 0.075 | 0.613 / 0.274 | 0.586 / 0.156 | FAIL (every tool fails the FDR bound) |
| 6 | ASE panel arm | PASS | 0.917 / 0.750 / 0.583 / 0.844 | PASS |
| 7 | fusion recall, SR (Arriba 1.000) | 0.000 | 0.944 | PASS |
| 7 | fusion recall, HiFi | 0.000 | 1.000 (27/27, precision 0.405) vs CTAT-LR-Fusion 0.815 (precision 0.058) | PASS |
| 8 | SR CPU-h per sample (STAR pipeline 8.72) | 1.647 | 1.908 | PASS |
| 9 | determinism, 2 runs x 2 samples, all platforms | — | all identical | PASS |

- The SR CPU-h increase is node mix. On one exclusive Broadwell node, rc2 costs +0.5 % CPU vs v0.21 with the same flags and +1.9 % with the recommended flags.
- The rc2 HiFi run lost a 360-read RPS27 fusion on CASE_12 under `junction_neutral_rank`. `d44122d` fixes it by keeping annotation-aware ranking for the fusion-partner re-alignment. A rerun of all 24 HiFi samples gives recall 1.000 (27/27) at precision 0.405.
- Gate 4 was scored at `--latent-q 7`. The automatic choice also picks q = 7 on the 100-sample cohort, so the AUPRC is the same (0.264).

## Gates
- `scripts/check.sh release`: 418 tests, 93.8 % line coverage.

Details: `results/v0.22_outrider_qsel.md`, `results/v022_fusion_precision.md`, `results/v022_b7.md` (branch `results/v022-b7`).

### Long-read fusions vs CTAT-LR-Fusion (added after release)

B7 CASE samples, truth fusions with ≥ 3 reads, pulsar at `--fusion-min-reads 2`:

| platform | pulsar recall / precision / calls per sample | CTAT-LR-Fusion recall / precision / calls per sample |
|---|---|---|
| HiFi | 1.000 / 0.405 / 6.2 | 0.815 / 0.058 / 40.2 |
| ONT dRNA | 1.000 / 0.561 / 4.8 | 0.862 / 0.070 / 38.1 |
| ONT cDNA | 1.000 / 0.238 / 10.2 | 0.857 / 0.115 / 21.8 |

pulsar's fusion calling adds 0–1 % CPU to `align --long`. CTAT-LR-Fusion takes 1.9–8.3 CPU-h and about 15 GiB per sample, plus a one-off 290 CPU-h index build.


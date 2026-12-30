# `pulsar outrider` vs OUTRIDER: literature scan and ranked experiments (#367)

Date 2026-11-16. Research only, no code changed. Baseline: pulsar rdu counts with `--null nb-ml-guard`, q=7. Precision 0.880 (102 FP), AUPRC 0.245, recall 0.147. OUTRIDER 1.28.1 has precision 0.927 (56 FP), AUPRC 0.250, recall 0.140. All at "FDR 0.1" (issue #367).

## Key finding: the precision comparison is not like-for-like

- **OUTRIDER's `padjust` is Benjamini-Yekutieli, not BH.** `computePvalues(..., method = "BY")` is the default. `OUTRIDER()` calls it, and `scripts/cluster/b7/comp/outrider.R` keeps that default. Brechtmann 2018 chose BY because it "holds under positive dependence". OutSingle and PROTRIDER also use BY.
  - BY at level α equals BH at α / H_m, where H_m = Σ1/i ≈ ln m + 0.58. That is about 10 for m ≈ 10–15k genes per sample.
  - So OUTRIDER's "FDR 0.1" is roughly BH at 0.01, while pulsar uses per-sample BH (`benjamini_hochberg_fdr`, `quant_outrider.rs:166`). The B7 scorer (`b7lib.outlier_metrics`) thresholds each tool's own `padj` at 0.1.
  - The precision gate therefore compares pulsar at about 10x OUTRIDER's nominal stringency.
- **Calibration read.** pulsar's observed FDP is 0.12 at nominal BH 0.1, which is close to calibrated. OUTRIDER's FDP is 0.073 at an effective BH level of about 0.01, which is about 7x anti-conservative in its nominal terms (caveat: unlabelled real signal in the truth set).
- **AUPRC is the like-for-like number.** It is unaffected by the adjustment method, and there the gap is 0.005.
- `stats::benjamini_yekutieli_fdr` already exists (`stats.rs:148`, used by `splicing_gene.rs`).
- **The gene universes also differ.** OUTRIDER keeps genes with FPKM > 1 in ≥ 5 % of samples. pulsar keeps genes with median count ≥ 10. A different tested set changes both the BH denominator and how many low-count genes get tested.

## Is OUTRIDER beaten by anything newer?

Not convincingly on calibrated calls.

- **OutSingle** (Salkovic 2023, *Bioinformatics* 39:btad142, doi:10.1093/bioinformatics/btad142). Log-normal model, z-scores, SVD with the Gavish-Donoho OHT, normal p-values, BY.
  - Claims to beat OUTRIDER-AE on 16 of 18 injected sets. Examples (Tables 1–2): Kremer z=6 AUPRC 0.39 vs 0.21; Murdock z=6 0.45 vs 0.30.
  - But the outliers were injected with its own log-normal model. With NB-injected outliers on GTEx skin, saseR found OutSingle ≈ OUTRIDER-AE ≈ saseR.
- **saseR** (Segers et al., *Genome Biol* 2026 27:103, doi:10.1186/s13059-026-03973-8; preprint doi:10.1101/2023.06.29.547014). Aberrant expression accuracy is on par with OUTRIDER-AE (Fig. 3) at a fraction of the runtime. It is clearly better only for splicing.
- **AXOLOTL** (Xu et al., *Bioinformatics* 2026 42:btag255, doi:10.1093/bioinformatics/btag255). A coexpression-deviation plus LOF score stacked on OUTRIDER and OutSingle outputs. It wins on Kremer and on non-stranded Pfib data at n = 60–100, but loses to OUTRIDER on stranded Pfibss269 at n = 60/100. It has no p-values or FDR.
- **ABEILLE** (*Bioinformatics* 2022 38:4754) beats OUTRIDER only at n < 60.

**Realistic "beyond OUTRIDER" target:** AUPRC ≥ 0.25 and BY precision ≥ OUTRIDER's, with recall above 0.14. Pure `nb-ml` already reaches recall 0.21 at AUPRC 0.244; its problem is an anti-conservative up-tail (idea 3).

## Ranked table

| # | Idea | Pipeline change | Evidence | Low-count FP effect | Compute | Size | Risk |
|---|---|---|---|---|---|---|---|
| 1 | **Like-for-like FDR (BY option + rescore)** | `--fdr-method bh\|by` at `quant_outrider.rs:166` | OUTRIDER `computePvalues` default `method="BY"`; Brechtmann 2018 *AJHG* 103:907 (doi:10.1016/j.ajhg.2018.10.025); Benjamini & Yekutieli 2001 *Ann Stat* 29:1165 | Large. Cuts calls about 10x in stringency, mostly marginal low-count ones | 0 | ~10 lines (helper exists) | None. Scoring only changes |
| 2 | **Same gene universe / independent filter** | Score on the intersection of tested genes; sweep `--min-median-count` {10, 20, 50}; optional FPKM>1-in-5 % filter | Brechtmann 2018 Methods (FPKM>1 in 5 %); Bourgon 2010 *PNAS* doi:10.1073/pnas.0914005107 | Medium–large. 257 of 348 original FPs were at mean < 200 | 0 | 0–20 lines | Loses truth outliers in low genes (recall) |
| 3 | **Count-scale NB GLM mean (saseR/RUVr-style)** | Replace `sf·(2^pred−1)` and the `c` rescale with per-gene NB IRLS on [1, latent factors], offset log sf. Factors from SVD of deviance residuals (or current ones). Then NB p, guarded or alone | Segers 2026 (estimating equations + RUVr, ≈ OUTRIDER-AE); Townes 2019 *Genome Biol* 20:295 (GLM-PCA / deviance residuals, doi:10.1186/s13059-019-1861-6) | Medium. Removes back-transform mean bias, the probable cause of nb-ml's 3x up-tail excess. Could keep nb-ml recall (0.21) at guard precision | IRLS 15k × ~10 iters × n(q+1)²: seconds in-sample, ~1 min with LOO | ~200 lines | Medium. New fitter; LOO vs in-sample choice |
| 4 | **Robust, shrunk dispersion** | θ: (a) mask cells with first-pass p < 1e-3 (or Cook's D) and refit once; (b) MAP shrink log θ toward a mean–dispersion trend | Love 2014 *Genome Biol* 15:550 (doi:10.1186/s13059-014-0550-8, shrinkage + Cook's); Robinson & Smyth 2007 *Biostatistics*; Hafemeister & Satija 2019 *Genome Biol* 20:296 (doi:10.1186/s13059-019-1874-1); Candès 2011 *JACM* (robust PCA) | Medium at mean < 50, where per-gene ML θ is noisiest | +1 θ pass (~10 s) | ~80 lines | Shrinkage toward the trend can under-disperse hypervariable genes. Needs a guard |
| 5 | **q by Gavish-Donoho OHT** | `choose_latent_q`: count singular values of the gene-standardised log matrix > ω(β)·σ_med, with ω(β) ≈ 0.56β³ − 0.95β² + 1.82β + 1.43 | Gavish & Donoho 2014 *IEEE TIT* 60:5040 (doi:10.1109/TIT.2014.2323359); OUTRIDER ≥ 1.21 / DROP default (`estimateBestQ`, picked q=7 here); OutSingle; saseR default | Small. The q sweep is flat (±0.007 AUPRC), but q=7 ≥ q=20 | Negligible | ~40 lines | Low. Replaces the n/5 magic number |
| 6 | Per-gene t scale with common df = median per-gene df | `outrider_null` | PROTRIDER (bioRxiv doi:10.1101/2025.02.01.636024, Fig. 2: t beats Gaussian; median df) | Small. Strata already approximate this | Small | ~60 lines | Low |
| 7 | Effect-size floor (TREAT) | Test \|lfc\| > τ instead of 0 | McCarthy & Smyth 2009 *Bioinformatics* doi:10.1093/bioinformatics/btp053 | Small. FPs are mostly lfc ≈ 3 up-calls | 0 | ~20 lines | Lowers recall of modest outliers |
| 8 | Two-pass aberrant-sample exclusion | Drop samples with > 0.1 % outliers from the factor and θ fit | Brechtmann 2018 (0.1 % rule); Yépez 2021 *Nat Protoc* 16:1276 (doi:10.1038/s41596-020-00462-5) | Small on B7, which has no aberrant samples injected | ×2 | ~30 lines | Low |
| 9 | Coexpression-deviation rescoring (AXOLOTL) | Post-hoc rank feature | Xu 2026 | Unknown. Ranking only, no FDR | Medium | Large | High (not a test) |
| — | Not recommended | PEER (Stegle 2012) and NB autoencoder (slow, no gain over PCA/RUVr per saseR); pure NB-ML (precision 0.66) | | | | | |

## Top 5 experiments on existing B7 outputs

Use `$SCR/b7/analysis/outrider_q/`, rdu counts, the `analyse_nbml.py` scorer, and FDR 0.1 unless noted.

1. **BY rescore (no rebuild).**
   - Recompute per-sample BY from the `p_value` column of `qf3` rdu `nb-ml-guard` q7/q20, `t`, and `nb-ml`.
   - Recompute per-sample BH from OUTRIDER `results_all.tsv` `pValue`.
   - Report a 2×2 table (tool × adjustment), plus precision at OUTRIDER's recall (0.140) and at matched call count (769).
   - **Gate:** pulsar BY precision ≥ 0.927. Then add `--fdr-method` and decide whether the B7 gate should be BY-vs-BY.
2. **Gene universe.**
   - Restrict both tools to the intersection of tested (sample, gene) keys and rescore idea 1's table.
   - Then rerun `pulsar outrider --min-median-count {20, 50}` with `nb-ml-guard` q7.
   - Report the FP split by mean bin (< 50, 50–200).
3. **NB GLM mean.**
   - Prototype per-gene IRLS NB with offsets log sf and the current LOO factor scores as covariates.
   - Score `--null nb-glm` and `nb-glm-guard` at q7/q20.
   - **Diagnostics:** P(p < 1e-3) up vs down on the null cells (target ratio ≈ 1; now 3x), recall, AUPRC.
   - **Gate:** AUPRC ≥ 0.250 and BH precision ≥ 0.88 with recall ≥ 0.17.
4. **Robust/shrunk θ.**
   - On top of the best of `nb-ml` / `nb-glm`: (a) refit θ excluding cells with first-pass p < 1e-3; (b) a weighted-likelihood MAP of log θ toward a loess trend vs log mean (prior df ≈ 10, edgeR default).
   - Report precision in the < 50 and 50–200 bins and the hypervariable-gene FP share (now 5x per gene).
5. **OHT q.**
   - Implement OHT on the gene-standardised `y` matrix (one SVD, deterministic) and log the chosen q (expect ≈ 7, as OUTRIDER chose).
   - Rescore `nb-ml-guard` against fixed q7/q20.
   - **Gate:** within 0.003 AUPRC of the best fixed q. Make it the default if it passes.

## Other sources

- Frésard 2019 *Nat Med* 25:911 (doi:10.1038/s41591-019-0457-8) and Cummings 2017 *Sci Transl Med* (doi:10.1126/scitranslmed.aal5209): z-score callers; motivate the effect-size floor.
- Scheller 2023 *AJHG* (FRASER 2.0, doi:10.1016/j.ajhg.2023.10.014): OHT for q; FDR restricted to gene subsets (OMIM, rare-variant genes). That is an option for clinical mode, not for the B7 gate.
- Diagnostic benchmark preprint (Research Square rs-8622051): OUTRIDER false-positive rate 56 % alone and 83 % with GTEx controls. Unreviewed.
- No 2024–2026 long-read expression-outlier method found. GeneFoundry/PubTator was unavailable (MCP not connected).

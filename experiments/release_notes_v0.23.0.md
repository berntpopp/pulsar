pulsar v0.23.0 makes the cohort beta-binomial autoencoder the default splicing-outlier null, fixes long-read locus choice for reads from unannotated genes (and the `junction_neutral_rank` pseudogene placements), cuts long-read phasing peak memory by 30–42 %, counts genes by aligned blocks, and lifts VCF-free ASE precision to 0.80.

## Behaviour changes
- **`pulsar splice-screen` defaults to `--null bb-ae`** (#363): a FRASER-style denoising autoencoder with a beta-binomial likelihood on Intron-Jaccard ratios, per-junction ML `rho` and per-sample BY FDR. The v0.22 leave-one-out null stays available as `--null loo-bb`. Calls, ranks and `--all` output change.
  - Only junctions with `k >= 20` in one sample and a 25 % quantile denominator `>= 10` are tested. A cohort where no junction passes is now an error that names `--null loo-bb`, instead of an empty output.
  - Memory: every tested cell is held for the per-sample FDR, so the default run peaks at 6.4 GiB at N = 100 (15 M cells) vs 4.3 GiB for `--null loo-bb` on the same build. Raise `--mem` in job scripts written for v0.22.
- **`--out-counts` decides gene overlap by aligned blocks** (#368): both mates' blocks, unioned, decide the gene and `--count-ambiguous drop` ambiguity; introns and the insert between mates no longer count, and `assign` ties go to the lower gene index. The default `assign` output changes too: 0.55–1.67 % of fragments move or become unassigned in the regression cells.
- **VCF-free ASE drops APOBEC1 C-to-U editing sites** (#370, `--ase-from-calls` without `--vcf` only): C>T in `[AT]CA` / G>A in `TG[AT]` on the gene strand. About 10 % of true same-strand C>T hets sit in that context (B7); APOBEC1 editing is mostly confined to small intestine, so in other tissues the dropped sites are mostly true hets (HG002 lymphoblastoid: 6 of 375 truth-het calls dropped, all true). The `--vcf` path is unchanged.
- **Long-read locus choice gets an annotation-blind second opinion** (#365, item 6): when a ranking on genomic seeds only disagrees with the normal winner, the alternative wins only if its exact alignment (edits plus unaligned read bases) is strictly cheaper; never when an indexed VCF variant lies in the aligned spans of either locus (in the CLI this never triggers: `--long` does not take `--vcf` and a `.pidx` keeps no variant positions; measured 0 of 407,835 HiFi / 392,858 cDNA decisions skipped on CTRL_01 with a truth-VCF index), and not in the fusion-partner re-alignment. A blind runner-up within a near tie may also switch on strictly lower exact cost (MAPQ 1); an equal- or higher-cost copy only caps MAPQ. A switched read's MAPQ comes from its edit advantage and its lead over the best remaining candidate. Long-read SAM, phased VCF and ASJ outputs change. **Long-read CPU rises 23–36 %** on one node (HiFi +36.4 % on Haswell, +33–35 % on Broadwell; cDNA +22.8 %), still about 2x less CPU-h per sample than minimap2 (HiFi / dRNA / cDNA 6.81 / 4.40 / 3.79 vs 13.09 / 10.21 / 9.03); peak RSS is unchanged by this change.

## Performance
- **Long-read peak RSS −30–42 %** (#369, byte-identical output): per-read phasing observations are packed as varint site deltas instead of one `u64` each. B7 CTRL_09: HiFi 41.9 → 24.2 GiB, dRNA 40.4 → 26.2 GiB, cDNA 28.9 → 20.2 GiB; CPU within ±2 % on the same CPU type.

## B7 gates (`results/v0.23_*.md`)
| # | gate | v0.22 | v0.23 | competitor | verdict |
|---|---|---|---|---|---|
| 1 | annotated junction F1 (HiFi / dRNA / cDNA) | 0.994 / 0.995 / 0.979 | 0.994 / 0.996 / 0.979 | minimap2 0.992 / 0.993 / 0.980 | PASS |
| 2 | hidden-isoform recall, LR 0 bp (HiFi / dRNA / cDNA) | 0.942 / 0.931 / 0.865 | **0.955 / 0.943 / 0.880** | minimap2 0.961 / 0.935 / 0.898 | PASS |
| 3 | splicing AUPRC, `--all` (bar 0.074) | 0.080 | **0.136** (recall 0.500) | FRASER 2.0 0.124 (0.476) | PASS |
| 5 | DE TPR / FDR, gate flags | 0.586 / 0.156 | 0.584 / 0.160 | salmon 0.637 / 0.159, featureCounts 0.613 / 0.190 | FAIL |
| 6 | ASE panel arm, AI recall / precision | 0.750 / 0.844 | 0.750 / 0.844 (unchanged) | GATK 0.917 / 0.573 | target 0.85 missed, accepted |
| 6b | VCF-free ASE precision | 0.594 | **0.800** | – | PASS (at the bar) |
| 7 | fusion recall (HiFi / dRNA / cDNA) | 1.000 / 1.000 / 1.000 | 1.000 / 1.000 / 1.000 (precision 0.405 / 0.604 / 0.322) | CTAT-LR-Fusion 0.815 / 0.862 / 0.857 | PASS |
| 9 | determinism, 16 vs 3 threads | identical | identical (every item) | – | PASS |

- Not re-scored in v0.23: gate 4 (expression AUPRC; its `--out-counts` input changes with the block rule, the regression cohort keeps latent q = 7) and gate 8 (SR CPU; the block rule measured −0.4 % user CPU, peak RSS +0.25 %).
- Gate 3 at smaller cohorts: N = 30 AUPRC 0.028 (old null 0.023), N = 50 0.088 (0.063; FRASER fitted on 100 then subset 0.088). CTRL calls at FDR 0.1, N = 100: 1011 (old null 4540, FRASER 1293).
- Gate 3 ceiling: on the 65 of 84 events visible in the data (`|dJ| >= 0.1`, `n >= 10`) AUPRC is 0.158 (FRASER 0.153); the remaining gap is false genes ranked above true ones, not invisible events.
- Long-read reads from unannotated genes that were missed and are now called (read subsets, `neutral_rank` on): HiFi 14 → 3,387, dRNA 42 → 1,137, cDNA 47 → 754, with correctly placed annotated control reads net +10 / +9 / +14; processed-pseudogene placements of those reads −29–69 % (2,465 → 772, 1,120 → 686, 1,218 → 862). The LR smoke test's minimap2 locus concordance moves 219 → 218 of 254 reads (H7 gate unaffected). `junction_neutral_rank` stays opt-in: with the fix, on and off differ by 0–11 correct reads per platform.

## Known gaps (measured, accepted for v0.23)
- **ASE AI recall 0.750** vs target 0.85: AI_181 has one het site (GATK misses it too); GATK's AI_009 call points the wrong way; AI_122 only comes back with gene-span counting, which drops precision to 0.755.
- **DE gate 5 still fails.** Block-level ambiguity did not move TPR; the pulsar-only false positives sit mostly on antisense (56 of 129) and same-strand (35) gene overlaps.
- **Long-read RAM 16 GiB not met.** The post-alignment floor (index plus held reads and alignments) is 19 / 16 / 14.5 GiB (HiFi / dRNA / cDNA); next step is streaming SAM output or spilling sequences.
- **Long-read 1–3 bp junction boundary shifts** are the second-largest class of remaining misses in unannotated genes (29–38 %).
- **Long-read CPU +23–36 %** from the second opinion is not profiled yet (v0.24).
- **Second opinion on VCF-built indexes:** its exact cost counts edits against the reference, not the ALT sequence, so a read carrying known ALT alleles is judged as mismatching at them (v0.24).
- **ADAR filter on real data:** on HG002 the existing VCF-free ADAR strand rule drops 59 truth hets against 15 non-truth sites; follow-up.

## Gates
- `scripts/check.sh release`: 452 tests passed (3 skipped), 93.91 % line coverage on `2526924` (v0.22.0: 93.75 %). Measured with `data/` present: without it the real-data eval tests return early and coverage reads about 3 points lower, which `check.sh` now warns about.
- Regression gate v0.22 main `8889a50` vs integration `ed80e00` (label `v0230integ2`, Broadwell): byte-identical in `sr_cram`, `sr_sam`, `idx`, `idx_lowmem`, `idx_vcf` and all four 16 vs 3 thread checks; `smoke` differs only in `smoke_H7_long_read_rnaseq.json` (minimap2 locus concordance 219 → 218 of 254 reads, plus timing fields; no pass/fail field changes); the other cells differ only where intended: `c.tsv` gene counts in every SR cell and `h13b` (#368), `x.sam` / `p.vcf` / `asj.tsv` in the five long-read cells (#365), and in `cohort` the 32 `c.tsv`, `outrider.tsv.latent_q.tsv` (q-search AUPRCs from the new counts; q unchanged) and `screen.tsv` (bb-ae, #363).
- Final review fixes (`5d33e33`, `7f79278`, `2526924`): regression gate `ed80e00` vs `2526924` (label `v0230final`, Broadwell) is byte-identical in all 21 cells and all four 16 vs 3 thread checks.

Details: `results/v0.23_bbae_default.md`, `results/v0.23_splice_bbae.md`, `results/v0.23_de_block_ambiguity.md`, `results/v0.23_ase.md`, `results/v0.23_lr_ram.md`, `results/v0.23_lr_junction_seed.md`; hypotheses H10–H14 in `experiments/HYPOTHESES.md`.

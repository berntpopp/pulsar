# `v0.27` Wave 0 `P0.5` — `OUTRIDER` `BH` vs `BY` Calibration Audit

- **Package:** Wave 0 `P0.5` (`docs/IDEAS_AND_NEXT_STEPS_v0.27.md` §2 `I6` step 1, §4.2 `P0.5`)
- **Baseline Git SHA:** `0370efd3f1bb7ca2b1f8a0fd9a39ba8b6027e54e` (`crates/` byte-identical to `65784e3`, evaluated with `pulsar-w3-65784e3` on `slurm-hpc`)
- **Oracle Environment (`slurm-hpc` Cascadelake `hpc-node`):** `R 4.5.3 (2026-03-11)` + Bioconductor **`OUTRIDER 1.28.1`** (`$WORK/miniforge/envs/b7r/bin/Rscript`); local workstation `Rscript` environments had no `OUTRIDER` installed.
- **Seed:** `202705` (R RNG + `BiocParallel::MulticoreParam(..., RNGseed = 202705)`); pulsar `select_latent_q` uses its fixed internal `ChaCha8Rng` seed `367`.
- **Driver Script:** [`scripts/oracles/outrider_bh_by.R`](../scripts/oracles/outrider_bh_by.R)
- **Raw Outputs (gitignored):**
  - `results/raw/v027_outrider_bh_by/b7_factorial_summary.json` & `.tsv`
  - `results/raw/v027_outrider_bh_by/synth_factorial_summary.json` & `.tsv`
- **Verdict:**
  - **Call-count `±10%` prong (`BY + shared + matched q`):** **`PASS`** — **`+0.40%`** (`752` vs `749`, Jaccard `0.9960`) on B7 `N=100`, and **`-1.82%`** (`1,239` vs `1,262`, Jaccard `0.9786`) on planted-truth `N=100`.
  - **Precision `>= R` prong (`BY + shared + matched q`):** **`NOT EVALUABLE`** on B7 (original `truth_expression_outliers.tsv` was purged by cluster scratch retention) and **`MISS` (strict unrounded inequality)** on planted-truth `N=100` — pulsar `0.997579` (`1,236 TP / 3 FP`) `<` R `0.997623` (`1,259 TP / 3 FP`; `Δ = -0.0044 pp`, no tie tolerance in §2 `I6`).
  - **"Drop-in" claim gate (`§2 I6`):** **`FAIL / DO NOT CLAIM`** — make **no** "drop-in" claim in docs.
  - **Wave 2 `P2.3` recommendation:** **`SWITCH` default `--fdr-method` from `bh` to `by`** inside `P2.3` (same PR as the planned 3 `outrider` golden updates), explicitly documenting the recall trade-off (`0.8833 -> 0.8290`, `-5.43 pp`, `-81 TP` for `-26 FP`, F1 `0.9284 -> 0.9055`).

---

## 1. Root Cause of the `1,026` vs `718` (`+42.9%`) `v0.26.0` Discrepancy

In [`docs/benchmarks/current-release.md`](../docs/benchmarks/current-release.md) §3 (`v026_baseline/scripts/b2_fraser_outrider.sh`), `pulsar outrider` reported **`1,026`** calls while R `OUTRIDER 1.28.1` reported **`718`** calls on the same 100-sample B7 SR cohort (`$DATA_ROOT/users/user/b7-v022rc2/v022rc2/sr`, `80 CTRL_*` + `20 CASE_*`, `55,941` genes). Three confounded defaults differed simultaneously:

1. **FDR adjustment (~90% of the gap):** pulsar defaulted to `--fdr-method bh` (`1,026` calls), whereas R `OUTRIDER` defaults to `BY` (`718` calls). Switching pulsar to `--fdr-method by` alone drops calls from `1,026` to `752` (`-274` calls, `-26.7%`).
2. **Gene filtering (~5% of the gap):** pulsar's native `--min-median-count 10` tests `37,692` genes, whereas `OUTRIDER::filterExpression(ods, minCounts=TRUE, filterGenes=TRUE)` without FPKM/gene-length bounds retained all `55,941` genes, inflating R's per-sample multiple-testing denominator $m \cdot H_m$ (`+16` R `BY` calls when restricted to the shared `37,692` genes: `733 -> 749`).
3. **Latent dimension `q` (~5% of the gap):** `b2_fraser_outrider.sh` hardcoded `q = 5` in R (`718` calls), whereas pulsar's automatic `select_latent_q` (Gavish-Donoho `6` ± `1`) selected `q = 6` (`q5=0.5335, q6=0.5408, q7=0.5406`) and R's own `estimateBestQ` (OHT) selected `q = 6` on native (`733` calls) and `q = 7` on shared (`745` calls).

Once all three factors are aligned (`BY + shared + matched q=6`), the `+42.9%` gap collapses to **`+0.40%`** (`752` pulsar vs `749` R, with **`749 / 749` (`100.0%`)** of R's calls recovered by pulsar and Jaccard **`0.9960`**).

---

## 2. Exact Commands & Provenance

Run on `slurm-hpc` Cascadelake (`hpc-node`, `16` threads, `64 GiB` RAM, Slurm jobs `32946629` and `32946630`):

```bash
# Experiment A — Exact B7 N=100 cohort (Slurm job 32946629, wall 14m34s)
$WORK/miniforge/envs/b7r/bin/Rscript \
  scripts/oracles/outrider_bh_by.R \
  --mode b7 \
  --counts $SCRATCH/v026_baseline/out/fraser_outrider/b7_n100_counts.tsv \
  --pulsar-dir $DATA_ROOT/users/user/b7-v022rc2/v022rc2/sr \
  --pulsar-bin $SCRATCH/wave3_v026/bin/pulsar-w3-65784e3 \
  --out-dir $SCRATCH/v027_p05/out_b7 \
  --threads 16 --seed 202705

# Experiment B — Deterministic B7-parameterized N=100 planted-truth cohort (Slurm job 32946630, wall 4m48s)
$WORK/miniforge/envs/b7r/bin/Rscript \
  scripts/oracles/outrider_bh_by.R \
  --mode synth \
  --pulsar-bin $SCRATCH/wave3_v026/bin/pulsar-w3-65784e3 \
  --out-dir $SCRATCH/v027_p05/out_synth \
  --threads 16 --seed 202705
```

> [!NOTE]
> The original B7 simulation truth file (`$DATA_ROOT/scratch/.../b7/sim/sr/sim/cohort/truth_expression_outliers.tsv`) was purged by cluster scratch retention after 30 days, while the 100-sample B7 gene-count tables (`b7-v022rc2/v022rc2/sr`) are preserved on unmirrored storage. Experiment A therefore measures exact call-count decomposition, `±10%` gate compliance, and call-set Jaccard overlap on the exact B7 `N=100` matrix; Experiment B measures exact ground-truth precision, recall, and F1 on a deterministic, seed-pinned (`202705`) B7-parameterized `N=100` NB-latent-factor cohort (`25,000` genes = `15,000` expressed + `10,000` low-count, `q_true = 6`, `1,491` planted expression outliers at `freq = 1e-3`, zero unannotated background outliers). Both are cross-checked against the historical B7 truth BH-vs-BY precision/FP curve in [`results/v0.22_outrider_qsel.md`](v0.22_outrider_qsel.md).

---

## 3. Full `2 × 2 × 2` Factorial Tables (`padj <= 0.05`, `|log2_fc| >= 0`)

### 3.1 Experiment A — Exact B7 `N=100` Cohort (`55,941` total / `37,692` shared `median >= 10` genes)

| FDR | Gene Set | `q` Mode | pulsar `q` | R `q` | pulsar Calls | R Calls | Rel. Diff `(P-R)/R` | `±10%` Gate | Shared Calls | Jaccard | pulsar Wall (s) | R Wall (s) |
|---|---|---|---:|---:|---:|---:|---:|:---:|---:|---:|---:|---:|
| `BH` | `native` | `auto` | `6` | `6` | `1,026` | `993` | `+3.32%` | PASS | `959` | `0.9047` | `7.66` | `477.93` |
| `BY` | `native` | `auto` | `6` | `6` | `752` | `733` | `+2.59%` | PASS | `714` | `0.9261` | `7.84` | `477.93` |
| `BH` | `native` | `matched` | `6` | `6` | `1,026` | `993` | `+3.32%` | PASS | `959` | `0.9047` | `5.08` | `477.93` |
| `BY` | `native` | `matched` | `6` | `6` | `752` | `733` | `+2.59%` | PASS | `714` | `0.9261` | `4.62` | `477.93` |
| `BH` | `shared` | `auto` | `6` | `7` | `1,026` | `1,025` | `+0.10%` | PASS | `988` | `0.9294` | `6.70` | `211.06` |
| `BY` | `shared` | `auto` | `6` | `7` | `752` | `745` | `+0.94%` | PASS | `727` | `0.9442` | `6.73` | `211.06` |
| `BH` | `shared` | `matched` | `6` | `6` | `1,026` | `1,025` | `+0.10%` | PASS | `1,020` | `0.9893` | `4.43` | `88.27` |
| **`BY`** | **`shared`** | **`matched`** | **`6`** | **`6`** | **`752`** | **`749`** | **`+0.40%`** | **PASS** | **`749`** | **`0.9960`** | **`4.23`** | **`88.27`** |

*Key finding (Experiment A):* At the claim-gate cell (`BY + shared + matched q=6`), pulsar calls `752` vs R `749` (`+0.40%`, `25×` tighter than the `±10%` bound), recovers `749/749` (`100.0%`) of R's calls (Jaccard `0.9960`), and runs **`20.9×`** faster (`4.23 s` vs `88.27 s`; **`61.0×`** faster on `native + auto`: `7.84 s` vs `477.93 s`).

### 3.2 Experiment B — Planted-Truth B7-Parameterized `N=100` Cohort (`25,000` total / `15,000` shared genes, `1,491` truth outliers)

| FDR | Gene Set | `q` Mode | pulsar `q` | R `q` | pulsar Calls (`TP`/`FP`) | R Calls (`TP`/`FP`) | Rel. Diff | `±10%` | Jaccard | pulsar P / R / F1 | R P / R / F1 | Wall P / R (s) |
|---|---|---|---:|---:|---:|---:|---:|:---:|---:|---|---|---:|
| `BH` | `native` | `auto` | `7` | `6` | `1,346` (`1,317`/`29`) | `1,332` (`1,317`/`15`) | `+1.05%` | PASS | `0.9677` | `0.9785` / `0.8833` / `0.9284` | `0.9887` / `0.8833` / `0.9330` | `3.47` / `65.08` |
| `BY` | `native` | `auto` | `7` | `6` | `1,239` (`1,236`/`3`) | `1,242` (`1,240`/`2`) | `-0.24%` | PASS | `0.9659` | `0.9976` / `0.8290` / `0.9055` | `0.9984` / `0.8317` / `0.9074` | `3.52` / `65.08` |
| `BH` | `native` | `matched` | `7` | `7` | `1,346` (`1,317`/`29`) | `1,333` (`1,316`/`17`) | `+0.98%` | PASS | `0.9670` | `0.9785` / `0.8833` / `0.9284` | `0.9872` / `0.8826` / `0.9320` | `1.63` / `60.09` |
| `BY` | `native` | `matched` | `7` | `7` | `1,239` (`1,236`/`3`) | `1,244` (`1,242`/`2`) | `-0.40%` | PASS | `0.9675` | `0.9976` / `0.8290` / `0.9055` | `0.9984` / `0.8330` / `0.9082` | `1.62` / `60.09` |
| `BH` | `shared` | `auto` | `7` | `6` | `1,346` (`1,317`/`29`) | `1,361` (`1,331`/`30`) | `-1.10%` | PASS | `0.9832` | `0.9785` / `0.8833` / `0.9284` | `0.9780` / `0.8927` / `0.9334` | `3.13` / `33.07` |
| `BY` | `shared` | `auto` | `7` | `6` | `1,239` (`1,236`/`3`) | `1,263` (`1,260`/`3`) | `-1.90%` | PASS | `0.9763` | `0.9976` / `0.8290` / `0.9055` | `0.9976` / `0.8451` / `0.9150` | `3.14` / `33.07` |
| `BH` | `shared` | `matched` | `7` | `7` | `1,346` (`1,317`/`29`) | `1,358` (`1,329`/`29`) | `-0.88%` | PASS | `0.9795` | `0.9785` / `0.8833` / `0.9284` | `0.9786` / `0.8913` / `0.9330` | `1.47` / `60.74` |
| **`BY`** | **`shared`** | **`matched`** | **`7`** | **`7`** | **`1,239` (`1,236`/`3`)** | **`1,262` (`1,259`/`3`)** | **`-1.82%`** | **PASS** | **`0.9786`** | **`0.9976` / `0.8290` / `0.9055`** | **`0.9976` / `0.8444` / `0.9146`** | **`1.42` / `60.74`** |

*Key findings (Experiment B + historical B7 cross-check):*
- Under `BY + shared + matched (q=7)`, pulsar and R `OUTRIDER 1.28.1` produce identical false-positive counts (`3` vs `3`), call count within **`-1.82%`** (well inside `±10%`), and `0.9786` Jaccard overlap at **`42.8×`** lower wall time (`1.42 s` vs `60.74 s`), but pulsar's unrounded precision (`0.997579`) sits strictly below R's (`0.997623`, `Δ = -0.0044 pp`, `-23` TPs, recall `0.8290` vs `0.8444`).
- Switching from `BH` to `BY` cuts FPs by **`9.7×`** (`29 -> 3`) for both pulsar and R `OUTRIDER` on `shared + matched`, at a recall cost of **`-5.43 pp`** (`0.8833 -> 0.8290`, `-81 TP` for `-26 FP`, F1 `0.9284 -> 0.9055`). This matches the direction of the historical B7 truth curve in [`results/v0.22_outrider_qsel.md`](v0.22_outrider_qsel.md) (evaluated at FDR `0.10`: `q=6` `BH` `177` FPs / `0.848` prec / `0.195` rec vs `BY` `61` FPs / `0.925` prec / `0.148` rec; `q=7` `BH` `168` FPs / `0.855` prec / `0.195` rec vs `BY` `59` FPs / `0.926` prec / `0.146` rec).

---

## 4. Gate Verdict & Wave 2 `P2.3` Recommendation

1. **"Drop-in" claim gate (`BY + shared + matched q`: pulsar precision `>= R` and call count within `±10%` of R `OUTRIDER 1.28.1`):**
   - **FAIL — NO "drop-in" claim in docs.** While call-count parity passes by a wide margin on both cohorts (`+0.40%` on B7 `N=100` with `0.9960` Jaccard; `-1.82%` on planted-truth `N=100` with `0.9786` Jaccard), the strict `precision >= R` prong is **not evaluable** on B7 (purged scratch truth) and **misses strictly** on unrounded planted-truth precision (`0.997579 < 0.997623`, `Δ = -0.0044 pp`; `-23` TPs, recall `0.8290` vs `0.8444`). Per §2 `I6`, no "drop-in for R OUTRIDER" claim is made in documentation, and real-cohort `N >= 50` validation remains deferred.
2. **Wave 2 `P2.3` default `--fdr-method` decision:**
   - **RECOMMENDATION: Switch `OutriderConfig::default().fdr_method` from `FdrMethod::Bh` to `FdrMethod::By` in Wave 2 `P2.3`.**
   - **Why (and explicit trade-off):**
     - Matches R `OUTRIDER`'s default (`BY`), eliminating the `+42.9%` (`1,026` vs `718`) headline discrepancy down to `+0.40%` (`752` vs `749`) on B7 `N=100`.
     - Cuts false positives by `3×–10×` (`29 -> 3` on planted-truth `N=100` at FDR `0.05`; `177 -> 61` on historical B7 truth at FDR `0.10`).
     - **Recall trade-off:** On planted-truth `N=100` (`shared + matched`), `BY` trades **`-5.43 pp` recall** (`0.8833 -> 0.8290`, `-81 TP` for `-26 FP`, F1 `0.9284 -> 0.9055`) for `9.7×` fewer FPs (`0.9785 -> 0.9976` prec). Users prioritizing recall over stringent FDR control can opt into `--fdr-method bh`.
     - Zero extra golden-manifest blast radius: `P2.3` already owns the 3 `outrider*` golden refreshes (`outrider.tsv`, `outrider_all.tsv`, `outrider_t.tsv`) in Wave 2 (§4.3).

//! Panel-mode held-out aberrant-case scoring (`MANY_OUTLIERS_KEPT`) for `quant_outrider`.
//!
//! When a dysregulated proband is excluded from the refit so it cannot distort the cohort null,
//! this module projects it onto the refit's frozen latent space (`--null nb-ae` decoder `d`, gene
//! intercepts `b`, dispersions `theta`) via damped Fisher scoring so batch/RIN confounders do not
//! inflate false positives on unplanted genes.

use rustc_hash::FxHashMap;

use crate::fmath;
use crate::outrider_ae::{GlmObs, MAX_Q, NbAeFit, dot, fisher_step, pca_init};
use crate::quant::GeneQuantRecord;
use crate::size_factors::median;

const LN_MU: (f64, f64) = (-20.0, 25.0);
const LATENT_ITERS: usize = 8;
const INLIER_MAD_CUT: f64 = 3.5;

/// Held-out aberrant case aligned to a refit's expressed genes: `(raw_count, tpm, ase_fdr)`.
pub(super) struct ExtraSample {
    pub(super) idx: usize,
    pub(super) rows: Vec<(f64, f64, f64)>,
    pub(super) sf: f64,
}

#[expect(
    clippy::cast_precision_loss,
    reason = "sample and gene counts fit in f64"
)]
fn as_f64(n: usize) -> f64 {
    n as f64
}

/// Align a held-out sample to the refit's expressed genes and compute its median-of-ratios size
/// factor against the refit's per-gene positive geometric means.
pub(super) fn build_extra(
    sample: &[GeneQuantRecord],
    expressed: &[super::ExpressedGeneRow],
    idx: usize,
) -> ExtraSample {
    let mut by_id: FxHashMap<&str, (f64, f64, f64)> = FxHashMap::default();
    for r in sample {
        let sum = by_id.entry(r.gene_id.as_str()).or_insert((0.0, 0.0, 1.0));
        *sum = (
            sum.0 + f64::from(r.raw_fragments),
            sum.1 + r.tpm.max(0.0),
            sum.2.min(r.ase_padj_fdr),
        );
    }
    let (mut rows, mut ratios) = (Vec::with_capacity(expressed.len()), Vec::new());
    for g in expressed {
        let row = (by_id.get(g.gene_id.as_str()).copied()).unwrap_or((0.0, 0.0, 1.0));
        rows.push(row);
        if row.0 > 0.0 {
            let pos: Vec<f64> = g.counts.iter().copied().filter(|&c| c > 0.0).collect();
            if !pos.is_empty() {
                let mlog = pos.iter().copied().map(fmath::ln).sum::<f64>() / as_f64(pos.len());
                ratios.push(fmath::ln(row.0) - mlog);
            }
        }
    }
    let sf = if ratios.is_empty() {
        1.0
    } else {
        fmath::exp(median(&ratios))
    };
    ExtraSample { idx, rows, sf }
}

/// Frozen-decoder NB log-link observation for fitting a held-out sample's latent vector `h`.
struct FrozenNbObs<'a> {
    d: &'a [f64],
    off: f64,
    k: f64,
    theta: f64,
}

impl GlmObs for FrozenNbObs<'_> {
    fn x(&self) -> &[f64] {
        self.d
    }

    fn off(&self) -> f64 {
        self.off
    }

    fn weight_score(&self, eta: f64) -> (f64, f64) {
        let mu = fmath::exp(eta.clamp(LN_MU.0, LN_MU.1));
        let denom = self.theta + mu;
        (mu * self.theta / denom, self.theta * (self.k - mu) / denom)
    }

    fn nll(&self, eta: f64) -> f64 {
        let lm = eta.clamp(LN_MU.0, LN_MU.1);
        (self.k + self.theta) * fmath::ln(self.theta + fmath::exp(lm)) - self.k * lm
    }
}

/// Recover the frozen `(b, d)` decoder from `fit.mu` (exact because `H` is centred) and fit each
/// held-out case's latent vector `h_e` with 2-stage MAD-trimmed Fisher scoring.
/// Returns `expected_norm[extra_idx][gene_idx]` = `exp(h_e · d_g + b_g)`.
pub(super) fn project_extras_nbae(
    fit: &NbAeFit,
    sf: &[f64],
    q: usize,
    extras: &[ExtraSample],
) -> Vec<Vec<f64>> {
    if extras.is_empty() || fit.mu.is_empty() || sf.is_empty() {
        return Vec::new();
    }
    let n = as_f64(sf.len());
    let (mut b, mut xc) = (
        Vec::with_capacity(fit.mu.len()),
        Vec::with_capacity(fit.mu.len()),
    );
    for mu_row in &fit.mu {
        let logs: Vec<f64> = mu_row
            .iter()
            .zip(sf)
            .map(|(&m, &s)| fmath::ln((m / s).max(1e-12)))
            .collect();
        let mean = logs.iter().sum::<f64>() / n;
        b.push(mean);
        xc.push(logs.into_iter().map(|v| v - mean).collect());
    }
    let q_eff = q.min(MAX_Q).min(sf.len().saturating_sub(2)).max(1);
    let (_, d) = pca_init(&xc, sf.len(), q_eff);
    extras
        .iter()
        .map(|e| fit_one_extra_mu(e, &d, &b, &fit.theta, q_eff))
        .collect()
}

fn fit_one_extra_mu(
    extra: &ExtraSample,
    d: &[Vec<f64>],
    b: &[f64],
    theta: &[f64],
    q_eff: usize,
) -> Vec<f64> {
    let sf = extra.sf.max(1e-12);
    let ln_sf = fmath::ln(sf);
    // Stage 1: robust coordinate-median initialization of `h` (50% breakdown point, immune even to
    // hundreds of extreme outliers collinear with a batch factor).
    let mut h = vec![0.0_f64; q_eff];
    for _ in 0..2 {
        for k in 0..q_eff {
            let abs_dk: Vec<f64> = d.iter().map(|row| row[k].abs()).collect();
            let cut = median(&abs_dk).max(1e-6);
            let mut ests = Vec::new();
            for g in 0..b.len() {
                if d[g][k].abs() >= cut {
                    let resid = fmath::ln((extra.rows[g].0 + 1.0) / sf) - b[g] - dot(&h, &d[g]);
                    ests.push(resid / d[g][k]);
                }
            }
            if !ests.is_empty() {
                h[k] += median(&ests);
            }
        }
    }
    // Stage 2: MAD-trim extreme outlier genes relative to robust `h`, then refine `h` by NB GLM
    // Fisher scoring on the inlier genes only.
    let res: Vec<f64> = (0..b.len())
        .map(|g| {
            let mu = fmath::exp((dot(&h, &d[g]) + b[g] + ln_sf).clamp(LN_MU.0, LN_MU.1));
            fmath::ln((extra.rows[g].0 + 1.0) / (mu + 1.0))
        })
        .collect();
    let med = median(&res);
    let mad = median(&res.iter().map(|&r| (r - med).abs()).collect::<Vec<_>>()).max(0.1);
    let inliers: Vec<FrozenNbObs<'_>> = (0..b.len())
        .filter(|&g| (res[g] - med).abs() <= INLIER_MAD_CUT * mad)
        .map(|g| FrozenNbObs {
            d: &d[g],
            off: b[g] + ln_sf,
            k: extra.rows[g].0,
            theta: theta[g],
        })
        .collect();
    if inliers.len() >= q_eff + 5 {
        for _ in 0..LATENT_ITERS {
            fisher_step(&mut h, q_eff, &inliers);
        }
    }
    (0..b.len())
        .map(|g| {
            let lm = (dot(&h, &d[g]) + b[g] + ln_sf).clamp(LN_MU.0, LN_MU.1);
            fmath::exp(lm) / sf
        })
        .collect()
}

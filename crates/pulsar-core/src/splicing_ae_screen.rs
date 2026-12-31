//! Cohort screen on the `bb-ae` model of [`crate::splicing_ae`] (`splice-screen --null bb-ae`):
//! junction filter, automatic `q`, fit, held-out refits and per-sample FDR.
//!
//! A failed library can own a latent factor, which then explains it away. Such samples are named
//! (`cohort_guard`), not removed: whatever is called in them is still reported.
//!
//! Cells with `n >= min_coverage` are tested with the exact two-sided beta-binomial `p` against
//! `(mu_ij, rho_i)`; `padj` is BH or BY within each sample; `delta = k / n - mu`. The fit contains
//! the tested cell, which hides a junction seen in one sample only, so cells that look unusual under
//! it are tested against a refit without themselves (`splicing_ae_loo`). Reported samples are tested
//! [`BB_AE_SAMPLE_BATCH`] at a time (#377), so only their cells are in memory.

use rayon::prelude::*;

use crate::cohort_guard::{StandingApart, samples_standing_apart};
use crate::outrider_qsel::LatentQChoice;
use crate::quant_outrider::FdrMethod;
use crate::splicing::{Fraser2CohortOutlier, Fraser2JaccardRow, Fraser2OutlierConfig};
use crate::splicing_ae::{
    BbAeFit, JunctionCounts, MIN_Q25_DENOM, MIN_SPLIT_ONE, centred_logit, effective_q,
    fit_bb_autoencoder, select_splice_latent_q,
};
use crate::splicing_ae_loo::{HeldOut, HeldOutCohort};
use crate::splicing_cohort::{
    CohortSpliceCsr, build_cohort_csr, collect_active_samples_for_junction,
};
use crate::stats::{
    benjamini_hochberg_fdr, benjamini_yekutieli_fdr, exact_beta_binomial_two_sided_p,
};

/// Options of the `bb-ae` screen.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct SpliceAeConfig {
    /// Fixed latent dimension; `None` = Gavish-Donoho + injected-outlier search.
    pub latent_q: Option<usize>,
    /// Per-sample adjustment (default BY, as FRASER).
    pub fdr_method: FdrMethod,
}

impl Default for SpliceAeConfig {
    fn default() -> Self {
        Self {
            latent_q: None,
            fdr_method: FdrMethod::By,
        }
    }
}

/// Tested cells of the reported samples, sorted by (sample, `p`, junction), and fit diagnostics.
#[derive(Debug, Clone, PartialEq)]
pub struct SpliceAeResult {
    pub cells: Vec<Fraser2CohortOutlier>,
    pub q: usize,
    pub q_choice: Option<LatentQChoice>,
    pub junctions: usize,
    pub rounds: usize,
}

/// FRASER 2.0 expression filter (module docs).
fn keep_junction(k: &[f64], n: &[f64]) -> bool {
    let mut sorted = n.to_vec();
    sorted.sort_by(f64::total_cmp);
    let q25 = sorted.get(sorted.len().saturating_sub(1) >> 2).copied();
    k.iter().any(|&v| v >= MIN_SPLIT_ONE) && q25.is_some_and(|v| v >= MIN_Q25_DENOM)
}

type Gathered = (Vec<usize>, JunctionCounts);

/// Dense `(k, n)` of every junction passing the filter, with its CSR junction index.
fn gather(
    rows: &[Vec<Fraser2JaccardRow>],
    csr: &CohortSpliceCsr,
    cfg: &Fraser2OutlierConfig,
) -> Gathered {
    let all = Fraser2OutlierConfig {
        min_coverage: 0,
        ..*cfg
    };
    let n_samples = rows.len();
    let q25_idx = n_samples.saturating_sub(1) >> 2;
    let min_cov_n = n_samples.saturating_sub(q25_idx);
    let dense: Vec<Option<(Vec<f64>, Vec<f64>)>> = (0..csr.junctions.keys.len())
        .into_par_iter()
        .map_init(Vec::new, |obs, idx| {
            collect_active_samples_for_junction((rows, csr), idx, &all, (0, usize::MAX), obs);
            // Pre-filter before allocating dense rows: >q25_idx missing samples forces q25 == 0.
            if obs.len() < min_cov_n
                || !obs
                    .iter()
                    .any(|&(_, row, denom)| f64::from(row.split_count.min(denom)) >= MIN_SPLIT_ONE)
            {
                return None;
            }
            let (mut k, mut n) = (vec![0.0; n_samples], vec![0.0; n_samples]);
            for &(s, row, denom) in obs.iter() {
                (k[s], n[s]) = (f64::from(row.split_count.min(denom)), f64::from(denom));
            }
            keep_junction(&k, &n).then_some((k, n))
        })
        .collect();
    let mut out = (Vec::new(), JunctionCounts::default());
    for (idx, cell) in dense.into_iter().enumerate() {
        if let Some((k, n)) = cell {
            out.0.push(idx);
            out.1.k.push(k);
            out.1.n.push(n);
        }
    }
    out
}

/// Reported samples evaluated and FDR-adjusted together (`#377`): bounds the cell buffer to this
/// many samples instead of all `J x N` cells at once.
pub const BB_AE_SAMPLE_BATCH: usize = 8;

/// Fitted `bb-ae` cohort model ready to stream per-sample FDR-adjusted cells (`#377`).
#[derive(Debug)]
pub struct PreparedBbAe<'a> {
    rows: &'a [Vec<Fraser2JaccardRow>],
    csr: CohortSpliceCsr,
    keys: Vec<usize>,
    fit: Option<BbAeFit>,
    /// Per junction the cells refitted without themselves, ascending sample.
    held_out: Vec<Vec<HeldOut>>,
    n_reported: usize,
    pub q: usize,
    pub q_choice: Option<LatentQChoice>,
    pub junctions: usize,
    pub rounds: usize,
    /// Cells of each cohort sample with a testable denominator.
    pub tested: Vec<usize>,
    /// Samples whose profile no other sample shares (`cohort_guard`). They
    /// stay in the model and keep their cells: this marks them, it changes no `p`.
    pub standing_apart: StandingApart,
}

impl PreparedBbAe<'_> {
    /// Frozen sample latent factors (`[sample][q]`) from the fitted `bb-ae` model, if fitted.
    #[must_use]
    pub fn latent(&self) -> Option<&[Vec<f64>]> {
        self.fit.as_ref().map(|f| f.latent.as_slice())
    }

    /// Evaluate and FDR-adjust the samples `order` in small batches, calling
    /// `on_sample(sample_idx, cells)` in that order. Returns total tested cells.
    pub fn stream_samples<E>(
        &self,
        cfg: &Fraser2OutlierConfig,
        method: FdrMethod,
        order: &[usize],
        mut on_sample: impl FnMut(usize, &[Fraser2CohortOutlier]) -> Result<(), E>,
    ) -> Result<usize, E> {
        let Some(fit) = &self.fit else {
            return Ok(0);
        };
        let mut total = 0usize;
        for batch in order.chunks(BB_AE_SAMPLE_BATCH) {
            let mut cells = self.test_cells(fit, cfg, batch);
            adjust_per_sample(&mut cells, method);
            total += cells.len();
            for &s in batch {
                let lo = cells.partition_point(|c| c.sample_idx < s);
                let hi = cells.partition_point(|c| c.sample_idx <= s);
                if lo < hi {
                    on_sample(s, &cells[lo..hi])?;
                }
            }
        }
        Ok(total)
    }

    /// Tested cells (`n >= min_coverage.max(1)`) of `samples`.
    fn test_cells(
        &self,
        fit: &BbAeFit,
        cfg: &Fraser2OutlierConfig,
        samples: &[usize],
    ) -> Vec<Fraser2CohortOutlier> {
        let guarded = Fraser2OutlierConfig {
            min_coverage: cfg.min_coverage.max(1),
            ..*cfg
        };
        (self.keys.par_iter().zip(&self.held_out).enumerate())
            .flat_map_iter(|(i, (&idx, held))| {
                let (at, mut obs, mut cells) = ((self.rows, &self.csr), Vec::new(), Vec::new());
                for &s in samples {
                    collect_active_samples_for_junction(at, idx, &guarded, (s, s + 1), &mut obs);
                    cells.append(&mut obs);
                }
                cells.into_iter().map(move |(s, row, total_denom)| {
                    let model = held.binary_search_by_key(&s, |h| h.sample).map_or_else(
                        |_| {
                            let (mu, rho) = (fit.mu(i, s), fit.rho[i]);
                            let k = row.split_count.min(total_denom);
                            let p = exact_beta_binomial_two_sided_p(k, total_denom, mu, rho);
                            (mu, rho, p)
                        },
                        |at| (held[at].mu, held[at].rho, held[at].p),
                    );
                    tested_cell(s, row, total_denom, model)
                })
            })
            .collect()
    }
}

fn tested_cell(
    sample_idx: usize,
    row: Fraser2JaccardRow,
    total_denom: u32,
    (mu, rho, p_value): (f64, f64, f64),
) -> Fraser2CohortOutlier {
    if total_denom == 0 {
        return Fraser2CohortOutlier {
            sample_idx,
            row,
            total_denom,
            cohort_mean_jaccard: mu,
            delta_jaccard: 0.0,
            z_score: 0.0,
            p_value: 1.0,
            padj_fdr: 1.0,
        };
    }
    let (k, d) = (row.split_count.min(total_denom), f64::from(total_denom));
    // the model's k / n scale (the file `jaccard` has a pseudocount at zero splits)
    let delta = f64::from(k) / d - mu;
    let sd = (mu * (1.0 - mu) * (1.0 + (d - 1.0) * rho) / d).sqrt();
    Fraser2CohortOutlier {
        sample_idx,
        row,
        total_denom,
        cohort_mean_jaccard: mu,
        delta_jaccard: delta,
        z_score: delta / sd.max(1e-9),
        p_value,
        padj_fdr: 1.0,
    }
}

/// Sort by (sample, `p`, junction) and set `padj` within each sample.
fn adjust_per_sample(cells: &mut [Fraser2CohortOutlier], method: FdrMethod) {
    cells.par_sort_unstable_by(|a, b| {
        (a.sample_idx.cmp(&b.sample_idx))
            .then(a.p_value.total_cmp(&b.p_value))
            .then(a.row.key.cmp(&b.row.key))
    });
    for block in cells.chunk_by_mut(|a, b| a.sample_idx == b.sample_idx) {
        let p: Vec<f64> = block.iter().map(|c| c.p_value).collect();
        let padj = match method {
            FdrMethod::Bh => benjamini_hochberg_fdr(&p),
            FdrMethod::By => benjamini_yekutieli_fdr(&p),
        };
        for (c, q) in block.iter_mut().zip(padj) {
            c.padj_fdr = q;
        }
    }
}

/// Fit the `bb-ae` model for the first `n_reported` samples of `rows` (the rest is background)
/// without materializing all `J x N` cells yet (`#377`).
#[must_use]
pub fn prepare_bb_ae<'a>(
    rows: &'a [Vec<Fraser2JaccardRow>],
    cfg: &Fraser2OutlierConfig,
    ae: &SpliceAeConfig,
    n_reported: usize,
) -> PreparedBbAe<'a> {
    let csr = build_cohort_csr(rows);
    let (keys, counts) = gather(rows, &csr, cfg);
    let min_n = f64::from(cfg.min_coverage.max(1));
    let tested = (0..rows.len())
        .into_par_iter()
        .map(|s| counts.n.iter().filter(|n| n[s] >= min_n).count())
        .collect();
    let mut prep = PreparedBbAe {
        rows,
        csr,
        junctions: keys.len(),
        held_out: vec![Vec::new(); keys.len()],
        keys,
        fit: None,
        n_reported: n_reported.min(rows.len()),
        q: effective_q(ae.latent_q.unwrap_or(1), rows.len()),
        q_choice: None,
        rounds: 0,
        tested,
        standing_apart: StandingApart::default(),
    };
    if prep.junctions > 0 && rows.len() >= 4 {
        fit_prepared(&mut prep, &counts, min_n, ae.latent_q);
    }
    prep
}

/// Choose `q`, fit all samples, and refit the unusual cells of the reported samples without
/// themselves.
fn fit_prepared(prep: &mut PreparedBbAe<'_>, c: &JunctionCounts, min_n: f64, q: Option<usize>) {
    let n = prep.rows.len();
    prep.standing_apart = samples_standing_apart(&centred_logit(c).0, n);
    prep.q_choice = q.is_none().then(|| select_splice_latent_q(c, min_n));
    prep.q = effective_q(q.or(prep.q_choice.as_ref().map(|c| c.q)).unwrap_or(1), n);
    let fit = fit_bb_autoencoder(c, prep.q);
    prep.rounds = fit.rounds;
    let cohort = HeldOutCohort {
        counts: c,
        fit: &fit,
        min_n,
    };
    prep.held_out = cohort.refit_unusual_cells(prep.n_reported);
    prep.fit = Some(fit);
}

/// Run the `bb-ae` screen over the cohort (reported samples first, `n_reported` of them).
#[must_use]
pub fn screen_bb_ae(
    rows: &[Vec<Fraser2JaccardRow>],
    cfg: &Fraser2OutlierConfig,
    ae: &SpliceAeConfig,
    n_reported: usize,
) -> SpliceAeResult {
    let prep = prepare_bb_ae(rows, cfg, ae, n_reported);
    let (mut cells, order) = (Vec::new(), (0..prep.n_reported).collect::<Vec<_>>());
    let _ = prep.stream_samples::<core::convert::Infallible>(cfg, ae.fdr_method, &order, |_, s| {
        cells.extend_from_slice(s);
        Ok(())
    });
    SpliceAeResult {
        cells,
        q: prep.q,
        q_choice: prep.q_choice,
        junctions: prep.junctions,
        rounds: prep.rounds,
    }
}

#[cfg(test)]
#[path = "splicing_ae_screen_tests.rs"]
mod tests;

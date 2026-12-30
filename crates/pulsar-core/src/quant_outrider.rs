//! `OUTRIDER` / `saseR` Single-Sample Cohort Expression Outlier Caller (`N`-of-`1` LOO
//! latent-factor model, empirical-Bayes moderated `t`, cohort-pooled `t` null, `--null nb-ae`
//! count-scale NB autoencoder, and `NMD`/`MAE` coupling; Brechtmann 2018 *AJHG*; Smyth 2004).

use rayon::prelude::*;
use rustc_hash::FxHashMap;
use serde::{Deserialize, Serialize};

use crate::cohort_guard::{StandingApart, samples_standing_apart};
use crate::fmath;
use crate::outrider_ae::{centred_log, fit_nb_autoencoder, gram_by};
use crate::outrider_null::{fit_pooled_t, map_t_df, moderate_variances, rank_bins};
use crate::outrider_qsel::{LatentQChoice, select_latent_q};
use crate::quant::GeneQuantRecord;
use crate::size_factors::{median, size_factors};
use crate::splicing::{SpliceStrand, power_iter_svd_vec};
use crate::stats::{
    benjamini_hochberg_fdr, benjamini_yekutieli_fdr, negative_binomial_two_sided_p,
    student_t_two_sided_p,
};

/// Configuration for the `OUTRIDER` / `saseR` single-sample cohort expression outlier caller.
#[derive(Debug, Copy, Clone, PartialEq, Serialize, Deserialize)]
pub struct OutriderConfig {
    pub min_median_count: f64,
    pub max_fdr: f64,
    pub min_abs_log2_fc: f64,
    pub latent_q: Option<usize>,
    #[serde(default)]
    pub null: OutriderNull,
    #[serde(default)]
    pub fdr_method: FdrMethod,
}

/// Per-sample `p`-value adjustment (`default = by`).
#[derive(Debug, Default, Copy, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum FdrMethod {
    Bh,
    #[default]
    By,
}

/// Null distribution of the reported `p` value (`default = nb-ae`).
#[derive(Debug, Default, Copy, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum OutriderNull {
    T,
    #[default]
    NbAe,
}

impl Default for OutriderConfig {
    fn default() -> Self {
        Self {
            min_median_count: 10.0,
            max_fdr: 0.05,
            min_abs_log2_fc: 0.0,
            latent_q: None,
            null: OutriderNull::NbAe,
            fdr_method: FdrMethod::By,
        }
    }
}

/// Single-sample cohort expression outlier call.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct OutriderOutlierCall {
    pub sample_idx: usize,
    pub gene_id: String,
    pub gene_name: String,
    pub chrom_id: u8,
    pub strand: SpliceStrand,
    pub observed_tpm: f64,
    pub expected_tpm: f64,
    pub log2_fc: f64,
    pub z_score: f64,
    pub p_value: f64,
    pub padj_fdr: f64,
    pub nmd_mae_coupled: bool,
    pub raw_count: f64,
    pub expected_count: f64,
}

struct ExpressedGeneRow {
    gene_id: String,
    gene_name: String,
    chrom_id: u8,
    strand: SpliceStrand,
    tpms: Vec<f64>,
    ase_fdrs: Vec<f64>,
    counts: Vec<f64>,
    y: Vec<f64>,
}

/// Detect single-sample cohort expression outliers (`OUTRIDER` / `saseR`) across `S >= 3` samples.
#[must_use]
pub fn detect_cohort_expression_outliers(
    cohort: &[Vec<GeneQuantRecord>],
    cfg: &OutriderConfig,
) -> Vec<OutriderOutlierCall> {
    detect_outliers_and_aberrant_samples(cohort, cfg).calls
}

const ABERRANT_FDR: f64 = 0.05;

#[expect(
    clippy::cast_precision_loss,
    reason = "sample and gene counts fit in f64"
)]
fn as_f64(n: usize) -> f64 {
    n as f64
}

/// Calls and sample QC of an expression cohort (`aberrant`: removed; `kept_aberrant`: panel-mode
/// aberrant cases excluded from refit then scored; `no_reads`: subset of `aberrant`; `standing_apart`:
/// isolated profiles from `cohort_guard`).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct OutriderScreen {
    pub calls: Vec<OutriderOutlierCall>,
    pub aberrant: Vec<usize>,
    pub kept_aberrant: Vec<usize>,
    pub no_reads: Vec<usize>,
    pub standing_apart: StandingApart,
}

/// As [`detect_cohort_expression_outliers`], plus the sample QC of [`OutriderScreen`].
#[must_use]
pub fn detect_outliers_and_aberrant_samples(
    cohort: &[Vec<GeneQuantRecord>],
    cfg: &OutriderConfig,
) -> OutriderScreen {
    screen_cohort(cohort, cfg, None)
}

/// Panel-mode screen (`0..n_cases` cases, `n_cases..` panel); aberrant cases kept in `kept_aberrant`.
#[must_use]
pub fn detect_outliers_panel(
    cohort: &[Vec<GeneQuantRecord>],
    cfg: &OutriderConfig,
    n_cases: usize,
) -> OutriderScreen {
    screen_cohort(cohort, cfg, Some(n_cases))
}

fn screen_cohort(
    cohort: &[Vec<GeneQuantRecord>],
    cfg: &OutriderConfig,
    panel_cases: Option<usize>,
) -> OutriderScreen {
    let first = Tested::new(cohort, (0..cohort.len()).collect(), cfg);
    let mut cfg = *cfg;
    if cfg.null == OutriderNull::NbAe && cfg.latent_q.is_none() && first.testable() {
        cfg.latent_q = Some(select_latent_q(&first.counts(), &first.sf).q);
    }
    let (calls, outlying) = first.calls(&cfg, panel_cases, &[]);
    let failed: Vec<usize> = aberrant(&outlying, first.expressed.len())
        .into_iter()
        .map(|s| first.keep[s])
        .collect();
    let (kept_aberrant, removed): (Vec<_>, Vec<_>) = match panel_cases.filter(|&n| n < cohort.len())
    {
        Some(lim) => failed.iter().copied().partition(|&s| s < lim),
        None => (Vec::new(), failed.clone()),
    };
    let mut out = OutriderScreen {
        calls,
        aberrant: [removed.as_slice(), &first.empty].concat(),
        kept_aberrant,
        standing_apart: first.standing_apart(&failed),
        no_reads: first.empty,
    };
    for v in [&mut out.aberrant, &mut out.kept_aberrant, &mut out.no_reads] {
        v.sort_unstable();
    }
    if !failed.is_empty() {
        let keep: Vec<_> = first
            .keep
            .into_iter()
            .filter(|s| !failed.contains(s))
            .collect();
        let refit = Tested::new(cohort, keep, &cfg);
        let extras: Vec<_> = out
            .kept_aberrant
            .iter()
            .map(|&s| build_extra(&cohort[s], &refit.expressed, s))
            .collect();
        out.calls = refit.calls(&cfg, panel_cases, &extras).0;
    }
    out
}

/// Held-out aberrant case aligned to a refit's expressed genes: `(raw_count, tpm, ase_fdr)`.
struct ExtraSample {
    idx: usize,
    rows: Vec<(f64, f64, f64)>,
    sf: f64,
}

fn build_extra(
    sample: &[GeneQuantRecord],
    expressed: &[ExpressedGeneRow],
    idx: usize,
) -> ExtraSample {
    let by_id: FxHashMap<&str, &GeneQuantRecord> =
        sample.iter().map(|r| (r.gene_id.as_str(), r)).collect();
    let (mut rows, mut ratios) = (Vec::with_capacity(expressed.len()), Vec::new());
    for g in expressed {
        let row = by_id.get(g.gene_id.as_str()).map_or((0.0, 0.0, 1.0), |r| {
            (f64::from(r.raw_fragments), r.tpm.max(0.0), r.ase_padj_fdr)
        });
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

fn aberrant(outlying: &[usize], tested: usize) -> Vec<usize> {
    let per: Vec<f64> = outlying.iter().copied().map(as_f64).collect();
    let cut = (0.005 * as_f64(tested)).ceil().max(5.0 * median(&per));
    (0..per.len()).filter(|&s| per[s] > cut).collect()
}

struct Tested {
    keep: Vec<usize>,
    empty: Vec<usize>,
    expressed: Vec<ExpressedGeneRow>,
    sf: Vec<f64>,
}

impl Tested {
    fn new(cohort: &[Vec<GeneQuantRecord>], mut keep: Vec<usize>, cfg: &OutriderConfig) -> Self {
        let has_reads = |s: &usize| cohort[*s].iter().any(|r| r.raw_fragments > 0);
        let mut empty: Vec<usize> = keep.extract_if(.., |s| !has_reads(s)).collect();
        let mut expressed;
        loop {
            let sub: Vec<&[GeneQuantRecord]> = keep.iter().map(|&s| cohort[s].as_slice()).collect();
            expressed = collect_expressed_genes(&sub, cfg.min_median_count);
            let blank: Vec<usize> = (0..keep.len())
                .filter(|&s| expressed.iter().all(|g| g.counts[s] <= 0.0))
                .collect();
            if expressed.is_empty() || blank.is_empty() {
                break;
            }
            empty.extend(blank.iter().rev().map(|&s| keep.remove(s)));
        }
        let sf = normalise(&mut expressed, keep.len());
        Self {
            keep,
            empty,
            expressed,
            sf,
        }
    }

    fn testable(&self) -> bool {
        self.keep.len() >= 3 && !self.expressed.is_empty()
    }
    fn counts(&self) -> Vec<Vec<f64>> {
        self.expressed.iter().map(|g| g.counts.clone()).collect()
    }

    fn standing_apart(&self, failed: &[usize]) -> StandingApart {
        let ln_sf: Vec<f64> = self.sf.iter().copied().map(fmath::ln).collect();
        let mut apart =
            samples_standing_apart(&centred_log(&self.counts(), &ln_sf).0, self.keep.len());
        for grp in &mut apart.groups {
            for s in grp.iter_mut() {
                *s = self.keep[*s];
            }
            grp.retain(|s| !failed.contains(s));
        }
        apart.groups.retain(|g| !g.is_empty());
        apart
    }

    fn calls(
        &self,
        cfg: &OutriderConfig,
        case_limit: Option<usize>,
        extras: &[ExtraSample],
    ) -> (Vec<OutriderOutlierCall>, Vec<usize>) {
        if !self.testable() {
            return (Vec::new(), Vec::new());
        }
        let (mut out, mut outlying) = (Vec::new(), Vec::with_capacity(self.keep.len()));
        let all = match cfg.null {
            OutriderNull::NbAe => {
                nbae_statistics(&self.expressed, &self.sf, cfg.latent_q.unwrap_or(1), extras)
            }
            OutriderNull::T => loo_statistics(&self.expressed, &self.sf, cfg, extras),
        };
        for (s, stats) in all.into_iter().enumerate() {
            let p_vals: Vec<f64> = stats.iter().map(|c| c.4).collect();
            let padj = match cfg.fdr_method {
                FdrMethod::Bh => benjamini_hochberg_fdr(&p_vals),
                FdrMethod::By => benjamini_yekutieli_fdr(&p_vals),
            };
            let extra = s.checked_sub(self.keep.len()).map(|i| &extras[i]);
            if extra.is_none() {
                outlying.push(padj.iter().filter(|&&p| p <= ABERRANT_FDR).count());
                if case_limit.is_some_and(|lim| self.keep[s] >= lim) {
                    continue;
                }
            }
            for (c, p) in stats.into_iter().zip(padj) {
                if p <= cfg.max_fdr && c.2.abs() >= cfg.min_abs_log2_fc {
                    out.push(self.make_call(s, extra, c, p));
                }
            }
        }
        out.sort_by(|a, b| {
            a.padj_fdr
                .total_cmp(&b.padj_fdr)
                .then_with(|| a.p_value.total_cmp(&b.p_value))
                .then_with(|| (a.sample_idx, &a.gene_id).cmp(&(b.sample_idx, &b.gene_id)))
        });
        (out, outlying)
    }

    fn make_call(
        &self,
        s: usize,
        extra: Option<&ExtraSample>,
        stat: RawOutriderCall,
        padj_fdr: f64,
    ) -> OutriderOutlierCall {
        let (gi, exp_norm, log2_fc, z_score, p_value) = stat;
        let g = &self.expressed[gi];
        let (sample_idx, raw_count, observed_tpm, ase_fdr, sf, tpc) = match extra {
            Some(ex) => {
                let (cnt, tpm, fdr) = ex.rows[gi];
                let ratio = if cnt > 0.0 {
                    tpm / (cnt / ex.sf)
                } else {
                    tpm_per_count(g, None)
                };
                (ex.idx, cnt, tpm, fdr, ex.sf, ratio)
            }
            None => (
                self.keep[s],
                g.counts[s],
                g.tpms[s],
                g.ase_fdrs[s],
                self.sf[s],
                tpm_per_count(g, Some(s)),
            ),
        };
        OutriderOutlierCall {
            sample_idx,
            gene_id: g.gene_id.clone(),
            gene_name: g.gene_name.clone(),
            chrom_id: g.chrom_id,
            strand: g.strand,
            observed_tpm,
            expected_tpm: exp_norm * tpc,
            log2_fc,
            z_score,
            p_value,
            padj_fdr,
            nmd_mae_coupled: log2_fc <= -0.50 && ase_fdr <= 0.05,
            raw_count,
            expected_count: exp_norm * sf,
        }
    }
}

fn collect_expressed_genes<S: AsRef<[GeneQuantRecord]>>(
    cohort: &[S],
    min_median_count: f64,
) -> Vec<ExpressedGeneRow> {
    let n = cohort.len();
    let mut rows: Vec<ExpressedGeneRow> = Vec::new();
    let mut idx_map: FxHashMap<String, usize> = FxHashMap::default();
    for (s, sample) in cohort.iter().enumerate() {
        for r in sample.as_ref() {
            let gi = *idx_map.entry(r.gene_id.clone()).or_insert_with(|| {
                let id = rows.len();
                rows.push(ExpressedGeneRow {
                    gene_id: r.gene_id.clone(),
                    gene_name: r.gene_name.clone(),
                    chrom_id: r.chrom_id,
                    strand: r.strand,
                    tpms: vec![0.0; n],
                    ase_fdrs: vec![1.0; n],
                    counts: vec![0.0; n],
                    y: Vec::new(),
                });
                id
            });
            rows[gi].tpms[s] = r.tpm.max(0.0);
            rows[gi].ase_fdrs[s] = r.ase_padj_fdr;
            rows[gi].counts[s] = f64::from(r.raw_fragments);
        }
    }
    rows.retain(|g| median(&g.counts) >= min_median_count);
    rows.sort_by(|a, b| a.gene_id.cmp(&b.gene_id));
    rows
}

fn normalise(expressed: &mut [ExpressedGeneRow], n: usize) -> Vec<f64> {
    let counts: Vec<&[f64]> = expressed.iter().map(|g| g.counts.as_slice()).collect();
    let sf = size_factors(&counts, n);
    for g in expressed {
        g.y = g
            .counts
            .iter()
            .zip(&sf)
            .map(|(c, s)| fmath::log2(c / s + 1.0))
            .collect();
    }
    sf
}

fn tpm_per_count(g: &ExpressedGeneRow, s: Option<usize>) -> f64 {
    if let Some(i) = s
        && g.counts[i] > 0.0
    {
        return g.tpms[i] / (fmath::exp2(g.y[i]) - 1.0);
    }
    let pos: Vec<f64> = (0..g.y.len())
        .filter(|&i| g.counts[i] > 0.0)
        .map(|i| g.tpms[i] / (fmath::exp2(g.y[i]) - 1.0))
        .collect();
    median(&pos)
}

fn sample_gram(expressed: &[ExpressedGeneRow], n: usize) -> Vec<f64> {
    gram_by(expressed, n, |g| g.y.as_slice())
}

fn centred_gram(gram: &[f64], n: usize, keep: &[usize]) -> Vec<f64> {
    let w = keep.len();
    let rsum: Vec<f64> = keep
        .iter()
        .map(|&i| keep.iter().map(|&k| gram[i * n + k]).sum())
        .collect();
    let (total, wf) = (rsum.iter().sum::<f64>(), as_f64(w));
    let mut out = vec![0.0_f64; w * w];
    for (r, &i) in keep.iter().enumerate() {
        for (c, &j) in keep.iter().enumerate() {
            out[r * w + c] = gram[i * n + j] - (rsum[r] + rsum[c]) / wf + total / (wf * wf);
        }
    }
    out
}

type LooStat = (usize, f64, f64, f64);

struct GeneFit {
    mean: f64,
    proj: Vec<f64>,
    rss: f64,
}

fn loo_factors(gram: &[f64], keep: &[usize], n_factors: usize) -> (Vec<Vec<f64>>, Vec<f64>) {
    let mut centred = centred_gram(gram, gram.len().isqrt(), keep);
    let (mut basis, mut sing) = (Vec::with_capacity(n_factors), Vec::with_capacity(n_factors));
    for _ in 0..n_factors {
        let (lambda, vec) = power_iter_svd_vec(&mut centred, keep.len(), &basis);
        sing.push(lambda.max(1e-12).sqrt());
        basis.push(vec);
    }
    (basis, sing)
}

fn fit_gene(gene: &ExpressedGeneRow, keep: &[usize], basis: &[Vec<f64>]) -> GeneFit {
    let mean = keep.iter().map(|&k| gene.y[k]).sum::<f64>() / as_f64(keep.len());
    let resid: Vec<f64> = keep.iter().map(|&k| gene.y[k] - mean).collect();
    let proj: Vec<f64> = basis
        .iter()
        .map(|v| resid.iter().zip(v).map(|(x, y)| x * y).sum())
        .collect();
    let rss = resid.iter().map(|x| x * x).sum::<f64>() - proj.iter().map(|x| x * x).sum::<f64>();
    GeneFit {
        mean,
        proj,
        rss: rss.max(0.0),
    }
}

#[cfg(test)]
fn loo_sample(
    rows: &[ExpressedGeneRow],
    gram: &[f64],
    held: usize,
    keep: &[usize],
    q: usize,
) -> Vec<LooStat> {
    let ys: Vec<f64> = rows.iter().map(|r| r.y[held]).collect();
    loo_sample_y(rows, gram, &ys, keep, q)
}

fn loo_sample_y(
    expressed: &[ExpressedGeneRow],
    gram: &[f64],
    held_y: &[f64],
    keep: &[usize],
    n_factors: usize,
) -> Vec<LooStat> {
    let (basis, sing) = loo_factors(gram, keep, n_factors);
    let fits: Vec<_> = expressed
        .iter()
        .map(|g| fit_gene(g, keep, &basis))
        .collect();
    let scores: Vec<f64> = (0..basis.len())
        .map(|k| {
            let dot: f64 = held_y
                .iter()
                .zip(&fits)
                .map(|(&y, f)| f.proj[k] * (y - f.mean))
                .sum();
            dot / (sing[k] * sing[k])
        })
        .collect();
    let df = (as_f64(keep.len()) - 1.0 - as_f64(basis.len())).max(1.0);
    let (s2, level): (Vec<_>, Vec<_>) = fits.iter().map(|f| (f.rss / df, f.mean)).unzip();
    let (post, dtot, flag) = moderate_variances(&s2, df, &level);
    let infl0 = 1.0 + 1.0 / as_f64(keep.len());
    held_y
        .iter()
        .zip(fits.iter().zip(&post))
        .enumerate()
        .map(|(gi, (&yh, (fit, &var)))| {
            let r = yh - fit.mean;
            let (mut off, mut x2) = (0.0, 0.0);
            for ((p, x), sg) in fit.proj.iter().zip(&scores).zip(&sing) {
                let xk = x - p * r / (sg * sg);
                off += p * xk;
                x2 += xk * xk;
            }
            let (pred, resid) = (fit.mean + off, r - off);
            let t = resid / (var * (infl0 + x2)).max(1e-18).sqrt();
            let t = if flag[gi] { map_t_df(t, df, dtot) } else { t };
            (gi, (fmath::exp2(pred) - 1.0).max(0.0), resid, t)
        })
        .collect()
}

type RawOutriderCall = (usize, f64, f64, f64, f64);

fn nbae_statistics(
    expressed: &[ExpressedGeneRow],
    sf: &[f64],
    q: usize,
    extras: &[ExtraSample],
) -> Vec<Vec<RawOutriderCall>> {
    let counts: Vec<Vec<f64>> = expressed.iter().map(|g| g.counts.clone()).collect();
    let fit = fit_nb_autoencoder(&counts, sf, q);
    let n = as_f64(sf.len());
    let per_gene: Vec<Vec<(f64, f64, f64, f64)>> = (counts.par_iter().zip(&fit.mu))
        .zip(&fit.theta)
        .enumerate()
        .map(|(g, ((k, mu), &th))| {
            let l: Vec<f64> = k
                .iter()
                .zip(mu)
                .map(|(k, m)| fmath::log2((k + 1.0) / (m + 1.0)))
                .collect();
            let mean = l.iter().sum::<f64>() / n;
            let sd = (l.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / (n - 1.0))
                .sqrt()
                .max(1e-12);
            let mut row = Vec::with_capacity(sf.len() + extras.len());
            for (((&k, &m), &s), &lf) in k.iter().zip(mu).zip(sf).zip(&l) {
                row.push((
                    m / s,
                    lf,
                    (lf - mean) / sd,
                    negative_binomial_two_sided_p(k, m, 1.0 / th),
                ));
            }
            if !extras.is_empty() {
                let b = fmath::exp(
                    mu.iter()
                        .zip(sf)
                        .map(|(m, s)| fmath::ln(m / s))
                        .sum::<f64>()
                        / n,
                );
                for e in extras {
                    let (ke, me) = (e.rows[g].0, b * e.sf);
                    let lf = fmath::log2((ke + 1.0) / (me + 1.0));
                    row.push((
                        b,
                        lf,
                        (lf - mean) / sd,
                        negative_binomial_two_sided_p(ke, me, 1.0 / th),
                    ));
                }
            }
            row
        })
        .collect();
    (0..sf.len() + extras.len())
        .map(|s| {
            per_gene
                .iter()
                .enumerate()
                .map(|(g, r)| (g, r[s].0, r[s].1, r[s].2, r[s].3))
                .collect()
        })
        .collect()
}

/// The automatic `--null nb-ae` latent dimension on `cohort` (`None` if untestable).
#[must_use]
pub fn auto_nb_ae_latent_q(
    cohort: &[Vec<GeneQuantRecord>],
    cfg: &OutriderConfig,
) -> Option<LatentQChoice> {
    let t = Tested::new(cohort, (0..cohort.len()).collect(), cfg);
    t.testable().then(|| select_latent_q(&t.counts(), &t.sf))
}

const STRATA: (usize, usize) = (5, 3);

fn loo_statistics(
    expressed: &[ExpressedGeneRow],
    sf: &[f64],
    cfg: &OutriderConfig,
    extras: &[ExtraSample],
) -> Vec<Vec<RawOutriderCall>> {
    let (n, gram) = (sf.len(), sample_gram(expressed, sf.len()));
    let q = cfg
        .latent_q
        .unwrap_or_else(|| n.div_euclid(5).clamp(5, 20))
        .min(n.saturating_sub(3));
    let mut per: Vec<Vec<LooStat>> = (0..n)
        .into_par_iter()
        .map(|s| {
            let keep: Vec<usize> = (0..n).filter(|&k| k != s).collect();
            let y: Vec<f64> = expressed.iter().map(|g| g.y[s]).collect();
            loo_sample_y(expressed, &gram, &y, &keep, q)
        })
        .collect();
    let stratum = null_strata(expressed);
    let mut buckets: Vec<Vec<f64>> = vec![Vec::new(); STRATA.0 * STRATA.1 * 2];
    for x in per.iter().flatten() {
        buckets[stratum[x.0] * 2 + usize::from(x.3 < 0.0)].extend([x.3.abs(), -x.3.abs()]);
    }
    let nulls: Vec<(f64, f64)> = buckets.par_iter().map(|half| fit_pooled_t(half)).collect();
    if !extras.is_empty() {
        let all_keep: Vec<usize> = (0..n).collect();
        for e in extras {
            let y: Vec<f64> = e
                .rows
                .iter()
                .map(|r| fmath::log2(r.0 / e.sf + 1.0))
                .collect();
            per.push(loo_sample_y(expressed, &gram, &y, &all_keep, q));
        }
    }
    per.into_iter()
        .map(|rows| {
            rows.into_iter()
                .map(|(g, ec, lfc, t)| {
                    let (sc, nu) = nulls[stratum[g] * 2 + usize::from(t < 0.0)];
                    (
                        g,
                        ec,
                        lfc,
                        t / sc,
                        student_t_two_sided_p(t / sc, nu).min(1.0),
                    )
                })
                .collect()
        })
        .collect()
}

fn null_strata(expressed: &[ExpressedGeneRow]) -> Vec<usize> {
    let (level, spread): (Vec<f64>, Vec<f64>) = expressed
        .iter()
        .map(|g| {
            let r: Vec<f64> = g.counts.iter().map(|c| fmath::log2(c + 1.0)).collect();
            let m = median(&r);
            let mad = median(&r.iter().map(|x| (x - m).abs()).collect::<Vec<_>>());
            (r.iter().sum::<f64>() / as_f64(r.len()), mad)
        })
        .unzip();
    let (e, d) = (rank_bins(&level, STRATA.0), rank_bins(&spread, STRATA.1));
    e.iter().zip(&d).map(|(a, b)| a * STRATA.1 + b).collect()
}

#[cfg(test)]
#[path = "quant_outrider_tests.rs"]
mod tests;

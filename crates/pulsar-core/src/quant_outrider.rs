//! `OUTRIDER` / `saseR` Single-Sample Cohort Expression Outlier Caller (`N`-of-`1` leave-one-out
//! latent-factor model, empirical-Bayes moderated deleted-residual `t`, cohort-pooled `t` null, and
//! `NMD`/`MAE` Coupling).
//!
//! Per held-out sample `s`, gene means and the top `q` sample factors are fitted on the other samples
//! only (so an outlier neither shrinks itself by `1 - leverage` nor inflates its own gene variance);
//! the deleted residual of `s` is scaled by the moderated gene SD and its prediction variance
//! (Brechtmann 2018 *AJHG* for the outlier model; Smyth 2004 for moderation). `p` values come from
//! a Student-`t` fitted to all statistics of the cohort per stratum (expression quintile x gene-MAD
//! tercile) and sign (`outrider_null`). `--null nb-ae` ([`OutriderNull::NbAe`]) replaces the LOO model
//! with an in-sample count-scale NB autoencoder mean and per-gene ML dispersion, `p` the two-sided
//! negative-binomial tail of the raw count (`outrider_ae`, Brechtmann 2018, #367). Per-sample BH or BY (`--fdr-method`; OUTRIDER
//! uses BY). Input: raw fragment counts, median-of-ratios size factors.

use rayon::prelude::*;
use rustc_hash::{FxHashMap, FxHashSet};
use serde::{Deserialize, Serialize};

use crate::cohort_guard::{StandingApart, samples_standing_apart};
use crate::fmath;
use crate::outrider_ae::{centred_log, fit_nb_autoencoder};
use crate::outrider_null::{fit_pooled_t, map_t_df, moderate_variances, rank_bins};
use crate::outrider_qsel::{LatentQChoice, select_latent_q};
use crate::quant::{GeneQuantRecord, ToxicExonCandidate};
use crate::size_factors::{median, size_factors};
use crate::splicing::{SpliceStrand, power_iter_svd_vec};
use crate::stats::{
    benjamini_hochberg_fdr, benjamini_yekutieli_fdr, negative_binomial_two_sided_p,
    student_t_two_sided_p,
};

/// Configuration for the `OUTRIDER` / `saseR` single-sample cohort expression outlier caller.
#[derive(Debug, Copy, Clone, PartialEq, Serialize, Deserialize)]
pub struct OutriderConfig {
    /// Minimum cohort median of raw fragment counts for a gene to be tested (`default = 10`).
    pub min_median_count: f64,
    /// Per-sample Benjamini-Hochberg adjusted FDR threshold (`default = 0.05`).
    pub max_fdr: f64,
    /// Minimum absolute leave-one-out `|log2_fc|` threshold (`default = 0`, as `OUTRIDER`).
    pub min_abs_log2_fc: f64,
    /// Optional explicit latent confounder dimension `q` (`None`: `--null t` uses `n/5` clamped to
    /// `[5, 20]`, `--null nb-ae` the automatic choice of `outrider_qsel`).
    pub latent_q: Option<usize>,
    /// Null for the reported `p` (`default = nb-ae` since v0.22).
    #[serde(default)]
    pub null: OutriderNull,
    /// Per-sample multiple-testing adjustment (`default = bh`).
    #[serde(default)]
    pub fdr_method: FdrMethod,
}

/// Per-sample `p`-value adjustment.
#[derive(Debug, Default, Copy, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum FdrMethod {
    /// Benjamini-Hochberg.
    #[default]
    Bh,
    /// Benjamini-Yekutieli (arbitrary dependence; `OUTRIDER`'s default).
    By,
}

/// Null distribution of the reported `p` value.
#[derive(Debug, Default, Copy, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum OutriderNull {
    /// Stratum-pooled Student-`t` on the moderated LOO statistic (the v0.21 default).
    T,
    /// Two-sided NB tail under an in-sample count-scale NB autoencoder mean and ML `theta`
    /// (Brechtmann 2018; `outrider_ae`), no `t` guard (#367). The default since v0.22.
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
            fdr_method: FdrMethod::Bh,
        }
    }
}

/// Single-sample cohort expression outlier call (`OUTRIDER` / `saseR` LOO `t`-test).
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
}

struct ExpressedGeneRow {
    gene_id: String,
    gene_name: String,
    chrom_id: u8,
    strand: SpliceStrand,
    tpms: Vec<f64>,
    ase_fdrs: Vec<f64>,
    /// Raw fragment counts.
    counts: Vec<f64>,
    /// `log2(K / s + 1)` with median-of-ratios size factors `s` (set by `normalise`).
    y: Vec<f64>,
    has_toxic: bool,
}

/// Detect single-sample cohort expression outliers (`OUTRIDER` / `saseR`) across `S >= 3` samples.
#[must_use]
pub fn detect_cohort_expression_outliers(
    cohort: &[Vec<GeneQuantRecord>],
    toxic_exons: &[ToxicExonCandidate],
    cfg: &OutriderConfig,
) -> Vec<OutriderOutlierCall> {
    detect_outliers_and_aberrant_samples(cohort, toxic_exons, cfg).calls
}

/// Adjusted `p` at or below which a gene counts towards an aberrant sample, whatever is reported.
const ABERRANT_FDR: f64 = 0.05;

/// Calls and sample QC of an expression cohort.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct OutriderScreen {
    pub calls: Vec<OutriderOutlierCall>,
    /// Aberrant samples, ascending: without reads in the tested genes, or with more outlying genes
    /// (adjusted `p <= 0.05`, whatever the output filters) than `max(0.5 % of tested genes, 5 x the
    /// cohort median count)`. That is a whole-sample failure (`OUTRIDER` / `DROP` "aberrant
    /// samples"), not a set of gene outliers: they are left out of the factors and the null, have no
    /// calls, and the others are re-tested.
    pub aberrant: Vec<usize>,
    /// Those of `aberrant` that have no reads in the tested genes.
    pub no_reads: Vec<usize>,
    /// Other samples whose profile no other sample shares (`cohort_guard`):
    /// probably failed, but hidden by a latent factor of their own. They stay in the model and keep
    /// their calls; few calls there are no evidence of normal expression.
    pub standing_apart: StandingApart,
}

/// As [`detect_cohort_expression_outliers`], plus the sample QC of [`OutriderScreen`].
#[must_use]
pub fn detect_outliers_and_aberrant_samples(
    cohort: &[Vec<GeneQuantRecord>],
    toxic_exons: &[ToxicExonCandidate],
    cfg: &OutriderConfig,
) -> OutriderScreen {
    let first = Tested::new(cohort, (0..cohort.len()).collect(), toxic_exons, cfg);
    let mut cfg = *cfg;
    if cfg.null == OutriderNull::NbAe && cfg.latent_q.is_none() && first.testable() {
        // One `q` for both rounds.
        cfg.latent_q = Some(select_latent_q(&first.counts(), &first.sf).q);
    }
    let (calls, outlying) = first.calls(&cfg);
    let failed: Vec<usize> = (aberrant(&outlying, first.expressed.len()).into_iter())
        .map(|s| first.keep[s])
        .collect();
    let mut out = OutriderScreen {
        calls,
        aberrant: [failed.as_slice(), &first.empty].concat(),
        standing_apart: first.standing_apart(&failed),
        no_reads: first.empty,
    };
    out.aberrant.sort_unstable();
    out.no_reads.sort_unstable();
    if !failed.is_empty() {
        let mut keep = first.keep;
        keep.retain(|s| !failed.contains(s));
        out.calls = Tested::new(cohort, keep, toxic_exons, &cfg).calls(&cfg).0;
    }
    out
}

/// Samples (positions in `outlying`, their numbers of outlying genes) above the aberrant cut.
#[expect(
    clippy::cast_precision_loss,
    reason = "gene and call counts fit in f64"
)]
fn aberrant(outlying: &[usize], tested: usize) -> Vec<usize> {
    let per: Vec<f64> = outlying.iter().map(|&c| c as f64).collect();
    let cut = (0.005 * tested as f64).ceil().max(5.0 * median(&per));
    (0..per.len()).filter(|&s| per[s] > cut).collect()
}

/// The samples and genes of one test round, normalised.
struct Tested {
    /// Samples with reads in the expressed genes (indices into the cohort, reported as such).
    keep: Vec<usize>,
    /// Samples without: they have no size factor and cannot be tested.
    empty: Vec<usize>,
    expressed: Vec<ExpressedGeneRow>,
    sf: Vec<f64>,
}

impl Tested {
    fn new(
        cohort: &[Vec<GeneQuantRecord>],
        mut keep: Vec<usize>,
        toxic_exons: &[ToxicExonCandidate],
        cfg: &OutriderConfig,
    ) -> Self {
        let has_reads = |s: &usize| cohort[*s].iter().any(|r| r.raw_fragments > 0);
        let mut empty: Vec<usize> = keep.extract_if(.., |s| !has_reads(s)).collect();
        let mut expressed;
        loop {
            // The gene filter depends on the samples, so it is repeated without the empty ones.
            let sub: Vec<&[GeneQuantRecord]> = keep.iter().map(|&s| cohort[s].as_slice()).collect();
            expressed = collect_expressed_genes(&sub, toxic_exons, cfg.min_median_count);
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

    /// Groups of kept samples that stand apart (cohort indices), without those already `failed`.
    fn standing_apart(&self, failed: &[usize]) -> StandingApart {
        let ln_sf: Vec<f64> = self.sf.iter().copied().map(fmath::ln).collect();
        let rows = centred_log(&self.counts(), &ln_sf).0;
        let mut apart = samples_standing_apart(&rows, self.keep.len());
        apart.groups = (apart.groups.into_iter())
            .map(|g| {
                (g.into_iter().map(|s| self.keep[s]))
                    .filter(|s| !failed.contains(s))
                    .collect::<Vec<_>>()
            })
            .filter(|g| !g.is_empty())
            .collect();
        apart
    }

    /// Calls passing the output filters, and the number of outlying genes of each kept sample.
    fn calls(&self, cfg: &OutriderConfig) -> (Vec<OutriderOutlierCall>, Vec<usize>) {
        if !self.testable() {
            return (Vec::new(), Vec::new());
        }
        let (mut out, mut outlying) = (Vec::new(), Vec::with_capacity(self.keep.len()));
        for (s, stats) in
            (sample_statistics(&self.expressed, &self.sf, cfg).into_iter()).enumerate()
        {
            let p_vals: Vec<f64> = stats.iter().map(|c| c.4).collect();
            let padj = adjust_p(&p_vals, cfg.fdr_method);
            outlying.push(padj.iter().filter(|&&p| p <= ABERRANT_FDR).count());
            out.extend(
                (stats.into_iter().zip(padj))
                    .filter(|(c, p)| *p <= cfg.max_fdr && c.2.abs() >= cfg.min_abs_log2_fc)
                    .map(|(c, p)| self.call(s, c, p)),
            );
        }
        out.sort_by(|a, b| {
            a.padj_fdr
                .total_cmp(&b.padj_fdr)
                .then_with(|| a.p_value.total_cmp(&b.p_value))
                .then_with(|| (a.sample_idx, &a.gene_id).cmp(&(b.sample_idx, &b.gene_id)))
        });
        (out, outlying)
    }

    fn call(&self, s: usize, stat: RawOutriderCall, padj_fdr: f64) -> OutriderOutlierCall {
        let (g_idx, expected_count, log2_fc, z_score, p_value) = stat;
        let g = &self.expressed[g_idx];
        OutriderOutlierCall {
            sample_idx: self.keep[s],
            gene_id: g.gene_id.clone(),
            gene_name: g.gene_name.clone(),
            chrom_id: g.chrom_id,
            strand: g.strand,
            observed_tpm: g.tpms[s],
            expected_tpm: expected_count * tpm_per_count(g, s),
            log2_fc,
            z_score,
            p_value,
            padj_fdr,
            nmd_mae_coupled: log2_fc <= -0.50 && (g.ase_fdrs[s] <= 0.05 || g.has_toxic),
        }
    }
}

fn collect_expressed_genes<S: AsRef<[GeneQuantRecord]>>(
    cohort: &[S],
    toxic_exons: &[ToxicExonCandidate],
    min_median_count: f64,
) -> Vec<ExpressedGeneRow> {
    let n_samples = cohort.len();
    let toxic_genes: FxHashSet<&str> = toxic_exons.iter().map(|t| t.gene_id.as_str()).collect();
    let mut meta: Vec<(String, String, u8, SpliceStrand)> = Vec::new();
    let mut idx_map: FxHashMap<String, usize> = FxHashMap::default();
    for r in cohort.iter().flat_map(AsRef::as_ref) {
        if !idx_map.contains_key(&r.gene_id) {
            idx_map.insert(r.gene_id.clone(), meta.len());
            meta.push((r.gene_id.clone(), r.gene_name.clone(), r.chrom_id, r.strand));
        }
    }
    let mut vals = vec![vec![(0.0_f64, 1.0_f64, 0.0_f64); n_samples]; meta.len()];
    for (s, sample) in cohort.iter().enumerate() {
        for r in sample.as_ref() {
            if let Some(&g_idx) = idx_map.get(&r.gene_id) {
                vals[g_idx][s] = (r.tpm.max(0.0), r.ase_padj_fdr, f64::from(r.raw_fragments));
            }
        }
    }
    meta.into_iter()
        .zip(vals)
        .filter_map(|((gene_id, gene_name, chrom_id, strand), v)| {
            let counts: Vec<f64> = v.iter().map(|x| x.2).collect();
            if median(&counts) < min_median_count {
                return None;
            }
            let has_toxic = toxic_genes.contains(gene_id.as_str());
            Some(ExpressedGeneRow {
                gene_id,
                gene_name,
                chrom_id,
                strand,
                tpms: v.iter().map(|x| x.0).collect(),
                ase_fdrs: v.iter().map(|x| x.1).collect(),
                counts,
                y: Vec::new(),
                has_toxic,
            })
        })
        .collect()
}

/// Size factors of the expressed genes ([`size_factors`]); sets `y = log2(K/s + 1)`.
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

/// TPM per normalised count of `g` in sample `s` (the gene's cohort median if `s` has no count).
fn tpm_per_count(g: &ExpressedGeneRow, s: usize) -> f64 {
    let ratio = |i: usize| g.tpms[i] / (fmath::exp2(g.y[i]) - 1.0);
    if g.counts[s] > 0.0 {
        return ratio(s);
    }
    let pos: Vec<f64> = (0..g.y.len())
        .filter(|&i| g.counts[i] > 0.0)
        .map(ratio)
        .collect();
    median(&pos)
}

/// Uncentred sample Gram matrix `Y^T Y` (`n x n`, row-major) of the expressed genes.
fn sample_gram(expressed: &[ExpressedGeneRow], n: usize) -> Vec<f64> {
    let mut gram = vec![0.0_f64; n * n];
    for g in expressed {
        for (r, &yr) in g.y.iter().enumerate() {
            for (dst, &yc) in gram[r * n..(r + 1) * n].iter_mut().zip(&g.y) {
                *dst += yr * yc;
            }
        }
    }
    gram
}

/// Gram of the samples in `keep`, each row centred on its mean over `keep` (from `Y^T Y` alone).
#[expect(clippy::cast_precision_loss, reason = "sample count fits in f64")]
fn centred_gram(gram: &[f64], n: usize, keep: &[usize]) -> Vec<f64> {
    let width = keep.len();
    let row_sums: Vec<f64> = keep
        .iter()
        .map(|&i| keep.iter().map(|&k| gram[i * n + k]).sum())
        .collect();
    let total: f64 = row_sums.iter().sum();
    let wf = width as f64;
    let mut out = vec![0.0_f64; width * width];
    for (r, &i) in keep.iter().enumerate() {
        for (col, &j) in keep.iter().enumerate() {
            out[r * width + col] =
                gram[i * n + j] - (row_sums[r] + row_sums[col]) / wf + total / (wf * wf);
        }
    }
    out
}

/// Latent dimension: explicit, else `n/5` clamped to `[5, 20]` (real cohorts carry ~20 factors, `GTEx`;
/// a Marchenko-Pastur cut kept too few at `n = 100` and left factor structure in the residuals).
fn choose_latent_q(n: usize, latent_q: Option<usize>) -> usize {
    latent_q
        .unwrap_or_else(|| n.div_euclid(5).clamp(5, 20))
        .min(n.saturating_sub(3))
}

/// Per-gene LOO outcome for one held-out sample: `(gene, expected normalised count, log2 FC, t)`.
type LooStat = (usize, f64, f64, f64);

/// One gene fitted on the kept samples: mean, projections on the factors, residual sum of squares.
struct GeneFit {
    mean: f64,
    proj: Vec<f64>,
    rss: f64,
}

/// Top `n_factors` sample factors (unit vectors over `keep`) and their singular values.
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

#[expect(clippy::cast_precision_loss, reason = "sample count fits in f64")]
fn fit_gene(gene: &ExpressedGeneRow, keep: &[usize], basis: &[Vec<f64>]) -> GeneFit {
    let mean = keep.iter().map(|&k| gene.y[k]).sum::<f64>() / keep.len() as f64;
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

/// Leave-one-out statistics of sample `held` (`keep` = all other samples).
#[expect(clippy::cast_precision_loss, reason = "sample count fits in f64")]
fn loo_sample(
    expressed: &[ExpressedGeneRow],
    gram: &[f64],
    held: usize,
    keep: &[usize],
    n_factors: usize,
) -> Vec<LooStat> {
    let (basis, sing) = loo_factors(gram, keep, n_factors);
    let fits: Vec<GeneFit> = expressed
        .iter()
        .map(|g| fit_gene(g, keep, &basis))
        .collect();
    // Factor score of `held`: sum_g u_gk (y_g,held - mean_g) / sigma_k, u_gk = proj_gk / sigma_k.
    let scores: Vec<f64> = (0..basis.len())
        .map(|k| {
            let dot: f64 = expressed
                .iter()
                .zip(&fits)
                .map(|(gene, fit)| fit.proj[k] * (gene.y[held] - fit.mean))
                .sum();
            dot / (sing[k] * sing[k])
        })
        .collect();
    let df = (keep.len() as f64 - 1.0 - basis.len() as f64).max(1.0);
    let s2: Vec<f64> = fits.iter().map(|f| f.rss / df).collect();
    let level: Vec<f64> = fits.iter().map(|f| f.mean).collect();
    let (post, dtot, flag) = moderate_variances(&s2, df, &level);
    let infl0 = 1.0 + 1.0 / keep.len() as f64;
    expressed
        .iter()
        .zip(fits.iter().zip(&post))
        .enumerate()
        .map(|(gi, (gene, (fit, &var)))| {
            let r = gene.y[held] - fit.mean;
            // Scores without gene g's own term, else g predicts itself (shrinks by its leverage).
            let (mut off, mut x2) = (0.0, 0.0);
            for ((p, x), sg) in fit.proj.iter().zip(&scores).zip(&sing) {
                let xk = x - p * r / (sg * sg);
                off += p * xk;
                x2 += xk * xk;
            }
            let (pred, resid) = (fit.mean + off, r - off);
            let t = resid / (var * (infl0 + x2)).max(1e-18).sqrt();
            // Unshrunk (hypervariable) genes: t(df) -> t(d + d0) quantile, one reference for all.
            let t = if flag[gi] { map_t_df(t, df, dtot) } else { t };
            (gi, (fmath::exp2(pred) - 1.0).max(0.0), resid, t)
        })
        .collect()
}

type RawOutriderCall = (usize, f64, f64, f64, f64);

fn adjust_p(p: &[f64], method: FdrMethod) -> Vec<f64> {
    match method {
        FdrMethod::Bh => benjamini_hochberg_fdr(p),
        FdrMethod::By => benjamini_yekutieli_fdr(p),
    }
}

fn sample_statistics(
    expressed: &[ExpressedGeneRow],
    sf: &[f64],
    cfg: &OutriderConfig,
) -> Vec<Vec<RawOutriderCall>> {
    match cfg.null {
        OutriderNull::NbAe => nbae_statistics(expressed, sf, cfg.latent_q.unwrap_or(1)),
        OutriderNull::T => loo_statistics(expressed, sf, cfg),
    }
}

/// `--null nb-ae`: NB autoencoder mean `mu` and `theta`; `p` = two-sided NB tail, log2 FC
/// `l = log2((K + 1) / (mu + 1))`, `z` = `l` standardised per gene (Brechtmann 2018).
#[expect(clippy::cast_precision_loss, reason = "sample count fits in f64")]
fn nbae_statistics(
    expressed: &[ExpressedGeneRow],
    sf: &[f64],
    q: usize,
) -> Vec<Vec<RawOutriderCall>> {
    let counts: Vec<Vec<f64>> = expressed.iter().map(|g| g.counts.clone()).collect();
    let fit = fit_nb_autoencoder(&counts, sf, q);
    let n = sf.len() as f64;
    let per_gene: Vec<Vec<(f64, f64, f64, f64)>> = (counts.par_iter().zip(&fit.mu))
        .zip(&fit.theta)
        .map(|((k, mu), &th)| {
            let l: Vec<f64> = k
                .iter()
                .zip(mu)
                .map(|(k, m)| fmath::log2((k + 1.0) / (m + 1.0)))
                .collect();
            let mean = l.iter().sum::<f64>() / n;
            let sd = (l.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / (n - 1.0)).sqrt();
            (k.iter().zip(mu).zip(sf).zip(&l))
                .map(|(((&k, &m), &s), &lf)| {
                    let p = negative_binomial_two_sided_p(k, m, 1.0 / th);
                    (m / s, lf, (lf - mean) / sd.max(1e-12), p)
                })
                .collect()
        })
        .collect();
    (0..sf.len())
        .map(|s| {
            (per_gene.iter().enumerate())
                .map(|(g, row)| (g, row[s].0, row[s].1, row[s].2, row[s].3))
                .collect()
        })
        .collect()
}

/// The automatic `--null nb-ae` latent dimension on the genes `cohort` would test (`None` with
/// fewer than 3 samples or no tested gene). Passing its `q` as `latent_q` reproduces the run.
#[must_use]
pub fn auto_nb_ae_latent_q(
    cohort: &[Vec<GeneQuantRecord>],
    cfg: &OutriderConfig,
) -> Option<LatentQChoice> {
    let t = Tested::new(cohort, (0..cohort.len()).collect(), &[], cfg);
    if !t.testable() {
        return None;
    }
    Some(select_latent_q(&t.counts(), &t.sf))
}

/// Null strata: expression quintile x gene-spread (MAD) tercile of `log2(K + 1)`.
const EXPR_STRATA: usize = 5;
const SPREAD_STRATA: usize = 3;

/// LOO statistics of every sample, then `p` from a Student-`t` fitted per stratum and sign: log-scale
/// NB residuals are skewed (log-Gamma has a heavy lower tail) and their tails depend on depth and
/// dispersion, so one symmetric reference would over-penalise up-outliers.
fn loo_statistics(
    expressed: &[ExpressedGeneRow],
    sf: &[f64],
    cfg: &OutriderConfig,
) -> Vec<Vec<RawOutriderCall>> {
    let n = sf.len();
    let gram = sample_gram(expressed, n);
    let q = choose_latent_q(n, cfg.latent_q);
    // Held-out samples are independent: parallel over samples, output in sample order.
    let per: Vec<Vec<LooStat>> = (0..n)
        .into_par_iter()
        .map(|s| {
            let keep: Vec<usize> = (0..n).filter(|&k| k != s).collect();
            loo_sample(expressed, &gram, s, &keep, q)
        })
        .collect();
    let stratum = null_strata(expressed);
    let n_strata = EXPR_STRATA * SPREAD_STRATA;
    let nulls: Vec<[(f64, f64); 2]> = (0..n_strata)
        .map(|b| {
            [true, false].map(|up| {
                let half: Vec<f64> = per
                    .iter()
                    .flatten()
                    .filter(|x| stratum[x.0] == b && (x.3 >= 0.0) == up)
                    .flat_map(|x| [x.3.abs(), -x.3.abs()])
                    .collect();
                fit_pooled_t(&half)
            })
        })
        .collect();
    per.into_iter()
        .map(|rows| {
            rows.into_iter()
                .map(|(g, exp_count, lfc, t)| {
                    let (scale, nu) = nulls[stratum[g]][usize::from(t < 0.0)];
                    let p = student_t_two_sided_p(t / scale, nu).min(1.0);
                    (g, exp_count, lfc, t / scale, p)
                })
                .collect()
        })
        .collect()
}

/// Stratum of each gene: expression quintile x MAD tercile of `log2(K + 1)` over all samples (the
/// MAD is robust, so a gene's own outlier does not move it into a heavier-tailed stratum).
fn null_strata(expressed: &[ExpressedGeneRow]) -> Vec<usize> {
    let raw: Vec<Vec<f64>> = expressed
        .iter()
        .map(|g| g.counts.iter().map(|c| fmath::log2(c + 1.0)).collect())
        .collect();
    #[expect(clippy::cast_precision_loss, reason = "sample count fits in f64")]
    let level: Vec<f64> = raw
        .iter()
        .map(|r| r.iter().sum::<f64>() / r.len() as f64)
        .collect();
    let spread: Vec<f64> = raw
        .iter()
        .map(|r| {
            let m = median(r);
            median(&r.iter().map(|x| (x - m).abs()).collect::<Vec<_>>())
        })
        .collect();
    let (e, d) = (
        rank_bins(&level, EXPR_STRATA),
        rank_bins(&spread, SPREAD_STRATA),
    );
    e.iter()
        .zip(&d)
        .map(|(a, b)| a * SPREAD_STRATA + b)
        .collect()
}

#[cfg(test)]
#[path = "quant_outrider_tests.rs"]
mod tests;

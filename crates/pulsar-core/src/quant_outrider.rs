//! `OUTRIDER` / `saseR` Single-Sample Cohort Expression Outlier Caller (`N`-of-`1` leave-one-out
//! latent-factor model, empirical-Bayes moderated deleted-residual `t`, cohort-pooled `t` null, and
//! `NMD`/`MAE` Coupling).
//!
//! Per held-out sample `s`, gene means and the top `q` sample factors are fitted on the other samples
//! only (so an outlier neither shrinks itself by `1 - leverage` nor inflates its own gene variance);
//! the deleted residual of `s` is scaled by the moderated gene SD and its prediction variance
//! (Brechtmann 2018 *AJHG* for the outlier model; Smyth 2004 for moderation). `p` values come from
//! a Student-`t` fitted to all statistics of the cohort per stratum (expression quintile x gene-MAD
//! tercile) and sign (`outrider_null`). Input: raw fragment counts, median-of-ratios size factors.

use std::fmt::Write as _;

use rayon::prelude::*;
use rustc_hash::{FxHashMap, FxHashSet};
use serde::{Deserialize, Serialize};

use crate::outrider_null::{fit_pooled_t, map_t_df, moderate_variances, rank_bins};
use crate::quant::{GeneQuantRecord, ToxicExonCandidate};
use crate::splicing::{SpliceStrand, power_iter_svd_vec};
use crate::stats::{benjamini_hochberg_fdr, student_t_two_sided_p};

/// Configuration for the `OUTRIDER` / `saseR` single-sample cohort expression outlier caller.
#[derive(Debug, Copy, Clone, PartialEq, Serialize, Deserialize)]
pub struct OutriderConfig {
    /// Minimum cohort median of raw fragment counts for a gene to be tested (`default = 10`).
    pub min_median_count: f64,
    /// Per-sample Benjamini-Hochberg adjusted FDR threshold (`default = 0.05`).
    pub max_fdr: f64,
    /// Minimum absolute leave-one-out `|log2_fc|` threshold (`default = 0`, as `OUTRIDER`).
    pub min_abs_log2_fc: f64,
    /// Optional explicit latent confounder dimension `q` (`None` = `n/5` clamped to `[5, 20]`).
    pub latent_q: Option<usize>,
}

impl Default for OutriderConfig {
    fn default() -> Self {
        Self {
            min_median_count: 10.0,
            max_fdr: 0.05,
            min_abs_log2_fc: 0.0,
            latent_q: None,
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
    detect_outliers_and_aberrant_samples(cohort, toxic_exons, cfg).0
}

/// As [`detect_cohort_expression_outliers`], plus the aberrant samples: a sample whose call count
/// exceeds `max(0.5 % of tested genes, 5 x the cohort median count)` is a whole-sample failure
/// (`OUTRIDER` / `DROP` "aberrant samples"), not a set of gene outliers. Flagged samples are dropped
/// from fitting the factors and the null and get no calls; the others are re-tested.
#[must_use]
pub fn detect_outliers_and_aberrant_samples(
    cohort: &[Vec<GeneQuantRecord>],
    toxic_exons: &[ToxicExonCandidate],
    cfg: &OutriderConfig,
) -> (Vec<OutriderOutlierCall>, Vec<usize>) {
    let all: Vec<usize> = (0..cohort.len()).collect();
    let (calls, tested) = calls_for(cohort, &all, toxic_exons, cfg);
    let bad = aberrant(&calls, cohort.len(), tested);
    if bad.is_empty() {
        return (calls, bad);
    }
    let keep: Vec<usize> = all.into_iter().filter(|s| !bad.contains(s)).collect();
    (calls_for(cohort, &keep, toxic_exons, cfg).0, bad)
}

#[expect(
    clippy::cast_precision_loss,
    reason = "gene and call counts fit in f64"
)]
fn aberrant(calls: &[OutriderOutlierCall], n: usize, tested: usize) -> Vec<usize> {
    let mut per = vec![0.0_f64; n];
    for c in calls {
        per[c.sample_idx] += 1.0;
    }
    let cut = (0.005 * tested as f64).ceil().max(5.0 * median(&per));
    (0..n).filter(|&s| per[s] > cut).collect()
}

/// Calls over the samples `keep` (indices into `cohort`; reported with those indices) and the
/// number of tested genes.
fn calls_for(
    cohort: &[Vec<GeneQuantRecord>],
    keep: &[usize],
    toxic_exons: &[ToxicExonCandidate],
    cfg: &OutriderConfig,
) -> (Vec<OutriderOutlierCall>, usize) {
    if keep.len() < 3 {
        return (Vec::new(), 0);
    }
    let sub: Vec<Vec<GeneQuantRecord>> = keep.iter().map(|&s| cohort[s].clone()).collect();
    let mut expressed = collect_expressed_genes(&sub, toxic_exons, cfg.min_median_count);
    if expressed.is_empty() {
        return (Vec::new(), 0);
    }
    normalise(&mut expressed, keep.len());
    let by_sample = loo_statistics(&expressed, keep.len(), cfg.latent_q);
    let mut out = Vec::new();
    for (s, sample_calls) in by_sample.into_iter().enumerate() {
        let p_vals: Vec<f64> = sample_calls.iter().map(|c| c.4).collect();
        for ((g_idx, expected_count, log2_fc, z_score, p_value), padj_fdr) in sample_calls
            .into_iter()
            .zip(benjamini_hochberg_fdr(&p_vals))
        {
            if padj_fdr <= cfg.max_fdr && log2_fc.abs() >= cfg.min_abs_log2_fc {
                let g = &expressed[g_idx];
                let nmd_mae_coupled = log2_fc <= -0.50 && (g.ase_fdrs[s] <= 0.05 || g.has_toxic);
                out.push(OutriderOutlierCall {
                    sample_idx: keep[s],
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
                    nmd_mae_coupled,
                });
            }
        }
    }
    out.sort_by(|a, b| {
        a.padj_fdr
            .total_cmp(&b.padj_fdr)
            .then_with(|| a.p_value.total_cmp(&b.p_value))
            .then_with(|| (a.sample_idx, &a.gene_id).cmp(&(b.sample_idx, &b.gene_id)))
    });
    (out, expressed.len())
}

fn collect_expressed_genes(
    cohort: &[Vec<GeneQuantRecord>],
    toxic_exons: &[ToxicExonCandidate],
    min_median_count: f64,
) -> Vec<ExpressedGeneRow> {
    let n_samples = cohort.len();
    let toxic_genes: FxHashSet<&str> = toxic_exons.iter().map(|t| t.gene_id.as_str()).collect();
    let mut meta: Vec<(String, String, u8, SpliceStrand)> = Vec::new();
    let mut idx_map: FxHashMap<String, usize> = FxHashMap::default();
    for r in cohort.iter().flatten() {
        if !idx_map.contains_key(&r.gene_id) {
            idx_map.insert(r.gene_id.clone(), meta.len());
            meta.push((r.gene_id.clone(), r.gene_name.clone(), r.chrom_id, r.strand));
        }
    }
    let mut vals = vec![vec![(0.0_f64, 1.0_f64, 0.0_f64); n_samples]; meta.len()];
    for (s, sample) in cohort.iter().enumerate() {
        for r in sample {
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

/// Median-of-ratios size factors (`DESeq2`, Love 2014) over genes without a zero; `y = log2(K/s + 1)`.
#[expect(clippy::cast_precision_loss, reason = "gene counts fit in f64")]
fn normalise(expressed: &mut [ExpressedGeneRow], n: usize) {
    let mut ratios: Vec<Vec<f64>> = vec![Vec::new(); n];
    for g in expressed
        .iter()
        .filter(|g| g.counts.iter().all(|&c| c > 0.0))
    {
        let mean_log = g.counts.iter().map(|c| c.ln()).sum::<f64>() / n as f64;
        for (dst, c) in ratios.iter_mut().zip(&g.counts) {
            dst.push(c.ln() - mean_log);
        }
    }
    let sf: Vec<f64> = ratios
        .iter()
        .map(|r| if r.is_empty() { 1.0 } else { median(r).exp() })
        .collect();
    for g in expressed {
        g.y = g
            .counts
            .iter()
            .zip(&sf)
            .map(|(c, s)| (c / s + 1.0).log2())
            .collect();
    }
}

/// TPM per normalised count of `g` in sample `s` (the gene's cohort median if `s` has no count).
fn tpm_per_count(g: &ExpressedGeneRow, s: usize) -> f64 {
    let ratio = |i: usize| g.tpms[i] / (g.y[i].exp2() - 1.0);
    if g.counts[s] > 0.0 {
        return ratio(s);
    }
    let pos: Vec<f64> = (0..g.y.len())
        .filter(|&i| g.counts[i] > 0.0)
        .map(ratio)
        .collect();
    median(&pos)
}

fn median(v: &[f64]) -> f64 {
    if v.is_empty() {
        return 0.0;
    }
    let mut s = v.to_vec();
    s.sort_by(f64::total_cmp);
    let mid = s.len() >> 1;
    if s.len() % 2 == 1 {
        s[mid]
    } else {
        f64::midpoint(s[mid - 1], s[mid])
    }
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

/// Gram of the samples in `keep`, each gene centred on its mean over `keep` (from `Y^T Y` alone).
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
            (gi, (pred.exp2() - 1.0).max(0.0), resid, t)
        })
        .collect()
}

type RawOutriderCall = (usize, f64, f64, f64, f64);

/// Null strata: expression quintile x gene-spread (MAD) tercile of `log2(K + 1)`.
const EXPR_STRATA: usize = 5;
const SPREAD_STRATA: usize = 3;

/// LOO statistics of every sample, then `p` from a Student-`t` fitted per stratum and sign: log-scale
/// NB residuals are skewed (log-Gamma has a heavy lower tail) and their tails depend on depth and
/// dispersion, so one symmetric reference would over-penalise up-outliers.
fn loo_statistics(
    expressed: &[ExpressedGeneRow],
    n: usize,
    latent_q: Option<usize>,
) -> Vec<Vec<RawOutriderCall>> {
    let gram = sample_gram(expressed, n);
    let q = choose_latent_q(n, latent_q);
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
                .map(|(g, exp_tpm, lfc, t)| {
                    let (scale, nu) = nulls[stratum[g]][usize::from(t < 0.0)];
                    let p = student_t_two_sided_p(t / scale, nu).min(1.0);
                    (g, exp_tpm, lfc, t / scale, p)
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
        .map(|g| g.counts.iter().map(|c| (c + 1.0).log2()).collect())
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

/// Format [`OutriderOutlierCall`] records as a tab-separated table (`.tsv`).
#[must_use]
pub fn format_outrider_outliers_tsv(
    calls: &[OutriderOutlierCall],
    chrom_names: &[String],
) -> String {
    let mut out = String::from(
        "sample_idx\tgene_id\tgene_name\tchrom\tstrand\tobserved_tpm\texpected_tpm\tlog2_fc\tz_score\tp_value\tpadj_fdr\tnmd_mae_coupled\n",
    );
    for c in calls {
        let chr = chrom_names
            .get(usize::from(c.chrom_id))
            .map_or("*", String::as_str);
        let st = match c.strand {
            SpliceStrand::Forward => "+",
            SpliceStrand::Reverse => "-",
            SpliceStrand::Unknown | SpliceStrand::NonCanonical => ".",
        };
        let (s, id, nm) = (c.sample_idx, &c.gene_id, &c.gene_name);
        let (obs, exp, lfc, z) = (c.observed_tpm, c.expected_tpm, c.log2_fc, c.z_score);
        let (pv, qv, nmd) = (c.p_value, c.padj_fdr, c.nmd_mae_coupled);
        let _ = writeln!(
            out,
            "{s}\t{id}\t{nm}\t{chr}\t{st}\t{obs:.4}\t{exp:.4}\t{lfc:.4}\t{z:.4}\t{pv:.6e}\t{qv:.6e}\t{nmd}"
        );
    }
    out
}

#[cfg(test)]
mod tests {
    use rand::{Rng, SeedableRng};
    use rand_chacha::ChaCha8Rng;

    use super::*;

    fn make_gene_rec(gene_idx: usize, tpm: f64, ase_padj_fdr: f64) -> GeneQuantRecord {
        GeneQuantRecord {
            gene_id: format!("ENSG{gene_idx:04}"),
            gene_name: format!("G{gene_idx}"),
            chrom_id: 0,
            strand: SpliceStrand::Forward,
            exonic_length: 1_000,
            // Counts follow the expression level (the caller works on raw fragments).
            raw_fragments: f64_to_u32(tpm.round()),
            spliced_fragments: 50,
            cpm: tpm,
            tpm,
            h1_alt_count: 10,
            h2_ref_count: 10,
            ase_alt_fraction: 0.5,
            ase_p_value: ase_padj_fdr,
            ase_padj_fdr,
        }
    }

    fn f64_to_u32(x: f64) -> u32 {
        u32::try_from(format!("{x:.0}").parse::<u64>().unwrap_or(0)).unwrap_or(u32::MAX)
    }

    fn normal(rng: &mut ChaCha8Rng) -> f64 {
        let (u, v): (f64, f64) = (rng.gen_range(1e-12..1.0), rng.gen_range(0.0..1.0));
        (-2.0 * u.ln()).sqrt() * (core::f64::consts::TAU * v).cos()
    }

    /// `log2(TPM + 1)` = gene level + gene-specific batch / factor shifts + noise; `heavy` = t5-like.
    fn cohort(n: usize, genes: usize, heavy: bool, seed: u64) -> Vec<Vec<f64>> {
        let mut rng = ChaCha8Rng::seed_from_u64(seed);
        let h: Vec<f64> = (0..n).map(|_| normal(&mut rng)).collect();
        let mut y = vec![vec![0.0; genes]; n];
        for g in 0..genes {
            let (level, load) = (rng.gen_range(5.0..11.0), 0.3 * normal(&mut rng));
            let sd = rng.gen_range(0.1..0.4);
            for (s, row) in y.iter_mut().enumerate() {
                let batch =
                    if s % 2 == 0 { 0.7 } else { -0.7 } * if g % 2 == 0 { 1.0 } else { -0.6 };
                let mut e = normal(&mut rng);
                if heavy {
                    let chi2: f64 = (0..5).map(|_| normal(&mut rng).powi(2)).sum();
                    e /= (chi2 / 5.0).sqrt() * (5.0_f64 / 3.0).sqrt();
                }
                row[g] = level + batch + load * h[s] + sd * e;
            }
        }
        y
    }

    fn records(y: &[Vec<f64>], dropout: Option<(usize, usize)>) -> Vec<Vec<GeneQuantRecord>> {
        y.iter()
            .enumerate()
            .map(|(s, row)| {
                row.iter()
                    .enumerate()
                    .map(|(g, &v)| {
                        let hit = dropout == Some((s, g));
                        let log2 = if hit { v - 3.2 } else { v };
                        let ase = if hit { 0.001 } else { 1.0 };
                        make_gene_rec(g, (log2.exp2() - 1.0).max(0.0), ase)
                    })
                    .collect()
            })
            .collect()
    }

    #[test]
    fn outrider_single_sample_loo_detects_nmd_dropout_and_regresses_batch_confounder() {
        let cohort = records(&cohort(12, 400, false, 3), Some((0, 0)));
        let cfg = OutriderConfig::default();
        assert_eq!(
            detect_cohort_expression_outliers(&cohort[..2], &[], &cfg),
            Vec::new()
        );
        let calls = detect_cohort_expression_outliers(&cohort, &[], &cfg);
        assert!(calls.len() <= 3, "{} calls", calls.len());
        let top = &calls[0];
        assert_eq!((top.sample_idx, top.gene_id.as_str()), (0, "ENSG0000"));
        assert!(
            top.log2_fc < -2.5 && top.padj_fdr < 0.05 && top.nmd_mae_coupled,
            "{top:?}"
        );
        let tsv = format_outrider_outliers_tsv(&calls[..1], &["chr1".into()]);
        assert!(tsv.contains("0\tENSG0000\tG0\tchr1\t+"));
    }

    #[test]
    #[expect(clippy::cast_precision_loss, reason = "test sizes fit in f64")]
    fn outrider_null_is_calibrated_under_heavy_tailed_noise() {
        let cohort = records(&cohort(16, 3_000, true, 9), None);
        let all = OutriderConfig {
            max_fdr: 1.0,
            min_abs_log2_fc: 0.0,
            ..OutriderConfig::default()
        };
        let p: Vec<f64> = detect_cohort_expression_outliers(&cohort, &[], &all)
            .iter()
            .map(|c| c.p_value)
            .collect();
        assert_eq!(p.len(), 16 * 3_000);
        for a in [1e-2, 1e-3] {
            let rate = p.iter().filter(|&&x| x < a).count() as f64 / p.len() as f64;
            assert!(rate <= 1.5 * a, "null P(p < {a}) = {rate}");
        }
        let calls = detect_cohort_expression_outliers(&cohort, &[], &OutriderConfig::default());
        assert!(calls.len() <= 2, "{} calls on a null cohort", calls.len());
    }

    /// Parity with the pulsar-sim benchmark caller (`scripts/cluster/h7c_events.py`, branch
    /// `fix/expr-benchmark`): `fixtures/outrider_parity.*` were written by
    /// `make_outrider_parity_fixture.py` (NB counts, 1,500 genes x 16 samples, 8 injected 10x / 0.1x
    /// outliers, one aberrant sample, seed 2026) with the Python caller's padj < 0.2 pairs and aberrant list.
    #[test]
    fn outrider_calls_match_the_python_benchmark_caller_on_the_parity_fixture() {
        let counts = include_str!("../../../fixtures/outrider_parity.counts.tsv");
        let expected = include_str!("../../../fixtures/outrider_parity.calls.tsv");
        let mut lines = counts.lines();
        let samples: Vec<&str> = lines
            .next()
            .unwrap_or_default()
            .split('\t')
            .skip(1)
            .collect();
        let mut cohort: Vec<Vec<GeneQuantRecord>> = vec![Vec::new(); samples.len()];
        for (g, line) in lines.enumerate() {
            for (s, v) in line.split('\t').skip(1).enumerate() {
                let mut rec = make_gene_rec(g, 1.0, 1.0);
                rec.gene_id = format!("G{g:04}");
                rec.raw_fragments = v.parse().unwrap_or(0);
                cohort[s].push(rec);
            }
        }
        let (calls, bad) =
            detect_outliers_and_aberrant_samples(&cohort, &[], &OutriderConfig::default());
        let aberrant = include_str!("../../../fixtures/outrider_parity.aberrant.tsv");
        let want_bad: Vec<&str> = aberrant.lines().skip(1).collect();
        let got_bad: Vec<&str> = bad.iter().map(|&s| samples[s]).collect();
        assert_eq!(got_bad, want_bad);
        let got: Vec<(String, String)> = calls
            .into_iter()
            .map(|c| (samples[c.sample_idx].to_owned(), c.gene_id))
            .collect();
        // Python lists every pair with padj < 0.2: clear calls (< 0.02) must be found here, and no
        // call may fall outside the list (df fit and power iteration differ slightly at the margin).
        let listed: Vec<(String, String, f64)> = expected
            .lines()
            .skip(1)
            .filter_map(|l| {
                let f: Vec<&str> = l.split('\t').collect();
                Some((
                    f.first()?.to_string(),
                    f.get(1)?.to_string(),
                    f.get(2)?.parse().ok()?,
                ))
            })
            .collect();
        for (s, g, padj) in &listed {
            let found = got.iter().any(|(a, b)| a == s && b == g);
            assert!(
                *padj >= 0.02 || found,
                "clear call {s} {g} (padj {padj}) missing"
            );
        }
        for (s, g) in &got {
            assert!(
                listed.iter().any(|(a, b, _)| a == s && b == g),
                "call {s} {g} not near Python's"
            );
        }
    }
}

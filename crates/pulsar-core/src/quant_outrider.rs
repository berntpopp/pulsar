//! `OUTRIDER` / `saseR` Single-Sample Cohort Expression Outlier Caller (`N`-of-`1` leave-one-out
//! latent-factor model, empirical-Bayes moderated deleted-residual `t`, cohort-pooled `t` null, and
//! `NMD`/`MAE` Coupling).
//!
//! Per held-out sample `s`, gene means and the top `q` sample factors are fitted on the other samples
//! only (so an outlier neither shrinks itself by `1 - leverage` nor inflates its own gene variance);
//! the deleted residual of `s` is scaled by the moderated gene SD and its prediction variance
//! (Brechtmann 2018 *AJHG* for the outlier model; Smyth 2004 for moderation). `p` values come from
//! a Student-`t` fitted to all statistics of the cohort per expression quintile (`outrider_null`).

use std::fmt::Write as _;

use rustc_hash::{FxHashMap, FxHashSet};
use serde::{Deserialize, Serialize};

use crate::outrider_null::{fit_pooled_t, moderate_variances};
use crate::quant::{GeneQuantRecord, ToxicExonCandidate};
use crate::splicing::{SpliceStrand, power_iter_svd_vec};
use crate::stats::{benjamini_hochberg_fdr, student_t_two_sided_p};

/// Configuration for the `OUTRIDER` / `saseR` single-sample cohort expression outlier caller.
#[derive(Debug, Copy, Clone, PartialEq, Serialize, Deserialize)]
pub struct OutriderConfig {
    /// Minimum 90th-percentile cohort `TPM` required for a gene to be tested (`default = 1.0`).
    pub min_tpm: f64,
    /// Per-sample Benjamini-Hochberg adjusted FDR threshold (`default = 0.05`).
    pub max_fdr: f64,
    /// Minimum absolute leave-one-out `|log2_fc|` threshold (`default = 0.50`).
    pub min_abs_log2_fc: f64,
    /// Optional explicit latent confounder dimension `q` (`None` = `n/5` clamped to `[5, 20]`).
    pub latent_q: Option<usize>,
}

impl Default for OutriderConfig {
    fn default() -> Self {
        Self {
            min_tpm: 1.0,
            max_fdr: 0.05,
            min_abs_log2_fc: 0.50,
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
    let n_samples = cohort.len();
    if n_samples < 3 {
        return Vec::new();
    }
    let expressed = collect_expressed_genes(cohort, toxic_exons, cfg.min_tpm);
    if expressed.is_empty() {
        return Vec::new();
    }
    let by_sample = loo_statistics(&expressed, n_samples, cfg.latent_q);
    let mut out = Vec::new();
    for (s, sample_calls) in by_sample.into_iter().enumerate() {
        let p_vals: Vec<f64> = sample_calls.iter().map(|c| c.4).collect();
        for ((g_idx, expected_tpm, log2_fc, z_score, p_value), padj_fdr) in sample_calls
            .into_iter()
            .zip(benjamini_hochberg_fdr(&p_vals))
        {
            if padj_fdr <= cfg.max_fdr && log2_fc.abs() >= cfg.min_abs_log2_fc {
                let g = &expressed[g_idx];
                let nmd_mae_coupled = log2_fc <= -0.50 && (g.ase_fdrs[s] <= 0.05 || g.has_toxic);
                out.push(OutriderOutlierCall {
                    sample_idx: s,
                    gene_id: g.gene_id.clone(),
                    gene_name: g.gene_name.clone(),
                    chrom_id: g.chrom_id,
                    strand: g.strand,
                    observed_tpm: g.tpms[s],
                    expected_tpm,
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
    out
}

fn collect_expressed_genes(
    cohort: &[Vec<GeneQuantRecord>],
    toxic_exons: &[ToxicExonCandidate],
    min_tpm: f64,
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
    let mut tpms_by_g = vec![vec![0.0_f64; n_samples]; meta.len()];
    let mut ase_by_g = vec![vec![1.0_f64; n_samples]; meta.len()];
    for (s, sample) in cohort.iter().enumerate() {
        for r in sample {
            if let Some(&g_idx) = idx_map.get(&r.gene_id) {
                tpms_by_g[g_idx][s] = r.tpm.max(0.0);
                ase_by_g[g_idx][s] = r.ase_padj_fdr;
            }
        }
    }
    let p90_idx = ((n_samples - 1) * 9).div_euclid(10);
    meta.into_iter()
        .zip(tpms_by_g)
        .zip(ase_by_g)
        .filter_map(
            |(((gene_id, gene_name, chrom_id, strand), tpms), ase_fdrs)| {
                let mut sorted_tpm = tpms.clone();
                sorted_tpm.sort_by(f64::total_cmp);
                if sorted_tpm[p90_idx] < min_tpm {
                    return None;
                }
                let y: Vec<f64> = tpms.iter().map(|&t| (t + 1.0).log2()).collect();
                let has_toxic = toxic_genes.contains(gene_id.as_str());
                Some(ExpressedGeneRow {
                    gene_id,
                    gene_name,
                    chrom_id,
                    strand,
                    tpms,
                    ase_fdrs,
                    y,
                    has_toxic,
                })
            },
        )
        .collect()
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

/// Per-gene LOO outcome for one held-out sample: `(gene, expected TPM, log2 FC, t)`.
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
    let (post, _) = moderate_variances(&s2, df, &level);
    let infl = 1.0 + 1.0 / keep.len() as f64 + scores.iter().map(|x| x * x).sum::<f64>();
    expressed
        .iter()
        .zip(fits.iter().zip(&post))
        .enumerate()
        .map(|(gi, (gene, (fit, &var)))| {
            let pred = fit.mean
                + fit
                    .proj
                    .iter()
                    .zip(&scores)
                    .map(|(x, y)| x * y)
                    .sum::<f64>();
            let resid = gene.y[held] - pred;
            let t = resid / (var * infl).max(1e-18).sqrt();
            (gi, (pred.exp2() - 1.0).max(0.0), resid, t)
        })
        .collect()
}

type RawOutriderCall = (usize, f64, f64, f64, f64);

/// Expression strata of the pooled null (tail shape depends on depth: low counts are discrete).
const NULL_STRATA: usize = 5;

/// LOO statistics of every sample, then `p` from a Student-`t` fitted per expression stratum.
fn loo_statistics(
    expressed: &[ExpressedGeneRow],
    n: usize,
    latent_q: Option<usize>,
) -> Vec<Vec<RawOutriderCall>> {
    let gram = sample_gram(expressed, n);
    let q = choose_latent_q(n, latent_q);
    let per: Vec<Vec<LooStat>> = (0..n)
        .map(|s| {
            let keep: Vec<usize> = (0..n).filter(|&k| k != s).collect();
            loo_sample(expressed, &gram, s, &keep, q)
        })
        .collect();
    let stratum = expression_strata(expressed);
    let nulls: Vec<(f64, f64)> = (0..NULL_STRATA)
        .map(|b| {
            let t: Vec<f64> = per
                .iter()
                .flatten()
                .filter(|x| stratum[x.0] == b)
                .map(|x| x.3)
                .collect();
            fit_pooled_t(&t)
        })
        .collect();
    per.into_iter()
        .map(|rows| {
            rows.into_iter()
                .map(|(g, exp_tpm, lfc, t)| {
                    let (scale, nu) = nulls[stratum[g]];
                    (
                        g,
                        exp_tpm,
                        lfc,
                        t / scale,
                        student_t_two_sided_p(t / scale, nu),
                    )
                })
                .collect()
        })
        .collect()
}

/// Quantile stratum (`0..NULL_STRATA`) of each gene's mean `log2(TPM + 1)`.
fn expression_strata(expressed: &[ExpressedGeneRow]) -> Vec<usize> {
    let level: Vec<f64> = expressed.iter().map(|g| g.y.iter().sum::<f64>()).collect();
    let mut order: Vec<usize> = (0..level.len()).collect();
    order.sort_by(|&a, &b| level[a].total_cmp(&level[b]));
    let mut out = vec![0usize; level.len()];
    for (rank, &g) in order.iter().enumerate() {
        out[g] = (rank * NULL_STRATA).div_euclid(level.len().max(1));
    }
    out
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
            raw_fragments: 100,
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
            let (level, load) = (rng.gen_range(2.0..10.0), 0.3 * normal(&mut rng));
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
            top.log2_fc < -2.5 && top.padj_fdr < 0.01 && top.nmd_mae_coupled,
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
}

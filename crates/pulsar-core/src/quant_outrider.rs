//! `OUTRIDER` / `saseR` Single-Sample Cohort Expression Outlier Caller (`N`-of-`1` LOO SVD Ridge
//! Autoencoder, Empirical-Bayes Moderated `t`-Test, and `NMD`/`MAE` Coupling).

use std::fmt::Write as _;

use rustc_hash::{FxHashMap, FxHashSet};
use serde::{Deserialize, Serialize};

use crate::quant::{GeneQuantRecord, ToxicExonCandidate};
use crate::splicing::{SpliceStrand, power_iter_svd_vec};
use crate::stats::{benjamini_hochberg_fdr, student_t_two_sided_p};

const RIDGE_LAMBDA: f64 = 0.05;
const PRIOR_VAR: f64 = 0.015;
const PRIOR_DF: f64 = 2.0;
const WINSOR_CLAMP: f64 = 3.0;

/// Configuration for the `OUTRIDER` / `saseR` single-sample cohort expression outlier caller.
#[derive(Debug, Copy, Clone, PartialEq, Serialize, Deserialize)]
pub struct OutriderConfig {
    /// Minimum 90th-percentile cohort `TPM` required for a gene to be tested (`default = 1.0`).
    pub min_tpm: f64,
    /// Per-sample Benjamini-Hochberg adjusted FDR threshold (`default = 0.05`).
    pub max_fdr: f64,
    /// Minimum absolute leave-one-out `|log2_fc|` threshold (`default = 0.50`).
    pub min_abs_log2_fc: f64,
    /// Optional explicit latent confounder dimension `q` (`None` = automatic Marchenko-Pastur selection).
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
    med_y: f64,
    r_win: Vec<f64>,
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
    let basis = extract_latent_basis(&expressed, n_samples, cfg.latent_q);
    let mut by_sample: Vec<Vec<RawOutriderCall>> = vec![Vec::new(); n_samples];
    for (g_idx, g) in expressed.iter().enumerate() {
        evaluate_gene_loo(g_idx, g, &basis, &mut by_sample);
    }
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
                let mut sorted_y = y.clone();
                sorted_y.sort_by(f64::total_cmp);
                let mid = n_samples >> 1;
                let med_y = f64::midpoint(
                    sorted_y[mid - usize::from(n_samples.is_multiple_of(2))],
                    sorted_y[mid],
                );
                let r_win: Vec<f64> = y
                    .iter()
                    .map(|&v| (v - med_y).clamp(-WINSOR_CLAMP, WINSOR_CLAMP))
                    .collect();
                let has_toxic = toxic_genes.contains(gene_id.as_str());
                Some(ExpressedGeneRow {
                    gene_id,
                    gene_name,
                    chrom_id,
                    strand,
                    tpms,
                    ase_fdrs,
                    y,
                    med_y,
                    r_win,
                    has_toxic,
                })
            },
        )
        .collect()
}

#[expect(
    clippy::cast_precision_loss,
    reason = "cohort and gene dimensions fit in f64"
)]
fn extract_latent_basis(
    expressed: &[ExpressedGeneRow],
    n_samples: usize,
    latent_q: Option<usize>,
) -> Vec<Vec<f64>> {
    let max_q = latent_q.map_or_else(
        || (n_samples >> 2).min(5),
        |q| q.min(n_samples.saturating_sub(2)).min(50),
    );
    if max_q == 0 || n_samples < 4 || expressed.len() < 4 {
        return Vec::new();
    }
    let mut gram = vec![0.0_f64; n_samples * n_samples];
    for g in expressed {
        for r in 0..n_samples {
            let yr = g.r_win[r];
            let g_row = &mut gram[r * n_samples..(r + 1) * n_samples];
            for (dst, &yc) in g_row.iter_mut().zip(&g.r_win) {
                *dst += yr * yc;
            }
        }
    }
    let trace: f64 = (0..n_samples).map(|s| gram[s * n_samples + s]).sum();
    if trace <= 1e-9 {
        return Vec::new();
    }
    let (s_f, g_f) = (n_samples as f64, expressed.len() as f64);
    let mp_edge = (trace / s_f) * (1.0 + (s_f / g_f).sqrt()).powi(2);
    let mut basis = Vec::new();
    for _ in 0..max_q {
        let (lambda, vec) = power_iter_svd_vec(&mut gram, n_samples, &basis);
        let max_w2 = vec.iter().map(|&x| x * x).fold(0.0_f64, f64::max);
        if lambda > 1.15 * mp_edge && max_w2 <= 0.45 {
            basis.push(vec);
        } else {
            break;
        }
    }
    basis
}

type RawOutriderCall = (usize, f64, f64, f64, f64);

#[expect(clippy::cast_precision_loss, reason = "sample count fits in f64")]
fn evaluate_gene_loo(
    g_idx: usize,
    g: &ExpressedGeneRow,
    basis: &[Vec<f64>],
    by_sample: &mut [Vec<RawOutriderCall>],
) {
    let n_samples = g.y.len();
    let q = basis.len();
    let denom_ridge = 1.0 + RIDGE_LAMBDA;
    let betas: Vec<f64> = basis
        .iter()
        .map(|vk| g.r_win.iter().zip(vk).map(|(&rw, &v)| rw * v).sum::<f64>() / denom_ridge)
        .collect();
    let mut e_full = vec![0.0_f64; n_samples];
    let mut e_win_sq = vec![0.0_f64; n_samples];
    let mut rss_win = 0.0_f64;
    for s in 0..n_samples {
        let pred_r: f64 = betas.iter().zip(basis).map(|(&b, vk)| b * vk[s]).sum();
        let e = (g.y[s] - g.med_y) - pred_r;
        let ew = e.clamp(-WINSOR_CLAMP, WINSOR_CLAMP);
        e_full[s] = e;
        e_win_sq[s] = ew * ew;
        rss_win += ew * ew;
    }
    let df_bg = ((n_samples as f64) - 2.0 - (q as f64)).max(1.0);
    let df_mod = df_bg + PRIOR_DF;
    for (s, sample_vec) in by_sample.iter_mut().enumerate() {
        let h_s = basis.iter().map(|vk| vk[s] * vk[s]).sum::<f64>() / denom_ridge;
        let log2_fc = e_full[s] / (1.0 - h_s).max(1e-6);
        let expected_tpm = (2.0_f64.powf(g.y[s] - log2_fc) - 1.0).max(0.0);
        let rss_loo = (rss_win - e_win_sq[s]).max(0.0);
        let var_mod = (rss_loo + PRIOR_DF * PRIOR_VAR) / df_mod;
        let se = (var_mod / (1.0 - h_s).max(1e-6)).sqrt().max(1e-9);
        let z_score = log2_fc / se;
        let p_value = student_t_two_sided_p(z_score, df_mod);
        sample_vec.push((g_idx, expected_tpm, log2_fc, z_score, p_value));
    }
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

    #[test]
    fn outrider_single_sample_loo_detects_nmd_dropout_and_regresses_batch_confounder() {
        let n_samples = 12usize;
        let n_genes = 20usize;
        let mut cohort: Vec<Vec<GeneQuantRecord>> = (0..n_samples)
            .map(|_| Vec::with_capacity(n_genes))
            .collect();
        for (s, sample) in cohort.iter_mut().enumerate() {
            let batch_shift = if s >= 6 { 1.4_f64 } else { -1.4_f64 };
            for g in 0..n_genes {
                let sign = if g < 10 { 1.0 } else { -0.8 };
                let j_rem = u8::try_from((s * 7 + g * 3) % 5).unwrap_or(0);
                let jitter = f64::from(j_rem) * 0.03 - 0.06;
                let mut log2_tpm = 6.0 + sign * batch_shift + jitter;
                let mut ase_fdr = 1.0;
                if s == 0 && g == 0 {
                    // Single-sample NMD haploinsufficiency dropout in sample 0, gene 0
                    log2_tpm -= 3.2;
                    ase_fdr = 0.001;
                }
                let tpm = (2.0_f64.powf(log2_tpm) - 1.0).max(0.0);
                sample.push(make_gene_rec(g, tpm, ase_fdr));
            }
        }
        let cfg = OutriderConfig::default();
        assert_eq!(
            detect_cohort_expression_outliers(&cohort[..2], &[], &cfg).len(),
            0
        );
        let calls = detect_cohort_expression_outliers(&cohort, &[], &cfg);
        assert_eq!(calls.len(), 1);
        let top = &calls[0];
        assert_eq!((top.sample_idx, top.gene_id.as_str()), (0, "ENSG0000"));
        assert!(top.log2_fc < -2.5 && top.padj_fdr < 1e-3 && top.nmd_mae_coupled);
        let tsv = format_outrider_outliers_tsv(&calls, &["chr1".into()]);
        assert!(tsv.contains("0\tENSG0000\tG0\tchr1\t+"));
    }
}

//! Toxic pseudoexon / `NMD`-coupled `ASE` detector and multi-sample case vs. control differential
//! expression (`DE`).
//!
//! Library-only: no `pulsar` command calls this module, and it is covered by unit tests on synthetic
//! data only. `H1`/`H2` in [`GeneQuantRecord`] are labels of one sample's phasing: they are compared
//! within a sample, never between samples.

use std::collections::BTreeMap;

use rustc_hash::{FxHashMap, FxHashSet};
use serde::{Deserialize, Serialize};

use crate::fmath;
use crate::outrider_null::{digamma, trigamma, trigamma_inverse};
use crate::quant::{GeneEntry, GeneQuantIndex, GeneQuantRecord, exon_overlap};
use crate::splicing::{Fraser2JaccardRow, PackedJunctionKey, SpliceStrand};
use crate::splicing_gene::JunctionAnnotator;
use crate::stats::{benjamini_hochberg_fdr, student_t_two_sided_p};

const MIN_PSEUDOEXON_LEN: u32 = 15;
const MAX_PSEUDOEXON_LEN: u32 = 300;
const MIN_ASE_DEPTH: u32 = 5;
/// `(contig, gene_id)`: `RefSeq` gives a pseudoautosomal gene the same id on `chrX` and `chrY`.
type GeneKey<'a> = (u8, &'a str);

/// Candidate deep-intronic cryptic / toxic pseudoexon (`15..=300 bp`) coupled with `ASJ` and `NMD` `ASE`.
/// Coordinates are 0-based in genomic order on both strands.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ToxicExonCandidate {
    pub gene_id: String,
    pub gene_name: String,
    pub chrom_id: u8,
    pub strand: SpliceStrand,
    pub upstream_donor: u32,
    pub pseudoexon_start: u32,
    pub pseudoexon_end: u32,
    pub downstream_acceptor: u32,
    pub pseudo_len: u32,
    /// Length not a multiple of 3 (an in-frame pseudoexon may still carry a stop codon).
    pub is_frameshift: bool,
    pub left_split_count: u32,
    pub right_split_count: u32,
    pub canonical_skip_count: u32,
    pub h1_alt_count: u32,
    pub h2_ref_count: u32,
    pub asj_h1_fraction: f64,
    pub ase_alt_fraction: f64,
    pub ase_padj_fdr: f64,
    /// The gene is allele-imbalanced against the haplotype that carries the pseudoexon, as expected
    /// when `NMD` removes its transcripts; an unphased pseudoexon must be a frameshift instead.
    pub nmd_coupled_ase: bool,
}

/// Multi-sample Case vs. Control differential expression (`DE`) and `NMD`-`ASE` call per gene.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DifferentialGeneCall {
    pub gene_id: String,
    pub gene_name: String,
    pub chrom_id: u8,
    pub strand: SpliceStrand,
    /// Geometric mean of `TPM + 1`, minus 1 (as `case_mean_tpm`).
    pub control_mean_tpm: f64,
    pub case_mean_tpm: f64,
    pub log2_fold_change: f64,
    pub t_stat: f64,
    /// Moderated Welch t-test on `log2(TPM + 1)`; `1` (and `t_stat` 0) when a group has one sample.
    pub p_value: f64,
    pub padj_fdr: f64,
    /// Across multi-sample cohorts (where H1/H2 labels are sample-local), reports `0.5 + depth-weighted mean |af - 0.5|`.
    pub case_ase_alt_fraction: f64,
    pub case_ase_padj_fdr: f64,
    pub nmd_coupled_ase: bool,
    pub is_significant_de: bool,
}

/// Identify deep-intronic cryptic / toxic pseudoexons (`15..=300 bp`) and couple them with `ASJ` and `NMD` `ASE`.
#[must_use]
pub fn detect_toxic_exons_and_nmd(
    index: &GeneQuantIndex,
    jaccard_rows: &[Fraser2JaccardRow],
    gene_records: &[GeneQuantRecord],
) -> Vec<ToxicExonCandidate> {
    let mut by_gene: BTreeMap<u32, Vec<Fraser2JaccardRow>> = BTreeMap::new();
    let mut reads: FxHashMap<PackedJunctionKey, u32> = FxHashMap::default();
    let annotator = JunctionAnnotator::new(index);
    for &r in jaccard_rows.iter().filter(|r| r.split_count > 0) {
        *reads.entry(r.key).or_insert(0) += r.split_count;
        let intron = (r.key.donor_pos(), r.key.acceptor_pos());
        if let Some((g_idx, None, _)) = annotator.classify(r.key.chrom_id(), intron, r.key.strand())
        {
            by_gene.entry(g_idx).or_default().push(r);
        }
    }
    let records: FxHashMap<GeneKey<'_>, &GeneQuantRecord> = gene_records
        .iter()
        .map(|r| ((r.chrom_id, r.gene_id.as_str()), r))
        .collect();
    let mut out = Vec::new();
    for (g_idx, mut juncs) in by_gene {
        juncs.sort_unstable_by_key(|r| (r.key.donor_pos(), r.key.acceptor_pos(), r.key));
        let g = &index.genes[g_idx as usize];
        let rec = records.get(&(g.chrom_id, g.gene_id.as_str())).copied();
        scan_gene_toxic_exon_pairs(g, &juncs, &reads, rec, &mut out);
    }
    out
}

/// Whether the gene's `ASE` fits `NMD` of the transcripts with the pseudoexon, given its `(h1, h2)`
/// junction reads: the gene must be imbalanced, and against the pseudoexon's haplotype. Equal use on
/// both haplotypes cannot cause `ASE`; without phased junction reads a frameshift is required.
fn is_nmd_coupled(rec: &GeneQuantRecord, (h1, h2): (u32, u32), is_frameshift: bool) -> bool {
    let gene_dev = rec.ase_alt_fraction - 0.5;
    let imbalanced = rec.h1_alt_count + rec.h2_ref_count >= MIN_ASE_DEPTH
        && (rec.ase_padj_fdr < 0.05 || gene_dev.abs() >= 0.15);
    if !imbalanced {
        return false;
    }
    let depth = h1 + h2;
    if depth < MIN_ASE_DEPTH {
        return is_frameshift;
    }
    let exon_dev = f64::from(h1) / f64::from(depth) - 0.5;
    exon_dev.abs() >= 0.20 && (exon_dev > 0.0) != (gene_dev > 0.0)
}

fn scan_gene_toxic_exon_pairs(
    g: &GeneEntry,
    juncs: &[Fraser2JaccardRow],
    reads: &FxHashMap<PackedJunctionKey, u32>,
    rec: Option<&GeneQuantRecord>,
    out: &mut Vec<ToxicExonCandidate>,
) {
    for j_l in juncs {
        let (u_don, p_start) = (j_l.key.donor_pos(), j_l.key.acceptor_pos());
        let start_r = juncs.partition_point(|r| r.key.donor_pos() < p_start + MIN_PSEUDOEXON_LEN);
        for j_r in &juncs[start_r..] {
            let (p_end, d_acc) = (j_r.key.donor_pos(), j_r.key.acceptor_pos());
            let pseudo_len = p_end.saturating_sub(p_start);
            if pseudo_len > MAX_PSEUDOEXON_LEN {
                break;
            }
            let skip_cnt = PackedJunctionKey::new(g.chrom_id, u_don, d_acc, j_l.key.strand())
                .and_then(|k| reads.get(&k).copied())
                .unwrap_or(0);
            let adj_ex =
                |w: &[(u32, u32)]| w[0].1.abs_diff(u_don) <= 50 && w[1].0.abs_diff(d_acc) <= 50;
            if j_r.key.strand() != j_l.key.strand()
                || pseudo_len < MIN_PSEUDOEXON_LEN
                || exon_overlap(&g.union_exons, p_start, p_end) * 2 >= pseudo_len
                || (skip_cnt == 0 && !g.union_exons.windows(2).any(adj_ex))
            {
                continue;
            }
            let (is_fs, h1, h2) = (
                !pseudo_len.is_multiple_of(3),
                j_l.h1_alt_count + j_r.h1_alt_count,
                j_l.h2_ref_count + j_r.h2_ref_count,
            );
            let tot = h1 + h2;
            let asj_h1_fraction =
                [0.5, f64::from(h1) / f64::from(tot.max(1))][usize::from(tot > 0)];
            out.push(ToxicExonCandidate {
                gene_id: g.gene_id.clone(),
                gene_name: g.gene_name.clone(),
                chrom_id: g.chrom_id,
                strand: g.strand,
                upstream_donor: u_don,
                pseudoexon_start: p_start,
                pseudoexon_end: p_end,
                downstream_acceptor: d_acc,
                pseudo_len,
                is_frameshift: is_fs,
                left_split_count: j_l.split_count,
                right_split_count: j_r.split_count,
                canonical_skip_count: skip_cnt,
                h1_alt_count: h1,
                h2_ref_count: h2,
                asj_h1_fraction,
                ase_alt_fraction: rec.map_or(0.5, |r| r.ase_alt_fraction),
                ase_padj_fdr: rec.map_or(1.0, |r| r.ase_padj_fdr),
                nmd_coupled_ase: rec.is_some_and(|r| is_nmd_coupled(r, (h1, h2), is_fs)),
            });
        }
    }
}

/// Compare multi-sample control vs. case [`GeneQuantRecord`] cohorts for differential expression and `NMD`-`ASE`.
#[must_use]
pub fn compare_case_control_expression(
    controls: &[Vec<GeneQuantRecord>],
    cases: &[Vec<GeneQuantRecord>],
) -> Vec<DifferentialGeneCall> {
    compare_case_control_with_toxic_exons(controls, cases, &[])
}

/// Compare multi-sample control vs. case expression cohorts coupled with [`ToxicExonCandidate`] calls.
#[must_use]
pub fn compare_case_control_with_toxic_exons(
    controls: &[Vec<GeneQuantRecord>],
    cases: &[Vec<GeneQuantRecord>],
    toxic_exons: &[ToxicExonCandidate],
) -> Vec<DifferentialGeneCall> {
    if controls.is_empty() || cases.is_empty() {
        return Vec::new();
    }
    let mut genes: Vec<&GeneQuantRecord> = Vec::new();
    let mut gene_idx: FxHashMap<GeneKey<'_>, usize> = FxHashMap::default();
    for r in controls.iter().chain(cases.iter()).flatten() {
        gene_idx
            .entry((r.chrom_id, r.gene_id.as_str()))
            .or_insert_with(|| {
                genes.push(r);
                genes.len() - 1
            });
    }
    let ctrl_tpms = log_tpm_by_gene(controls, &gene_idx);
    let case_tpms = log_tpm_by_gene(cases, &gene_idx);
    let case_ase = case_ase_by_gene(cases, &gene_idx);
    let toxic: FxHashSet<GeneKey<'_>> = toxic_exons
        .iter()
        .filter(|t| t.nmd_coupled_ase)
        .map(|t| (t.chrom_id, t.gene_id.as_str()))
        .collect();
    let stats: Vec<[GroupStat; 2]> = ctrl_tpms
        .iter()
        .zip(&case_tpms)
        .map(|(c, k)| [GroupStat::new(c), GroupStat::new(k)])
        .collect();
    let prior = VariancePrior::fit(&stats);
    let mut calls: Vec<DifferentialGeneCall> = genes
        .iter()
        .enumerate()
        .map(|(i, g)| {
            let has_toxic = toxic.contains(&(g.chrom_id, g.gene_id.as_str()));
            build_single_de_call(g, stats[i], prior, case_ase[i], has_toxic)
        })
        .collect();
    apply_de_bh_fdr(&mut calls);
    calls
}

/// `log2(TPM + 1)` as `[gene][sample]`; a gene without a record in a sample has TPM 0.
fn log_tpm_by_gene(
    samples: &[Vec<GeneQuantRecord>],
    gene_idx: &FxHashMap<GeneKey<'_>, usize>,
) -> Vec<Vec<f64>> {
    let mut out = vec![vec![0.0_f64; samples.len()]; gene_idx.len()];
    for (s_idx, r) in samples
        .iter()
        .enumerate()
        .flat_map(|(s, recs)| recs.iter().map(move |r| (s, r)))
    {
        if let Some(&g) = gene_idx.get(&(r.chrom_id, r.gene_id.as_str())) {
            out[g][s_idx] = fmath::log2(r.tpm + 1.0);
        }
    }
    out
}

/// Per gene over the case samples with phased depth `>= 5`: `(mean |af - 0.5| weighted by depth,
/// smallest ASE FDR, Bonferroni-corrected for those samples)`.
fn case_ase_by_gene(
    cases: &[Vec<GeneQuantRecord>],
    gene_idx: &FxHashMap<GeneKey<'_>, usize>,
) -> Vec<(f64, f64)> {
    let mut acc = vec![(0.0_f64, 0u32, 1.0_f64, 0u32); gene_idx.len()];
    for r in cases.iter().flatten() {
        let depth = r.h1_alt_count + r.h2_ref_count;
        if let Some(&g) = gene_idx.get(&(r.chrom_id, r.gene_id.as_str()))
            && depth >= MIN_ASE_DEPTH
        {
            let e = &mut acc[g];
            e.0 += f64::from(depth) * (r.ase_alt_fraction - 0.5).abs();
            e.1 = e.1.saturating_add(depth);
            e.2 = e.2.min(r.ase_padj_fdr);
            e.3 += 1;
        }
    }
    acc.into_iter()
        .map(|(dev, depth, padj, n)| {
            let mean_dev = dev / f64::from(depth.max(1));
            (mean_dev, (padj * f64::from(n.max(1))).min(1.0))
        })
        .collect()
}

/// Mean and unbiased variance of one group's `log2(TPM + 1)` for one gene (`df = n - 1`).
#[derive(Debug, Copy, Clone)]
struct GroupStat {
    n: f64,
    mean: f64,
    var: f64,
}

impl GroupStat {
    #[expect(clippy::cast_precision_loss, reason = "sample counts fit in f64")]
    fn new(xs: &[f64]) -> Self {
        let n = xs.len() as f64;
        let mean = xs.iter().sum::<f64>() / n.max(1.0);
        let ss: f64 = xs.iter().map(|x| (x - mean).powi(2)).sum();
        let var = ss / (n - 1.0).max(1.0);
        Self { n, mean, var }
    }

    fn df(self) -> f64 {
        (self.n - 1.0).max(0.0)
    }
}

/// Inverse-gamma prior of the within-group variances: `s0_sq` with `d0` degrees of freedom.
#[derive(Debug, Copy, Clone)]
struct VariancePrior {
    d0: f64,
    s0_sq: f64,
}

/// Stands for an infinite prior df: Student's t is normal to far below any reported digit.
const MAX_PRIOR_DF: f64 = 1e6;

impl VariancePrior {
    /// Moment estimate of Smyth (2004): `ln s^2` of a gene has variance `trigamma(df/2) +
    /// trigamma(d0/2)`. The variances come from the data of all genes, so noisy cohorts get a large
    /// `s0_sq`; with fewer than two genes that vary there is no prior (`d0 = 0`).
    #[expect(clippy::cast_precision_loss, reason = "gene counts fit in f64")]
    fn fit(stats: &[[GroupStat; 2]]) -> Self {
        let obs: Vec<(f64, f64)> = stats
            .iter()
            .flatten()
            .filter(|s| s.df() > 0.0 && s.var > 1e-12)
            .map(|s| {
                let half = s.df() / 2.0;
                let e = fmath::ln(s.var) - digamma(half) + fmath::ln(half);
                (e, trigamma(half))
            })
            .collect();
        let n = obs.len() as f64;
        if obs.len() < 3 {
            return Self {
                d0: 0.0,
                s0_sq: 0.0,
            };
        }
        let mean = obs.iter().map(|o| o.0).sum::<f64>() / n;
        let spread = obs.iter().map(|o| (o.0 - mean).powi(2)).sum::<f64>() / (n - 1.0);
        let excess = spread - obs.iter().map(|o| o.1).sum::<f64>() / n;
        if excess <= 0.0 {
            return Self {
                d0: MAX_PRIOR_DF,
                s0_sq: fmath::exp(mean),
            };
        }
        let half = trigamma_inverse(excess);
        Self {
            d0: (2.0 * half).min(MAX_PRIOR_DF),
            s0_sq: fmath::exp(mean + digamma(half) - fmath::ln(half)),
        }
    }

    /// Moderated squared standard error of the group mean, split into its `(prior, data)` parts.
    fn squared_se(self, g: GroupStat) -> (f64, f64) {
        let df = (self.d0 + g.df()).max(f64::MIN_POSITIVE);
        let se2 = (self.d0 * self.s0_sq + g.df() * g.var) / df / g.n.max(1.0);
        (se2 * self.d0 / df, se2 * g.df() / df)
    }

    /// Welch t statistic and two-sided p-value of `case - control` with moderated group variances.
    ///
    /// In the Welch-Satterthwaite df the prior is one component with `d0` df, not one per group: a
    /// gene that is more variable than the prior is so in both groups, so the errors add up.
    fn welch_t(self, [ctrl, case]: [GroupStat; 2]) -> (f64, f64) {
        // The variance of a single sample is unknown, and the prior knows only the other group's: a
        // noisier single sample would be called in half of its genes. `outrider` tests one sample.
        if ctrl.df().min(case.df()) <= 0.0 {
            return (0.0, 1.0);
        }
        let ((prior0, data0), (prior1, data1)) = (self.squared_se(ctrl), self.squared_se(case));
        let prior = prior0 + prior1;
        let var = prior + data0 + data1;
        if var <= 0.0 {
            return (0.0, 1.0);
        }
        let part = |v: f64, df: f64| if df > 0.0 { v * v / df } else { 0.0 };
        let df =
            var * var / (part(prior, self.d0) + part(data0, ctrl.df()) + part(data1, case.df()));
        let t = (case.mean - ctrl.mean) / var.sqrt();
        (t, student_t_two_sided_p(t, df.max(1.0)))
    }
}

fn build_single_de_call(
    gene: &GeneQuantRecord,
    groups: [GroupStat; 2],
    prior: VariancePrior,
    (ase_dev, case_ase_padj_fdr): (f64, f64),
    has_toxic: bool,
) -> DifferentialGeneCall {
    let [control_mean_tpm, case_mean_tpm] =
        groups.map(|g| (fmath::powf(2.0_f64, g.mean) - 1.0).max(0.0));
    let log2_fold_change = groups[1].mean - groups[0].mean;
    let (t_stat, p_value) = prior.welch_t(groups);
    DifferentialGeneCall {
        gene_id: gene.gene_id.clone(),
        gene_name: gene.gene_name.clone(),
        chrom_id: gene.chrom_id,
        strand: gene.strand,
        control_mean_tpm,
        case_mean_tpm,
        log2_fold_change,
        t_stat,
        p_value,
        padj_fdr: 1.0,
        case_ase_alt_fraction: 0.5 + ase_dev,
        case_ase_padj_fdr,
        nmd_coupled_ase: has_toxic || (case_ase_padj_fdr < 0.05 && log2_fold_change <= -0.20),
        is_significant_de: false,
    }
}

fn apply_de_bh_fdr(calls: &mut [DifferentialGeneCall]) {
    let tested: Vec<usize> = calls
        .iter()
        .enumerate()
        .filter_map(|(i, c)| (c.control_mean_tpm + c.case_mean_tpm > 0.0).then_some(i))
        .collect();
    let p_vals: Vec<f64> = tested.iter().map(|&i| calls[i].p_value).collect();
    for (&idx, q) in tested.iter().zip(benjamini_hochberg_fdr(&p_vals)) {
        calls[idx].padj_fdr = q;
        calls[idx].is_significant_de = q <= 0.05 && calls[idx].log2_fold_change.abs() >= 0.50;
    }
}

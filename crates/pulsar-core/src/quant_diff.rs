//! Phase-aware exonic + junction `ASE` combiner, inline Toxic Pseudoexon (`CrypticPseudoexon`)
//! & `NMD`-coupled `ASE` detector, and multi-sample Case vs. Control differential expression (`DE`).

use std::collections::BTreeMap;

use rustc_hash::FxHashMap;
use serde::{Deserialize, Serialize};

use crate::aligner::IndexedChrom;
use crate::fmath;
use crate::phasing::{DiscoveredRnaVariant, NativePhasingReport, VariantClass};
use crate::phasing_indel::DiscoveredRnaIndel;
use crate::quant::{GeneQuantIndex, GeneQuantRecord, exon_overlap};
use crate::quant_vcf_ase::{GenePhaseCounts, SiteCounts, phase_set};
use crate::splicing::{Fraser2JaccardRow, SpliceStrand};
use crate::stats::benjamini_hochberg_fdr;
pub(crate) use crate::stats::student_t_two_sided_p;

const MIN_PSEUDOEXON_LEN: u32 = 15;
const MAX_PSEUDOEXON_LEN: u32 = 300;
const MIN_ASE_DEPTH: u32 = 5;

/// Classification of a called transcriptomic variant site.
#[derive(Debug, Copy, Clone, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum VariantClassification {
    #[default]
    GermlineSnp,
    GermlineIndel,
    GermlineHomAlt,
    RnaEditAtoI,
    RnaEditCtoU,
    Other,
}

impl From<VariantClass> for VariantClassification {
    fn from(vc: VariantClass) -> Self {
        match vc {
            VariantClass::GermlineHet => Self::GermlineSnp,
            VariantClass::GermlineHomAlt => Self::GermlineHomAlt,
            VariantClass::RnaEditAtoI => Self::RnaEditAtoI,
            VariantClass::RnaEditCtoU => Self::RnaEditCtoU,
        }
    }
}

/// Unified variant call record emitted by short-read VCF genotyping or native long-read phasing.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct CalledVariant {
    pub chrom_id: u8,
    pub pos_0b: u32,
    pub ref_allele: Vec<u8>,
    pub alt_allele: Vec<u8>,
    pub ref_count: u32,
    pub alt_count: u32,
    pub classification: VariantClassification,
    pub genotype: String,
    pub phase_set_1b: Option<u32>,
    pub gq: u8,
}

impl Default for CalledVariant {
    fn default() -> Self {
        Self {
            chrom_id: 0,
            pos_0b: 0,
            ref_allele: vec![b'N'],
            alt_allele: vec![b'N'],
            ref_count: 0,
            alt_count: 0,
            classification: VariantClassification::GermlineSnp,
            genotype: String::from("0/1"),
            phase_set_1b: None,
            gq: 60,
        }
    }
}

fn fmt_phased_gt(phase_set_1b: Option<u32>, alt_on_hap1: bool, hom_alt: bool) -> String {
    if hom_alt {
        return String::from("1/1");
    }
    String::from(
        ["0/1", "0|1", "1|0"][usize::from(phase_set_1b.is_some()) * (1 + usize::from(alt_on_hap1))],
    )
}

impl CalledVariant {
    /// Convert a [`DiscoveredRnaVariant`] into a unified [`CalledVariant`].
    #[must_use]
    pub fn from_discovered_snp(v: &DiscoveredRnaVariant) -> Self {
        let hom = v.class == VariantClass::GermlineHomAlt;
        Self {
            chrom_id: v.chrom_id,
            pos_0b: v.pos_0b,
            ref_allele: vec![v.ref_base],
            alt_allele: vec![v.alt_base],
            ref_count: v.ref_count,
            alt_count: v.alt_count,
            classification: VariantClassification::from(v.class),
            genotype: fmt_phased_gt(v.phase_set_1b, v.alt_on_hap1, hom),
            phase_set_1b: v.phase_set_1b,
            gq: v.gq,
        }
    }

    /// Convert a [`DiscoveredRnaIndel`] into a unified [`CalledVariant`].
    #[must_use]
    pub fn from_discovered_indel(v: &DiscoveredRnaIndel) -> Self {
        let classification = if v.ref_allele.len() == v.alt_allele.len() {
            VariantClassification::Other
        } else {
            VariantClassification::GermlineIndel
        };
        Self {
            chrom_id: v.chrom_id,
            pos_0b: v.pos_0b,
            ref_allele: v.ref_allele.clone(),
            alt_allele: v.alt_allele.clone(),
            ref_count: v.ref_count,
            alt_count: v.alt_count,
            classification,
            genotype: fmt_phased_gt(v.phase_set_1b, v.alt_on_hap1, false),
            phase_set_1b: v.phase_set_1b,
            gq: v.gq,
        }
    }

    /// Convert all SNPs and indels in a [`NativePhasingReport`] into sorted [`CalledVariant`] records.
    #[must_use]
    pub fn from_phasing_report(report: &NativePhasingReport) -> Vec<Self> {
        let mut out: Vec<Self> = report
            .variants
            .iter()
            .map(Self::from_discovered_snp)
            .chain(report.indels.iter().map(Self::from_discovered_indel))
            .collect();
        out.sort_by_key(|v| (v.chrom_id, v.pos_0b));
        out
    }

    /// Orient `(h1_count, h2_count, phase_set_1b)` for heterozygous germline variants.
    #[must_use]
    pub fn phased_h1_h2_counts(&self) -> Option<(u32, u32, Option<u32>)> {
        if !matches!(
            self.classification,
            VariantClassification::GermlineSnp | VariantClassification::GermlineIndel
        ) || self.ref_count + self.alt_count == 0
        {
            return None;
        }
        let ps = Some(self.phase_set_1b.unwrap_or(1));
        match self.genotype.trim() {
            "1|0" => Some((self.alt_count, self.ref_count, ps)),
            "0|1" => Some((self.ref_count, self.alt_count, ps)),
            "0/1" | "1/0" => Some((self.alt_count, self.ref_count, None)),
            _ => None,
        }
    }
}

/// Candidate deep-intronic cryptic / toxic pseudoexon (`15..=300 bp`) coupled with `ASJ` and `NMD` `ASE`.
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
    pub is_frameshift: bool,
    pub left_split_count: u32,
    pub right_split_count: u32,
    pub canonical_skip_count: u32,
    pub h1_alt_count: u32,
    pub h2_ref_count: u32,
    pub asj_h1_fraction: f64,
    pub ase_alt_fraction: f64,
    pub ase_padj_fdr: f64,
    pub nmd_coupled_ase: bool,
}

/// Multi-sample Case vs. Control differential expression (`DE`) and `NMD`-`ASE` call per gene.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DifferentialGeneCall {
    pub gene_id: String,
    pub gene_name: String,
    pub chrom_id: u8,
    pub strand: SpliceStrand,
    pub control_mean_tpm: f64,
    pub case_mean_tpm: f64,
    pub log2_fold_change: f64,
    pub t_stat: f64,
    pub p_value: f64,
    pub padj_fdr: f64,
    /// Across multi-sample cohorts (where H1/H2 labels are sample-local), reports `0.5 + depth-weighted mean |af - 0.5|`.
    pub case_ase_alt_fraction: f64,
    pub case_ase_padj_fdr: f64,
    pub nmd_coupled_ase: bool,
    pub is_significant_de: bool,
}

/// The two alleles counted at a het SNP: `((other, ALT) counts, (other, ALT) bases)`. `other` is
/// REF, or the second ALT of a `1|2` site. An unphased site with two ALTs keeps its two best
/// supported alleles, because a site-only VCF does not say which two of the three are carried.
fn het_allele_pair(
    [r, a, a2]: [u32; 3],
    (rb, ab, second): (u8, u8, Option<u8>),
    unphased: bool,
) -> ((u32, u32), (u8, u8)) {
    match second {
        Some(b2) if !unphased || r <= a.min(a2) => ((a2, a), (b2, ab)),
        Some(b2) if a < a2 => ((r, a2), (rb, b2)),
        _ => ((r, a), (rb, ab)),
    }
}

/// Convert accumulated per-site allele observations into sorted [`CalledVariant`] records.
#[must_use]
pub(crate) fn finalize_vcf_variant_calls(
    chroms: &[IndexedChrom],
    shard_maps: Vec<SiteCounts>,
) -> Vec<CalledVariant> {
    let mut merged: BTreeMap<(u8, u32), [u32; 3]> = BTreeMap::new();
    for (key, c) in shard_maps.into_iter().flatten() {
        let e = merged.entry(key).or_insert([0; 3]);
        e.iter_mut().zip(c).for_each(|(d, s)| *d += s);
    }
    (merged.into_iter())
        .filter_map(|((chrom_id, pos_0b), counts)| {
            let chr = chroms.get(usize::from(chrom_id))?;
            let p = pos_0b as usize;
            let (ref_b, raw_alt) = (*chr.ref_seq.get(p)?, chr.alt_base_at(p)?);
            let second = chr.het_second_alts.binary_search_by_key(&pos_0b, |e| e.0);
            let second = second.ok().map(|i| chr.het_second_alts[i].1);
            let unphased = chr.unphased_het_snps.binary_search(&pos_0b).is_ok();
            let bases = (ref_b, raw_alt.to_ascii_uppercase(), second);
            let ((ref_count, alt_count), (other, alt)) = het_allele_pair(counts, bases, unphased);
            if ref_count + alt_count == 0 {
                return None; // REF reads only, at a site where the sample carries no REF
            }
            let gt = match (unphased, raw_alt.is_ascii_lowercase()) {
                (true, _) => "0/1",
                (false, true) => "0|1",
                (false, false) => "1|0",
            };
            Some(CalledVariant {
                chrom_id,
                pos_0b,
                ref_allele: vec![other],
                alt_allele: vec![alt],
                ref_count,
                alt_count,
                phase_set_1b: (!unphased).then(|| phase_set(chr, pos_0b)),
                genotype: String::from(gt),
                ..CalledVariant::default()
            })
        })
        .collect()
}

/// `a` replaces `b` as a gene's ASE evidence only with more fragments. Depth carries no
/// information on the imbalance, so picking by it keeps the ASE p-value calibrated.
const fn deeper(a: (u32, u32), b: (u32, u32)) -> bool {
    a.0 + a.1 > b.0 + b.1
}

/// Haplotype `(H1, H2)` fragment counts per gene from the deepest single source, so no fragment
/// counts twice: a phase set's fragments (`fragment_ase`, each counted once per gene), a single
/// het site of `variant_calls` (unphased, or phased without fragment counts: one read can cover
/// several sites), or a splice site's haplotype-tagged junction reads.
#[must_use]
pub(crate) fn accumulate_combined_ase(
    index: &GeneQuantIndex,
    jaccard_rows: &[Fraser2JaccardRow],
    variant_calls: &[CalledVariant],
    fragment_ase: &GenePhaseCounts,
) -> Vec<(u32, u32)> {
    let n_genes = index.genes.len();
    let mut var_ase = vec![(0u32, 0u32); n_genes];
    let mut phased: BTreeMap<(u32, u32), (u32, u32)> = BTreeMap::new();
    for v in variant_calls {
        let Some((h1, h2, ps_opt)) = v.phased_h1_h2_counts() else {
            continue;
        };
        for g_idx in index.ase_site_genes(v.chrom_id, v.pos_0b) {
            let best = match ps_opt {
                Some(ps) => phased.entry((g_idx, ps)).or_default(),
                None => &mut var_ase[g_idx as usize],
            };
            if deeper((h1, h2), *best) {
                *best = (h1, h2);
            }
        }
    }
    for (&key, &cnt) in fragment_ase {
        let best = phased.entry(key).or_default();
        if !deeper(*best, cnt) {
            *best = cnt;
        }
    }
    // Fragment haplotype tags (junction ASE) of a gene over several phase sets mix unrelated H1/H2.
    let mut multi_ps = vec![false; n_genes];
    for ((g, _), (g2, _)) in phased.keys().zip(phased.keys().skip(1)) {
        multi_ps[*g as usize] |= g == g2;
    }
    for ((g_idx, _ps), cand) in phased {
        if !deeper(var_ase[g_idx as usize], cand) {
            var_ase[g_idx as usize] = cand;
        }
    }
    var_ase
        .into_iter()
        .zip(accumulate_best_junction_ase(index, jaccard_rows))
        .zip(multi_ps)
        .map(|((v, j), multi)| if !multi && deeper(j, v) { j } else { v })
        .collect()
}

fn accumulate_best_junction_ase(
    index: &GeneQuantIndex,
    jaccard_rows: &[Fraser2JaccardRow],
) -> Vec<(u32, u32)> {
    let mut by_site: BTreeMap<(u32, bool, u32), (u32, u32)> = BTreeMap::new();
    for r in jaccard_rows {
        let (h1, h2) = (r.h1_alt_count, r.h2_ref_count);
        let (cid, d, a) = (r.key.chrom_id(), r.key.donor_pos(), r.key.acceptor_pos());
        if h1 + h2 > 0
            && let Some(g) = index.lookup_junc(cid, d, a)
        {
            for (is_acc, pos) in [(false, d), (true, a)] {
                let s = by_site.entry((g, is_acc, pos)).or_insert((0, 0));
                *s = (s.0 + h1, s.1 + h2);
            }
        }
    }
    let mut ase = vec![(0u32, 0u32); index.genes.len()];
    for ((g, _, _), (h1, h2)) in by_site {
        if deeper((h1, h2), ase[g as usize]) {
            ase[g as usize] = (h1, h2);
        }
    }
    ase
}

/// Identify deep-intronic cryptic / toxic pseudoexons (`15..=300 bp`) and couple them with `ASJ` and `NMD` `ASE`.
#[must_use]
pub fn detect_toxic_exons_and_nmd(
    index: &GeneQuantIndex,
    jaccard_rows: &[Fraser2JaccardRow],
    gene_records: &[GeneQuantRecord],
) -> Vec<ToxicExonCandidate> {
    let mut by_gene: BTreeMap<u32, Vec<Fraser2JaccardRow>> = BTreeMap::new();
    let mut skip_map: FxHashMap<(u8, u32, u32), u32> = FxHashMap::default();
    for &r in jaccard_rows.iter().filter(|r| r.split_count > 0) {
        let (cid, d, a) = (r.key.chrom_id(), r.key.donor_pos(), r.key.acceptor_pos());
        *skip_map.entry((cid, d, a)).or_insert(0) += r.split_count;
        if let Some(g_idx) = index.lookup_junc(cid, d, a) {
            by_gene.entry(g_idx).or_default().push(r);
        }
    }
    let mut out = Vec::new();
    for (g_idx, mut juncs) in by_gene {
        juncs.sort_unstable_by_key(|r| (r.key.donor_pos(), r.key.acceptor_pos()));
        let g = &index.genes[g_idx as usize];
        let ase = gene_records
            .get(g_idx as usize)
            .filter(|r| r.gene_id == g.gene_id)
            .or_else(|| gene_records.iter().find(|r| r.gene_id == g.gene_id))
            .map_or((0.5, 1.0, false), |r| {
                let sk = r.h1_alt_count + r.h2_ref_count >= MIN_ASE_DEPTH
                    && (r.ase_padj_fdr < 0.05 || (r.ase_alt_fraction - 0.5).abs() >= 0.15);
                (r.ase_alt_fraction, r.ase_padj_fdr, sk)
            });
        scan_gene_toxic_exon_pairs(g, &juncs, &skip_map, ase, &mut out);
    }
    out
}

fn scan_gene_toxic_exon_pairs(
    g: &crate::quant::GeneEntry,
    juncs: &[Fraser2JaccardRow],
    skip_map: &FxHashMap<(u8, u32, u32), u32>,
    (ase_af, ase_fdr, g_skew): (f64, f64, bool),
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
            let skip_cnt = skip_map
                .get(&(g.chrom_id, u_don, d_acc))
                .copied()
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
            let j_imb = tot >= MIN_ASE_DEPTH && (asj_h1_fraction - 0.5).abs() >= 0.20;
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
                ase_alt_fraction: ase_af,
                ase_padj_fdr: ase_fdr,
                nmd_coupled_ase: (is_fs && (g_skew || j_imb)) || (j_imb && g_skew),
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
    let mut gene_meta: Vec<(String, String, u8, SpliceStrand)> = Vec::new();
    let mut gene_idx_map: FxHashMap<String, usize> = FxHashMap::default();
    for r in controls.iter().chain(cases.iter()).flatten() {
        if !gene_idx_map.contains_key(&r.gene_id) {
            gene_idx_map.insert(r.gene_id.clone(), gene_meta.len());
            gene_meta.push((r.gene_id.clone(), r.gene_name.clone(), r.chrom_id, r.strand));
        }
    }
    let n_genes = gene_meta.len();
    let mut ctrl_tpms = vec![vec![0.0_f64; controls.len()]; n_genes];
    let mut case_tpms = vec![vec![0.0_f64; cases.len()]; n_genes];
    let mut case_ase = vec![(0.0_f64, 0u32, 1.0_f64); n_genes];
    accumulate_cohort_metrics(
        (controls, cases),
        &gene_idx_map,
        (&mut ctrl_tpms, &mut case_tpms),
        &mut case_ase,
    );
    let mut calls: Vec<DifferentialGeneCall> = gene_meta
        .into_iter()
        .enumerate()
        .map(|(i, m)| {
            let tox = toxic_exons
                .iter()
                .any(|t| t.gene_id == m.0 && t.nmd_coupled_ase);
            build_single_de_call(m, &ctrl_tpms[i], &case_tpms[i], case_ase[i], tox)
        })
        .collect();
    apply_de_bh_fdr(&mut calls);
    calls
}

#[expect(clippy::cast_precision_loss, reason = "cohort size fits in f64")]
fn accumulate_cohort_metrics(
    (controls, cases): (&[Vec<GeneQuantRecord>], &[Vec<GeneQuantRecord>]),
    gene_idx_map: &FxHashMap<String, usize>,
    (ctrl_tpms, case_tpms): (&mut [Vec<f64>], &mut [Vec<f64>]),
    case_ase: &mut [(f64, u32, f64)],
) {
    let mut cov_cnt = vec![0usize; case_ase.len()];
    for (s_idx, sample) in controls.iter().enumerate() {
        for r in sample {
            if let Some(&g_idx) = gene_idx_map.get(&r.gene_id) {
                ctrl_tpms[g_idx][s_idx] = r.tpm;
            }
        }
    }
    for (s_idx, sample) in cases.iter().enumerate() {
        for r in sample {
            if let Some(&g_idx) = gene_idx_map.get(&r.gene_id) {
                case_tpms[g_idx][s_idx] = r.tpm;
                let dp = r.h1_alt_count + r.h2_ref_count;
                if dp >= MIN_ASE_DEPTH {
                    cov_cnt[g_idx] += 1;
                    let entry = &mut case_ase[g_idx];
                    entry.0 += f64::from(dp) * (r.ase_alt_fraction - 0.5).abs();
                    entry.1 += dp;
                    entry.2 = entry.2.min(r.ase_padj_fdr);
                }
            }
        }
    }
    for (entry, &cnt) in case_ase.iter_mut().zip(&cov_cnt) {
        if cnt > 0 {
            entry.2 = (entry.2 * (cnt as f64)).min(1.0);
        }
    }
}

fn build_single_de_call(
    (gene_id, gene_name, chrom_id, strand): (String, String, u8, SpliceStrand),
    c_tpms: &[f64],
    k_tpms: &[f64],
    (dev_sum, ase_dp, case_ase_padj_fdr): (f64, u32, f64),
    has_toxic: bool,
) -> DifferentialGeneCall {
    let ((control_mean_tpm, case_mean_tpm), log2_fold_change, t_stat, p_value) =
        moderated_welch_t_test(c_tpms, k_tpms);
    let ase_dev = if ase_dp > 0 {
        dev_sum / f64::from(ase_dp)
    } else {
        0.0
    };
    let case_ase_alt_fraction = 0.5 + ase_dev;
    let nmd_coupled_ase = has_toxic
        || (case_ase_padj_fdr < 0.05 && log2_fold_change <= -0.20)
        || (ase_dev >= 0.25 && log2_fold_change <= -0.35);
    DifferentialGeneCall {
        gene_id,
        gene_name,
        chrom_id,
        strand,
        control_mean_tpm,
        case_mean_tpm,
        log2_fold_change,
        t_stat,
        p_value,
        padj_fdr: 1.0,
        case_ase_alt_fraction,
        case_ase_padj_fdr,
        nmd_coupled_ase,
        is_significant_de: false,
    }
}

#[expect(clippy::cast_precision_loss, reason = "sample counts fit in f64")]
fn moderated_welch_t_test(c_tpms: &[f64], k_tpms: &[f64]) -> ((f64, f64), f64, f64, f64) {
    if c_tpms.iter().sum::<f64>() + k_tpms.iter().sum::<f64>() <= 1e-9 {
        return ((0.0, 0.0), 0.0, 0.0, 1.0);
    }
    let log_stats = |xs: &[f64]| {
        let n = xs.len().max(1) as f64;
        let m = xs.iter().map(|&x| fmath::log2(x + 1.0)).sum::<f64>() / n;
        let ss: f64 = xs.iter().map(|&x| (fmath::log2(x + 1.0) - m).powi(2)).sum();
        let df_g = (n - 1.0).max(0.0) + 2.0;
        (n, m, (ss + 2.0 * 0.015) / df_g, df_g)
    };
    let ((n0, m0, var0, df0), (n1, m1, var1, df1)) = (log_stats(c_tpms), log_stats(k_tpms));
    let (se0, se1) = (var0 / n0, var1 / n1);
    let log2_fc = m1 - m0;
    let t_stat = log2_fc / (se0 + se1).sqrt().max(1e-6);
    let df_den = se0.powi(2) / df0 + se1.powi(2) / df1;
    let df_ws = ((se0 + se1).powi(2) / df_den.max(f64::MIN_POSITIVE)).max(1.0);
    let means = (
        (fmath::powf(2.0_f64, m0) - 1.0).max(0.0),
        (fmath::powf(2.0_f64, m1) - 1.0).max(0.0),
    );
    (means, log2_fc, t_stat, student_t_two_sided_p(t_stat, df_ws))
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn student_t_tail_matches_published_quantiles() {
        assert!(((student_t_two_sided_p(2.0, 400.0) - 0.046_176) / 0.046_176).abs() < 0.01);
        assert!(((student_t_two_sided_p(6.0, 400.0) - 4.4224e-9) / 4.4224e-9).abs() < 0.01);
    }
}

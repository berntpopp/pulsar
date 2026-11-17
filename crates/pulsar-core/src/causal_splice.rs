//! Inline Causal Cis-Variant & Structural Variant (`SV`) Co-Segregation Engine
//! for Aberrant Splicing Outliers and Deep-Intronic Poison Exons.
// loc-allow: cis-regulatory causal splice-variant resolver and unit tests

use std::fmt::Write as _;

use rustc_hash::FxHashSet;
use serde::{Deserialize, Serialize};

use crate::fmath;
use crate::quant::{GeneEntry, GeneQuantIndex};
use crate::splicing::{Fraser2CohortOutlier, Fraser2JaccardRow, PackedJunctionKey, SpliceStrand};
use crate::stats::ln_choose;

pub const MIN_CRYPTIC_PSEUDOEXON_BP: u32 = 25;
pub const MAX_CRYPTIC_PSEUDOEXON_BP: u32 = 500;
pub const CIS_SPLICE_WINDOW_BP: u32 = 500;

/// Structural variant class parsed from VCF `INFO/SVTYPE` or symbolic `ALT` alleles.
#[derive(
    Debug, Copy, Clone, Default, PartialEq, Eq, Hash, PartialOrd, Ord, Serialize, Deserialize,
)]
pub enum SvType {
    #[default]
    None,
    Del,
    Dup,
    Inv,
    Ins,
}

/// Candidate rare cis-variant or structural variant genotyped across a cohort.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CisVariantCandidate {
    pub chrom_id: u8,
    pub pos_0b: u32,
    pub end_0b: u32,
    pub variant_id: String,
    pub ref_allele: Vec<u8>,
    pub alt_allele: Vec<u8>,
    pub sv_type: SvType,
    pub sv_len: i32,
    pub af: f64,
    /// Sorted sample indices in `[0..cohort_size)` carrying `>= 1` ALT allele (`1` = het, `2` = `hom_alt`).
    pub carriers: Vec<(usize, u8)>,
}

/// Mechanistic classification of a splicing outlier or cryptic poison exon.
#[derive(Debug, Copy, Clone, PartialEq, Eq, Hash, PartialOrd, Ord, Serialize, Deserialize)]
pub enum SpliceCausalMechanism {
    CisCanonicalSplice,
    CisDeepIntronicGainOfSplice,
    CisExonDeletingSv,
    CisExonicEse,
    CisIntronicRegulatory,
    TransAutoregulatoryPoisonExon,
}

impl SpliceCausalMechanism {
    #[inline]
    #[must_use]
    pub const fn as_str(self) -> &'static str {
        [
            "CIS_CANONICAL_SPLICE",
            "CIS_DEEP_INTRONIC_GAIN_OF_SPLICE",
            "CIS_EXON_DELETING_SV",
            "CIS_EXONIC_ESE",
            "CIS_INTRONIC_REGULATORY",
            "TRANS_AUTOREGULATORY_POISON_EXON",
        ][self as usize]
    }
}

/// Predicted translational reading-frame consequence of an inserted cryptic pseudoexon.
#[derive(Debug, Copy, Clone, PartialEq, Eq, Hash, PartialOrd, Ord, Serialize, Deserialize)]
pub enum ReadingFrameConsequence {
    FrameshiftNmd,
    InFramePtcNmd,
    InFrameInsertion,
}

/// Dual-flank cryptic intronic pseudoexon assembled from co-expressed flanking split junctions.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct CrypticPseudoexon {
    pub chrom_id: u8,
    pub strand: SpliceStrand,
    pub upstream_donor: u32,
    pub cryptic_acceptor: u32,
    pub cryptic_donor: u32,
    pub downstream_acceptor: u32,
    pub pseudoexon_len: u32,
    pub frame_class: ReadingFrameConsequence,
    /// `(sample_idx, up_reads, down_reads)` for samples co-expressing both flanking junctions.
    pub carrier_samples: Vec<(usize, u32, u32)>,
    pub total_cohort_reads: u32,
}

/// Ranked causal link between a cohort splicing outlier (or poison exon) and a cis/trans mechanism.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CausalSpliceLink {
    pub chrom_id: u8,
    pub donor_pos: u32,
    pub acceptor_pos: u32,
    pub strand: SpliceStrand,
    pub gene_id: String,
    pub gene_name: String,
    pub mechanism: SpliceCausalMechanism,
    pub variant_id: String,
    pub variant_pos_1b: u32,
    pub dist_to_splice_bp: i32,
    pub af: f64,
    pub delta_pwm_score: f64,
    pub cosegregation_p: f64,
    pub carrier_read_fraction: f64,
    pub watershed_log_odds: f64,
    pub outlier_samples: Vec<usize>,
}

use ReadingFrameConsequence::{FrameshiftNmd, InFrameInsertion, InFramePtcNmd};
use SpliceCausalMechanism::{
    CisCanonicalSplice, CisDeepIntronicGainOfSplice, CisExonDeletingSv, CisExonicEse,
    CisIntronicRegulatory, TransAutoregulatoryPoisonExon,
};
use SpliceStrand::{Forward, NonCanonical, Reverse, Unknown};
type JKey = PackedJunctionKey;
type FRow = Fraser2JaccardRow;
type Cand = CisVariantCandidate;
type GIdx = GeneQuantIndex;

const DONOR_PWM_FLAT: [f64; 36] = [
    0.34, 0.38, 0.15, 0.13, 0.62, 0.12, 0.14, 0.12, 0.09, 0.05, 0.80, 0.06, 0.003, 0.003, 0.991,
    0.003, 0.004, 0.010, 0.004, 0.982, 0.58, 0.03, 0.36, 0.03, 0.70, 0.08, 0.12, 0.10, 0.07, 0.05,
    0.82, 0.06, 0.17, 0.15, 0.20, 0.48,
];

#[inline]
const fn orient_base(b: u8, st: SpliceStrand) -> u8 {
    match (matches!(st, Reverse), b.to_ascii_uppercase()) {
        (true, b'A') => b'T',
        (true, b'C') => b'G',
        (true, b'G') => b'C',
        (true, b'T' | b'U') => b'A',
        (true, _) => b'N',
        (false, u) => u,
    }
}

#[inline]
fn motif_pos_log2(is_d: bool, m_idx: usize, ob: u8) -> f64 {
    let bi = match ob {
        b'A' => 0,
        b'C' => 1,
        b'G' => 2,
        b'T' | b'U' => 3,
        _ => return 0.0,
    };
    let p = if is_d {
        DONOR_PWM_FLAT[m_idx * 4 + bi]
    } else {
        match m_idx {
            0..=14 => [0.08, 0.40, 0.08, 0.44][bi],
            15 | 16 => 0.25,
            17 => [0.06, 0.65, 0.04, 0.25][bi],
            18 => [0.991, 0.003, 0.003, 0.003][bi],
            19 => [0.003, 0.003, 0.991, 0.003][bi],
            20 => [0.26, 0.14, 0.48, 0.12][bi],
            _ => [0.22, 0.23, 0.20, 0.35][bi],
        }
    };
    fmath::log2(p / 0.25)
}

fn pwm_delta(s: &[u8], (sp, st): (u32, SpliceStrand), (vp, a): (u32, &[u8]), d: bool) -> f64 {
    let (rs, fs, win): (u32, u32, u32) = if d { (2, 3, 9) } else { (19, 20, 23) };
    let mut delta = 0.0;
    for (idx, &a_raw) in a.iter().enumerate() {
        #[expect(clippy::cast_possible_truncation, reason = "allele length << 4Gbp")]
        let gp = vp.saturating_add(idx as u32);
        let m_opt = if st == Reverse {
            (sp + rs).checked_sub(gp).filter(|&m| m < win)
        } else {
            (gp + fs).checked_sub(sp).filter(|&m| m < win)
        };
        if let (Some(mi), Some(&r_raw)) = (m_opt, s.get(gp as usize)) {
            let (rb, ab) = (orient_base(r_raw, st), orient_base(a_raw, st));
            delta += motif_pos_log2(d, mi as usize, ab) - motif_pos_log2(d, mi as usize, rb);
        }
    }
    delta
}

/// Score the 9-mer 5' donor motif `[-3 exonic .. +6 intronic]` log2-odds change (`PWM(alt) - PWM(ref)`).
#[must_use]
pub fn score_donor_pwm_delta(s: &[u8], d: u32, st: SpliceStrand, v: u32, a: &[u8]) -> f64 {
    pwm_delta(s, (d, st), (v, a), true)
}

/// Score the 23-mer 3' acceptor motif `[-20 intronic .. +3 exonic]` log2-odds change (`PWM(alt) - PWM(ref)`).
#[must_use]
pub fn score_acceptor_pwm_delta(s: &[u8], ac: u32, st: SpliceStrand, v: u32, a: &[u8]) -> f64 {
    pwm_delta(s, (ac, st), (v, a), false)
}

/// Classify the translational reading-frame consequence of a pseudoexon sequence `[a_cry..d_cry)`.
#[must_use]
pub fn classify_pseudoexon_reading_frame(seq: &[u8], st: SpliceStrand) -> ReadingFrameConsequence {
    if !seq.len().is_multiple_of(3) {
        return FrameshiftNmd;
    }
    let mrna: Vec<u8> = if st == Reverse {
        seq.iter().rev().map(|&b| orient_base(b, st)).collect()
    } else {
        seq.iter().map(u8::to_ascii_uppercase).collect()
    };
    let codons = mrna.as_chunks::<3>().0;
    if codons.iter().any(|c| matches!(c, b"TAA" | b"TAG" | b"TGA")) {
        InFramePtcNmd
    } else {
        InFrameInsertion
    }
}

type FlankVec = Vec<(u8, SpliceStrand, u32, u32)>;

fn novel_flanks(rows: &[Vec<FRow>], gidx: &GIdx) -> (FlankVec, FlankVec) {
    let (mut ann_d, mut ann_a) = (FxHashSet::default(), FxHashSet::default());
    for g in &gidx.genes {
        ann_d.extend(g.annotated_donors.iter().map(|&d| (g.chrom_id, d)));
        ann_a.extend(g.annotated_acceptors.iter().map(|&a| (g.chrom_id, a)));
    }
    let (mut up, mut dn) = (Vec::new(), Vec::new());
    for r in rows.iter().flatten().filter(|r| r.split_count > 0) {
        let (cid, d, a, st) = (
            r.key.chrom_id(),
            r.key.donor_pos(),
            r.key.acceptor_pos(),
            r.key.strand(),
        );
        if ann_d.contains(&(cid, d)) && !ann_a.contains(&(cid, a)) {
            up.push((cid, st, d, a));
        }
        if !ann_d.contains(&(cid, d)) && ann_a.contains(&(cid, a)) {
            dn.push((cid, st, d, a));
        }
    }
    up.sort_unstable();
    up.dedup();
    dn.sort_unstable();
    dn.dedup();
    (up, dn)
}

/// Assemble dual-flank cryptic intronic pseudoexons (`25..=500 bp`) co-expressed across cohort samples.
#[must_use]
pub fn detect_dual_flank_pseudoexons(
    rows: &[Vec<FRow>],
    gidx: &GIdx,
    seqs: &[&[u8]],
    min_r: u32,
) -> Vec<CrypticPseudoexon> {
    let (novel_up, novel_dn) = novel_flanks(rows, gidx);
    let mut out = Vec::new();
    for &(cid, st, d_up, a_cry) in &novel_up {
        let min_d = a_cry.saturating_add(MIN_CRYPTIC_PSEUDOEXON_BP);
        let max_d = a_cry.saturating_add(MAX_CRYPTIC_PSEUDOEXON_BP);
        let lo = novel_dn.partition_point(|&(c, s, d, _)| (c, s, d) < (cid, st, min_d));
        for &(c2, s2, d_cry, a_dn) in &novel_dn[lo..] {
            if (c2, s2) != (cid, st) || d_cry > max_d {
                break;
            }
            if a_dn <= d_cry {
                continue;
            }
            let len = d_cry - a_cry;
            let ku = JKey::new(cid, d_up, a_cry, st).unwrap_or(PackedJunctionKey(0));
            let kd = JKey::new(cid, d_cry, a_dn, st).unwrap_or(PackedJunctionKey(0));
            let (carriers, tot) = pe_carriers(rows, ku, kd, min_r.max(1));
            if carriers.is_empty() {
                continue;
            }
            let rng = a_cry as usize..d_cry as usize;
            let s_opt = seqs.get(usize::from(cid)).and_then(|s| s.get(rng));
            let def = [FrameshiftNmd, InFrameInsertion][usize::from(len.is_multiple_of(3))];
            let fc = s_opt.map_or(def, |s| classify_pseudoexon_reading_frame(s, st));
            out.push(CrypticPseudoexon {
                chrom_id: cid,
                strand: st,
                upstream_donor: d_up,
                cryptic_acceptor: a_cry,
                cryptic_donor: d_cry,
                downstream_acceptor: a_dn,
                pseudoexon_len: len,
                frame_class: fc,
                carrier_samples: carriers,
                total_cohort_reads: tot,
            });
        }
    }
    out.sort_by_key(|p| (p.chrom_id, p.cryptic_acceptor, p.cryptic_donor));
    out
}

type PeCarriers = (Vec<(usize, u32, u32)>, u32);

fn sum_key_reads(s_rows: &[FRow], k: JKey) -> u32 {
    if !s_rows.is_sorted_by_key(|r| r.key) {
        return s_rows
            .iter()
            .filter(|r| r.key == k)
            .map(|r| r.split_count)
            .sum();
    }
    let i = s_rows.partition_point(|r| r.key < k);
    s_rows[i..]
        .iter()
        .take_while(|r| r.key == k)
        .map(|r| r.split_count)
        .sum()
}

fn pe_carriers(rows: &[Vec<FRow>], ku: JKey, kd: JKey, mr: u32) -> PeCarriers {
    let (mut carriers, mut tot) = (Vec::new(), 0u32);
    for (s_idx, s_rows) in rows.iter().enumerate() {
        let (ur, dr) = (sum_key_reads(s_rows, ku), sum_key_reads(s_rows, kd));
        tot = tot.saturating_add(ur + dr);
        if ur >= mr && dr >= mr {
            carriers.push((s_idx, ur, dr));
        }
    }
    (carriers, tot)
}

/// Exact upper-tail hypergeometric co-segregation p-value `P(X >= shared | N, |C_v|, |O_j|)`.
#[must_use]
pub fn exact_hypergeometric_cosegregation_p(n_coh: u32, n_car: u32, n_out: u32, sh: u32) -> f64 {
    let k_max = n_car.min(n_out);
    if n_coh == 0 || sh == 0 || n_car > n_coh || n_out > n_coh || sh > k_max {
        return 1.0;
    }
    let (k_min, ln_d) = (
        sh.max(n_out.saturating_sub(n_coh - n_car)),
        ln_choose(n_coh, n_out),
    );
    (k_min..=k_max)
        .map(|k| fmath::exp(ln_choose(n_car, k) + ln_choose(n_coh - n_car, n_out - k) - ln_d))
        .sum::<f64>()
        .clamp(0.0, 1.0)
}

type EventHdr = ((u8, u32, u32), SpliceStrand, u32, bool);
type EventTarget = (EventHdr, Vec<usize>, Vec<(usize, u32)>);

/// Prioritize causal cis-variants, exon-deleting SVs, and trans-autoregulatory poison exons across a cohort.
#[must_use]
pub fn prioritize_causal_splice_variants(
    outliers: &[Fraser2CohortOutlier],
    pes: &[CrypticPseudoexon],
    cands: &[Cand],
    gidx: &GIdx,
    n_coh: usize,
) -> Vec<CausalSpliceLink> {
    let mut links: Vec<_> = build_targets(outliers, pes)
        .iter()
        .filter_map(|t| eval_event(t, cands, gidx, n_coh))
        .collect();
    let coord = |x: &CausalSpliceLink| (x.chrom_id, x.donor_pos, x.acceptor_pos);
    links.sort_by(|a, b| {
        a.cosegregation_p
            .total_cmp(&b.cosegregation_p)
            .then_with(|| b.watershed_log_odds.total_cmp(&a.watershed_log_odds))
            .then_with(|| coord(a).cmp(&coord(b)))
    });
    links
}

fn build_targets(outliers: &[Fraser2CohortOutlier], pes: &[CrypticPseudoexon]) -> Vec<EventTarget> {
    let mut sorted = outliers.to_vec();
    sorted.sort_unstable_by_key(|o| (o.row.key, o.sample_idx));
    let mut targets = Vec::with_capacity(sorted.len().min(4096) + pes.len());
    for grp in sorted.chunk_by(|a, b| a.row.key == b.row.key) {
        let k = grp[0].row.key;
        let mut os: Vec<usize> = grp.iter().map(|o| o.sample_idx).collect();
        os.dedup();
        let sr: Vec<(usize, u32)> = grp
            .iter()
            .map(|o| (o.sample_idx, o.row.split_count))
            .collect();
        let tot: u32 = sr.iter().map(|&(_, r)| r).sum();
        let c = (k.chrom_id(), k.donor_pos(), k.acceptor_pos());
        targets.push(((c, k.strand(), tot.max(1), false), os, sr));
    }
    for pe in pes {
        let cs = &pe.carrier_samples;
        let os = cs.iter().map(|&(s, _, _)| s).collect();
        let sr = cs.iter().map(|&(s, u, d)| (s, u + d)).collect();
        let c = (pe.chrom_id, pe.cryptic_acceptor, pe.cryptic_donor);
        targets.push(((c, pe.strand, pe.total_cohort_reads.max(1), true), os, sr));
    }
    targets
}

fn eval_event(t: &EventTarget, cs: &[Cand], gi: &GIdx, n: usize) -> Option<CausalSpliceLink> {
    let (((cid, d_pos, a_pos), t_st, _, _), ref os, _) = *t;
    let gene = gi
        .lookup_pos(cid, d_pos)
        .or_else(|| gi.lookup_pos(cid, a_pos))
        .or_else(|| gi.lookup_pos(cid, d_pos.midpoint(a_pos)))
        .and_then(|idx| gi.genes.get(idx as usize));
    let g_st = gene.map_or(t_st, |g| g.strand);
    let strand = if t_st == Unknown { g_st } else { t_st };
    let (gid, gnm) = gene.map_or(("INTERGENIC", "INTERGENIC"), |g| (&g.gene_id, &g.gene_name));
    let w_lo = d_pos.min(a_pos).saturating_sub(CIS_SPLICE_WINDOW_BP);
    let w_hi = d_pos.max(a_pos).saturating_add(CIS_SPLICE_WINDOW_BP);
    let (mut mech, mut dist, mut pwm) = (TransAutoregulatoryPoisonExon, 0, 0.0);
    let (mut vid, mut vp, mut af) = (String::from("NONE_WILDTYPE_POISON_EXON"), 0, 0.0);
    let (mut p, mut rf, mut lo, mut hit) = (1.0, 0.0, 0.0, false);
    let c_start = cs.partition_point(|c| c.chrom_id < cid);
    for c in cs[c_start..]
        .iter()
        .take_while(|c| c.chrom_id == cid && c.pos_0b <= w_hi)
    {
        if c.end_0b >= w_lo
            && let Some((m, s)) = score_cand(t, c, gene, strand, n)
            && (!hit || s.2 > lo)
        {
            ((mech, dist, pwm), (p, rf, lo), hit) = (m, s, true);
            (vid, vp, af) = (c.variant_id.clone(), c.pos_0b + 1, c.af);
        }
    }
    if !hit && (!t.0.3 || os.len() < 2) {
        return None;
    }
    Some(CausalSpliceLink {
        chrom_id: cid,
        donor_pos: d_pos,
        acceptor_pos: a_pos,
        strand,
        gene_id: gid.into(),
        gene_name: gnm.into(),
        mechanism: mech,
        variant_id: vid,
        variant_pos_1b: vp,
        dist_to_splice_bp: dist,
        af,
        delta_pwm_score: pwm,
        cosegregation_p: p,
        carrier_read_fraction: rf,
        watershed_log_odds: lo,
        outlier_samples: os.clone(),
    })
}

type ScoredCand = ((SpliceCausalMechanism, i32, f64), (f64, f64, f64));

fn score_cand(
    t: &EventTarget,
    cand: &Cand,
    gene: Option<&GeneEntry>,
    st: SpliceStrand,
    n_coh: usize,
) -> Option<ScoredCand> {
    let is_c = |s: usize| cand.carriers.iter().any(|&(cs, z)| cs == s && z > 0);
    let in_os = |s: usize| t.1.binary_search(&s).is_ok();
    let sh = cand
        .carriers
        .iter()
        .filter(|&&(s, z)| z > 0 && in_os(s))
        .count();
    if sh == 0 {
        return None;
    }
    let nc = u32::try_from(n_coh.max(t.1.len())).unwrap_or(u32::MAX);
    let no = u32::try_from(t.1.len()).unwrap_or(u32::MAX);
    let ncar = u32::try_from(cand.carriers.len()).unwrap_or(u32::MAX);
    let p =
        exact_hypergeometric_cosegregation_p(nc, ncar, no, u32::try_from(sh).unwrap_or(u32::MAX));
    let cr: u32 = t.2.iter().filter(|&&(s, _)| is_c(s)).map(|&(_, r)| r).sum();
    let rf = (f64::from(cr) / f64::from(t.0.2.max(1))).clamp(0.0, 1.0);
    let (mech, dist, pwm) = classify_cand(t.0, cand, gene, st);
    let sv_b = f64::from(u8::from(mech == CisExonDeletingSv) * 4);
    let lo = (-fmath::ln(p.clamp(1e-300, 1.0)) + pwm.abs() * 0.5 + sv_b) * rf.max(0.1);
    Some(((mech, dist, pwm), (p, rf, lo)))
}

fn classify_cand(
    ((_, d_pos, a_pos), _, _, is_pe): EventHdr,
    cand: &Cand,
    gene: Option<&GeneEntry>,
    st: SpliceStrand,
) -> (SpliceCausalMechanism, i32, f64) {
    let (j_lo, j_hi) = (d_pos.min(a_pos), d_pos.max(a_pos));
    if matches!(cand.sv_type, SvType::Del | SvType::Dup | SvType::Inv)
        && cand.end_0b > j_lo
        && cand.pos_0b < j_hi
    {
        #[expect(clippy::cast_possible_wrap, reason = "genomic coordinates < 2^31")]
        let dist = (cand.pos_0b as i32) - (j_lo.midpoint(j_hi) as i32);
        return (CisExonDeletingSv, dist, -8.0);
    }
    let rev = st == Reverse;
    let (mut best_can, mut in_exon) = (None, false);
    if let Some(g) = gene.filter(|_| !is_pe) {
        in_exon = g
            .union_exons
            .iter()
            .any(|&(s, e)| (s..e).contains(&cand.pos_0b));
        let (ds, as_) = if rev {
            (&g.annotated_acceptors, &g.annotated_donors)
        } else {
            (&g.annotated_donors, &g.annotated_acceptors)
        };
        for (sites, is_d, rng) in [(ds, true, -3..=8), (as_, false, -20..=3)] {
            for &site in sites {
                let (off, pwm) = score_motif_cand((site, st), cand, is_d);
                if rng.contains(&off) && pwm < -0.5 && best_can.is_none_or(|(_, b)| pwm < b) {
                    best_can = Some((off, pwm));
                }
            }
        }
    }
    if let Some((off, pwm)) = best_can {
        return (CisCanonicalSplice, off, pwm);
    }
    let (l, r) = (d_pos, a_pos);
    let (j_dn, j_ac) = if is_pe == rev { (l, r) } else { (r, l) };
    let dh = score_motif_cand((j_dn, st), cand, true);
    let ah = score_motif_cand((j_ac, st), cand, false);
    for (hit, rng) in [(dh, -3..=8), (ah, -20..=3)] {
        if rng.contains(&hit.0) && hit.1.abs() > 0.5 {
            let m = [CisCanonicalSplice, CisDeepIntronicGainOfSplice][usize::from(hit.1 > 0.0)];
            return (m, hit.0, hit.1);
        }
    }
    let m = [CisIntronicRegulatory, CisExonicEse][usize::from(in_exon)];
    (m, dh.0.abs().min(ah.0.abs()), 0.0)
}

/// Drop the shared suffix, then the shared prefix (VCF padding base, multi-allelic shared `REF`).
fn trim_alleles<'a>(r: &'a [u8], a: &'a [u8]) -> (usize, &'a [u8], &'a [u8]) {
    let n = r.len().min(a.len());
    let sfx = (0..n)
        .take_while(|&i| r[r.len() - 1 - i] == a[a.len() - 1 - i])
        .count();
    let (r, a) = (&r[..r.len() - sfx], &a[..a.len() - sfx]);
    let pfx = (0..n - sfx).take_while(|&i| r[i] == a[i]).count();
    (pfx, &r[pfx..], &a[pfx..])
}

#[expect(clippy::cast_possible_truncation, reason = "allele length << 4Gbp")]
fn score_motif_cand((site, st): (u32, SpliceStrand), c: &Cand, d: bool) -> (i32, f64) {
    let (pfx, r, a) = trim_alleles(&c.ref_allele, &c.alt_allele);
    let p0 = c.pos_0b + pfx as u32;
    #[expect(clippy::cast_possible_wrap, reason = "coordinates < 2^31")]
    let off = |gp: u32| {
        let (s_i32, v_i32) = (site as i32, gp as i32);
        if st == Reverse {
            s_i32 - v_i32 - i32::from(v_i32 >= s_i32)
        } else {
            v_i32 - s_i32 + i32::from(v_i32 >= s_i32)
        }
    };
    let rng = if d { -3..=6 } else { -20..=3 };
    if r.len() != a.len() {
        // An insertion (empty REF) changes the motif only between two motif positions.
        if r.is_empty() && !rng.contains(&off(p0.saturating_sub(1))) {
            return (off(p0), 0.0);
        }
        let hit = (p0..p0 + r.len().max(1) as u32)
            .map(off)
            .find(|o| rng.contains(o));
        return hit.map_or((off(p0), 0.0), |o| (o, -8.0));
    }
    let (mut first, mut dl) = (None, 0.0);
    for (gp, (&rb, &ab)) in (p0..).zip(r.iter().zip(a)).filter(|(_, (x, y))| x != y) {
        let ofs = off(gp);
        if rng.contains(&ofs) {
            let m_idx =
                usize::try_from(ofs + if d { 3 } else { 20 } - i32::from(ofs > 0)).unwrap_or(0);
            dl += motif_pos_log2(d, m_idx, orient_base(ab, st))
                - motif_pos_log2(d, m_idx, orient_base(rb, st));
            first.get_or_insert(ofs);
        }
    }
    (first.unwrap_or_else(|| off(p0)), dl)
}

/// Format prioritized [`CausalSpliceLink`] records as a deterministic 16-column TSV table.
#[must_use]
pub fn format_causal_splice_tsv(links: &[CausalSpliceLink], chrom_names: &[String]) -> String {
    let mut s = String::with_capacity(256 + links.len() * 128);
    s.push_str("chrom\tdonor_pos\tacceptor_pos\tstrand\tgene_id\tgene_name\tmechanism\tvariant_id\tvariant_pos_1b\tdist_to_splice_bp\taf\tdelta_pwm_score\tcosegregation_p\tcarrier_read_fraction\twatershed_log_odds\toutlier_samples\n");
    for lk in links {
        let cn = chrom_names
            .get(usize::from(lk.chrom_id))
            .map_or("unknown", String::as_str);
        let sc = match lk.strand {
            Forward => '+',
            Reverse => '-',
            Unknown | NonCanonical => '.',
        };
        let sm: Vec<_> = lk.outlier_samples.iter().map(usize::to_string).collect();
        let (dn, ac, mc) = (lk.donor_pos, lk.acceptor_pos, lk.mechanism.as_str());
        let (gi, gn, vi) = (&lk.gene_id, &lk.gene_name, &lk.variant_id);
        let (vp, ds, sm) = (lk.variant_pos_1b, lk.dist_to_splice_bp, sm.join(","));
        let _ = write!(
            s,
            "{cn}\t{dn}\t{ac}\t{sc}\t{gi}\t{gn}\t{mc}\t{vi}\t{vp}\t{ds}\t"
        );
        let (af, pw, pv) = (lk.af, lk.delta_pwm_score, lk.cosegregation_p);
        let (rf, lo) = (lk.carrier_read_fraction, lk.watershed_log_odds);
        let _ = writeln!(s, "{af:.6}\t{pw:.4}\t{pv:.6e}\t{rf:.4}\t{lo:.4}\t{sm}");
    }
    s
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::quant::QuantTranscript;

    fn build_test_gene_index() -> GIdx {
        let mk = |n: &str, cid: u8, st: SpliceStrand, ex: &[(u32, u32)]| QuantTranscript {
            transcript_id: format!("T_{n}"),
            gene_id: format!("G_{n}"),
            gene_name: n.into(),
            chrom_id: cid,
            strand: st,
            exons: ex.to_vec(),
        };
        let e0 = [
            (89_220_000, 89_220_150),
            (89_222_510, 89_222_582),
            (89_225_000, 89_225_120),
        ];
        let (e1, e2) = (
            [(82_275_000, 82_275_200), (82_278_000, 82_278_150)],
            [(230_490_000, 230_490_200), (230_496_000, 230_496_200)],
        );
        let e3 = [(53_460_000, 53_460_150), (53_465_000, 53_465_200)];
        GIdx::build(
            4,
            &[
                mk("LIPA", 0, Reverse, &e0),
                mk("RPS23", 1, Reverse, &e1),
                mk("SP100", 2, Forward, &e2),
                mk("PCBP2", 3, Forward, &e3),
            ],
        )
    }

    fn jkey(cid: u8, d: u32, a: u32, st: SpliceStrand) -> JKey {
        JKey::new(cid, d, a, st).unwrap_or(PackedJunctionKey(0))
    }

    fn outl(sample_idx: usize, key: JKey, count: u32) -> Fraser2CohortOutlier {
        Fraser2CohortOutlier {
            sample_idx,
            row: FRow {
                key,
                split_count: count,
                h1_alt_count: count,
                h2_ref_count: 0,
                donor_split_sum: count,
                acceptor_split_sum: count,
                unsplit_donor: 0,
                unsplit_acceptor: 0,
                jaccard: 0.5,
            },
            total_denom: count * 2,
            cohort_mean_jaccard: 0.001,
            delta_jaccard: 0.499,
            z_score: 12.0,
            p_value: 1e-9,
            padj_fdr: 1e-6,
        }
    }

    fn cand((cid, p0, e0): (u8, u32, u32), id: &str, sv: SvType, car: &[(usize, u8)]) -> Cand {
        let (r, a): (&[u8], &[u8]) = match (cid, sv) {
            (_, SvType::Del) => (b"N", b"<DEL>"),
            (0, _) => (b"C", b"T"),
            _ => (b"G", b"C"),
        };
        Cand {
            chrom_id: cid,
            pos_0b: p0,
            end_0b: e0,
            variant_id: id.into(),
            ref_allele: r.to_vec(),
            alt_allele: a.to_vec(),
            sv_type: sv,
            sv_len: if sv == SvType::Del { -3_137 } else { 0 },
            af: 2.0 / 1188.0,
            carriers: car.to_vec(),
        }
    }

    #[test]
    fn recovers_lipa_and_sp100_exon_skipping_mechanisms() {
        let gidx = build_test_gene_index();
        let (kl, ks) = (
            jkey(0, 89_220_150, 89_225_000, Reverse),
            jkey(2, 230_490_200, 230_496_000, Forward),
        );
        let out = vec![outl(0, kl, 24), outl(1, kl, 19), outl(2, ks, 31)];
        let c1 = cand(
            (0, 89_222_510, 89_222_511),
            "rs116928232",
            SvType::None,
            &[(0, 1), (1, 1)],
        );
        let c2 = cand(
            (2, 230_491_500, 230_494_637),
            "HGSV_39185",
            SvType::Del,
            &[(2, 2)],
        );
        let links = prioritize_causal_splice_variants(&out, &[], &[c1, c2], &gidx, 594);
        assert_eq!(
            (
                links.len(),
                links[0].dist_to_splice_bp,
                links[0].mechanism,
                links[1].mechanism
            ),
            (2, -1, CisCanonicalSplice, CisExonDeletingSv)
        );
        assert!(
            (links[0].cosegregation_p - (1.0 / 176_121.0)).abs() < 1e-8
                && links[0].delta_pwm_score < -3.0
        );
        let mut gt_del = cand(
            (2, 230_490_199, 230_490_202),
            "gt_del",
            SvType::None,
            &[(2, 1)],
        );
        (gt_del.ref_allele, gt_del.alt_allele) = (b"AGT".to_vec(), b"A".to_vec());
        assert_eq!(
            score_motif_cand((230_490_200, Forward), &gt_del, true),
            (1, -8.0)
        );
    }

    #[test]
    fn motif_scoring_trims_padding_and_scores_every_changed_base() {
        let mk = |r: &[u8], a: &[u8], pos: u32| {
            let mut c = cand((0, pos, pos + 1), "v", SvType::None, &[]);
            (c.ref_allele, c.alt_allele) = (r.to_vec(), a.to_vec());
            score_motif_cand((1_000, Forward), &c, true)
        };
        let snv = mk(b"G", b"A", 1_000);
        assert_eq!(snv.0, 1);
        assert!(snv.1 < -5.0);
        // #334: padded MNV and a multi-allelic row sharing REF=GGT score like the +1 G>A SNV.
        assert_eq!(mk(b"GG", b"GA", 999), snv);
        assert_eq!(mk(b"GGT", b"GAT", 999), snv);
        // GT>CA MNV at +1/+2 sums both changed bases.
        let mnv = mk(b"GT", b"CA", 1_000);
        let t2a = mk(b"T", b"A", 1_001).1;
        assert_eq!(mnv.0, 1);
        assert!((mnv.1 - (mk(b"G", b"C", 1_000).1 + t2a)).abs() < 1e-12 && mnv.1 < snv.1);
        // Padded deletion of +1/+2, and a multi-allelic deletion row REF=AGTC ALT=AGC (deletes +2).
        assert_eq!(mk(b"AGT", b"A", 999), (1, -8.0));
        assert_eq!(mk(b"AGTC", b"AGC", 999), (2, -8.0));
        // Insertion between -1/+1 is inside the motif; after +6 or before -3 it is not.
        assert_eq!(mk(b"A", b"AT", 999), (1, -8.0));
        assert_eq!(mk(b"A", b"AT", 1_005), (7, 0.0));
        assert_eq!(mk(b"A", b"AT", 996), (-3, 0.0));
        // A deletion that starts upstream of the motif and spans into it.
        assert_eq!(mk(b"ACCCCCC", b"A", 992), (-3, -8.0));
    }

    #[test]
    fn recovers_rps23_pseudoexon_and_wildtype_poison_exon() {
        let gidx = build_test_gene_index();
        let mut rows = vec![Vec::new(); 4];
        let (ru, rd) = (
            jkey(1, 82_275_200, 82_277_075, Reverse),
            jkey(1, 82_277_171, 82_278_000, Reverse),
        );
        let (pu, pd) = (
            jkey(3, 53_460_150, 53_462_000, Forward),
            jkey(3, 53_462_102, 53_465_000, Forward),
        );
        for s in [0, 1] {
            rows[s].extend([outl(s, ru, 15).row, outl(s, rd, 15).row]);
        }
        for s in [1, 3] {
            rows[s].extend([outl(s, pu, 12).row, outl(s, pd, 12).row]);
        }
        let mut rps23_seq = vec![b'C'; 96];
        rps23_seq[90..93].copy_from_slice(b"TTA");
        assert_eq!(
            classify_pseudoexon_reading_frame(&rps23_seq, Reverse),
            InFramePtcNmd
        );
        let pes = detect_dual_flank_pseudoexons(&rows, &gidx, &[], 3);
        let cr = cand(
            (1, 82_277_070, 82_277_071),
            "chr5:82277071:G:C",
            SvType::None,
            &[(0, 1), (1, 1)],
        );
        let pl = prioritize_causal_splice_variants(&[], &pes, &[cr], &gidx, 594);
        assert_eq!(
            (pl.len(), pl[0].mechanism, pl[1].mechanism),
            (
                2,
                CisDeepIntronicGainOfSplice,
                TransAutoregulatoryPoisonExon
            )
        );
        let tsv = format_causal_splice_tsv(
            &pl,
            &["chr10".into(), "chr5".into(), "chr2".into(), "chr12".into()],
        );
        assert!(
            tsv.contains("RPS23\tCIS_DEEP_INTRONIC_GAIN_OF_SPLICE")
                && tsv.contains("PCBP2\tTRANS_AUTOREGULATORY_POISON_EXON")
        );
    }
}

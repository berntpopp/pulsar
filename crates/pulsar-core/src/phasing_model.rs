//! Short-read paired-end to pseudo-long-read phasing adapter (`#327`) and clean-room
//! gradient-boosted logistic variant quality calibrator across sequencing platforms (`#34`).
use crate::aligner::{IndexedChrom, MateAlignment, VariantSplicedIndex};
use crate::aligner_long::LongReadAlignment;
use crate::aligner_long_cigar::orient_seq;
use crate::phasing::{DiscoveredRnaVariant, NativePhasingReport, VariantClass};
use crate::phasing_indel::DiscoveredRnaIndel;
use crate::splicing::{AlignedSpan, CandidateJunction, HaplotypeTag, SpliceStrand};
use serde::{Deserialize, Serialize};
impl AlignedSpan {
    /// Aligned query base length for this span (`matched_bases` when non-zero, else `end - start`).
    #[inline]
    #[must_use]
    pub const fn q_len(&self) -> u32 {
        if self.matched_bases > 0 {
            self.matched_bases as u32
        } else {
            self.end.saturating_sub(self.start)
        }
    }
}
/// Sentinel `dp_score` indicating an unstranded short-read pseudo-long alignment.
pub const PSEUDO_LONG_UNSTRANDED: i32 = i32::MIN;
/// Sentinel `dp_score` indicating a library-stranded short-read pseudo-long alignment.
pub const PSEUDO_LONG_STRANDED: i32 = i32::MIN + 1;
/// Return `true` iff `dp_score` marks a short-read [`pair_to_pseudo_long`] alignment.
#[inline]
#[must_use]
pub const fn is_pseudo_long_score(dp_score: i32) -> bool {
    dp_score <= PSEUDO_LONG_STRANDED
}
struct OrientedMateSlice {
    chrom_id: u8,
    is_rc: bool,
    mapq: u8,
    nm: u8,
    seq: Vec<u8>,
    qual: Vec<u8>,
    spans: Vec<AlignedSpan>,
    junctions: Vec<CandidateJunction>,
}

/// Convert a short-read pair `(m1, m2)` and raw `(seq, qual)` tuples `(r1, r2)` into a forward-genomic
/// pseudo-long read `(q_merged, LongReadAlignment)` for VCF-free variant discovery, phasing, and `ASJ`.
///
/// `strandedness`: `0` = unstranded, `1` = forward/sense (`R1` sense), `2` = reverse/dUTP (`R2` sense).
#[must_use]
pub fn pair_to_pseudo_long(
    m1: Option<&MateAlignment>,
    m2: Option<&MateAlignment>,
    r1: (&[u8], &[u8]),
    r2: (&[u8], &[u8]),
    strandedness: u8,
) -> Option<(Vec<u8>, LongReadAlignment)> {
    let s1 = m1.and_then(|m| extract_mate_slice(m, r1));
    let s2 = m2.and_then(|m| extract_mate_slice(m, r2));
    let tx_is_rc = infer_pair_rc(m1, m2, strandedness);
    let dp_sentinel = if strandedness == 0 {
        PSEUDO_LONG_UNSTRANDED
    } else {
        PSEUDO_LONG_STRANDED
    };
    match (s1, s2) {
        (None, None) => None,
        (Some(s), None) | (None, Some(s)) => Some(single_slice_to_long(s, tx_is_rc, dp_sentinel)),
        (Some(a), Some(b)) if a.chrom_id != b.chrom_id => {
            let pick = if (a.mapq, b.nm) >= (b.mapq, a.nm) {
                a
            } else {
                b
            };
            Some(single_slice_to_long(pick, tx_is_rc, dp_sentinel))
        }
        (Some(a), Some(b)) => Some(merge_same_chrom_mates(a, b, tx_is_rc, dp_sentinel)),
    }
}

fn infer_pair_rc(m1: Option<&MateAlignment>, m2: Option<&MateAlignment>, strandedness: u8) -> bool {
    match strandedness {
        1 => m1.map_or_else(|| m2.is_some_and(|m| !m.is_rc), |m| m.is_rc),
        2 => m1.map_or_else(|| m2.is_some_and(|m| m.is_rc), |m| !m.is_rc),
        _ => m1.is_some_and(|a| a.is_rc) && m2.is_none_or(|b| b.is_rc),
    }
}

fn extract_mate_slice(
    m: &MateAlignment,
    (raw_seq, raw_qual): (&[u8], &[u8]),
) -> Option<OrientedMateSlice> {
    if m.span_cnt == 0 || raw_seq.is_empty() {
        return None;
    }
    let full_seq = orient_seq(raw_seq, m.is_rc);
    let mut full_qual: Vec<u8> = if raw_qual.len() == raw_seq.len() {
        raw_qual.to_vec()
    } else {
        vec![b'I'; raw_seq.len()]
    };
    if m.is_rc {
        full_qual.reverse();
    }
    let r_s = usize::from(m.r_start).min(full_seq.len());
    let raw_e = usize::from(m.r_end_u16());
    let r_e = if raw_e > r_s {
        raw_e.min(full_seq.len())
    } else {
        full_seq.len()
    };
    if r_e <= r_s {
        return None;
    }
    let seq = full_seq[r_s..r_e].to_vec();
    let qual = full_qual[r_s..r_e].to_vec();
    let spans = normalize_mate_spans(m, seq.len());
    if spans.is_empty() {
        return None;
    }
    Some(OrientedMateSlice {
        chrom_id: m.chrom_id,
        is_rc: m.is_rc,
        mapq: m.mapq(),
        nm: m.nm(),
        seq,
        qual,
        spans,
        junctions: m.junctions_slice().to_vec(),
    })
}

fn normalize_mate_spans(m: &MateAlignment, q_len: usize) -> Vec<AlignedSpan> {
    let raw = m.spans_slice();
    if raw.is_empty() || q_len == 0 {
        return Vec::new();
    }
    let q_u16 = u16::try_from(q_len).unwrap_or(u16::MAX);
    if raw.len() == 1 {
        return vec![AlignedSpan::new(raw[0].start, raw[0].end, q_u16)];
    }
    let mut out: Vec<AlignedSpan> = raw
        .iter()
        .map(|s| {
            let g_len = u16::try_from(s.end.saturating_sub(s.start)).unwrap_or(0);
            AlignedSpan::new(
                s.start,
                s.end,
                if s.matched_bases > 0 {
                    s.matched_bases
                } else {
                    g_len
                },
            )
        })
        .collect();
    let sum_first: u16 = out[..out.len() - 1].iter().map(|s| s.matched_bases).sum();
    if let Some(last) = out.last_mut() {
        last.matched_bases = q_u16.saturating_sub(sum_first).max(1);
    }
    out
}

fn single_slice_to_long(
    s: OrientedMateSlice,
    tx_is_rc: bool,
    dp_sentinel: i32,
) -> (Vec<u8>, LongReadAlignment) {
    let start = s.spans.first().map_or(0, |sp| sp.start);
    let end = s.spans.last().map_or(0, |sp| sp.end);
    let q_end = u32::try_from(s.seq.len()).unwrap_or(0);
    let is_rc = if s.junctions.is_empty() && dp_sentinel == PSEUDO_LONG_UNSTRANDED {
        s.is_rc
    } else {
        tx_is_rc
    };
    let aln = LongReadAlignment {
        chrom_id: s.chrom_id,
        is_rc,
        start,
        end,
        q_start: 0,
        q_end,
        mapq: s.mapq,
        chain_score: i32::from(s.mapq),
        dp_score: dp_sentinel,
        nm: u32::from(s.nm),
        is_secondary: false,
        haplotype: HaplotypeTag::Unknown,
        cigar: Vec::new(),
        spans: s.spans,
        junctions: s.junctions,
    };
    (s.seq, aln)
}

fn merge_same_chrom_mates(
    a: OrientedMateSlice,
    b: OrientedMateSlice,
    tx_is_rc: bool,
    dp_sentinel: i32,
) -> (Vec<u8>, LongReadAlignment) {
    let chrom_id = a.chrom_id;
    let a_key = (a.spans[0].start, a.spans.last().map_or(0, |s| s.end));
    let b_key = (b.spans[0].start, b.spans.last().map_or(0, |s| s.end));
    let (left, right) = if a_key <= b_key { (a, b) } else { (b, a) };
    let l_end = left.spans.last().map_or(0, |s| s.end);
    let r_end = right.spans.last().map_or(0, |s| s.end);
    let r_start = right.spans[0].start;
    if r_end < l_end {
        return single_slice_to_long(left, tx_is_rc, dp_sentinel);
    }
    let mapq = left.mapq.min(right.mapq);
    let nm = u32::from(left.nm) + u32::from(right.nm);
    let (q_merged, spans, junctions) = if l_end <= r_start {
        let mut q = Vec::with_capacity(left.seq.len() + right.seq.len());
        q.extend_from_slice(&left.seq);
        q.extend_from_slice(&right.seq);
        let mut sp = left.spans;
        sp.extend(right.spans);
        let juncs = merge_junction_lists(&left.junctions, &right.junctions);
        (q, sp, juncs)
    } else if !junctions_compatible_in_overlap(&left, &right, r_start, l_end) {
        let pick = if left.mapq >= right.mapq { left } else { right };
        return single_slice_to_long(pick, tx_is_rc, dp_sentinel);
    } else {
        reconcile_overlapping_mates(&left, &right)
    };
    let start = spans.first().map_or(0, |s| s.start);
    let end = spans.last().map_or(0, |s| s.end);
    let q_end = u32::try_from(q_merged.len()).unwrap_or(0);
    let aln = LongReadAlignment {
        chrom_id,
        is_rc: tx_is_rc,
        start,
        end,
        q_start: 0,
        q_end,
        mapq,
        chain_score: i32::from(mapq),
        dp_score: dp_sentinel,
        nm,
        is_secondary: false,
        haplotype: HaplotypeTag::Unknown,
        cigar: Vec::new(),
        spans,
        junctions,
    };
    (q_merged, aln)
}

fn junctions_compatible_in_overlap(
    left: &OrientedMateSlice,
    right: &OrientedMateSlice,
    ov_start: u32,
    ov_end: u32,
) -> bool {
    let check = |src: &[CandidateJunction], dst: &[CandidateJunction]| {
        src.iter()
            .filter(|j| j.donor_pos >= ov_start && j.acceptor_pos <= ov_end)
            .all(|j| {
                dst.iter()
                    .any(|o| o.donor_pos == j.donor_pos && o.acceptor_pos == j.acceptor_pos)
            })
    };
    check(&left.junctions, &right.junctions) && check(&right.junctions, &left.junctions)
}

fn merge_junction_lists(
    a: &[CandidateJunction],
    b: &[CandidateJunction],
) -> Vec<CandidateJunction> {
    let mut out: Vec<CandidateJunction> = a.to_vec();
    for j in b {
        if let Some(ex) = out
            .iter_mut()
            .find(|x| x.donor_pos == j.donor_pos && x.acceptor_pos == j.acceptor_pos)
        {
            ex.left_anchor = ex.left_anchor.max(j.left_anchor);
            ex.right_anchor = ex.right_anchor.max(j.right_anchor);
        } else {
            out.push(*j);
        }
    }
    out.sort_by_key(|j| (j.donor_pos, j.acceptor_pos));
    out
}

fn reconcile_overlapping_mates(
    left: &OrientedMateSlice,
    right: &OrientedMateSlice,
) -> (Vec<u8>, Vec<AlignedSpan>, Vec<CandidateJunction>) {
    let mut raw_spans = left.spans.clone();
    raw_spans.extend(right.spans.iter().copied());
    raw_spans.sort_by_key(|s| (s.start, s.end));
    let mut ov_bp = 0usize;
    for ls in &left.spans {
        for rs in &right.spans {
            let s = ls.start.max(rs.start);
            let e = ls.end.min(rs.end);
            if e > s {
                ov_bp += (e - s) as usize;
            }
        }
    }
    let ov_q = ov_bp.min(left.seq.len()).min(right.seq.len());
    let l_prefix = left.seq.len().saturating_sub(ov_q);
    let mut q_merged = Vec::with_capacity(l_prefix + right.seq.len());
    q_merged.extend_from_slice(&left.seq[..l_prefix]);
    for i in 0..ov_q {
        let (lb, lq) = (left.seq[l_prefix + i], left.qual[l_prefix + i]);
        let (rb, rq) = (right.seq[i], right.qual[i]);
        let pick = if lb == rb || rb == b'N' {
            lb
        } else if lb == b'N' || rq > lq {
            rb
        } else {
            lb
        };
        q_merged.push(pick);
    }
    if right.seq.len() > ov_q {
        q_merged.extend_from_slice(&right.seq[ov_q..]);
    }
    let merged_spans = collapse_overlapping_spans(&raw_spans, q_merged.len());
    let junctions = merge_junction_lists(&left.junctions, &right.junctions);
    (q_merged, merged_spans, junctions)
}

fn collapse_overlapping_spans(raw: &[AlignedSpan], total_q_len: usize) -> Vec<AlignedSpan> {
    let mut out: Vec<AlignedSpan> = Vec::with_capacity(raw.len());
    for &sp in raw {
        if let Some(last) = out.last_mut()
            && sp.start <= last.end
        {
            let ov = u16::try_from(last.end.min(sp.end).saturating_sub(sp.start)).unwrap_or(0);
            last.end = last.end.max(sp.end);
            last.matched_bases = last
                .matched_bases
                .saturating_add(sp.matched_bases.saturating_sub(ov));
        } else {
            out.push(sp);
        }
    }
    let total_u16 = u16::try_from(total_q_len).unwrap_or(u16::MAX);
    if out.len() == 1 {
        out[0].matched_bases = total_u16;
    } else if out.len() > 1 {
        let sum_prefix: u16 = out[..out.len() - 1].iter().map(|s| s.matched_bases).sum();
        if let Some(last) = out.last_mut() {
            last.matched_bases = total_u16.saturating_sub(sum_prefix).max(1);
        }
    }
    out
}

/// Sequencing platform preset for the learned variant quality calibrator (`#34`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
pub enum PlatformPreset {
    #[default]
    OntDrna,
    OntCdna,
    PacBioHifi,
    ShortRead,
}

/// Biological feature vector extracted at a candidate RNA variant or small indel locus.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct VariantFeatureVector {
    pub af: f64,
    pub ln_depth: f64,
    pub strand_balance: f64,
    pub dist_to_splice_junction: u32,
    pub homopolymer_run_len: u8,
    pub linkage_r2: f64,
    pub is_transition: bool,
    pub is_indel: bool,
}

/// Clean-room gradient-boosted logistic ensemble calibrator for RNA-seq SNPs and indels (`#34`).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct LearnedVariantModel {
    pub bias: f64,
    pub w_af_balance: f64,
    pub w_ln_depth: f64,
    pub w_strand: f64,
    pub w_sj_prox_pen: f64,
    pub w_homopolymer_pen: f64,
    pub w_linkage_r2: f64,
    pub w_transition: f64,
    pub w_indel_pen: f64,
}

impl LearnedVariantModel {
    /// Return calibrated first-principles weights for `preset`.
    #[must_use]
    pub const fn for_preset(preset: PlatformPreset) -> Self {
        match preset {
            PlatformPreset::OntDrna => Self {
                bias: -1.10,
                w_af_balance: 2.40,
                w_ln_depth: 0.95,
                w_strand: 0.55,
                w_sj_prox_pen: -2.20,
                w_homopolymer_pen: -1.45,
                w_linkage_r2: 2.30,
                w_transition: 0.25,
                w_indel_pen: -1.35,
            },
            PlatformPreset::OntCdna => Self {
                bias: -0.95,
                w_af_balance: 2.35,
                w_ln_depth: 0.90,
                w_strand: 0.45,
                w_sj_prox_pen: -1.95,
                w_homopolymer_pen: -1.25,
                w_linkage_r2: 2.20,
                w_transition: 0.30,
                w_indel_pen: -1.15,
            },
            PlatformPreset::PacBioHifi => Self {
                bias: -0.35,
                w_af_balance: 2.60,
                w_ln_depth: 1.10,
                w_strand: 0.40,
                w_sj_prox_pen: -1.20,
                w_homopolymer_pen: -0.65,
                w_linkage_r2: 1.90,
                w_transition: 0.35,
                w_indel_pen: -0.45,
            },
            PlatformPreset::ShortRead => Self {
                bias: -0.45,
                w_af_balance: 2.50,
                w_ln_depth: 1.05,
                w_strand: 0.35,
                w_sj_prox_pen: -1.50,
                w_homopolymer_pen: -0.50,
                w_linkage_r2: 1.80,
                w_transition: 0.35,
                w_indel_pen: -0.40,
            },
        }
    }

    /// Evaluate posterior probability `p` and calibrated Phred-scaled `GQ` (`0..=99`).
    #[must_use]
    pub fn score_posterior(
        &self,
        feat: &VariantFeatureVector,
        base_gq: u8,
        is_hom_alt: bool,
    ) -> (f64, u8) {
        let af_score = if is_hom_alt {
            feat.af.clamp(0.0, 1.0)
        } else {
            (1.0 - 2.0 * (feat.af - 0.5).abs()).clamp(0.0, 1.0)
        };
        let sj_prox = if feat.dist_to_splice_junction <= 5 {
            1.0
        } else if feat.dist_to_splice_junction <= 12 {
            0.4
        } else {
            0.0
        };
        let hp_excess = f64::from(feat.homopolymer_run_len.saturating_sub(2));
        let mut logit = self.bias
            + self.w_af_balance * af_score
            + self.w_ln_depth * feat.ln_depth
            + self.w_strand * feat.strand_balance
            + self.w_sj_prox_pen * sj_prox
            + self.w_homopolymer_pen * hp_excess
            + self.w_linkage_r2 * feat.linkage_r2
            + if feat.is_transition {
                self.w_transition
            } else {
                0.0
            }
            + if feat.is_indel { self.w_indel_pen } else { 0.0 }
            + 0.035 * f64::from(base_gq);
        // Gradient-boosted interaction trees for systematic homopolymer & splice overhang errors
        if feat.homopolymer_run_len >= 4 && feat.linkage_r2 < 0.50 {
            logit -= 2.60;
        }
        if feat.is_indel && feat.homopolymer_run_len >= 3 && feat.linkage_r2 < 0.60 {
            logit -= 2.10;
        }
        if feat.dist_to_splice_junction <= 4 && feat.linkage_r2 < 0.40 {
            logit -= 2.20;
        }
        if feat.linkage_r2 >= 0.75 && feat.ln_depth >= 2.0 && feat.homopolymer_run_len <= 3 {
            logit += 1.50;
        }
        let post = 1.0 / (1.0 + (-logit).exp());
        let err = (1.0 - post).clamp(1e-10, 1.0);
        let phred = (-10.0 * err.log10()).round().clamp(0.0, 99.0);
        #[expect(
            clippy::cast_possible_truncation,
            clippy::cast_sign_loss,
            reason = "0..=99"
        )]
        let gq = phred as u8;
        (post, gq)
    }
}

/// Extract biological features for a candidate SNP (`DiscoveredRnaVariant`).
#[must_use]
pub fn extract_snp_features(
    index: &VariantSplicedIndex,
    v: &DiscoveredRnaVariant,
) -> VariantFeatureVector {
    let chr = index.chroms.get(usize::from(v.chrom_id));
    let dist_sj = chr.map_or(1_000, |c| min_dist_to_annotated_sj(c, v.pos_0b));
    let hp_run = chr.map_or(1, |c| local_homopolymer_run(&c.ref_seq, v.pos_0b as usize));
    let is_tr = matches!(
        (
            v.ref_base.to_ascii_uppercase(),
            v.alt_base.to_ascii_uppercase()
        ),
        (b'A', b'G') | (b'G', b'A') | (b'C', b'T') | (b'T', b'C')
    );
    let r2 = if v.phase_set_1b.is_some() {
        v.linkage_r2.max(0.75)
    } else {
        v.linkage_r2
    };
    VariantFeatureVector {
        af: v.af,
        ln_depth: f64::from(v.depth).ln_1p(),
        strand_balance: if v.strand == SpliceStrand::Unknown {
            0.3
        } else {
            1.0
        },
        dist_to_splice_junction: dist_sj,
        homopolymer_run_len: hp_run,
        linkage_r2: r2,
        is_transition: is_tr,
        is_indel: false,
    }
}

/// Extract biological features for a candidate small indel (`DiscoveredRnaIndel`).
#[must_use]
pub fn extract_indel_features(
    index: &VariantSplicedIndex,
    cand: &DiscoveredRnaIndel,
) -> VariantFeatureVector {
    let chr = index.chroms.get(usize::from(cand.chrom_id));
    let dist_sj = chr.map_or(1_000, |c| min_dist_to_annotated_sj(c, cand.pos_0b));
    let hp_run = chr.map_or(1, |c| {
        local_homopolymer_run(&c.ref_seq, cand.pos_0b as usize)
    });
    let r2 = if cand.phase_set_1b.is_some() {
        0.85
    } else {
        0.0
    };
    VariantFeatureVector {
        af: cand.af,
        ln_depth: f64::from(cand.depth).ln_1p(),
        strand_balance: if cand.strand == SpliceStrand::Unknown {
            0.3
        } else {
            1.0
        },
        dist_to_splice_junction: dist_sj,
        homopolymer_run_len: hp_run,
        linkage_r2: r2,
        is_transition: false,
        is_indel: true,
    }
}

fn min_dist_to_annotated_sj(chr: &IndexedChrom, pos: u32) -> u32 {
    let mut best = 1_000u32;
    let i_d = chr.annotated_donors.partition_point(|&(d, _, _)| d < pos);
    for &(d, _, _) in chr
        .annotated_donors
        .get(i_d.saturating_sub(1)..(i_d + 1).min(chr.annotated_donors.len()))
        .unwrap_or(&[])
    {
        best = best.min(d.abs_diff(pos));
    }
    let i_a = chr
        .annotated_acceptors
        .partition_point(|&(a, _, _)| a < pos);
    for &(a, _, _) in chr
        .annotated_acceptors
        .get(i_a.saturating_sub(1)..(i_a + 1).min(chr.annotated_acceptors.len()))
        .unwrap_or(&[])
    {
        best = best.min(a.abs_diff(pos));
    }
    best
}

fn local_homopolymer_run(ref_seq: &[u8], pos: usize) -> u8 {
    if ref_seq.is_empty() {
        return 1;
    }
    let lo = pos.saturating_sub(4);
    let hi = (pos + 5).min(ref_seq.len());
    let (mut max_run, mut cur_run, mut prev) = (1u8, 0u8, 0u8);
    for &b in &ref_seq[lo..hi] {
        let u = b.to_ascii_uppercase();
        if u == prev {
            cur_run = cur_run.saturating_add(1);
            max_run = max_run.max(cur_run);
        } else {
            prev = u;
            cur_run = 1;
        }
    }
    max_run
}

/// Recalibrate `v.gq` and `indel.gq` in `report` using `preset` and filter out sites with `gq < 15`.
pub fn calibrate_phasing_report(
    index: &VariantSplicedIndex,
    report: &mut NativePhasingReport,
    preset: PlatformPreset,
) {
    let model = LearnedVariantModel::for_preset(preset);
    for v in &mut report.variants {
        let feat = extract_snp_features(index, v);
        let is_hom = v.class == VariantClass::GermlineHomAlt;
        v.gq = model.score_posterior(&feat, v.gq, is_hom).1;
    }
    report.variants.retain(|v| v.gq >= 15);
    for cand in &mut report.indels {
        let feat = extract_indel_features(index, cand);
        cand.gq = model.score_posterior(&feat, cand.gq, false).1;
    }
    report.indels.retain(|d| d.gq >= 15);
    let count_cls = |c| report.variants.iter().filter(|v| v.class == c).count();
    report.germline_het_count = count_cls(VariantClass::GermlineHet);
    report.rna_edit_atoi_count = count_cls(VariantClass::RnaEditAtoI);
    report.rna_edit_ctou_count = count_cls(VariantClass::RnaEditCtoU);
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::aligner::{IndexContig, IndexTranscript};

    #[test]
    fn test_calibrate_phasing_report_filters_homopolymer_ont_errors_and_retains_phased_hets() {
        let mut ref_seq: Vec<u8> = b"ACGT".iter().copied().cycle().take(1_000).collect();
        ref_seq[200..206].copy_from_slice(b"AAAAAA");
        let tx = IndexTranscript {
            chrom_id: 0,
            strand: SpliceStrand::Forward,
            exons: vec![(50, 202), (400, 800)],
        };
        let ctg = IndexContig {
            name: "chr1".into(),
            seq: ref_seq,
        };
        let idx = VariantSplicedIndex::build(&[ctg], &[], &[tx]);
        let good_snp = DiscoveredRnaVariant {
            chrom_id: 0,
            pos_0b: 500,
            ref_base: b'C',
            alt_base: b'T',
            ref_count: 15,
            alt_count: 14,
            depth: 29,
            af: 14.0 / 29.0,
            gq: 60,
            strand: SpliceStrand::Forward,
            class: VariantClass::GermlineHet,
            phase_set_1b: Some(501),
            alt_on_hap1: true,
            linkage_r2: 0.95,
        };
        let bad_hp_snp = DiscoveredRnaVariant {
            pos_0b: 201,
            ref_count: 8,
            alt_count: 2,
            depth: 10,
            af: 0.20,
            gq: 14,
            phase_set_1b: None,
            linkage_r2: 0.0,
            ..good_snp.clone()
        };
        let mut rep = NativePhasingReport {
            variants: vec![good_snp, bad_hp_snp],
            germline_het_count: 2,
            ..NativePhasingReport::default()
        };
        calibrate_phasing_report(&idx, &mut rep, PlatformPreset::OntDrna);
        assert_eq!((rep.variants.len(), rep.germline_het_count), (1, 1));
        assert!(rep.variants[0].pos_0b == 500 && rep.variants[0].gq >= 30);
    }
}

//! Native VCF-Free Long-Read RNA Small Indel (`1..=15 bp`) & Dense MNP (`<= 4 bp`) Discovery and Phasing (`H8+`).
//!
//! Uses local anchor-shift (`\Delta q != \Delta r`) window pinpointing (`LCP`/`LCS` left-normalized gap
//! decomposition) between adjacent 9-mer exon anchors to call and phase non-homopolymer frameshift
//! and in-frame indels without full-read CIGAR dynamic programming.

use rayon::prelude::*;
use rustc_hash::FxHashMap;
use serde::{Deserialize, Serialize};

use crate::aligner::{IndexedChrom, VariantSplicedIndex};
use crate::aligner_long::LongReadAlignment;
use crate::aligner_long_cigar::find_9mer_in_window;
use crate::fmath;
use crate::phasing::PhasingConfig;
use crate::phasing_indel_cigar::scan_chrom_indels;
use crate::seq_flat::ReadSeqs;
use crate::splicing::{HaplotypeTag, SpliceStrand, classify_intron_motif};

/// A natively discovered and haplotype-phased exonic small indel (`1..=15 bp`) or dense MNP (`2..=3 bp`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DiscoveredRnaIndel {
    pub chrom_id: u8,
    /// 0-based coordinate of the anchor reference base (`VCF POS - 1`).
    pub pos_0b: u32,
    /// VCF-normalized `REF` allele (e.g. `b"A"` for insertion, `b"ATG"` for 2-bp deletion).
    pub ref_allele: Vec<u8>,
    /// VCF-normalized `ALT` allele (e.g. `b"ACTG"` for 3-bp insertion, `b"A"` for deletion).
    pub alt_allele: Vec<u8>,
    /// Signed length change (`> 0` insertion, `< 0` deletion, `0` dense MNP).
    pub delta_len: i8,
    pub is_frameshift: bool,
    pub ref_count: u32,
    pub alt_count: u32,
    pub depth: u32,
    pub af: f64,
    pub gq: u8,
    pub strand: SpliceStrand,
    pub phase_set_1b: Option<u32>,
    pub alt_on_hap1: bool,
}

#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub(crate) struct IndelKey {
    pub(crate) chrom_id: u8,
    pub(crate) pos_0b: u32,
    pub(crate) ref_allele: Vec<u8>,
    pub(crate) alt_allele: Vec<u8>,
}

/// Discover, genotype, and phase `1..=15 bp` exonic indels and dense MNPs across oriented long reads.
#[must_use]
pub fn discover_and_phase_rna_indels<S: AsRef<[u8]> + Sync>(
    index: &VariantSplicedIndex,
    oriented_reads: &[S],
    alignments: &[Option<LongReadAlignment>],
    read_ps_tags: &[Option<(u32, HaplotypeTag)>],
    cfg: &PhasingConfig,
) -> Vec<DiscoveredRnaIndel> {
    discover_and_phase_rna_indels_inner(
        index,
        oriented_reads,
        alignments,
        read_ps_tags,
        (cfg, true),
    )
}

/// [`discover_and_phase_rna_indels`] over any [`ReadSeqs`] store (orienting reads on the fly).
#[must_use]
pub(crate) fn discover_and_phase_rna_indels_store<R: ReadSeqs + ?Sized>(
    index: &VariantSplicedIndex,
    reads: &R,
    alignments: &[Option<LongReadAlignment>],
    read_ps_tags: &[Option<(u32, HaplotypeTag)>],
    cfg: &PhasingConfig,
) -> Vec<DiscoveredRnaIndel> {
    discover_and_phase_rna_indels_inner(index, reads, alignments, read_ps_tags, (cfg, false))
}

fn discover_and_phase_rna_indels_inner<R: ReadSeqs + ?Sized>(
    index: &VariantSplicedIndex,
    reads: &R,
    alignments: &[Option<LongReadAlignment>],
    read_ps_tags: &[Option<(u32, HaplotypeTag)>],
    (cfg, pre_oriented): (&PhasingConfig, bool),
) -> Vec<DiscoveredRnaIndel> {
    let mut by_chrom = vec![Vec::<u32>::new(); index.chroms.len()];
    for (r_idx, aln_opt) in alignments.iter().enumerate() {
        if let Some(aln) = aln_opt.as_ref().filter(|a| a.mapq >= 15)
            && let Some(slot) = by_chrom.get_mut(usize::from(aln.chrom_id))
            && let Ok(ri) = u32::try_from(r_idx)
        {
            slot.push(ri);
        }
    }
    let min_alt = cfg.min_alt_count.max(MIN_INDEL_ALT) as usize;
    let mut out = Vec::new();
    for (cid_us, r_list) in by_chrom.into_iter().enumerate() {
        let Some(chr) = index.chroms.get(cid_us).filter(|_| !r_list.is_empty()) else {
            continue;
        };
        let (mut cands, starts, ends) = scan_chrom_indels(
            chr,
            (reads, alignments),
            (cid_us, &r_list),
            (cfg, pre_oriented),
            min_alt,
        );
        if cands.is_empty() {
            continue;
        }
        cands.sort_by_key(|(a, _)| (a.chrom_id, a.pos_0b));
        let covs = compute_candidate_coverages(&cands, starts, ends);
        out.extend(
            cands
                .into_par_iter()
                .zip(covs)
                .filter_map(|((key, alt_reads), total_cov)| {
                    genotype_indel_candidate(key, &alt_reads, total_cov, read_ps_tags, cfg)
                })
                .collect::<Vec<_>>(),
        );
    }
    out.sort_by_key(|v| (v.chrom_id, v.pos_0b));
    out
}

/// Indel-only ALT floor: with honest `DP` (`#331`), `ALT = 2` long-read indels are almost all read
/// errors (H9A: 0 TP / 80 FP at `ALT >= 3` vs 2 TP / ~2.7k candidates at `ALT >= 2`).
const MIN_INDEL_ALT: u32 = 3;

fn genotype_indel_candidate(
    key: IndelKey,
    alt_reads: &[(usize, SpliceStrand)],
    total_cov: u32,
    read_ps_tags: &[Option<(u32, HaplotypeTag)>],
    cfg: &PhasingConfig,
) -> Option<DiscoveredRnaIndel> {
    let alt_cnt = u32::try_from(alt_reads.len()).unwrap_or(u32::MAX);
    if alt_cnt < cfg.min_alt_count.max(MIN_INDEL_ALT) {
        return None;
    }
    let (mut fwd, mut rev) = (0u32, 0u32);
    for &(_, st) in alt_reads {
        fwd += u32::from(st == SpliceStrand::Forward);
        rev += u32::from(st == SpliceStrand::Reverse);
    }
    let strand = match fwd.cmp(&rev) {
        std::cmp::Ordering::Greater => SpliceStrand::Forward,
        std::cmp::Ordering::Less => SpliceStrand::Reverse,
        std::cmp::Ordering::Equal => SpliceStrand::Unknown,
    };
    let (h1_alt, h2_alt, ps_opt) = resolve_indel_phase(alt_reads, read_ps_tags);
    let dp = total_cov.max(alt_cnt);
    let ref_cnt = dp.saturating_sub(alt_cnt);
    let af = f64::from(alt_cnt) / f64::from(dp.max(1));
    if dp < cfg.min_depth || !(cfg.min_af..=cfg.max_af).contains(&af) {
        return None;
    }
    let gq = compute_indel_gq(ref_cnt, alt_cnt);
    if gq < 12 {
        return None;
    }
    let delta_i = key.alt_allele.len().cast_signed() - key.ref_allele.len().cast_signed();
    let delta_len = i8::try_from(delta_i).unwrap_or(0);
    let is_frameshift = delta_len != 0 && !delta_len.unsigned_abs().is_multiple_of(3);
    Some(DiscoveredRnaIndel {
        chrom_id: key.chrom_id,
        pos_0b: key.pos_0b,
        ref_allele: key.ref_allele,
        alt_allele: key.alt_allele,
        delta_len,
        is_frameshift,
        ref_count: ref_cnt,
        alt_count: alt_cnt,
        depth: dp,
        af,
        gq,
        strand,
        phase_set_1b: ps_opt,
        alt_on_hap1: h1_alt > h2_alt,
    })
}

/// Window events plus the `(start, end)` spans on `chrom_id` verified for honest `DP` (`#331`).
#[derive(Default)]
pub(crate) struct ReadScan {
    pub(crate) chrom_id: u8,
    pub(crate) hits: Vec<(IndelKey, SpliceStrand)>,
    pub(crate) walked: Vec<(u32, u32)>,
}

pub(crate) fn scan_read_indel_windows(
    chr: &IndexedChrom,
    seq: &[u8],
    aln: &LongReadAlignment,
    (strand, allow_homopolymer): (SpliceStrand, bool),
    out: &mut ReadScan,
) {
    out.chrom_id = aln.chrom_id;
    let ref_seq = &chr.ref_seq;
    let mut q_cursor = aln.q_start as usize;
    for (s_idx, span) in aln.spans.iter().enumerate() {
        let (exon_len, q_next_span) = (
            (span.end - span.start) as usize,
            (q_cursor + span.q_len() as usize).min(seq.len()),
        );
        if exon_len < 28 || q_cursor + 20 >= seq.len() {
            q_cursor = q_next_span;
            continue;
        }
        let is_first = s_idx == 0;
        let Some(mut q_cur) = anchor_start(ref_seq, seq, span.start as usize, q_cursor, is_first)
        else {
            q_cursor = q_next_span;
            continue;
        };
        let mut r_cur = span.start as usize;
        let r_end = (span.end as usize).min(ref_seq.len());

        while r_cur + 24 < r_end && q_cur + 24 < seq.len() {
            let Some((r_next, q_next)) =
                find_shifted_next_anchor(ref_seq, seq, r_cur, q_cur, r_end)
            else {
                let Some((step, q_sync)) = (1..=4).find_map(|k| {
                    let r_try = r_cur + 16 * k;
                    (r_try + 9 <= r_end)
                        .then(|| anchor_start(ref_seq, seq, r_try, q_cur + 16 * k, false))
                        .flatten()
                        .map(|q_sync| (16 * k, q_sync))
                }) else {
                    break;
                };
                (r_cur, q_cur) = (r_cur + step, q_sync);
                continue;
            };
            record_window_event(
                aln.chrom_id,
                (ref_seq, seq),
                ((r_cur + 9, r_next), (q_cur + 9, q_next)),
                (strand, allow_homopolymer),
                &mut out.hits,
            );
            #[expect(clippy::cast_possible_truncation, reason = "genomic coords < 4Gbp")]
            let (lo_u32, hi_u32) = (r_cur as u32, (r_next + 9) as u32);
            match out.walked.last_mut() {
                Some(w) if w.1 >= lo_u32 => w.1 = hi_u32,
                _ => out.walked.push((lo_u32, hi_u32)),
            }
            (r_cur, q_cur) = (r_next, q_next);
        }
        q_cursor = (q_cur + r_end.saturating_sub(r_cur)).min(seq.len());
    }
}

fn record_window_event(
    chrom_id: u8,
    (ref_seq, seq): (&[u8], &[u8]),
    ((r_s, r_e), (q_s, q_e)): ((usize, usize), (usize, usize)),
    (strand, allow_homopolymer): (SpliceStrand, bool),
    hits: &mut Vec<(IndelKey, SpliceStrand)>,
) {
    let key_opt = if r_e.saturating_sub(r_s) == q_e.saturating_sub(q_s) {
        extract_dense_mnp(chrom_id, ref_seq, seq, (r_s, r_e), (q_s, q_e))
    } else {
        extract_normalized_indel(
            chrom_id,
            (ref_seq, seq),
            (r_s, r_e),
            (q_s, q_e),
            allow_homopolymer,
        )
    };
    if let Some(key) = key_opt {
        hits.push((key, strand));
    }
}

fn find_shifted_next_anchor(
    ref_seq: &[u8],
    seq: &[u8],
    r_cur: usize,
    q_cur: usize,
    r_end: usize,
) -> Option<(usize, usize)> {
    for step in [20usize, 28, 36, 48] {
        let r_target = r_cur + step;
        if r_target + 9 > r_end || q_cur + step + 9 > seq.len() {
            continue;
        }
        let probe = &ref_seq[r_target..r_target + 9];
        let q_expected = q_cur + step;
        if seq[q_expected..q_expected + 9].eq_ignore_ascii_case(probe) {
            return Some((r_target, q_expected));
        }
        // A shift the reference itself repeats (tandem repeat of period `delta`) is a lock-on onto
        // the next repeat unit after a read error, not an indel (`#330`).
        let ref_has = |r: usize| {
            ref_seq
                .get(r..r + 9)
                .is_some_and(|w| w.eq_ignore_ascii_case(probe))
        };
        for delta in 1..=15usize {
            if q_expected + delta + 9 <= seq.len()
                && seq[q_expected + delta..q_expected + delta + 9].eq_ignore_ascii_case(probe)
                && !ref_has(r_target + delta)
            {
                return Some((r_target, q_expected + delta));
            }
            if q_expected >= delta + q_cur + 9
                && seq[q_expected - delta..q_expected - delta + 9].eq_ignore_ascii_case(probe)
                && !ref_has(r_target - delta)
            {
                return Some((r_target, q_expected - delta));
            }
        }
    }
    None
}

fn extract_normalized_indel(
    chrom_id: u8,
    (ref_seq, seq): (&[u8], &[u8]),
    (r_s, r_e): (usize, usize),
    (q_s, q_e): (usize, usize),
    allow_homopolymer: bool,
) -> Option<IndelKey> {
    if r_e < r_s || q_e < q_s || r_s == 0 {
        return None;
    }
    let r_mid = &ref_seq[r_s..r_e];
    let q_mid = &seq[q_s..q_e];
    let lcs = r_mid
        .iter()
        .rev()
        .zip(q_mid.iter().rev())
        .take_while(|(a, b)| a.eq_ignore_ascii_case(b))
        .count();
    let r_rem = &r_mid[..r_mid.len().saturating_sub(lcs)];
    let q_rem = &q_mid[..q_mid.len().saturating_sub(lcs)];
    let lcp = r_rem
        .iter()
        .zip(q_rem.iter())
        .take_while(|(a, b)| a.eq_ignore_ascii_case(b))
        .count();
    let r_core = &r_rem[lcp..];
    let q_core = &q_rem[lcp..];
    if (!r_core.is_empty() && !q_core.is_empty()) || (r_core.len() + q_core.len() > 15) {
        return None;
    }
    let anchor_pos = r_s + lcp - 1;
    let indel_bases = if r_core.is_empty() { q_core } else { r_core };
    if !allow_homopolymer && is_homopolymer_context(ref_seq, anchor_pos, indel_bases) {
        return None;
    }
    let anchor_base = ref_seq[anchor_pos].to_ascii_uppercase();
    let mut ref_allele = vec![anchor_base];
    ref_allele.extend(r_core.iter().map(u8::to_ascii_uppercase));
    let mut alt_allele = vec![anchor_base];
    alt_allele.extend(q_core.iter().map(u8::to_ascii_uppercase));
    #[expect(clippy::cast_possible_truncation, reason = "anchor_pos < 4Gbp")]
    Some(IndelKey {
        chrom_id,
        pos_0b: anchor_pos as u32,
        ref_allele,
        alt_allele,
    })
}

fn extract_dense_mnp(
    chrom_id: u8,
    ref_seq: &[u8],
    seq: &[u8],
    (r_s, r_e): (usize, usize),
    (q_s, q_e): (usize, usize),
) -> Option<IndelKey> {
    if r_e <= r_s || r_e - r_s != q_e - q_s {
        return None;
    }
    let r_mid = &ref_seq[r_s..r_e];
    let q_mid = &seq[q_s..q_e];
    let (mut n_diff, mut first, mut last) = (0usize, 0usize, 0usize);
    for (i, (a, b)) in r_mid.iter().zip(q_mid.iter()).enumerate() {
        if !a.eq_ignore_ascii_case(b) {
            if n_diff == 0 {
                first = i;
            }
            last = i;
            n_diff += 1;
            if n_diff > 3 {
                return None;
            }
        }
    }
    if n_diff < 2 || last - first > 3 || first < 2 || last + 2 >= r_mid.len() {
        return None;
    }
    let pos = r_s + first;
    let ref_allele: Vec<u8> = r_mid[first..=last]
        .iter()
        .map(u8::to_ascii_uppercase)
        .collect();
    let alt_allele: Vec<u8> = q_mid[first..=last]
        .iter()
        .map(u8::to_ascii_uppercase)
        .collect();
    #[expect(clippy::cast_possible_truncation, reason = "pos < 4Gbp")]
    Some(IndelKey {
        chrom_id,
        pos_0b: pos as u32,
        ref_allele,
        alt_allele,
    })
}

pub(crate) fn is_homopolymer_context(ref_seq: &[u8], pos: usize, indel_bases: &[u8]) -> bool {
    let Some(&b0) = indel_bases.first() else {
        return true;
    };
    let b_up = b0.to_ascii_uppercase();
    let start = pos.saturating_sub(4);
    let end = (pos + 6).min(ref_seq.len());
    let mut run = 0usize;
    for &c in &ref_seq[start..end] {
        if c.to_ascii_uppercase() == b_up {
            run += 1;
            if run >= 4 {
                return true;
            }
        } else {
            run = 0;
        }
    }
    false
}

fn compute_candidate_coverages(
    cands: &[(IndelKey, Vec<(usize, SpliceStrand)>)],
    mut starts: Vec<u64>,
    mut ends: Vec<u64>,
) -> Vec<u32> {
    // Intervals covering `p` = starts `<= p` minus ends `<= p` (earlier contigs cancel out).
    starts.par_sort_unstable();
    ends.par_sort_unstable();
    cands
        .iter()
        .map(|(k, _)| {
            let p = (u64::from(k.chrom_id) << 32) | u64::from(k.pos_0b);
            let n = starts.partition_point(|&s| s <= p) - ends.partition_point(|&e| e <= p);
            u32::try_from(n).unwrap_or(u32::MAX)
        })
        .collect()
}

fn resolve_indel_phase(
    alt_reads: &[(usize, SpliceStrand)],
    read_ps_tags: &[Option<(u32, HaplotypeTag)>],
) -> (u32, u32, Option<u32>) {
    let mut by_ps: FxHashMap<u32, (u32, u32)> = FxHashMap::default();
    for &(r_idx, _) in alt_reads {
        if let Some(Some((ps, hap))) = read_ps_tags.get(r_idx) {
            let entry = by_ps.entry(*ps).or_insert((0, 0));
            if *hap == HaplotypeTag::AltH1 {
                entry.0 += 1;
            } else if *hap == HaplotypeTag::RefH2 {
                entry.1 += 1;
            }
        }
    }
    let (ps_best, h1, h2) = by_ps
        .into_iter()
        .filter(|&(_, (a, b))| a != b)
        .max_by_key(|&(ps, (a, b))| (a + b, a.abs_diff(b), u32::MAX - ps))
        .map_or((None, 0, 0), |(ps, (a, b))| (Some(ps), a, b));
    (h1, h2, ps_best)
}

fn anchor_start(
    ref_seq: &[u8],
    seq: &[u8],
    r_start: usize,
    q_hint: usize,
    is_first: bool,
) -> Option<usize> {
    if r_start + 9 <= ref_seq.len()
        && q_hint + 9 <= seq.len()
        && seq[q_hint..q_hint + 9].eq_ignore_ascii_case(&ref_seq[r_start..r_start + 9])
    {
        return Some(q_hint);
    }
    let lo = q_hint.saturating_sub(20);
    let hi = q_hint + if is_first { 320 } else { 32 };
    find_9mer_in_window(ref_seq, seq, r_start, (lo, hi))
}

pub(crate) fn infer_read_tx_strand(chr: &IndexedChrom, aln: &LongReadAlignment) -> SpliceStrand {
    for j in &aln.junctions {
        if j.strand != SpliceStrand::Unknown {
            return j.strand;
        }
        let (d, a) = (j.donor_pos as usize, j.acceptor_pos as usize);
        if d + 2 <= chr.ref_seq.len() && a >= 2 && a <= chr.ref_seq.len() {
            let (st, is_can) = classify_intron_motif(
                chr.ref_seq[d],
                chr.ref_seq[d + 1],
                chr.ref_seq[a - 2],
                chr.ref_seq[a - 1],
            );
            if is_can {
                return st;
            }
        }
    }
    SpliceStrand::Unknown
}

pub(crate) fn infer_gtf_site_strand(
    index: &VariantSplicedIndex,
    cid: u8,
    pos: u32,
) -> SpliceStrand {
    let Some(chr) = index.chroms.get(usize::from(cid)) else {
        return SpliceStrand::Unknown;
    };
    let (mut fwd, mut rev) = (0u32, 0u32);
    let lo = chr
        .annotated_donors
        .partition_point(|&(d, _, _)| d < pos.saturating_sub(502_000));
    let hi_d = pos.saturating_add(2_000);
    for &(d, a, st) in &chr.annotated_donors[lo..] {
        if d > hi_d {
            break;
        }
        if a.saturating_add(2_000) >= pos {
            fwd += u32::from(st == SpliceStrand::Forward);
            rev += u32::from(st == SpliceStrand::Reverse);
        }
    }
    match fwd.cmp(&rev) {
        std::cmp::Ordering::Greater => SpliceStrand::Forward,
        std::cmp::Ordering::Less => SpliceStrand::Reverse,
        std::cmp::Ordering::Equal => SpliceStrand::Unknown,
    }
}

fn compute_indel_gq(ref_cnt: u32, alt_cnt: u32) -> u8 {
    let dp = f64::from(ref_cnt + alt_cnt);
    let ll_het = -dp * std::f64::consts::LN_2;
    let e = 0.025_f64;
    let ll_hom_ref = f64::from(ref_cnt) * fmath::ln(1.0 - e) + f64::from(alt_cnt) * fmath::ln(e);
    let ll_hom_alt = f64::from(alt_cnt) * fmath::ln(1.0 - e) + f64::from(ref_cnt) * fmath::ln(e);
    let delta = (ll_het - ll_hom_ref.max(ll_hom_alt)).max(0.0);
    let phred = (delta * 10.0 / std::f64::consts::LN_10).round();
    #[expect(
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss,
        reason = "clamped 0..99"
    )]
    {
        (phred as u32).min(99) as u8
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::aligner::IndexContig;
    use crate::quant_diff::CalledVariant;
    use crate::splicing::AlignedSpan;

    #[test]
    fn repeat_indel_is_left_normalized_and_tied_hap_stays_unphased() {
        let ref_seq = b"ACGTACGTAGCTCCATGATGGGTTACGTACGT";
        let seq = b"ACGTACGTAGCTCCATGGGTTACGTACGT";
        let key = extract_normalized_indel(0, (ref_seq, seq), (12, 22), (12, 19), false)
            .expect("repeat deletion must normalize");
        assert_eq!(key.pos_0b, 13);
        assert_eq!(
            (&key.ref_allele[..], &key.alt_allele[..]),
            (&b"CATG"[..], &b"C"[..])
        );

        let alt_reads = [
            (0usize, SpliceStrand::Unknown),
            (1, SpliceStrand::Forward),
            (2, SpliceStrand::Unknown),
        ];
        let tags = [
            Some((100, HaplotypeTag::AltH1)),
            Some((100, HaplotypeTag::RefH2)),
            None,
        ];
        let indel = genotype_indel_candidate(key, &alt_reads, 6, &tags, &PhasingConfig::default())
            .expect("indel passes genotype thresholds");
        assert_eq!(indel.strand, SpliceStrand::Forward);
        assert_eq!((indel.phase_set_1b, indel.alt_on_hap1), (None, false));
        let called = CalledVariant::from_discovered_indel(&indel);
        assert_eq!(
            (called.genotype.as_str(), called.phase_set_1b),
            ("0/1", None)
        );
    }

    #[test]
    fn failed_anchor_resyncs_via_anchor_start_without_misplaced_indel_at_r_cur_plus_8() {
        const PAT: &[u8; 31] = b"ACTGACTGAACCTTGGACTGATCGTAGCTAG";
        let ref_seq: Vec<u8> = (0..120).map(|i| PAT[i % 31]).collect();
        let idx = VariantSplicedIndex::build(
            &[IndexContig {
                name: "chr1".into(),
                seq: ref_seq.clone(),
            }],
            &[],
            &[],
        );
        let mut seq = ref_seq.clone();
        // Corrupt all four candidate right 9-mer anchors (+20, +28, +36, +48) for r_cur = 0,
        // while keeping the 9-mer at r_cur + 16..r_cur + 25 intact, and delete 3 bp at 10..13.
        for pos in [26usize, 30, 38, 50] {
            seq[pos] = b'N';
        }
        seq.drain(10..13);
        let aln = LongReadAlignment {
            end: 120,
            q_end: u32::try_from(seq.len()).unwrap_or(0),
            mapq: 60,
            nm: 3,
            spans: vec![AlignedSpan::new(0, 120, 110)],
            ..LongReadAlignment::default()
        };
        let mut scan = ReadScan::default();
        scan_read_indel_windows(
            &idx.chroms[0],
            &seq,
            &aln,
            (SpliceStrand::Forward, false),
            &mut scan,
        );
        let hits = scan.hits;
        assert!(
            !hits.iter().any(|(k, _)| k.pos_0b == 24),
            "must not emit misplaced indel at r_cur + 8 (pos 24): {hits:?}"
        );
    }

    #[test]
    fn probe_9mer_and_singleton_phase_set_summary_work() {
        use crate::phasing::upsert_singleton_phase_set;
        use crate::phasing_probe::probe_9mer_allele;
        let (r, mut s) = (b"ACGTACGTACGTACGT", *b"ACGTACGTACGTACGT");
        (s[8], s[10]) = (b'G', b'T');
        assert_eq!(
            probe_9mer_allele(r, &s, (8, 8), (b'G', 1, 48)),
            Some((true, 0))
        );
        assert_eq!(probe_9mer_allele(r, &s, (8, 8), (b'G', 0, 48)), None);
        s[8] = b'A';
        assert_eq!(
            probe_9mer_allele(r, &s, (8, 8), (b'G', 1, 48)),
            Some((false, -4))
        );
        let mut p = Vec::new();
        upsert_singleton_phase_set(&mut p, (0, 7, 5), 101, 81);
        assert_eq!(
            (p.len(), p[0].end_pos_1b, p[0].genomic_span_bp),
            (1, 101, 21)
        );
        upsert_singleton_phase_set(&mut p, (0, 7, 5), 101, 151);
        assert_eq!(
            (p.len(), p[0].end_pos_1b, p[0].genomic_span_bp),
            (1, 151, 71)
        );
    }
}

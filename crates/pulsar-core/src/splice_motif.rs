//! REF/ALT dual-allele splice-site dinucleotide motif classification for de novo junctions.
//!
//! Novel junctions whose reference motif is non-canonical (e.g. a donor created by an unseen
//! patient SNV, REF `AT` -> carrier `GT`) are admitted only as a last resort, STAR-like: one site
//! must stay canonical, anchors are long and exact, and a stricter gap penalty applies.

use crate::aligner::IndexedChrom;
use crate::aligner_denovo::DE_NOVO_INTRON_PENALTY;
use crate::aligner_long::LongReadAlignment;
use crate::aligner_long_cigar::{count_exact, find_9mer_in_window, resize_span};
use crate::splice_refine::score_splice_motif_pwm;
use crate::splicing::{
    AlignedSpan, CandidateJunction, SpliceStrand, classify_intron_motif, is_acceptor_dinuc,
    is_donor_dinuc,
};

/// Stricter gap penalty for a novel REF-non-canonical junction (canonical de novo: `2..=3`).
pub(crate) const NONCANON_INTRON_PENALTY: u8 = 4;
/// Minimum exact anchor (bp) on each side of a novel REF-non-canonical junction.
pub(crate) const MIN_NONCANON_ANCHOR: usize = 12;

#[inline]
fn matches_chr_at(chr: &IndexedChrom, pos: usize, target: u8) -> bool {
    (chr.ref_seq[pos] | 0x20) == (target | 0x20)
        || (chr.alt_base_at(pos).unwrap_or(0) | 0x20) == (target | 0x20)
}

pub(crate) fn classify_donor_dinuc(chr: &IndexedChrom, donor: usize) -> u8 {
    if donor + 2 > chr.ref_seq.len() {
        return 0;
    }
    let fwd = matches_chr_at(chr, donor, b'G')
        && (matches_chr_at(chr, donor + 1, b'T') || matches_chr_at(chr, donor + 1, b'C'));
    let rev = matches_chr_at(chr, donor, b'C') && matches_chr_at(chr, donor + 1, b'T');
    u8::from(fwd) | (u8::from(rev) << 1)
}

pub(crate) fn classify_acceptor_dinuc(chr: &IndexedChrom, acceptor: usize) -> u8 {
    if acceptor < 2 || acceptor > chr.ref_seq.len() {
        return 0;
    }
    let fwd = matches_chr_at(chr, acceptor - 2, b'A') && matches_chr_at(chr, acceptor - 1, b'G');
    let rev = (matches_chr_at(chr, acceptor - 2, b'A') || matches_chr_at(chr, acceptor - 2, b'G'))
        && matches_chr_at(chr, acceptor - 1, b'C');
    u8::from(fwd) | (u8::from(rev) << 1)
}

#[inline]
pub(crate) const fn mask_to_strand(mask: u8) -> Option<SpliceStrand> {
    if (mask & 1) != 0 {
        Some(SpliceStrand::Forward)
    } else if (mask & 2) != 0 {
        Some(SpliceStrand::Reverse)
    } else {
        None
    }
}

pub(crate) fn classify_dual_allele_motif(
    chr: &IndexedChrom,
    d: usize,
    a: usize,
) -> Option<SpliceStrand> {
    mask_to_strand(classify_donor_dinuc(chr, d) & classify_acceptor_dinuc(chr, a))
}

#[inline]
fn is_strict_canonical_gt_ag(chr: &IndexedChrom, d: usize, a: usize, st: SpliceStrand) -> bool {
    let (pos, ch) = if st == SpliceStrand::Forward {
        (d + 1, b'T')
    } else {
        (a - 2, b'A')
    };
    matches_chr_at(chr, pos, ch)
}

/// Substitutions (REF/ALT) separating `d..a` from a `GT-AG` / `CT-AC` intron: `1` for a
/// variant-created site, more for a repeat-shifted placement of the same half-canonical junction.
pub(crate) fn noncanon_motif_cost(chr: &IndexedChrom, d: usize, a: usize) -> u8 {
    if a < 2 || d + 2 > chr.ref_seq.len() || a > chr.ref_seq.len() {
        return 4;
    }
    let cost = |m: &[u8; 4]| {
        [d, d + 1, a - 2, a - 1]
            .iter()
            .zip(m)
            .map(|(&p, &c)| u8::from(!matches_chr_at(chr, p, c)))
            .sum::<u8>()
    };
    cost(b"GTAG").min(cost(b"CTAC"))
}

/// De novo pair strand from both site masks; failing that, if `nc_ok` (long overhang) and one
/// site is still canonical, the junction is tagged [`SpliceStrand::NonCanonical`].
#[inline]
pub(crate) fn pair_strand(fixed: u8, other: u8, nc_ok: bool) -> Option<SpliceStrand> {
    mask_to_strand(fixed & other)
        .or_else(|| (nc_ok && (fixed | other) != 0).then_some(SpliceStrand::NonCanonical))
}

/// Gap penalty for an accepted de novo overhang of `len` bp with `ed` edits, or `None` if rejected.
/// `short_ok` gates canonical `< 12`-bp overhangs (intron length / tail quality checks).
pub(crate) fn denovo_overhang_penalty(
    chr: &IndexedChrom,
    (du, au, strand): (usize, usize, SpliceStrand),
    len: usize,
    ed: u8,
    short_ok: bool,
) -> Option<u8> {
    if strand == SpliceStrand::NonCanonical {
        return (ed == 0 && len >= MIN_NONCANON_ANCHOR).then_some(NONCANON_INTRON_PENALTY);
    }
    let ok = if len < 12 {
        ed == 0 && short_ok
    } else {
        ed <= 4 && (ed <= 1 || usize::from(ed) * 10 <= len)
    };
    ok.then(|| {
        if ed == 0 && is_strict_canonical_gt_ag(chr, du, au, strand) {
            2
        } else {
            DE_NOVO_INTRON_PENALTY
        }
    })
}

pub(crate) fn collect_motif_sites(
    ref_seq: &[u8],
    center: i64,
    half_w: i64,
    is_donor: bool,
) -> Vec<(u32, i32)> {
    let mut out = Vec::with_capacity(8);
    let max_g = i64::try_from(ref_seq.len().saturating_sub(2)).unwrap_or(0);
    for g in (center - half_w).max(2)..=(center + half_w).min(max_g) {
        let (Ok(gu), Ok(g_u32)) = (usize::try_from(g), u32::try_from(g)) else {
            continue;
        };
        let (d_ok, a_ok) = (
            is_donor_dinuc(ref_seq[gu], ref_seq[gu + 1]),
            is_acceptor_dinuc(ref_seq[gu - 2], ref_seq[gu - 1]),
        );
        let ok = [a_ok, d_ok][usize::from(is_donor)];
        if ok || g == center {
            out.push((g_u32, i32::from(ok) * 6));
        }
    }
    out
}

pub(crate) fn canonical_motif_score(ref_seq: &[u8], d: usize, a: usize) -> (i32, SpliceStrand) {
    if d + 2 > ref_seq.len() || a < 2 || a > ref_seq.len() {
        return (0, SpliceStrand::Unknown);
    }
    let (strand, is_can) =
        classify_intron_motif(ref_seq[d], ref_seq[d + 1], ref_seq[a - 2], ref_seq[a - 1]);
    if !is_can {
        return (0, SpliceStrand::Unknown);
    }
    let is_minor = matches!(ref_seq[d + 1] | 0x20, b'c')
        || matches!(ref_seq[a - 2] | 0x20, b'g')
        || matches!(ref_seq[d] | 0x20, b'a')
        || matches!(ref_seq[a - 1] | 0x20, b't');
    ([10, 5][usize::from(is_minor)], strand)
}

pub(crate) fn insert_microexon_into_aln(
    aln: &mut LongReadAlignment,
    idx: usize,
    (d_a, a_b): (u32, u32),
    (me_pos, me_end): (u32, u32),
    st: SpliceStrand,
) {
    let (s0, s1) = (aln.spans[idx].start, aln.spans[idx + 1].end);
    resize_span(&mut aln.spans[idx], s0, d_a);
    resize_span(&mut aln.spans[idx + 1], a_b, s1);
    let m_len = u16::try_from(me_end.saturating_sub(me_pos)).unwrap_or(u16::MAX);
    let (l_anchor, r_anchor) = (
        aln.spans[idx].matched_bases,
        aln.spans[idx + 1].matched_bases,
    );
    aln.spans
        .insert(idx + 1, AlignedSpan::new(me_pos, me_end, m_len));
    aln.junctions[idx] = CandidateJunction::new(d_a, me_pos, l_anchor, m_len, st);
    aln.junctions.insert(
        idx + 1,
        CandidateJunction::new(me_end, a_b, m_len, r_anchor, st),
    );
}

pub(crate) fn scan_intron_for_microexon(
    ref_seq: &[u8],
    donor_a: u32,
    acceptor_b: u32,
    micro_seq: &[u8],
    strand: SpliceStrand,
) -> Option<u32> {
    let (m_len, start) = (micro_seq.len(), (donor_a as usize) + 20);
    let end = (acceptor_b as usize).saturating_sub(20 + m_len);
    if end <= start || end - start > 50_000 || end + m_len + 2 > ref_seq.len() {
        return None;
    }
    let mut best: Option<(f32, u32, bool)> = None;
    for pos in start..=end {
        let r = &ref_seq[pos - 2..pos + m_len + 2];
        let (st, is_can) = classify_intron_motif(r[m_len + 2], r[m_len + 3], r[0], r[1]);
        if is_can
            && (st == strand || strand == SpliceStrand::Unknown)
            && count_exact(&r[2..2 + m_len], micro_seq) + usize::from(m_len >= 9) >= m_len
            && let (Ok(me_pos), Ok(m_u32)) = (u32::try_from(pos), u32::try_from(m_len))
        {
            let p1 = score_splice_motif_pwm(ref_seq, donor_a, me_pos, strand);
            let p2 = score_splice_motif_pwm(ref_seq, me_pos + m_u32, acceptor_b, strand);
            if p1 > 0.0 && p2 > 0.0 {
                let sc = p1 + p2;
                match best {
                    None => best = Some((sc, me_pos, false)),
                    Some((b_sc, _, _)) if sc > b_sc + 1e-6 => best = Some((sc, me_pos, false)),
                    Some((b_sc, _, ref mut tied)) if (sc - b_sc).abs() <= 1e-6 => *tied = true,
                    Some(_) => {}
                }
            }
        }
    }
    best.and_then(|(_, pos, tied)| (!(tied && m_len < 9)).then_some(pos))
}

pub(crate) fn find_exon_b_q_offset(
    ref_seq: &[u8],
    seq: &[u8],
    span_b: &AlignedSpan,
    q_min: usize,
) -> Option<(usize, u32)> {
    let win = (q_min, q_min + if q_min == 0 { 320 } else { 32 });
    if let Some(q) = find_9mer_in_window(ref_seq, seq, span_b.start as usize, win) {
        return Some((q, span_b.start));
    }
    (1..=28u32).find_map(|sh| {
        let (a, au) = (span_b.start + sh, (span_b.start + sh) as usize);
        let ok = a + 8 < span_b.end
            && (2..=ref_seq.len()).contains(&au)
            && is_acceptor_dinuc(ref_seq[au - 2], ref_seq[au - 1]);
        ok.then(|| find_9mer_in_window(ref_seq, seq, au, win).map(|q| (q, a)))?
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// #394: `scan_intron_for_microexon` scans all candidates and picks the highest combined
    /// donor+acceptor PWM score (strong downstream consensus beats weak upstream `GT-AG`), while
    /// rejecting exact PWM ties for `< 9 bp` micro-exons.
    #[test]
    fn microexon_scan_picks_strongest_pwm_and_rejects_short_ties() {
        let mut r = vec![b'A'; 600];
        // Outer intron donor at 100 (`GT`) and acceptor at 500 (`AG`).
        r[98..106].copy_from_slice(b"AGGTAAGT");
        r[484..501].copy_from_slice(b"TTTTTTTTTTTTTCAGG");
        let micro = b"CGTCGA"; // 6 bp (< 9 bp)
        // Upstream candidate at 200: weak `AG..GT` surrounded by purines (no PPT, no consensus).
        r[198..200].copy_from_slice(b"AG");
        r[200..206].copy_from_slice(micro);
        r[206..208].copy_from_slice(b"GT");
        // Downstream candidate at 350: strong polypyrimidine tract + `AGGTAAGT` consensus.
        r[334..350].copy_from_slice(b"TTTTTTTTTTTTTCAG");
        r[350..356].copy_from_slice(micro);
        r[356..362].copy_from_slice(b"GTAAGT");
        assert_eq!(
            scan_intron_for_microexon(&r, 100, 500, micro, SpliceStrand::Forward),
            Some(350)
        );
        // Make upstream equally strong -> exact PWM tie for 6-bp (< 9 bp) micro-exon is rejected.
        r[184..200].copy_from_slice(b"TTTTTTTTTTTTTCAG");
        r[206..212].copy_from_slice(b"GTAAGT");
        assert_eq!(
            scan_intron_for_microexon(&r, 100, 500, micro, SpliceStrand::Forward),
            None
        );
    }
}

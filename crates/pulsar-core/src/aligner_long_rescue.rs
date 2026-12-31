//! Annotated terminal-splice rescue: a read end that runs past an annotated splice site continues in
//! the neighbouring exon.

use crate::aligner::IndexedChrom;
use crate::aligner_long::LongReadAlignment;
use crate::aligner_long_chain::{
    ExonCluster, best_shifted_matches, extend_3p_exon_end, extend_5p_exon_end,
};
use crate::aligner_long_cigar::{
    CIGAR_OP_D, CIGAR_OP_I, CIGAR_OP_M, CIGAR_OP_S, MAX_END_REFINE_BP, count_exact,
    poly_tail_bounds, populate_long_alignment_cigar, resize_span, sync_junction_anchors,
};
use crate::aligner_long_gapdp::gotoh_rows;
use crate::aligner_long_split::Intron;
use crate::splicing::{AlignedSpan, CandidateJunction};

/// Shortest aligned part of an overhang longer than [`MAX_END_REFINE_BP`] worth a junction.
const MIN_LONG_OVERHANG_BP: u32 = 20;

pub(crate) fn rescue_terminal_splices(chr: &IndexedChrom, seq: &[u8], aln: &mut LongReadAlignment) {
    if !aln.spans.is_empty() && seq.len() >= 24 {
        let (r_0, r_end) = poly_tail_bounds(seq);
        for _ in 0..2 {
            rescue_5p_terminal(chr, seq, r_0, aln);
            rescue_3p_terminal(chr, seq, r_end, aln);
        }
        sync_junction_anchors(&aln.spans, &mut aln.junctions);
    }
}

/// Aligned part `(read bases, genome bases)` of the 5' overhang `seq` ending at donor `d`: all of it
/// when the end refinement can still clip it, else its X-drop extension (the rest stays clipped),
/// which must align more of the read than the `aligned` overhang bases it replaces.
fn place_5p_overhang(chr: &IndexedChrom, seq: &[u8], d: u32, aligned: u32) -> Option<(u32, u32)> {
    let over = u32::try_from(seq.len()).ok()?;
    if seq.len() <= MAX_END_REFINE_BP {
        return (d >= over).then_some((over, over));
    }
    let mut ex = ExonCluster {
        r_start: over,
        r_end: over,
        g_start: d,
        g_end: d,
    };
    extend_5p_exon_end(chr, seq, &mut ex);
    (over - ex.r_start > aligned.max(MIN_LONG_OVERHANG_BP))
        .then(|| (over - ex.r_start, d - ex.g_start))
}

/// [`place_5p_overhang`] for the 3' overhang `seq` starting at acceptor `a`.
fn place_3p_overhang(chr: &IndexedChrom, seq: &[u8], a: u32, aligned: u32) -> Option<(u32, u32)> {
    let over = u32::try_from(seq.len()).ok()?;
    if seq.len() <= MAX_END_REFINE_BP {
        return (a as usize + seq.len() <= chr.ref_seq.len()).then_some((over, over));
    }
    let mut ex = ExonCluster {
        r_start: 0,
        r_end: 0,
        g_start: a,
        g_end: a,
    };
    extend_3p_exon_end(chr, seq, &mut ex);
    (ex.r_end > aligned.max(MIN_LONG_OVERHANG_BP)).then(|| (ex.r_end, ex.g_end - a))
}

fn rescue_5p_terminal(chr: &IndexedChrom, seq: &[u8], r_0: usize, aln: &mut LongReadAlignment) {
    let (g0, g_end0) = (aln.spans[0].start, aln.spans[0].end);
    let idx = chr
        .annotated_acceptors
        .partition_point(|&(a, _, _)| a < g0.saturating_sub(160));
    for &(a, d, st) in &chr.annotated_acceptors[idx..] {
        if a + 12 > g_end0 {
            break;
        }
        let au = a as usize;
        if aln.junctions.first().is_some_and(|j| j.acceptor_pos == a) || au + 12 > chr.ref_seq.len()
        {
            continue;
        }
        let r_exp = i64::from(aln.q_start) + i64::from(a) - i64::from(g0);
        let lo_r = usize::try_from(r_exp - 20).unwrap_or(0).max(r_0 + 4);
        let hi_r = usize::try_from(r_exp + 20).map_or(0, |h| h.min(seq.len().saturating_sub(12)));
        for r_j in lo_r..=hi_r {
            let chk = (r_j - r_0).min(20);
            let seg = &seq[r_j - chk..r_j];
            if (d as usize) >= chk
                && count_exact(&seq[r_j..r_j + 12], &chr.ref_seq[au..au + 12]) >= 9
                && best_shifted_matches(seg, &chr.ref_seq, (d as usize) - chk, 3) * 3
                    > seg.len() * 2
                && let Ok(r_u32) = u32::try_from(r_j)
                && let Some((r_len, g_len)) =
                    place_5p_overhang(chr, &seq[r_0..r_j], d, r_u32.saturating_sub(aln.q_start))
            {
                let ov16 = u16::try_from(r_len.min(g_len)).unwrap_or(u16::MAX);
                let g_new = d - g_len;
                resize_span(&mut aln.spans[0], a, g_end0);
                let r_mb = aln.spans[0].matched_bases;
                aln.spans.insert(0, AlignedSpan::new(g_new, d, ov16));
                aln.junctions
                    .insert(0, CandidateJunction::new(d, a, ov16, r_mb, st));
                aln.q_start = r_u32 - r_len;
                (aln.start, aln.chain_score) = (g_new, aln.chain_score + 12);
                return;
            }
        }
    }
}

fn rescue_3p_terminal(chr: &IndexedChrom, seq: &[u8], r_end: usize, aln: &mut LongReadAlignment) {
    let (g_start_last, g_last) = aln.spans.last().map_or((0, 0), |s| (s.start, s.end));
    let idx = chr
        .annotated_donors
        .partition_point(|&(d, _, _)| d < g_start_last + 12);
    for &(d, a, st) in &chr.annotated_donors[idx..] {
        if d > g_last + 160 {
            break;
        }
        let du = d as usize;
        if aln.junctions.last().is_some_and(|j| j.donor_pos == d) || du < 12 {
            continue;
        }
        let r_exp = i64::from(aln.q_end) + i64::from(d) - i64::from(g_last);
        let lo_r = usize::try_from(r_exp - 20).unwrap_or(0).max(12);
        let hi_r = usize::try_from(r_exp + 20).map_or(0, |h| h.min(r_end.saturating_sub(4)));
        for r_j in lo_r..=hi_r {
            let chk = (r_end - r_j).min(20);
            let seg = &seq[r_j..r_j + chk];
            if count_exact(&seq[r_j - 12..r_j], &chr.ref_seq[du - 12..du]) >= 9
                && best_shifted_matches(seg, &chr.ref_seq, a as usize, 3) * 3 > seg.len() * 2
                && let Ok(r_u32) = u32::try_from(r_j)
                && let Some((r_len, g_len)) =
                    place_3p_overhang(chr, &seq[r_j..r_end], a, aln.q_end.saturating_sub(r_u32))
            {
                let ov16 = u16::try_from(r_len.min(g_len)).unwrap_or(u16::MAX);
                let g_new = a + g_len;
                if let Some(last) = aln.spans.last_mut() {
                    resize_span(last, g_start_last, d);
                }
                let l_mb = aln.spans.last().map_or(ov16, |s| s.matched_bases);
                aln.spans.push(AlignedSpan::new(a, g_new, ov16));
                aln.junctions
                    .push(CandidateJunction::new(d, a, l_mb, ov16, st));
                aln.q_end = r_u32 + r_len;
                (aln.end, aln.chain_score) = (g_new, aln.chain_score + 12);
                return;
            }
        }
    }
}

/// Clipped read bases (outside a poly(A/T) tail) from which an end exon is searched.
const MIN_END_CLIP_BP: usize = 12;
/// Distance of an annotated splice site from the alignment end: errors next to the site end the
/// alignment before it, chance matches after it.
const END_SITE_BP: u32 = 64;
/// Aligned bases re-aligned on the near side of the splice site.
const END_PIVOT_BP: u32 = 8;
/// Annotated introns tried per alignment end, nearest first: bounds the cost on dense annotations.
const MAX_END_INTRONS: usize = 32;
/// Alignment score (match = +2) an annotated end exon must add over an end without it.
const MIN_END_EXON_GAIN: i32 = 24;

/// Continue a clipped alignment end across annotated introns (gapped, unlike the chaining rescue:
/// at ~7% error an end exon often has no exact 15-mer and an indel in its first 36 bases).
pub(crate) fn rescue_clipped_ends(chr: &IndexedChrom, seq: &[u8], aln: &mut LongReadAlignment) {
    for tail in [false, true] {
        let mut n_spans = aln.spans.len();
        while add_annotated_end_exon(chr, seq, aln, tail) {
            populate_long_alignment_cigar(&chr.ref_seq, seq, aln);
            if aln.spans.len() <= n_spans {
                break; // the end refinement clipped it again
            }
            n_spans = aln.spans.len();
        }
    }
}

/// `(read, genome)` position on an aligned pair of the terminal exon, `END_PIVOT_BP` inside `site`.
fn end_pivot(aln: &LongReadAlignment, site: u32, tail: bool) -> Option<(usize, u32)> {
    let step = |x: u32, n: u32| if tail { x.checked_sub(n) } else { Some(x + n) };
    let (mut q, mut g) = if tail {
        (aln.q_end, aln.end)
    } else {
        (aln.q_start, aln.start)
    };
    let want = step(site, END_PIVOT_BP)?;
    let n_ops = aln.cigar.len();
    for k in 0..n_ops {
        let word = aln.cigar[if tail { n_ops - 1 - k } else { k }];
        let len = word >> 4;
        match word & 0xF {
            CIGAR_OP_S => {}
            CIGAR_OP_I => q = step(q, len)?,
            CIGAR_OP_D => g = step(g, len)?,
            CIGAR_OP_M => {
                let need = if tail {
                    g.saturating_sub(want)
                } else {
                    want.saturating_sub(g)
                };
                let used = need.min(len);
                (q, g) = (step(q, used)?, step(g, used)?);
                if need < len {
                    return Some((q as usize, g));
                }
            }
            _ => return None,
        }
    }
    None
}

/// Best-scoring prefix alignment `(score, query bases, target bases)`.
fn best_prefix(query: &[u8], target: &[u8]) -> (i32, usize, usize) {
    let mut best = (0, 0, 0);
    gotoh_rows(query, target, 16 + (query.len() >> 4), |row, lo, scores| {
        for (k, &s) in scores.iter().enumerate() {
            if s > best.0 {
                best = (s, row, lo + k);
            }
        }
    });
    best
}

/// Up to `n` bases of `s` walking outwards from `from`.
fn outwards(s: &[u8], from: usize, n: usize, tail: bool) -> Vec<u8> {
    if tail {
        s[from.min(s.len())..(from + n).min(s.len())].to_vec()
    } else {
        s[from.saturating_sub(n)..from]
            .iter()
            .rev()
            .copied()
            .collect()
    }
}

/// An end exon across the annotated `intron` (near site first).
struct EndExon {
    gain: i32,
    intron: Intron,
    /// Read position of its outer end.
    q: u32,
    len: u32,
}

/// The end exon across `intron`, if the read (within `r0..re`) supports it.
fn score_end_exon(
    chr: &IndexedChrom,
    (seq, r0, re): (&[u8], usize, usize),
    aln: &LongReadAlignment,
    intron: Intron,
    tail: bool,
) -> Option<EndExon> {
    let (site, far, _) = intron;
    let (q, g) = end_pivot(aln, site, tail)?;
    let avail = if tail {
        re.checked_sub(q)?
    } else {
        q.checked_sub(r0)?
    };
    let query = outwards(seq, q, avail.min(MAX_END_REFINE_BP), tail);
    let (near, reach) = (g.abs_diff(site) as usize, query.len() + 32);
    let on_ref = |from: u32, n: usize| outwards(&chr.ref_seq, from as usize, n, tail);
    let spliced = [on_ref(g, near), on_ref(far, reach)].concat();
    let (score, q_len, t_len) = best_prefix(&query, &spliced);
    let gain = score - best_prefix(&query, &on_ref(g, reach)).0;
    if gain < MIN_END_EXON_GAIN || t_len <= near {
        return None;
    }
    Some(EndExon {
        gain,
        intron,
        q: u32::try_from(if tail { q + q_len } else { q - q_len }).ok()?,
        len: u32::try_from(t_len - near).ok()?,
    })
}

/// Add the annotated exon that best continues the clipped `tail` (else head) end of `aln`.
fn add_annotated_end_exon(
    chr: &IndexedChrom,
    seq: &[u8],
    aln: &mut LongReadAlignment,
    tail: bool,
) -> bool {
    let (r0, re) = poly_tail_bounds(seq);
    let (sites, end, clip) = if tail {
        let clip = re.saturating_sub(aln.q_end as usize);
        (&chr.annotated_donors, aln.end, clip)
    } else {
        let clip = (aln.q_start as usize).saturating_sub(r0);
        (&chr.annotated_acceptors, aln.start, clip)
    };
    if clip < MIN_END_CLIP_BP || aln.spans.is_empty() {
        return false;
    }
    let strand = aln.junctions.first().map(|j| j.strand);
    let lo = sites.partition_point(|x| x.0 < end.saturating_sub(END_SITE_BP));
    let mut near: Vec<Intron> = (sites[lo..].iter())
        .take_while(|x| x.0 <= end + END_SITE_BP)
        .filter(|x| strand.is_none_or(|s| s == x.2))
        .copied()
        .collect();
    near.sort_by_key(|x| x.0.abs_diff(end));
    let mut best: Option<EndExon> = None;
    for &intron in near.iter().take(MAX_END_INTRONS) {
        if let Some(e) = score_end_exon(chr, (seq, r0, re), aln, intron, tail)
            && best.as_ref().is_none_or(|b| e.gain > b.gain)
        {
            best = Some(e);
        }
    }
    let Some(e) = best else { return false };
    let (site, far, st) = e.intron;
    let matched = u16::try_from(e.len).unwrap_or(u16::MAX);
    if tail {
        if let Some(last) = aln.spans.last_mut() {
            let start = last.start;
            resize_span(last, start, site);
        }
        (aln.q_end, aln.end) = (e.q, far + e.len);
        aln.spans.push(AlignedSpan::new(far, aln.end, matched));
        let j = CandidateJunction::new(site, far, 0, 0, st);
        aln.junctions.push(j);
    } else {
        let span_end = aln.spans[0].end;
        resize_span(&mut aln.spans[0], site, span_end);
        (aln.q_start, aln.start) = (e.q, far - e.len);
        let sp = AlignedSpan::new(aln.start, far, matched);
        aln.spans.insert(0, sp);
        let j = CandidateJunction::new(far, site, 0, 0, st);
        aln.junctions.insert(0, j);
    }
    true
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::splicing::SpliceStrand;
    use rand::{Rng, SeedableRng};
    use rand_chacha::ChaCha8Rng;

    #[test]
    fn rescue_5p_terminal_skips_negative_expected_read_offset() {
        let chr = IndexedChrom {
            name: "c".into(),
            ref_seq: vec![b'C'; 600],
            annotated_donors: vec![(112, 300, SpliceStrand::Forward)],
            annotated_acceptors: vec![(300, 112, SpliceStrand::Forward)],
            ..IndexedChrom::default()
        };
        let (mut aln, sp) = (LongReadAlignment::default(), AlignedSpan::new(350, 440, 90));
        (aln.q_start, aln.q_end, aln.spans) = (10, 100, vec![sp]);
        rescue_terminal_splices(&chr, &[b'C'; 100], &mut aln);
        assert_eq!(aln.spans.len(), 1);
    }

    /// LR-2: only the first 120 bp of a 1,120 bp overhang continue in the annotated neighbour exon
    /// (the rest belongs to exons further out): the junction is taken, the rest stays clipped, on
    /// both ends. It used to become one 1,120 bp exon full of mismatches.
    #[test]
    fn long_overhang_is_placed_only_as_far_as_it_aligns() {
        let mut rng = ChaCha8Rng::seed_from_u64(2);
        let mut dna =
            |n: usize| -> Vec<u8> { (0..n).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect() };
        let (ref_seq, far5, far3) = (dna(30_000), dna(1_000), dna(1_000));
        let introns = [(5_000, 9_000), (9_400, 15_000)];
        let chr = IndexedChrom {
            annotated_donors: introns.map(|(d, a)| (d, a, SpliceStrand::Forward)).to_vec(),
            annotated_acceptors: introns.map(|(d, a)| (a, d, SpliceStrand::Forward)).to_vec(),
            ..IndexedChrom::default()
        };
        let read = [
            &far5,
            &ref_seq[4_880..5_000],
            &ref_seq[9_000..9_400],
            &ref_seq[15_000..15_120],
            &far3,
        ]
        .map(<[u8]>::to_vec)
        .concat();
        let chr = IndexedChrom { ref_seq, ..chr };
        let mut aln = LongReadAlignment {
            q_start: 1_120,
            q_end: 1_520,
            start: 9_000,
            end: 9_400,
            spans: vec![AlignedSpan::new(9_000, 9_400, 400)],
            ..LongReadAlignment::default()
        };
        rescue_terminal_splices(&chr, &read, &mut aln);
        let j: Vec<_> = aln
            .junctions
            .iter()
            .map(|j| (j.donor_pos, j.acceptor_pos))
            .collect();
        assert_eq!(j, introns);
        for (got, want) in [
            (aln.q_start, 1_000),
            (aln.q_end, 1_640),
            (aln.start, 4_880),
            (aln.end, 15_120),
        ] {
            assert!(got.abs_diff(want) <= 6, "{got} != {want}");
        }
        populate_long_alignment_cigar(&chr.ref_seq, &read, &mut aln);
        assert!(aln.nm <= 6, "NM {}", aln.nm);
    }

    /// Both end exons (45 bp, every 9th base wrong and one base missing: no exact 15-mer, no 36
    /// ungapped bases) are attached; an unrelated clip of the same length stays clipped.
    #[test]
    fn noisy_clipped_end_exons_continue_across_annotated_introns() {
        let mut rng = ChaCha8Rng::seed_from_u64(7);
        let mut dna =
            |n: usize| -> Vec<u8> { (0..n).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect() };
        let (ref_seq, junk) = (dna(20_000), dna(45));
        let introns = [(5_000, 9_000), (9_400, 15_000)];
        let chr = IndexedChrom {
            annotated_donors: introns.map(|(d, a)| (d, a, SpliceStrand::Forward)).to_vec(),
            annotated_acceptors: introns.map(|(d, a)| (a, d, SpliceStrand::Forward)).to_vec(),
            ref_seq,
            ..IndexedChrom::default()
        };
        let noisy = |lo: usize| {
            let mut e = chr.ref_seq[lo..lo + 45].to_vec();
            for i in (4..45).step_by(9) {
                e[i] = if e[i] == b'A' { b'C' } else { b'A' };
            }
            e.remove(20);
            e
        };
        let align = |head: &[u8], tail: &[u8]| {
            let read = [head, &chr.ref_seq[9_000..9_400], tail].concat();
            let q = u32::try_from(head.len()).expect("short");
            let mut aln = LongReadAlignment {
                q_start: q,
                q_end: q + 400,
                start: 9_000,
                end: 9_400,
                spans: vec![AlignedSpan::new(9_000, 9_400, 400)],
                ..LongReadAlignment::default()
            };
            populate_long_alignment_cigar(&chr.ref_seq, &read, &mut aln);
            rescue_clipped_ends(&chr, &read, &mut aln);
            (aln.junctions.iter())
                .map(|j| (j.donor_pos, j.acceptor_pos))
                .collect::<Vec<_>>()
        };
        assert_eq!(align(&noisy(4_955), &noisy(15_000)), introns);
        assert_eq!(align(&junk, &junk), []);
    }
}

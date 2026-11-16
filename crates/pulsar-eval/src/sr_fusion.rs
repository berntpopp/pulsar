//! Opt-in short-read fusion evidence for `pulsar align --pair/--single ... --out-fusions` (#364):
//! split reads (a soft clip `>= MIN_CLIP` bp re-aligned uniquely elsewhere, or an intron
//! `> FAR_BP`) with exact breakpoints, and discordant pairs (breakpoint window only).
//! Only clipped, unmapped-with-anchored-mate, or discordant mates do extra work.

use std::collections::BTreeMap;

use pulsar_core::aligner::{
    AlignConfig, MateAlignment, VariantSplicedIndex, align_tiled_short_read,
};
use pulsar_core::splice_refine::FusionCandidate;
use pulsar_core::splicing::SpliceStrand;
use rayon::prelude::*;

use crate::FastqPair;

/// Shortest soft clip re-aligned: the seeder needs a `k = 21` syncmer in the clip, and `>= 25` bp
/// leaves several k-mer positions for one (a 21-24 bp clip usually has none) while keeping the
/// clip long enough to be unique in a mammalian genome.
pub const MIN_CLIP: usize = 25;
/// Same contig and strand farther apart than this is a fusion, not a splice/circRNA (#364).
pub const FAR_BP: u32 = 200_000;
/// The clip's re-alignment may start at most this many bp past the split (microhomology, mismatches).
const MAX_SPLIT_GAP: usize = 10;

/// One mate placement: `(chrom, start_0b, end_0b, is_rc)`.
pub type MatePlace = (u8, u32, u32, bool);

/// A pair whose uniquely aligned mates are on different contigs, the same strand, or `> FAR_BP` apart.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct DiscordantPair {
    pub frag_idx: usize,
    pub mates: [MatePlace; 2],
}

/// Fusion evidence of a whole run; `splits[..].read_idx` and `frag_idx` index input fragments
/// (pairs first, then singles), and `ids` names every fragment that has evidence.
#[derive(Debug, Clone, Default)]
pub struct SrFusionEvidence {
    pub splits: Vec<FusionCandidate>,
    pub discordant: Vec<DiscordantPair>,
    pub ids: BTreeMap<usize, String>,
    pub contigs: Vec<String>,
    next_frag: usize,
}

type FragEvidence = (Vec<FusionCandidate>, Option<DiscordantPair>);

impl SrFusionEvidence {
    #[must_use]
    pub fn new(index: &VariantSplicedIndex) -> Self {
        let contigs = index.chroms.iter().map(|c| c.name.clone()).collect();
        Self {
            contigs,
            ..Self::default()
        }
    }

    /// Collect the evidence of one chunk (in input order, so the result is thread-count independent).
    pub fn record_chunk(
        &mut self,
        index: &VariantSplicedIndex,
        chunk: &[FastqPair],
        mates: &[(Option<MateAlignment>, Option<MateAlignment>)],
        cfg: &AlignConfig,
    ) {
        let found: Vec<(usize, FragEvidence)> = chunk
            .par_iter()
            .zip(mates.par_iter())
            .enumerate()
            .filter_map(|(i, (p, m))| {
                let ev = fragment_evidence(index, p, (m.0.as_ref(), m.1.as_ref()), cfg);
                (!ev.0.is_empty() || ev.1.is_some()).then_some((i, ev))
            })
            .collect();
        for (i, (splits, disc)) in found {
            let frag_idx = self.next_frag + i;
            self.ids.insert(frag_idx, chunk[i].id.clone());
            self.splits.extend(splits.into_iter().map(|mut c| {
                c.read_idx = frag_idx;
                c
            }));
            self.discordant
                .extend(disc.map(|d| DiscordantPair { frag_idx, ..d }));
        }
        self.next_frag += chunk.len();
    }
}

/// `(ascii, qual)` of mate 1 or 2 (`None` for the single-end sentinel).
fn mate_seq(p: &FastqPair, second: bool) -> Option<(Vec<u8>, &[u8])> {
    let (r, q) = if second {
        (&p.r2, &p.q2)
    } else {
        (&p.r1, &p.q1)
    };
    if r.is_unpaired() {
        return None;
    }
    let long = p
        .long_seqs
        .as_deref()
        .map(|l| if second { &l.1 } else { &l.0 });
    Some((long.map_or_else(|| r.to_ascii(), Clone::clone), q))
}

fn fragment_evidence(
    index: &VariantSplicedIndex,
    p: &FastqPair,
    (m1, m2): (Option<&MateAlignment>, Option<&MateAlignment>),
    cfg: &AlignConfig,
) -> FragEvidence {
    let mut splits = Vec::new();
    for (second, m, other) in [(false, m1, m2), (true, m2, m1)] {
        splits.extend(mate_split(index, p, second, (m, other), cfg));
    }
    let unique = |m: &&MateAlignment| m.nh <= 1;
    let disc = m1.filter(unique).zip(m2.filter(unique)).and_then(|(a, b)| {
        let far = a.start_pos().abs_diff(b.start_pos()) > FAR_BP;
        let place = |m: &MateAlignment| (m.chrom_id, m.start_pos(), m.end_pos(), m.is_rc);
        (a.chrom_id != b.chrom_id || a.is_rc == b.is_rc || far).then(|| DiscordantPair {
            frag_idx: 0,
            mates: [place(a), place(b)],
        })
    });
    (splits, disc)
}

/// Split-read candidates of one mate: a far intron, a long clip, or (unmapped mate whose partner is
/// uniquely placed) a half of the read that aligns with the rest clipped.
fn mate_split(
    index: &VariantSplicedIndex,
    p: &FastqPair,
    second: bool,
    (m, other): (Option<&MateAlignment>, Option<&MateAlignment>),
    cfg: &AlignConfig,
) -> Option<FusionCandidate> {
    if let Some(m) = m {
        if m.nh > 1 {
            return None;
        }
        if let Some(c) = far_intron(m) {
            return Some(c);
        }
        let packed_len = usize::from([p.r1.len, p.r2.len][usize::from(second)]);
        let len = (p.long_seqs.as_deref())
            .map_or(packed_len, |l| [&l.0, &l.1][usize::from(second)].len());
        let (rs, re) = (usize::from(m.r_start), usize::from(m.r_end_u16()));
        if rs < MIN_CLIP && len.saturating_sub(re) < MIN_CLIP {
            return None;
        }
        let (seq, qual) = mate_seq(p, second)?;
        return clip_split(index, &oriented(&seq, qual, m.is_rc), (m, rs, re), cfg);
    }
    other.filter(|o| o.nh <= 1)?;
    let (seq, qual) = mate_seq(p, second)?;
    half_rescue(index, (&seq, qual), cfg)
}

/// An unmapped mate (usually a split near its middle): align each half; a unique hit is the
/// primary part and the remainder of the read its clip.
fn half_rescue(
    index: &VariantSplicedIndex,
    (seq, qual): (&[u8], &[u8]),
    cfg: &AlignConfig,
) -> Option<FusionCandidate> {
    let len = seq.len();
    if len < 2 * MIN_CLIP || qual.len() != len {
        return None;
    }
    [(0, len >> 1), (len >> 1, len)]
        .into_iter()
        .find_map(|(lo, hi)| {
            let h = align_tiled_short_read(index, &seq[lo..hi], &qual[lo..hi], cfg)?;
            if h.nh > 1 {
                return None;
            }
            let off = if h.is_rc { len - hi } else { lo };
            let (rs, re) = (
                usize::from(h.r_start) + off,
                usize::from(h.r_end_u16()) + off,
            );
            clip_split(index, &oriented(seq, qual, h.is_rc), (&h, rs, re), cfg)
        })
}

/// `(seq, qual)` in alignment orientation.
fn oriented(seq: &[u8], qual: &[u8], is_rc: bool) -> (Vec<u8>, Vec<u8>) {
    if !is_rc {
        return (seq.to_vec(), qual.to_vec());
    }
    let comp = |b: &u8| match b {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        _ => b'N',
    };
    (
        seq.iter().rev().map(comp).collect(),
        qual.iter().rev().copied().collect(),
    )
}

/// Junction end: `(chrom, breakpoint_0b, minus)`.
type End = (u8, u32, bool);

/// Re-align the longer clip (`>= MIN_CLIP`) of `m`, which covers `rs..re` of the oriented `o`.
fn clip_split(
    index: &VariantSplicedIndex,
    (seq, qual): &(Vec<u8>, Vec<u8>),
    (m, rs, re): (&MateAlignment, usize, usize),
    cfg: &AlignConfig,
) -> Option<FusionCandidate> {
    let len = seq.len();
    let tail = len.saturating_sub(re) >= rs;
    let (lo, hi) = if tail { (re, len) } else { (0, rs) };
    if hi.saturating_sub(lo) < MIN_CLIP || qual.len() != len {
        return None;
    }
    let s = align_tiled_short_read(index, &seq[lo..hi], &qual[lo..hi], cfg)?;
    if s.nh > 1 || s.mapq() < 20 {
        return None;
    }
    let (clip_len, srs, sre) = (hi - lo, usize::from(s.r_start), usize::from(s.r_end_u16()));
    // Distance of the clip's alignment from the split (the split is at the clip's start for a tail).
    let gap = if tail == s.is_rc {
        clip_len.saturating_sub(sre)
    } else {
        srs
    };
    if gap > MAX_SPLIT_GAP {
        return None;
    }
    let pick =
        |m: &MateAlignment, end_side: bool| [m.start_pos(), m.end_pos()][usize::from(end_side)];
    let (a, b) = if tail {
        (
            (m.chrom_id, m.end_pos(), false),
            (s.chrom_id, pick(&s, s.is_rc), s.is_rc),
        )
    } else {
        (
            (s.chrom_id, pick(&s, !s.is_rc), s.is_rc),
            (m.chrom_id, m.start_pos(), false),
        )
    };
    chimeric(a, b)
}

/// A primary intron longer than [`FAR_BP`] (same contig and strand) is a split read already.
fn far_intron(m: &MateAlignment) -> Option<FusionCandidate> {
    let sp = m.spans_slice();
    sp.windows(2)
        .find(|w| w[1].start.saturating_sub(w[0].end) > FAR_BP)
        .and_then(|w| {
            chimeric(
                (m.chrom_id, w[0].end, false),
                (m.chrom_id, w[1].start, false),
            )
        })
}

/// The candidate for junction `a -> b` when it is not a plain splice (other contig, other strand,
/// or `> FAR_BP` apart), in canonical orientation: the reverse complement `b' -> a'` describes the
/// same junction, so the one with `a` on `+` (then the lower `a`) is kept.
fn chimeric(a: End, b: End) -> Option<FusionCandidate> {
    if a.0 == b.0 && a.2 == b.2 && a.1.abs_diff(b.1) <= FAR_BP {
        return None;
    }
    let flip = ((b.0, b.1, !b.2), (a.0, a.1, !a.2));
    let (a, b) = if (flip.0.2, flip.0.0, flip.0.1) < (a.2, a.0, a.1) {
        flip
    } else {
        (a, b)
    };
    let st = |minus: bool| [SpliceStrand::Forward, SpliceStrand::Reverse][usize::from(minus)];
    Some(FusionCandidate {
        read_idx: 0,
        chrom_a: a.0,
        breakpoint_a_0b: a.1,
        strand_a: st(a.2),
        chrom_b: b.0,
        breakpoint_b_0b: b.1,
        strand_b: st(b.2),
        split_query_offset: 0,
        sa_tag: String::new(),
    })
}

#[cfg(test)]
mod tests {
    use super::chimeric;

    #[test]
    fn junction_and_its_reverse_complement_canonicalize_alike() {
        let (a, b) = ((0, 1300, false), (1, 2000, false));
        let fwd = chimeric(a, b);
        let rev = chimeric((1, 2000, true), (0, 1300, true));
        assert!(fwd.is_some());
        assert_eq!(fwd, rev);
        // Same contig/strand within FAR_BP is a splice, not a fusion; opposite strand is.
        assert!(chimeric((0, 100, false), (0, 5_000, false)).is_none());
        assert!(chimeric((0, 100, false), (0, 5_000, true)).is_some());
    }
}

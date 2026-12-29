//! Opt-in short-read fusion evidence for `pulsar align --pair/--single ... --out-fusions` (#364):
//! split reads (a soft clip `>= MIN_CLIP` bp re-aligned uniquely elsewhere, or an intron
//! `> FAR_BP`) with exact breakpoints, and discordant pairs (breakpoint window only).
//! Only clipped, unmapped-with-anchored-mate, or discordant mates do extra work.

use std::collections::BTreeMap;

use pulsar_core::aligner::{
    AlignConfig, MateAlignment, VariantSplicedIndex, align_tiled_short_read,
};
use pulsar_core::fusion_flank::partner_flanks_similar;
use pulsar_core::splice_refine::FusionCandidate;
use pulsar_core::splicing::{AlignedSpan, SpliceStrand};
use rayon::prelude::*;

use crate::FastqPair;
use crate::fusion_annot::FusionAnnot;

/// Shortest soft clip re-aligned: the seeder needs a `k = 21` syncmer in the clip, and `>= 25` bp
/// leaves several k-mer positions for one (a 21-24 bp clip usually has none) while keeping the
/// clip long enough to be unique in a mammalian genome.
pub const MIN_CLIP: usize = 25;
/// Same contig and strand farther apart than this is a fusion, not a splice/circRNA (#364).
pub const FAR_BP: u32 = 200_000;
/// The clip's re-alignment may start at most this many bp past the split (microhomology, mismatches).
const MAX_SPLIT_GAP: usize = 10;
/// A clipped primary may tie with one other placement (#364): a read split near its middle ties
/// with the alignment of its other half, and a paralogous partner (ribosomal proteins) doubles the
/// primary. The clip itself must still be unique.
const MAX_PRIMARY_NH: u8 = 2;
/// Longest spliced end block treated as a stray anchor by [`junction_bounds`].
const MAX_STRAY_ANCHOR: u32 = 10;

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
    /// GTF genes of the run (set after alignment; empty without `--gtf`).
    pub annot: FusionAnnot,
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
        if m.nh > MAX_PRIMARY_NH {
            return None;
        }
        if let Some(c) = far_intron(m).filter(|_| m.nh <= 1) {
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
    let pick = |m: &MateAlignment, end_side: bool| {
        let (start, end) = junction_bounds(m);
        [start, end][usize::from(end_side)]
    };
    let (a, b) = if tail {
        (
            (m.chrom_id, pick(m, true), false),
            (s.chrom_id, pick(&s, s.is_rc), s.is_rc),
        )
    } else {
        (
            (s.chrom_id, pick(&s, !s.is_rc), s.is_rc),
            (m.chrom_id, pick(m, false), false),
        )
    };
    if partner_flanks_similar(index, a, b) {
        return None;
    }
    chimeric(a, b)
}

/// Genomic `(start, end)` of `m` without a spliced end block of `<= MAX_STRAY_ANCHOR` bp: next to
/// a fusion junction the aligner may splice a few bases into the neighbouring annotated exon
/// (`45S1M2234N104M`); the junction is then at the adjacent block.
fn junction_bounds(m: &MateAlignment) -> (u32, u32) {
    let short = |s: &AlignedSpan| s.end.saturating_sub(s.start) <= MAX_STRAY_ANCHOR;
    let sp = m.spans_slice();
    let start = match sp {
        [first, next, ..] if short(first) => next.start,
        _ => m.start_pos(),
    };
    let end = match sp {
        [.., prev, last] if short(last) => prev.end,
        _ => m.end_pos(),
    };
    (start, end)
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

    #[test]
    fn stray_spliced_anchor_next_to_the_clip_is_not_the_junction() {
        use pulsar_core::aligner::MateAlignment;
        use pulsar_core::realign::RealignTier;
        use pulsar_core::splicing::AlignedSpan;
        let mate = |spans: &[(u32, u32)]| {
            let sp = |&(s, e): &(u32, u32)| AlignedSpan::new(s, e, 0);
            let tier = (0, false, RealignTier::Tier0HammingVcf);
            let mut m = MateAlignment::single_span(tier, (0, 0, 0, 0), (0, 100), sp(&spans[0]));
            for (i, s) in spans.iter().enumerate() {
                m.spans[i] = sp(s);
            }
            m.span_cnt = u8::try_from(spans.len()).unwrap_or(0);
            m
        };
        // 45S1M2234N104M: the 1 bp block is a stray anchor; the junction is at 2235.
        let m = mate(&[(1000, 1001), (3235, 3339)]);
        assert_eq!(super::junction_bounds(&m), (3235, 3339));
        // 4 bp at the end and 9-10 bp stray blocks are trimmed; an 11 bp real block is kept.
        let m = mate(&[(1000, 1009), (2000, 2100), (5000, 5004)]);
        assert_eq!(super::junction_bounds(&m), (2000, 2100));
        let m = mate(&[(1000, 1010), (2000, 2100), (5000, 5010)]);
        assert_eq!(super::junction_bounds(&m), (2000, 2100));
        let m = mate(&[(1000, 1011), (2000, 2100), (5000, 5004)]);
        assert_eq!(super::junction_bounds(&m), (1000, 2100));
        // A single block is never trimmed.
        assert_eq!(super::junction_bounds(&mate(&[(10, 14)])), (10, 14));
    }
}

//! Joining two tiles that disagree about an indel.

use super::tiled::query_bases;
use pulsar_core::aligner::MateAlignment;
use pulsar_core::realign::{RealignTier, merge_tiled_mate_alignments};
use pulsar_core::splicing::AlignedSpan;

/// One block from `start`, tile offsets `0..192`, with one indel (`r_pos`, `delta`).
fn tile_with_indel(start: u32, (r_pos, delta): (u8, i8)) -> MateAlignment {
    let end = (start + 192).strict_add_signed(i32::from(delta));
    let mut m = MateAlignment::single_span(
        (0, false, RealignTier::Tier1AMicroWfa),
        (1, delta.unsigned_abs(), 0, 0),
        (0, 192),
        AlignedSpan::new(start, end, 192),
    );
    m.push_indel(r_pos, delta);
    m
}

/// Two tiles that place one deletion on either side of the cut in the middle of their overlap: the
/// middle cut keeps neither, the fallback takes the placement of the later tile.
#[test]
fn an_indel_placed_on_both_sides_of_the_cut_is_kept_once() {
    let lo = tile_with_indel(1_000, (130, 3));
    let hi = tile_with_indel(1_058, (62, 3)); // read offset 120, the cut is 125
    let m = merge_tiled_mate_alignments(lo, (58, &hi)).unwrap();
    let (inds, n) = m.indels_u16();
    assert_eq!(inds[..n], [(120, 3)]);
    assert_eq!((m.spans[0].end, m.r_end_u16()), (1_253, 250));
    assert_eq!(query_bases(&m), 250);
}

/// Tiles that disagree about an indel near their ends: the one that reads further defines the end of
/// the alignment, and one that reads no further adds nothing.
#[test]
fn the_tile_that_reads_further_defines_the_end() {
    let lo = tile_with_indel(1_000, (152, 3));
    let hi = tile_with_indel(1_008, (144, -7));
    let m = merge_tiled_mate_alignments(lo, (8, &hi)).unwrap();
    let (inds, n) = m.indels_u16();
    assert_eq!(inds[..n], [(152, -7)]);
    assert_eq!((m.spans[0].end, m.r_end_u16()), (1_193, 200));
    assert_eq!(query_bases(&m), 200);

    let mut inner = MateAlignment::single_span(
        (0, false, RealignTier::Tier0HammingVcf),
        (0, 0, 0, 0),
        (0, 133),
        AlignedSpan::new(1_008, 1_141, 133),
    );
    assert!(merge_tiled_mate_alignments(lo, (8, &inner)).is_none());
    inner.r_end = 192;
    inner.spans[0].end = 1_200;
    assert!(merge_tiled_mate_alignments(lo, (8, &inner)).is_some());
}

//! Tiled alignment of `> 192` bp short reads (`PE250`, `PE300`, `<= 512` bp): split into packed
//! tiles, align each, stitch them, and recount the stitched read's edits.
use crate::aligner::{
    AlignConfig, MAX_MATE_JUNCS, MAX_MATE_SPANS, MateAlignment, VariantSplicedIndex,
    align_pair_mates, is_acgt,
};
use crate::seq::{MAX_PACKED_READ_LEN, PackedRead2Bit, SYNCMER_K};
use crate::splicing::AlignedSpan;

/// Split an arbitrary-length read (`PE250`, `PE300`, `AVITI`, `Ultima 400 bp`) into overlapping
/// `<= 192`-bp [`PackedRead2Bit`] tiles with `SYNCMER_K` (`21 bp`) overlap (`#38`).
#[must_use]
pub fn split_into_packed_tiles(seq: &[u8], qual: &[u8]) -> Vec<(usize, PackedRead2Bit)> {
    if seq.is_empty() {
        return vec![(0, PackedRead2Bit::from_ascii(&[], &[]))];
    }
    if seq.len() <= MAX_PACKED_READ_LEN {
        return vec![(0, PackedRead2Bit::from_ascii(seq, qual))];
    }
    let stride = MAX_PACKED_READ_LEN - SYNCMER_K;
    let mut tiles = Vec::with_capacity(seq.len().div_ceil(stride));
    let mut start = 0usize;
    while start < seq.len() {
        let end = (start + MAX_PACKED_READ_LEN).min(seq.len());
        let q_slice = qual.get(start..end.min(qual.len())).unwrap_or(&[]);
        tiles.push((start, PackedRead2Bit::from_ascii(&seq[start..end], q_slice)));
        if end == seq.len() {
            break;
        }
        start = (start + stride).min(seq.len() - MAX_PACKED_READ_LEN);
    }
    tiles
}

/// Merge the next colinear tile `hi`, whose first aligned base is read offset `hi_rs`, onto the
/// stitched prefix `lo` (`#38`). `hi` keeps tile-local `r_start`, `r_end` and indel offsets: a
/// tile of a `> 447` bp read starts past offset 255, which the `u8` `r_start` cannot hold.
///
/// `None` when the two do not overlap on one strand and locus in read order, need more than two
/// inline indels, or cannot be joined with `spans - indels == aligned read bases`.
/// Edit counts, junction anchors, `matched_bases`, and `soft_clipped` are left for
/// [`align_tiled_short_read`] to recount on the stitched read.
#[must_use]
pub fn merge_tiled_mate_alignments(
    mut lo: MateAlignment,
    (hi_rs, hi): (u16, &MateAlignment),
) -> Option<MateAlignment> {
    if (lo.chrom_id, lo.is_rc) != (hi.chrom_id, hi.is_rc)
        || lo.span_cnt == 0
        || hi.span_cnt == 0
        || lo.start_pos() > hi.start_pos()
    {
        return None;
    }
    let (lo_n, hi_n) = (usize::from(lo.span_cnt), usize::from(hi.span_cnt));
    let hi_first = hi.spans[0];
    let lo_idx = (0..lo_n).rev().find(|&i| {
        let sp = lo.spans[i];
        hi_first.start <= sp.end.saturating_add(4) && hi_first.end >= sp.start
    })?;
    // A spliced `hi` owns the donor end (`lo` may overhang 1-2 bp).
    let lo_end = if hi_n > 1 { 0 } else { lo.spans[lo_idx].end };
    let join_end = lo_end.max(hi_first.end);
    let (inds, n_ind) = stitched_indels(&lo, (hi_rs, hi), (lo_idx, join_end))?;
    lo.spans[lo_idx].end = join_end;
    #[expect(clippy::cast_possible_truncation, reason = "lo_idx < MAX_MATE_SPANS")]
    {
        (lo.span_cnt, lo.junc_cnt) = ((lo_idx + 1) as u8, lo.junc_cnt.min(lo_idx as u8));
    }
    for &sp in &hi.spans[1..hi_n] {
        let idx = usize::from(lo.span_cnt);
        if idx < MAX_MATE_SPANS {
            (lo.spans[idx], lo.span_cnt) = (sp, lo.span_cnt + 1);
        }
    }
    for &jn in hi.junctions_slice() {
        let j_cnt = usize::from(lo.junc_cnt);
        if j_cnt < MAX_MATE_JUNCS
            && !lo.junctions[..j_cnt]
                .iter()
                .any(|x| x.donor_pos == jn.donor_pos && x.acceptor_pos == jn.acceptor_pos)
        {
            (lo.junctions[j_cnt], lo.junc_cnt) = (jn, lo.junc_cnt + 1);
        }
    }
    set_read_indels(&mut lo, &inds[..n_ind]);
    // Tiles keep one haplotype only when they agree (or one is untagged).
    (lo.hp, lo.ps) = match ((lo.hp, lo.ps), (hi.hp, hi.ps)) {
        (a, (0, _)) => a,
        ((0, _), b) => b,
        (a, b) if a == b => a,
        _ => (0, 0),
    };
    Some(lo)
}

/// `lo` extended by `hi`. A tile that starts a few bases before a junction may have them on another
/// exon than `lo` (they fit both); if the two do not join, `hi` is tried without its leading blocks,
/// as long as `lo` covers their bases. `lo` alone if nothing joins.
fn stitch(lo: MateAlignment, hi: (u16, MateAlignment)) -> MateAlignment {
    let mut next = Some(hi);
    while let Some((rs, m)) = next.filter(|x| x.0 <= lo.span_read_end()) {
        if let Some(joined) = merge_tiled_mate_alignments(lo, (rs, &m)) {
            return joined;
        }
        next = without_first_block(rs, m);
    }
    lo
}

/// `m`, whose first base has read offset `rs`, without its first block and the indels in it.
fn without_first_block(rs: u16, mut m: MateAlignment) -> Option<(u16, MateAlignment)> {
    let (blocks, juncs) = (usize::from(m.span_cnt), usize::from(m.junc_cnt));
    if blocks < 2 || juncs == 0 {
        return None;
    }
    let (inds, n) = m.indels_u16();
    let mut bp = i64::from(m.spans[0].end) - i64::from(m.spans[0].start);
    let mut in_block = 0;
    while in_block < n
        && i64::from(inds[in_block].0)
            < i64::from(m.r_start) + bp - i64::from(inds[in_block].1.max(0))
    {
        bp -= i64::from(inds[in_block].1);
        in_block += 1;
    }
    let bp = u8::try_from(bp).ok()?;
    m.clear_indels();
    m.spans[..blocks].rotate_left(1);
    m.spans[blocks - 1] = AlignedSpan::new(0, 0, 0);
    m.junctions[..juncs].rotate_left(1);
    (m.span_cnt, m.junc_cnt) = (m.span_cnt - 1, m.junc_cnt - 1);
    m.r_start = m.r_start.checked_add(bp)?;
    set_read_indels(&mut m, &inds[in_block..n]);
    Some((rs.checked_add(u16::from(bp))?, m))
}

type InlineIndels = ([(u16, i8); 2], usize);

/// Indels (read offsets) of `lo` joined to `hi` at `lo.spans[lo_idx]`, which then ends at
/// `join_end`. Overlap indels go to the tile they are more interior to (tile edges misplace
/// indels); when both tiles report one indel on either side of that cut, or neither keeps it, the
/// whole overlap goes to `hi`, then to `lo`. Every accepted choice satisfies
/// `spans - indels == aligned read bases`, so no base after the join leaves its diagonal.
fn stitched_indels(
    lo: &MateAlignment,
    (hi_rs, hi): (u16, &MateAlignment),
    (lo_idx, join_end): (usize, u32),
) -> Option<InlineIndels> {
    let bp = |s: &[AlignedSpan]| -> i64 {
        s.iter()
            .map(|sp| i64::from(sp.end) - i64::from(sp.start))
            .sum()
    };
    let hi_read_bp = i64::from(hi.span_read_end()) - i64::from(hi.r_start);
    let read_bp = i64::from(hi_rs) + hi_read_bp - i64::from(lo.r_start) + i64::from(join_end)
        - i64::from(hi.spans[0].end);
    let ref_bp = bp(&lo.spans[..lo_idx]) + i64::from(join_end) - i64::from(lo.spans[lo_idx].start)
        + bp(&hi.spans_slice()[1..]);
    let ((lo_inds, lo_k), (hi_inds, hi_k)) = (lo.indels_u16(), hi.indels_u16());
    let (lo_read_end, hi_off) = (lo.span_read_end(), hi_rs - u16::from(hi.r_start));
    let pick = |cut: u16| -> (InlineIndels, usize, i64) {
        let lo_part = lo_inds[..lo_k].iter().copied().filter(|x| x.0 < cut);
        let hi_part = hi_inds[..hi_k].iter().map(|x| (x.0 + hi_off, x.1));
        let (mut out, mut n, mut sum) = ([(0u16, 0i8); 2], 0usize, 0i64);
        for ind in lo_part.chain(hi_part.filter(|x| x.0 >= cut)) {
            if let Some(slot) = out.get_mut(n) {
                *slot = ind;
            }
            (n, sum) = (n + 1, sum + i64::from(ind.1));
        }
        ((out, n.min(2)), n, sum)
    };
    let mid = u16::midpoint(hi_rs, lo_read_end);
    if pick(mid).1 > 2 {
        return None; // a mate holds two inline indels; the caller keeps `lo`
    }
    [mid, hi_rs, lo_read_end].into_iter().find_map(|cut| {
        let (inds, n, sum) = pick(cut);
        (n <= 2 && ref_bp - sum == read_bp).then_some(inds)
    })
}

/// Replace the inline indels of `m` (its `r_start` and `inds` are read offsets) and refresh
/// `r_end`. A second indel, or one at offset `>= 255`, takes the 6th span slot; indels of a
/// dropped span go with it (an indel stays only with an aligned base behind it).
fn set_read_indels(m: &mut MateAlignment, inds: &[(u16, i8)]) {
    m.clear_indels();
    if inds.len() > 1 || inds.iter().any(|x| x.0 >= u16::from(u8::MAX)) {
        m.ensure_spare_span_slot();
    }
    for &(r_pos, delta) in inds {
        let mut next = *m;
        next.push_indel_u16(r_pos, delta);
        let inserted = if delta < 0 {
            u16::from(delta.unsigned_abs())
        } else {
            0
        };
        if r_pos + inserted < next.span_read_end() {
            *m = next;
        }
    }
    m.r_end = u8::try_from(m.span_read_end()).unwrap_or(u8::MAX);
}

/// First tile of a stitched read, moved to read offsets.
// ponytail: u8 `r_start`; a read whose first mapped base lies past 255 stays unmapped.
fn leading_tile(rs: u16, mut m: MateAlignment) -> Option<MateAlignment> {
    let (off, (mut inds, n)) = (rs - u16::from(m.r_start), m.indels_u16());
    m.r_start = u8::try_from(rs).ok()?;
    inds[..n].iter_mut().for_each(|x| x.0 += off);
    set_read_indels(&mut m, &inds[..n]);
    Some(m)
}

/// Align an arbitrary-length short/medium read (`PE250`, `PE300`, `Ultima 400 bp`, up to 65 kb)
/// against [`VariantSplicedIndex`] by tiling reads `> 192 bp` and stitching spans (`#38`).
#[must_use]
pub fn align_tiled_short_read(
    index: &VariantSplicedIndex,
    seq: &[u8],
    qual: &[u8],
    cfg: &AlignConfig,
) -> Option<MateAlignment> {
    let empty = PackedRead2Bit::from_ascii(&[], &[]);
    let mut tiles: Vec<(u16, MateAlignment)> = Vec::new();
    for (tile_start, tile) in split_into_packed_tiles(seq, qual) {
        if let Some(m) = align_pair_mates(index, &tile, &empty, cfg).0 {
            let tile_end = tile_start + usize::from(tile.len);
            let r_off = if m.is_rc {
                seq.len().saturating_sub(tile_end)
            } else {
                tile_start
            };
            // Tile-local offsets are `<= 255`: every read offset of a kept tile fits in `u16`.
            if let Some(off) = u16::try_from(r_off).ok().filter(|o| *o <= u16::MAX - 255) {
                tiles.push((off + u16::from(m.r_start), m));
            }
        }
    }
    // Stitch 5'->3' in alignment orientation so only a leading tile needs `r_start <= 255`.
    tiles.sort_by_key(|&(rs, _)| rs);
    let mut stitched: Option<MateAlignment> = None;
    for &(rs, m) in &tiles {
        stitched = match stitched {
            None => leading_tile(rs, m),
            Some(prev) => Some(stitch(prev, (rs, m))),
        };
    }
    let m = stitched.as_mut()?;
    debug_assert!(
        usize::from(m.r_end_u16()) <= seq.len(),
        "stitched past read end"
    );
    let clip = usize::from(m.r_start) + seq.len().saturating_sub(usize::from(m.r_end_u16()));
    m.soft_clipped = u8::try_from(clip).unwrap_or(u8::MAX);
    if tiles.len() > 1 {
        recount_tiled_edits(index, seq, qual, m);
    }
    stitched
}

/// Exact edits of a stitched alignment against the dual-allele reference: per-span read bases
/// (`matched_bases`, the `AlignedSpan::q_len` cursor of variant/ASE callers), junction anchors,
/// `core_edits` (substitutions + indel bp), `alt_matches`, and `edit_distance`
/// plus the soft-clip penalty `1 + clip_hq / 4` of single-tile scoring.
fn recount_tiled_edits(
    index: &VariantSplicedIndex,
    seq: &[u8],
    qual: &[u8],
    m: &mut MateAlignment,
) {
    let Some(chr) = index.chroms.get(usize::from(m.chrom_id)) else {
        return;
    };
    let (len, rd) = (seq.len(), *m);
    let at = |q: usize| if rd.is_rc { len - 1 - q } else { q };
    let base = |q: usize| match (rd.is_rc, seq[at(q)].to_ascii_uppercase()) {
        (true, b) => b"TGCAN"[b"ACGT".iter().position(|&c| c == b).unwrap_or(4)],
        (false, b) => b,
    };
    let (mut gf, mut subs, mut alts, mut free) = (usize::from(m.r_start), 0u32, 0u32, 0u32);
    for (sp, out) in rd.spans_slice().iter().zip(&mut m.spans) {
        let mut q_first = None;
        for g in sp.start as usize..sp.end as usize {
            let q = rd.read_offset_past_indels(gf).filter(|&q| q < len);
            gf += 1;
            if let Some(q) = q {
                let q0 = *q_first.get_or_insert(q);
                out.matched_bases = u16::try_from(q + 1 - q0).unwrap_or(u16::MAX);
            }
            // Phased H2 ALT (and soft-masked reference) bases are lower case.
            let up = |b: Option<u8>| b.map_or(b'N', |c| c.to_ascii_uppercase());
            let (rb, ab, qb) = (
                up(chr.ref_seq.get(g).copied()),
                up(chr.alt_base_at(g)),
                q.map_or(0, base),
            );
            let p = u32::try_from(g).unwrap_or(u32::MAX);
            let is_alt2 = (chr.alt2_bases.binary_search_by_key(&p, |s| s.0))
                .is_ok_and(|i| up(Some(chr.alt2_bases[i].1)) == qb);
            let hit = q.is_some() && is_acgt(rb) && (qb == rb || qb == ab || is_alt2);
            subs += u32::from(!hit && q.is_some());
            // As in `finish_mate`: a `1/1` ALT or the second ALT of a `1/2` site is a core edit
            // (`NM`) without a penalty, not an ASE ALT hit.
            let core = hit && qb != rb && (is_alt2 || chr.hom_alt_snps.binary_search(&p).is_ok());
            alts += u32::from(hit && qb != rb && !core);
            free += u32::from(core);
        }
    }
    let (s_cnt, j_cnt) = (usize::from(m.span_cnt), usize::from(m.junc_cnt));
    crate::aligner_long_cigar::sync_junction_anchors(&m.spans[..s_cnt], &mut m.junctions[..j_cnt]);
    m.sync_block_read_bases(len); // a block may start with an insertion
    let (inds, n_ind) = rd.indels_u16();
    let indel_bp: u32 = inds[..n_ind]
        .iter()
        .map(|&(_, d)| u32::from(d.unsigned_abs()))
        .sum();
    m.core_edits = u8::try_from(subs + indel_bp + free).unwrap_or(u8::MAX);
    m.alt_matches = u8::try_from(alts).unwrap_or(u8::MAX);
    // Clipped bases set in `PackedRead2Bit::hq_mask`: ACGT with Phred >= 3 (`'$'`).
    let hq = (0..usize::from(m.r_start)).chain(usize::from(m.r_end_u16()).min(len)..len);
    let hq = hq.filter(|&q| is_acgt(seq[at(q)]) && qual.get(at(q)).is_none_or(|&c| c >= b'$'));
    let pen = if m.soft_clipped == 0 {
        0
    } else {
        1 + (hq.count() >> 2)
    };
    m.edit_distance =
        u8::try_from(subs + indel_bp + u32::try_from(pen).unwrap_or(u32::MAX)).unwrap_or(u8::MAX);
}

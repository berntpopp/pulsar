//! Tiled alignment of `> 192` bp short reads (`PE250`, `PE300`, `<= 512` bp): split into packed
//! tiles, align each, stitch them, and recount the stitched read's edits.
use crate::aligner::{
    AlignConfig, MAX_MATE_JUNCS, MAX_MATE_SPANS, MateAlignment, VariantSplicedIndex,
    align_pair_mates, is_acgt,
};
use crate::seq::{MAX_PACKED_READ_LEN, PackedRead2Bit, SYNCMER_K};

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

/// Merge two colinear/overlapping tile [`MateAlignment`]s on the same chromosome and strand (`#38`).
/// Edit counts, junction anchors, `matched_bases`, and `soft_clipped` are left for
/// [`align_tiled_short_read`] to recount on the stitched read.
#[must_use]
pub fn merge_tiled_mate_alignments(a: MateAlignment, b: MateAlignment) -> Option<MateAlignment> {
    if a.chrom_id != b.chrom_id || a.is_rc != b.is_rc || a.span_cnt == 0 || b.span_cnt == 0 {
        return None;
    }
    let (mut lo, hi) = if a.start_pos() <= b.start_pos() {
        (a, b)
    } else {
        (b, a)
    };
    let (lo_n, hi_n) = (usize::from(lo.span_cnt), usize::from(hi.span_cnt));
    let hi_first = hi.spans[0];
    let lo_idx = (0..lo_n).rev().find(|&i| {
        let sp = lo.spans[i];
        hi_first.start <= sp.end.saturating_add(4) && hi_first.end >= sp.start
    })?;
    let (lo_inds, hi_inds) = (lo.indels_u16(), hi.indels_u16());
    // Overlap indels go to the tile they are more interior to (tile edges misplace indels).
    let cut = u16::midpoint(u16::from(hi.r_start), lo.span_read_end());
    let n_kept = lo_inds.0[..lo_inds.1].iter().filter(|x| x.0 < cut).count()
        + hi_inds.0[..hi_inds.1].iter().filter(|x| x.0 >= cut).count();
    if n_kept > 2 {
        return None; // a mate holds two inline indels; the caller keeps `lo`
    }
    // A spliced `hi` owns the donor end (`lo` may overhang 1-2 bp).
    let sp = &mut lo.spans[lo_idx];
    sp.end = if hi_n > 1 { 0 } else { sp.end }.max(hi_first.end);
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
    merge_tiled_indels_and_metrics(&mut lo, &hi, lo_inds, hi_inds, cut);
    Some(lo)
}

fn merge_tiled_indels_and_metrics(
    lo: &mut MateAlignment,
    hi: &MateAlignment,
    (lo_inds, lo_ind_n): ([(u16, i8); 2], usize),
    (hi_inds, hi_ind_n): ([(u16, i8); 2], usize),
    cut: u16,
) {
    lo.clear_indels();
    for &(r_pos, delta) in &lo_inds[..lo_ind_n] {
        if r_pos < cut {
            lo.push_indel_u16(r_pos, delta);
        }
    }
    for &(r_pos, delta) in &hi_inds[..hi_ind_n] {
        if r_pos >= cut {
            lo.push_indel_u16(r_pos, delta);
        }
    }
    lo.r_end = u8::try_from(lo.span_read_end()).unwrap_or(u8::MAX);
    // Tiles keep one haplotype only when they agree (or one is untagged).
    (lo.hp, lo.ps) = match ((lo.hp, lo.ps), (hi.hp, hi.ps)) {
        (a, (0, _)) => a,
        ((0, _), b) => b,
        (a, b) if a == b => a,
        _ => (0, 0),
    };
}

fn shift_mate_indels(m: &mut MateAlignment, r_off: usize) {
    if r_off == 0 || m.indel_delta == 0 {
        return;
    }
    let (inds, n) = m.indels_u16();
    m.clear_indels();
    for &(r_pos, delta) in &inds[..n] {
        if let Ok(shifted) = u16::try_from(usize::from(r_pos) + r_off) {
            m.push_indel_u16(shifted, delta);
        }
    }
}

/// Align an arbitrary-length short/medium read (`<= 512 bp`, `PE250`, `PE300`, `Ultima 400 bp`)
/// against [`VariantSplicedIndex`] by tiling reads `> 192 bp` and stitching spans (`#38`).
#[must_use]
pub fn align_tiled_short_read(
    index: &VariantSplicedIndex,
    seq: &[u8],
    qual: &[u8],
    cfg: &AlignConfig,
) -> Option<MateAlignment> {
    let empty = PackedRead2Bit::from_ascii(&[], &[]);
    let mut tiles: Vec<(usize, MateAlignment)> = Vec::new();
    for (tile_start, tile) in split_into_packed_tiles(seq, qual) {
        if let Some(mut m) = align_pair_mates(index, &tile, &empty, cfg).0 {
            let tile_end = tile_start + usize::from(tile.len);
            let r_off = if m.is_rc {
                seq.len().saturating_sub(tile_end)
            } else {
                tile_start
            };
            shift_mate_indels(&mut m, r_off);
            tiles.push((usize::from(m.r_start) + r_off, m));
        }
    }
    // Stitch 5'->3' in alignment orientation so only a leading tile needs `r_start <= 255`.
    tiles.sort_by_key(|&(rs, _)| rs);
    let mut stitched: Option<MateAlignment> = None;
    for &(rs, mut m) in &tiles {
        // ponytail: u8 `r_start`; a read whose first mapped base lies past 255 stays unmapped.
        m.r_start = match (u8::try_from(rs), stitched) {
            (Ok(v), _) => v,
            (Err(_), Some(_)) => u8::MAX,
            (Err(_), None) => continue,
        };
        m.r_end = u8::try_from(m.span_read_end()).unwrap_or(u8::MAX);
        stitched = match stitched {
            None => Some(m),
            Some(prev) => merge_tiled_mate_alignments(prev, m).or(Some(prev)),
        };
    }
    let m = stitched.as_mut()?;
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
    let (mut gf, mut subs, mut alts, mut homs) = (usize::from(m.r_start), 0u32, 0u32, 0u32);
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
            let hit = q.is_some() && is_acgt(rb) && (qb == rb || qb == ab);
            subs += u32::from(!hit && q.is_some());
            // As in `tag_mate_haplotype`: a `1/1` ALT match is a core edit, not an ASE ALT hit.
            let hom = hit
                && qb != rb
                && u32::try_from(g).is_ok_and(|p| chr.hom_alt_snps.binary_search(&p).is_ok());
            alts += u32::from(hit && qb != rb && !hom);
            homs += u32::from(hom);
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
    m.core_edits = u8::try_from(subs + indel_bp + homs).unwrap_or(u8::MAX);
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

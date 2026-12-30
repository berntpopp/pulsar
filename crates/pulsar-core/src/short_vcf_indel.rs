//! Short-read CIGAR indel extraction with Tan et al. (2015) VCF left-normalization (`#380`)
//! and non-destructive `FILTER=RNA_EDIT` annotation for APOBEC / ADAR editing sites (`#382`).

use crate::aligner::{IndexedChrom, MateAlignment};
use crate::seq::{MAX_PACKED_READ_LEN, PackedRead2Bit};
use crate::short_vcf::{GenotypeCall, ShortVcfConfig, ShortVcfRecord};
use crate::short_vcf_genotype::compute_diploid_genotype_likelihoods;
use crate::short_vcf_span::{Carriers, MateEvidence, TrustedSpans};
use crate::splicing::AlignedSpan;
use crate::stats::exact_beta_binomial_two_sided_p;

/// Maximum short-read CIGAR indel length emitted in `--out-vcf`.
pub(crate) const MAX_SR_INDEL_LEN: usize = 15;
/// Minimum distance (bp) from aligned read ends to avoid soft-clip boundary indel artifacts.
pub(crate) const INDEL_END_MARGIN: usize = 4;
/// A clip this long has at least 5 bases behind the longest reported insertion.
const MIN_ALLELE_CLIP: usize = MAX_SR_INDEL_LEN + 5;
/// Minimum anchor and clean-flank length (bp) on both sides of a GTF junction to relax
/// `sj_margin` to `1` for non-`3n` deletions (`#407`, `#421`).
const MIN_ADJ_INDEL_FLANK: u16 = 15;
/// Minimum soft-clip length (bp) and adjacent margin (bp) for clipped-end SNV tracking (`#407`).
pub(crate) const CLIP_END_MIN_CLIP: usize = 3;
pub(crate) const CLIP_END_MARGIN: usize = 8;
/// Clustered same-strand ADAR hyper-editing: every member of a run of `>= 3` calls within 100 bp.
const ADAR_CLUSTER_WINDOW: u32 = 100;
const ADAR_CLUSTER_MIN: usize = 3;

#[inline]
pub(crate) fn is_near_sj(
    mate: &MateAlignment,
    span_ctx: (usize, usize, AlignedSpan),
    g_pos: u32,
    margin: u32,
) -> bool {
    is_interval_near_sj(mate, span_ctx, (g_pos, g_pos), margin)
}

#[inline]
pub(crate) fn is_interval_near_sj(
    mate: &MateAlignment,
    (s_idx, n_spans, sp): (usize, usize, AlignedSpan),
    (g_pos, g_end): (u32, u32),
    margin: u32,
) -> bool {
    let near = |b: u32| g_pos < b.saturating_add(margin) && g_end.saturating_add(margin) > b;
    margin > 0
        && (n_spans > 1 || mate.junc_cnt > 0)
        && ((s_idx > 0 && g_pos < sp.start.saturating_add(margin))
            || (s_idx + 1 < n_spans && g_end.saturating_add(margin) > sp.end)
            || mate
                .junctions_slice()
                .iter()
                .any(|j| near(j.donor_pos) || near(j.acceptor_pos)))
}

#[inline]
#[expect(clippy::cast_possible_truncation, reason = "2-bit base index in 0..4")]
pub(crate) fn extract_hq_base(
    oriented: &PackedRead2Bit,
    qual: &[u8],
    (r_pos, read_len, is_rc): (usize, usize, bool),
    min_base_qual: u8,
) -> Option<(u8, u8)> {
    let (w, b) = (r_pos >> 6, r_pos & 63);
    if ((oriented.n_mask[w] >> b) & 1) != 0 {
        return None;
    }
    let phred = if qual.len() == read_len {
        let q = qual[if is_rc { read_len - 1 - r_pos } else { r_pos }];
        q.saturating_sub(if q >= 33 { 33 } else { 0 })
    } else {
        u8::from(((oriented.hq_mask[w] >> b) & 1) != 0) * 37
    };
    let bits = (((oriented.seq_hi[w] >> b) & 1) << 1) | ((oriented.seq_lo[w] >> b) & 1);
    (phred >= min_base_qual).then_some((bits as u8, phred))
}

/// Left-normalized short-read indel key `(chrom_id, pos_0b, ref_allele, alt_allele)`.
pub(crate) type SrIndelKey = (u8, u32, Vec<u8>, Vec<u8>);

/// The gaps of one mate.
#[derive(Debug, Default, Clone, PartialEq, Eq)]
pub(crate) struct MateIndels {
    /// Each with the first base of its exon, if a junction before it lies after the anchor.
    pub keys: Vec<(SrIndelKey, Option<u32>)>,
    /// Genomic `[start, end)` of gaps of a callable length that give no key: near a read end or a
    /// junction, or with a low-quality inserted base. A longer gap is another allele.
    pub unresolved: Vec<(u32, u32)>,
    /// Whether the clips at the genomic start and end are [`is_other_allele`].
    pub clipped: [bool; 2],
    /// Genomic bounds `(lo, hi)` of bases within [`CLIP_END_MARGIN`] of a `>= CLIP_END_MIN_CLIP`
    /// soft clip (`p < lo || hi.is_some_and(|h| p >= h)`).
    pub clip_ends: (u32, Option<u32>),
}

/// Tan et al. (2015) parsimony VCF left-normalization of an indel against `ref_seq`.
#[must_use]
pub(crate) fn left_normalize_indel(
    ref_seq: &[u8],
    mut pos: usize,
    mut ref_a: Vec<u8>,
    mut alt_a: Vec<u8>,
) -> Option<(u32, Vec<u8>, Vec<u8>)> {
    if ref_a.is_empty() || alt_a.is_empty() || ref_a == alt_a {
        return None;
    }
    loop {
        while !ref_a.is_empty() && !alt_a.is_empty() && ref_a.last() == alt_a.last() {
            ref_a.pop();
            alt_a.pop();
        }
        if ref_a.is_empty() || alt_a.is_empty() {
            pos = pos.checked_sub(1)?;
            let b = ref_seq.get(pos)?.to_ascii_uppercase();
            if !matches!(b, b'A' | b'C' | b'G' | b'T') {
                return None;
            }
            ref_a.insert(0, b);
            alt_a.insert(0, b);
        } else {
            break;
        }
    }
    let mut pref = 0usize;
    while ref_a.len() - pref >= 2 && alt_a.len() - pref >= 2 && ref_a[pref] == alt_a[pref] {
        pref += 1;
    }
    ref_a.drain(..pref);
    alt_a.drain(..pref);
    pos += pref;
    Some((u32::try_from(pos).ok()?, ref_a, alt_a))
}

/// Whether a clip shows a haplotype unexplained by any reported indel (`1` in `8` mismatches).
fn is_other_allele<'a>(
    clip: impl ExactSizeIterator<Item = Option<u8>>,
    reference: impl Fn(isize) -> Option<&'a u8>,
) -> bool {
    if clip.len() < MIN_ALLELE_CLIP {
        return false;
    }
    let clip: Vec<(isize, u8)> = (0isize..)
        .zip(clip)
        .filter_map(|(i, b)| Some((i, b?)))
        .collect();
    let explains = |shift: isize| {
        let behind = clip.iter().filter(|b| b.0 >= -shift);
        let (n, odd) = behind.fold((0usize, 0usize), |(n, odd), &(i, b)| {
            let same = reference(i + shift).is_some_and(|r| r.eq_ignore_ascii_case(&b));
            (n + 1, odd + usize::from(!same))
        });
        odd * 8 <= n
    };
    let max = MAX_SR_INDEL_LEN.cast_signed();
    clip.len() >= MIN_ALLELE_CLIP && !(-max..=max).any(explains)
}

/// Whether the parts of the read before and after its aligned `[r_start, r_end)` are
/// [`is_other_allele`].
fn other_allele_clips(
    chr: &IndexedChrom,
    mate: &MateAlignment,
    (oriented, qual): (&PackedRead2Bit, &[u8]),
    (r_start, r_end): (usize, usize),
    cfg: &ShortVcfConfig,
) -> [bool; 2] {
    let read_len = usize::from(oriented.len).min(MAX_PACKED_READ_LEN);
    let hq = |i: usize| {
        let bq = extract_hq_base(oriented, qual, (i, read_len, mate.is_rc), cfg.min_base_qual);
        bq.map(|(b, _)| b"ACGT"[usize::from(b)])
    };
    let spans = mate.spans_slice();
    let (Some(first), Some(last)) = (spans.first(), spans.last()) else {
        return [false; 2];
    };
    let before = first.start.checked_sub(1);
    [
        is_other_allele((0..r_start).rev().map(hq), |i| {
            chr.ref_seq.get((before? as usize).checked_add_signed(-i)?)
        }),
        is_other_allele((r_end..read_len).map(hq), |i| {
            chr.ref_seq.get((last.end as usize).checked_add_signed(i)?)
        }),
    ]
}

/// Extract left-normalized HQ indels (`1..=15 bp`) from one aligned short-read mate.
pub(crate) fn extract_mate_indels(
    chr: &IndexedChrom,
    mate: &MateAlignment,
    (oriented, qual): (&PackedRead2Bit, &[u8]),
    cfg: &ShortVcfConfig,
    out: &mut MateIndels,
) {
    let (indels, n_ind) = mate.indels_u16();
    let read_len = usize::from(oriented.len).min(MAX_PACKED_READ_LEN);
    if mate.mapq() < cfg.min_mapq || read_len == 0 || mate.span_cnt == 0 {
        return;
    }
    let spans = mate.spans_slice();
    let mut r_pos = usize::from(mate.r_start).min(read_len);
    let r_end = usize::from(mate.r_end_u16()).min(read_len);
    out.clipped = other_allele_clips(chr, mate, (oriented, qual), (r_pos, r_end), cfg);
    if n_ind == 0 {
        return;
    }
    let mut ind_idx = 0usize;
    for (s_idx, sp) in spans.iter().enumerate() {
        let mut g_pos = sp.start;
        while g_pos < sp.end && r_pos < r_end && ind_idx < n_ind {
            while ind_idx < n_ind && usize::from(indels[ind_idx].0) < r_pos {
                ind_idx += 1;
            }
            let Some(&(ip, delta)) = indels[..n_ind].get(ind_idx) else {
                break;
            };
            if r_pos == usize::from(ip) {
                let len = usize::from(delta.unsigned_abs());
                ind_idx += 1;
                let at = (s_idx, r_pos, g_pos, delta, r_end);
                if let Some(key) = readable_indel(chr, mate, (oriented, qual), at, cfg) {
                    out.keys.push(key);
                } else if len <= MAX_SR_INDEL_LEN {
                    let del = if delta < 0 {
                        0
                    } else {
                        u32::from(delta.unsigned_abs())
                    };
                    out.unresolved.push((g_pos, g_pos + del));
                }
                if delta < 0 {
                    r_pos = (r_pos + len).min(r_end);
                } else {
                    g_pos = g_pos
                        .saturating_add(u32::from(delta.unsigned_abs()))
                        .min(sp.end);
                }
                continue;
            }
            let step = (usize::from(ip) - r_pos)
                .min((sp.end - g_pos) as usize)
                .min(r_end - r_pos);
            if step == 0 {
                break;
            }
            r_pos += step;
            g_pos += u32::try_from(step).unwrap_or(0);
        }
    }
}

fn is_annotated_gtf_junc(chr: &IndexedChrom, d: u32, a: u32) -> bool {
    let i = chr.annotated_donors.partition_point(|s| s.0 < d);
    chr.annotated_donors[i..]
        .iter()
        .take_while(|s| s.0 == d)
        .any(|s| s.1 == a)
}

fn has_clean_flanks(
    chr: &IndexedChrom,
    mate: &MateAlignment,
    (ori, qual): (&PackedRead2Bit, &[u8]),
    (s_idx, (orig_r, r_pos), g_pos, g_end, r_end): (usize, (usize, usize), u32, u32, usize),
    min_bq: u8,
) -> bool {
    let fl = usize::from(MIN_ADJ_INDEL_FLANK);
    let rlen = usize::from(ori.len).min(MAX_PACKED_READ_LEN);
    let (spans, (indels, n_ind)) = (mate.spans_slice(), mate.indels_u16());
    let has_other = indels[..n_ind]
        .iter()
        .any(|&(p, _)| usize::from(p) != orig_r && usize::from(p).abs_diff(r_pos) < fl);
    if r_pos < usize::from(mate.r_start) + fl || r_end < r_pos + fl || has_other {
        return false;
    }
    [false, true].into_iter().all(|right| {
        let (mut s, mut g, mut r) = (s_idx, if right { g_end } else { g_pos }, r_pos);
        (0..fl).all(|_| {
            if right && g == spans[s].end {
                s += 1;
                let Some(sp) = spans.get(s) else { return false };
                g = sp.start;
            } else if !right && g == spans[s].start {
                let Some(p) = s.checked_sub(1) else {
                    return false;
                };
                (s, g) = (p, spans[p].end);
            }
            let (cg, cr) = if right { (g, r) } else { (g - 1, r - 1) };
            (g, r) = if right { (cg + 1, cr + 1) } else { (cg, cr) };
            extract_hq_base(ori, qual, (cr, rlen, mate.is_rc), min_bq)
                .zip(chr.ref_seq.get(cg as usize))
                .is_some_and(|((b, _), rb)| rb.eq_ignore_ascii_case(&b"ACGT"[usize::from(b)]))
        })
    })
}

/// Relax `sj_margin` to `1` for non-`3n` deletions adjacent to annotated GTF junctions with
/// `>= 15` bp anchors and clean read flanks (`#407`, `#421`).
fn indel_sj_margin(
    chr: &IndexedChrom,
    mate: &MateAlignment,
    read: (&PackedRead2Bit, &[u8]),
    (s_idx, r_pair, g_pos, delta, r_end): (usize, (usize, usize), u32, i8, usize),
    cfg: &ShortVcfConfig,
) -> u32 {
    let (m, len) = (cfg.sj_margin, usize::from(delta.unsigned_abs()));
    let (spans, juncs) = (mate.spans_slice(), mate.junctions_slice());
    if delta <= 0
        || m <= 1
        || len.is_multiple_of(3)
        || juncs.is_empty()
        || juncs.len() + 1 != spans.len()
    {
        return m;
    }
    let (g_end, min_a) = (
        g_pos.saturating_add(u32::try_from(len).unwrap_or(0)),
        u32::from(MIN_ADJ_INDEL_FLANK),
    );
    let adj_ok = |k: usize| {
        let (j, l, r) = (&juncs[k], spans[k], spans[k + 1]);
        j.donor_pos == l.end
            && j.acceptor_pos == r.start
            && j.left_anchor.min(j.right_anchor) >= MIN_ADJ_INDEL_FLANK
            && (l.end - l.start).min(r.end - r.start) >= min_a
            && is_annotated_gtf_junc(chr, j.donor_pos, j.acceptor_pos)
    };
    let near = |b: u32| g_pos < b.saturating_add(m) && g_end.saturating_add(m) > b;
    let at = (s_idx, r_pair, g_pos, g_end, r_end);
    let ok = (s_idx == 0 || g_pos >= spans[s_idx].start.saturating_add(m) || adj_ok(s_idx - 1))
        && (s_idx + 1 >= spans.len()
            || g_end.saturating_add(m) <= spans[s_idx].end
            || adj_ok(s_idx))
        && juncs
            .iter()
            .enumerate()
            .all(|(k, j)| (!near(j.donor_pos) && !near(j.acceptor_pos)) || adj_ok(k))
        && has_clean_flanks(chr, mate, read, at, cfg.min_base_qual);
    if ok { 1 } else { m }
}

/// Right-slide an acceptor-boundary deletion across equivalent repeat bases inside `sp` so
/// `is_near_sj` evaluates the interior position while `left_normalize_indel` keeps the canonical key.
fn right_slide_acceptor_del(ref_seq: &[u8], sp: AlignedSpan, mut g_pos: u32, len: usize) -> u32 {
    let del = u32::try_from(len).unwrap_or(u32::MAX);
    while g_pos.saturating_add(del) < sp.end
        && ref_seq
            .get(g_pos as usize)
            .zip(ref_seq.get(g_pos as usize + len))
            .is_some_and(|(a, b)| a.eq_ignore_ascii_case(b))
    {
        g_pos += 1;
    }
    g_pos
}

/// The gap of `delta` bases (`< 0`: inserted) at read offset `r_pos` and position `g_pos` of span
/// `s_idx` as in [`MateIndels::keys`], if it is good enough for the ALT count.
fn readable_indel(
    chr: &IndexedChrom,
    mate: &MateAlignment,
    read: (&PackedRead2Bit, &[u8]),
    (s_idx, mut r_pos, mut g_pos, delta, r_end): (usize, usize, u32, i8, usize),
    cfg: &ShortVcfConfig,
) -> Option<(SrIndelKey, Option<u32>)> {
    let (spans, len) = (mate.spans_slice(), usize::from(delta.unsigned_abs()));
    let (read_len, sp) = (
        usize::from(read.0.len).min(MAX_PACKED_READ_LEN),
        spans.get(s_idx)?,
    );
    if !(1..=MAX_SR_INDEL_LEN).contains(&len) {
        return None;
    }
    let orig_r = r_pos;
    if s_idx > 0 && g_pos == sp.start && delta > 0 {
        let new_g = right_slide_acceptor_del(&chr.ref_seq, *sp, g_pos, len);
        (r_pos, g_pos) = (r_pos + (new_g - g_pos) as usize, new_g);
    }
    let near_end = r_pos < usize::from(mate.r_start) + INDEL_END_MARGIN
        || r_pos + if delta < 0 { len } else { 0 } + INDEL_END_MARGIN > r_end;
    let g_end = g_pos.saturating_add(if delta > 0 {
        u32::try_from(len).unwrap_or(0)
    } else {
        0
    });
    let at = (s_idx, (orig_r, r_pos), g_pos, delta, r_end);
    let margin = indel_sj_margin(chr, mate, read, at, cfg);
    if near_end || is_interval_near_sj(mate, (s_idx, spans.len(), *sp), (g_pos, g_end), margin) {
        return None;
    }
    let key = build_normalized_mate_indel(
        chr,
        mate,
        read,
        (r_pos, g_pos, delta, read_len),
        cfg.min_base_qual,
    )?;
    let exon = (s_idx > 0 && sp.start > key.1).then_some(sp.start);
    Some((key, exon))
}

fn build_normalized_mate_indel(
    chr: &IndexedChrom,
    mate: &MateAlignment,
    (oriented, qual): (&PackedRead2Bit, &[u8]),
    (r_pos, g_pos, delta, read_len): (usize, u32, i8, usize),
    min_bq: u8,
) -> Option<SrIndelKey> {
    let anchor_pos = (g_pos as usize).checked_sub(1)?;
    let anchor = chr.ref_seq.get(anchor_pos)?.to_ascii_uppercase();
    if !matches!(anchor, b'A' | b'C' | b'G' | b'T') {
        return None;
    }
    let (len, mut ref_a, mut alt_a) = (
        usize::from(delta.unsigned_abs()),
        vec![anchor],
        vec![anchor],
    );
    if delta < 0 {
        for off in 0..len {
            let (b, _) =
                extract_hq_base(oriented, qual, (r_pos + off, read_len, mate.is_rc), min_bq)?;
            alt_a.push(b"ACGT"[usize::from(b)]);
        }
    } else {
        for &b in chr.ref_seq.get(g_pos as usize..g_pos as usize + len)? {
            let up = b.to_ascii_uppercase();
            if !matches!(up, b'A' | b'C' | b'G' | b'T') {
                return None;
            }
            ref_a.push(up);
        }
    }
    let (norm_pos, nr, na) = left_normalize_indel(&chr.ref_seq, anchor_pos, ref_a, alt_a)?;
    Some((mate.chrom_id, norm_pos, nr, na))
}

/// Count a fragment's indels, each once.
pub(crate) fn record_pair_indels(
    indel_counts: &mut std::collections::BTreeMap<SrIndelKey, Carriers>,
    mates: &[MateEvidence<'_>; 2],
    spans: &[(u8, TrustedSpans); 2],
) {
    let mut pair_indels: Vec<_> = (mates.iter())
        .flat_map(|m| m.indels.keys.iter().map(|k| (k, m.is_in_snv_cluster())))
        .collect();
    pair_indels.sort_unstable();
    pair_indels.dedup_by(|b, a| a.0.0 == b.0.0);
    for ((key, exon_start), in_cluster) in pair_indels {
        let (cid, anchor) = (key.0, key.1);
        let carriers = indel_counts.entry(key.clone()).or_default();
        carriers.fragments += 1;
        carriers.in_cluster += u32::from(in_cluster);
        spans
            .iter()
            .filter(|s| s.0 == cid)
            .for_each(|(_, s)| carriers.add(s, anchor));
        carriers.add_exon_start(*exon_start);
    }
}

/// Whether a gap-free read ending on either side of called indel `(anchor, ref_a, alt_a)` places
/// `base` at `pos` (`#406`): checks both 3' (left-anchored) and 5' (right-anchored) shifted bases.
pub(crate) fn indel_explains_base(
    ref_seq: &[u8],
    (anchor, ref_a, alt_a): (u32, &[u8], &[u8]),
    pos: u32,
    base: u8,
) -> bool {
    let (anchor_i, p) = (anchor as usize, pos as usize);
    if p > anchor_i {
        let k = p - (anchor_i + 1);
        let ins_len = alt_a.len().saturating_sub(1);
        let exp = if k < ins_len {
            alt_a.get(1 + k).copied()
        } else {
            ref_seq.get(anchor_i + ref_a.len() + (k - ins_len)).copied()
        };
        if exp.is_some_and(|b| b.eq_ignore_ascii_case(&base)) {
            return true;
        }
    }
    let end_ref = anchor_i + ref_a.len();
    if p < end_ref {
        let back = end_ref - 1 - p;
        let exp = if back < alt_a.len() {
            alt_a.get(alt_a.len() - 1 - back).copied()
        } else {
            let shift = back - alt_a.len() + 1;
            anchor_i
                .checked_sub(shift)
                .and_then(|i| ref_seq.get(i).copied())
        };
        if exp.is_some_and(|b| b.eq_ignore_ascii_case(&base)) {
            return true;
        }
    }
    false
}

type IndelWindow = (u32, u32, Vec<u8>, Vec<u8>);

fn collect_called_indel_windows(
    chr: &IndexedChrom,
    records: &[ShortVcfRecord],
) -> Vec<IndelWindow> {
    let mut indels = Vec::new();
    for r in records.iter().filter(|r| {
        !r.ref_allele.is_empty() && r.gt.is_called() && !r.is_low_gq && r.alt_count >= 3
    }) {
        for alt in std::iter::once(r.alt_allele.as_slice())
            .chain(r.second_alt.iter().map(|s| s.allele.as_slice()))
        {
            let key = (r.chrom_id, r.pos_0b, r.ref_allele.clone(), alt.to_vec());
            let last = crate::short_vcf_span::distinguishing_span(&chr.ref_seq, &key).1;
            indels.push((r.pos_0b, last, r.ref_allele.clone(), alt.to_vec()));
        }
    }
    indels
}

fn subtract_explained_end_counts(
    ref_seq: &[u8],
    near: &[IndelWindow],
    pos: u32,
    (end_c, counts): ([u32; 4], &mut [u32; 4]),
) -> bool {
    let radius = u32::try_from(MAX_SR_INDEL_LEN).unwrap_or(15);
    let mut changed = false;
    for (b, &ec) in end_c.iter().enumerate().filter(|&(_, &ec)| ec > 0) {
        let base = b"ACGT"[b];
        let explained = near
            .iter()
            .take_while(|i| i.0 <= pos.saturating_add(radius))
            .any(|i| {
                pos <= i.1.saturating_add(radius)
                    && indel_explains_base(ref_seq, (i.0, &i.2, &i.3), pos, base)
            });
        if explained {
            counts[b] = counts[b].saturating_sub(ec);
            changed = true;
        }
    }
    changed
}

/// Drop or re-call de novo SNVs whose ALT reads are end-of-read mismatches explained by a nearby
/// called indel (`#406`), while preserving `--vcf` target SNVs and interior-supported SNVs.
pub(crate) fn filter_indel_shadow_snvs<I, J>(
    chroms: &[IndexedChrom],
    cid: usize,
    (mut end_it, mut site_it): (std::iter::Peekable<I>, std::iter::Peekable<J>),
    records: &mut Vec<ShortVcfRecord>,
    rebuild: impl Fn(u32, [u32; 4], u32) -> Option<ShortVcfRecord>,
) where
    I: Iterator<Item = (u32, [u32; 4])>,
    J: Iterator<Item = (u32, [u32; 4])>,
{
    let (Some(chr), radius) = (
        chroms.get(cid),
        u32::try_from(MAX_SR_INDEL_LEN).unwrap_or(15),
    ) else {
        return;
    };
    let indels = collect_called_indel_windows(chr, records);
    if indels.is_empty() {
        return;
    }
    let max_span = indels.iter().map(|i| i.1 - i.0).max().unwrap_or(0) + radius;
    let mut out = Vec::with_capacity(records.len());
    for rec in records.drain(..) {
        if !rec.ref_allele.is_empty() || rec.is_target_site {
            out.push(rec);
            continue;
        }
        let pos = rec.pos_0b;
        while end_it.next_if(|e| e.0 < pos).is_some() {}
        let end_c = end_it.next_if(|e| e.0 == pos).map_or([0; 4], |e| e.1);
        if end_c == [0; 4] {
            out.push(rec);
            continue;
        }
        while site_it.next_if(|e| e.0 < pos).is_some() {}
        let mut counts = site_it.next_if(|e| e.0 == pos).map_or([0; 4], |e| e.1);
        let lo = indels.partition_point(|i| i.0.saturating_add(max_span) < pos);
        if !subtract_explained_end_counts(&chr.ref_seq, &indels[lo..], pos, (end_c, &mut counts)) {
            out.push(rec);
        } else if let Some(rebuilt) = rebuild(pos, counts, rec.ref_count) {
            out.push(rebuilt);
        }
    }
    *records = out;
}

/// Annotate APOBEC / ADAR `FILTER=RNA_EDIT` (`#382`) on de novo het SNVs (never targets/indels).
pub(crate) fn flag_chrom_rna_editing(chr: &IndexedChrom, records: &mut [ShortVcfRecord]) {
    let candidate = |r: &ShortVcfRecord| {
        let snv = r.ref_allele.is_empty() && r.second_alt.is_none();
        (r.gt == GenotypeCall::Het && !r.is_low_gq && snv && !r.is_target_site).then(|| {
            (
                r.ref_base.to_ascii_uppercase(),
                r.alt_base.to_ascii_uppercase(),
            )
        })
    };
    for adar in [(b'A', b'G'), (b'T', b'C')] {
        let sites: Vec<usize> = (0..records.len())
            .filter(|&i| candidate(&records[i]) == Some(adar))
            .collect();
        for run in sites.windows(ADAR_CLUSTER_MIN) {
            if records[run[ADAR_CLUSTER_MIN - 1]]
                .pos_0b
                .abs_diff(records[run[0]].pos_0b)
                <= ADAR_CLUSTER_WINDOW
            {
                for &i in run {
                    records[i].is_rna_edit = true;
                }
            }
        }
    }
    for r in records.iter_mut() {
        r.is_rna_edit |=
            candidate(r).is_some_and(|p| is_skewed_canonical_editing_site(&chr.ref_seq, r, p));
    }
}

/// Canonical APOBEC1 `WCA` (`C>T` in `[AT]CA`, `G>A` in `TG[AT]`) or ADAR `UAG` (`A>G` in `TAG`,
/// `T>C` in `CTA`) heterozygous call whose VAF is strongly skewed away from diploid `0.5`
/// (`BetaBin(n, 0.5, rho=0.005)` two-sided `p < 1e-4`, `n >= 20`).
fn is_skewed_canonical_editing_site(ref_seq: &[u8], r: &ShortVcfRecord, pair: (u8, u8)) -> bool {
    let (n, p) = (r.ref_count.saturating_add(r.alt_count), r.pos_0b as usize);
    if r.gt != GenotypeCall::Het
        || n < 20
        || r.alt_count.saturating_mul(10) >= n.saturating_mul(3)
        || p == 0
        || p + 1 >= ref_seq.len()
    {
        return false;
    }
    let (prev, next) = (
        ref_seq[p - 1].to_ascii_uppercase(),
        ref_seq[p + 1].to_ascii_uppercase(),
    );
    let motif = match pair {
        (b'C', b'T') => matches!(prev, b'A' | b'T') && next == b'A',
        (b'G', b'A') => prev == b'T' && matches!(next, b'A' | b'T'),
        (b'A', b'G') => prev == b'T' && next == b'G',
        (b'T', b'C') => prev == b'C' && next == b'A',
        _ => false,
    };
    motif && exact_beta_binomial_two_sided_p(r.alt_count, n, 0.5, 0.005) < 1e-4
}

/// Post-ADAR clipped-end `LowGQ` filter (`#407`): runs strictly AFTER [`flag_chrom_rna_editing`]
/// and only on observations near an actual soft clip (`>= CLIP_END_MIN_CLIP` bp), so unclipped
/// TSS/TES SNPs and ADAR clusters stay intact.
pub(crate) fn flag_clipped_end_snvs<I>(
    mut clip_it: std::iter::Peekable<I>,
    records: &mut [ShortVcfRecord],
    cfg: &ShortVcfConfig,
) where
    I: Iterator<Item = (u32, [u32; 4])>,
{
    if cfg.min_gq == 0 {
        return;
    }
    for rec in records.iter_mut() {
        let skip = !rec.ref_allele.is_empty()
            || rec.is_target_site
            || rec.is_rna_edit
            || rec.is_low_gq
            || matches!(rec.gt, GenotypeCall::HomRef | GenotypeCall::Missing);
        if skip {
            continue;
        }
        let pos = rec.pos_0b;
        while clip_it.next_if(|e| e.0 < pos).is_some() {}
        let clip_c = clip_it.next_if(|e| e.0 == pos).map_or([0; 4], |e| e.1);
        let alt_b = rec.alt_base.to_ascii_uppercase();
        let Some(alt_i) = b"ACGT".iter().position(|&c| c == alt_b) else {
            continue;
        };
        let clip_alt = clip_c[alt_i].min(rec.alt_count);
        if clip_alt == 0 || clip_alt.saturating_mul(3) < rec.alt_count.saturating_mul(2) {
            continue;
        }
        let clean_alt = rec.alt_count.saturating_sub(clip_alt);
        let (gt, _, pl) = compute_diploid_genotype_likelihoods(rec.ref_count, clean_alt);
        rec.is_low_gq = clean_alt < cfg.min_alt_count
            || matches!(gt, GenotypeCall::HomRef | GenotypeCall::Missing)
            || pl[0] < cfg.min_gq;
    }
}

#[cfg(test)]
#[path = "short_vcf_indel_tests.rs"]
mod tests;

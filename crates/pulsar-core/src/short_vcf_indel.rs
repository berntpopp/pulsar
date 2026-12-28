//! Short-read CIGAR indel extraction with Tan et al. (2015) VCF left-normalization (`#380`)
//! and non-destructive `FILTER=RNA_EDIT` annotation for APOBEC / ADAR editing sites (`#382`).

use crate::aligner::{IndexedChrom, MateAlignment};
use crate::seq::{MAX_PACKED_READ_LEN, PackedRead2Bit};
use crate::short_vcf::{GenotypeCall, ShortVcfConfig, ShortVcfRecord, extract_hq_base, is_near_sj};
use crate::short_vcf_span::{Carriers, MateEvidence, TrustedSpans};
use crate::stats::exact_beta_binomial_two_sided_p;

/// Maximum short-read CIGAR indel length emitted in `--out-vcf`.
pub(crate) const MAX_SR_INDEL_LEN: usize = 15;
/// Minimum distance (bp) from aligned read ends to avoid soft-clip boundary indel artifacts.
pub(crate) const INDEL_END_MARGIN: usize = 4;
/// A clip this long has at least 5 bases behind the longest reported insertion.
const MIN_ALLELE_CLIP: usize = MAX_SR_INDEL_LEN + 5;
/// Clustered same-strand ADAR hyper-editing: every member of a run of `>= 3` calls within 100 bp.
const ADAR_CLUSTER_WINDOW: u32 = 100;
const ADAR_CLUSTER_MIN: usize = 3;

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
            if pos == 0 {
                return None;
            }
            pos -= 1;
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
    if pref > 0 {
        ref_a.drain(..pref);
        alt_a.drain(..pref);
        pos += pref;
    }
    Some((u32::try_from(pos).ok()?, ref_a, alt_a))
}

/// Whether a clip shows a haplotype that no indel of a reported length explains, such as a longer
/// insertion or deletion. `clip` holds its high-quality bases outwards from the aligned part and
/// `reference(i)` the reference base `i` places out. Of the bases behind an inserted sequence, 1 in
/// 8 may mismatch.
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
            if ind_idx >= n_ind {
                break;
            }
            if r_pos == usize::from(indels[ind_idx].0) {
                let delta = indels[ind_idx].1;
                let len = usize::from(delta.unsigned_abs());
                ind_idx += 1;
                let at = (s_idx, r_pos, g_pos, delta, r_end);
                if let Some(key) = readable_indel(chr, mate, (oriented, qual), at, cfg) {
                    out.keys.push(key);
                } else if len <= MAX_SR_INDEL_LEN {
                    let del = if delta < 0 { 0 } else { delta.unsigned_abs() };
                    out.unresolved.push((g_pos, g_pos + u32::from(del)));
                }
                if delta < 0 {
                    r_pos = (r_pos + len).min(r_end);
                } else {
                    g_pos = g_pos
                        .saturating_add(u32::try_from(len).unwrap_or(0))
                        .min(sp.end);
                }
                continue;
            }
            let step = (usize::from(indels[ind_idx].0) - r_pos)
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

/// The gap of `delta` bases (`< 0`: inserted) at read offset `r_pos` and position `g_pos` of span
/// `s_idx` as in [`MateIndels::keys`], if it is good enough for the ALT count.
fn readable_indel(
    chr: &IndexedChrom,
    mate: &MateAlignment,
    read: (&PackedRead2Bit, &[u8]),
    (s_idx, r_pos, g_pos, delta, r_end): (usize, usize, u32, i8, usize),
    cfg: &ShortVcfConfig,
) -> Option<(SrIndelKey, Option<u32>)> {
    let (spans, len) = (mate.spans_slice(), usize::from(delta.unsigned_abs()));
    let read_len = usize::from(read.0.len).min(MAX_PACKED_READ_LEN);
    let sp = spans.get(s_idx)?;
    let near_end = r_pos < usize::from(mate.r_start) + INDEL_END_MARGIN
        || r_pos + if delta < 0 { len } else { 0 } + INDEL_END_MARGIN > r_end;
    let near_sj = is_near_sj(mate, (s_idx, spans.len(), *sp), g_pos, cfg.sj_margin);
    if !(1..=MAX_SR_INDEL_LEN).contains(&len) || near_end || near_sj {
        return None;
    }
    let gap = (r_pos, g_pos, delta, read_len);
    let key = build_normalized_mate_indel(chr, mate, read, gap, cfg.min_base_qual)?;
    let exon_start = (s_idx > 0 && sp.start > key.1).then_some(sp.start);
    Some((key, exon_start))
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
    let len = usize::from(delta.unsigned_abs());
    let (mut ref_a, mut alt_a) = (vec![anchor], vec![anchor]);
    if delta < 0 {
        for off in 0..len {
            let (b_idx, _) =
                extract_hq_base(oriented, qual, (r_pos + off, read_len, mate.is_rc), min_bq)?;
            alt_a.push(b"ACGT"[usize::from(b_idx)]);
        }
    } else {
        let del = chr.ref_seq.get(g_pos as usize..g_pos as usize + len)?;
        for &b in del {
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
        for (_, s) in spans.iter().filter(|s| s.0 == cid) {
            carriers.add(s, anchor);
        }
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
        let mut push = |alt: &[u8]| {
            let key = (r.chrom_id, r.pos_0b, r.ref_allele.clone(), alt.to_vec());
            let last = crate::short_vcf_span::distinguishing_span(&chr.ref_seq, &key).1;
            indels.push((r.pos_0b, last, r.ref_allele.clone(), alt.to_vec()));
        };
        push(&r.alt_allele);
        if let Some(sa) = &r.second_alt {
            push(&sa.allele);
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
    for (b, &ec) in end_c.iter().enumerate() {
        if ec == 0 {
            continue;
        }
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
    let Some(chr) = chroms.get(cid) else { return };
    let indels = collect_called_indel_windows(chr, records);
    if indels.is_empty() {
        return;
    }
    let radius = u32::try_from(MAX_SR_INDEL_LEN).unwrap_or(15);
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

/// Non-destructively annotate high-specificity APOBEC / ADAR RNA-editing calls (`FILTER=RNA_EDIT`,
/// `#382`) on de novo heterozygous SNVs on one chromosome. An edited transcript pool leaves unedited
/// reads, so a homozygous call is a germline SNP. Never flags `--vcf` target sites, indels or
/// multi-allelic records.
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
            let (first, last) = (run[0], run[ADAR_CLUSTER_MIN - 1]);
            if records[last].pos_0b.abs_diff(records[first].pos_0b) <= ADAR_CLUSTER_WINDOW {
                for &i in run {
                    records[i].is_rna_edit = true;
                }
            }
        }
    }
    for r in records.iter_mut() {
        if candidate(r).is_some_and(|pair| is_skewed_canonical_editing_site(&chr.ref_seq, r, pair))
        {
            r.is_rna_edit = true;
        }
    }
}

/// Canonical APOBEC1 `WCA` (`C>T` in `[AT]CA`, `G>A` in `TG[AT]`) or ADAR `UAG` (`A>G` in `TAG`,
/// `T>C` in `CTA`) heterozygous call whose VAF is strongly skewed away from diploid `0.5`
/// (`BetaBin(n, 0.5, rho=0.005)` two-sided `p < 1e-4`, `n >= 20`).
fn is_skewed_canonical_editing_site(ref_seq: &[u8], r: &ShortVcfRecord, pair: (u8, u8)) -> bool {
    let n = r.ref_count.saturating_add(r.alt_count);
    if r.gt != GenotypeCall::Het || n < 20 || r.alt_count.saturating_mul(10) >= n.saturating_mul(3)
    {
        return false;
    }
    let p = r.pos_0b as usize;
    if p == 0 || p + 1 >= ref_seq.len() {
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn left_normalize_handles_homopolymers_and_tandem_repeats() {
        // 4-bp T deletion right-aligned inside ACTTTTTTTTTTTG -> pos 1 (C), REF=CTTTT, ALT=C
        let r = b"ACTTTTTTTTTTTG";
        let got = left_normalize_indel(r, 7, b"TTTTT".to_vec(), b"T".to_vec());
        assert_eq!(got, Some((1, b"CTTTT".to_vec(), b"C".to_vec())));

        // 1-bp C insertion right-aligned inside ACCCCCT -> pos 0 (A), REF=A, ALT=AC
        let r2 = b"ACCCCCT";
        let got2 = left_normalize_indel(r2, 5, b"C".to_vec(), b"CC".to_vec());
        assert_eq!(got2, Some((0, b"A".to_vec(), b"AC".to_vec())));

        // 2-bp CA tandem-repeat deletion inside GCACACACT (pos 4..7 = ACA) -> pos 0 (G), REF=GCA, ALT=G
        let r3 = b"GCACACACT";
        let got3 = left_normalize_indel(r3, 4, b"ACA".to_vec(), b"A".to_vec());
        assert_eq!(got3, Some((0, b"GCA".to_vec(), b"G".to_vec())));
    }

    fn mk_snv(pos: u32, (r, a): (u8, u8), (rc, ac): (u32, u32), target: bool) -> ShortVcfRecord {
        ShortVcfRecord::new(
            (0, pos, r, a),
            (rc, ac, rc + ac),
            (GenotypeCall::Het, 40, [100, 0, 100]),
            target,
        )
    }

    #[test]
    fn flag_chrom_rna_editing_tags_clustered_adar_and_skewed_wca_only() {
        use crate::aligner::{IndexContig, VariantSplicedIndex};
        let mut ref_seq = vec![b'G'; 300];
        // Canonical WCA at pos 150: ACA -> C>T
        ref_seq[149..152].copy_from_slice(b"ACA");
        // Canonical WCA at pos 200: TCA -> C>T (balanced 20/20 germline het -> must NOT flag)
        ref_seq[199..202].copy_from_slice(b"TCA");
        let idx = VariantSplicedIndex::build(
            &[IndexContig {
                name: "chr1".into(),
                seq: ref_seq,
            }],
            &[],
            &[],
        );
        let chr = &idx.chroms[0];
        let mut recs = vec![
            // Clustered ADAR A>G (3 within 60 bp) -> all 3 flagged
            mk_snv(10, (b'A', b'G'), (15, 15), false),
            mk_snv(35, (b'A', b'G'), (15, 15), false),
            mk_snv(60, (b'A', b'G'), (15, 15), false),
            // Skewed WCA C>T (5/50, AF=0.10, p << 1e-4) -> flagged
            mk_snv(150, (b'C', b'T'), (45, 5), false),
            // Balanced WCA C>T (25/50, AF=0.50) -> NOT flagged
            mk_snv(200, (b'C', b'T'), (25, 25), false),
            // Indexed --vcf target site at same skewed WCA -> NEVER flagged
            mk_snv(150, (b'C', b'T'), (45, 5), true),
        ];
        // Indel at pos 10 -> NEVER flagged
        let mut indel = mk_snv(10, (b'A', b'G'), (15, 15), false);
        indel.ref_allele = b"AT".to_vec();
        indel.alt_allele = b"A".to_vec();
        recs.push(indel);

        flag_chrom_rna_editing(chr, &mut recs);
        assert!(recs[0].is_rna_edit && recs[1].is_rna_edit && recs[2].is_rna_edit);
        assert!(recs[3].is_rna_edit, "skewed WCA should be tagged RNA_EDIT");
        assert!(!recs[4].is_rna_edit, "balanced het must remain PASS");
        assert!(!recs[5].is_rna_edit, "target site must never be tagged");
        assert!(!recs[6].is_rna_edit, "indels must never be tagged");
    }

    /// Q7: three sites must lie within 100 bp together, not each within 100 bp of the middle one, and
    /// homozygous calls neither count nor get the flag.
    #[test]
    fn adar_cluster_is_three_het_calls_within_100_bp() {
        let flagged = |sites: &[(u32, GenotypeCall)]| -> Vec<u32> {
            let mut recs: Vec<_> = (sites.iter())
                .map(|&(p, gt)| ShortVcfRecord {
                    gt,
                    ..mk_snv(p, (b'A', b'G'), (15, 15), false)
                })
                .collect();
            flag_chrom_rna_editing(&IndexedChrom::default(), &mut recs);
            let edits = recs.iter().filter(|r| r.is_rna_edit);
            edits.map(|r| r.pos_0b).collect()
        };
        let (het, hom) = (GenotypeCall::Het, GenotypeCall::HomAlt);
        assert_eq!(flagged(&[(5, het), (92, het), (178, het)]), [0u32; 0]);
        let four = [(5, het), (50, het), (105, het), (170, het)];
        assert_eq!(flagged(&four), [5, 50, 105]);
        assert_eq!(flagged(&[(5, hom), (50, hom), (70, hom)]), [0u32; 0]);
        assert_eq!(flagged(&[(5, het), (50, hom), (70, het)]), [0u32; 0]);
    }

    #[test]
    fn extract_mate_indels_handles_del_and_stale_offset_without_looping() {
        use crate::aligner::{IndexContig, VariantSplicedIndex};
        use crate::realign::RealignTier;
        use crate::splicing::AlignedSpan;
        let ref_seq = b"ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT".to_vec();
        let idx = VariantSplicedIndex::build(
            &[IndexContig {
                name: "chr1".into(),
                seq: ref_seq.clone(),
            }],
            &[],
            &[],
        );
        let chr = &idx.chroms[0];
        let read = PackedRead2Bit::from_ascii(&ref_seq[..42], &[b'I'; 42]);
        let mut mate = MateAlignment::single_span(
            (0, false, RealignTier::Tier1AMicroWfa),
            (0, 0, 0, 0),
            (2, 40),
            AlignedSpan::new(5, 45, 38),
        );
        (mate.indel_r_pos, mate.indel_delta) = (0, 2);
        let mut out = MateIndels::default();
        extract_mate_indels(
            chr,
            &mate,
            (&read, &[b'I'; 42]),
            &ShortVcfConfig::default(),
            &mut out,
        );
        assert_eq!(out, MateIndels::default());
        (mate.indel_r_pos, mate.indel_delta) = (12, 2);
        extract_mate_indels(
            chr,
            &mate,
            (&read, &[b'I'; 42]),
            &ShortVcfConfig::default(),
            &mut out,
        );
        assert_eq!((out.keys.len(), out.unresolved.len()), (1, 0));
        let k = &out.keys[0];
        assert_eq!((k.0.0, k.0.2.len(), k.0.3.len()), (0, 3, 1));
    }

    #[test]
    fn left_shifted_homopolymer_del_is_hom_alt_and_snp_at_pos1_counts_as_non_del() {
        use crate::aligner::{IndexContig, VariantSplicedIndex};
        use crate::realign::RealignTier;
        use crate::short_vcf::ShortReadVcfAccumulator;
        use crate::splicing::AlignedSpan;
        // Homopolymer TTTTTT at 15..21 (anchor C at 14): 1-bp T del placed at g_pos=20 left-shifts to pos 14 (CT->C).
        let mut ref_seq = b"ACGTACGTACGTAGCTTTTTTACGTACGTACGTACGTACGTACGTACG".to_vec();
        ref_seq[14] = b'C';
        let idx = VariantSplicedIndex::build(
            &[IndexContig {
                name: "chr1".into(),
                seq: ref_seq.clone(),
            }],
            &[],
            &[],
        );
        let del_seq = [&ref_seq[..20], &ref_seq[21..41]].concat();
        let qual = vec![b'I'; del_seq.len()];
        let del_read = PackedRead2Bit::from_ascii(&del_seq, &qual);
        let mut del_mate = MateAlignment::single_span(
            (0, false, RealignTier::Tier1AMicroWfa),
            (1, 0, 0, 0),
            (0, u16::try_from(del_seq.len()).unwrap_or(0)),
            AlignedSpan::new(0, 41, 40),
        );
        (del_mate.indel_r_pos, del_mate.indel_delta) = (20, 1);

        let mut acc = ShortReadVcfAccumulator::new();
        for _ in 0..12 {
            acc.observe_mate(&idx.chroms, &del_mate, &del_read, &qual);
        }
        let recs = acc.finish(&idx.chroms, &ShortVcfConfig::default());
        let d = recs.iter().find(|r| !r.ref_allele.is_empty()).expect("del");
        assert_eq!(
            (d.pos_0b, d.ref_allele.as_slice(), d.alt_allele.as_slice()),
            (14, b"CT".as_slice(), b"C".as_slice())
        );
        assert_eq!(
            (d.ref_count, d.alt_count, d.depth, d.gt),
            (0, 12, 12, GenotypeCall::HomAlt)
        );

        // Add 12 non-deletion reads carrying a SNP (T->A) at pos 15 (norm_pos + 1): must yield Het 12/12.
        let mut snp_seq = ref_seq[..40].to_vec();
        snp_seq[15] = b'A';
        let snp_read = PackedRead2Bit::from_ascii(&snp_seq, &qual);
        let snp_mate = MateAlignment::single_span(
            (0, false, RealignTier::Tier0HammingVcf),
            (1, 0, 0, 0),
            (0, u16::try_from(snp_seq.len()).unwrap_or(0)),
            AlignedSpan::new(0, 40, 40),
        );
        for _ in 0..12 {
            acc.observe_mate(&idx.chroms, &snp_mate, &snp_read, &qual);
        }
        let recs2 = acc.finish(&idx.chroms, &ShortVcfConfig::default());
        let d2 = recs2
            .iter()
            .find(|r| !r.ref_allele.is_empty())
            .expect("het del");
        assert_eq!(
            (d2.ref_count, d2.alt_count, d2.depth, d2.gt),
            (12, 12, 24, GenotypeCall::Het)
        );
    }
}

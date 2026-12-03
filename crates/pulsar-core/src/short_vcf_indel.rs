//! Short-read CIGAR indel extraction with Tan et al. (2015) VCF left-normalization (`#380`)
//! and non-destructive `FILTER=RNA_EDIT` annotation for APOBEC / ADAR editing sites (`#382`).

use crate::aligner::{IndexedChrom, MateAlignment};
use crate::seq::{MAX_PACKED_READ_LEN, PackedRead2Bit};
use crate::short_vcf::{GenotypeCall, ShortVcfConfig, ShortVcfRecord, extract_hq_base, is_near_sj};
use crate::stats::exact_beta_binomial_two_sided_p;

/// Maximum short-read CIGAR indel length emitted in `--out-vcf`.
const MAX_SR_INDEL_LEN: usize = 15;
/// Minimum distance (bp) from aligned read ends to avoid soft-clip boundary indel artifacts.
const INDEL_END_MARGIN: usize = 4;
/// Window (bp) for clustered same-strand ADAR hyper-editing (`>= 3` calls in 100 bp).
const ADAR_CLUSTER_WINDOW: u32 = 100;
const ADAR_CLUSTER_MIN: usize = 3;

/// Left-normalized short-read indel key `(chrom_id, pos_0b, ref_allele, alt_allele)`.
pub(crate) type SrIndelKey = (u8, u32, Vec<u8>, Vec<u8>);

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

/// Extract left-normalized HQ indels (`1..=15 bp`) from one aligned short-read mate.
pub(crate) fn extract_mate_indels(
    chr: &IndexedChrom,
    mate: &MateAlignment,
    (oriented, qual): (&PackedRead2Bit, &[u8]),
    cfg: &ShortVcfConfig,
    out: &mut Vec<SrIndelKey>,
) {
    let (indels, n_ind) = mate.indels_u16();
    let read_len = usize::from(oriented.len).min(MAX_PACKED_READ_LEN);
    if n_ind == 0 || mate.mapq() < cfg.min_mapq || read_len == 0 || mate.span_cnt == 0 {
        return;
    }
    let spans = mate.spans_slice();
    let mut r_pos = usize::from(mate.r_start).min(read_len);
    let r_end = usize::from(mate.r_end_u16()).min(read_len);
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
                let near_end = r_pos < usize::from(mate.r_start) + INDEL_END_MARGIN
                    || r_pos + if delta < 0 { len } else { 0 } + INDEL_END_MARGIN > r_end;
                let near_sj = is_near_sj(mate, (s_idx, spans.len(), *sp), g_pos, cfg.sj_margin);
                if (1..=MAX_SR_INDEL_LEN).contains(&len)
                    && !near_end
                    && !near_sj
                    && let Some(key) = build_normalized_mate_indel(
                        chr,
                        mate,
                        (oriented, qual),
                        (r_pos, g_pos, delta, read_len),
                        cfg.min_base_qual,
                    )
                {
                    out.push(key);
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

/// Build a genotyped short-read indel VCF record (`#380`) when it passes depth/ALT/GQ gates.
pub(crate) fn build_sr_indel_record(
    key: &SrIndelKey,
    alt_c: u32,
    (ref_depth, next_delta): (i64, i64),
    cfg: &ShortVcfConfig,
) -> Option<ShortVcfRecord> {
    let is_del = key.2.len() > key.3.len();
    let d_next = if is_del {
        ref_depth + next_delta
    } else {
        ref_depth
    };
    let rc_raw = u32::try_from(d_next.max(0)).unwrap_or(u32::MAX);
    let ref_c = if is_del {
        rc_raw
    } else {
        rc_raw.saturating_sub(alt_c)
    };
    let dp = ref_c.saturating_add(alt_c);
    let (gt, gq, pl) = crate::short_vcf::compute_diploid_genotype_likelihoods(ref_c, alt_c);
    if dp < cfg.min_depth
        || alt_c < cfg.min_alt_count
        || !matches!(gt, GenotypeCall::Het | GenotypeCall::HomAlt)
        || gq < cfg.min_gq
    {
        return None;
    }
    let (&rb, &ab) = (key.2.first()?, key.3.first()?);
    let mut rec = ShortVcfRecord::new(
        (key.0, key.1, rb, ab),
        (ref_c, alt_c, dp),
        (gt, gq, pl),
        false,
    );
    (rec.ref_allele, rec.alt_allele) = (key.2.clone(), key.3.clone());
    Some(rec)
}

/// Non-destructively annotate high-specificity APOBEC / ADAR RNA-editing calls (`FILTER=RNA_EDIT`,
/// `#382`) on de novo SNVs on one chromosome. Never flags `--vcf` target sites or indels.
pub(crate) fn flag_chrom_rna_editing(chr: &IndexedChrom, records: &mut [ShortVcfRecord]) {
    let mut ag_pos = Vec::new();
    let mut tc_pos = Vec::new();
    for r in records.iter() {
        if r.is_target_site || !r.ref_allele.is_empty() {
            continue;
        }
        match (
            r.ref_base.to_ascii_uppercase(),
            r.alt_base.to_ascii_uppercase(),
        ) {
            (b'A', b'G') => ag_pos.push(r.pos_0b),
            (b'T', b'C') => tc_pos.push(r.pos_0b),
            _ => {}
        }
    }
    for r in records.iter_mut() {
        if r.is_target_site || !r.ref_allele.is_empty() {
            continue;
        }
        let pair = (
            r.ref_base.to_ascii_uppercase(),
            r.alt_base.to_ascii_uppercase(),
        );
        let clustered = match pair {
            (b'A', b'G') => in_cluster(&ag_pos, r.pos_0b),
            (b'T', b'C') => in_cluster(&tc_pos, r.pos_0b),
            _ => false,
        };
        if clustered || is_skewed_canonical_editing_site(&chr.ref_seq, r, pair) {
            r.is_rna_edit = true;
        }
    }
}

fn in_cluster(sorted_pos: &[u32], pos: u32) -> bool {
    let lo = sorted_pos.partition_point(|&p| p < pos.saturating_sub(ADAR_CLUSTER_WINDOW));
    let hi = sorted_pos.partition_point(|&p| p <= pos.saturating_add(ADAR_CLUSTER_WINDOW));
    hi.saturating_sub(lo) >= ADAR_CLUSTER_MIN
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
        let mut out = Vec::new();
        extract_mate_indels(
            chr,
            &mate,
            (&read, &[b'I'; 42]),
            &ShortVcfConfig::default(),
            &mut out,
        );
        assert_eq!(out, Vec::<SrIndelKey>::new());
        (mate.indel_r_pos, mate.indel_delta) = (12, 2);
        extract_mate_indels(
            chr,
            &mate,
            (&read, &[b'I'; 42]),
            &ShortVcfConfig::default(),
            &mut out,
        );
        assert_eq!(out.len(), 1);
        assert_eq!((out[0].0, out[0].2.len(), out[0].3.len()), (0, 3, 1));
    }
}

//! CIGAR-based long-read indel pileup and platform-aware homopolymer filtering (`#381`).
//!
//! Reuses already-computed banded NW CIGAR ops (`I`/`D`, `1..=15 bp`) with Tan et al. (2015)
//! VCF left-normalization so ONT reads (~5 % error rate, where exact 9-mer flank walks fail)
//! and `PacBio` `HiFi` homopolymer indels are both recovered cleanly.

use rayon::prelude::*;

use crate::aligner::IndexedChrom;
use crate::aligner_long::LongReadAlignment;
use crate::aligner_long_cigar::{CIGAR_OP_D, CIGAR_OP_I, CIGAR_OP_M, CIGAR_OP_N, CIGAR_OP_S};
use crate::phasing::{DiscoveredRnaVariant, PhaseSetSummary, PhasingConfig};
use crate::phasing_indel::{
    DiscoveredRnaIndel, IndelKey, ReadScan, infer_read_tx_strand, is_homopolymer_context,
    scan_read_indel_windows,
};
use crate::phasing_indel_geno::{IndelEvent, group_indel_events};
use crate::seq_flat::ReadSeqs;
use crate::short_vcf_indel::left_normalize_indel;
use crate::splicing::SpliceStrand;

/// A candidate allele and its reads (index, transcript strand).
pub(crate) type IndelCand = (IndelKey, Vec<(usize, SpliceStrand)>);

/// Bounded-batch per-chromosome indel scan so 5M-read runs never pin all `ReadScan`s or
/// whole-genome singleton CIGAR indel hash maps in RAM simultaneously (`#378`, `#381`).
pub(crate) fn scan_chrom_indels<R: ReadSeqs + ?Sized>(
    chr: &IndexedChrom,
    (reads, alignments): (&R, &[Option<LongReadAlignment>]),
    (cid_us, r_list): (usize, &[u32]),
    (cfg, pre_oriented): (&PhasingConfig, bool),
    min_alt: usize,
) -> (Vec<IndelCand>, Vec<u64>, Vec<u64>) {
    let mut events: Vec<IndelEvent> = Vec::new();
    let (mut starts, mut ends) = (
        Vec::with_capacity(r_list.len()),
        Vec::with_capacity(r_list.len()),
    );
    let hi_bits = (cid_us as u64) << 32;
    for chunk in r_list.chunks(16_384) {
        let batch: Vec<(u32, ReadScan)> = chunk
            .par_iter()
            .map_init(Vec::new, |seq_buf, &r_u32| {
                let read = (reads, alignments, r_u32 as usize);
                (
                    r_u32,
                    scan_one_read_indels(chr, read, (cfg, pre_oriented), seq_buf),
                )
            })
            .collect();
        for (r_idx, scan) in batch {
            starts.extend(scan.walked.iter().map(|&(lo, _)| hi_bits | u64::from(lo)));
            ends.extend(scan.walked.iter().map(|&(_, hi)| hi_bits | u64::from(hi)));
            events.extend(
                (scan.hits.iter()).filter_map(|(key, st)| IndelEvent::new(key, r_idx, *st)),
            );
        }
    }
    let chrom_id = u8::try_from(cid_us).unwrap_or(u8::MAX);
    let cands = group_indel_events(events, (chrom_id, &chr.ref_seq), min_alt);
    (cands, starts, ends)
}

fn scan_one_read_indels<R: ReadSeqs + ?Sized>(
    chr: &IndexedChrom,
    (reads, alignments, r_idx): (&R, &[Option<LongReadAlignment>], usize),
    (cfg, pre_oriented): (&PhasingConfig, bool),
    seq_buf: &mut Vec<u8>,
) -> ReadScan {
    let mut scan = ReadScan::default();
    if let Some(aln) = alignments[r_idx].as_ref() {
        let strand = infer_read_tx_strand(chr, aln);
        let is_rc = !pre_oriented && aln.is_rc;
        reads.with_oriented_seq(r_idx, is_rc, seq_buf, |seq| {
            if aln.cigar.is_empty() {
                scan_read_indel_windows(
                    chr,
                    seq,
                    aln,
                    (strand, cfg.allow_homopolymer_indels),
                    &mut scan,
                );
            } else {
                scan_read_cigar_indels(chr, seq, aln, (strand, cfg), &mut scan);
            }
        });
    }
    scan
}

const MAX_LR_INDEL_LEN: usize = 15;
const END_MARGIN_BP: usize = 8;
/// Minimum clean `M` flank on each side of a CIGAR indel (`#381`, shared with `AlleleSite`).
pub(crate) const MIN_FLANK_M: usize = 10;
/// ONT-only CIGAR indel flank length (`ID-08`); combined mismatches across both flanks `<= 2`.
const ONT_MIN_FLANK_M: usize = 7;

/// Mismatches allowed in each [`MIN_FLANK_M`] flank: 1 on `HiFi`, 2 on ONT.
pub(crate) const fn max_flank_mismatches(cfg: &PhasingConfig) -> usize {
    if cfg.allow_homopolymer_indels { 1 } else { 2 }
}

/// Mismatches of `flank` bases from reference `g` and read `q`; `None` out of bounds.
fn flank_mismatches(
    (ref_seq, seq): (&[u8], &[u8]),
    (g, q): (usize, usize),
    flank: usize,
) -> Option<usize> {
    let (a, b) = (seq.get(q..q + flank)?, ref_seq.get(g..g + flank)?);
    Some(
        a.iter()
            .zip(b)
            .filter(|(a, b)| !a.eq_ignore_ascii_case(b))
            .count(),
    )
}

/// Extract left-normalized `1..=15 bp` indels and walked exonic spans directly from `aln.cigar`.
pub(crate) fn scan_read_cigar_indels(
    chr: &IndexedChrom,
    seq: &[u8],
    aln: &LongReadAlignment,
    (strand, cfg): (SpliceStrand, &PhasingConfig),
    out: &mut ReadScan,
) {
    out.chrom_id = aln.chrom_id;
    let Some(first_sp) = aln.spans.first() else {
        return;
    };
    for sp in &aln.spans {
        if sp.end > sp.start.saturating_add(16) {
            out.walked.push((sp.start, sp.end));
        }
    }
    let (mut q_idx, mut span_idx, mut g_pos) = (0usize, 0usize, first_sp.start as usize);
    for (op_i, &word) in aln.cigar.iter().enumerate() {
        let (len, op) = ((word >> 4) as usize, word & 0xF);
        match op {
            CIGAR_OP_S => q_idx += len,
            CIGAR_OP_M => (q_idx, g_pos) = (q_idx + len, g_pos + len),
            CIGAR_OP_N => {
                span_idx += 1;
                g_pos = aln
                    .spans
                    .get(span_idx)
                    .map_or(g_pos + len, |s| s.start as usize);
            }
            CIGAR_OP_I | CIGAR_OP_D => {
                let is_ins = op == CIGAR_OP_I;
                if let Some(key) =
                    try_cigar_indel(chr, seq, aln, (op_i, g_pos, q_idx, len, is_ins), cfg)
                {
                    out.hits.push((key, strand));
                }
                if is_ins {
                    q_idx += len;
                } else {
                    g_pos += len;
                }
            }
            _ => {}
        }
    }
}

fn try_cigar_indel(
    chr: &IndexedChrom,
    seq: &[u8],
    aln: &LongReadAlignment,
    (op_i, g_pos, q_idx, len, is_ins): (usize, usize, usize, usize, bool),
    cfg: &PhasingConfig,
) -> Option<IndelKey> {
    let q_lo = (aln.q_start as usize).saturating_add(END_MARGIN_BP);
    let q_hi = (aln.q_end as usize).saturating_sub(END_MARGIN_BP);
    let in_q = q_idx >= q_lo && q_idx + if is_ins { len } else { 0 } <= q_hi;
    if !(1..=MAX_LR_INDEL_LEN).contains(&len)
        || !in_q
        || is_near_lr_sj(aln, g_pos, cfg.sj_margin)
        || !has_clean_indel_flanks(
            &aln.cigar,
            op_i,
            (&chr.ref_seq, seq),
            (g_pos, q_idx, len, is_ins),
            cfg.allow_homopolymer_indels,
        )
    {
        return None;
    }
    build_cigar_indel_key(
        aln.chrom_id,
        &chr.ref_seq,
        seq,
        (g_pos, q_idx, len, is_ins),
        cfg.allow_homopolymer_indels,
    )
}

/// Link phased indels back into singleton SNP phase sets (`< 300 bp` away).
pub(crate) fn link_indel_phase_sets(
    variants: &mut [DiscoveredRnaVariant],
    indels: &mut [DiscoveredRnaIndel],
    phase_sets: &mut Vec<PhaseSetSummary>,
) {
    for d in indels {
        if let Some(ps) = d.phase_set_1b
            && let Ok(i) =
                variants.binary_search_by_key(&(d.chrom_id, ps - 1), |v| (v.chrom_id, v.pos_0b))
            && variants[i].phase_set_1b.is_none()
        {
            let v = &mut variants[i];
            if d.pos_0b.abs_diff(v.pos_0b) < 300 && v.gq > 0 {
                v.alt_on_hap1 = true;
                upsert_singleton_phase_set(
                    phase_sets,
                    (v.chrom_id, v.alt_count, v.ref_count),
                    ps,
                    d.pos_0b + 1,
                );
            } else {
                (d.phase_set_1b, d.alt_on_hap1) = (None, false);
            }
        }
    }
}

pub(crate) fn upsert_singleton_phase_set(
    ps_list: &mut Vec<PhaseSetSummary>,
    (cid, alt_c, ref_c): (u8, u32, u32),
    ps: u32,
    indel_1b: u32,
) {
    if let Some(e) = ps_list
        .iter_mut()
        .find(|s| (s.chrom_id, s.phase_set_1b) == (cid, ps))
    {
        let start = (e.end_pos_1b + 1 - e.genomic_span_bp).min(ps).min(indel_1b);
        e.end_pos_1b = e.end_pos_1b.max(ps).max(indel_1b);
        e.genomic_span_bp = e.end_pos_1b.saturating_sub(start) + 1;
    } else {
        let (start, end) = (ps.min(indel_1b), ps.max(indel_1b));
        let mut s = PhaseSetSummary::default();
        (s.chrom_id, s.phase_set_1b, s.num_snps) = (cid, ps, 1);
        (s.end_pos_1b, s.genomic_span_bp) = (end, end.saturating_sub(start) + 1);
        (s.h1_reads, s.h2_reads) = (alt_c, ref_c);
        ps_list.push(s);
    }
}

/// Suppress alignment-artifact SNP calls within `+-3 bp` of high-confidence called indels (`#381`).
pub(crate) fn mask_indel_adjacent_snps(
    variants: &mut [DiscoveredRnaVariant],
    indels: &[DiscoveredRnaIndel],
) {
    // `(chrom, lo, hi, alt)` windows, sorted by `lo`: `indels` are in position order.
    let hc: Vec<(u8, u32, u32, u32)> = indels
        .iter()
        .filter(|d| d.delta_len != 0 && (d.hom_alt || d.gq >= 14) && d.alt_count >= 5)
        .map(|d| {
            let end = d
                .pos_0b
                .saturating_add(u32::try_from(d.ref_allele.len()).unwrap_or(1));
            (
                d.chrom_id,
                d.pos_0b.saturating_sub(3),
                end.saturating_add(3),
                d.alt_count,
            )
        })
        .collect();
    debug_assert!(hc.is_sorted_by_key(|w| (w.0, w.1)));
    let widest = hc.iter().map(|w| w.2 - w.1).max().unwrap_or(0);
    for v in variants {
        let at = (v.chrom_id, v.pos_0b);
        let from = hc.partition_point(|w| (w.0, w.1.saturating_add(widest)) < at);
        let masked = hc[from..]
            .iter()
            .take_while(|w| (w.0, w.1) <= at)
            .any(|&(_, _, hi, ind_alt)| v.pos_0b <= hi && v.alt_count < ind_alt);
        if masked {
            v.gq = 0;
        }
    }
}

/// Verify both sides of a CIGAR `I`/`D` are clean `M` runs: `>= 10 bp` (`<= 1` mm/side) on `HiFi`,
/// `>= 7 bp` (`left_mm + right_mm <= 2`) on ONT (`ID-08`; keeps shared [`MIN_FLANK_M`] at `10`).
fn has_clean_indel_flanks(
    cigar: &[u32],
    op_i: usize,
    (ref_seq, seq): (&[u8], &[u8]),
    (g_pos, q_idx, len, is_ins): (usize, usize, usize, bool),
    is_hifi: bool,
) -> bool {
    let min_flank = if is_hifi {
        MIN_FLANK_M
    } else {
        ONT_MIN_FLANK_M
    };
    let is_long_m = |w: Option<&u32>| {
        w.is_some_and(|&x| (x & 0xF) == CIGAR_OP_M && ((x >> 4) as usize) >= min_flank)
    };
    if op_i == 0 || !is_long_m(cigar.get(op_i - 1)) || !is_long_m(cigar.get(op_i + 1)) {
        return false;
    }
    let (right_q, right_g) = if is_ins {
        (q_idx + len, g_pos)
    } else {
        (q_idx, g_pos + len)
    };
    if q_idx < min_flank || g_pos < min_flank {
        return false;
    }
    let (Some(l_mm), Some(r_mm)) = (
        flank_mismatches(
            (ref_seq, seq),
            (g_pos - min_flank, q_idx - min_flank),
            min_flank,
        ),
        flank_mismatches((ref_seq, seq), (right_g, right_q), min_flank),
    ) else {
        return false;
    };
    if is_hifi {
        l_mm <= 1 && r_mm <= 1
    } else {
        l_mm + r_mm <= 2
    }
}

fn is_near_lr_sj(aln: &LongReadAlignment, g_pos: usize, sj_margin: u32) -> bool {
    if sj_margin == 0 || aln.junctions.is_empty() {
        return false;
    }
    let Ok(g) = u32::try_from(g_pos) else {
        return false;
    };
    aln.junctions
        .iter()
        .any(|j| g.abs_diff(j.donor_pos) < sj_margin || g.abs_diff(j.acceptor_pos) < sj_margin)
}

fn build_cigar_indel_key(
    chrom_id: u8,
    ref_seq: &[u8],
    seq: &[u8],
    (g_pos, q_idx, len, is_ins): (usize, usize, usize, bool),
    allow_homopolymer: bool,
) -> Option<IndelKey> {
    let anchor_pos = g_pos.checked_sub(1)?;
    let anchor = ref_seq.get(anchor_pos)?.to_ascii_uppercase();
    if !matches!(anchor, b'A' | b'C' | b'G' | b'T') {
        return None;
    }
    let (mut ref_a, mut alt_a) = (vec![anchor], vec![anchor]);
    if is_ins {
        let ins = seq.get(q_idx..q_idx + len)?;
        for &b in ins {
            let up = b.to_ascii_uppercase();
            if !matches!(up, b'A' | b'C' | b'G' | b'T') {
                return None;
            }
            alt_a.push(up);
        }
    } else {
        let del = ref_seq.get(g_pos..g_pos + len)?;
        for &b in del {
            let up = b.to_ascii_uppercase();
            if !matches!(up, b'A' | b'C' | b'G' | b'T') {
                return None;
            }
            ref_a.push(up);
        }
    }
    let (norm_pos, nr, na) = left_normalize_indel(ref_seq, anchor_pos, ref_a, alt_a)?;
    let core = if nr.len() > na.len() {
        &nr[1..]
    } else {
        &na[1..]
    };
    if !allow_homopolymer && is_homopolymer_context(ref_seq, norm_pos as usize, core) {
        return None;
    }
    Some(IndelKey {
        chrom_id,
        pos_0b: norm_pos,
        ref_allele: nr,
        alt_allele: na,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::aligner_long_cigar::encode_cigar_op;
    use crate::splicing::AlignedSpan;

    #[test]
    fn cigar_indel_scan_respects_platform_homopolymer_flag() {
        let mut ref_seq = vec![b'G'; 120];
        // Plant an AAAAA homopolymer at 40..45 and a non-homopolymer GT at 80..82.
        ref_seq[40..45].copy_from_slice(b"AAAAA");
        ref_seq[80..82].copy_from_slice(b"CT");
        let chr = IndexedChrom {
            ref_seq: ref_seq.clone(),
            ..IndexedChrom::default()
        };
        let mut seq = ref_seq[..41].to_vec();
        seq.extend_from_slice(&ref_seq[43..80]); // 2-bp homopolymer del at 41
        seq.extend_from_slice(&ref_seq[81..]); // 1-bp non-homopolymer del at 80
        let aln = LongReadAlignment {
            chrom_id: 0,
            start: 0,
            end: 120,
            q_start: 0,
            q_end: u32::try_from(seq.len()).unwrap_or(0),
            mapq: 60,
            spans: vec![AlignedSpan::new(0, 120, 117)],
            cigar: vec![
                encode_cigar_op(41, CIGAR_OP_M),
                encode_cigar_op(2, CIGAR_OP_D),
                encode_cigar_op(37, CIGAR_OP_M),
                encode_cigar_op(1, CIGAR_OP_D),
                encode_cigar_op(39, CIGAR_OP_M),
            ],
            ..LongReadAlignment::default()
        };
        let ont = PhasingConfig::default();
        let hifi = PhasingConfig {
            allow_homopolymer_indels: true,
            ..PhasingConfig::default()
        };
        let (mut scan_ont, mut scan_hifi) = (ReadScan::default(), ReadScan::default());
        scan_read_cigar_indels(
            &chr,
            &seq,
            &aln,
            (SpliceStrand::Forward, &ont),
            &mut scan_ont,
        );
        scan_read_cigar_indels(
            &chr,
            &seq,
            &aln,
            (SpliceStrand::Forward, &hifi),
            &mut scan_hifi,
        );
        assert_eq!(scan_ont.hits.len(), 1, "ONT skips homopolymer indel");
        assert_eq!(
            scan_hifi.hits.len(),
            2,
            "HiFi calls homopolymer + non-homopolymer indels"
        );
        assert_eq!(scan_hifi.hits[0].0.pos_0b, 39);
        assert_eq!(scan_hifi.hits[0].0.ref_allele, b"GAA");
        assert_eq!(scan_hifi.hits[0].0.alt_allele, b"G");
    }

    #[test]
    fn whole_genome_singleton_and_twelve_intervening_editing_sites_preserve_phase_block() {
        use crate::aligner::VariantSplicedIndex;
        use crate::phasing::{DiscoveredRnaVariant, VariantClass};
        use crate::phasing_mec::{reclassify_unphased_singleton, solve_phase_sets_and_tag_reads};
        let mk_v = |pos_0b: u32, (r, a): (u8, u8), (rc, ac): (u32, u32), gq: u8, class| {
            let (depth, af) = (rc + ac, f64::from(ac) / f64::from(rc + ac));
            DiscoveredRnaVariant {
                chrom_id: 0,
                pos_0b,
                ref_base: r,
                alt_base: a,
                ref_count: rc,
                alt_count: ac,
                depth,
                af,
                gq,
                strand: SpliceStrand::Forward,
                class,
                phase_set_1b: None,
                alt_on_hap1: false,
                linkage_r2: 0.0,
            }
        };
        for (r, a, rc, ac, gq, wg) in [
            (b'A', b'G', 21, 17, 99, true),
            (b'C', b'A', 22, 18, 99, true),
            (b'A', b'T', 20, 20, 99, false),
            (b'G', b'T', 10, 8, 45, false),
        ] {
            let mut v = mk_v(1_000, (r, a), (rc, ac), gq, VariantClass::GermlineHet);
            reclassify_unphased_singleton(&mut v, wg);
            assert_eq!((v.class, v.gq), (VariantClass::GermlineHet, gq));
        }
        let het = VariantClass::GermlineHet;
        let mut vars = vec![mk_v(100, (b'C', b'A'), (4, 4), 80, het)];
        vars.extend((0..12u32).map(|k| mk_v(200 + k * 20, (b'A', b'G'), (6, 2), 30, het)));
        vars.push(mk_v(600, (b'A', b'G'), (4, 4), 80, het));
        let obs = (0..8)
            .map(|r| {
                (0..14)
                    .map(|vi| (vi, r < [2, 4][usize::from(vi == 0 || vi == 13)]))
                    .collect()
            })
            .collect();
        let (ps, _) = solve_phase_sets_and_tag_reads(
            &VariantSplicedIndex::build(&[], &[], &[]),
            8,
            &mut vars,
            &obs,
        );
        assert_eq!(
            (
                ps.len(),
                vars[0].phase_set_1b,
                vars[13].phase_set_1b,
                vars[1].class
            ),
            (1, Some(101), Some(101), VariantClass::RnaEditAtoI)
        );
    }

    /// ID-08: ONT-only `min_flank_m = 7` with `left_mm + right_mm <= 2`, leaving shared
    /// `MIN_FLANK_M == 10` untouched for `AlleleSite` and `HiFi`.
    #[test]
    fn id08_ont_only_min_flank_7_and_combined_mm_cap() {
        assert_eq!(MIN_FLANK_M, 10);
        let ref_seq: Vec<u8> = (0..100).map(|i| b"ACGT"[i & 3]).collect();
        let chr = IndexedChrom {
            ref_seq: ref_seq.clone(),
            ..IndexedChrom::default()
        };
        let (ont, hifi) = (
            PhasingConfig::default(),
            PhasingConfig {
                allow_homopolymer_indels: true,
                ..PhasingConfig::default()
            },
        );
        // Exact 7M flanks around 2D: 42M 1I 7M 2D 7M 1D 40M (ref=99, q=97).
        let seq_clean = [
            &ref_seq[..42],
            &b"A"[..],
            &ref_seq[42..49],
            &ref_seq[51..58],
            &ref_seq[59..99],
        ]
        .concat();
        let mut aln = LongReadAlignment {
            end: 99,
            q_end: u32::try_from(seq_clean.len()).unwrap_or(0),
            mapq: 60,
            spans: vec![AlignedSpan::new(0, 99, 96)],
            cigar: [
                (42, CIGAR_OP_M),
                (1, CIGAR_OP_I),
                (7, CIGAR_OP_M),
                (2, CIGAR_OP_D),
                (7, CIGAR_OP_M),
                (1, CIGAR_OP_D),
                (40, CIGAR_OP_M),
            ]
            .map(|(l, o)| encode_cigar_op(l, o))
            .to_vec(),
            ..Default::default()
        };
        let flip = |b: u8| if b == b'A' { b'C' } else { b'A' };
        let has_2bp_del = |s: &[u8], a: &LongReadAlignment, cfg: &PhasingConfig| {
            let mut out = ReadScan::default();
            scan_read_cigar_indels(&chr, s, a, (SpliceStrand::Forward, cfg), &mut out);
            out.hits.iter().any(|(k, _)| k.ref_allele.len() == 3)
        };
        let mut seq_mm = seq_clean.clone();
        (seq_mm[44], seq_mm[51]) = (flip(seq_mm[44]), flip(seq_mm[51]));
        assert!(has_2bp_del(&seq_mm, &aln, &ont));
        assert!(!has_2bp_del(&seq_mm, &aln, &hifi));
        seq_mm[45] = flip(seq_mm[45]);
        assert!(!has_2bp_del(&seq_mm, &aln, &ont));
        aln.cigar[2] = encode_cigar_op(6, CIGAR_OP_M);
        assert!(!has_clean_indel_flanks(
            &aln.cigar,
            3,
            (&ref_seq, &seq_clean),
            (49, 50, 2, false),
            false
        ));
    }
}

//! CIGAR-based long-read indel pileup and platform-aware homopolymer filtering (`#381`).
//!
//! Reuses already-computed banded NW CIGAR ops (`I`/`D`, `1..=15 bp`) with Tan et al. (2015)
//! VCF left-normalization so ONT reads (~5 % error rate, where exact 9-mer flank walks fail)
//! and `PacBio` `HiFi` homopolymer indels are both recovered cleanly.

use rayon::prelude::*;

use crate::aligner::IndexedChrom;
use crate::aligner_long::LongReadAlignment;
use crate::aligner_long_cigar::{CIGAR_OP_D, CIGAR_OP_I, CIGAR_OP_M, CIGAR_OP_N, CIGAR_OP_S};
use crate::config::LongReadPlatform;
use crate::phasing::phasing_error::effective_platform;
use crate::phasing::{DiscoveredRnaVariant, PhaseSetSummary, PhasingConfig};
use crate::phasing_indel::{
    DiscoveredRnaIndel, IndelKey, ReadScan, infer_read_tx_strand, is_homopolymer_context,
    scan_read_indel_windows,
};
use crate::phasing_indel_geno::{IndelEvent, group_indel_events};
use crate::seq_flat::ReadSeqs;
use crate::short_vcf_indel::{indel_explains_base, left_normalize_indel};
use crate::splicing::SpliceStrand;

/// A candidate allele and its reads (index, transcript strand).
pub(crate) type IndelCand = (IndelKey, Vec<(usize, SpliceStrand)>);

/// Per-chromosome indel scan outputs, including reverse-read intervals on `OntCdna` for dual-strand
/// Fisher bias checking (empty on `Hifi` and `OntDrna`).
pub(crate) struct ChromIndelScan {
    pub(crate) cands: Vec<IndelCand>,
    pub(crate) starts: Vec<u64>,
    pub(crate) ends: Vec<u64>,
    pub(crate) rev_starts: Vec<u64>,
    pub(crate) rev_ends: Vec<u64>,
}

/// Packed events of some reads, and their interval bounds as in [`ChromIndelScan`].
type TaskScan = (Vec<IndelEvent>, [Vec<u64>; 4]);

/// Bounded-batch per-chromosome indel scan so 5M-read runs never pin all `ReadScan`s or
/// whole-genome singleton CIGAR indel hash maps in RAM simultaneously (`#378`, `#381`).
pub(crate) fn scan_chrom_indels<R: ReadSeqs + ?Sized>(
    chr: &IndexedChrom,
    (reads, alignments): (&R, &[Option<LongReadAlignment>]),
    (cid_us, r_list): (usize, &[u32]),
    (cfg, pre_oriented): (&PhasingConfig, bool),
    min_alt: usize,
) -> ChromIndelScan {
    const TASK_READS: usize = 1_024;
    let track_rev = effective_platform(cfg) == LongReadPlatform::OntCdna;
    let hi_bits = (cid_us as u64) << 32;
    let scan_task = |seq_buf: &mut Vec<u8>, task: &[u32]| {
        let mut out = TaskScan::default();
        for &r in task {
            let read = (reads, alignments, r as usize);
            let scan = scan_one_read_indels(chr, read, (cfg, pre_oriented), seq_buf);
            let is_rc = (alignments[r as usize].as_ref()).is_some_and(|a| a.is_rc);
            let [starts, ends, rev_starts, rev_ends] = &mut out.1;
            for &(lo, hi) in &scan.walked {
                let (lo, hi) = (hi_bits | u64::from(lo), hi_bits | u64::from(hi));
                starts.push(lo);
                ends.push(hi);
                if track_rev && is_rc {
                    rev_starts.push(lo);
                    rev_ends.push(hi);
                }
            }
            let events = (scan.hits.iter()).filter_map(|(key, st)| IndelEvent::new(key, r, *st));
            out.0.extend(events);
        }
        out
    };
    let (mut events, mut bounds) = TaskScan::default();
    for batch in r_list.chunks(256 * TASK_READS) {
        let parts: Vec<TaskScan> = batch
            .par_chunks(TASK_READS)
            .map_init(Vec::new, scan_task)
            .collect();
        for (part_events, part_bounds) in parts {
            events.extend(part_events);
            for (all, part) in bounds.iter_mut().zip(part_bounds) {
                all.extend(part);
            }
        }
    }
    let [starts, ends, rev_starts, rev_ends] = bounds;
    let chrom_id = u8::try_from(cid_us).unwrap_or(u8::MAX);
    let cands = group_indel_events(events, (chrom_id, &chr.ref_seq), min_alt);
    ChromIndelScan {
        cands,
        starts,
        ends,
        rev_starts,
        rev_ends,
    }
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

/// Mismatches allowed in each [`MIN_FLANK_M`] flank: explicit override, or 1 on `HiFi`, 2 on ONT.
pub(crate) const fn max_flank_mismatches(cfg: &PhasingConfig) -> usize {
    if let Some(m) = cfg.max_flank_mismatches {
        return m as usize;
    }
    if matches!(effective_platform(cfg), LongReadPlatform::Hifi) {
        1
    } else {
        2
    }
}

/// Mismatches of [`MIN_FLANK_M`] bases from reference `g` and read `q`; `None` out of bounds.
fn flank_mismatches((ref_seq, seq): (&[u8], &[u8]), (g, q): (usize, usize)) -> Option<usize> {
    let (a, b) = (
        seq.get(q..q + MIN_FLANK_M)?,
        ref_seq.get(g..g + MIN_FLANK_M)?,
    );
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
        || !has_clean_indel_flanks(
            &aln.cigar,
            op_i,
            (&chr.ref_seq, seq),
            (g_pos, q_idx, len, is_ins),
            max_flank_mismatches(cfg),
        )
    {
        return None;
    }
    let key = build_cigar_indel_key(
        aln.chrom_id,
        &chr.ref_seq,
        seq,
        (g_pos, q_idx, len, is_ins),
        cfg.allow_homopolymer_indels,
    )?;
    let plat = effective_platform(cfg);
    let is_1bp_del = key.ref_allele.len() == 2 && key.alt_allele.len() == 1;
    let sj_m = if cfg.sj_margin == 0 {
        0
    } else if plat == LongReadPlatform::OntDrna && is_1bp_del {
        cfg.sj_margin.max(8)
    } else {
        cfg.sj_margin
    };
    let end_pos = (key.pos_0b as usize).saturating_add(key.ref_allele.len());
    let near_sj = if plat == LongReadPlatform::Hifi {
        // HiFi repeat left-norm can shift anchor to +3 on a >=10M exon start (LONG-1: CA repeat
        // starting at +4); guard anchor < 3 bp and full sj_m on raw span + normalized end.
        let raw_end = g_pos.saturating_add(if is_ins { 0 } else { len });
        is_near_lr_sj(aln, key.pos_0b as usize, sj_m.min(3))
            || is_near_lr_sj(aln, g_pos, sj_m)
            || is_near_lr_sj(aln, raw_end, sj_m)
            || is_near_lr_sj(aln, end_pos, sj_m)
    } else {
        is_near_lr_sj(aln, key.pos_0b as usize, sj_m) || is_near_lr_sj(aln, end_pos, sj_m)
    };
    if near_sj {
        return None;
    }
    Some(key)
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

/// Whether `v` is only how the haplotype of `d` reads without its gap: both are phased alike, and
/// that haplotype has the ALT base there. Counts cannot tell: an indel read needs clean flanks.
fn is_shadow_of(ref_seq: &[u8], v: &DiscoveredRnaVariant, d: &DiscoveredRnaIndel) -> bool {
    // Reads over an unlinked SNV are tagged with its own position and ALT on H1.
    let own = v
        .phase_set_1b
        .map_or((v.pos_0b + 1, true), |ps| (ps, v.alt_on_hap1));
    let key = (d.pos_0b, &d.ref_allele[..], &d.alt_allele[..]);
    d.phase_set_1b.map(|ps| (ps, d.alt_on_hap1)) == Some(own)
        && indel_explains_base(ref_seq, key, v.pos_0b, v.alt_base)
}

/// Suppress alignment-artifact SNP calls within `+-3 bp` of high-confidence called indels (`#381`).
pub(crate) fn mask_indel_adjacent_snps(
    chroms: &[IndexedChrom],
    variants: &mut [DiscoveredRnaVariant],
    indels: &[DiscoveredRnaIndel],
) {
    // `(chrom, lo, hi, indel)` windows, sorted by `lo`: `indels` are in position order.
    let hc: Vec<(u8, u32, u32, &DiscoveredRnaIndel)> = indels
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
                d,
            )
        })
        .collect();
    debug_assert!(hc.is_sorted_by_key(|w| (w.0, w.1)));
    let widest = hc.iter().map(|w| w.2 - w.1).max().unwrap_or(0);
    for v in variants {
        let at = (v.chrom_id, v.pos_0b);
        let from = hc.partition_point(|w| (w.0, w.1.saturating_add(widest)) < at);
        let ref_seq = chroms
            .get(usize::from(v.chrom_id))
            .map_or(&[][..], |c| &c.ref_seq);
        let masked = hc[from..]
            .iter()
            .take_while(|w| (w.0, w.1) <= at)
            .any(|&(_, _, hi, d)| {
                v.pos_0b <= hi && (v.alt_count < d.alt_count || is_shadow_of(ref_seq, v, d))
            });
        if masked {
            v.gq = 0;
        }
    }
}

/// Verify both sides of a CIGAR `I`/`D` are clean `>= 10 bp` `M` runs (`<= max_mm` mismatches/side).
fn has_clean_indel_flanks(
    cigar: &[u32],
    op_i: usize,
    (ref_seq, seq): (&[u8], &[u8]),
    (g_pos, q_idx, len, is_ins): (usize, usize, usize, bool),
    max_mm: usize,
) -> bool {
    let is_long_m = |w: Option<&u32>| {
        w.is_some_and(|&x| (x & 0xF) == CIGAR_OP_M && ((x >> 4) as usize) >= MIN_FLANK_M)
    };
    if op_i == 0 || !is_long_m(cigar.get(op_i - 1)) || !is_long_m(cigar.get(op_i + 1)) {
        return false;
    }
    let (right_q, right_g) = if is_ins {
        (q_idx + len, g_pos)
    } else {
        (q_idx, g_pos + len)
    };
    if q_idx < MIN_FLANK_M || g_pos < MIN_FLANK_M {
        return false;
    }
    let (Some(l_mm), Some(r_mm)) = (
        flank_mismatches((ref_seq, seq), (g_pos - MIN_FLANK_M, q_idx - MIN_FLANK_M)),
        flank_mismatches((ref_seq, seq), (right_g, right_q)),
    ) else {
        return false;
    };
    l_mm <= max_mm && r_mm <= max_mm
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

    /// The reads of several parallel tasks: nothing lost, doubled or given to another read.
    #[test]
    fn chrom_indel_scan_keeps_every_read_in_order_across_tasks() {
        let ref_seq: Vec<u8> = b"ACGT".repeat(50);
        let seq = [&ref_seq[..80], &ref_seq[81..]].concat(); // 1-bp deletion at 80
        let n = 2_500u32; // more than two tasks
        let end_of = |i: u32| 120 + i % 70;
        let mut reads = crate::seq_flat::FlatSeqStore::new();
        let mut alns = Vec::new();
        for i in 0..n {
            let end = end_of(i);
            reads.push(&seq[..end as usize - 1]);
            let ops = [(80, CIGAR_OP_M), (1, CIGAR_OP_D), (end - 81, CIGAR_OP_M)];
            alns.push((i % 5 != 0).then(|| LongReadAlignment {
                end,
                q_end: end - 1,
                is_rc: i % 3 == 0,
                spans: vec![AlignedSpan::new(0, end, 0)],
                cigar: ops.map(|(len, op)| encode_cigar_op(len, op)).to_vec(),
                ..LongReadAlignment::default()
            }));
        }
        let chr = IndexedChrom {
            ref_seq,
            ..IndexedChrom::default()
        };
        let cfg = PhasingConfig {
            platform: Some(LongReadPlatform::OntCdna),
            ..PhasingConfig::default()
        };
        let r_list: Vec<u32> = (0..n).collect();
        let scan = scan_chrom_indels(&chr, (&reads, &alns), (2, &r_list), (&cfg, true), 1);
        let used: Vec<u32> = (0..n).filter(|i| i % 5 != 0).collect();
        let bounds = |rev: bool, at: &dyn Fn(u32) -> u32| -> Vec<u64> {
            let kept = used.iter().filter(|&i| !rev || i % 3 == 0);
            kept.map(|&i| 2 << 32 | u64::from(at(i))).collect()
        };
        assert_eq!(scan.starts, bounds(false, &|_| 0));
        assert_eq!(scan.ends, bounds(false, &end_of));
        assert_eq!(scan.rev_starts, bounds(true, &|_| 0));
        assert_eq!(scan.rev_ends, bounds(true, &end_of));
        assert_eq!(scan.cands.len(), 1);
        let alt_reads = scan.cands[0].1.iter().map(|r| r.0);
        assert!(alt_reads.eq(used.iter().map(|&i| i as usize)));
    }

    /// The haplotype of `G>GAC` reads as `T>A` three bases on. More reads show that base than the
    /// indel with clean flanks; on the other haplotype, or with another base, it is an SNV.
    #[test]
    fn snv_that_is_the_indel_haplotype_is_masked_whatever_its_count() {
        use crate::phasing::VariantClass;
        let chroms = [IndexedChrom {
            ref_seq: b"GACACGTGTGACTCTCAGCC".to_vec(),
            ..IndexedChrom::default()
        }];
        let strand = SpliceStrand::Unknown;
        let indel = DiscoveredRnaIndel {
            chrom_id: 0,
            pos_0b: 9,
            ref_allele: b"G".to_vec(),
            alt_allele: b"GAC".to_vec(),
            delta_len: 2,
            is_frameshift: true,
            ref_count: 47,
            alt_count: 97,
            depth: 179,
            af: 0.54,
            gq: 99,
            strand,
            phase_set_1b: Some(13),
            alt_on_hap1: true,
            hom_alt: false,
        };
        for (ps, on_h1, alt, masked) in [
            (None, false, b'A', true),
            (Some(13), true, b'A', true),
            (Some(13), false, b'A', false),
            (Some(13), true, b'G', false),
        ] {
            let mut v = [DiscoveredRnaVariant {
                chrom_id: 0,
                pos_0b: 12,
                ref_base: b'T',
                alt_base: alt,
                ref_count: 49,
                alt_count: 113,
                depth: 162,
                af: 0.70,
                gq: 99,
                strand,
                class: VariantClass::GermlineHet,
                phase_set_1b: ps,
                alt_on_hap1: on_h1,
                linkage_r2: 1.0,
            }];
            mask_indel_adjacent_snps(&chroms, &mut v, std::slice::from_ref(&indel));
            assert_eq!(v[0].gq == 0, masked, "{ps:?} {on_h1} {alt}");
        }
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
        let empty_idx = VariantSplicedIndex::build(&[], &[], &[]);
        let pcfg = PhasingConfig::default();
        for (r, a, rc, ac, gq, wg) in [
            (b'A', b'G', 21, 17, 99, true),
            (b'C', b'A', 22, 18, 99, true),
            (b'A', b'T', 20, 20, 99, false),
            (b'G', b'T', 10, 8, 45, false),
        ] {
            let mut v = mk_v(1_000, (r, a), (rc, ac), gq, VariantClass::GermlineHet);
            reclassify_unphased_singleton(&empty_idx, &mut v, wg, &pcfg, None);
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
        let alns = vec![None; 8];
        let (ps, _) = solve_phase_sets_and_tag_reads(&empty_idx, &alns, &mut vars, &obs, &pcfg);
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
}

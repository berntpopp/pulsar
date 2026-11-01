//! Multi-threaded RY-binned execution engine for [`VariantSplicedIndex`].

use rayon::prelude::*;
use serde::{Deserialize, Serialize};

use crate::aligner::{
    IndexedChrom, TemplateExonSeg, VIRTUAL_COORD_BASE, VariantSplicedIndex, unpack_virtual_coord,
};
use crate::binning::{BinningConfig, BucketWorkUnit, two_stage_radix_bin};
use crate::index::{ProbeQuery, probe_batch_sync};
use crate::realign::{
    BucketReadQuery, MAX_TEMPLATE_LEN, RealignTier, SplicedLocusTemplate, verify_bucket_cascade,
};
use crate::seq::{
    BucketSortKey, PackedRead2Bit, SYNCMER_K, extract_2bit_syncmers, extract_fragment_sort_key,
};
use crate::splicing::{
    AlignedSpan, CandidateJunction, DEFAULT_JACCARD_PSEUDOCOUNT, FragmentObservation,
    Fraser2JaccardRow, HaplotypeTag, OutriggerEventSummary, SpliceStrand, SpliceTensorConfig,
    SpliceTensorShard, compute_fraser2_jaccard, extract_outrigger_se_mxe, reduce_splice_shards,
};

/// Runtime alignment parameters for [`align_paired_batch`].
#[derive(Debug, Copy, Clone, Serialize, Deserialize)]
pub struct AlignConfig {
    pub max_subs_tier0: u8,
    pub max_edits: u8,
    pub max_intron_len: u32,
    pub min_splice_anchor: u16,
    pub jaccard_pseudocount: f64,
}

impl Default for AlignConfig {
    fn default() -> Self {
        Self {
            max_subs_tier0: 2,
            max_edits: 10,
            max_intron_len: 500_000,
            min_splice_anchor: 5,
            jaccard_pseudocount: DEFAULT_JACCARD_PSEUDOCOUNT,
        }
    }
}

/// Mapped coordinate summary for a single paired-end fragment (`0`-based half-open `[start, end)`).
#[derive(Debug, Copy, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct FragmentLocus {
    pub chrom_id: u8,
    pub start: u32,
    pub end: u32,
    pub edit_distance: u8,
    pub is_spliced: bool,
}

/// Complete batch alignment, genotyping, and inline `FRASER 2.0` / `Outrigger` output.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AlignBatchSummary {
    pub total_fragments: usize,
    pub mapped_fragments: usize,
    pub spliced_fragments: usize,
    pub tier0_verifications: usize,
    pub vcf_alt_phased_fragments: usize,
    pub loci: Vec<Option<FragmentLocus>>,
    pub jaccard_rows: Vec<Fraser2JaccardRow>,
    pub outrigger_events: OutriggerEventSummary,
}

/// Align a batch of paired-end fragments `(R1, R2)` end-to-end across Rayon threads.
#[must_use]
pub fn align_paired_batch(
    index: &VariantSplicedIndex,
    pairs: &[(PackedRead2Bit, PackedRead2Bit)],
    cfg: &AlignConfig,
) -> AlignBatchSummary {
    let keys: Vec<BucketSortKey> = pairs
        .par_iter()
        .enumerate()
        .map(|(i, (r1, r2))| {
            let fid = u32::try_from(i).unwrap_or(u32::MAX);
            extract_fragment_sort_key(r1, r2, fid)
        })
        .collect();

    let binned = two_stage_radix_bin(&keys, BinningConfig::default());
    let shard_results: Vec<WorkerResult> = binned
        .work_units
        .par_iter()
        .map(|unit| run_bucket_unit(index, pairs, &binned.sorted_keys, unit, cfg))
        .collect();

    finalize_batch_summary(pairs.len(), shard_results, cfg)
}

struct WorkerResult {
    shard: SpliceTensorShard,
    mapped: usize,
    spliced: usize,
    tier0_hits: usize,
    alt_phased: usize,
    loci: Vec<(usize, FragmentLocus)>,
}

fn finalize_batch_summary(
    total_fragments: usize,
    workers: Vec<WorkerResult>,
    cfg: &AlignConfig,
) -> AlignBatchSummary {
    let mut shards = Vec::with_capacity(workers.len());
    let mut mapped_fragments = 0usize;
    let mut spliced_fragments = 0usize;
    let mut tier0_verifications = 0usize;
    let mut vcf_alt_phased_fragments = 0usize;
    let mut loci = vec![None; total_fragments];

    for w in workers {
        mapped_fragments += w.mapped;
        spliced_fragments += w.spliced;
        tier0_verifications += w.tier0_hits;
        vcf_alt_phased_fragments += w.alt_phased;
        for (fid, loc) in w.loci {
            if fid < loci.len() {
                loci[fid] = Some(loc);
            }
        }
        shards.push(w.shard);
    }

    let tensor = reduce_splice_shards(&shards);
    let jaccard_rows = compute_fraser2_jaccard(&tensor, cfg.jaccard_pseudocount);
    let outrigger_events = extract_outrigger_se_mxe(&tensor, 5_000);

    AlignBatchSummary {
        total_fragments,
        mapped_fragments,
        spliced_fragments,
        tier0_verifications,
        vcf_alt_phased_fragments,
        loci,
        jaccard_rows,
        outrigger_events,
    }
}

fn run_bucket_unit(
    index: &VariantSplicedIndex,
    pairs: &[(PackedRead2Bit, PackedRead2Bit)],
    sorted_keys: &[BucketSortKey],
    unit: &BucketWorkUnit,
    cfg: &AlignConfig,
) -> WorkerResult {
    let mut shard = SpliceTensorShard::new(SpliceTensorConfig {
        min_anchor: cfg.min_splice_anchor,
    });
    let mut mapped = 0usize;
    let mut spliced = 0usize;
    let mut tier0_hits = 0usize;
    let mut alt_phased = 0usize;
    let mut loci = Vec::with_capacity(unit.end - unit.start);

    for key in &sorted_keys[unit.start..unit.end] {
        let fid = key.frag_id as usize;
        let Some((r1, r2)) = pairs.get(fid) else {
            continue;
        };
        let m1 = align_single_mate(index, r1, cfg);
        let m2 = align_single_mate(index, r2, cfg);
        if let Some(obs) = combine_mate_alignments(m1.as_ref(), m2.as_ref(), &mut tier0_hits) {
            mapped += 1;
            if !obs.frag.junctions.is_empty() {
                spliced += 1;
            }
            if obs.frag.haplotype == HaplotypeTag::AltH1 {
                alt_phased += 1;
            }
            shard.observe_fragment(&obs.frag);
            loci.push((fid, obs.locus));
        }
    }

    WorkerResult {
        shard,
        mapped,
        spliced,
        tier0_hits,
        alt_phased,
        loci,
    }
}

struct CombinedFragment {
    frag: FragmentObservation,
    locus: FragmentLocus,
}

fn combine_mate_alignments(
    m1: Option<&MateAlignment>,
    m2: Option<&MateAlignment>,
    tier0_hits: &mut usize,
) -> Option<CombinedFragment> {
    let primary = match (m1, m2) {
        (Some(a), Some(b)) => {
            if a.edit_distance <= b.edit_distance {
                a
            } else {
                b
            }
        }
        (Some(a), None) => a,
        (None, Some(b)) => b,
        (None, None) => return None,
    };
    let chrom_id = primary.chrom_id;
    let mut spans = Vec::with_capacity(4);
    let mut junctions = Vec::with_capacity(2);
    let mut alt_hits = 0u16;
    let mut best_ed = primary.edit_distance;

    for mate in [m1, m2].into_iter().flatten() {
        if mate.chrom_id == chrom_id {
            if mate.tier == RealignTier::Tier0HammingVcf {
                *tier0_hits += 1;
            }
            spans.extend_from_slice(&mate.spans);
            junctions.extend_from_slice(&mate.junctions);
            alt_hits += u16::from(mate.alt_matches);
            best_ed = best_ed.min(mate.edit_distance);
        }
    }
    let start = spans.iter().map(|s| s.start).min().unwrap_or(0);
    let end = spans.iter().map(|s| s.end).max().unwrap_or(start);
    let haplotype = if alt_hits > 0 {
        HaplotypeTag::AltH1
    } else {
        HaplotypeTag::Unknown
    };
    let is_spliced = !junctions.is_empty();

    Some(CombinedFragment {
        frag: FragmentObservation {
            chrom_id,
            haplotype,
            spans,
            junctions,
        },
        locus: FragmentLocus {
            chrom_id,
            start,
            end,
            edit_distance: best_ed,
            is_spliced,
        },
    })
}

struct MateAlignment {
    chrom_id: u8,
    edit_distance: u8,
    alt_matches: u8,
    tier: RealignTier,
    spans: Vec<AlignedSpan>,
    junctions: Vec<CandidateJunction>,
}

fn align_single_mate(
    index: &VariantSplicedIndex,
    read: &PackedRead2Bit,
    cfg: &AlignConfig,
) -> Option<MateAlignment> {
    if usize::from(read.len) < SYNCMER_K {
        return None;
    }
    let mut best = try_align_oriented(index, read, cfg);
    if best.as_ref().is_some_and(|m| m.edit_distance == 0) {
        return best;
    }
    if let Some(rev) = try_align_oriented(index, &read.revcomp(), cfg) {
        update_best_mate(&mut best, rev);
    }
    best
}

fn try_align_oriented(
    index: &VariantSplicedIndex,
    read: &PackedRead2Bit,
    cfg: &AlignConfig,
) -> Option<MateAlignment> {
    let syncs = extract_2bit_syncmers(read);
    if syncs.is_empty() {
        return None;
    }
    let queries: Vec<ProbeQuery> = syncs
        .iter()
        .map(|sm| ProbeQuery::new(sm.canonical_hash, 0, true))
        .collect();
    let probe_hits = probe_batch_sync(&index.hash_index, &queries);

    let mut g_hits: Vec<(u8, u16, u32)> = Vec::with_capacity(16);
    let mut v_hits: Vec<(u32, i32)> = Vec::with_capacity(8);
    for (sm, recs) in syncs.iter().zip(&probe_hits) {
        if recs.len() > 16 {
            continue;
        }
        for rec in recs {
            if rec.is_revcomp() != sm.is_revcomp {
                continue;
            }
            let fc = rec.flat_coord();
            if fc >= VIRTUAL_COORD_BASE {
                let (win_id, tpl_pos) = unpack_virtual_coord(fc);
                v_hits.push((win_id, i32::from(tpl_pos) - i32::from(sm.pos)));
            } else if let Some((cid, g_pos)) = index.resolve_genomic_coord(fc) {
                g_hits.push((cid, sm.pos, g_pos));
            }
        }
    }

    let mut best: Option<MateAlignment> = None;
    for (win_id, diag) in top_virtual_diagonals(&v_hits) {
        if let Some(cand) = verify_virtual_candidate(index, read, win_id, diag, cfg) {
            if cand.edit_distance == 0 {
                return Some(cand);
            }
            update_best_mate(&mut best, cand);
        }
    }
    for (chrom_id, diag) in top_genomic_diagonals(&g_hits) {
        if let Some(cand) = verify_genomic_candidate(index, read, chrom_id, diag, cfg) {
            if cand.edit_distance == 0 {
                return Some(cand);
            }
            update_best_mate(&mut best, cand);
        }
    }
    if best.as_ref().is_none_or(|b| b.edit_distance > 2)
        && let Some(rescued) = rescue_denovo_split_read(index, read, &g_hits, cfg)
    {
        update_best_mate(&mut best, rescued);
    }
    best
}

fn update_best_mate(best: &mut Option<MateAlignment>, cand: MateAlignment) {
    let replace = match best {
        None => true,
        Some(cur) => {
            cand.edit_distance < cur.edit_distance
                || (cand.edit_distance == cur.edit_distance
                    && !cand.junctions.is_empty()
                    && cur.junctions.is_empty())
        }
    };
    if replace {
        *best = Some(cand);
    }
}

fn top_virtual_diagonals(v_hits: &[(u32, i32)]) -> Vec<(u32, i32)> {
    let mut ranked: Vec<(u32, i32, u16)> = Vec::new();
    for &(wid, diag) in v_hits {
        if let Some(slot) = ranked
            .iter_mut()
            .find(|s| s.0 == wid && (s.1 - diag).abs() <= 4)
        {
            slot.2 += 1;
        } else {
            ranked.push((wid, diag, 1));
        }
    }
    ranked.sort_unstable_by_key(|a| core::cmp::Reverse(a.2));
    ranked.into_iter().take(3).map(|(w, d, _)| (w, d)).collect()
}

fn top_genomic_diagonals(g_hits: &[(u8, u16, u32)]) -> Vec<(u8, u32)> {
    let mut ranked: Vec<(u8, u32, u16)> = Vec::new();
    for &(cid, r_pos, g_pos) in g_hits {
        let diag = g_pos.saturating_sub(u32::from(r_pos));
        if let Some(slot) = ranked
            .iter_mut()
            .find(|s| s.0 == cid && s.1.abs_diff(diag) <= 8)
        {
            slot.2 += 1;
        } else {
            ranked.push((cid, diag, 1));
        }
    }
    ranked.sort_unstable_by_key(|a| core::cmp::Reverse(a.2));
    ranked.into_iter().take(3).map(|(c, d, _)| (c, d)).collect()
}

fn verify_virtual_candidate(
    index: &VariantSplicedIndex,
    read: &PackedRead2Bit,
    win_id: u32,
    diag: i32,
    cfg: &AlignConfig,
) -> Option<MateAlignment> {
    let win = index.virtual_windows.get(win_id as usize)?;
    #[expect(clippy::cast_sign_loss, reason = "clamped >= 0")]
    let stagger = u16::try_from(diag.max(0) as u32).unwrap_or(0);
    let q = [BucketReadQuery {
        read: *read,
        stagger_offset: stagger,
    }];
    let res = verify_bucket_cascade(&win.template, &q, cfg.max_subs_tier0, cfg.max_edits)[0];
    if res.edit_distance > cfg.max_edits {
        return None;
    }
    let (spans, junctions) =
        project_template_segments(&win.segments, stagger, u16::from(read.len), win.strand);
    if spans.is_empty() {
        return None;
    }
    Some(MateAlignment {
        chrom_id: win.chrom_id,
        edit_distance: res.edit_distance,
        alt_matches: res.vcf_alt_matches,
        tier: res.tier,
        spans,
        junctions,
    })
}

fn verify_genomic_candidate(
    index: &VariantSplicedIndex,
    read: &PackedRead2Bit,
    chrom_id: u8,
    diag: u32,
    cfg: &AlignConfig,
) -> Option<MateAlignment> {
    let pad = 16u32;
    let tpl_g_start = diag.saturating_sub(pad);
    let stagger = u16::try_from(diag - tpl_g_start).unwrap_or(0);
    let win_len = (usize::from(read.len) + 48).min(MAX_TEMPLATE_LEN);
    let (tpl, actual_start) = index.make_genomic_template(chrom_id, tpl_g_start, win_len)?;
    let q = [BucketReadQuery {
        read: *read,
        stagger_offset: stagger,
    }];
    let res = verify_bucket_cascade(&tpl, &q, cfg.max_subs_tier0, cfg.max_edits)[0];
    if res.edit_distance > cfg.max_edits {
        return None;
    }
    let g_pos = actual_start + u32::from(stagger);
    let r_len_u16 = u16::from(read.len);
    let r_len_u32 = u32::from(r_len_u16);
    Some(MateAlignment {
        chrom_id,
        edit_distance: res.edit_distance,
        alt_matches: res.vcf_alt_matches,
        tier: res.tier,
        spans: vec![AlignedSpan::new(g_pos, g_pos + r_len_u32, r_len_u16)],
        junctions: Vec::new(),
    })
}

fn project_template_segments(
    segments: &[TemplateExonSeg],
    tpl_start: u16,
    read_len: u16,
    strand: SpliceStrand,
) -> (Vec<AlignedSpan>, Vec<CandidateJunction>) {
    let q_s = u32::from(tpl_start);
    let q_e = q_s + u32::from(read_len);
    let mut spans: Vec<AlignedSpan> = Vec::new();
    let mut junctions: Vec<CandidateJunction> = Vec::new();

    for seg in segments {
        let s_s = u32::from(seg.tpl_offset);
        let s_e = s_s + u32::from(seg.len);
        let ov_s = q_s.max(s_s);
        let ov_e = q_e.min(s_e);
        if ov_e > ov_s {
            let g_s = seg.genomic_start + (ov_s - s_s);
            let len_u16 = u16::try_from(ov_e - ov_s).unwrap_or(0);
            if let Some(prev) = spans.last()
                && g_s > prev.end
            {
                junctions.push(CandidateJunction::new(
                    prev.end,
                    g_s,
                    prev.matched_bases,
                    len_u16,
                    strand,
                ));
            }
            spans.push(AlignedSpan::new(g_s, g_s + u32::from(len_u16), len_u16));
        }
    }
    (spans, junctions)
}

fn rescue_denovo_split_read(
    index: &VariantSplicedIndex,
    read: &PackedRead2Bit,
    g_hits: &[(u8, u16, u32)],
    cfg: &AlignConfig,
) -> Option<MateAlignment> {
    if g_hits.len() < 2 {
        return None;
    }
    let mut sorted = g_hits.to_vec();
    sorted.sort_unstable_by_key(|h| (h.0, h.1, h.2));

    let mut best: Option<MateAlignment> = None;
    for (i, &(c1, p1, g1)) in sorted.iter().enumerate() {
        let d1 = g1.saturating_sub(u32::from(p1));
        for &(c2, p2, g2) in &sorted[i + 1..] {
            if c1 != c2 || p2 <= p1 + 8 {
                continue;
            }
            let d2 = g2.saturating_sub(u32::from(p2));
            if d2 <= d1 + 40 || (d2 - d1) > cfg.max_intron_len {
                continue;
            }
            if let Some(chr) = index.chroms.get(usize::from(c1))
                && let Some(cand) = scan_split_breakpoint(chr, c1, read, (p1, p2, d1, d2), cfg)
            {
                update_best_mate(&mut best, cand);
                if best.as_ref().is_some_and(|b| b.edit_distance == 0) {
                    return best;
                }
            }
        }
    }
    best
}

fn scan_split_breakpoint(
    chr: &IndexedChrom,
    chrom_id: u8,
    read: &PackedRead2Bit,
    pair: (u16, u16, u32, u32),
    cfg: &AlignConfig,
) -> Option<MateAlignment> {
    let (p1, p2, d1, d2) = pair;
    let m = usize::from(read.len);
    let min_a = usize::from(cfg.min_splice_anchor).max(5);
    let b_lo = (usize::from(p1) + 5).max(min_a);
    let b_hi = (usize::from(p2) + SYNCMER_K).min(m.saturating_sub(min_a));
    if b_lo > b_hi {
        return None;
    }

    let mut best: Option<MateAlignment> = None;
    for b in b_lo..=b_hi {
        let Ok(b_u32) = u32::try_from(b) else {
            continue;
        };
        let donor = d1 + b_u32;
        let acceptor = d2 + b_u32;
        let Some(strand) = classify_dual_allele_motif(chr, donor as usize, acceptor as usize)
        else {
            continue;
        };
        if let Some(cand) =
            evaluate_denovo_junction(chr, chrom_id, read, (donor, acceptor, b, strand), cfg)
        {
            let done = cand.edit_distance == 0;
            update_best_mate(&mut best, cand);
            if done {
                break;
            }
        }
    }
    best
}

fn evaluate_denovo_junction(
    chr: &IndexedChrom,
    chrom_id: u8,
    read: &PackedRead2Bit,
    junc: (u32, u32, usize, SpliceStrand),
    cfg: &AlignConfig,
) -> Option<MateAlignment> {
    let (donor, acceptor, b, strand) = junc;
    let m = usize::from(read.len);
    let right_len = m - b;
    let du = donor as usize;
    let au = acceptor as usize;
    if du < b || au + right_len > chr.ref_seq.len() {
        return None;
    }

    let mut tpl_ref = Vec::with_capacity(m);
    let mut tpl_alt = Vec::with_capacity(m);
    tpl_ref.extend_from_slice(&chr.ref_seq[du - b..du]);
    tpl_ref.extend_from_slice(&chr.ref_seq[au..au + right_len]);
    tpl_alt.extend_from_slice(&chr.alt_seq[du - b..du]);
    tpl_alt.extend_from_slice(&chr.alt_seq[au..au + right_len]);

    let tpl = SplicedLocusTemplate::from_ref_alt_ascii(&tpl_ref, &tpl_alt);
    let q = [BucketReadQuery {
        read: *read,
        stagger_offset: 0,
    }];
    let res = verify_bucket_cascade(&tpl, &q, cfg.max_subs_tier0, cfg.max_edits)[0];
    if res.edit_distance > cfg.max_edits {
        return None;
    }
    let left_u16 = u16::try_from(b).unwrap_or(0);
    let right_u16 = u16::try_from(right_len).unwrap_or(0);

    Some(MateAlignment {
        chrom_id,
        edit_distance: res.edit_distance,
        alt_matches: res.vcf_alt_matches,
        tier: res.tier,
        spans: vec![
            AlignedSpan::new(donor - u32::from(left_u16), donor, left_u16),
            AlignedSpan::new(acceptor, acceptor + u32::from(right_u16), right_u16),
        ],
        junctions: vec![CandidateJunction::new(
            donor, acceptor, left_u16, right_u16, strand,
        )],
    })
}

fn classify_dual_allele_motif(
    chr: &IndexedChrom,
    donor: usize,
    acceptor: usize,
) -> Option<SpliceStrand> {
    if donor + 2 > chr.ref_seq.len() || acceptor < 2 || acceptor > chr.ref_seq.len() {
        return None;
    }
    let matches_at =
        |pos: usize, target: u8| chr.ref_seq[pos] == target || chr.alt_seq[pos] == target;
    if matches_at(donor, b'G')
        && (matches_at(donor + 1, b'T') || matches_at(donor + 1, b'C'))
        && matches_at(acceptor - 2, b'A')
        && matches_at(acceptor - 1, b'G')
    {
        return Some(SpliceStrand::Forward);
    }
    if matches_at(donor, b'C')
        && matches_at(donor + 1, b'T')
        && (matches_at(acceptor - 2, b'A') || matches_at(acceptor - 2, b'G'))
        && matches_at(acceptor - 1, b'C')
    {
        return Some(SpliceStrand::Reverse);
    }
    None
}

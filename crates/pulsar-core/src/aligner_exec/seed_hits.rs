//! Syncmer seed collection for one mate: forward hits, and the opposite-strand hits replayed for
//! the other mate's orientation without re-probing the hash index.

use super::{AlignScratch, MAX_SEED_OCCURRENCES};
use crate::aligner::{
    VIRTUAL_COORD_BASE, VariantSplicedIndex, is_excessive_genomic_repeat, unpack_virtual_coord,
};
use crate::index::ProbeQuery;
use crate::index_dense::{prefetch_dense_offsets, prefetch_dense_run, probe_dense_into};
use crate::seq::{PackedRead2Bit, extract_2bit_syncmers_into};

pub(super) fn collect_seed_hits(
    index: &VariantSplicedIndex,
    read: &PackedRead2Bit,
    scratch: &mut AlignScratch,
) {
    extract_2bit_syncmers_into(read, &mut scratch.syncmers);
    scratch.g_hits.clear();
    scratch.v_hits.clear();
    scratch.opp_hits.clear();
    scratch.repeat_capped = false;
    (scratch.fwd_seeds, scratch.opp_seeds) = (0, 0);
    if scratch.syncmers.is_empty() {
        return;
    }
    let view = index.hash_index.as_view();
    let n_b = view.num_buckets();
    // Two dependent loads per seed (offsets, then records): prefetch each level for all seeds.
    for sm in &scratch.syncmers {
        prefetch_dense_offsets(
            view,
            ProbeQuery::new(sm.canonical_hash, 0).bucket_index(n_b),
        );
    }
    for sm in &scratch.syncmers {
        prefetch_dense_run(
            view,
            ProbeQuery::new(sm.canonical_hash, 0).bucket_index(n_b),
        );
    }
    for (sm_idx, sm) in scratch.syncmers.iter().enumerate() {
        scratch.raw_hits.clear();
        let q = ProbeQuery::new(sm.canonical_hash, 0);
        let _ = probe_dense_into(view, &q, MAX_SEED_OCCURRENCES, &mut scratch.raw_hits);
        if is_excessive_genomic_repeat(&scratch.raw_hits, MAX_SEED_OCCURRENCES) {
            scratch.repeat_capped = true;
            continue;
        }
        #[expect(clippy::cast_possible_truncation, reason = "syncmers.len() < 192")]
        let idx_u16 = sm_idx as u16;
        let n_opp = scratch.opp_hits.len();
        let n_all = scratch.raw_hits.len();
        for rec in &scratch.raw_hits {
            let fc = rec.flat_coord();
            if rec.is_revcomp() != sm.is_revcomp {
                scratch.opp_hits.push((idx_u16, sm.pos, fc));
                continue;
            }
            push_seed_hit(index, fc, sm.pos, &mut scratch.v_hits, &mut scratch.g_hits);
        }
        let opp = scratch.opp_hits.len() - n_opp;
        scratch.opp_seeds += u16::from(opp > 0);
        scratch.fwd_seeds += u16::from(opp < n_all);
    }
}

pub(super) fn populate_opp_seed_hits(
    index: &VariantSplicedIndex,
    read_len: u8,
    scratch: &mut AlignScratch,
) {
    scratch.g_hits.clear();
    scratch.v_hits.clear();
    let max_pos = u16::from(read_len).saturating_sub(21);
    let mut end = scratch.opp_hits.len();
    while end > 0 {
        let sm_idx = scratch.opp_hits[end - 1].0;
        let mut start = end - 1;
        while start > 0 && scratch.opp_hits[start - 1].0 == sm_idx {
            start -= 1;
        }
        for &(_, sm_pos, fc) in &scratch.opp_hits[start..end] {
            let rc_pos = max_pos.saturating_sub(sm_pos);
            push_seed_hit(index, fc, rc_pos, &mut scratch.v_hits, &mut scratch.g_hits);
        }
        end = start;
    }
}

#[inline]
fn push_seed_hit(
    index: &VariantSplicedIndex,
    fc: u32,
    r_pos: u16,
    v_hits: &mut Vec<(u32, i32, u16)>,
    g_hits: &mut Vec<(u8, u16, u32)>,
) {
    if fc >= VIRTUAL_COORD_BASE {
        let (win_id, tpl_pos) = unpack_virtual_coord(fc);
        v_hits.push((win_id, i32::from(tpl_pos) - i32::from(r_pos), r_pos));
    } else if let Some((cid, g_pos)) = index.resolve_genomic_coord(fc) {
        g_hits.push((cid, r_pos, g_pos));
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::aligner::*;
    use crate::aligner_verify::{top_genomic_diagonals, top_virtual_diagonals};
    use crate::realign::SplicedLocusTemplate;
    use crate::seq::mix64;
    use crate::splicing::SpliceStrand;

    #[test]
    fn opp_hits_and_top_diagonals_invariants() {
        let seq: Vec<u8> = (0..1_200u64)
            .map(|i| b"ACGT"[(mix64(i ^ 0x1234_5678) & 3) as usize])
            .collect();
        let ctg = IndexContig {
            name: "c1".into(),
            seq: seq.clone(),
        };
        let tx = IndexTranscript {
            chrom_id: 0,
            strand: SpliceStrand::Forward,
            exons: vec![(100, 350), (600, 900)],
        };
        let (ctgs, txs) = (core::slice::from_ref(&ctg), core::slice::from_ref(&tx));
        let idx = VariantSplicedIndex::build(ctgs, &[], txs);
        let (mut s1, mut s2) = (AlignScratch::default(), AlignScratch::default());
        let junc = [&seq[260..350], &seq[600..610]].concat();
        for raw in [&seq[120..220], &junc[..], &seq[620..720]] {
            let r = PackedRead2Bit::from_ascii(raw, &[b'I'; 100]);
            for (a, b) in [(&r, &r.revcomp()), (&r.revcomp(), &r)] {
                collect_seed_hits(&idx, a, &mut s1);
                populate_opp_seed_hits(&idx, b.len, &mut s1);
                collect_seed_hits(&idx, b, &mut s2);
                assert_eq!((&s1.v_hits, &s1.g_hits), (&s2.v_hits, &s2.g_hits));
            }
        }
        let mut g: Vec<_> = (0..40u32).map(|i| (0, 0, 1_000 + i * 100)).collect();
        g.extend([(0, 10, 50_010), (0, 60, 50_060)]);
        let (g_top, n_g) = top_genomic_diagonals(&g, false);
        assert_eq!((n_g, g_top[0].0.diag1, g_top[0].1), (6, 50_000, 2));
        let mut v: Vec<_> = (0..40i32).map(|i| (0, i * 30, 0)).collect();
        v.extend([(7, 120, 10), (7, 120, 50)]);
        assert_eq!(top_virtual_diagonals(&v, &[], 100).0[0], (7, 120, 120, 10));
    }

    /// Two isoforms agree up to base 100. A read with a deletion lies on a second diagonal behind
    /// it, and only there crosses the junction that differs: both isoforms must be tried.
    #[test]
    fn isoforms_that_differ_after_a_deletion_are_two_candidates() {
        let seg = |tpl_offset, genomic_start| TemplateExonSeg {
            tpl_offset,
            genomic_start,
            len: 100,
        };
        let windows = [2_000, 3_000].map(|exon2| VirtualTranscriptWindow {
            chrom_id: 0,
            strand: SpliceStrand::Forward,
            template: SplicedLocusTemplate::from_ref_alt_ascii(&[b'A'; 200], &[b'A'; 200]),
            segments: vec![seg(0, 1_000), seg(100, exon2)],
        });
        let n_cands = |diag2| {
            let hits = [(0, 0, 0), (0, diag2, 70), (1, 0, 0), (1, diag2, 70)];
            top_virtual_diagonals(&hits, &windows, 100).1
        };
        assert_eq!((n_cands(0), n_cands(10)), (1, 2));
    }
}

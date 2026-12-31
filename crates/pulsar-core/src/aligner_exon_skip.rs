//! Exon-skipping junctions with an exact 8-11 bp overhang, at any intron length. The de novo scan
//! reaches 2.5 kb for so short an overhang and the pairing of annotated sites needs 12 bp, so such a
//! read was written as the inclusion junction with a 1-4 bp stub and an insertion. Here the
//! overhang is tested only where the annotated introns of its own gene lead, a few sites instead of
//! every one within `max_intron_len`.

use crate::aligner::IndexedChrom;
use crate::aligner_long_cigar::sync_junction_anchors;
use crate::aligner_mate::{MAX_MATE_SPANS, MateAlignment};
use crate::aligner_rescue::{
    CoreContext, OverhangHit, count_block_edits, eval_left_splice, eval_right_splice, overhang_qual,
};
use crate::aligner_site_pair::{
    MIN_PAIR_OVERHANG, SITE_SLACK, Site, read_equals_ref, site_positions, span_read_end,
};
use crate::aligner_verify::diff_dual_chunk;
use crate::aligner_virtual::MIN_SKIP_OVERHANG;
use crate::seq::PackedRead2Bit;
use crate::splice_motif::{classify_dual_allele_motif, denovo_overhang_penalty};
use crate::splicing::{AlignedSpan, CandidateJunction, SpliceStrand};

/// Partner sites tested per read end: at most `16 / 4^8 = 2e-4` chance fits of 8 bp.
const MAX_SKIP_PARTNERS: usize = 16;

fn at_site(table: &[Site], p: u32) -> &[Site] {
    let t = &table[table.partition_point(|s| s.0 < p)..];
    &t[..t.partition_point(|s| s.0 == p)]
}

/// Far ends of the introns that start (`right`) or end at `site` and skip one or more annotated
/// exons, fewest first. An annotated intron `site -> x` leads to the exon at `x`; the next splice
/// site along that exon starts further introns, whose far ends are the partners.
fn skip_partners(chr: &IndexedChrom, site: u32, right: bool) -> Vec<u32> {
    let near = [&chr.annotated_acceptors, &chr.annotated_donors][usize::from(right)];
    let mut path: Vec<Site> = at_site(near, site).to_vec();
    let first = path.len();
    let mut next = 0;
    while let Some(&(_, x, strand)) = path.get(next)
        && path.len() < first + MAX_SKIP_PARTNERS
    {
        next += 1;
        let i = near.partition_point(|s| s.0 < x);
        let exon_end = if right {
            near[i..].iter().find(|s| s.2 == strand)
        } else {
            near[..i].iter().rfind(|s| s.2 == strand)
        };
        for &hop in exon_end.map_or(&[][..], |s| at_site(near, s.0)) {
            if hop.2 == strand && !path.iter().any(|p| p.1 == hop.1) {
                path.push(hop);
            }
        }
    }
    let mut out: Vec<u32> = path[first..].iter().map(|s| s.1).collect();
    out.truncate(MAX_SKIP_PARTNERS);
    out
}

/// Whether the annotated junction of `hit` explains the overhang up to the read end with at most one
/// mismatch, also where the extension stopped at a mismatch 1-3 bp before the end.
fn known_explains_end(ctx: &CoreContext<'_>, hit: &OverhangHit, right: bool) -> bool {
    let outer = hit.chain.map_or(hit.span, |(_, s)| s);
    let rest = if right {
        let len = usize::from(ctx.read.len).saturating_sub(hit.r_outer);
        Some((hit.r_outer, outer.end as usize, len))
    } else {
        let g = (outer.start as usize).checked_sub(hit.r_outer);
        g.map(|g| (0, g, hit.r_outer))
    };
    let on_contig = |&(_, g, len): &(usize, usize, usize)| g + len <= ctx.chr.ref_seq.len();
    hit.penalty == 0
        && rest.filter(on_contig).is_some_and(|(r, g, len)| {
            (hit.edits).saturating_add(count_block_edits(ctx, r, g, len).0) <= 1
        })
}

/// Go back to the annotated junction (`known`) if it explains the overhang with at most one mismatch
/// and the de novo search came up with a skip of annotated exons instead. An exon further on that
/// starts like the next one fits a read with a variant there without a mismatch: no evidence for a
/// skip, whatever the length of the overhang.
pub(crate) fn prefer_known_to_skip(
    ctx: &CoreContext<'_>,
    known: Option<(i32, OverhangHit)>,
    right: bool,
    best: &mut Option<(i32, OverhangHit)>,
) {
    let is_skip = |h: &OverhangHit| {
        h.penalty > 0
            && !at_site(&ctx.chr.annotated_donors, h.junc.0).is_empty()
            && !at_site(&ctx.chr.annotated_acceptors, h.junc.1).is_empty()
    };
    if best.is_some_and(|(_, h)| is_skip(&h))
        && known.is_some_and(|(_, h)| known_explains_end(ctx, &h, right))
    {
        *best = known;
    }
}

/// Try the exon-skipping junctions of an annotated site at which the exon core ends (`right`) or
/// starts, for an overhang of 8-11 bp that they explain exactly up to the read end.
pub(crate) fn try_exon_skip_overhang(
    ctx: &CoreContext<'_>,
    (core_l, core_r): (usize, usize),
    right: bool,
    best: &mut Option<(i32, OverhangHit)>,
) {
    let m = usize::from(ctx.read.len);
    let min_a = usize::from(ctx.cfg.min_splice_anchor).max(5);
    let (lens, table) = if right {
        (
            m.saturating_sub(MIN_PAIR_OVERHANG - 1)..=m.saturating_sub(MIN_SKIP_OVERHANG),
            &ctx.chr.annotated_donors,
        )
    } else {
        (
            MIN_SKIP_OVERHANG..=MIN_PAIR_OVERHANG - 1,
            &ctx.chr.annotated_acceptors,
        )
    };
    // As in the pairing of annotated sites: the core may run past the site it ends at.
    let (b_lo, b_hi) = if right {
        (
            core_r.saturating_sub(SITE_SLACK).max(core_l + min_a),
            core_r + 4,
        )
    } else {
        (
            core_l.saturating_sub(4),
            (core_l + SITE_SLACK).min(core_r.saturating_sub(min_a)),
        )
    };
    let (b_lo, b_hi) = (b_lo.max(*lens.start()), b_hi.min(*lens.end()));
    let at = |b: usize| u32::try_from(ctx.diag + i64::try_from(b).unwrap_or(0));
    let (true, Ok(lo), Ok(hi)) = (ctx.pair_sites && b_lo <= b_hi, at(b_lo), at(b_hi)) else {
        return;
    };
    for site in site_positions(table, lo, hi) {
        let b = b_lo + (site - lo) as usize;
        for x in skip_partners(ctx.chr, site, right) {
            if let Some(hit) = eval_skip(ctx, (b, site, x), right)
                && best.is_none_or(|(q, _)| hit.0 > q)
            {
                *best = Some(hit);
            }
        }
    }
}

fn eval_skip(
    ctx: &CoreContext<'_>,
    (b, site, x): (usize, u32, u32),
    right: bool,
) -> Option<(i32, OverhangHit)> {
    if site.abs_diff(x) > ctx.cfg.max_intron_len {
        return None;
    }
    let (d, a) = if right { (site, x) } else { (x, site) };
    let (du, au) = (d as usize, a as usize);
    let strand = classify_dual_allele_motif(ctx.chr, du, au)?;
    let eval = [eval_left_splice, eval_right_splice][usize::from(right)];
    let mut hit = eval(ctx, b, (d, a, strand), MIN_SKIP_OVERHANG, false)?;
    let end = if right { usize::from(ctx.read.len) } else { 0 };
    let len = hit.r_outer.abs_diff(b);
    if hit.r_outer != end {
        return None;
    }
    let pen = denovo_overhang_penalty(ctx.chr, (du, au, strand), len, hit.edits, true)?;
    hit.penalty = pen - u8::from(ctx.cfg.junction.exact_annot && pen == 2);
    Some((overhang_qual(len, hit.edits), hit))
}

/// Turn an insertion at a junction back into the annotated exon it is a copy of. A read through a
/// 3-15 bp exon with one unannotated junction (the next exon is skipped) has no seed in that exon, so
/// it was written as the junction that skips it plus an insertion of its bases.
pub(crate) fn restore_inserted_exon(
    chr: &IndexedChrom,
    read: &PackedRead2Bit,
    mate: &mut MateAlignment,
) {
    let (indels, n_ind) = mate.indels_u16();
    let indels = &indels[..n_ind];
    if mate.junc_cnt == 0
        || usize::from(mate.span_cnt) >= MAX_MATE_SPANS
        || !indels.iter().any(|i| i.1 <= -3)
    {
        return;
    }
    let read = if mate.is_rc { read.revcomp() } else { *read };
    let (mut cur, mut next) = (usize::from(mate.r_start), 0);
    for junc in 0..usize::from(mate.junc_cnt) {
        let (sp, intron) = (mate.spans[junc], mate.junctions[junc]);
        cur = span_read_end(indels, &mut next, cur, (sp.end - sp.start) as usize);
        let Some(&(ins_pos, delta)) = indels.get(next).filter(|i| i.1 <= -3) else {
            continue;
        };
        // The insertion may have moved right over `slid` bases that the exon and the next one share.
        let (len, acc) = (delta.unsigned_abs(), intron.acceptor_pos as usize);
        let bp = usize::from(len);
        let slid = usize::from(ins_pos).checked_sub(cur);
        let Some(slid) = slid.filter(|&t| t <= bp) else {
            continue;
        };
        let fits = |start: u32| {
            read_equals_ref(chr, &read, cur, (start as usize, bp))
                && read_equals_ref(chr, &read, cur + bp, (acc, slid))
        };
        let ends = (intron.donor_pos, intron.acceptor_pos);
        if let Some((start, strand)) = inserted_exon(chr, ends, u32::from(len), fits) {
            // `fits` accepts a VCF ALT and a read `N`: count them as in any other block.
            let count = |q, g, n| {
                let (err, alt) = diff_dual_chunk(chr, &read, q, g, n);
                [err, alt].map(|w| u8::try_from(w.count_ones()).unwrap_or(u8::MAX))
            };
            let new = [count(cur, start as usize, bp), count(cur + bp, acc, slid)];
            let old = count(cur, acc, slid);
            let update = |v: u8, i: usize| (v + new[0][i] + new[1][i]).saturating_sub(old[i]);
            mate.edit_distance = update(mate.edit_distance, 0);
            mate.core_edits = update(mate.core_edits, 0);
            mate.alt_matches = update(mate.alt_matches, 1);
            insert_exon(mate, junc, (start, strand), next);
            return;
        }
    }
}

/// Start and strand of an annotated `bp` long exon inside the intron `don..acc` that `fits` the read
/// and is joined to one side of it by an annotated intron, to the other by a canonical one.
fn inserted_exon(
    chr: &IndexedChrom,
    (don, acc): (u32, u32),
    bp: u32,
    fits: impl Fn(u32) -> bool,
) -> Option<(u32, SpliceStrand)> {
    let (donors, acceptors) = (&chr.annotated_donors, &chr.annotated_acceptors);
    let left = at_site(donors, don).iter().map(|s| (s.1, s.2));
    let right = at_site(acceptors, acc)
        .iter()
        .map(|s| (s.1.saturating_sub(bp), s.2));
    left.chain(right).find(|&(start, strand)| {
        let is_strand = |s: &Site| s.2 == strand;
        let canonical = |d: u32, a: u32| {
            classify_dual_allele_motif(chr, d as usize, a as usize) == Some(strand)
        };
        don < start
            && start + bp < acc
            && at_site(acceptors, start).iter().any(is_strand)
            && at_site(donors, start + bp).iter().any(is_strand)
            && canonical(don, start)
            && canonical(start + bp, acc)
            && fits(start)
    })
}

/// Replace inline insertion `ins` of `mate` at junction `junc` by an exon of its length at `start`.
fn insert_exon(
    mate: &mut MateAlignment,
    junc: usize,
    (start, strand): (u32, SpliceStrand),
    ins: usize,
) {
    let (indels, n_ind) = mate.indels_u16();
    let (gone, kept) = (indels[ins].1.unsigned_abs(), indels[1 - ins]);
    let end = start + u32::from(gone);
    let gap_cost = |n: usize, bp: u8| u8::from(n > 0) + u8::from(n > 1) + (bp >> 3);
    let kept_bp = kept.1.unsigned_abs();
    // An exact canonical junction costs 1, as in `commit_denovo_hit`.
    mate.edit_distance = (mate.edit_distance + gap_cost(n_ind - 1, kept_bp) + 1)
        .saturating_sub(gap_cost(n_ind, kept_bp + gone));
    mate.core_edits = mate.core_edits.saturating_sub(gone);
    mate.clear_indels();
    mate.spans[junc + 1..].rotate_right(1);
    mate.spans[junc + 1] = AlignedSpan::new(start, end, 0);
    let old = mate.junctions[junc];
    mate.junctions[junc..].rotate_right(1);
    mate.junctions[junc] = CandidateJunction::new(old.donor_pos, start, 0, 0, strand);
    mate.junctions[junc + 1] = CandidateJunction::new(end, old.acceptor_pos, 0, 0, strand);
    (mate.span_cnt, mate.junc_cnt) = (mate.span_cnt + 1, mate.junc_cnt + 1);
    let (spans, juncs) = (usize::from(mate.span_cnt), usize::from(mate.junc_cnt));
    for sp in &mut mate.spans[..spans] {
        sp.matched_bases = u16::try_from(sp.end - sp.start).unwrap_or(u16::MAX);
    }
    sync_junction_anchors(&mate.spans[..spans], &mut mate.junctions[..juncs]);
    if n_ind == 2 {
        mate.push_indel_u16(kept.0, kept.1);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::aligner::{IndexContig, IndexSnp, IndexTranscript, VariantSplicedIndex};
    use crate::splicing::SpliceStrand;

    #[test]
    fn partners_are_the_exons_of_the_gene_beyond_the_next_one() {
        let tx = |strand, exons: &[(u32, u32)]| IndexTranscript {
            chrom_id: 0,
            strand,
            exons: exons.to_vec(),
        };
        let fwd = [(100, 200), (300, 350), (500, 560), (700, 900)];
        let txs = [
            tx(SpliceStrand::Forward, &fwd),
            tx(
                SpliceStrand::Forward,
                &[(100, 200), (300, 350), (1_000, 1_100)],
            ),
            tx(SpliceStrand::Reverse, &[(310, 340), (600, 650)]), // the other strand
        ];
        let ctg = [IndexContig {
            name: "c".into(),
            seq: vec![b'A'; 2_000],
        }];
        let idx = VariantSplicedIndex::build(&ctg, &[], &txs);
        let get = |site, right| skip_partners(&idx.chroms[0], site, right);
        assert_eq!(get(200, true), [500, 1_000, 700]);
        assert_eq!(get(700, false), [350, 200]);
        assert_eq!(get(1_000, false), [200]);
        assert_eq!((get(560, true), get(201, true)), (vec![], vec![]));
    }

    #[test]
    fn a_micro_exon_before_a_novel_junction_is_not_written_as_an_insertion() {
        use crate::seq::mix64;
        let mut seq: Vec<u8> = (0..4_000)
            .map(|i| b"ACGT"[usize::try_from(mix64(i) % 4).unwrap()])
            .collect();
        for (don, acc) in [(1_000, 1_200), (1_209, 1_500), (1_740, 2_000)] {
            seq[don..don + 2].copy_from_slice(b"GT");
            seq[acc - 2..acc].copy_from_slice(b"AG");
        }
        let exons = [(800, 1_000), (1_200, 1_209), (1_500, 1_740), (2_000, 2_300)];
        let tx = |exons: &[(u32, u32)]| IndexTranscript {
            chrom_id: 0,
            strand: SpliceStrand::Forward,
            exons: exons.to_vec(),
        };
        // `1209 -> 2000` is in no transcript, `1000 -> 2000` is.
        let txs = [tx(&exons), tx(&[exons[0], exons[3]])];
        let ctg = [IndexContig {
            name: "c".into(),
            seq: seq.clone(),
        }];
        let r = [&seq[960..1_000], &seq[1_200..1_209], &seq[2_000..2_101]].concat();
        let a = (1_200..1_209).find(|&i| seq[i] == b'A').unwrap();
        // An `A` of the exon: as the reference, a VCF ALT (`0/1`, `1/1`), an `N`.
        let cases = [
            (None, b'A', 0),
            (Some(b'C'), b'C', 1),
            (Some(b'C' | crate::aligner::HOM_ALT_FLAG), b'C', 1),
            (None, b'N', 1),
        ];
        for (snp, base, nm) in cases {
            let snp = snp.map(|alt_base| IndexSnp {
                chrom_id: 0,
                pos_0b: u32::try_from(a).unwrap(),
                alt_base,
            });
            let idx = VariantSplicedIndex::build(&ctg, snp.as_slice(), &txs);
            let mut r = r.clone();
            r[a - 1_160] = base;
            let fwd = PackedRead2Bit::from_ascii(&r, &[b'I'; 150]);
            for read in [fwd, fwd.revcomp()] {
                let cfg = crate::config::AlignConfig::default();
                let none = PackedRead2Bit::from_ascii(b"", b"");
                let got = crate::aligner_exec::align_pair_mates(&idx, &read, &none, &cfg)
                    .0
                    .unwrap();
                let blocks: Vec<_> = got.spans_slice().iter().map(|s| (s.start, s.end)).collect();
                assert_eq!(blocks, [(960, 1_000), (1_200, 1_209), (2_000, 2_101)]);
                assert_eq!((got.nm(), got.indels_u16().1, got.junc_cnt), (nm, 0, 2));
            }
        }
    }
}

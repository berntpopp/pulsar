//! Unannotated skipping of an annotated micro-exon (3-12 bp): the read has to be written with the
//! skip junction, not with both inclusion junctions and a deletion of the whole exon. Real small
//! deletions next to a junction, and reads that do contain the exon, must not change.

#![expect(
    clippy::unwrap_used,
    clippy::expect_used,
    reason = "simulation helpers outside #[test] functions"
)]

use pulsar_core::aligner::{
    AlignConfig, IndexContig, IndexTranscript, MateAlignment, VariantSplicedIndex, align_pair_mates,
};
use pulsar_core::seq::PackedRead2Bit;
use pulsar_core::splicing::{AlignedSpan, CandidateJunction, SpliceStrand};
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;

const LEN: usize = 100;
const GENES: usize = 25;

/// Exon 1, micro-exon and exon 3 of one gene.
type Gene = [(usize, usize); 3];

struct Sim {
    seq: Vec<u8>,
    genes: Vec<Gene>,
    idx: VariantSplicedIndex,
}

/// [`GENES`] genes with a `k`-bp middle exon on random sequence, alternating strands.
fn sim(k: usize) -> Sim {
    sim_with(k, |_, _| ())
}

/// [`sim`] with the exon bases edited before the index is built.
fn sim_with(k: usize, edit: impl Fn(&mut [u8], &Gene)) -> Sim {
    let mut rng = ChaCha8Rng::seed_from_u64(0x5352_3100 + k as u64);
    let (mut genes, mut txs, mut pos) = (Vec::new(), Vec::new(), 1_000usize);
    for i in 0..GENES {
        let e1 = (pos, pos + 200);
        let m = e1.1 + rng.gen_range(300..2_500);
        let a = m + k + rng.gen_range(300..2_500);
        genes.push([e1, (m, m + k), (a, a + 200)]);
        pos = a + 800;
        let ex = |&(s, e): &(usize, usize)| (u32::try_from(s).unwrap(), u32::try_from(e).unwrap());
        txs.push(IndexTranscript {
            chrom_id: 0,
            strand: [SpliceStrand::Forward, SpliceStrand::Reverse][i % 2],
            exons: genes[i].iter().map(ex).collect(),
        });
    }
    let mut seq: Vec<u8> = (0..pos).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect();
    for (i, g) in genes.iter().enumerate() {
        for w in g.windows(2) {
            let (d, a) = (w[0].1, w[1].0);
            seq[d..d + 2].copy_from_slice([b"GT", b"CT"][i % 2]);
            seq[a - 2..a].copy_from_slice([b"AG", b"AC"][i % 2]);
        }
        edit(&mut seq, g);
    }
    let ctg = IndexContig {
        name: "c".into(),
        seq: seq.clone(),
    };
    let idx = VariantSplicedIndex::build(&[ctg], &[], &txs);
    Sim { seq, genes, idx }
}

fn align(sim: &Sim, read: &[u8], rc: bool) -> MateAlignment {
    let r = PackedRead2Bit::from_ascii(read, &vec![b'I'; read.len()]);
    let r = if rc { r.revcomp() } else { r };
    let none = PackedRead2Bit::from_ascii(&[], &[]);
    let m = align_pair_mates(&sim.idx, &r, &none, &AlignConfig::default()).0;
    m.expect("mapped")
}

fn junctions(m: &MateAlignment) -> Vec<(usize, usize)> {
    let j = m.junctions_slice().iter();
    j.map(|j| (j.donor_pos as usize, j.acceptor_pos as usize))
        .collect()
}

/// `left` bases of exon 1, then `rest` (what follows it in the transcript), [`LEN`] bases in all.
fn read(sim: &Sim, g: &Gene, left: usize, rest: &[&[u8]]) -> Vec<u8> {
    let mut r = [&[&sim.seq[g[0].1 - left..g[0].1]], rest].concat().concat();
    r.truncate(LEN);
    r
}

#[test]
fn skipped_micro_exon_is_a_skip_junction_not_inclusion_with_a_deletion() {
    let (mut n, mut by_chance) = (0, 0);
    for k in 3..=12 {
        let s = sim(k);
        for (i, g) in s.genes.iter().enumerate() {
            let e3 = &s.seq[g[2].0..g[2].1];
            for left in [12, 37, 50, 61, 88] {
                let m = align(&s, &read(&s, g, left, &[e3]), i % 3 == 0);
                assert_eq!(
                    junctions(&m),
                    [(g[0].1, g[2].0)],
                    "k={k} gene {i} left {left}"
                );
                assert_eq!(
                    (m.nm(), m.soft_clipped),
                    (0, 0),
                    "k={k} gene {i} left {left}"
                );
                let j = m.junctions[0];
                let want = [SpliceStrand::Forward, SpliceStrand::Reverse][i % 2];
                assert_eq!((usize::from(j.left_anchor), j.strand), (left, want));
            }
            // Too short an overhang to call the skip: never the exon with a deletion of it. A read
            // end may still fit the micro-exon by chance.
            for left in [5, 6, 95] {
                let m = align(&s, &read(&s, g, left, &[e3]), false);
                let anchored = |j: &CandidateJunction| j.left_anchor.min(j.right_anchor) >= 5;
                let exon_del =
                    m.junc_cnt > 0 && usize::try_from(m.indel_delta).is_ok_and(|d| d >= k);
                assert!(!exon_del, "k={k} gene {i} left {left}: {m:?}");
                n += 1;
                by_chance += usize::from(m.junctions_slice().iter().any(anchored));
            }
        }
    }
    // Two mismatches in 5 bases tie with clipping them, for exons of any length.
    assert!(
        by_chance * 10 < n,
        "{by_chance} of {n} with an inclusion junction"
    );
}

#[test]
fn reads_with_the_micro_exon_keep_both_inclusion_junctions() {
    for k in 3..=12 {
        let s = sim(k);
        for (i, g) in s.genes.iter().enumerate() {
            let rest = [&s.seq[g[1].0..g[1].1], &s.seq[g[2].0..g[2].1]];
            for left in [20, 45, 70] {
                let m = align(&s, &read(&s, g, left, &rest), i % 3 == 0);
                assert_eq!(
                    junctions(&m),
                    [(g[0].1, g[1].0), (g[1].1, g[2].0)],
                    "k={k} gene {i} left {left}"
                );
                assert_eq!((m.nm(), m.indel_delta), (0, 0));
            }
        }
    }
}

/// A 1-3 bp deletion 0-3 bp from either long exon's junction edge stays a deletion of that size at
/// the annotated junctions, wherever its equivalent placements lie.
#[test]
fn small_deletions_next_to_a_junction_stay_deletions() {
    for k in [3, 5, 8, 12] {
        let s = sim(k);
        for (i, g) in s.genes.iter().enumerate() {
            let (ex2, ex3) = (&s.seq[g[1].0..g[1].1], &s.seq[g[2].0..g[2].1]);
            let e1 = &s.seq[g[0].1 - 60..g[0].1];
            for (d, off) in (1..=3).flat_map(|d| (0..=3).map(move |off| (d, off))) {
                let donor = [&e1[..60 - off - d], &e1[60 - off..], ex2, ex3].concat();
                let acc = [e1, ex2, &ex3[..off], &ex3[off + d..]].concat();
                for r in [donor, acc] {
                    let m = align(&s, &r[..LEN], false);
                    let known = [(g[0].1, g[1].0), (g[1].1, g[2].0)];
                    assert_eq!(junctions(&m), known, "k={k} gene {i} del {d} at {off}");
                    assert_eq!(
                        (usize::from(m.nm()), m.indel_delta),
                        (d, i8::try_from(d).unwrap())
                    );
                }
            }
        }
    }
}

/// Aligned read bases by the blocks and the indels.
fn query_bases(m: &MateAlignment) -> i64 {
    let ref_bp: i64 = (m.spans_slice().iter())
        .map(|s| i64::from(s.end - s.start))
        .sum();
    let (inds, n) = m.indels_u16();
    ref_bp - inds[..n].iter().map(|x| i64::from(x.1)).sum::<i64>()
}

fn substitute(read: &mut [u8], at: &[usize]) {
    for &p in at {
        read[p] = b"CGTA"[b"ACGT".iter().position(|&b| b == read[p]).unwrap()];
    }
}

/// Two mismatches on the shorter side: a side that can hold a seed is still split at the skip
/// junction (for the up to 10 bp the gapped kernel bridges), a shorter one is at worst clipped. The
/// read is never lost.
#[test]
fn skip_reads_with_mismatches_on_the_shorter_side_stay_aligned() {
    for k in 3..=12 {
        let s = sim(k);
        for (i, g) in s.genes.iter().enumerate() {
            for (left, at) in [(30, [9, 20]), (70, [79, 91]), (15, [4, 9]), (85, [91, 96])] {
                let mut r = read(&s, g, left, &[&s.seq[g[2].0..g[2].1]]);
                substitute(&mut r, &at);
                let m = align(&s, &r, i % 3 == 0);
                let at = format!("k={k} gene {i} {left}: {m:?}");
                if (30..=70).contains(&left) && k <= 10 {
                    let got = (junctions(&m), m.nm(), m.soft_clipped);
                    assert_eq!(got, (vec![(g[0].1, g[2].0)], 2, 0), "{at}");
                }
                let shorter = left.min(LEN - left);
                assert!(usize::from(m.soft_clipped) <= shorter + 5, "{at}");
                assert_eq!(query_bases(&m), i64::from(m.r_end - m.r_start), "{at}");
                let long = [g[2].0 + 40, g[0].1 - 40][usize::from(left > 50)];
                let holds = |s: &AlignedSpan| (s.start as usize..s.end as usize).contains(&long);
                assert!(m.spans_slice().iter().any(holds), "{at}");
            }
        }
    }
}

/// An exact 8-11 bp overhang behind a skipped 100-bp exon, with introns beyond the 2.5 kb of the de
/// novo scan: the skip junction, not the inclusion junction with a stub and an insertion.
#[test]
fn short_overhangs_of_a_skip_are_not_written_as_insertions() {
    let s = sim(100);
    let (mut n, mut other, mut far) = (0, 0, 0);
    for (i, g) in s.genes.iter().enumerate() {
        far += usize::from(g[2].0 - g[0].1 > 2_500);
        for over in 8..=11 {
            for left in [over, LEN - over] {
                let m = align(
                    &s,
                    &read(&s, g, left, &[&s.seq[g[2].0..g[2].1]]),
                    i % 3 == 0,
                );
                let got = (junctions(&m), m.nm(), m.soft_clipped);
                n += 1;
                other += usize::from(got != (vec![(g[0].1, g[2].0)], 0, 0));
            }
        }
    }
    // 8-9 bp may fit something nearer by chance.
    assert!(other * 20 < n, "{other} of {n} without the skip junction");
    assert!(far * 3 > GENES, "{far} genes with a long skip");
}

/// Control: a real 1-6 bp insertion 0-4 bp from the inclusion junction makes no skip junction.
#[test]
fn insertions_next_to_an_inclusion_junction_are_not_skips() {
    let mut rng = ChaCha8Rng::seed_from_u64(0x494E_5331);
    let s = sim(100);
    for (i, g) in s.genes.iter().enumerate() {
        let skip = (g[0].1, g[2].0);
        let (e1, e2, e3) = (
            &s.seq[g[0].0..g[0].1],
            &s.seq[g[1].0..g[1].1],
            &s.seq[g[2].0..g[2].1],
        );
        for (n, off) in (1..=6).flat_map(|n| (0..=4).map(move |off| (n, off))) {
            let ins: Vec<u8> = (0..n).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect();
            for tail in [8 - off.min(3), 11] {
                // The overhang of the read into the inclusion exon holds the insertion.
                let r = [e1, &e2[..off], &ins, &e2[off..off + tail]].concat();
                let l = [&e2[100 - off - tail..100 - off], &ins, &e2[100 - off..], e3].concat();
                for r in [&r[r.len() - LEN..], &l[..LEN]] {
                    let m = align(&s, r, false);
                    assert!(
                        !junctions(&m).contains(&skip),
                        "gene {i}, {n} bp at {off}: {m:?}"
                    );
                }
            }
        }
    }
}

/// A few bases that fit the exon before a junction, with nothing but a clip beyond them, are no
/// evidence for the junction: next to a clip a block has the minimum anchor of 5 bp.
#[test]
fn clipped_reads_have_no_stub_blocks_across_a_junction() {
    let mut rng = ChaCha8Rng::seed_from_u64(0x434C_4950);
    let s = sim(100);
    for (i, g) in s.genes.iter().enumerate() {
        for n in 1..=4 {
            let junk: Vec<u8> = (0..20).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect();
            let r = [
                &junk[..],
                &s.seq[g[0].1 - n..g[0].1],
                &s.seq[g[1].0..g[1].1],
            ]
            .concat();
            let l = [&s.seq[g[0].0..g[0].1], &s.seq[g[1].0..g[1].0 + n], &junk].concat();
            for r in [&r[..LEN], &l[l.len() - LEN..]] {
                let m = align(&s, r, i % 3 == 0);
                let (sp, at) = (m.spans_slice(), format!("gene {i} {n} bp: {m:?}"));
                let bp = |s: &AlignedSpan| s.end - s.start;
                assert!(m.r_start == 0 || bp(&sp[0]) >= 5, "{at}");
                assert!(m.r_end == 100 || bp(&sp[sp.len() - 1]) >= 5, "{at}");
            }
        }
    }
}

/// The next exon and the one behind it agree in the 8-16 bp a read reaches into them, but for the
/// base of a variant: the annotated junction with that mismatch, not a skip, at both read ends.
#[test]
fn variant_at_an_exon_edge_is_not_an_exon_skip() {
    let (mut n, mut other) = (0, 0);
    let flip = |b: u8| b"CGTA"[b"ACGT".iter().position(|&x| x == b).unwrap()];
    for over in [8, 9, 11, 13, 16] {
        for at in 0..over {
            // Exon 3 starts and exon 1 ends like the middle exon.
            let s = sim_with(100, |seq, g| {
                let (head, tail) = (g[1].0..g[1].0 + over, g[1].1 - over..g[1].1);
                let (mut head, mut tail) = (seq[head].to_vec(), seq[tail].to_vec());
                head[at] = flip(head[at]);
                tail[over - 1 - at] = flip(tail[over - 1 - at]);
                seq[g[2].0..g[2].0 + over].copy_from_slice(&head);
                seq[g[0].1 - over..g[0].1].copy_from_slice(&tail);
            });
            for (i, g) in s.genes.iter().enumerate() {
                let e = |x: usize| &s.seq[g[x].0..g[x].1];
                let right = [&e(0)[200 + over - LEN..], &e(2)[..over]].concat();
                let left = [&e(0)[200 - over..], &e(2)[..LEN - over]].concat();
                for (r, known) in [(right, (g[0].1, g[1].0)), (left, (g[1].1, g[2].0))] {
                    let m = align(&s, &r, i % 3 == 0);
                    let got = (junctions(&m), m.nm(), m.soft_clipped);
                    let what = format!("gene {i}, {over} bp, base {at}: {got:?}");
                    assert_ne!(got.0, [(g[0].1, g[2].0)], "{what}");
                    n += 1;
                    other += usize::from(got != (vec![known], 1, 0));
                }
            }
        }
    }
    // Three bases of random sequence may move the skip to two other canonical sites.
    assert!(other * 1_000 < n, "{other} of {n} elsewhere");
}

/// A 61-66 bp fragment, the rest adapter, with up to 4 bp in the neighbouring exon: those are clipped,
/// and the read stays mapped although the longer clip alone would cost more than its edits may.
#[test]
fn short_fragments_with_a_stub_stay_mapped() {
    let mut rng = ChaCha8Rng::seed_from_u64(0x5354_5542);
    let s = sim(100);
    for (i, g) in s.genes.iter().enumerate() {
        for (n, len) in (0..=4).flat_map(|n| (61..=66).map(move |len| (n, len))) {
            let junk: Vec<u8> = (len..LEN).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect();
            let r = [
                &junk[..],
                &s.seq[g[0].1 - n..g[0].1],
                &s.seq[g[1].0..g[1].0 + len - n],
            ]
            .concat();
            let l = [
                &s.seq[g[1].1 + n - len..g[1].1],
                &s.seq[g[2].0..g[2].0 + n],
                &junk,
            ]
            .concat();
            for r in [r, l] {
                let m = align(&s, &r, i % 3 == 0);
                assert!(
                    usize::from(m.soft_clipped) <= LEN - len + n,
                    "gene {i}, {n} of {len}: {m:?}"
                );
            }
        }
    }
}

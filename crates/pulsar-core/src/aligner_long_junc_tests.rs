//! Tests for long-read post-alignment junction hygiene (`aligner_long_junc.rs`).

use super::*;
use crate::aligner_long_cigar::encode_cigar_op;
use crate::splicing::SpliceStrand;

#[test]
fn all_deletion_internal_exon_is_dropped_and_introns_merged() {
    let st = SpliceStrand::Forward;
    let mut aln = LongReadAlignment {
        spans: vec![
            AlignedSpan::new(1_000, 1_100, 100),
            AlignedSpan::new(5_000, 5_011, 0),
            AlignedSpan::new(9_000, 9_100, 100),
        ],
        junctions: vec![
            CandidateJunction::new(1_100, 5_000, 100, 0, st),
            CandidateJunction::new(5_011, 9_000, 0, 100, st),
        ],
        ..LongReadAlignment::default()
    };
    let ops = [
        (100, CIGAR_OP_M),
        (3_900, CIGAR_OP_N),
        (11, CIGAR_OP_D),
        (3_989, CIGAR_OP_N),
        (100, CIGAR_OP_M),
    ];
    aln.cigar = ops.iter().map(|&(l, o)| encode_cigar_op(l, o)).collect();
    let kept = aln.clone();
    let chr = IndexedChrom::default();
    assert!(drop_unsupported_internal_exons(&chr, &mut aln));
    assert_eq!((aln.spans.len(), aln.junctions.len()), (2, 1));
    assert_eq!(
        (aln.junctions[0].donor_pos, aln.junctions[0].acceptor_pos),
        (1_100, 9_000)
    );
    // A supported 12-bp micro-exon (12 `M`) is kept.
    let mut micro = kept;
    micro.cigar[2] = encode_cigar_op(12, CIGAR_OP_M);
    assert!(!drop_unsupported_internal_exons(&chr, &mut micro.clone()));
    // An annotated 11-bp exon is kept even when the read aligns it poorly.
    let st2 = SpliceStrand::Forward;
    let ann = IndexedChrom {
        annotated_donors: vec![(1_100, 5_000, st2), (5_011, 9_000, st2)],
        annotated_acceptors: vec![(5_000, 1_100, st2), (9_000, 5_011, st2)],
        ..IndexedChrom::default()
    };
    micro.cigar[2] = encode_cigar_op(11, CIGAR_OP_D);
    assert!(!drop_unsupported_internal_exons(&ann, &mut micro));
}

#[test]
fn deletion_shifted_junction_snaps_to_annotated_intron() {
    // Exon1 g[1000..1200], intron 1200..3000, exon2 g[3000..3200]; read = exact spliced copy.
    let mut x = 0x2545_F491_4F6C_DD1Du64;
    let g: Vec<u8> = (0..5_000)
        .map(|_| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            match x & 3 {
                0 => b'A',
                1 => b'C',
                2 => b'G',
                _ => b'T',
            }
        })
        .collect();
    let read = [&g[1000..1200], &g[3000..3200]].concat();
    let st = SpliceStrand::Forward;
    let chr = IndexedChrom {
        ref_seq: g,
        annotated_donors: vec![(1200, 3000, st)],
        annotated_acceptors: vec![(3000, 1200, st)],
        ..IndexedChrom::default()
    };
    // Chain placed the donor 6 bp late: exon1 over-extends into the intron.
    let mut aln = LongReadAlignment {
        spans: vec![
            AlignedSpan::new(1000, 1206, 206),
            AlignedSpan::new(3000, 3200, 200),
        ],
        junctions: vec![CandidateJunction::new(1206, 3000, 206, 200, st)],
        q_end: 400,
        ..LongReadAlignment::default()
    };
    populate_long_alignment_cigar(&chr.ref_seq, &read, &mut aln);
    assert!(snap_junctions_to_annotation(&chr, &read, &mut aln));
    let j = aln.junctions[0];
    assert_eq!((j.donor_pos, j.acceptor_pos), (1200, 3000));
    assert_eq!(
        aln.cigar,
        vec![
            encode_cigar_op(200, CIGAR_OP_M),
            encode_cigar_op(1800, CIGAR_OP_N),
            encode_cigar_op(200, CIGAR_OP_M)
        ]
    );
    // Already annotated: nothing to snap.
    assert!(!snap_junctions_to_annotation(&chr, &read, &mut aln));
}

#[test]
fn zero_m_and_chimeric_terminal_exons_are_pruned() {
    let mut ref_seq = vec![b'A'; 10_000];
    for (i, b) in ref_seq.iter_mut().enumerate() {
        *b = b"ACGT"[i & 3];
    }
    let read: Vec<u8> = ref_seq[1_000..1_106]
        .iter()
        .copied()
        .chain(std::iter::repeat_n(b'A', 12))
        .collect();
    let st = SpliceStrand::Unknown;
    let mut aln = LongReadAlignment {
        start: 1_000,
        end: 5_285,
        q_start: 0,
        q_end: 106,
        spans: vec![
            AlignedSpan::new(1_000, 1_111, 106),
            AlignedSpan::new(5_278, 5_285, 0),
        ],
        junctions: vec![CandidateJunction::new(1_111, 5_278, 106, 0, st)],
        cigar: vec![
            encode_cigar_op(106, CIGAR_OP_M),
            encode_cigar_op(5, CIGAR_OP_D),
            encode_cigar_op(4_167, CIGAR_OP_N),
            encode_cigar_op(7, CIGAR_OP_D),
            encode_cigar_op(12, CIGAR_OP_S),
        ],
        ..LongReadAlignment::default()
    };
    let chr = IndexedChrom {
        ref_seq: ref_seq.clone(),
        ..IndexedChrom::default()
    };
    assert!(drop_unsupported_terminal_exons(&chr, &read, &mut aln));
    assert_eq!((aln.spans.len(), aln.junctions.len()), (1, 0));
    assert_eq!((aln.start, aln.end), (1_000, 1_111));
}

#[test]
fn chimeric_high_error_terminal_exon_is_pruned() {
    let ref_seq: Vec<u8> = (0..10_000).map(|i| b"ACGT"[i & 3]).collect();
    let chr = IndexedChrom {
        ref_seq: ref_seq.clone(),
        ..IndexedChrom::default()
    };
    let mut chim_read = ref_seq[1_000..1_100].to_vec();
    chim_read.extend(
        ref_seq[6_000..6_040]
            .iter()
            .map(|&b| if b == b'A' { b'T' } else { b'A' }),
    );
    let mut chim = LongReadAlignment {
        start: 1_000,
        end: 6_040,
        q_start: 0,
        q_end: 140,
        spans: vec![
            AlignedSpan::new(1_000, 1_100, 100),
            AlignedSpan::new(6_000, 6_040, 20),
        ],
        junctions: vec![CandidateJunction::new(
            1_100,
            6_000,
            100,
            20,
            SpliceStrand::Unknown,
        )],
        cigar: vec![
            encode_cigar_op(100, CIGAR_OP_M),
            encode_cigar_op(4_900, CIGAR_OP_N),
            encode_cigar_op(40, CIGAR_OP_M),
        ],
        ..LongReadAlignment::default()
    };
    assert!(drop_unsupported_terminal_exons(&chr, &chim_read, &mut chim));
    assert_eq!(
        (chim.spans.len(), chim.junctions.len(), chim.q_end),
        (1, 0, 100)
    );
}

#[test]
fn dropped_mini_exon_strand_per_junction_snap_and_near_start_offset() {
    let (mut g, mut x) = (vec![b'A'; 5_000], 0x517c_c1b7_2722_0a95u64);
    for b in &mut g {
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        *b = b"ACGT"[(x & 3) as usize];
    }
    for (p, m) in [
        (1100, &b"GT"[..]),
        (2498, b"AG"),
        (2700, b"GTCAGT"),
        (3498, b"AG"),
    ] {
        g[p..p + m.len()].copy_from_slice(m);
    }
    let st = SpliceStrand::Forward;
    let chr = IndexedChrom {
        ref_seq: g.clone(),
        annotated_donors: vec![(1100, 2500, st), (2700, 3500, st)],
        annotated_acceptors: vec![(2500, 1100, st), (3500, 2700, st)],
        ..IndexedChrom::default()
    };
    let sp = AlignedSpan::new;
    let jc = CandidateJunction::new;
    let mut drop_aln = LongReadAlignment {
        spans: vec![sp(1000, 1100, 100), sp(1800, 1808, 0), sp(2500, 2600, 100)],
        junctions: vec![
            jc(1100, 1800, 100, 0, st),
            jc(1808, 2500, 0, 100, SpliceStrand::Unknown),
        ],
        cigar: [(100, 0), (700, 3), (8, 2), (692, 3), (100, 0)]
            .map(|(l, o)| encode_cigar_op(l, o))
            .to_vec(),
        ..Default::default()
    };
    assert!(drop_unsupported_internal_exons(&chr, &mut drop_aln));
    assert_eq!(drop_aln.junctions[0].strand, st);
    let read = [&g[900..1100], &g[2500..2704], &g[3500..3700]].concat();
    let mut snap = LongReadAlignment {
        spans: vec![sp(900, 1106, 206), sp(2500, 2704, 204), sp(3500, 3700, 200)],
        junctions: vec![jc(1106, 2500, 206, 204, st), jc(2704, 3500, 204, 200, st)],
        q_end: u32::try_from(read.len()).unwrap_or(0),
        ..Default::default()
    };
    populate_long_alignment_cigar(&chr.ref_seq, &read, &mut snap);
    assert!(snap_junctions_to_annotation(&chr, &read, &mut snap));
    let js: Vec<_> = snap
        .junctions
        .iter()
        .map(|j| (j.donor_pos, j.acceptor_pos))
        .collect();
    assert_eq!(js, [(1100, 2500), (2704, 3500)]);
    let _ = crate::aligner_long_chain::find_exon_a_end_q_offset(
        &g[..30],
        b"CCCCCCCCCCCCCCCC",
        &sp(0, 14, 14),
        14,
    );
}

fn synth_ref(seed: u64, n: usize) -> Vec<u8> {
    let mut x = seed;
    (0..n)
        .map(|_| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            b"ACGT"[(x & 3) as usize]
        })
        .collect()
}

/// ID-08: `+6` per newly-annotated splice site snaps a 1-mm noisy shift onto the annotated
/// intron, while NEVER erasing a real 3-bp NAGNAG alternative acceptor (3-bp indel drops DP
/// by >= 10, beating the single newly-annotated site's `+6` bonus).
#[test]
fn id08_snap_plus6_per_newly_annotated_site_preserves_nagnag_and_snaps_noisy_shift() {
    let mut g = synth_ref(0x0801_0001, 5_000);
    // Annotated intron (1200, 3000); NAGNAG alternative acceptor at 3003 (CAG|CAG).
    g[1200..1202].copy_from_slice(b"GT");
    g[2997..3003].copy_from_slice(b"CAGCAG");
    let st = SpliceStrand::Forward;
    let chr = IndexedChrom {
        ref_seq: g.clone(),
        annotated_donors: vec![(1200, 3000, st)],
        annotated_acceptors: vec![(3000, 1200, st)],
        ..IndexedChrom::default()
    };
    let (sp, jc) = (AlignedSpan::new, CandidateJunction::new);

    // 1. Real 3-bp NAGNAG read using (1200, 3003) (shorter by 3 bp -> 3D if snapped to 3000).
    let nagnag_read = [&g[1000..1200], &g[3003..3200]].concat();
    let mut nagnag = LongReadAlignment {
        spans: vec![sp(1000, 1200, 200), sp(3003, 3200, 197)],
        junctions: vec![jc(1200, 3003, 200, 197, st)],
        q_end: u32::try_from(nagnag_read.len()).unwrap_or(0),
        ..Default::default()
    };
    populate_long_alignment_cigar(&chr.ref_seq, &nagnag_read, &mut nagnag);
    assert!(
        !snap_junctions_to_annotation(&chr, &nagnag_read, &mut nagnag),
        "3-bp NAGNAG must NOT be erased by +6 single-site snap bonus"
    );
    assert_eq!(
        (
            nagnag.junctions[0].donor_pos,
            nagnag.junctions[0].acceptor_pos
        ),
        (1200, 3003)
    );

    // 2. Noisy read with 1 substitution at the splice boundary that matches a 1-bp shifted
    //    unannotated donor (1201, 3000) -> snapping drops DP by 6 (1 mm), rescued by +6!
    let mut noisy_read = [&g[1000..1200], &g[3000..3200]].concat();
    // Force g[1200] != g[3000] so shifting donor 1200->1201 and acceptor 3000->3001 matches 1 extra base.
    let mut g2 = g;
    g2[1200] = b'G';
    g2[3000] = b'T';
    noisy_read[200] = b'G'; // read error at first base of exon2 equals g2[1200]
    let chr2 = IndexedChrom {
        ref_seq: g2.clone(),
        annotated_donors: vec![(1200, 3000, st)],
        annotated_acceptors: vec![(3000, 1200, st)],
        ..IndexedChrom::default()
    };
    let mut noisy = LongReadAlignment {
        spans: vec![sp(1000, 1201, 201), sp(3001, 3200, 199)],
        junctions: vec![jc(1201, 3001, 201, 199, st)],
        q_end: u32::try_from(noisy_read.len()).unwrap_or(0),
        ..Default::default()
    };
    populate_long_alignment_cigar(&chr2.ref_seq, &noisy_read, &mut noisy);
    assert!(
        snap_junctions_to_annotation(&chr2, &noisy_read, &mut noisy),
        "1-mm noisy shift onto annotated intron must snap with newly-annotated bonus"
    );
    assert_eq!(
        (
            noisy.junctions[0].donor_pos,
            noisy.junctions[0].acceptor_pos
        ),
        (1200, 3000)
    );
}

/// ID-08: guarded `< 35 bp` terminal-exon clip prunes unannotated non-canonical `< 35 bp` stubs
/// and noisy/short (`< 20 bp` or `ed >= 1`) unannotated canonical stubs, while preserving clean
/// `>= 20 bp` canonical novel terminal exons and any `< 35 bp` terminal exon sharing an annotated
/// splice site.
#[test]
fn id08_guarded_under_35bp_terminal_clip() {
    let mut g = synth_ref(0x0802_0002, 8_000);
    g[1100..1102].copy_from_slice(b"GT");
    g[5998..6000].copy_from_slice(b"AG");
    let st = SpliceStrand::Forward;
    let (sp, jc) = (AlignedSpan::new, CandidateJunction::new);
    let mk_aln = |t_len: u16| {
        let tl = u32::from(t_len);
        LongReadAlignment {
            start: 1000,
            end: 6000 + tl,
            q_start: 0,
            q_end: 100 + tl,
            spans: vec![sp(1000, 1100, 100), sp(6000, 6000 + tl, t_len)],
            junctions: vec![jc(1100, 6000, 100, t_len, st)],
            cigar: vec![
                encode_cigar_op(100, CIGAR_OP_M),
                encode_cigar_op(4900, CIGAR_OP_N),
                encode_cigar_op(tl, CIGAR_OP_M),
            ],
            ..Default::default()
        }
    };
    let chr_plain = IndexedChrom {
        ref_seq: g.clone(),
        ..IndexedChrom::default()
    };
    // 1. Completely unannotated canonical 24-bp terminal exon with 1 mismatch -> clipped.
    let mut noisy_24 = [&g[1000..1100], &g[6000..6024]].concat();
    noisy_24[110] = if noisy_24[110] == b'A' { b'C' } else { b'A' };
    assert!(drop_unsupported_terminal_exons(
        &chr_plain,
        &noisy_24,
        &mut mk_aln(24)
    ));
    // 2. Clean 0-edit 24-bp canonical novel terminal exon -> preserved (guarded!).
    let clean_24 = [&g[1000..1100], &g[6000..6024]].concat();
    assert!(!drop_unsupported_terminal_exons(
        &chr_plain,
        &clean_24,
        &mut mk_aln(24)
    ));
    // 3. Same noisy 24-bp canonical terminal exon when donor 1100 is annotated -> preserved!
    let chr_ann_d = IndexedChrom {
        ref_seq: g.clone(),
        annotated_donors: vec![(1100, 5000, st)],
        ..IndexedChrom::default()
    };
    assert!(!drop_unsupported_terminal_exons(
        &chr_ann_d,
        &noisy_24,
        &mut mk_aln(24)
    ));
    // 4. Unannotated non-canonical 24-bp terminal exon (even 0-edit) -> clipped!
    g[1100..1102].copy_from_slice(b"AA");
    let chr_noncan = IndexedChrom {
        ref_seq: g,
        ..IndexedChrom::default()
    };
    assert!(drop_unsupported_terminal_exons(
        &chr_noncan,
        &clean_24,
        &mut mk_aln(24)
    ));
}

/// A replacement exon that also explains the bases of a tiny first exon leaves that exon without an
/// aligned base: it is trimmed, and the scan must go on with the shorter span list.
#[test]
fn replacement_that_trims_the_first_exon_keeps_the_scan_in_bounds() {
    let mut g = synth_ref(0x0410_0003, 5_000);
    // Annotated exon 1500..1546 = the read's first 6 bases + the diverged copy 2000..2040.
    let read = [&g[1500..1546], &g[3000..3100], &g[4000..4100]].concat();
    g.copy_within(1506..1546, 2000);
    g.copy_within(1500..1506, 1000);
    g[1000] = if g[1000] == b'A' { b'C' } else { b'A' };
    let st = SpliceStrand::Forward;
    let chr = IndexedChrom {
        ref_seq: g,
        annotated_donors: vec![(1006, 1500, st), (1546, 3000, st)],
        annotated_acceptors: vec![(1500, 1006, st), (3000, 1546, st)],
        ..IndexedChrom::default()
    };
    let (sp, jc) = (AlignedSpan::new, CandidateJunction::new);
    let mut aln = LongReadAlignment {
        spans: vec![
            sp(1000, 1006, 6),
            sp(2000, 2040, 40),
            sp(3000, 3100, 100),
            sp(4000, 4100, 100),
        ],
        junctions: vec![
            jc(1006, 2000, 6, 40, st),
            jc(2040, 3000, 40, 100, st),
            jc(3100, 4000, 100, 100, st),
        ],
        q_end: u32::try_from(read.len()).unwrap_or(0),
        ..Default::default()
    };
    populate_long_alignment_cigar(&chr.ref_seq, &read, &mut aln);
    snap_junctions_to_annotation(&chr, &read, &mut aln);
    let spans: Vec<_> = aln.spans.iter().map(|s| (s.start, s.end)).collect();
    assert_eq!(spans, [(1500, 1546), (3000, 3100), (4000, 4100)]);
    assert_eq!((aln.nm, aln.junctions.len()), (0, 2));
}

/// 40 aligned bases with 7 mismatches are 33 supporting ones: clipped like a 33-bp end exon.
#[test]
fn mismatches_do_not_support_an_unannotated_end_exon() {
    let mut g = synth_ref(0x0802_0002, 8_000);
    g[1100..1102].copy_from_slice(b"GT");
    g[5998..6000].copy_from_slice(b"AG");
    let clean = [&g[1000..1100], &g[6000..6040]].concat();
    let mut noisy = clean.clone();
    for b in &mut noisy[100..107] {
        *b = if *b == b'A' { b'C' } else { b'A' };
    }
    let chr = IndexedChrom {
        ref_seq: g,
        ..IndexedChrom::default()
    };
    let ops = [(100, CIGAR_OP_M), (4_900, CIGAR_OP_N), (40, CIGAR_OP_M)];
    for (read, dropped) in [(&noisy, true), (&clean, false)] {
        let mut aln = LongReadAlignment {
            q_end: 140,
            spans: vec![
                AlignedSpan::new(1000, 1100, 100),
                AlignedSpan::new(6000, 6040, 40),
            ],
            junctions: vec![CandidateJunction::new(
                1100,
                6000,
                100,
                40,
                SpliceStrand::Forward,
            )],
            cigar: ops.iter().map(|&(l, o)| encode_cigar_op(l, o)).collect(),
            ..LongReadAlignment::default()
        };
        let got = drop_unsupported_terminal_exons(&chr, read, &mut aln);
        assert_eq!(got, dropped);
    }
}

#[test]
fn skipped_annotated_exon_is_put_back_only_if_the_read_has_it() {
    let g = synth_ref(0x0A07_0003, 5_000);
    let st = SpliceStrand::Forward;
    let chr = IndexedChrom {
        ref_seq: g.clone(),
        annotated_donors: vec![(1_200, 2_000, st), (2_040, 3_000, st)],
        annotated_acceptors: vec![(2_000, 1_200, st), (3_000, 2_040, st)],
        ..IndexedChrom::default()
    };
    // The 40 bases of the middle exon were aligned to 20 intron bases on either side.
    let run = |read: &[u8]| {
        let mut aln = LongReadAlignment {
            spans: vec![
                AlignedSpan::new(1_000, 1_220, 220),
                AlignedSpan::new(2_980, 3_200, 220),
            ],
            junctions: vec![CandidateJunction::new(1_220, 2_980, 220, 220, st)],
            q_end: 440,
            ..Default::default()
        };
        populate_long_alignment_cigar(&chr.ref_seq, read, &mut aln);
        snap_junctions_to_annotation(&chr, read, &mut aln);
        let introns = aln.junctions.iter().map(|j| (j.donor_pos, j.acceptor_pos));
        introns.collect::<Vec<_>>()
    };
    let with_exon = [&g[1_000..1_200], &g[2_000..2_040], &g[3_000..3_200]].concat();
    assert_eq!(run(&with_exon), [(1_200, 2_000), (2_040, 3_000)]);
    // A read that matches the intron bases keeps its novel junction.
    let novel = [&g[1_000..1_220], &g[2_980..3_200]].concat();
    assert_eq!(run(&novel), [(1_220, 2_980)]);
}

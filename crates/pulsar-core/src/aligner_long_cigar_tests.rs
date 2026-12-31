use super::*;
#[test]
fn refine_denovo_intron_split_handles_overlapping_anchors_symmetrically() {
    let mut ref_seq = vec![b'A'; 2000];
    ref_seq[500..502].copy_from_slice(b"GT");
    ref_seq[1498..1500].copy_from_slice(b"AG");
    let chr = IndexedChrom {
        name: "chr1".into(),
        ref_seq,
        ..IndexedChrom::default()
    };
    let read = vec![b'A'; 100];
    // Pass overlapping read anchors: r1 = 60, r2 = 40 (r1 > r2), centered around r_mid = 50
    let (d, a, st) = refine_denovo_intron_split(&chr, &read, (60, 510), (40, 1490));
    assert_eq!(d, 500);
    assert_eq!(a, 1500);
    assert_eq!(st, SpliceStrand::Forward);
}

#[test]
fn append_oriented_seq_matches_orient_seq_across_edge_cases() {
    let cases: &[&[u8]] = &[b"", b"ACGTN", b"acgtUuRr!", b"ACGTU", &[0xFF, b'A', b'C']];
    for &raw in cases {
        for is_rc in [false, true] {
            let mut got = String::new();
            append_oriented_seq(&mut got, raw, is_rc);
            let oriented = orient_seq(raw, is_rc);
            let want = std::str::from_utf8(&oriented)
                .ok()
                .filter(|s| !s.is_empty())
                .unwrap_or("*");
            assert_eq!(got, want, "raw={raw:?} is_rc={is_rc}");
        }
    }
}

#[test]
fn format_long_sam_emits_hp_and_ps_tags_when_phased() {
    let mut aln = LongReadAlignment {
        start: 100,
        end: 110,
        q_end: 10,
        cigar: vec![encode_cigar_op(10, CIGAR_OP_M)],
        spans: vec![AlignedSpan::new(100, 110, 10)],
        haplotype: HaplotypeTag::AltH1,
        phase_set: 101,
        ..LongReadAlignment::default()
    };
    let sam = format_long_sam_record("r1", b"ACGTACGTAC", &[], &aln, "chr1", 1, 1);
    assert!(sam.ends_with("\tHP:i:1\tPS:i:101"), "{sam}");
    aln.haplotype = HaplotypeTag::RefH2;
    let sam2 = format_long_sam_record("r2", b"ACGTACGTAC", &[], &aln, "chr1", 1, 1);
    assert!(sam2.ends_with("\tHP:i:2\tPS:i:101"), "{sam2}");
    aln.phase_set = 0;
    let sam3 = format_long_sam_record("r3", b"ACGTACGTAC", &[], &aln, "chr1", 1, 1);
    assert!(
        sam3.ends_with("\tHP:i:2") && !sam3.contains("PS:i:"),
        "{sam3}"
    );
    aln.haplotype = HaplotypeTag::Unknown;
    aln.phase_set = 101;
    let sam4 = format_long_sam_record("r4", b"ACGTACGTAC", &[], &aln, "chr1", 1, 1);
    assert!(!sam4.contains("HP:i:") && !sam4.contains("PS:i:"), "{sam4}");
}

/// An alignment that begins or ends in a gap is trimmed to its first and last aligned pair, and a
/// terminal span without one aligned base goes with its (false) junction.
#[test]
fn edge_gaps_are_trimmed_with_their_spans() {
    let span = |start, end| AlignedSpan::new(start, end, 0);
    let mut aln = LongReadAlignment {
        spans: vec![span(100, 104), span(200, 210), span(300, 305)],
        junctions: vec![CandidateJunction::new(104, 200, 0, 0, SpliceStrand::Forward); 2],
        ..LongReadAlignment::default()
    };
    let mut ops = [vec![1], vec![2; 6], vec![0; 8], vec![2; 2], vec![1; 3]].concat();
    // 1I 6D (the first span and 2 bases of the second), then 8M, then 2D 3I.
    assert_eq!(trim_edge_gaps(&mut ops, &mut aln, false), (1, 22));
    assert_eq!(
        (aln.start, aln.spans.len(), aln.junctions.len()),
        (202, 2, 1)
    );
    assert_eq!(trim_edge_gaps(&mut ops, &mut aln, true), (3, 18));
    assert_eq!((aln.end, ops), (303, vec![0; 8]));
}

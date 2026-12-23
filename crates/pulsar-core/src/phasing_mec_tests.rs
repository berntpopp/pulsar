use super::*;
use crate::aligner::IndexContig;
use crate::splicing::{AlignedSpan, CandidateJunction};

#[test]
fn test_is_editing_base_pair_unknown_strand_relaxation() {
    let mut v = DiscoveredRnaVariant {
        chrom_id: 0,
        pos_0b: 100,
        ref_base: b'T',
        alt_base: b'C',
        strand: SpliceStrand::Unknown,
        ref_count: 5,
        alt_count: 5,
        depth: 10,
        af: 0.5,
        gq: 30,
        class: VariantClass::GermlineHet,
        phase_set_1b: None,
        alt_on_hap1: true,
        linkage_r2: 1.0,
    };
    // Issue #301: T>C with unk_ok = true should be recognized as A-to-I editing on reverse strand
    assert_eq!(is_editing_base_pair(&v, true, false), (true, false));
    assert_eq!(is_editing_base_pair(&v, false, false), (false, false));

    // G>A with unk_ok = true should be recognized as C-to-U editing on reverse strand
    v.ref_base = b'G';
    v.alt_base = b'A';
    assert_eq!(is_editing_base_pair(&v, true, false), (false, true));
    assert_eq!(is_editing_base_pair(&v, false, false), (false, false));
}

fn all_5mers_index() -> VariantSplicedIndex {
    let seq: Vec<u8> = (0..1024u32)
        .flat_map(|k| (0..5).map(move |i| b"ACGT"[((k >> (2 * (4 - i))) & 3) as usize]))
        .collect();
    VariantSplicedIndex::build(
        &[IndexContig {
            name: "c".into(),
            seq,
        }],
        &[],
        &[],
    )
}

#[test]
fn unanimous_hom_alt_is_rejected_by_context_only_when_edit_like() {
    // Issue #346: the 5-mer motif guard matches 78 % of contexts, so it must only gate
    // strand-consistent A-to-I / C-to-U pairs, not transversions or antisense transitions.
    let idx = all_5mers_index();
    let model = HomModel::snv(&crate::phasing::PhasingConfig::default());
    let pos = 5 * 0b00_01_00_01_00 + 2;
    assert_eq!(
        &idx.chroms[0].ref_seq[pos as usize - 2..=pos as usize + 2],
        b"ACACA"
    );
    let call = |alt, strand, n| {
        try_build_hom_alt_variant(&idx, (0, pos, b'A', alt), (0, n), model, strand)
    };
    assert!(
        call(b'C', SpliceStrand::Forward, 30).is_some(),
        "30/30 A>C must be 1/1"
    );
    assert!(
        call(b'G', SpliceStrand::Reverse, 30).is_some(),
        "30/30 A>G (-) must be 1/1"
    );
    assert!(
        call(b'C', SpliceStrand::Forward, 8).is_some(),
        "8/8 A>C must be 1/1"
    );
    assert!(call(b'C', SpliceStrand::Forward, 7).is_none());
    // LR-3: a transversion needs no strand, and one REF read error in 31 is no evidence for a het.
    assert!(call(b'C', SpliceStrand::Unknown, 30).is_some());
    let with_ref = |r| {
        let site = (0, pos, b'A', b'C');
        try_build_hom_alt_variant(&idx, site, (r, 30), model, SpliceStrand::Forward)
    };
    assert!(with_ref(1).is_some_and(|v| v.af < 1.0));
    assert!(with_ref(4).is_none());
    // A transition of unknown strand may be editing on either strand: the motif guard applies.
    assert!(call(b'G', SpliceStrand::Unknown, 30).is_none());
    // Strand-consistent A-to-I (A>G on +) in a modification-motif context stays guarded.
    assert!(call(b'G', SpliceStrand::Forward, 30).is_none());
    // Outside the motif, A-to-I is a 1/1 call from 18 reads on.
    let free = 5 * 0b11_11_00_11_00 + 2;
    assert_eq!(
        &idx.chroms[0].ref_seq[free as usize - 2..=free as usize + 2],
        b"TTATA"
    );
    let edit = |n| {
        let site = (0, free, b'A', b'G');
        try_build_hom_alt_variant(&idx, site, (0, n), model, SpliceStrand::Forward)
    };
    assert!(
        edit(18).is_some(),
        "18/18 A>G (+) outside the motif must be 1/1"
    );
    assert!(edit(17).is_none());
}

#[test]
fn discordant_fraction_gate_retains_ase_skewed_edge() {
    let mk = |pos_0b| DiscoveredRnaVariant {
        chrom_id: 0,
        pos_0b,
        ref_base: b'C',
        alt_base: b'G',
        ref_count: 10,
        alt_count: 20,
        depth: 30,
        af: 0.45,
        gq: 90,
        strand: SpliceStrand::Forward,
        class: VariantClass::GermlineHet,
        phase_set_1b: None,
        alt_on_hap1: false,
        linkage_r2: 0.0,
    };
    let mut vars = vec![mk(100), mk(200)];
    let mut edges = FxHashMap::from_iter([((0, 1), [2, 0, 1, 20])]);
    let (a1, _, d1) = build_linkage_adjacency(true, 2, &edges, &mut vars);
    assert_eq!((&a1[0][..], &d1[..]), (&[(1, 21)][..], &[false, false][..]));
    edges.insert((0, 1), [2, 0, 3, 20]);
    let (a2, _, d2) = build_linkage_adjacency(true, 2, &edges, &mut vars);
    assert_eq!((a2[0].len(), &d2[..]), (0, &[true, true][..]));
    // Skewed low-r^2 noise (discordant >= minor concordant) must NOT form a linkage edge.
    edges.insert((0, 1), [40, 2, 2, 2]);
    let (a3, _, d3) = build_linkage_adjacency(true, 2, &edges, &mut vars);
    assert_eq!((a3[0].len(), &d3[..]), (0, &[true, true][..]));
}

/// LR-10: the look-up at the two splice sites must count the same reads as a scan over all exons
/// and introns (the previous implementation, kept here as the oracle).
#[test]
fn exclusion_reads_match_a_full_scan() {
    use rand::{Rng, SeedableRng};
    let scan = |aln: &LongReadAlignment, (d, a): (u32, u32)| {
        let j: Vec<_> = (aln.junctions.iter())
            .map(|j| (j.donor_pos, j.acceptor_pos))
            .collect();
        let exon = |s: &AlignedSpan| (s.start <= d && s.end > d) || (s.start < a && s.end >= a);
        let intron = |&(jd, ja): &(u32, u32)| (jd <= d && ja >= a) || jd == d || ja == a;
        let crosses = aln.spans.iter().any(exon) || j.iter().any(intron);
        aln.start < d && aln.end > a && !j.contains(&(d, a)) && crosses
    };
    let mut rng = rand_chacha::ChaCha8Rng::seed_from_u64(10);
    let mut seen = [0usize; 2];
    for _ in 0..4_000 {
        let mut at = rng.gen_range(1..12);
        let mut aln = LongReadAlignment {
            start: at,
            ..LongReadAlignment::default()
        };
        for _ in 0..rng.gen_range(1..6) {
            let end = at + rng.gen_range(1..8);
            aln.spans.push(AlignedSpan::new(at, end, 1));
            // Exons may also be separated by a gap that is not an intron.
            at = end + rng.gen_range(1..8);
            if rng.gen_bool(0.8) {
                aln.junctions.push(CandidateJunction {
                    donor_pos: end,
                    acceptor_pos: at,
                    left_anchor: 1,
                    right_anchor: 1,
                    strand: SpliceStrand::Unknown,
                    ambiguous: false,
                });
            }
        }
        aln.end = aln.spans.last().map_or(0, |s| s.end);
        aln.junctions.retain(|j| j.acceptor_pos < aln.end);
        for _ in 0..20 {
            let d = rng.gen_range(1..50);
            let site = (d, d + rng.gen_range(1..20));
            let want = scan(&aln, site);
            assert_eq!(excludes_junction(&aln, site), want, "{site:?} {aln:?}");
            seen[usize::from(want)] += 1;
        }
    }
    assert!(seen.iter().all(|&n| n > 1_000), "{seen:?}");
}

use super::*;
use crate::aligner::IndexContig;
use crate::phasing_model::HomModel;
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
    let idx = all_5mers_index();
    let ont = PhasingConfig::default();
    let drna = PhasingConfig {
        platform: Some(LongReadPlatform::OntDrna),
        ..ont
    };
    let hifi = PhasingConfig {
        platform: Some(LongReadPlatform::Hifi),
        allow_homopolymer_indels: true,
        min_hom_depth: 5,
        ..ont
    };
    let (m_ont, m_hifi) = (HomModel::snv(&ont), HomModel::snv(&hifi));
    let (tag, acaca) = (5 * 0b01_11_00_10_00 + 2, 5 * 0b00_01_00_01_00 + 2);
    assert_eq!(
        &idx.chroms[0].ref_seq[tag as usize - 2..=tag as usize + 2],
        b"CTAGA"
    );
    assert_eq!(
        &idx.chroms[0].ref_seq[acaca as usize - 2..=acaca as usize + 2],
        b"ACACA"
    );
    let (fwd, rev, unk) = (
        SpliceStrand::Forward,
        SpliceStrand::Reverse,
        SpliceStrand::Unknown,
    );
    let ok = |p, a, c, st| try_build_hom_alt_variant(&idx, (0, p, b'A', a), c, (m_ont, &ont), st);
    assert!(ok(tag, b'C', (0, 30), fwd).is_some() && ok(tag, b'G', (0, 30), rev).is_some());
    assert!(ok(tag, b'C', (0, 8), fwd).is_some() && ok(tag, b'C', (0, 7), fwd).is_none());
    assert!(ok(tag, b'C', (0, 30), unk).is_some() && ok(tag, b'C', (4, 30), fwd).is_none());
    assert!(ok(tag, b'C', (1, 30), fwd).is_some_and(|v| v.af < 1.0));
    assert!(ok(tag, b'G', (0, 17), fwd).is_none() && ok(tag, b'G', (0, 18), fwd).is_some());
    assert!(ok(acaca, b'G', (0, 10), fwd).is_some());
    assert!(
        try_build_hom_alt_variant(&idx, (0, tag, b'A', b'G'), (0, 30), (m_ont, &drna), fwd)
            .is_none()
    );
    assert!(
        try_build_hom_alt_variant(&idx, (0, acaca, b'A', b'G'), (0, 17), (m_ont, &drna), fwd)
            .is_none()
    );
    assert!(
        try_build_hom_alt_variant(&idx, (0, acaca, b'A', b'G'), (0, 18), (m_ont, &drna), fwd)
            .is_some()
    );
    let hp3 = 5 * 0b01_01_01_00_10 + 3; // CCCAG -> pos 3 is 'A' flanked left by CCC (3-bp HP)
    assert!(
        try_build_hom_alt_variant(&idx, (0, hp3, b'A', b'G'), (0, 30), (m_ont, &drna), fwd)
            .is_none()
    );
    assert!(
        try_build_hom_alt_variant(&idx, (0, acaca, b'A', b'C'), (0, 10), (m_ont, &drna), fwd)
            .is_some()
    );
    assert!(
        try_build_hom_alt_variant(&idx, (0, tag, b'A', b'G'), (0, 5), (m_hifi, &hifi), fwd)
            .is_some()
    );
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
    let pcfg = PhasingConfig::default();
    let mut vars = vec![mk(100), mk(200)];
    let mut edges = FxHashMap::from_iter([((0, 1), [2, 0, 1, 20])]);
    let (a1, l1) = build_linkage_adjacency(true, 2, &edges, &mut vars, &pcfg);
    assert_eq!(
        (&a1[0][..], &l1.has_disc_hc[..]),
        (&[(1, 21)][..], &[false, false][..])
    );
    edges.insert((0, 1), [2, 0, 3, 20]);
    let (a2, l2) = build_linkage_adjacency(true, 2, &edges, &mut vars, &pcfg);
    assert_eq!((a2[0].len(), &l2.has_disc_hc[..]), (0, &[true, true][..]));
    // Skewed low-r^2 noise (discordant >= minor concordant) must NOT form a linkage edge.
    edges.insert((0, 1), [40, 2, 2, 2]);
    let (a3, l3) = build_linkage_adjacency(true, 2, &edges, &mut vars, &pcfg);
    assert_eq!((a3[0].len(), &l3.has_disc_hc[..]), (0, &[true, true][..]));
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

#[test]
fn reconcile_phase_sets_drops_singleton_and_refreshes_remaining_spans() {
    use crate::phasing::reconcile_phase_sets;
    let mk = |pos_0b, ps| DiscoveredRnaVariant {
        chrom_id: 0,
        pos_0b,
        ref_base: b'A',
        alt_base: b'G',
        ref_count: 10,
        alt_count: 10,
        depth: 20,
        af: 0.5,
        gq: 60,
        strand: SpliceStrand::Forward,
        class: VariantClass::GermlineHet,
        phase_set_1b: Some(ps),
        alt_on_hap1: true,
        linkage_r2: 1.0,
    };
    let mk_ps = |phase_set_1b, end_pos_1b, genomic_span_bp, num_snps| PhaseSetSummary {
        phase_set_1b,
        end_pos_1b,
        genomic_span_bp,
        num_snps,
        ..Default::default()
    };
    let mut vars = vec![mk(200, 101), mk(500, 501), mk(600, 501)];
    let mut ps = vec![mk_ps(101, 201, 101, 2), mk_ps(501, 901, 401, 3)];
    reconcile_phase_sets(&mut vars, &mut Vec::new(), &mut ps);
    assert_eq!(ps.len(), 1);
    assert_eq!(
        (
            ps[0].phase_set_1b,
            ps[0].num_snps,
            ps[0].end_pos_1b,
            ps[0].genomic_span_bp
        ),
        (501, 2, 601, 101)
    );
    assert_eq!((vars[0].phase_set_1b, vars[0].alt_on_hap1), (None, false));
    assert_eq!(vars[1].phase_set_1b, Some(501));
    let mut tags = vec![
        Some((101, HaplotypeTag::AltH1)),
        Some((501, HaplotypeTag::RefH2)),
    ];
    let mut alns = vec![
        Some(LongReadAlignment::default()),
        Some(LongReadAlignment::default()),
    ];
    prune_unlinked_read_tags(&ps, &mut tags, &mut alns);
    assert_eq!(tags, [None, Some((501, HaplotypeTag::RefH2))]);
    let hp = |a: &Option<LongReadAlignment>| a.as_ref().map(|x| (x.haplotype, x.phase_set));
    assert_eq!(hp(&alns[0]), Some((HaplotypeTag::Unknown, 0)));
    assert_eq!(hp(&alns[1]), Some((HaplotypeTag::RefH2, 501)));
}

#[test]
fn indexed_asj_exclusion_counts_match_full_scan() {
    let mk_aln = |start: u32, end: u32, juncs: &[(u32, u32)]| LongReadAlignment {
        start,
        end,
        spans: if juncs.is_empty() {
            vec![AlignedSpan::new(
                start,
                end,
                u16::try_from(end - start).unwrap_or(0),
            )]
        } else {
            let (d, a) = juncs[0];
            vec![AlignedSpan::new(start, d, 50), AlignedSpan::new(a, end, 50)]
        },
        junctions: juncs
            .iter()
            .map(|&(d, a)| CandidateJunction::new(d, a, 50, 50, SpliceStrand::Forward))
            .collect(),
        ..Default::default()
    };
    let alns = vec![
        Some(mk_aln(10, 80, &[])),
        Some(mk_aln(100, 350, &[(150, 250)])),
        Some(mk_aln(100, 350, &[])),
        Some(mk_aln(120, 350, &[(150, 250)])),
        Some(mk_aln(260, 400, &[])),
    ];
    let tags = vec![
        Some((101, HaplotypeTag::AltH1)),
        Some((101, HaplotypeTag::AltH1)),
        Some((101, HaplotypeTag::RefH2)),
        Some((101, HaplotypeTag::AltH1)),
        Some((101, HaplotypeTag::RefH2)),
    ];
    let vars = vec![DiscoveredRnaVariant {
        chrom_id: 0,
        pos_0b: 100,
        ref_base: b'A',
        alt_base: b'G',
        ref_count: 2,
        alt_count: 3,
        depth: 5,
        af: 0.6,
        gq: 30,
        strand: SpliceStrand::Forward,
        class: VariantClass::GermlineHet,
        phase_set_1b: Some(101),
        alt_on_hap1: true,
        linkage_r2: 1.0,
    }];
    let rows = compute_asj_table(&vars, &tags, &alns);
    assert_eq!(rows.len(), 1);
    assert_eq!(
        (
            rows[0].h1_inc,
            rows[0].h1_exc,
            rows[0].h2_inc,
            rows[0].h2_exc
        ),
        (2, 0, 0, 1)
    );
}

/// Issue #403: a 2-SNP transition phase set containing a strand-known non-editing partner (e.g.
/// `G>A` + `C>T` on `+` strand, or `G>A` + `C>T` on `-` strand) and high-GQ ASE-skewed minor-hap
/// hets (`AF=0.27`, `GQ>=30`) must remain phased `GermlineHet`, while coupled same-strand `A>G`
/// editing pairs still classify as `RnaEditAtoI`.
#[test]
fn non_edit_two_snp_phase_set_and_ase_skewed_het_survive_editing_filter() {
    use crate::aligner::{IndexContig, VariantSplicedIndex};
    let idx = VariantSplicedIndex::build(
        &[IndexContig {
            name: "chr1".into(),
            seq: vec![b'C'; 4_000],
        }],
        &[],
        &[],
    );
    let mk = |pos_0b, (ref_base, alt_base), (ref_count, alt_count), strand| DiscoveredRnaVariant {
        chrom_id: 0,
        pos_0b,
        ref_base,
        alt_base,
        ref_count,
        alt_count,
        depth: ref_count + alt_count,
        af: f64::from(alt_count) / f64::from(ref_count + alt_count),
        gq: 99,
        strand,
        class: VariantClass::GermlineHet,
        phase_set_1b: None,
        alt_on_hap1: false,
        linkage_r2: 0.0,
    };
    let mut vars = vec![
        // `+` strand 2-SNP block: non-editing G>A + C>T (AF=0.73), plus ASE minor-hap G>A (0.27)
        mk(100, (b'G', b'A'), (27, 73), SpliceStrand::Forward),
        mk(200, (b'C', b'T'), (27, 73), SpliceStrand::Forward),
        mk(300, (b'G', b'A'), (73, 27), SpliceStrand::Forward),
        // `-` strand 2-SNP block: G>A (C-to-U on `-`) + non-editing C>T
        mk(1_100, (b'G', b'A'), (30, 70), SpliceStrand::Reverse),
        mk(1_200, (b'C', b'T'), (30, 70), SpliceStrand::Reverse),
        // `+` strand coupled A>G + A>G editing pair (no non-editing partner -> still RnaEditAtoI)
        mk(2_100, (b'A', b'G'), (40, 40), SpliceStrand::Forward),
        mk(2_200, (b'A', b'G'), (40, 40), SpliceStrand::Forward),
    ];
    let mut read_obs = Vec::new();
    for i in 0..100 {
        let h2 = i < 73;
        read_obs.push(vec![(0, h2), (1, h2), (2, !h2)]);
    }
    for i in 0..100 {
        let h2 = i < 70;
        read_obs.push(vec![(3, h2), (4, h2)]);
    }
    for i in 0..80 {
        let ed = i < 40;
        read_obs.push(vec![(5, ed), (6, ed)]);
    }
    let alns = vec![None; read_obs.len()];
    let pcfg = PhasingConfig::default();
    let (ps, _) = solve_phase_sets_and_tag_reads(&idx, &alns, &mut vars, &read_obs, &pcfg);
    for i in [0, 1, 2, 3, 4] {
        assert_eq!(vars[i].class, VariantClass::GermlineHet, "var {i}");
        assert!(vars[i].phase_set_1b.is_some(), "var {i} unphased");
    }
    assert_eq!(vars[0].phase_set_1b, vars[2].phase_set_1b);
    assert_eq!(vars[3].phase_set_1b, vars[4].phase_set_1b);
    assert_eq!(vars[5].class, VariantClass::RnaEditAtoI);
    assert_eq!(vars[6].class, VariantClass::RnaEditAtoI);
    assert_eq!(ps.len(), 2);
}

/// `--call-preset sensitive` accepts links with `r^2 >= 0.50`. One conflicting read of nine (`r^2`
/// 0.64) still phases two variants, but must not turn an A>G editing site into a variant.
#[test]
fn a_weak_link_of_the_sensitive_preset_does_not_clear_an_editing_site() {
    let index = VariantSplicedIndex::build(&[], &[], &[]);
    let mk = |pos_0b, (ref_base, alt_base), (ref_count, alt_count), gq| DiscoveredRnaVariant {
        chrom_id: 0,
        pos_0b,
        ref_base,
        alt_base,
        ref_count,
        alt_count,
        depth: 9,
        af: f64::from(alt_count) / 9.0,
        gq,
        strand: SpliceStrand::Unknown,
        class: VariantClass::GermlineHet,
        phase_set_1b: None,
        alt_on_hap1: false,
        linkage_r2: 0.0,
    };
    let read_obs: Vec<_> = (0..9).map(|i| vec![(0, i < 4), (1, i < 5)]).collect();
    let cfg = PhasingConfig {
        platform: Some(LongReadPlatform::Hifi),
        min_edge_r2: 0.50,
        ..PhasingConfig::default()
    };
    for (bases, class, phased) in [
        ((b'A', b'C'), VariantClass::GermlineHet, true),
        ((b'A', b'G'), VariantClass::RnaEditAtoI, false),
        ((b'T', b'C'), VariantClass::RnaEditAtoI, false),
    ] {
        let mut vars = vec![
            mk(100, (b'C', b'G'), (5, 4), 46),
            mk(200, bases, (4, 5), 46),
        ];
        solve_phase_sets_and_tag_reads(&index, &[const { None }; 9], &mut vars, &read_obs, &cfg);
        assert_eq!(
            (vars[1].class, vars[1].phase_set_1b.is_some()),
            (class, phased)
        );
    }
}

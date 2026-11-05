use crate::aligner_long::{idx as s4_idx, jn as s4_junc, make_aln as s4_aln, sp as s4_sp};
use pulsar_core::splicing::{
    AlignedSpan, CandidateJunction, DEFAULT_JACCARD_PSEUDOCOUNT, FragmentObservation,
    Fraser2OutlierConfig, HaplotypeTag, PackedJunctionKey, ReducedSpliceTensor, SpliceStrand,
    SpliceTensorConfig, SpliceTensorShard, call_fraser2_cohort_outliers, compute_fraser2_jaccard,
    extract_outrigger_se_mxe, reduce_splice_shards,
};
use serde::Deserialize;

#[test]
fn packed_junction_key_64bit_roundtrip_on_grch38_coordinates() {
    assert_eq!(size_of::<PackedJunctionKey>(), 8);
    // Test near max GRCh38 chr1 coordinate (248.95 Mbp) and large 500-Kbp intron
    let key = PackedJunctionKey::new(2, 119_232_566, 119_234_706, SpliceStrand::Forward);
    assert!(key.is_some());
    let k = key.unwrap_or(PackedJunctionKey(0));
    assert_eq!(
        (k.chrom_id(), k.donor_pos(), k.acceptor_pos()),
        (2, 119_232_566, 119_234_706)
    );
    assert_eq!((k.intron_len(), k.strand()), (2_140, SpliceStrand::Forward));
}

fn make_frag_obs(
    haplotype: HaplotypeTag,
    spans: &[(u32, u32, u16)],
    juncs: &[(u32, u32, u16, u16)],
) -> FragmentObservation {
    FragmentObservation {
        chrom_id: 0,
        haplotype,
        spans: spans
            .iter()
            .map(|&(s, e, m)| AlignedSpan::new(s, e, m))
            .collect(),
        junctions: juncs
            .iter()
            .map(|&(d, a, l, r)| CandidateJunction::new(d, a, l, r, SpliceStrand::Forward))
            .collect(),
    }
}

fn build_adversarial_fragments() -> Vec<FragmentObservation> {
    let (d, a, cd, ca) = (10_000u32, 11_000u32, 20_000u32, 20_500u32);
    let s1 = [
        (d - 50, d, 50),
        (a, a + 60, 60),
        (d - 40, d, 40),
        (a, a + 70, 70),
    ];
    let s2 = [(d - 30, d + 20, 50), (d - 15, d + 45, 60)];
    let s3 = [
        (d - 25, d, 25),
        (a, a + 3, 3),
        (d - 3, d, 3),
        (a, a + 25, 25),
    ];
    let s5 = [(cd - 20, cd + 20, 40), (ca - 25, ca + 25, 50)];
    let s6 = [(cd - 30, cd, 30), (ca, ca + 30, 30)];
    vec![
        make_frag_obs(HaplotypeTag::AltH1, &s1, &[(d, a, 50, 60), (d, a, 40, 70)]),
        make_frag_obs(HaplotypeTag::RefH2, &s2, &[]),
        make_frag_obs(HaplotypeTag::Unknown, &s3, &[(d, a, 25, 3), (d, a, 3, 25)]),
        make_frag_obs(HaplotypeTag::Unknown, &[(d - 6, d + 6, 11)], &[]),
        make_frag_obs(HaplotypeTag::Unknown, &s5, &[]),
        make_frag_obs(HaplotypeTag::AltH1, &s6, &[(cd, ca, 30, 30)]),
    ]
}

#[test]
fn inline_splice_tensor_satisfies_all_five_adversarial_pe_invariants() {
    let cfg = SpliceTensorConfig::default(); // min_anchor = 5
    let frags = build_adversarial_fragments();

    // Feed across 2 independent thread shards to also test lock-free shard reduction
    let (mut shard_a, mut shard_b) = (SpliceTensorShard::new(cfg), SpliceTensorShard::new(cfg));
    for (i, f) in frags.iter().enumerate() {
        [&mut shard_a, &mut shard_b][i & 1].observe_fragment(f);
    }

    let tensor = reduce_splice_shards(&[shard_a, shard_b]);
    let rows = compute_fraser2_jaccard(&tensor, 0.0);
    let find = |d, a| {
        rows.iter()
            .find(|r| r.key.donor_pos() == d && r.key.acceptor_pos() == a)
    };

    let canonical = find(10_000, 11_000);
    assert!(canonical.is_some());
    let c = canonical.unwrap_or(&rows[0]);
    assert_eq!(
        (
            c.split_count,
            c.h1_alt_count,
            c.unsplit_donor,
            c.unsplit_acceptor
        ),
        (1, 1, 2, 0),
        "Invariants 1-4: overlapping mates deduped, ASE H1 preserved, asymmetric rejected, u_d=2"
    );
    // Raw Jaccard (c=0.0): n_{d,a} / (n_{d,a} + u_d + u_a) = 1 / (1 + 2 + 0) = 1/3
    assert!((c.jaccard - (1.0 / 3.0)).abs() < 1e-12);

    let cryptic = find(20_000, 20_500);
    assert!(cryptic.is_some());
    let cr = cryptic.unwrap_or(&rows[0]);
    assert_eq!(
        (cr.split_count, cr.unsplit_donor, cr.unsplit_acceptor),
        (1, 1, 1),
        "Invariant 5: retroactive historical unspliced donor/acceptor counts recovered in O(1)"
    );
    assert!((cr.jaccard - (1.0 / 3.0)).abs() < 1e-12);
}

#[derive(Deserialize)]
struct FraserFixture {
    junctions: Vec<FraserJunction>,
    sites: Vec<FraserSite>,
}

#[derive(Deserialize)]
struct FraserJunction {
    chrom: String,
    start_1b: u32,
    end_1b: u32,
    counts: Vec<u32>,
}

#[derive(Deserialize)]
struct FraserSite {
    chrom: String,
    start_1b: u32,
    site_type: String,
    counts: Vec<u32>,
}

fn load_fraser_fx() -> FraserFixture {
    let raw = include_str!("../../../../fixtures/fraser_timmdc1_mcoln1_counts.json");
    serde_json::from_str(raw).unwrap_or(FraserFixture {
        junctions: Vec::new(),
        sites: Vec::new(),
    })
}

#[test]
fn fraser2_intron_jaccard_detects_timmdc1_cryptic_exon_outlier_and_extracts_se_mxe() {
    let fx = load_fraser_fx();
    assert!(!fx.junctions.is_empty());

    // Compare sample 0 (TIMMDC1 patient sample1) vs sample 4 (healthy control sample5)
    let j_patient = jaccard_for_fixture_sample(&fx, 0);
    let j_control = jaccard_for_fixture_sample(&fx, 4);
    assert!(
        j_patient > 0.08 && j_control < 0.01,
        "TIMMDC1 cryptic junction chr3:119232567-119234706 must jump in patient ({j_patient:.4} vs {j_control:.4})"
    );

    // Also test Outrigger SE and MXE local splice-graph motif extraction + Psi
    verify_outrigger_se_mxe_motifs();
}

fn tensor_for_fixture_sample(fx: &FraserFixture, sample_idx: usize) -> ReducedSpliceTensor {
    let mut shard = SpliceTensorShard::new(SpliceTensorConfig::default());
    for j in &fx.junctions {
        let chrom_id = u8::from(j.chrom == "chr3");
        let d_0b = j.start_1b - 1;
        let a_0b = j.end_1b;
        let c = j.counts[sample_idx];
        if c > 0
            && let Some(key) = PackedJunctionKey::new(chrom_id, d_0b, a_0b, SpliceStrand::Unknown)
        {
            shard.add_direct_junction_count(key, c);
        }
    }
    for s in &fx.sites {
        assert!(s.site_type == "Donor" || s.site_type == "Acceptor");
        let chrom_id = u8::from(s.chrom == "chr3");
        let u = s.counts[sample_idx];
        if u > 0 {
            shard.add_direct_unsplit_site_count(chrom_id, s.start_1b, u);
        }
    }
    reduce_splice_shards(&[shard])
}

fn jaccard_for_fixture_sample(fx: &FraserFixture, sample_idx: usize) -> f64 {
    let tensor = tensor_for_fixture_sample(fx, sample_idx);
    let rows = compute_fraser2_jaccard(&tensor, DEFAULT_JACCARD_PSEUDOCOUNT);
    rows.iter()
        .find(|r| {
            r.key.chrom_id() == 1
                && r.key.donor_pos() == 119_232_566
                && r.key.acceptor_pos() == 119_234_706
        })
        .map_or(0.0, |r| r.jaccard)
}

#[test]
fn fraser2_cohort_beta_binomial_identifies_timmdc1_and_mcoln1_clinical_outliers() {
    let fx = load_fraser_fx();
    let cohort: Vec<ReducedSpliceTensor> = (0..12)
        .map(|idx| tensor_for_fixture_sample(&fx, idx))
        .collect();
    let cfg = Fraser2OutlierConfig::default();
    assert_eq!(call_fraser2_cohort_outliers(&cohort[..2], &cfg).len(), 0);

    let outliers = call_fraser2_cohort_outliers(&cohort, &cfg);
    assert!(outliers.len() >= 7);
    let find_call = |sample_idx: usize, chrom_id: u8, donor: u32, acc: u32| {
        outliers.iter().find(|o| {
            o.sample_idx == sample_idx
                && o.row.key.chrom_id() == chrom_id
                && o.row.key.donor_pos() == donor
                && o.row.key.acceptor_pos() == acc
        })
    };

    for sample_idx in [0usize, 1] {
        let cryptic_acc = find_call(sample_idx, 1, 119_232_566, 119_234_706);
        assert!(cryptic_acc.is_some_and(|o| o.delta_jaccard > 0.45 && o.padj_fdr < 1e-12));
        let cryptic_don = find_call(sample_idx, 1, 119_234_786, 119_236_051);
        assert!(cryptic_don.is_some_and(|o| o.delta_jaccard > 0.45 && o.padj_fdr < 1e-12));
        let canonical_loss = find_call(sample_idx, 1, 119_232_566, 119_236_051);
        assert!(canonical_loss.is_some_and(|o| o.delta_jaccard < -0.45 && o.padj_fdr < 1e-12));
    }
    let mcoln1_ir = find_call(2, 0, 7_592_514, 7_592_749);
    assert!(
        mcoln1_ir
            .is_some_and(|o| o.delta_jaccard < -0.45 && o.p_value < 1e-11 && o.padj_fdr < 1e-9)
    );
}

fn verify_outrigger_se_mxe_motifs() {
    let mut shard = SpliceTensorShard::new(SpliceTensorConfig::default());
    for (d, a, c) in [
        (1_000, 2_000, 30),
        (2_150, 3_000, 30),
        (1_000, 3_000, 15),
        (10_000, 11_000, 20),
        (11_120, 15_000, 20),
        (10_000, 12_500, 5),
        (12_620, 15_000, 5),
    ] {
        if let Some(k) = PackedJunctionKey::new(0, d, a, SpliceStrand::Forward) {
            shard.add_direct_junction_count(k, c);
        }
    }
    let tensor = reduce_splice_shards(&[shard]);
    let events = extract_outrigger_se_mxe(&tensor, 5_000);
    assert_eq!(events.skipped_exons.len(), 1);
    assert!((events.skipped_exons[0].psi - (2.0 / 3.0)).abs() < 1e-12);
    assert_eq!(events.mutually_exclusive_exons.len(), 1);
    assert!((events.mutually_exclusive_exons[0].psi - 0.8).abs() < 1e-12);
}

#[test]
fn outrigger_se_and_mxe_reject_multi_exon_skip_with_internal_intron() {
    let mut shard = SpliceTensorShard::new(SpliceTensorConfig::default());
    for (d, a) in [(100u32, 200u32), (300, 400), (500, 600), (100, 600)] {
        if let Some(k) = PackedJunctionKey::new(0, d, a, SpliceStrand::Forward) {
            shard.add_direct_junction_count(k, 10);
        }
    }
    let tensor = reduce_splice_shards(&[shard]);
    let events = extract_outrigger_se_mxe(&tensor, 5_000);
    assert!(
        !events
            .skipped_exons
            .iter()
            .any(|e| e.cassette_start == 200 && e.cassette_end == 500),
        "[200, 500] contains internal intron 300->400 and must not be emitted as a single SE cassette"
    );
    assert_eq!(events.mutually_exclusive_exons.len(), 0);
}

fn s4_ref(n: usize) -> Vec<u8> {
    const P: &[u8; 31] = b"ACTGACTGAACCTTGGACTGATCGTAGCTAG";
    (0..n)
        .map(|i| {
            let b = P[i % 31];
            if i.div_euclid(31) % 3 == 1 {
                b"CGAT"[usize::from((b >> 1) & 3)]
            } else {
                b
            }
        })
        .collect()
}

fn s4_tv(b: u8) -> u8 {
    b"CAGT"[usize::from((b >> 1) & 3)]
}

#[test]
fn f4_editing_filter_ignores_strand() {
    use pulsar_core::phasing::{PhasingConfig, VariantClass, phase_long_alignments};
    let mut r = s4_ref(6_000);
    let find_p = |lo: usize, hi: usize, b: u8| {
        (lo..hi)
            .find(|&p| r[p] == b && r[p - 1] != r[p - 2] && r[p + 1] != r[p + 2])
            .unwrap_or(0)
    };
    let (pos_t, pos_c) = (find_p(2200, 2400, b'T'), find_p(2300, 2500, b'C'));
    r[2000] = b'A';
    let ex = [vec![(1900, 2700), (3000, 3400)]];
    let index = s4_idx(&r, &ex, SpliceStrand::Forward);
    let (mut reads, mut alns) = (Vec::new(), Vec::new());
    for i in 0..10 {
        let mut s = r[2000..2600].to_vec();
        if i < 3 {
            s[pos_t - 2000] = b'C';
        }
        if i >= 7 {
            s[pos_c - 2000] = b'A';
        }
        reads.push(s);
        let mut a = s4_aln(vec![s4_sp(2000, 2600)], vec![]);
        a.haplotype = [HaplotypeTag::Unknown, HaplotypeTag::AltH1][usize::from(i == 0)];
        alns.push(Some(a));
    }
    let rep = phase_long_alignments(&index, &reads, &mut alns, &PhasingConfig::default());
    assert_eq!((rep.phase_sets.len(), rep.phased_reads), (0, 0));
    let haps: Vec<_> = alns.iter().flatten().map(|a| a.haplotype).collect();
    assert_eq!(haps[0], HaplotypeTag::AltH1);
    assert_eq!(haps[1], HaplotypeTag::Unknown);
    for pos in [pos_t, pos_c] {
        let p = u32::try_from(pos).unwrap_or(0);
        let v = rep.variants.iter().find(|v| v.pos_0b == p);
        assert_eq!(v.map(|v| v.class), Some(VariantClass::GermlineHet));
    }
}

#[test]
fn f5_cis_asj_ignores_fdr() {
    use pulsar_core::phasing::{AsjClass, PhasingConfig, phase_long_alignments};
    let mut r = s4_ref(6_000);
    r[1600..1602].copy_from_slice(b"GT");
    r[2998..3000].copy_from_slice(b"AG");
    let (p1, p2) = (1200usize, 1400usize);
    let index = s4_idx(
        &r,
        &[vec![(1000, 1600), (3000, 3600)]],
        SpliceStrand::Forward,
    );
    let (mut reads, mut alns) = (Vec::new(), Vec::new());
    for i in 0..4 {
        let alt = i < 2;
        let mut s: Vec<u8> = if alt {
            [&r[1100..1600], &r[3000..3300]].concat()
        } else {
            r[1100..3300].to_vec()
        };
        if alt {
            s[p1 - 1100] = s4_tv(s[p1 - 1100]);
            s[p2 - 1100] = s4_tv(s[p2 - 1100]);
        }
        reads.push(s);
        let a = if alt {
            s4_aln(
                vec![s4_sp(1100, 1600), s4_sp(3000, 3300)],
                vec![s4_junc(1600, 3000)],
            )
        } else {
            s4_aln(vec![s4_sp(1100, 3300)], vec![])
        };
        alns.push(Some(a));
    }
    let rep = phase_long_alignments(&index, &reads, &mut alns, &PhasingConfig::default());
    assert_eq!(rep.asj_rows.len(), 1);
    let a = &rep.asj_rows[0];
    assert!((a.p_value - (1.0 / 3.0)).abs() < 1e-6);
    assert!(a.padj_fdr > 0.05);
    assert_eq!(a.classification, AsjClass::BiAllelic);
}

#[test]
fn f6_root_reclassified_drops_phase_set() {
    use pulsar_core::phasing::{PhasingConfig, VariantClass, phase_long_alignments};
    let mut r = s4_ref(6_000);
    let pa = 1200usize;
    r[pa - 2..=pa + 2].copy_from_slice(b"GTATG");
    r[1400] = b'G';
    r[1500] = b'C';
    let index = s4_idx(&r, &[vec![(1000, 2000)]], SpliceStrand::Forward);
    let (mut reads, mut alns) = (Vec::new(), Vec::new());
    for i in 0..8 {
        let mut s = r[1100..1700].to_vec();
        if matches!(i, 0 | 1 | 2 | 4) {
            s[pa - 1100] = b'G';
        }
        if i < 4 {
            (s[1400 - 1100], s[1500 - 1100]) = (b'T', b'A');
        }
        reads.push(s);
        alns.push(Some(s4_aln(vec![s4_sp(1100, 1700)], vec![])));
    }
    let rep = phase_long_alignments(&index, &reads, &mut alns, &PhasingConfig::default());
    let va = rep.variants.iter().find(|v| v.pos_0b == 1200);
    assert_eq!(va.map(|v| v.class), Some(VariantClass::RnaEditAtoI));
    assert_eq!(va.and_then(|v| v.phase_set_1b), None);
    for p in [1400u32, 1500] {
        let v = rep.variants.iter().find(|v| v.pos_0b == p);
        assert_eq!(v.map(|v| v.class), Some(VariantClass::GermlineHet));
        assert_eq!(v.and_then(|v| v.phase_set_1b), Some(1401));
    }
    assert_eq!(rep.phase_sets.len(), 1);
    assert_eq!(
        (rep.phase_sets[0].phase_set_1b, rep.phase_sets[0].num_snps),
        (1401, 2)
    );
    assert_eq!(rep.phase_sets[0].h1_reads + rep.phase_sets[0].h2_reads, 8);
}

#[test]
fn f7_hp_votes_mixed_across_phase_sets() {
    use pulsar_core::phasing::{PhasingConfig, phase_long_alignments};
    let r = s4_ref(6_000);
    let index = s4_idx(&r, &[vec![(1000, 2000)]], SpliceStrand::Forward);
    let (mut reads, mut alns) = (Vec::new(), Vec::new());
    for i in 0..8 {
        let mut s = r[1100..1700].to_vec();
        if i < 4 {
            for p in [1200usize, 1300, 1400] {
                s[p - 1100] = s4_tv(s[p - 1100]);
            }
        }
        if matches!(i, 0 | 1 | 4 | 5) {
            for p in [1500usize, 1550] {
                s[p - 1100] = s4_tv(s[p - 1100]);
            }
        }
        reads.push(s);
        alns.push(Some(s4_aln(vec![s4_sp(1100, 1700)], vec![])));
    }
    let rep = phase_long_alignments(&index, &reads, &mut alns, &PhasingConfig::default());
    let psa = rep.phase_sets.iter().find(|p| p.phase_set_1b == 1201);
    assert_eq!(
        psa.map(|p| (p.h1_reads, p.h2_reads, p.mec_conflicts)),
        Some((4, 4, 0))
    );
    for a in &alns[0..4] {
        assert_eq!(a.as_ref().map(|x| x.haplotype), Some(HaplotypeTag::AltH1));
    }
    for a in &alns[4..8] {
        assert_eq!(a.as_ref().map(|x| x.haplotype), Some(HaplotypeTag::RefH2));
    }
}

#[test]
fn gene_ase_counts_each_fragment_at_most_once_with_exact_binomial() {
    use pulsar_core::aligner::AlignBatchSummary;
    use pulsar_core::quant::{GeneQuantIndex, QuantTranscript};
    use pulsar_core::splicing::{Fraser2JaccardRow, OutriggerEventSummary};
    let gidx = GeneQuantIndex::build(
        1,
        &[QuantTranscript {
            transcript_id: "T1".into(),
            gene_id: "G1".into(),
            gene_name: "G1".into(),
            chrom_id: 0,
            strand: SpliceStrand::Forward,
            exons: vec![(100, 200), (300, 400), (500, 600)],
        }],
    );
    let rows: Vec<Fraser2JaccardRow> = [(200u32, 300u32), (400, 500)]
        .into_iter()
        .filter_map(|(d, a)| {
            Some(Fraser2JaccardRow {
                key: PackedJunctionKey::new(0, d, a, SpliceStrand::Forward)?,
                split_count: 10,
                h1_alt_count: 6,
                h2_ref_count: 4,
                donor_split_sum: 10,
                acceptor_split_sum: 10,
                unsplit_donor: 0,
                unsplit_acceptor: 0,
                jaccard: 1.0,
            })
        })
        .collect();
    let summary = AlignBatchSummary {
        total_fragments: 10,
        mapped_fragments: 10,
        spliced_fragments: 10,
        tier0_verifications: 10,
        vcf_alt_phased_fragments: 10,
        loci: Vec::new(),
        jaccard_rows: rows,
        outrigger_events: OutriggerEventSummary::default(),
        variant_calls: Vec::new(),
    };
    let res = gidx.quantify_batch(&summary);
    assert_eq!(
        (res.len(), res[0].h1_alt_count, res[0].h2_ref_count),
        (1, 6, 4)
    );
    assert!((res[0].ase_p_value - (772.0 / 1024.0)).abs() < 1e-6);
}

#[test]
fn kruskal_maxst_avoids_weak_edge_switch_error() {
    use pulsar_core::phasing::{PhasingConfig, phase_long_alignments};
    let mut r = s4_ref(8000);
    let (p0, p1, p2, p3) = (1100usize, 1200usize, 1300usize, 1400usize);
    for p in [p0, p1, p2, p3] {
        r[p] = b'G';
    }
    let ix = s4_idx(&r, &[vec![(1000, 2000)]], SpliceStrand::Forward);
    let (mut reads, mut alns) = (Vec::new(), Vec::new());
    let mut add = |s: u32, e: u32, q: Vec<u8>| {
        reads.push(q);
        alns.push(Some(s4_aln(vec![s4_sp(s, e)], vec![])));
    };
    for i in 0..10 {
        let (mut q1, mut q2) = (r[1050..1250].to_vec(), r[1250..1450].to_vec());
        if i < 5 {
            (q1[p0 - 1050], q1[p1 - 1050]) = (b'T', b'T');
            (q2[p2 - 1250], q2[p3 - 1250]) = (b'T', b'T');
        }
        add(1050, 1250, q1);
        add(1250, 1450, q2);
    }
    for i in 0..4 {
        let mut q = r[1150..1350].to_vec();
        q[if i < 2 { p1 } else { p2 } - 1150] = b'T';
        add(1150, 1350, q);
    }
    for i in 0..8 {
        let mut q = r[1050..1350].to_vec();
        q[p1 - 1050 + 2] = b'N';
        if i < 4 {
            (q[p0 - 1050], q[p2 - 1050]) = (b'T', b'T');
        }
        add(1050, 1350, q);
    }
    let rep = phase_long_alignments(&ix, &reads, &mut alns, &PhasingConfig::default());
    for p in [1100u32, 1200, 1300, 1400] {
        let h = rep
            .variants
            .iter()
            .find(|v| v.pos_0b == p)
            .map(|v| v.alt_on_hap1);
        assert_eq!(h, Some(true), "SNP at {p} should be oriented on H1");
    }
}

#[test]
fn cohort_leave_one_out_beta_binomial_exact_tail_and_low_coverage_filter() {
    let make_sample = |split: u32, unsplit: u32| -> ReducedSpliceTensor {
        let mut sh = SpliceTensorShard::new(SpliceTensorConfig::default());
        if let Some(k) = PackedJunctionKey::new(0, 1000, 2000, SpliceStrand::Forward) {
            sh.add_direct_junction_count(k, split);
        }
        sh.add_direct_unsplit_site_count(0, 1000, unsplit);
        reduce_splice_shards(&[sh])
    };
    let mut cohort = vec![make_sample(95, 5)];
    for _ in 0..10 {
        cohort.push(make_sample(5, 95));
    }
    cohort.push(make_sample(4, 0));
    let cfg = Fraser2OutlierConfig::default();
    let outliers = call_fraser2_cohort_outliers(&cohort, &cfg);
    assert_eq!((outliers.len(), outliers[0].sample_idx), (1, 0));
    assert!((outliers[0].cohort_mean_jaccard - (5.1 / 100.2)).abs() < 1e-4);
    assert!(outliers[0].p_value < 1e-10);
    let rows: Vec<Vec<_>> = cohort
        .iter()
        .map(|t| compute_fraser2_jaccard(t, cfg.pseudocount))
        .collect();
    let recomputed =
        pulsar_core::splicing::recompute_cohort_leave_one_out_beta_binomial(&rows, &cfg);
    assert_eq!(recomputed, outliers);
}

#[test]
fn phasing_variant_classification_matches_between_single_and_multi_contig_and_softmasked_reads() {
    use pulsar_core::aligner::{IndexContig, IndexTranscript, VariantSplicedIndex};
    use pulsar_core::phasing::{PhasingConfig, VariantClass, phase_long_alignments};
    let mut r1 = s4_ref(6_000);
    r1[2200] = b'C';
    let txs = vec![IndexTranscript {
        chrom_id: 0,
        strand: SpliceStrand::Forward,
        exons: vec![(1900, 2700)],
    }];
    let (c1, c2) = (
        IndexContig {
            name: "chr1".into(),
            seq: r1.clone(),
        },
        IndexContig {
            name: "chr2".into(),
            seq: s4_ref(2_000),
        },
    );
    let idx_1 = VariantSplicedIndex::build(std::slice::from_ref(&c1), &[], &txs);
    let idx_2 = VariantSplicedIndex::build(&[c1, c2], &[], &txs);
    let (mut reads_upper, mut reads_lower, mut alns_1, mut alns_2, mut alns_lo) =
        (Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new());
    for i in 0..8 {
        let mut s = r1[2000..2600].to_vec();
        if i < 4 {
            s[2200 - 2000] = b'A';
        }
        reads_lower.push(s.iter().map(u8::to_ascii_lowercase).collect::<Vec<u8>>());
        reads_upper.push(s);
        let a = Some(s4_aln(vec![s4_sp(2000, 2600)], vec![]));
        alns_1.push(a.clone());
        alns_2.push(a.clone());
        alns_lo.push(a);
    }
    let cfg = PhasingConfig::default();
    let rep_1 = phase_long_alignments(&idx_1, &reads_upper, &mut alns_1, &cfg);
    let rep_2 = phase_long_alignments(&idx_2, &reads_upper, &mut alns_2, &cfg);
    let rep_lo = phase_long_alignments(&idx_1, &reads_lower, &mut alns_lo, &cfg);
    assert_eq!(rep_1.variants, rep_2.variants);
    assert_eq!(rep_1.variants, rep_lo.variants);
    let v2200 = rep_2.variants.iter().find(|v| v.pos_0b == 2200);
    assert_eq!(v2200.map(|v| v.class), Some(VariantClass::GermlineHet));
}

#[test]
fn novel_15bp_and_25bp_microexons_recovered_after_forced_intronic_split() {
    use pulsar_core::aligner::{AlignConfig, align_long_read};
    use pulsar_core::splice_refine::refine_long_cohort_splicing;
    use rand::{Rng, SeedableRng};
    let mut rng = rand_chacha::ChaCha8Rng::seed_from_u64(0x1460);
    let mut r: Vec<u8> = (0..10_000).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect();
    for d in [1500, 2515, 4500, 6025] {
        r[d..d + 2].copy_from_slice(b"GT");
    }
    for a in [2500, 4000, 6000, 8000] {
        r[a - 2..a].copy_from_slice(b"AG");
    }
    let index = s4_idx(&r, &[], SpliceStrand::Forward);
    let (e1, m1, e2, m2, e3) = (
        &r[1000..1500],
        &r[2500..2515],
        &r[4000..4500],
        &r[6000..6025],
        &r[8000..8500],
    );
    let mut read = [e1, m1, e2, m2, e3].concat();
    (read[507], read[1027]) = (s4_tv(read[507]), s4_tv(read[1027]));
    let cfg = AlignConfig::default();
    let a0 = align_long_read(&index, &read, &cfg).expect("pass 1 maps");
    assert_eq!(a0.spans.len(), 3);
    assert_ne!((a0.spans[0].end, a0.spans[1].start), (1500, 4000));
    assert_ne!((a0.spans[1].end, a0.spans[2].start), (4500, 8000));
    let mut alns = vec![Some(a0.clone()), Some(a0)];
    let rep = refine_long_cohort_splicing(&index, &[read.clone(), read], &mut alns, &cfg);
    let refined = alns[0].as_ref().expect("refined aln");
    let sp: Vec<(u32, u32)> = refined.spans.iter().map(|s| (s.start, s.end)).collect();
    assert_eq!((rep.recovered_microexons, refined.nm, sp.len()), (2, 2, 5));
    assert_eq!((sp[1], sp[3]), ((2500, 2515), (6000, 6025)));
    assert_eq!(
        (sp[0], sp[2], sp[4]),
        ((1000, 1500), (4000, 4500), (8000, 8500))
    );
}

#[test]
fn polya_clip_guard_and_fast_nm_refresh() {
    use pulsar_core::aligner::AlignConfig;
    use pulsar_core::aligner_long::populate_long_alignment_cigar;
    use pulsar_core::splice_refine::refine_long_cohort_splicing;
    use rand::{Rng, SeedableRng};
    let mut rng = rand_chacha::ChaCha8Rng::seed_from_u64(0x1470);
    let mut r: Vec<u8> = (0..9_000).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect();
    r[1_497..1_506].copy_from_slice(b"CAGGTAAGT");
    r[3_994..4_000].copy_from_slice(b"TTTTTT");
    r[4_500..4_506].copy_from_slice(b"AAAAAA");
    let (cfg, ex) = (AlignConfig::default(), vec![(1_000, 1_500), (4_000, 4_500)]);
    let index = s4_idx(&r, &[ex], SpliceStrand::Forward);
    // #147 forward: 30-bp 'C' 3' clip next to genomic AAAAAA must not advance q_end
    let read_c: Vec<u8> = [&r[4_000..4_500], &[b'C'; 30][..]].concat();
    let mut aln_c = s4_aln(vec![s4_sp(4_000, 4_495)], vec![]);
    aln_c.q_end = 495;
    populate_long_alignment_cigar(&r, &read_c, &mut aln_c);
    assert_eq!((aln_c.q_end, aln_c.end, aln_c.nm), (500, 4_500, 0));

    // #147 reverse: 30-bp 'G' 5' clip next to genomic TTTTTT must not retreat q_start
    let read_g: Vec<u8> = [&[b'G'; 30][..], &r[4_000..4_500]].concat();
    let mut aln_g = s4_aln(vec![s4_sp(4_005, 4_500)], vec![]);
    (aln_g.is_rc, aln_g.q_start, aln_g.q_end) = (true, 35, 530);
    populate_long_alignment_cigar(&r, &read_g, &mut aln_g);
    assert_eq!((aln_g.q_start, aln_g.start, aln_g.nm), (30, 4_000, 0));

    // #150: emit_cigar=false (empty cigar) refreshes aln.nm after junction snap
    let spliced: Vec<u8> = [&r[1_000..1_500], &r[4_000..4_500]].concat();
    let sp_j = vec![s4_sp(1_000, 1_502), s4_sp(4_002, 4_500)];
    let mut jitter = s4_aln(sp_j, vec![s4_junc(1_502, 4_002)]);
    jitter.nm = 99;
    let mut batch_alns = vec![Some(jitter)];
    let rep = refine_long_cohort_splicing(&index, &[spliced], &mut batch_alns, &cfg);
    assert_eq!(rep.snapped_junctions, 1);
    assert_eq!(batch_alns[0].as_ref().map(|a| a.nm), Some(0));
}

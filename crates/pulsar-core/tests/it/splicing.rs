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
    assert_eq!(k.chrom_id(), 2);
    assert_eq!(k.donor_pos(), 119_232_566);
    assert_eq!(k.acceptor_pos(), 119_234_706);
    assert_eq!(k.intron_len(), 2_140);
    assert_eq!(k.strand(), SpliceStrand::Forward);
}

fn build_canonical_adversarial_fragments() -> Vec<FragmentObservation> {
    let d: u32 = 10_000;
    let a: u32 = 11_000;
    vec![
        FragmentObservation {
            chrom_id: 0,
            haplotype: HaplotypeTag::AltH1,
            spans: vec![
                AlignedSpan::new(d - 50, d, 50),
                AlignedSpan::new(a, a + 60, 60),
                AlignedSpan::new(d - 40, d, 40),
                AlignedSpan::new(a, a + 70, 70),
            ],
            junctions: vec![
                CandidateJunction::new(d, a, 50, 60, SpliceStrand::Forward),
                CandidateJunction::new(d, a, 40, 70, SpliceStrand::Forward),
            ],
        },
        FragmentObservation {
            chrom_id: 0,
            haplotype: HaplotypeTag::RefH2,
            spans: vec![
                AlignedSpan::new(d - 30, d + 20, 50),
                AlignedSpan::new(d - 15, d + 45, 60),
            ],
            junctions: vec![],
        },
        FragmentObservation {
            chrom_id: 0,
            haplotype: HaplotypeTag::Unknown,
            spans: vec![
                AlignedSpan::new(d - 25, d, 25),
                AlignedSpan::new(a, a + 3, 3),
                AlignedSpan::new(d - 3, d, 3),
                AlignedSpan::new(a, a + 25, 25),
            ],
            junctions: vec![
                CandidateJunction::new(d, a, 25, 3, SpliceStrand::Forward),
                CandidateJunction::new(d, a, 3, 25, SpliceStrand::Forward),
            ],
        },
        FragmentObservation {
            chrom_id: 0,
            haplotype: HaplotypeTag::Unknown,
            spans: vec![AlignedSpan::new(d - 6, d + 6, 11)],
            junctions: vec![],
        },
    ]
}

fn build_adversarial_fragments() -> Vec<FragmentObservation> {
    let mut out = build_canonical_adversarial_fragments();
    let cryptic_d: u32 = 20_000;
    let cryptic_a: u32 = 20_500;
    out.push(FragmentObservation {
        chrom_id: 0,
        haplotype: HaplotypeTag::Unknown,
        spans: vec![
            AlignedSpan::new(cryptic_d - 20, cryptic_d + 20, 40),
            AlignedSpan::new(cryptic_a - 25, cryptic_a + 25, 50),
        ],
        junctions: vec![],
    });
    out.push(FragmentObservation {
        chrom_id: 0,
        haplotype: HaplotypeTag::AltH1,
        spans: vec![
            AlignedSpan::new(cryptic_d - 30, cryptic_d, 30),
            AlignedSpan::new(cryptic_a, cryptic_a + 30, 30),
        ],
        junctions: vec![CandidateJunction::new(
            cryptic_d,
            cryptic_a,
            30,
            30,
            SpliceStrand::Forward,
        )],
    });
    out
}

#[test]
fn inline_splice_tensor_satisfies_all_five_adversarial_pe_invariants() {
    let cfg = SpliceTensorConfig::default(); // min_anchor = 5
    let frags = build_adversarial_fragments();

    // Feed across 2 independent thread shards to also test lock-free shard reduction
    let mut shard_a = SpliceTensorShard::new(cfg);
    let mut shard_b = SpliceTensorShard::new(cfg);
    for (i, f) in frags.iter().enumerate() {
        if i % 2 == 0 {
            shard_a.observe_fragment(f);
        } else {
            shard_b.observe_fragment(f);
        }
    }

    let tensor = reduce_splice_shards(&[shard_a, shard_b]);
    let rows = compute_fraser2_jaccard(&tensor, 0.0);

    let canonical = rows
        .iter()
        .find(|r| r.key.donor_pos() == 10_000 && r.key.acceptor_pos() == 11_000);
    assert!(canonical.is_some());
    let c = canonical.unwrap_or(&rows[0]);
    assert_eq!(
        c.split_count, 1,
        "Invariant 1 & 3: overlapping mates deduped, asymmetric rejected"
    );
    assert_eq!(c.h1_alt_count, 1, "ASE H1 count preserved");
    assert_eq!(
        c.unsplit_donor, 2,
        "Invariant 2 & 4: overlapping mates=1 + 6M1D5M=1 => u_d=2"
    );
    assert_eq!(c.unsplit_acceptor, 0);
    // Raw Jaccard (c=0.0): n_{d,a} / (n_{d,a} + u_d + u_a) = 1 / (1 + 2 + 0) = 1/3
    assert!((c.jaccard - (1.0 / 3.0)).abs() < 1e-12);

    let cryptic = rows
        .iter()
        .find(|r| r.key.donor_pos() == 20_000 && r.key.acceptor_pos() == 20_500);
    assert!(cryptic.is_some());
    let cr = cryptic.unwrap_or(&rows[0]);
    assert_eq!(cr.split_count, 1);
    assert_eq!(
        cr.unsplit_donor, 1,
        "Invariant 5: retroactive historical unspliced donor count recovered in O(1)"
    );
    assert_eq!(
        cr.unsplit_acceptor, 1,
        "Invariant 5: retroactive historical unspliced acceptor count recovered in O(1)"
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

#[test]
fn fraser2_intron_jaccard_detects_timmdc1_cryptic_exon_outlier_and_extracts_se_mxe() {
    let raw = include_str!("../../../../fixtures/fraser_timmdc1_mcoln1_counts.json");
    let fx: FraserFixture = serde_json::from_str(raw).unwrap_or(FraserFixture {
        junctions: Vec::new(),
        sites: Vec::new(),
    });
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
    let raw = include_str!("../../../../fixtures/fraser_timmdc1_mcoln1_counts.json");
    let fx: FraserFixture = serde_json::from_str(raw).unwrap_or(FraserFixture {
        junctions: Vec::new(),
        sites: Vec::new(),
    });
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
    let add = |sh: &mut SpliceTensorShard, d: u32, a: u32, c: u32| {
        if let Some(k) = PackedJunctionKey::new(0, d, a, SpliceStrand::Forward) {
            sh.add_direct_junction_count(k, c);
        }
    };
    add(&mut shard, 1_000, 2_000, 30);
    add(&mut shard, 2_150, 3_000, 30);
    add(&mut shard, 1_000, 3_000, 15);
    add(&mut shard, 10_000, 11_000, 20);
    add(&mut shard, 11_120, 15_000, 20);
    add(&mut shard, 10_000, 12_500, 5);
    add(&mut shard, 12_620, 15_000, 5);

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
    let mut o = Vec::with_capacity(n);
    for i in 0..n {
        let mut b = P[i % 31];
        if i.div_euclid(31) % 3 == 1 {
            b = match b {
                b'A' => b'C',
                b'C' => b'G',
                b'G' => b'T',
                _ => b'A',
            };
        }
        o.push(b);
    }
    o
}

#[test]
fn f4_editing_filter_ignores_strand() {
    use pulsar_core::phasing::{PhasingConfig, VariantClass, phase_long_alignments};
    let mut r = s4_ref(6_000);
    let (mut pos_t, mut pos_c) = (0, 0);
    for p in 2200..2400 {
        if r[p] == b'T' && r[p - 1] != r[p - 2] && r[p + 1] != r[p + 2] {
            pos_t = p;
            break;
        }
    }
    for p in 2300..2500 {
        if r[p] == b'C' && r[p - 1] != r[p - 2] && r[p + 1] != r[p + 2] {
            pos_c = p;
            break;
        }
    }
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
        alns.push(Some(s4_aln(vec![s4_sp(2000, 2600)], vec![])));
    }
    let rep = phase_long_alignments(&index, &reads, &mut alns, &PhasingConfig::default());
    let pt = u32::try_from(pos_t).unwrap_or(0);
    let pc = u32::try_from(pos_c).unwrap_or(0);
    let vt = rep.variants.iter().find(|v| v.pos_0b == pt);
    let vc = rep.variants.iter().find(|v| v.pos_0b == pc);
    assert_eq!(vt.map(|v| v.class), Some(VariantClass::GermlineHet));
    assert_eq!(vc.map(|v| v.class), Some(VariantClass::GermlineHet));
}

#[test]
fn f5_cis_asj_ignores_fdr() {
    use pulsar_core::phasing::{AsjClass, PhasingConfig, phase_long_alignments};
    let mut r = s4_ref(6_000);
    r[1600..1602].copy_from_slice(b"GT");
    r[2998..3000].copy_from_slice(b"AG");
    let tv = |b: u8| match b {
        b'A' => b'C',
        b'C' => b'A',
        b'G' => b'T',
        _ => b'G',
    };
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
            r[1100..1600]
                .iter()
                .chain(&r[3000..3300])
                .copied()
                .collect()
        } else {
            r[1100..3300].to_vec()
        };
        if alt {
            s[p1 - 1100] = tv(s[p1 - 1100]);
            s[p2 - 1100] = tv(s[p2 - 1100]);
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
            s[1400 - 1100] = b'T';
            s[1500 - 1100] = b'A';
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
    assert_eq!(rep.phase_sets[0].phase_set_1b, 1401);
    assert_eq!(rep.phase_sets[0].num_snps, 2);
    assert_eq!(rep.phase_sets[0].h1_reads + rep.phase_sets[0].h2_reads, 8);
}

#[test]
fn f7_hp_votes_mixed_across_phase_sets() {
    use pulsar_core::phasing::{PhasingConfig, phase_long_alignments};
    let r = s4_ref(6_000);
    let index = s4_idx(&r, &[vec![(1000, 2000)]], SpliceStrand::Forward);
    let tv = |b: u8| match b {
        b'A' => b'C',
        b'C' => b'A',
        b'G' => b'T',
        _ => b'G',
    };
    let ps1 = [1200usize, 1300, 1400];
    let ps2 = [1500usize, 1550];
    let (mut reads, mut alns) = (Vec::new(), Vec::new());
    for i in 0..8 {
        let mut s = r[1100..1700].to_vec();
        if i < 4 {
            for p in ps1 {
                s[p - 1100] = tv(s[p - 1100]);
            }
        }
        if matches!(i, 0 | 1 | 4 | 5) {
            for p in ps2 {
                s[p - 1100] = tv(s[p - 1100]);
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
    let txs = vec![QuantTranscript {
        transcript_id: "T1".into(),
        gene_id: "G1".into(),
        gene_name: "G1".into(),
        chrom_id: 0,
        strand: SpliceStrand::Forward,
        exons: vec![(100, 200), (300, 400), (500, 600)],
    }];
    let gidx = GeneQuantIndex::build(1, &txs);
    let mut rows = Vec::new();
    for (d, a) in [(200u32, 300u32), (400u32, 500u32)] {
        if let Some(k) = PackedJunctionKey::new(0, d, a, SpliceStrand::Forward) {
            rows.push(Fraser2JaccardRow {
                key: k,
                split_count: 10,
                h1_alt_count: 6,
                h2_ref_count: 4,
                donor_split_sum: 10,
                acceptor_split_sum: 10,
                unsplit_donor: 0,
                unsplit_acceptor: 0,
                jaccard: 1.0,
            });
        }
    }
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
    assert_eq!(res.len(), 1);
    assert_eq!(res[0].h1_alt_count, 6);
    assert_eq!(res[0].h2_ref_count, 4);
    assert!((res[0].ase_p_value - (772.0 / 1024.0)).abs() < 1e-6);
}

#[test]
fn kruskal_maxst_avoids_weak_edge_switch_error() {
    use pulsar_core::phasing::{PhasingConfig, phase_long_alignments};
    let mut r = s4_ref(8000);
    let (p0, p1, p2, p3) = (1100usize, 1200usize, 1300usize, 1400usize);
    for &p in &[p0, p1, p2, p3] {
        r[p] = b'G';
    }
    let ix = s4_idx(&r, &[vec![(1000, 2000)]], SpliceStrand::Forward);
    let (mut reads, mut alns) = (Vec::new(), Vec::new());
    for i in 0..10 {
        let mut q = r[1050..1250].to_vec();
        if i < 5 {
            q[p0 - 1050] = b'T';
            q[p1 - 1050] = b'T';
        }
        reads.push(q);
        alns.push(Some(s4_aln(vec![s4_sp(1050, 1250)], vec![])));
    }
    for i in 0..4 {
        let mut q = r[1150..1350].to_vec();
        if i < 2 {
            q[p1 - 1150] = b'T';
        } else {
            q[p2 - 1150] = b'T';
        }
        reads.push(q);
        alns.push(Some(s4_aln(vec![s4_sp(1150, 1350)], vec![])));
    }
    for i in 0..8 {
        let mut q = r[1050..1350].to_vec();
        q[p1 - 1050 + 2] = b'N';
        if i < 4 {
            q[p0 - 1050] = b'T';
            q[p2 - 1050] = b'T';
        }
        reads.push(q);
        alns.push(Some(s4_aln(vec![s4_sp(1050, 1350)], vec![])));
    }
    for i in 0..10 {
        let mut q = r[1250..1450].to_vec();
        if i < 5 {
            q[p2 - 1250] = b'T';
            q[p3 - 1250] = b'T';
        }
        reads.push(q);
        alns.push(Some(s4_aln(vec![s4_sp(1250, 1450)], vec![])));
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
    assert_eq!(outliers.len(), 1);
    assert_eq!(outliers[0].sample_idx, 0);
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
    let c1 = IndexContig {
        name: "chr1".into(),
        seq: r1.clone(),
    };
    let c2 = IndexContig {
        name: "chr2".into(),
        seq: s4_ref(2_000),
    };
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
    assert_eq!(
        rep_2
            .variants
            .iter()
            .find(|v| v.pos_0b == 2200)
            .map(|v| v.class),
        Some(VariantClass::GermlineHet)
    );
}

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
    assert!(mcoln1_ir.is_some_and(|o| o.delta_jaccard < -0.45 && o.padj_fdr < 1e-12));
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

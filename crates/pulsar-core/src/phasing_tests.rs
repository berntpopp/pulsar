//! Tests for long-read native VCF-free variant discovery & phasing (`phasing.rs`).

use super::*;
use crate::aligner::{AlignConfig, IndexContig};
use crate::aligner_long::align_long_read;
use crate::aligner_long_cigar::populate_long_alignment_cigar;
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;

/// LR-5: a base that 5 of 500 reads show is an error for this depth. It stays a candidate, as
/// a neighbour of others, but is not probed in every read; a base in 100 reads is.
#[test]
fn rare_bases_at_deep_loci_are_not_callable() {
    let mut rng = ChaCha8Rng::seed_from_u64(5);
    let seq: Vec<u8> = (0..4_000).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect();
    let (het, error) = (1_500, 1_800);
    let other = |b: u8| if b == b'A' { b'C' } else { b'A' };
    let reads: Vec<Vec<u8>> = (0..500)
        .map(|i| {
            let mut read = seq[1_000..2_200].to_vec();
            for (pos, every) in [(het, 5), (error, 100)] {
                if i % every == 0 {
                    read[pos - 1_000] = other(seq[pos]);
                }
            }
            read
        })
        .collect();
    let name = "chr1".into();
    let index = VariantSplicedIndex::build(&[IndexContig { name, seq }], &[], &[]);
    let alns = reads
        .iter()
        .map(|r| align_long_read(&index, r, &AlignConfig::default()))
        .collect::<Vec<_>>();
    let cfg = PhasingConfig::default();
    let all = [(0..500).collect::<Vec<u32>>()];
    let sites = discover_candidate_sites(&index, reads.as_slice(), &alns, &all, &cfg);
    let sites: Vec<_> = sites.iter().map(|s| (s.pos as usize, s.callable)).collect();
    assert_eq!(sites, [(het, true), (error, false)]);
}

fn build_hp_contig(seed: u64) -> Vec<u8> {
    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    let mut seq: Vec<u8> = (0..3_000).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect();
    // 4-bp HP flank at pos 1200: GAAAA[C]TG
    seq[1195..1203].copy_from_slice(b"GAAAACTG");
    // 5-bp HP flank at pos 1500: GAAAAA[C]TG
    seq[1494..1503].copy_from_slice(b"GAAAAACTG");
    // Shifted-homopolymer MNV locus at pos 1800..1810: GAAAAACAAAAG (5 A's, C, 4 A's)
    seq[1799..1811].copy_from_slice(b"GAAAAACAAAAG");
    seq
}

fn make_cigar_alns(seq: &[u8], reads: &[Vec<u8>]) -> Vec<Option<LongReadAlignment>> {
    reads
        .iter()
        .map(|r| {
            let mut aln = LongReadAlignment {
                chrom_id: 0,
                start: 1_000,
                end: 2_200,
                q_start: 0,
                q_end: u32::try_from(r.len()).unwrap_or(0),
                mapq: 60,
                spans: vec![AlignedSpan::new(1_000, 2_200, 1_200)],
                ..Default::default()
            };
            populate_long_alignment_cigar(seq, r, &mut aln);
            Some(aln)
        })
        .collect()
}

/// ID-07 (`#412`): `HiFi` bypasses homopolymer-flank SNV blocking to recover `0/1` and `1/1` SNVs
/// on both 4-bp and 5-bp HP flanks (without applying `gq >= 30` to `1/1`, where `hom_gq <= 23`).
#[test]
fn id07_hifi_recovers_hom_and_het_snvs_on_4bp_and_5bp_hp_flanks() {
    let seq = build_hp_contig(412);
    let idx = VariantSplicedIndex::build(
        &[IndexContig {
            name: "chr1".into(),
            seq: seq.clone(),
        }],
        &[],
        &[],
    );
    // 20 reads: pos 1200 (4-bp HP flank) is 1/1 C>G; pos 1500 (5-bp HP flank) is 0/1 C>G (10/20).
    let reads: Vec<Vec<u8>> = (0..20)
        .map(|i| {
            let mut r = seq[1_000..2_200].to_vec();
            r[200] = b'G'; // 1/1 at 1200 (4-bp HP flank)
            if i % 2 == 0 {
                r[500] = b'G'; // 0/1 at 1500 (5-bp HP flank)
            }
            r
        })
        .collect();
    let mut alns = make_cigar_alns(&seq, &reads);
    let hifi = PhasingConfig {
        allow_homopolymer_indels: true,
        ..PhasingConfig::default()
    };
    let rep = phase_long_alignments(&idx, &reads, &mut alns, &hifi);
    let v1200 = rep.variants.iter().find(|v| v.pos_0b == 1200);
    let v1500 = rep.variants.iter().find(|v| v.pos_0b == 1500);
    assert_eq!(
        v1200.map(|v| (v.class, v.alt_base)),
        Some((VariantClass::GermlineHomAlt, b'G')),
        "HiFi must recover 1/1 on 4-bp HP flank even with hom_gq <= 23: {:?}",
        rep.variants
    );
    assert!(v1200.is_some_and(|v| v.gq <= 23));
    assert_eq!(
        v1500.map(|v| (v.class, v.alt_base)),
        Some((VariantClass::GermlineHet, b'G')),
        "HiFi must recover 0/1 on 5-bp HP flank"
    );
}

/// ID-07 (`#412`): ONT hard-blocks `>= 4 bp` HP flanks (including `AAAAACAAAA -> AAAACAAAAA`
/// shifted-HP MNVs with `r^2 = 1.00`), preserving real-data ONT SNP precision.
#[test]
fn id07_ont_blocks_4bp_and_5bp_hp_flanks_and_zero_fp_shifted_mnv() {
    let seq = build_hp_contig(413);
    let idx = VariantSplicedIndex::build(
        &[IndexContig {
            name: "chr1".into(),
            seq: seq.clone(),
        }],
        &[],
        &[],
    );
    // 40 reads:
    // - pos 1200 (4-bp HP flank): balanced 0/1 C>G (20/40) -> HARD-BLOCKED on ONT.
    // - pos 1500 (5-bp HP flank): balanced 0/1 C>G (20/40) -> HARD-BLOCKED on ONT.
    // - pos 1804..1806 (`AAAAACAAAA -> AAAACAAAAA` in 20/40 reads, r^2 = 1.00) -> 0 FP on ONT!
    let reads: Vec<Vec<u8>> = (0..40)
        .map(|i| {
            let mut r = seq[1_000..2_200].to_vec();
            if i % 2 == 0 {
                r[200] = b'G';
                r[500] = b'G';
                r[800..810].copy_from_slice(b"AAAACAAAAA");
            }
            r
        })
        .collect();
    let mut alns = make_cigar_alns(&seq, &reads);
    let ont = PhasingConfig::default();
    let rep = phase_long_alignments(&idx, &reads, &mut alns, &ont);
    let pos_set: Vec<u32> = rep.variants.iter().map(|v| v.pos_0b).collect();
    assert!(
        !pos_set.contains(&1200),
        "ONT 4-bp HP flank must be hard-blocked: {pos_set:?}"
    );
    assert!(
        !pos_set.contains(&1500),
        "ONT >=5-bp HP flank must be hard-blocked: {pos_set:?}"
    );
    assert!(
        !pos_set.iter().any(|&p| (1800..1810).contains(&p)),
        "ONT shifted-homopolymer MNV AAAAACAAAA->AAAACAAAAA must emit 0 FPs: {pos_set:?}"
    );

    // ONT 4-bp HP flank 1/1 (20/20 reads) is also hard-blocked.
    let hom_reads: Vec<Vec<u8>> = (0..20)
        .map(|_| {
            let mut r = seq[1_000..2_200].to_vec();
            r[200] = b'G';
            r
        })
        .collect();
    let mut hom_alns = make_cigar_alns(&seq, &hom_reads);
    let hom_rep = phase_long_alignments(&idx, &hom_reads, &mut hom_alns, &ont);
    assert!(
        !hom_rep.variants.iter().any(|v| v.pos_0b == 1200),
        "ONT 4-bp HP flank 1/1 must be hard-blocked: {:?}",
        hom_rep.variants
    );
}

#[test]
fn phasing_params_resolves_platform_preset_and_call_preset() {
    use crate::config::{CallPreset, PhasingParams, PulsarConfig, PulsarPreset};
    use crate::phasing::phasing_error::effective_platform;
    let mut cfg = PulsarConfig::from_preset(PulsarPreset::Hifi);
    let hifi = cfg.phasing.to_phasing_config_for_preset(&cfg.preset);
    assert_eq!(hifi.platform, Some(LongReadPlatform::Hifi));
    assert!(hifi.allow_homopolymer_indels);

    let drna = PhasingParams::default().to_phasing_config_for_preset("ont-drna");
    assert_eq!(drna.platform, Some(LongReadPlatform::OntDrna));
    assert!(!drna.allow_homopolymer_indels);

    CallPreset::Sensitive.apply_to_config(&mut cfg);
    let sens = cfg.phasing.to_phasing_config_for_preset(&cfg.preset);
    assert_eq!(
        (sens.min_depth, sens.min_gq, sens.min_indel_alt),
        (4, 12, 2)
    );

    let ov = PhasingParams {
        platform: Some(LongReadPlatform::OntDrna),
        ..PhasingParams::default()
    };
    assert_eq!(
        ov.to_phasing_config_for_preset("hifi").platform,
        Some(LongReadPlatform::OntDrna)
    );

    // Explicit ont-cdna + allow_homopolymer_indels=true MUST stay OntCdna (never flip to Hifi),
    // while legacy `PhasingConfig { allow_homopolymer_indels: true, ..Default }` infers Hifi.
    let cdna_hp = PhasingParams {
        allow_homopolymer_indels: Some(true),
        ..PhasingParams::default()
    }
    .to_phasing_config_for_preset("ont-cdna");
    assert_eq!(effective_platform(&cdna_hp), LongReadPlatform::OntCdna);
    assert!(cdna_hp.allow_homopolymer_indels);
    let legacy_hifi = PhasingConfig {
        allow_homopolymer_indels: true,
        ..PhasingConfig::default()
    };
    assert_eq!(effective_platform(&legacy_hifi), LongReadPlatform::Hifi);
}

#[test]
fn rank1_indel_haplotype_consistency_rejects_both_hp_phases_one_hp_and_rescues_ase() {
    use crate::phasing::phasing_error::evaluate_indel_haplotype;
    use crate::phasing_indel::IndelKey;
    use crate::phasing_indel_geno::{IndelSiteContext, genotype_indel_candidate};

    let ref_seq = b"ACGTACGTACGTTCGATCGATCGTACGATCGATCGTACGT";
    let key = IndelKey {
        chrom_id: 0,
        pos_0b: 12,
        ref_allele: b"TCGA".to_vec(),
        alt_allele: b"T".to_vec(),
    };
    let drna = PhasingConfig {
        platform: Some(LongReadPlatform::OntDrna),
        ..PhasingConfig::default()
    };
    // (i) Systematic bi-haplotype error H1=(10R,5A), H2=(10R,4A) -> REJECTED.
    let v_both = evaluate_indel_haplotype(101, [10, 5, 10, 4], true);
    assert!(v_both.reject_both_hp && v_both.phase_set_1b.is_none());
    let alt9: Vec<_> = (0..9).map(|i| (i, SpliceStrand::Forward)).collect();
    let ctx_both = IndelSiteContext {
        ref_seq,
        total_cov: 29,
        rev_cov: 0,
        rev_alt: 0,
        evidence: None,
        hap_table: Some((101, [10, 5, 10, 4])),
    };
    assert!(genotype_indel_candidate(key.clone(), &alt9, &ctx_both, &[], &drna).is_none());

    // (ii) Clean phased het H1=(1R,9A), H2=(10R,0A) -> 1|0 PASS.
    let ctx_one = IndelSiteContext {
        ref_seq,
        total_cov: 20,
        rev_cov: 0,
        rev_alt: 0,
        evidence: None,
        hap_table: Some((101, [1, 9, 10, 0])),
    };
    let one = genotype_indel_candidate(key.clone(), &alt9, &ctx_one, &[], &drna)
        .expect("clean phased het indel must PASS");
    assert_eq!(
        (one.phase_set_1b, one.alt_on_hap1, one.hom_alt),
        (Some(101), true, false)
    );

    // (iii) Clean hom-alt H1=(0R,8A), H2=(0R,8A) -> NOT rejected as BOTH_HP.
    assert!(!evaluate_indel_haplotype(101, [0, 8, 0, 8], true).reject_both_hp);

    // (iii-b) Noisy-flank ONT cDNA phased het (r^2=0.125 < 0.35 due to flank dropout, but 7.7x
    // haplotype enrichment p << 1e-3, f_min <= 0.12) -> NOT rejected and strictly phased, while
    // high-depth systematic bi-haplotype error [140, 60, 160, 40] IS still rejected.
    let v_noisy_het = evaluate_indel_haplotype(101, [759, 596, 445, 27], true);
    assert!(!v_noisy_het.reject_both_hp && v_noisy_het.phase_set_1b == Some(101));
    assert!(v_noisy_het.alt_on_hap1);
    assert!(evaluate_indel_haplotype(101, [140, 60, 160, 40], true).reject_both_hp);

    // (iv) Phased ASE rescue H1=(2R,6A), H2=(30R,0A) (AF=6/38=0.158 < 0.25) -> rescued 1|0 PASS!
    let alt6: Vec<_> = (0..6).map(|i| (i, SpliceStrand::Forward)).collect();
    let ctx_ase = IndelSiteContext {
        ref_seq,
        total_cov: 38,
        rev_cov: 0,
        rev_alt: 0,
        evidence: None,
        hap_table: Some((101, [2, 6, 30, 0])),
    };
    let rescued = genotype_indel_candidate(key, &alt6, &ctx_ase, &[], &drna)
        .expect("phased ASE-skewed indel must be rescued");
    assert_eq!(
        (rescued.phase_set_1b, rescued.alt_on_hap1),
        (Some(101), true)
    );
}

#[test]
fn rank1_end_to_end_phased_span_index_filters_both_hp_and_phases_one_hp() {
    use crate::phasing_indel::discover_and_phase_rna_indels;
    use crate::splicing::HaplotypeTag;
    let mut rng = ChaCha8Rng::seed_from_u64(911);
    let mut seq: Vec<u8> = (0..600).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect();
    seq[190..215].copy_from_slice(b"GTCATGCAGTCACTGATCGTACGAT");
    seq[390..415].copy_from_slice(b"CGATCTGACGTCAGTACGATGCTAG");
    let ctg = IndexContig {
        name: "chr1".into(),
        seq: seq.clone(),
    };
    let idx = VariantSplicedIndex::build(&[ctg], &[], &[]);
    let reads: Vec<Vec<u8>> = (0..28usize)
        .map(|i| {
            let (is_h1, k, mut r) = (i < 14, i % 14, seq.clone());
            if is_h1 && k < 10 {
                r.drain(400..403);
            }
            if (is_h1 && k < 5) || (!is_h1 && k < 4) {
                r.drain(200..203);
            }
            r
        })
        .collect();
    let tags: Vec<_> = (0..28usize)
        .map(|i| {
            Some((
                51,
                [HaplotypeTag::RefH2, HaplotypeTag::AltH1][usize::from(i < 14)],
            ))
        })
        .collect();
    let alns: Vec<_> = reads
        .iter()
        .map(|r| {
            let q = u32::try_from(r.len()).unwrap_or(0);
            let mut a = LongReadAlignment {
                end: 600,
                q_end: q,
                mapq: 60,
                spans: vec![AlignedSpan::new(0, 600, u16::try_from(q).unwrap_or(0))],
                ..Default::default()
            };
            populate_long_alignment_cigar(&seq, r, &mut a);
            Some(a)
        })
        .collect();
    let cfg = PhasingConfig {
        platform: Some(LongReadPlatform::OntDrna),
        ..PhasingConfig::default()
    };
    let indels = discover_and_phase_rna_indels(&idx, &reads, &alns, &tags, &cfg);
    assert!(
        indels.iter().all(|d| d.pos_0b.abs_diff(200) > 10),
        "{indels:?}"
    );
    let one = indels
        .iter()
        .find(|d| d.pos_0b.abs_diff(400) <= 10)
        .expect("ONE_HP");
    assert_eq!((one.phase_set_1b, one.alt_on_hap1), (Some(51), true));
}

#[test]
fn rank2_context_error_hp3_drna_hifi_hp_scaling_and_hom_gq_floor() {
    use crate::phasing::phasing_error::indel_context_error;
    use crate::phasing_indel::IndelKey;
    use crate::phasing_indel_geno::{IndelSiteContext, genotype_indel_candidate};
    let mk_k = |pos_0b, r: &[u8], a: &[u8]| IndelKey {
        chrom_id: 0,
        pos_0b,
        ref_allele: r.to_vec(),
        alt_allele: a.to_vec(),
    };
    let mk_ctx = |ref_seq, total_cov| IndelSiteContext {
        ref_seq,
        total_cov,
        rev_cov: 0,
        rev_alt: 0,
        evidence: None,
        hap_table: None,
    };
    let drna = PhasingConfig {
        platform: Some(LongReadPlatform::OntDrna),
        ..PhasingConfig::default()
    };
    let hifi = PhasingConfig {
        platform: Some(LongReadPlatform::Hifi),
        allow_homopolymer_indels: true,
        ..PhasingConfig::default()
    };
    let (ref_hp3, k_hp3) = (b"CGATCGATCGAAAGTCATCGATCG", mk_k(9, b"GA", b"G"));
    assert!((indel_context_error(ref_hp3, &k_hp3, &drna) - 0.34).abs() < 1e-9);
    let alt6: Vec<_> = (0..6).map(|i| (i, SpliceStrand::Forward)).collect();
    assert!(genotype_indel_candidate(k_hp3, &alt6, &mk_ctx(ref_hp3, 20), &[], &drna).is_none());

    let (ref_hp6, k1, k2) = (
        b"CGATCGATCGAAAAAAGTCATCG",
        mk_k(9, b"GA", b"G"),
        mk_k(9, b"GAA", b"G"),
    );
    assert!((indel_context_error(ref_hp6, &k1, &hifi) - 0.13).abs() < 1e-9);
    assert!((indel_context_error(ref_hp6, &k2, &hifi) - 0.01).abs() < 1e-9);
    let alt3: Vec<_> = (0..3).map(|i| (i, SpliceStrand::Forward)).collect();
    assert!(genotype_indel_candidate(k1, &alt3, &mk_ctx(ref_hp6, 12), &[], &hifi).is_none());

    let (ref_drach, k_dr) = (b"CGATCGATCGGACTCGATCGAT", mk_k(10, b"GA", b"G"));
    assert!(indel_context_error(ref_drach, &k_dr, &drna) > 0.17);
    assert!((indel_context_error(ref_drach, &k_dr, &hifi) - 0.01).abs() < 1e-9);
}

#[test]
fn rank2_hom_alt_indel_enforces_depth_af_and_qual_floor() {
    use crate::phasing::phasing_error::compute_indel_hom_qual;
    use crate::phasing_indel::IndelKey;
    use crate::phasing_indel_geno::{HomEvidence, IndelSiteContext, genotype_indel_candidate};

    let ref_seq = b"CGATCGATCGTACGATCGTACGATCG";
    let key = IndelKey {
        chrom_id: 0,
        pos_0b: 9,
        ref_allele: b"GTAC".to_vec(),
        alt_allele: b"G".to_vec(),
    };
    let mk_ctx = |cov, alt| IndelSiteContext {
        ref_seq,
        total_cov: cov,
        rev_cov: 0,
        rev_alt: 0,
        evidence: Some(HomEvidence::from_counts(cov, alt, 0, 0)),
        hap_table: None,
    };
    let mk_alt = |n: usize| -> Vec<_> { (0..n).map(|i| (i, SpliceStrand::Forward)).collect() };
    let drna = PhasingConfig {
        platform: Some(LongReadPlatform::OntDrna),
        ..PhasingConfig::default()
    };
    // Low-AF hom_alt (8/12 = 0.67 < 0.85) rejected; clean 10/10 passes with gq>=5.
    assert!(
        genotype_indel_candidate(key.clone(), &mk_alt(8), &mk_ctx(12, 8), &[], &drna).is_none()
    );
    let ok = genotype_indel_candidate(key.clone(), &mk_alt(10), &mk_ctx(10, 10), &[], &drna)
        .expect("clean 10/10 hom_alt must PASS");
    assert!(ok.hom_alt && ok.gq >= 5 && compute_indel_hom_qual(0, 10, 0.10) >= 20);
    // Clean 5/5 HiFi 1/1 indel passes both via Some(Hifi) and legacy allow_homopolymer_indels=true.
    let (alt5, ctx5) = (mk_alt(5), mk_ctx(5, 5));
    for platform in [Some(LongReadPlatform::Hifi), None] {
        let hifi_cfg = PhasingConfig {
            platform,
            allow_homopolymer_indels: true,
            min_hom_depth: 5,
            ..PhasingConfig::default()
        };
        let h5 = genotype_indel_candidate(key.clone(), &alt5, &ctx5, &[], &hifi_cfg)
            .expect("clean 5/5 HiFi 1/1 indel must PASS");
        assert!(h5.hom_alt && h5.depth == 5 && h5.alt_count == 5);
        // An explicit 8 is not read as the HiFi default of 5.
        let eight = PhasingConfig {
            min_hom_depth: 8,
            ..hifi_cfg
        };
        assert!(genotype_indel_candidate(key.clone(), &alt5, &ctx5, &[], &eight).is_none());
    }
}

#[test]
fn rank2_allele_purity_ont_drna_gate_and_dual_strand_strictly_ont_cdna() {
    use crate::phasing::phasing_error::{fails_indel_allele_purity, fails_indel_strand_bias};
    use crate::phasing_indel::IndelKey;
    use crate::phasing_indel_geno::{IndelSiteContext, genotype_indel_candidate};
    let (drna_p, cdna_p, hifi_p) = (
        LongReadPlatform::OntDrna,
        LongReadPlatform::OntCdna,
        LongReadPlatform::Hifi,
    );
    assert!(fails_indel_allele_purity(drna_p, (20, 8, 8), false));
    assert!(!fails_indel_allele_purity(drna_p, (20, 10, 10), false));
    assert!(!fails_indel_allele_purity(hifi_p, (20, 8, 8), false));
    assert!(fails_indel_strand_bias(cdna_p, (15, 0, 6, 9)));
    assert!(!fails_indel_strand_bias(cdna_p, (0, 0, 8, 8)));
    assert!(!fails_indel_strand_bias(cdna_p, (2, 0, 0, 100)));
    assert!(!fails_indel_strand_bias(drna_p, (15, 0, 6, 9)));
    assert!(!fails_indel_strand_bias(drna_p, (8, 8, 0, 0)));
    assert!(!fails_indel_strand_bias(hifi_p, (15, 0, 6, 9)));

    let ref_seq = b"CGATCGATCGTACGATCGTACGATCG";
    let key = IndelKey {
        chrom_id: 0,
        pos_0b: 9,
        ref_allele: b"GTAC".to_vec(),
        alt_allele: b"G".to_vec(),
    };
    let alt9: Vec<_> = (0..9).map(|i| (i, SpliceStrand::Forward)).collect();
    let cdna = PhasingConfig {
        platform: Some(cdna_p),
        ..PhasingConfig::default()
    };
    let drna = PhasingConfig {
        platform: Some(drna_p),
        ..PhasingConfig::default()
    };
    let mk_ctx = |total_cov, rev_cov, rev_alt| IndelSiteContext {
        ref_seq,
        total_cov,
        rev_cov,
        rev_alt,
        evidence: None,
        hap_table: None,
    };
    let alt8: Vec<_> = (0..8).map(|i| (i, SpliceStrand::Forward)).collect();
    assert!(genotype_indel_candidate(key.clone(), &alt9, &mk_ctx(30, 15, 9), &[], &cdna).is_none());
    assert!(genotype_indel_candidate(key.clone(), &alt8, &mk_ctx(16, 16, 8), &[], &cdna).is_some());
    assert!(genotype_indel_candidate(key, &alt8, &mk_ctx(16, 0, 0), &[], &drna).is_some());
}

#[test]
fn phasing_is_deterministic_across_1t_and_4t_thread_pools() {
    let seq = build_hp_contig(777);
    let idx = VariantSplicedIndex::build(
        &[IndexContig {
            name: "chr1".into(),
            seq: seq.clone(),
        }],
        &[],
        &[],
    );
    let reads: Vec<Vec<u8>> = (0..24)
        .map(|i| {
            let mut r = seq[1_000..2_200].to_vec();
            if i % 2 == 0 {
                r[100] = if r[100] == b'A' { b'C' } else { b'A' };
                r[400] = if r[400] == b'G' { b'T' } else { b'G' };
                r.drain(600..603);
            }
            r
        })
        .collect();
    let cfg = PhasingConfig {
        platform: Some(LongReadPlatform::OntDrna),
        ..PhasingConfig::default()
    };
    let run = |threads: usize| {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .expect("pool");
        pool.install(|| {
            let mut alns = make_cigar_alns(&seq, &reads);
            phase_long_alignments(&idx, &reads, &mut alns, &cfg)
        })
    };
    let (r1, r4) = (run(1), run(4));
    assert_eq!(r1.variants, r4.variants);
    assert_eq!(r1.indels, r4.indels);
    assert_eq!(r1.phase_sets, r4.phase_sets);
    assert_eq!(r1.phased_reads, r4.phased_reads);
}

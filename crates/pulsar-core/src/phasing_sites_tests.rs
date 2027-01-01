//! Tests for long-read candidate genotyping & observation packing (`phasing_sites.rs`).

use super::*;
use crate::splicing::SpliceStrand;
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;

#[test]
fn het_read_obs_matches_a_per_site_walk() {
    let mut rng = ChaCha8Rng::seed_from_u64(37);
    let n_sites = 40;
    let per_read: Vec<Vec<u64>> = (0..300)
        .map(|_| {
            let n = rng.gen_range(0..12);
            (0..n)
                .map(|_| rng.gen_range(0..n_sites) << 1 | rng.gen_range(0..2))
                .collect()
        })
        .collect();
    let het_idx: Vec<usize> = (0..n_sites)
        .map(|s| {
            if rng.gen_bool(0.4) {
                usize::try_from(s).unwrap_or(usize::MAX)
            } else {
                usize::MAX
            }
        })
        .collect();
    // The v0.21 order: transpose to sites, then push each het site's reads in read order.
    let mut want: ReadVarObs = vec![Vec::new(); per_read.len()];
    for (s, &v) in het_idx.iter().enumerate().filter(|e| *e.1 != usize::MAX) {
        for (r, obs) in per_read.iter().enumerate() {
            for &o in obs.iter().filter(|&&o| (o >> 1) as usize == s) {
                want[r].push((v, o & 1 == 1));
            }
        }
    }
    let mut flat = FlatReadObs {
        data: Vec::new(),
        offsets: vec![0],
    };
    for r in &per_read {
        flat.data.extend_from_slice(&pack(r));
        flat.offsets.push(flat.data.len() as u64);
    }
    assert_eq!(het_read_obs(&flat, &het_idx), want);
}

fn pack(obs: &[u64]) -> Vec<u8> {
    let (mut buf, mut prev) = (Vec::new(), 0);
    for &o in obs {
        push_obs(&mut buf, &mut prev, o);
    }
    buf
}

#[test]
fn packed_observations_round_trip_in_push_order() {
    let mut rng = ChaCha8Rng::seed_from_u64(369);
    let big = 1u64 << 40;
    for _ in 0..200 {
        let n = rng.gen_range(0..50);
        // ascending runs, repeats, backward jumps and huge indices
        let obs: Vec<u64> = (0..n)
            .map(|_| {
                let hi = [64, big][usize::from(rng.gen_bool(0.1))];
                rng.gen_range(0..hi) << 1 | rng.gen_range(0..2)
            })
            .collect();
        assert_eq!(decode_obs(&pack(&obs)).collect::<Vec<_>>(), obs);
    }
    let run: Vec<u64> = (1_000..1_500).map(|s| s << 1 | (s & 1)).collect();
    // site +1 steps after the first: one byte per observation
    assert_eq!(pack(&run).len(), 2 + 499);
    let mut flat = FlatReadObs {
        data: Vec::new(),
        offsets: vec![0],
    };
    for r in [&[4u64, 5, 5][..], &[5u64][..]] {
        flat.data.extend_from_slice(&pack(r));
        flat.offsets.push(flat.data.len() as u64);
    }
    let cands = [(10, b'A'), (20, b'C'), (30, b'G')]
        .map(|(pos, alt)| CandSite::new((0, pos, alt, SpliceStrand::Forward), true));
    assert_eq!(
        site_counts_by_chrom(&flat, &cands, &[vec![0, 1]]),
        vec![[0, 0], [0, 0], [4, 3]]
    );
    // a corrupt over-long varint (11 continuation bytes) ends the stream, no shift overflow
    let mut bad = pack(&[6]);
    bad.extend([0x80; 11]);
    assert_eq!(decode_obs(&bad).collect::<Vec<_>>(), vec![6]);
}

/// Reference oracle matching the original linear-scan `probe_9mer_allele`.
fn probe_9mer_oracle(
    ref_seq: &[u8],
    seq: &[u8],
    (g_pos, q_center): (usize, usize),
    (alt_b, max_mm): (u8, usize),
) -> Option<(bool, isize)> {
    if g_pos < 4 || g_pos + 5 > ref_seq.len() || seq.len() < 9 {
        return None;
    }
    let (l_flank, r_flank) = (&ref_seq[g_pos - 4..g_pos], &ref_seq[g_pos + 1..g_pos + 5]);
    let (ref_b, lo, hi) = (
        ref_seq[g_pos].to_ascii_uppercase(),
        q_center.saturating_sub(48).max(4),
        (q_center + 48).min(seq.len() - 5),
    );
    let mut best: Option<((usize, usize), (bool, isize))> = None;
    for q in lo..=hi {
        let b = seq[q].to_ascii_uppercase();
        if b != alt_b && b != ref_b {
            continue;
        }
        let mm: usize = (0..4)
            .map(|i| {
                let (l, r) = (seq[q - 4 + i], seq[q + 1 + i]);
                let n = l.eq_ignore_ascii_case(&b'N') || r.eq_ignore_ascii_case(&b'N');
                usize::from(!l.eq_ignore_ascii_case(&l_flank[i]))
                    + usize::from(!r.eq_ignore_ascii_case(&r_flank[i]))
                    + 2 * usize::from(n)
            })
            .sum();
        let dq = [0, q.cast_signed() - q_center.cast_signed()][usize::from(mm == 0)];
        if mm <= max_mm && best.is_none_or(|(k, _)| (mm, q.abs_diff(q_center)) < k) {
            best = Some(((mm, q.abs_diff(q_center)), (b == alt_b, dq)));
        }
    }
    best.map(|(_, hit)| hit)
}

#[test]
fn probe_9mer_spiral_matches_linear_oracle() {
    let mut rng = ChaCha8Rng::seed_from_u64(9_001);
    let alphabet = b"ACGTacgtNnR!0";
    for case in 0..25_000 {
        let rlen: usize = rng.gen_range(9..140);
        let qlen: usize = rng.gen_range(7..160);
        let ref_seq: Vec<u8> = (0..rlen)
            .map(|_| alphabet[rng.gen_range(0..if case % 5 == 0 { alphabet.len() } else { 8 })])
            .collect();
        let mut seq: Vec<u8> = (0..qlen)
            .map(|_| alphabet[rng.gen_range(0..if case % 5 == 0 { alphabet.len() } else { 8 })])
            .collect();
        let g_pos = rng.gen_range(0..rlen);
        let q_center = rng.gen_range(0..qlen + 64);
        let alt_b = b"ACGT"[rng.gen_range(0..4)];
        let max_mm = rng.gen_range(0..=2);
        // Plant exact or 1-mm windows at symmetric distances to stress tie-breaking.
        let mid = q_center.clamp(4, qlen.saturating_sub(5).max(4));
        if case % 3 == 0
            && g_pos >= 4
            && g_pos + 5 <= rlen
            && qlen >= 19
            && mid >= 6
            && mid + 7 <= qlen
        {
            let d: usize = rng.gen_range(0..=2);
            for p in [mid.saturating_sub(d), (mid + d).min(qlen - 5)] {
                seq[p - 4..p + 5].copy_from_slice(&ref_seq[g_pos - 4..g_pos + 5]);
                if rng.gen_bool(0.5) {
                    seq[p] = alt_b;
                }
                if rng.gen_bool(0.3) {
                    seq[p - 4..p + 5].make_ascii_lowercase();
                }
            }
        }
        let got = crate::phasing_probe::probe_9mer_allele(
            &ref_seq,
            &seq,
            (g_pos, q_center),
            (alt_b, max_mm, 48),
        );
        let want = probe_9mer_oracle(&ref_seq, &seq, (g_pos, q_center), (alt_b, max_mm));
        assert_eq!(got, want, "case {case} g={g_pos} qc={q_center} mm={max_mm}");
    }
}

#[test]
fn het_call_keeps_high_gq_ase_skewed_minor_hap_and_drops_shallow_noise() {
    use crate::aligner::IndexContig;
    let idx = VariantSplicedIndex::build(
        &[IndexContig {
            name: "chr1".into(),
            seq: vec![b'G'; 100],
        }],
        &[],
        &[],
    );
    let cfg = PhasingConfig::default();
    let site = CandSite::new((0, 50, b'A', SpliceStrand::Forward), true);
    let deep = het_call(&idx, site, [100, 27], &cfg).expect("high-GQ ASE het");
    assert!(deep.gq >= 30 && deep.class == VariantClass::GermlineHet);
    assert!(het_call(&idx, site, [15, 4], &cfg).is_none());
}

#[test]
fn rank2_flank_mismatches_two_on_ont_vs_one_on_hifi() {
    use crate::aligner::IndexedChrom;
    use crate::aligner_long_cigar::{CIGAR_OP_D, CIGAR_OP_M, encode_cigar_op};
    use crate::config::LongReadPlatform;
    use crate::phasing_indel::ReadScan;
    use crate::phasing_indel_cigar::scan_read_cigar_indels;
    use crate::splicing::AlignedSpan;

    let ref_seq = b"GCTAGTCATGCTAGTCATGCTAGTCATGCTAGTCATGCTAGTCATGCTAGTCATGCTAGTCATGCTAGTCATGCTAGTCATGCTAGTCAT".to_vec();
    let chr = IndexedChrom {
        ref_seq: ref_seq.clone(),
        ..IndexedChrom::default()
    };
    let mut seq = [&ref_seq[..40], &ref_seq[43..]].concat();
    seq[32] = if seq[32] == b'A' { b'C' } else { b'A' };
    seq[35] = if seq[35] == b'A' { b'C' } else { b'A' };
    let (n, qn) = (
        u32::try_from(ref_seq.len()).unwrap_or(0),
        u32::try_from(seq.len()).unwrap_or(0),
    );
    let aln = LongReadAlignment {
        end: n,
        q_end: qn,
        mapq: 60,
        spans: vec![AlignedSpan::new(0, n, u16::try_from(qn).unwrap_or(0))],
        cigar: vec![
            encode_cigar_op(40, CIGAR_OP_M),
            encode_cigar_op(3, CIGAR_OP_D),
            encode_cigar_op(n - 43, CIGAR_OP_M),
        ],
        ..Default::default()
    };
    let ont = PhasingConfig {
        platform: Some(LongReadPlatform::OntDrna),
        ..PhasingConfig::default()
    };
    let hifi = PhasingConfig {
        platform: Some(LongReadPlatform::Hifi),
        allow_homopolymer_indels: true,
        ..PhasingConfig::default()
    };
    let (mut s_ont, mut s_hifi) = (ReadScan::default(), ReadScan::default());
    scan_read_cigar_indels(&chr, &seq, &aln, (SpliceStrand::Forward, &ont), &mut s_ont);
    scan_read_cigar_indels(
        &chr,
        &seq,
        &aln,
        (SpliceStrand::Forward, &hifi),
        &mut s_hifi,
    );
    assert_eq!((s_ont.hits.len(), s_hifi.hits.len()), (1, 0));
}

#[test]
fn rank2_post_norm_sj_margin_ont_drna_1bp_del_vs_ont_cdna() {
    use crate::aligner::IndexedChrom;
    use crate::aligner_long_cigar::{CIGAR_OP_D, CIGAR_OP_M, CIGAR_OP_N, encode_cigar_op};
    use crate::config::LongReadPlatform;
    use crate::phasing_indel::ReadScan;
    use crate::phasing_indel_cigar::scan_read_cigar_indels;
    use crate::splicing::{AlignedSpan, CandidateJunction};

    let mut ref_seq = b"GCTAGTCATGCTAGTCATGCTAGTCATGCTAGTCATGCTAGTCATGCTAGTCATGCTAGTCATGCTAGTCATGCTAGTCATGCTAGTCAT".to_vec();
    ref_seq.resize(200, b'G');
    let chr = IndexedChrom {
        ref_seq: ref_seq.clone(),
        ..IndexedChrom::default()
    };
    let seq = [&ref_seq[..40], &ref_seq[41..60], &ref_seq[120..180]].concat();
    let aln = LongReadAlignment {
        end: 180,
        q_end: u32::try_from(seq.len()).unwrap_or(0),
        mapq: 60,
        spans: vec![AlignedSpan::new(0, 60, 59), AlignedSpan::new(120, 180, 60)],
        junctions: vec![CandidateJunction::new(
            47,
            120,
            47,
            60,
            SpliceStrand::Forward,
        )],
        cigar: vec![
            encode_cigar_op(40, CIGAR_OP_M),
            encode_cigar_op(1, CIGAR_OP_D),
            encode_cigar_op(19, CIGAR_OP_M),
            encode_cigar_op(60, CIGAR_OP_N),
            encode_cigar_op(60, CIGAR_OP_M),
        ],
        ..Default::default()
    };
    let drna = PhasingConfig {
        platform: Some(LongReadPlatform::OntDrna),
        ..PhasingConfig::default()
    };
    let cdna = PhasingConfig {
        platform: Some(LongReadPlatform::OntCdna),
        ..PhasingConfig::default()
    };
    let (mut s_drna, mut s_cdna) = (ReadScan::default(), ReadScan::default());
    scan_read_cigar_indels(
        &chr,
        &seq,
        &aln,
        (SpliceStrand::Forward, &drna),
        &mut s_drna,
    );
    scan_read_cigar_indels(
        &chr,
        &seq,
        &aln,
        (SpliceStrand::Forward, &cdna),
        &mut s_cdna,
    );
    assert_eq!((s_drna.hits.len(), s_cdna.hits.len()), (0, 1));
}

#[test]
fn rank2_hifi_left_norm_repeat_shifting_into_acceptor_is_rejected() {
    use crate::aligner::IndexedChrom;
    use crate::aligner_long_cigar::{CIGAR_OP_D, CIGAR_OP_M, CIGAR_OP_N, encode_cigar_op};
    use crate::config::LongReadPlatform;
    use crate::phasing_indel::ReadScan;
    use crate::phasing_indel_cigar::scan_read_cigar_indels;
    use crate::splicing::{AlignedSpan, CandidateJunction};

    // Exon 2 starts at acceptor=100: ref[100..122] = "CG" + "ATGCA"*4 (repeat starts at +2,
    // left-normalized anchor shifts to 101 = acceptor + 1 while raw CIGAR del is at 112 = +12).
    let mut ref_seq = vec![b'T'; 200];
    ref_seq[100..122].copy_from_slice(b"CGATGCAATGCAATGCAATGCA");
    let chr = IndexedChrom {
        ref_seq: ref_seq.clone(),
        ..IndexedChrom::default()
    };
    let seq = [&ref_seq[0..40], &ref_seq[100..112], &ref_seq[117..160]].concat();
    let aln = LongReadAlignment {
        end: 160,
        q_end: u32::try_from(seq.len()).unwrap_or(0),
        mapq: 60,
        spans: vec![AlignedSpan::new(0, 40, 40), AlignedSpan::new(100, 160, 55)],
        junctions: vec![CandidateJunction::new(
            40,
            100,
            40,
            55,
            SpliceStrand::Forward,
        )],
        cigar: vec![
            encode_cigar_op(40, CIGAR_OP_M),
            encode_cigar_op(60, CIGAR_OP_N),
            encode_cigar_op(12, CIGAR_OP_M),
            encode_cigar_op(5, CIGAR_OP_D),
            encode_cigar_op(43, CIGAR_OP_M),
        ],
        ..Default::default()
    };
    let hifi = PhasingConfig {
        platform: Some(LongReadPlatform::Hifi),
        allow_homopolymer_indels: true,
        ..PhasingConfig::default()
    };
    let mut scan = ReadScan::default();
    scan_read_cigar_indels(&chr, &seq, &aln, (SpliceStrand::Forward, &hifi), &mut scan);
    assert!(
        scan.hits.is_empty(),
        "left-normalized HiFi deletion shifting to acceptor+1 must be rejected: {:?}",
        scan.hits
    );
}

/// With `hifi`, a het that no linked variant supports needs `min_hom_depth` reads, like a
/// homozygous call, and ALT in half of few reads. A>G may be ADAR editing at these depths.
#[test]
fn hifi_unlinked_het_follows_min_hom_depth_and_keeps_shallow_a_to_g_as_editing() {
    use crate::phasing::phasing_error::singleton_passes_platform;
    let index = VariantSplicedIndex::build(&[], &[], &[]);
    for (min_hom_depth, (r, a), want) in [
        (5, (2, 2), false),
        (5, (3, 2), false),
        (5, (2, 3), true),
        (4, (2, 2), true),
        (4, (4, 2), false),
        (4, (3, 3), true),
        (8, (3, 2), false),
        (8, (3, 3), true),
        (20, (3, 4), true),
    ] {
        let cfg = PhasingConfig {
            platform: Some(LongReadPlatform::Hifi),
            min_hom_depth,
            ..PhasingConfig::default()
        };
        for (ref_base, alt_base, is_edit) in [(b'A', b'C', false), (b'A', b'G', true)] {
            let v = DiscoveredRnaVariant {
                chrom_id: 0,
                pos_0b: 100,
                ref_base,
                alt_base,
                ref_count: r,
                alt_count: a,
                depth: r + a,
                af: f64::from(a) / f64::from(r + a),
                gq: 22,
                strand: SpliceStrand::Forward,
                class: VariantClass::GermlineHet,
                phase_set_1b: None,
                alt_on_hap1: false,
                linkage_r2: 0.0,
            };
            let pass = singleton_passes_platform(&index, &v, &cfg, None);
            let want = want && (!is_edit || r + a >= 6);
            assert_eq!(pass, want, "{min_hom_depth} {r}+{a} edit {is_edit}");
        }
    }
}

#[test]
fn rank3_platform_singletons_and_strand_bias_gates() {
    use crate::aligner::IndexContig;
    use crate::config::LongReadPlatform;
    use crate::phasing::phasing_error::reclassify_unphased_singleton;

    let mut seq = vec![b'C'; 400];
    seq[100] = b'A';
    seq[248..253].copy_from_slice(b"GGACT");
    let idx = VariantSplicedIndex::build(
        &[IndexContig {
            name: "chr1".into(),
            seq,
        }],
        &[],
        &[],
    );
    let mk = |pos_0b, (r, a), (rc, ac), gq| DiscoveredRnaVariant {
        chrom_id: 0,
        pos_0b,
        ref_base: r,
        alt_base: a,
        ref_count: rc,
        alt_count: ac,
        depth: rc + ac,
        af: f64::from(ac) / f64::from(rc + ac),
        gq,
        strand: SpliceStrand::Forward,
        class: VariantClass::GermlineHet,
        phase_set_1b: None,
        alt_on_hap1: false,
        linkage_r2: 0.0,
    };
    let hifi = PhasingConfig {
        platform: Some(LongReadPlatform::Hifi),
        allow_homopolymer_indels: true,
        ..PhasingConfig::default()
    };
    let drna = PhasingConfig {
        platform: Some(LongReadPlatform::OntDrna),
        ..PhasingConfig::default()
    };
    let cdna = PhasingConfig {
        platform: Some(LongReadPlatform::OntCdna),
        ..PhasingConfig::default()
    };

    let mut v_hifi = mk(100, (b'A', b'G'), (5, 5), 49);
    reclassify_unphased_singleton(&idx, &mut v_hifi, true, &hifi, None);
    assert_eq!((v_hifi.class, v_hifi.gq), (VariantClass::GermlineHet, 49));

    let mut v_drna_low = mk(100, (b'A', b'G'), (7, 5), 35);
    reclassify_unphased_singleton(&idx, &mut v_drna_low, true, &drna, None);
    assert_eq!(v_drna_low.class, VariantClass::RnaEditAtoI);
    let mut v_drna_ok = mk(100, (b'A', b'G'), (20, 20), 99);
    reclassify_unphased_singleton(&idx, &mut v_drna_ok, true, &drna, None);
    assert_eq!(v_drna_ok.class, VariantClass::GermlineHet);
    let mut v_drach = mk(250, (b'A', b'C'), (20, 20), 99);
    reclassify_unphased_singleton(&idx, &mut v_drach, true, &drna, None);
    assert_eq!(v_drach.gq, 0);

    let mut v_sb = mk(100, (b'C', b'A'), (21, 9), 40);
    reclassify_unphased_singleton(&idx, &mut v_sb, true, &cdna, Some([15, 0, 6, 9]));
    assert_eq!(v_sb.gq, 0);
}

#[test]
fn drna_singleton_discipline_keeps_phased_hets_and_cdna_single_strand() {
    use crate::aligner::IndexContig;
    use crate::config::LongReadPlatform;
    use crate::phasing::phasing_error::reclassify_unphased_singleton;

    let mut seq = vec![b'C'; 400];
    seq[100] = b'A';
    let idx = VariantSplicedIndex::build(
        &[IndexContig {
            name: "chr1".into(),
            seq,
        }],
        &[],
        &[],
    );
    let mk = |r, a, (rc, ac), gq, ps| DiscoveredRnaVariant {
        chrom_id: 0,
        pos_0b: 100,
        ref_base: r,
        alt_base: a,
        ref_count: rc,
        alt_count: ac,
        depth: rc + ac,
        af: f64::from(ac) / f64::from(rc + ac),
        gq,
        strand: SpliceStrand::Forward,
        class: VariantClass::GermlineHet,
        phase_set_1b: ps,
        alt_on_hap1: false,
        linkage_r2: 0.0,
    };
    let drna = PhasingConfig {
        platform: Some(LongReadPlatform::OntDrna),
        ..PhasingConfig::default()
    };
    let cdna = PhasingConfig {
        platform: Some(LongReadPlatform::OntCdna),
        ..PhasingConfig::default()
    };
    // Unphased dp=20 transition & dp=12 transversion rejected on OntDrna; dp=28 transversion passes.
    let mut mid_tr = mk(b'A', b'G', (11, 9), 70, None);
    reclassify_unphased_singleton(&idx, &mut mid_tr, true, &drna, None);
    assert_eq!(mid_tr.class, VariantClass::RnaEditAtoI);
    let mut low_tv = mk(b'C', b'G', (7, 5), 35, None);
    reclassify_unphased_singleton(&idx, &mut low_tv, true, &drna, None);
    assert_eq!(low_tv.gq, 0);
    let mut hi_tv = mk(b'C', b'G', (14, 14), 80, None);
    reclassify_unphased_singleton(&idx, &mut hi_tv, true, &drna, None);
    assert_eq!((hi_tv.class, hi_tv.gq), (VariantClass::GermlineHet, 80));
    // Phased OntDrna het passes untouched.
    let mut phased = mk(b'A', b'G', (7, 5), 35, Some(101));
    reclassify_unphased_singleton(&idx, &mut phased, true, &drna, None);
    assert_eq!((phased.class, phased.gq), (VariantClass::GermlineHet, 35));
    // OntCdna single-strand coverage (< 3 reads on fwd) is NOT killed by strand bias.
    let mut ss = mk(b'C', b'A', (8, 8), 40, None);
    reclassify_unphased_singleton(&idx, &mut ss, true, &cdna, Some([2, 0, 6, 8]));
    assert_eq!((ss.class, ss.gq), (VariantClass::GermlineHet, 40));
}

#[test]
fn rank3_adar_cluster_flagged_while_clean_two_snp_transition_ps_preserved() {
    use crate::aligner::IndexContig;
    use crate::config::LongReadPlatform;
    use crate::phasing_mec::solve_phase_sets_and_tag_reads;

    let idx = VariantSplicedIndex::build(
        &[IndexContig {
            name: "chr1".into(),
            seq: vec![b'C'; 400],
        }],
        &[],
        &[],
    );
    let mk = |pos_0b, (r, a), (rc, ac), gq| DiscoveredRnaVariant {
        chrom_id: 0,
        pos_0b,
        ref_base: r,
        alt_base: a,
        ref_count: rc,
        alt_count: ac,
        depth: rc + ac,
        af: f64::from(ac) / f64::from(rc + ac),
        gq,
        strand: SpliceStrand::Forward,
        class: VariantClass::GermlineHet,
        phase_set_1b: None,
        alt_on_hap1: false,
        linkage_r2: 0.0,
    };
    let hifi = PhasingConfig {
        platform: Some(LongReadPlatform::Hifi),
        allow_homopolymer_indels: true,
        ..PhasingConfig::default()
    };
    let mut vars = vec![
        mk(100, (b'A', b'G'), (5, 5), 49),
        mk(120, (b'A', b'G'), (5, 5), 49),
        mk(160, (b'A', b'G'), (5, 5), 49),
        mk(300, (b'A', b'G'), (4, 4), 49),
        mk(350, (b'C', b'T'), (4, 4), 49),
    ];
    let obs: ReadVarObs = (0..8).map(|r| vec![(3, r < 4), (4, r < 4)]).collect();
    let alns = vec![None; 8];
    let (ps, _) = solve_phase_sets_and_tag_reads(&idx, &alns, &mut vars, &obs, &hifi);
    assert_eq!(
        (vars[0].class, vars[1].class, vars[2].class),
        (
            VariantClass::RnaEditAtoI,
            VariantClass::RnaEditAtoI,
            VariantClass::RnaEditAtoI
        )
    );
    assert_eq!(
        (vars[3].class, vars[4].class, ps.len()),
        (VariantClass::GermlineHet, VariantClass::GermlineHet, 1)
    );
}

#[test]
fn rank4_cigar_pileup_fallback_recovers_flank_subs_without_indel_shadow_fp() {
    use crate::aligner::IndexedChrom;
    use crate::aligner_long_cigar::{CIGAR_OP_D, CIGAR_OP_M, encode_cigar_op};
    use crate::phasing_probe::finish_cand_sites;
    use crate::splicing::AlignedSpan;

    let mut rng = ChaCha8Rng::seed_from_u64(94);
    let ref_seq: Vec<u8> = (0..300).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect();
    let chr = IndexedChrom {
        ref_seq: ref_seq.clone(),
        ..IndexedChrom::default()
    };
    let alt_b = if ref_seq[150] == b'A' { b'C' } else { b'A' };
    let mut sites = vec![CandSite::new((0, 150, alt_b, SpliceStrand::Forward), true)];
    finish_cand_sites(&ref_seq, &mut sites);
    let flip = |b: u8| if b == b'G' { b'T' } else { b'G' };
    let (mut obs_on, mut obs_off) = (0usize, 0usize);
    for i in 0..8usize {
        let mut r = ref_seq.clone();
        if i % 2 == 0 {
            r[150] = alt_b;
        }
        if i >= 4 {
            r[148] = flip(r[148]);
        }
        if i == 7 {
            for p in (0..70).step_by(5) {
                r[p] = flip(r[p]);
            }
        }
        let aln = LongReadAlignment {
            end: 300,
            q_end: 300,
            mapq: 60,
            spans: vec![AlignedSpan::new(0, 300, 300)],
            cigar: vec![encode_cigar_op(300, CIGAR_OP_M)],
            ..Default::default()
        };
        probe_read_at_candidates(&chr, &r, &aln, (&sites, 5, true), &mut |_, _| obs_on += 1);
        probe_read_at_candidates(&chr, &r, &aln, (&sites, 5, false), &mut |_, _| obs_off += 1);
    }
    assert_eq!((obs_on, obs_off), (8, 4));
    let mut r_del = [&ref_seq[..148], &ref_seq[149..]].concat();
    r_del[149] = alt_b;
    let aln_del = LongReadAlignment {
        end: 300,
        q_end: 299,
        mapq: 60,
        spans: vec![AlignedSpan::new(0, 300, 299)],
        cigar: vec![
            encode_cigar_op(148, CIGAR_OP_M),
            encode_cigar_op(1, CIGAR_OP_D),
            encode_cigar_op(151, CIGAR_OP_M),
        ],
        ..Default::default()
    };
    let mut shadow_hits = 0usize;
    probe_read_at_candidates(&chr, &r_del, &aln_del, (&sites, 5, true), &mut |_, _| {
        shadow_hits += 1;
    });
    assert_eq!(shadow_hits, 0);
}

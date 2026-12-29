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

/// ID-07 (`#412`): ONT hard-blocks `>= 5 bp` HP flanks (including `AAAAACAAAA -> AAAACAAAAA`
/// shifted-HP MNVs with `r^2 = 1.00`), while on `4 bp` HP flanks rescuing ONLY `het_call` with
/// `gq >= 30 && af >= 0.35` (never weak hets or `1/1`).
#[test]
fn id07_ont_hp4_het_rescue_hp5_hard_block_and_zero_fp_shifted_mnv() {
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
    // - pos 1200 (4-bp HP flank): balanced 0/1 C>G (20/40 -> af=0.50, gq>=30) -> RESCUED on ONT.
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
        pos_set.contains(&1200),
        "ONT 4-bp HP flank strong het (gq>=30, af>=0.35) must be rescued: {pos_set:?}"
    );
    assert!(
        !pos_set.contains(&1500),
        "ONT >=5-bp HP flank must be hard-blocked: {pos_set:?}"
    );
    assert!(
        !pos_set.iter().any(|&p| (1800..1810).contains(&p)),
        "ONT shifted-homopolymer MNV AAAAACAAAA->AAAACAAAAA must emit 0 FPs: {pos_set:?}"
    );

    // ONT 4-bp HP flank 1/1 (20/20 reads) must NOT be called (het_call-only on 4-bp HP flanks).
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
        "ONT 4-bp HP flank must allow het_call only, never 1/1: {:?}",
        hom_rep.variants
    );
}

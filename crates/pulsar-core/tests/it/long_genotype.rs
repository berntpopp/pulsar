//! Genotypes of SNVs and indels discovered in long reads: homozygous, heterozygous, and none.
use crate::aligner_long::idx;
use crate::long_locus::noisy;
use pulsar_core::aligner::{AlignConfig, VariantSplicedIndex};
use pulsar_core::aligner_long::align_long_batch_with_cigar;
use pulsar_core::phasing::{
    NativePhasingReport, PhasingConfig, VariantClass, phase_long_alignments,
};
use pulsar_core::splicing::SpliceStrand;
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;

const LOCUS: std::ops::Range<usize> = 10_000..11_500;

struct Site {
    index: VariantSplicedIndex,
    wild: Vec<u8>,
    mutant: Vec<u8>,
}

/// An unspliced 1.5 kb locus whose mutant allele replaces `del` bases at 10,700 by `alt`.
fn site(seed: u64, del: usize, alt: &[u8]) -> Site {
    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    let mut genome: Vec<u8> = (0..21_000).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect();
    genome[10_690..10_712].copy_from_slice(b"GTCATGCAGTCACTGATCGTAC");
    let mutant = [
        &genome[LOCUS.start..10_700],
        alt,
        &genome[10_700 + del..LOCUS.end],
    ]
    .concat();
    Site {
        index: idx(&genome, &[], SpliceStrand::Forward),
        wild: genome[LOCUS].to_vec(),
        mutant,
    }
}

/// Call variants in `n` reads with `per_mille` errors, `alt_of_10` of 10 from the mutant allele.
fn call(s: &Site, (n, alt_of_10): (usize, usize), per_mille: u32) -> NativePhasingReport {
    let mut rng = ChaCha8Rng::seed_from_u64(n as u64);
    let reads: Vec<Vec<u8>> = (0..n)
        .map(|i| {
            let hap = if i % 10 < alt_of_10 {
                &s.mutant
            } else {
                &s.wild
            };
            noisy(&mut rng, hap, per_mille)
        })
        .collect();
    let cfg = AlignConfig::default();
    let (_, mut alns) = align_long_batch_with_cigar(&s.index, &reads, &cfg, true);
    phase_long_alignments(&s.index, &reads, &mut alns, &PhasingConfig::default())
}

/// LR-3: a homozygous SNV of an unspliced gene (strand unknown) is called at any depth in spite of
/// read errors at the site; a heterozygous one stays heterozygous and reference stays reference.
#[test]
fn hom_snv_is_called_at_any_depth_with_read_errors() {
    let s = site(3, 1, b"A"); // C>A
    for n in [30, 300, 800] {
        for (alt_of_10, want) in [
            (10, Some(VariantClass::GermlineHomAlt)),
            (5, Some(VariantClass::GermlineHet)),
            (0, None),
        ] {
            let got = call(&s, (n, alt_of_10), 15);
            let at_site = got.variants.iter().find(|v| v.pos_0b == 10_700);
            assert_eq!(
                at_site.map(|v| v.class),
                want,
                "depth {n} ALT {alt_of_10}/10"
            );
            assert_eq!(got.variants.len(), usize::from(want.is_some()), "depth {n}");
        }
    }
}

/// LR-4: a deletion and an insertion carried by every read are called as homozygous; before, only
/// heterozygous ones were called.
#[test]
fn hom_indel_is_called_and_het_indel_stays_het() {
    for (del, alt) in [(3, &b""[..]), (0, &b"GAG"[..])] {
        let s = site(4, del, alt);
        for (n, per_mille) in [(12, 3), (100, 15), (300, 60)] {
            for (alt_of_10, want) in [(10, Some(true)), (5, Some(false)), (0, None)] {
                let got = call(&s, (n, alt_of_10), per_mille).indels;
                if per_mille == 60 && alt_of_10 == 5 {
                    // Reads without clean flanks still dilute the heterozygous ALT fraction.
                    assert!(got.iter().all(|v| !v.hom_alt), "{got:?}");
                    continue;
                }
                let calls: Vec<bool> = got.iter().map(|v| v.hom_alt).collect();
                let case = (del, n, per_mille, alt_of_10);
                assert_eq!(calls, Vec::from_iter(want), "{case:?}: {got:?}");
            }
        }
    }
}

/// LR-6: the 9-mer of the ALT allele `A` at 10,700 also occurs 30 bp downstream in the reference.
/// Reads with another error at the site were counted as ALT there, which made a false heterozygote.
#[test]
fn allele_probe_ignores_a_nearby_copy_of_the_alt_context() {
    let mut rng = ChaCha8Rng::seed_from_u64(6);
    let mut genome: Vec<u8> = (0..21_000).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect();
    genome[10_696..10_705].copy_from_slice(b"GGAACATGT");
    genome[10_726..10_735].copy_from_slice(b"GGAAAATGT");
    let index = idx(&genome, &[], SpliceStrand::Forward);
    let reads: Vec<Vec<u8>> = (0..60)
        .map(|i| {
            let mut read = genome[LOCUS].to_vec();
            read[700] = match i {
                0..8 => b'A',
                8..15 => b'G',
                15..22 => b'T',
                _ => b'C',
            };
            read
        })
        .collect();
    for cigar in [true, false] {
        let cfg = AlignConfig::default();
        let (_, mut alns) = align_long_batch_with_cigar(&index, &reads, &cfg, cigar);
        let got = phase_long_alignments(&index, &reads, &mut alns, &PhasingConfig::default());
        assert!(got.variants.is_empty(), "{cigar}: {:?}", got.variants);
    }
}

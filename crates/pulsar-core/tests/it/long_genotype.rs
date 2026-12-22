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

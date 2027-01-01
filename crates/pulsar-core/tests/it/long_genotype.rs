//! Genotypes of SNVs and indels discovered in long reads: homozygous, heterozygous, and none.
use crate::aligner_long::idx;
use crate::long_locus::noisy;
use pulsar_core::aligner::{AlignConfig, VariantSplicedIndex};
use pulsar_core::aligner_long::align_long_batch_with_cigar;
use pulsar_core::config::{LongReadPlatform, PulsarConfig, PulsarPreset};
use pulsar_core::fmath;
use pulsar_core::phasing::{
    DiscoveredRnaVariant, FlatQualBins, NativePhasingReport, PhasingConfig, VariantClass,
    phase_long_alignments, phase_long_alignments_store_with_quals,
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

/// Four of 46 reads share another sequence over a homozygous site: too many to rule out a second
/// haplotype, too few for a heterozygous call. The site is homozygous with a low `GQ`, not absent.
#[test]
fn a_homozygous_site_with_a_few_recurring_other_reads_is_not_dropped() {
    let s = site(3, 1, b"A");
    let mut other = s.wild.clone();
    other.drain(699..702);
    let reads: Vec<Vec<u8>> = (0..46)
        .map(|i| if i < 4 { &other } else { &s.mutant }.clone())
        .collect();
    let (_, mut alns) =
        align_long_batch_with_cigar(&s.index, &reads, &AlignConfig::default(), true);
    let got = phase_long_alignments(&s.index, &reads, &mut alns, &PhasingConfig::default());
    let at_site = got.variants.iter().find(|v| v.pos_0b == 10_700);
    let at_site = at_site.map(|v| (v.class, v.gq < 20));
    assert_eq!(at_site, Some((VariantClass::GermlineHomAlt, true)));
}

/// LONG-4: without any other read, a heterozygote whose other allele is silent explains the reads
/// nearly as well as a homozygote. With all ALT fractions equally likely, the likelihood ratio is
/// the number of reads plus one. Before, 40 error-free reads gave `GQ` 99.
#[test]
fn homozygous_quality_allows_for_a_skewed_heterozygote() {
    let s = site(3, 1, b"A");
    for n in [40u8, 100, 250] {
        let got = call(&s, (usize::from(n), 10), 0).variants;
        let gq: Vec<u8> = got.iter().map(|v| v.gq).collect();
        let bound = 10.0 * fmath::ln(f64::from(n) + 1.0) / std::f64::consts::LN_10;
        assert_eq!(got.len(), 1, "{n}");
        assert!((f64::from(gq[0]) - bound).abs() <= 1.0, "{n}: {gq:?}");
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

/// A change of the haplotype at a reference position: `(position, deleted bases, inserted bases)`.
type Edit = (usize, usize, Vec<u8>);

/// Three exons; the middle one has a `CA` repeat of 5 units 4 bp behind its start.
struct SplicedGene {
    genome: Vec<u8>,
    index: VariantSplicedIndex,
}

const EXONS: [(u32, u32); 3] = [(10_000, 10_300), (11_000, 11_400), (12_000, 12_300)];

fn spliced_gene() -> SplicedGene {
    let mut rng = ChaCha8Rng::seed_from_u64(1);
    let mut genome: Vec<u8> = (0..22_000).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect();
    for w in EXONS.windows(2) {
        let (donor, acceptor) = (w[0].1 as usize, w[1].0 as usize);
        genome[donor..donor + 2].copy_from_slice(b"GT");
        genome[acceptor - 2..acceptor].copy_from_slice(b"AG");
    }
    genome[11_000..11_018].copy_from_slice(b"GGATCACACACACATGCT");
    genome[11_190..11_236].copy_from_slice(b"GTCATGCAGTCACTGATCGTACGATTGCCTAGACTGAACGTCAGTC");
    genome[11_380..11_400].copy_from_slice(b"TGACTGCATCAGTGCTAGCT");
    let index = idx(&genome, &[EXONS.to_vec()], SpliceStrand::Forward);
    SplicedGene { genome, index }
}

impl SplicedGene {
    /// The transcript with `edits`, sorted by position.
    fn haplotype(&self, edits: &[Edit]) -> Vec<u8> {
        let mut out = Vec::new();
        for (start, end) in EXONS {
            let (mut at, end) = (start as usize, end as usize);
            let in_exon = start as usize..end;
            for (pos, del, ins) in edits.iter().filter(|e| in_exon.contains(&e.0)) {
                out.extend_from_slice(&self.genome[at..*pos]);
                out.extend_from_slice(ins);
                at = pos + del;
            }
            out.extend_from_slice(&self.genome[at..end]);
        }
        out
    }

    /// Genotypes found with `n` reads, alternating between two haplotypes.
    fn call(&self, haps: [&[Edit]; 2], (n, hifi): (usize, bool)) -> NativePhasingReport {
        self.call_noisy(haps, (n, hifi), if hifi { 3 } else { 40 })
    }

    fn call_noisy(
        &self,
        haps: [&[Edit]; 2],
        (n, hifi): (usize, bool),
        per_mille: u32,
    ) -> NativePhasingReport {
        let mut rng = ChaCha8Rng::seed_from_u64(n as u64);
        let haps = haps.map(|h| self.haplotype(h));
        let reads: Vec<Vec<u8>> = (0..n)
            .map(|i| noisy(&mut rng, &haps[i % 2], per_mille))
            .collect();
        let (_, mut alns) =
            align_long_batch_with_cigar(&self.index, &reads, &AlignConfig::default(), true);
        let cfg = PhasingConfig {
            min_af: if hifi { 0.20 } else { 0.25 },
            max_af: if hifi { 0.80 } else { 0.78 },
            allow_homopolymer_indels: hifi,
            ..PhasingConfig::default()
        };
        phase_long_alignments(&self.index, &reads, &mut alns, &cfg)
    }
}

fn homozygous(rep: &NativePhasingReport) -> Vec<u32> {
    let snvs = rep.variants.iter();
    let snvs = snvs.filter(|v| v.class == VariantClass::GermlineHomAlt);
    let indels = rep.indels.iter().filter(|v| v.hom_alt);
    let snvs = snvs.map(|v| v.pos_0b);
    snvs.chain(indels.map(|v| v.pos_0b)).collect()
}

/// LONG-1: a heterozygous indel stays `0/1` when the reads of the other haplotype cannot show a
/// clean REF allele: next to a splice site, opposite a longer indel, opposite SNVs in the flank.
/// Before, each of these was `1/1`, because nothing but clean REF reads counted against it.
#[test]
fn het_indel_opposite_an_unclean_haplotype_is_not_homozygous() {
    let g = spliced_gene();
    let del = |pos: usize, n: usize| (pos, n, Vec::new());
    let other_snvs = [(11_196, 1, b"T".to_vec()), (11_199, 1, b"A".to_vec())];
    let insert = |n: usize| (11_200, 0, b"GAGTTCAGGCTAATCGGACTTACCGATGCA"[..n].to_vec());
    for (name, a, b) in [
        (
            "repeat unit at the exon start",
            vec![del(11_004, 2)],
            vec![],
        ),
        (
            "2 against 20 bp",
            vec![del(11_200, 2)],
            vec![del(11_200, 20)],
        ),
        (
            "14 against 16 bp",
            vec![del(11_200, 14)],
            vec![del(11_200, 16)],
        ),
        (
            "insertions of 2 and 30 bp",
            vec![insert(2)],
            vec![insert(30)],
        ),
        (
            "SNVs in the flank",
            vec![del(11_200, 2)],
            other_snvs.to_vec(),
        ),
        (
            "2 against 3 bp near the exon end",
            vec![del(11_386, 2)],
            vec![del(11_386, 3)],
        ),
    ] {
        for hifi in [true, false] {
            for n in [40, 200] {
                let rep = g.call([&a, &b], (n, hifi));
                assert_eq!(homozygous(&rep), [0u32; 0], "{name}, {n}, {hifi}");
                let called = rep.indels.iter().any(|v| v.pos_0b.abs_diff(11_200) < 200);
                assert!(called || !hifi, "{name}, {n}: the indel is missing");
            }
        }
        let rep = g.call([&a, &a], (40, true));
        assert!(!homozygous(&rep).is_empty(), "{name}: homozygous");
    }
}

/// LONG-3: a site with two different ALT bases, or with variants of the other haplotype next to
/// it, is heterozygous although no read shows REF between clean flanks. Two ALT bases give two
/// records.
#[test]
fn snv_opposite_another_variant_is_not_homozygous() {
    let g = spliced_gene();
    // Reference `C` at 11,200.
    let snv = |pos: usize, base: &[u8]| (pos, 1, base.to_vec());
    let alt = vec![snv(11_200, b"A")];
    let near = vec![snv(11_198, b"C"), snv(11_202, b"A")];
    for (name, b, records) in [
        ("second ALT base", vec![snv(11_200, b"G")], 2),
        ("SNVs on both sides", near, 1),
        ("deletion next to it", vec![(11_202, 2, Vec::new())], 1),
    ] {
        for hifi in [true, false] {
            for n in [40, 200] {
                let rep = g.call([&alt, &b], (n, hifi));
                assert_eq!(homozygous(&rep), [0u32; 0], "{name}, {n}, {hifi}");
                // An SNV next to a called indel is masked, the indel then stands for the site.
                let at_site = rep.variants.iter().filter(|v| v.pos_0b == 11_200);
                let got = at_site.count() + rep.indels.len();
                // Where ONT read errors look like REF the site may stay uncalled.
                let uncalled = !hifi && got == 0;
                assert!(got >= records || uncalled, "{name}, {n}, {hifi}: {got}");
            }
        }
    }
    assert_eq!(homozygous(&g.call([&alt, &alt], (200, true))), [11_200]);
}

/// R2L-1, R2L-2: read errors that hide the ALT base are neither REF evidence nor a second
/// haplotype. Before, homozygous sites were lost at ONT error rates and moderate depth, and some
/// became `0/1` with the scattered reads as `REF` depth.
#[test]
fn scattered_read_errors_do_not_hide_homozygous_sites() {
    let g = spliced_gene();
    let sites: Vec<u32> = (0..10)
        .map(|i| 10_040 + 25 * i)
        .chain((0..12).map(|i| 11_050 + 25 * i))
        .chain((0..10).map(|i| 12_030 + 25 * i))
        .collect();
    let edits: Vec<Edit> = sites
        .iter()
        .map(|&p| {
            let alt = match g.genome[p as usize] {
                b'A' => b"C",
                b'C' => b"A",
                b'G' => b"T",
                _ => b"G",
            };
            (p as usize, 1, alt.to_vec())
        })
        .collect();
    for (n, per_mille, want) in [(20, 30, 26), (20, 50, 22), (50, 100, 24), (100, 100, 26)] {
        let rep = g.call_noisy([&edits, &edits], (n, false), per_mille);
        let at_site = |v: &&DiscoveredRnaVariant| sites.contains(&v.pos_0b);
        let found: Vec<_> = rep.variants.iter().filter(at_site).collect();
        let hom = found
            .iter()
            .filter(|v| v.class == VariantClass::GermlineHomAlt);
        let hom = hom.count();
        assert!(
            hom >= want,
            "{n} reads, {per_mille}: {hom} of {}",
            sites.len()
        );
        assert_eq!(found.len(), hom, "{n} reads, {per_mille}: heterozygous");
    }
}

/// R2L-4: the other haplotype has no base at the site, because its reads are clipped before it or
/// pass over it by a deletion that is aligned as an intron. Before, such an SNV was `1/1`.
#[test]
fn snv_opposite_reads_without_a_base_there_is_not_homozygous() {
    let g = spliced_gene();
    let inserted = b"GAGTTCAGGCTAATCGGACTTACCGATGCATTGCAGGTACCATTCGGAGATCAACTGGCA";
    for (name, at, b) in [
        ("80 bp deletion", 11_200, (11_160, 80, Vec::new())),
        ("200 bp deletion", 11_200, (11_100, 200, Vec::new())),
        (
            "60 bp insertion near the read end",
            12_270,
            (12_266, 0, inserted.to_vec()),
        ),
        (
            "30 bp deletion near the read end",
            12_280,
            (12_257, 30, Vec::new()),
        ),
    ] {
        let alt = if g.genome[at] == b'C' { b"G" } else { b"C" };
        let snv = vec![(at, 1, alt.to_vec())];
        for hifi in [true, false] {
            let rep = g.call([&snv, std::slice::from_ref(&b)], (60, hifi));
            assert_eq!(homozygous(&rep), [0u32; 0], "{name}, {hifi}");
            for v in &rep.variants {
                // The reads that show no base are depth, but not REF reads.
                assert!(v.ref_count <= 3, "{name}, {hifi}: {v:?}");
                assert!(v.depth >= v.alt_count + 15, "{name}, {hifi}: {v:?}");
            }
            assert!(
                !hifi || rep.variants.len() == 1,
                "{name}: the SNV is missing"
            );
        }
        assert_eq!(
            homozygous(&g.call([&snv, &snv], (60, true))),
            [u32::try_from(at).unwrap_or(0)],
            "{name}"
        );
    }
}

/// R2L-5: a homozygous SNV stays homozygous when one haplotype also has an indel next to it.
#[test]
fn homozygous_snv_beside_a_het_indel_stays_homozygous() {
    let g = spliced_gene();
    let snv = (11_200, 1, b"G".to_vec());
    let inserted = b"GAGTTCAGGCTAATCGGACTTACCGATGCATTGCAGGTACCATTCGGAGATCAACTGGCA";
    for (name, indel) in [
        ("12 bp deletion", (11_203, 12, Vec::new())),
        ("60 bp insertion", (11_203, 0, inserted.to_vec())),
        ("2 bp deletion", (11_203, 2, Vec::new())),
    ] {
        let both = [snv.clone(), indel];
        for hifi in [true, false] {
            let rep = g.call([std::slice::from_ref(&snv), &both], (60, hifi));
            let at_site = rep.variants.iter().find(|v| v.pos_0b == 11_200);
            // An SNV next to a called indel may be masked, but must not become heterozygous.
            let is_het = at_site.is_some_and(|v| v.class != VariantClass::GermlineHomAlt);
            assert!(!is_het, "{name}, {hifi}: {at_site:?}");
        }
    }
}

/// An SNV that makes a homopolymer: `AAA[C>A]`. ONT reads often lose a base of `AAAA`, which is no
/// second haplotype; before, 20 of 100 such reads made it `0/1` with `GQ` 99 and no `REF` read.
/// Half of the reads without the base are a haplotype with a deletion.
#[test]
fn slips_in_a_homopolymer_made_by_alt_are_not_a_second_haplotype() {
    let mut rng = ChaCha8Rng::seed_from_u64(9);
    let mut genome: Vec<u8> = (0..21_000).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect();
    genome[10_690..10_712].copy_from_slice(b"GTCATGTAAACTCCGTCGTACG");
    let index = idx(&genome, &[], SpliceStrand::Forward);
    let cfg = AlignConfig::default();
    let call = |lost_of_100: usize| {
        let mut rng = ChaCha8Rng::seed_from_u64(10);
        let read = |i: usize| {
            let run = match i % 100 {
                k if k < 3 => 2,
                k if k < lost_of_100 => 3,
                _ => 4,
            };
            let (before, after) = (&genome[LOCUS.start..10_697], &genome[10_701..LOCUS.end]);
            noisy(&mut rng, &[before, &b"AAAA"[..run], after].concat(), 15)
        };
        let reads: Vec<Vec<u8>> = (0..100).map(read).collect();
        let (_, mut alns) = align_long_batch_with_cigar(&index, &reads, &cfg, true);
        let rep = phase_long_alignments(&index, &reads, &mut alns, &PhasingConfig::default());
        rep.variants.into_iter().find(|v| v.pos_0b == 10_700)
    };
    for lost in [10, 20, 25] {
        let got = call(lost);
        let is_hom =
            |v: &DiscoveredRnaVariant| v.class == VariantClass::GermlineHomAlt && v.gq < 20;
        assert!(got.as_ref().is_some_and(is_hom), "{lost}: {got:?}");
    }
    let got = call(50);
    let is_het = |v: &DiscoveredRnaVariant| v.class == VariantClass::GermlineHet && v.ref_count < 5;
    assert!(got.as_ref().is_some_and(is_het), "{got:?}");
}

/// Issue #412: an ONT het SNV opposite a 1-bp deletion in a 6-bp homopolymer is confirmed `0/1`
/// and phased when linked to a neighboring het SNV, whereas a true `1/1` SNV with unphased 30%
/// homopolymer slip errors stays `1/1`.
#[test]
fn ont_het_snv_opposite_homopolymer_deletion_is_phased_het_while_hom_stays_hom() {
    let mut rng = ChaCha8Rng::seed_from_u64(412);
    let mut genome: Vec<u8> = (0..21_000).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect();
    // Ref: ...GT AAA C AA TG... (no 4-bp ref homopolymer; ALT C>A makes 6-bp AAAAAA homopolymer!).
    genome[10_690..10_712].copy_from_slice(b"GTCATGTAAACAATGGTCGTAC");
    // Neighboring confident het SNP at 10_500 (C>G).
    genome[10_500] = b'C';
    let index = idx(&genome, &[], SpliceStrand::Forward);
    let run = |phased_del: bool| {
        let mut r_rng = ChaCha8Rng::seed_from_u64(4120);
        let reads: Vec<Vec<u8>> = (0..40)
            .map(|i| {
                let is_h1 = i % 2 == 0;
                let lost_a = if phased_del { !is_h1 } else { i % 10 < 3 };
                let mut seq = genome[LOCUS.start..10_697].to_vec();
                if is_h1 {
                    seq[10_500 - LOCUS.start] = b'G';
                }
                seq.extend_from_slice(if lost_a { b"AAAAA" } else { b"AAAAAA" });
                seq.extend_from_slice(&genome[10_703..LOCUS.end]);
                noisy(&mut r_rng, &seq, 15)
            })
            .collect();
        let (_, mut alns) =
            align_long_batch_with_cigar(&index, &reads, &AlignConfig::default(), true);
        phase_long_alignments(&index, &reads, &mut alns, &PhasingConfig::default())
    };
    let rep_het = run(true);
    let hp_het = rep_het.variants.iter().find(|v| v.pos_0b == 10_700);
    assert!(
        hp_het.is_some_and(|v| v.class == VariantClass::GermlineHet && v.phase_set_1b.is_some()),
        "phased het SNV opposite 6-bp homopolymer deletion must be called phased 0/1: {hp_het:?}"
    );
    let rep_hom = run(false);
    let hp_hom = rep_hom.variants.iter().find(|v| v.pos_0b == 10_700);
    assert!(
        hp_hom.is_some_and(|v| v.class == VariantClass::GermlineHomAlt),
        "true 1/1 SNV with unphased 30% homopolymer slips must stay 1/1: {hp_hom:?}"
    );
}

/// The reads of a skewed heterozygote opposite a shortened homopolymer. More reads of the other
/// haplotype reach the linked SNV than the site, where ALT is too frequent for a `0/1` call. The
/// linked SNV still proves a second haplotype, so the site must not become `1/1`.
#[test]
fn a_site_that_a_linked_snv_proves_heterozygous_is_not_homozygous() {
    let mut rng = ChaCha8Rng::seed_from_u64(412);
    let mut genome: Vec<u8> = (0..21_000).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect();
    genome[10_690..10_712].copy_from_slice(b"GTCATGTAAACAATGGTCGTAC");
    genome[10_500] = b'C';
    let index = idx(&genome, &[], SpliceStrand::Forward);
    let mut alt = genome[LOCUS].to_vec();
    alt[500] = b'G';
    alt[700] = b'A';
    let mut other = genome[LOCUS].to_vec();
    other.drain(700..701);
    let reads: Vec<Vec<u8>> = (0..44)
        .map(|i| match i {
            0..8 => other.clone(),
            8..12 => other[..640].to_vec(),
            _ => alt.clone(),
        })
        .collect();
    let (_, mut alns) = align_long_batch_with_cigar(&index, &reads, &AlignConfig::default(), true);
    let got = phase_long_alignments(&index, &reads, &mut alns, &PhasingConfig::default());
    let class = |pos: u32| {
        got.variants
            .iter()
            .find(|v| v.pos_0b == pos)
            .map(|v| v.class)
    };
    assert_eq!(class(10_500), Some(VariantClass::GermlineHet));
    assert_ne!(
        class(10_700),
        Some(VariantClass::GermlineHomAlt),
        "{:?}",
        got.variants
    );
}

/// With base qualities (`ont-drna`), three REF reads beside 24 ALT reads fit a skewed heterozygote.
/// Three reads of another sequence must not turn that site into a homozygous one.
#[test]
fn drna_site_with_ref_reads_is_not_rescued_as_homozygous() {
    let s = site(3, 1, b"A");
    let mut other = s.wild.clone();
    other.drain(699..702);
    let reads: Vec<Vec<u8>> = (0..30)
        .map(|i| match i {
            0..3 => other.clone(),
            3..6 => s.wild.clone(),
            _ => s.mutant.clone(),
        })
        .collect();
    let mut offsets = vec![0u64];
    for r in &reads {
        offsets.push(offsets[offsets.len() - 1] + r.len() as u64);
    }
    let mut bins = FlatQualBins::new(&offsets);
    let quals: Vec<Vec<u8>> = reads.iter().map(|r| vec![b'I'; r.len()]).collect();
    bins.set_read_quals(0, &quals);
    let cfg = PhasingConfig {
        platform: Some(LongReadPlatform::OntDrna),
        ..PhasingConfig::default()
    };
    let (_, mut alns) =
        align_long_batch_with_cigar(&s.index, &reads, &AlignConfig::default(), true);
    let got =
        phase_long_alignments_store_with_quals(&s.index, &reads[..], &mut alns, Some(&bins), &cfg);
    let hom = |v: &DiscoveredRnaVariant| v.class == VariantClass::GermlineHomAlt;
    assert!(!got.variants.iter().any(hom), "{:?}", got.variants);
}

/// With `hifi` on a whole genome, a het without a linked variant is called from 5 reads if ALT has
/// 3 of them. A>G needs 6 reads and is marked as editing below.
#[test]
fn hifi_calls_a_shallow_unlinked_het_on_a_whole_genome() {
    use VariantClass::{GermlineHet, RnaEditAtoI};
    let cfg = PulsarConfig::from_preset(PulsarPreset::Hifi)
        .phasing
        .to_phasing_config_for_preset("hifi");
    // C>A at 10,700 and A>G at 10,701.
    for (del, alt, pos, n_ref, n_alt, want) in [
        (1, b"A".as_slice(), 10_700, 2, 3, Some(GermlineHet)),
        (1, b"A", 10_700, 3, 2, None),
        (2, b"CG", 10_701, 2, 3, Some(RnaEditAtoI)),
        (2, b"CG", 10_701, 3, 3, Some(GermlineHet)),
    ] {
        let mut s = site(3, del, alt);
        s.index.total_seeds = 60_000_000;
        assert!(s.index.is_whole_genome());
        let reads = [vec![s.wild; n_ref], vec![s.mutant; n_alt]].concat();
        let (_, mut alns) =
            align_long_batch_with_cigar(&s.index, &reads, &AlignConfig::default(), true);
        let got = phase_long_alignments(&s.index, &reads, &mut alns, &cfg);
        let at_site = got.variants.iter().find(|v| v.pos_0b == pos);
        assert_eq!(at_site.map(|v| v.class), want, "{pos} {n_ref}+{n_alt}");
    }
}

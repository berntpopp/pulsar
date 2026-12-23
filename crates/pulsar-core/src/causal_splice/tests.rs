//! Causal cis-variant links and pseudoexons on synthetic genes, on both strands.

use super::*;
use crate::quant::QuantTranscript;
use crate::splicing::{Fraser2JaccardRow, PackedJunctionKey};
use ReadingFrameConsequence::{
    FrameshiftNmd, InFrameInsertion, InFramePhaseUnknown, InFramePtcNmd,
};

type FRow = Fraser2JaccardRow;

fn build_test_gene_index() -> GeneQuantIndex {
    let mk = |n: &str, cid: u8, st: SpliceStrand, ex: &[(u32, u32)]| QuantTranscript {
        transcript_id: format!("T_{n}"),
        gene_id: format!("G_{n}"),
        gene_name: n.into(),
        chrom_id: cid,
        strand: st,
        exons: ex.to_vec(),
    };
    let e0 = [
        (89_220_000, 89_220_150),
        (89_222_510, 89_222_582),
        (89_225_000, 89_225_120),
    ];
    let e1 = [(82_275_000, 82_275_200), (82_278_000, 82_278_150)];
    // The middle exon lies in the deletion that the test below calls exon-deleting.
    let e2 = [
        (230_490_000, 230_490_200),
        (230_492_000, 230_492_120),
        (230_496_000, 230_496_200),
    ];
    let e3 = [(53_460_000, 53_460_150), (53_465_000, 53_465_200)];
    GeneQuantIndex::build(
        4,
        &[
            mk("LIPA", 0, Reverse, &e0),
            mk("RPS23", 1, Reverse, &e1),
            mk("SP100", 2, Forward, &e2),
            mk("PCBP2", 3, Forward, &e3),
        ],
    )
}

fn jkey(cid: u8, d: u32, a: u32, st: SpliceStrand) -> PackedJunctionKey {
    PackedJunctionKey::new(cid, d, a, st).unwrap_or(PackedJunctionKey(0))
}

fn outl(sample_idx: usize, key: PackedJunctionKey, count: u32) -> Fraser2CohortOutlier {
    Fraser2CohortOutlier {
        sample_idx,
        row: FRow {
            key,
            split_count: count,
            ambiguous_split: 0,
            h1_alt_count: count,
            h2_ref_count: 0,
            donor_split_sum: count,
            acceptor_split_sum: count,
            unsplit_donor: 0,
            unsplit_acceptor: 0,
            jaccard: 0.5,
        },
        total_denom: count * 2,
        cohort_mean_jaccard: 0.001,
        delta_jaccard: 0.499,
        z_score: 12.0,
        p_value: 1e-9,
        padj_fdr: 1e-6,
    }
}

fn cand((cid, p0, e0): (u8, u32, u32), id: &str, sv: SvType, car: &[(usize, u8)]) -> Cand {
    let (r, a): (&[u8], &[u8]) = match (cid, sv) {
        (_, SvType::Del) => (b"N", b"<DEL>"),
        (0, _) => (b"C", b"T"),
        _ => (b"G", b"C"),
    };
    Cand {
        chrom_id: cid,
        pos_0b: p0,
        end_0b: e0,
        variant_id: id.into(),
        ref_allele: r.to_vec(),
        alt_allele: a.to_vec(),
        sv_type: sv,
        sv_len: if sv == SvType::Del { -3_137 } else { 0 },
        af: 2.0 / 1188.0,
        carriers: car.to_vec(),
    }
}

#[test]
fn recovers_lipa_and_sp100_exon_skipping_mechanisms() {
    let gidx = build_test_gene_index();
    let (kl, ks) = (
        jkey(0, 89_220_150, 89_225_000, Reverse),
        jkey(2, 230_490_200, 230_496_000, Forward),
    );
    let out = vec![outl(0, kl, 24), outl(1, kl, 19), outl(2, ks, 31)];
    let c1 = cand(
        (0, 89_222_510, 89_222_511),
        "rs116928232",
        SvType::None,
        &[(0, 1), (1, 1)],
    );
    let c2 = cand(
        (2, 230_491_500, 230_494_637),
        "HGSV_39185",
        SvType::Del,
        &[(2, 2)],
    );
    let links = prioritize_causal_splice_variants(&out, &[], &[c1, c2], &gidx, 594);
    assert_eq!(
        (
            links.len(),
            links[0].dist_to_splice_bp,
            links[0].mechanism,
            links[1].mechanism
        ),
        (2, -1, CisCanonicalSplice, CisExonDeletingSv)
    );
    assert!(
        (links[0].cosegregation_p - (1.0 / 176_121.0)).abs() < 1e-8
            && links[0].delta_pwm_score < -3.0
    );
    let mut gt_del = cand(
        (2, 230_490_199, 230_490_202),
        "gt_del",
        SvType::None,
        &[(2, 1)],
    );
    (gt_del.ref_allele, gt_del.alt_allele) = (b"AGT".to_vec(), b"A".to_vec());
    let site = donor(230_490_200, Forward);
    assert_eq!(allele_change(&gt_del).motif_effect(site), Some((1, -8.0)));
}

fn donor(pos: u32, strand: SpliceStrand) -> Site {
    Site {
        pos,
        strand,
        donor: true,
    }
}

fn acceptor(pos: u32, strand: SpliceStrand) -> Site {
    Site {
        pos,
        strand,
        donor: false,
    }
}

#[test]
fn motif_scoring_trims_padding_and_scores_every_changed_base() {
    let mk = |r: &[u8], a: &[u8], pos: u32| {
        let mut c = cand((0, pos, pos + 1), "v", SvType::None, &[]);
        (c.ref_allele, c.alt_allele) = (r.to_vec(), a.to_vec());
        allele_change(&c).motif_effect(donor(1_000, Forward))
    };
    let val = |x: Option<(i32, f64)>| x.unwrap_or((0, 0.0));
    let snv = mk(b"G", b"A", 1_000);
    assert!(val(snv).0 == 1 && val(snv).1 < -5.0);
    // #334: padded MNV and a multi-allelic row sharing REF=GGT score like the +1 G>A SNV.
    assert_eq!(mk(b"GG", b"GA", 999), snv);
    assert_eq!(mk(b"GGT", b"GAT", 999), snv);
    // GT>CA MNV at +1/+2 sums both changed bases.
    let mnv = val(mk(b"GT", b"CA", 1_000));
    let (t2a, g1c) = (val(mk(b"T", b"A", 1_001)), val(mk(b"G", b"C", 1_000)));
    assert_eq!(mnv.0, 1);
    assert!((mnv.1 - (g1c.1 + t2a.1)).abs() < 1e-12 && mnv.1 < val(snv).1);
    // Padded deletion of +1/+2, and a multi-allelic deletion row REF=AGTC ALT=AGC (deletes +2).
    assert_eq!(mk(b"AGT", b"A", 999), Some((1, -8.0)));
    assert_eq!(mk(b"AGTC", b"AGC", 999), Some((2, -8.0)));
    // Insertion between -1/+1 is inside the motif; after +6 or before -3 it is not.
    assert_eq!(mk(b"A", b"AT", 999), Some((1, -8.0)));
    assert_eq!(mk(b"A", b"AT", 1_005), None);
    assert_eq!(mk(b"A", b"AT", 996), None);
    // A deletion that starts upstream of the motif and spans into it.
    assert_eq!(mk(b"ACCCCCC", b"A", 992), Some((-3, -8.0)));
}

#[test]
fn recovers_rps23_pseudoexon_and_wildtype_poison_exon() {
    let gidx = build_test_gene_index();
    let mut rows = vec![Vec::new(); 4];
    let (ru, rd) = (
        jkey(1, 82_275_200, 82_277_075, Reverse),
        jkey(1, 82_277_171, 82_278_000, Reverse),
    );
    let (pu, pd) = (
        jkey(3, 53_460_150, 53_462_000, Forward),
        jkey(3, 53_462_102, 53_465_000, Forward),
    );
    for s in [0, 1] {
        rows[s].extend([outl(s, ru, 15).row, outl(s, rd, 15).row]);
    }
    for s in [1, 3] {
        rows[s].extend([outl(s, pu, 12).row, outl(s, pd, 12).row]);
    }
    let pes = detect_dual_flank_pseudoexons(&rows, &gidx, &[], 3);
    let cr = cand(
        (1, 82_277_070, 82_277_071),
        "chr5:82277071:G:C",
        SvType::None,
        &[(0, 1), (1, 1)],
    );
    let pl = prioritize_causal_splice_variants(&[], &pes, &[cr], &gidx, 594);
    assert_eq!(
        (pl.len(), pl[0].mechanism, pl[1].mechanism),
        (
            2,
            CisDeepIntronicGainOfSplice,
            TransAutoregulatoryPoisonExon
        )
    );
    let tsv = format_causal_splice_tsv(
        &pl,
        &["chr10".into(), "chr5".into(), "chr2".into(), "chr12".into()],
    );
    assert!(
        tsv.contains("RPS23\tCIS_DEEP_INTRONIC_GAIN_OF_SPLICE")
            && tsv.contains("PCBP2\tTRANS_AUTOREGULATORY_POISON_EXON")
    );
}

fn tx(n: &str, strand: SpliceStrand, exons: &[(u32, u32)]) -> QuantTranscript {
    QuantTranscript {
        transcript_id: n.into(),
        gene_id: n.into(),
        gene_name: n.into(),
        chrom_id: 0,
        strand,
        exons: exons.to_vec(),
    }
}

/// Allele `r > a` (or a symbolic one with `sv`) carried by sample 0.
fn var((pos, end): (u32, u32), r: &[u8], a: &[u8], sv: SvType) -> Cand {
    let mut c = cand((0, pos, end), "v", sv, &[(0, 1)]);
    (c.ref_allele, c.alt_allele) = (r.to_vec(), a.to_vec());
    c
}

fn snv(pos: u32, r: &[u8], a: &[u8]) -> Cand {
    var((pos, pos + 1), r, a, SvType::None)
}

const TWO_EXONS: [(u32, u32); 2] = [(1_000, 1_200), (3_000, 3_200)];

/// The single link of sample 0's outlier junction `[1_200, 3_000)` in `genes` with variant `c`.
fn link(genes: &[QuantTranscript], strand: SpliceStrand, c: Cand) -> CausalSpliceLink {
    let gidx = GeneQuantIndex::build(1, genes);
    let out = [outl(0, jkey(0, 1_200, 3_000, strand), 20)];
    let mut links = prioritize_causal_splice_variants(&out, &[], &[c], &gidx, 100);
    assert_eq!(links.len(), 1);
    links.remove(0)
}

/// Audit S10b: the gene of the junction's own strand is reported, not one that overlaps it.
#[test]
fn canonical_variant_is_reported_for_the_gene_of_the_junction_strand() {
    let anti = [(1_100, 1_400), (2_000, 2_100)];
    let genes = [tx("TRUE", Forward, &TWO_EXONS), tx("ANTI", Reverse, &anti)];
    let l = link(&genes, Forward, snv(1_200, b"G", b"A"));
    assert_eq!(
        (l.gene_id.as_str(), l.mechanism),
        ("TRUE", CisCanonicalSplice)
    );
}

/// Audit S10c: without a motif strand the gene strand decides which end is the donor.
#[test]
fn non_canonical_junction_in_a_minus_gene_is_scored_on_the_minus_strand() {
    for strand in [NonCanonical, Unknown, Reverse] {
        let l = link(
            &[tx("M", Reverse, &TWO_EXONS)],
            strand,
            snv(2_999, b"C", b"T"),
        );
        assert_eq!((l.mechanism, l.dist_to_splice_bp), (CisCanonicalSplice, 1));
        assert!(l.delta_pwm_score < -5.0);
        assert_eq!(l.strand, Reverse);
    }
}

/// Audit S10d and the sibling cases: an SV is exon-deleting only if it deletes exonic sequence.
#[test]
fn structural_variants_are_labelled_by_what_they_change() {
    use SvType::{Del, Dup, Ins, Inv};
    let three = [(1_000, 1_200), (2_000, 2_100), (3_000, 3_200)];
    let genes = [tx("G", Forward, &three)];
    for (span, sv, want) in [
        ((1_500, 1_601), Dup, CisIntronicRegulatory),
        ((1_500, 1_601), Del, CisIntronicRegulatory),
        ((1_500, 1_601), Inv, CisIntronicRegulatory),
        ((1_900, 2_201), Del, CisExonDeletingSv),
        ((1_900, 2_201), Dup, CisExonRearrangingSv),
        ((1_900, 2_201), Inv, CisExonRearrangingSv),
        // Starts at POS + 1 = 1_200, the first intron base: the donor is lost, no exon base is.
        ((1_199, 1_501), Del, CisCanonicalSplice),
        // A tandem duplication keeps one intact copy of the donor.
        ((1_199, 1_501), Dup, CisIntronicRegulatory),
        // The padding base is the last motif base (+6), so the insertion is after the motif.
        ((1_205, 1_206), Ins, CisIntronicRegulatory),
        ((1_200, 1_201), Ins, CisCanonicalSplice),
    ] {
        let alt: &[u8] = [b"<DEL>", b"<DUP>", b"<INV>", b"<INS>"][sv as usize - 1];
        let l = link(&genes, Forward, var(span, b"N", alt, sv));
        assert_eq!(l.mechanism, want, "{sv:?} {span:?}");
    }
    // A sequence-resolved deletion of a whole exon without INFO/SVTYPE.
    let long = var((1_950, 2_151), &[b'A'; 201], b"A", SvType::None);
    assert_eq!(link(&genes, Forward, long).mechanism, CisExonDeletingSv);
}

#[test]
fn gain_of_splice_needs_an_unannotated_site() {
    let genes = [tx("G", Forward, &TWO_EXONS)];
    // +5 A>G strengthens the annotated donor.
    let l = link(&genes, Forward, snv(1_204, b"A", b"G"));
    assert_eq!(l.mechanism, CisIntronicRegulatory);
    let gain = |start: u32| {
        let gidx = GeneQuantIndex::build(1, &genes);
        let out = [outl(0, jkey(0, start, 3_000, Forward), 20)];
        let c = [snv(start, b"A", b"G")];
        prioritize_causal_splice_variants(&out, &[], &c, &gidx, 100)[0].mechanism
    };
    assert_eq!(gain(2_000), CisDeepIntronicGainOfSplice);
    assert_eq!(gain(1_100), CisExonicGainOfSplice);
}

/// An indel within the polypyrimidine tract loses one pyrimidine's score, not the whole site.
#[test]
fn polypyrimidine_tract_indel_is_not_a_lost_acceptor() {
    let del = |pos: u32, r: &[u8]| {
        allele_change(&snv(pos, r, &r[..1])).motif_effect(acceptor(3_000, Forward))
    };
    let tract = del(2_984, b"AT").map_or(0.0, |e| e.1);
    assert!((tract + fmath::log2(0.44 / 0.25)).abs() < 1e-9, "{tract}");
    assert_eq!(del(2_997, b"CA"), Some((-2, -8.0)));
    // Minus strand: tract right of the site, purine alleles are pyrimidines on the transcript.
    let minus = allele_change(&snv(1_209, b"GA", b"G")).motif_effect(acceptor(1_200, Reverse));
    assert!(minus.is_some_and(|(ofs, d)| ofs == -11 && (d - tract).abs() < 1e-9));
}

/// Complete loss of a junction leaves no split reads; its evidence is the coverage at the sites.
#[test]
fn completely_lost_junction_keeps_its_carrier_support() {
    let gidx = GeneQuantIndex::build(1, &[tx("G", Forward, &TWO_EXONS)]);
    let mut o = outl(0, jkey(0, 1_200, 3_000, Forward), 0);
    (o.total_denom, o.delta_jaccard, o.cohort_mean_jaccard) = (60, -0.95, 0.95);
    let c = [snv(1_200, b"G", b"A")];
    let l = prioritize_causal_splice_variants(&[o], &[], &c, &gidx, 100);
    assert!((l[0].carrier_read_fraction - 1.0).abs() < 1e-12);
}

/// The variant order does not matter, and a chromosome-wide SV next to a causal SNV is harmless.
#[test]
fn unsorted_variants_with_a_giant_sv_find_the_causal_snv() {
    let gidx = GeneQuantIndex::build(1, &[tx("G", Forward, &TWO_EXONS)]);
    let out = [outl(0, jkey(0, 1_200, 3_000, Forward), 20)];
    let mut c: Vec<Cand> = (0..50).map(|i| snv(500_000 - i, b"A", b"C")).collect();
    c.push(snv(1_200, b"G", b"A"));
    c.push(var((10, 90_000_000), b"N", b"<DUP>", SvType::Dup));
    c[50].variant_id = "causal".into();
    c[51].carriers = vec![(7, 1)];
    let l = prioritize_causal_splice_variants(&out, &[], &c, &gidx, 100);
    assert_eq!((l.len(), l[0].variant_id.as_str()), (1, "causal"));
    // On its own the SV is found through the exon it duplicates.
    c[51].carriers = vec![(0, 1)];
    c.remove(50);
    let l = prioritize_causal_splice_variants(&out, &[], &c, &gidx, 100);
    assert_eq!(l[0].mechanism, CisExonRearrangingSv);
}

/// Audit S10e: the frame of the upstream exon decides which codons a pseudoexon reads.
#[test]
fn reading_frame_uses_the_phase_and_split_codons() {
    let class = classify_pseudoexon_reading_frame;
    // CTAACC: TAA is read only when the upstream exon leaves 2 bases of a codon.
    let ctx = b"GGCTAACCGG";
    assert_eq!(class(ctx, Forward, Some(0)), InFrameInsertion);
    assert_eq!(class(ctx, Forward, Some(1)), InFrameInsertion);
    assert_eq!(class(ctx, Forward, Some(2)), InFramePtcNmd);
    assert_eq!(class(ctx, Forward, None), InFramePhaseUnknown);
    let rc: Vec<u8> = b"CCGGTTAGCC".to_vec();
    assert_eq!(class(&rc, Reverse, Some(2)), InFramePtcNmd);
    // Stop codon split over the upstream (T|AG) and the downstream (TG|A) junction.
    assert_eq!(class(b"CTAGCCCCGG", Forward, Some(1)), InFramePtcNmd);
    assert_eq!(class(b"CCCCCCTGAC", Forward, Some(2)), InFramePtcNmd);
    assert_eq!(class(b"CCCCCCTGAC", Forward, Some(0)), InFrameInsertion);
    // A stop in every frame needs no phase; no stop in any frame is an insertion.
    assert_eq!(class(b"CCTAAATAAATAACCCC", Forward, None), FrameshiftNmd);
    assert_eq!(class(b"CCTAACTAACTAACC", Forward, None), FrameshiftNmd);
    assert_eq!(class(b"CCTAACTAACTAACCC", Forward, None), InFramePtcNmd);
    assert_eq!(class(b"CCCCCCCCCC", Forward, None), InFrameInsertion);
}

/// A pseudoexon needs one host gene on its strand that annotates both outer sites.
#[test]
fn pseudoexon_flanks_must_belong_to_one_gene_on_the_junction_strand() {
    let pe = |genes: &[QuantTranscript], strand| {
        let gidx = GeneQuantIndex::build(1, genes);
        let flank = |d, a| outl(0, jkey(0, d, a, strand), 9).row;
        // Unsorted rows with a split duplicate of one junction.
        let rows = vec![vec![
            flank(2_100, 3_000),
            flank(1_200, 2_000),
            flank(2_100, 3_000),
        ]];
        detect_dual_flank_pseudoexons(&rows, &gidx, &[], 3)
    };
    let plus = pe(&[tx("G", Forward, &TWO_EXONS)], Forward);
    assert_eq!((plus.len(), plus[0].total_cohort_reads), (1, 27));
    assert_eq!(plus[0].carrier_samples, [(0, 9, 18)]);
    assert_eq!(pe(&[tx("G", Reverse, &TWO_EXONS)], Forward).len(), 0);
    let unstranded = pe(&[tx("G", Reverse, &TWO_EXONS)], Unknown);
    assert_eq!(unstranded[0].strand, Reverse);
    // Outer sites of two different genes.
    let two = [
        tx("L", Forward, &[(1_000, 1_200), (1_500, 1_600)]),
        tx("R", Forward, &[(2_500, 2_600), (3_000, 3_200)]),
    ];
    assert_eq!(pe(&two, Forward).len(), 0);
    // Alternative ends of a known exon.
    let known = [tx(
        "G",
        Forward,
        &[(1_000, 1_200), (1_990, 2_110), (3_000, 3_200)],
    )];
    assert_eq!(pe(&known, Forward).len(), 0);
}

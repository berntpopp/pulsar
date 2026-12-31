//! Tests of the splice refinement and of the fusion/`circRNA` calls (`splice_fusion.rs`).

use super::*;
use crate::aligner::{IndexContig, IndexTranscript};
use crate::aligner_long_cigar::orient_seq;
use crate::splice_fusion::classify_supplementary_split;

type SplitRes = (
    Vec<FusionCandidate>,
    FxHashMap<(u8, u32, u32, SpliceStrand), u32>,
);

fn run_split(
    idx: &VariantSplicedIndex,
    spans: &[(u32, u32)],
    meta: (usize, usize, usize, bool),
    pair: (&LongReadAlignment, &LongReadAlignment),
) -> SplitRes {
    let (mut fus, mut bsj) = (Vec::new(), FxHashMap::default());
    let subs = (pair.0, pair.1, pair.1);
    classify_supplementary_split(idx, (spans, 250_000), meta, subs, (&mut fus, &mut bsj));
    (fus, bsj)
}

#[test]
fn pwm_symmetry_annotated_4bp_microexon_multipass_circrna_and_inverted_supp() {
    let mut fwd = vec![b'C'; 200];
    fwd[58..66].copy_from_slice(b"AGGTAAGT");
    fwd[125..142].copy_from_slice(b"TTTTTTTCCTCTTAGGA");
    let (rc, st) = (orient_seq(&fwd, true), SpliceStrand::Forward);
    let sf = score_splice_motif_pwm(&fwd, 60, 140, st);
    let sr = score_splice_motif_pwm(&rc, 60, 140, SpliceStrand::Reverse);
    assert!(sf > 10.0 && (sf - sr).abs() < 1e-6);

    let r: Vec<u8> = (0..4000).map(|i| b"ACGT"[((i * 997) >> 4) & 3]).collect();
    let exons = vec![(900, 1000), (2000, 2004), (3000, 3100)];
    let tx = [IndexTranscript {
        chrom_id: 0,
        strand: st,
        exons,
    }];
    let c1 = [IndexContig {
        name: "c1".into(),
        seq: r.clone(),
    }];
    let idx = VariantSplicedIndex::build(&c1, &[], &tx);
    let seq = [&r[900..1000], &r[2000..2004], &r[3000..3100]].concat();
    let spans = vec![
        AlignedSpan::new(900, 1000, 100),
        AlignedSpan::new(3000, 3100, 100),
    ];
    let aln = LongReadAlignment {
        spans,
        junctions: vec![CandidateJunction::new(1000, 3000, 100, 100, st)],
        ..Default::default()
    };
    assert_eq!(
        find_read_microexon(&idx.chroms[0], &seq, &aln)[0].2,
        (2000, 2004)
    );
    let rev_tx = [IndexTranscript {
        chrom_id: 0,
        strand: SpliceStrand::Reverse,
        exons: vec![(900, 1000), (2000, 2004), (3000, 3100)],
    }];
    let rev_idx = VariantSplicedIndex::build(&c1, &[], &rev_tx);
    assert_eq!(find_read_microexon(&rev_idx.chroms[0], &seq, &aln), vec![]);

    let (mut p, mut c2, mut inv) = (aln.clone(), aln.clone(), aln);
    (p.start, p.end, c2.start, c2.end, c2.q_end) = (1000, 1500, 1000, 1400, 400);
    let (_, bsj) = run_split(&idx, &[], (0, 500, 900, false), (&p, &c2));
    assert_eq!(bsj.get(&(0, 1500, 1000, st)), Some(&1));
    (inv.chrom_id, inv.is_rc, inv.start, inv.end) = (1, true, 2000, 2140);
    (inv.q_start, inv.q_end) = (10, 150);
    inv.cigar = [(10, 4), (140, 0), (10, 4)]
        .map(|(n, op)| (n << 4) | op)
        .to_vec();
    inv.nm = 7;
    let (fus, _) = run_split(&idx, &[], (0, 400, 560, false), (&p, &inv));
    assert_eq!(
        (fus[0].breakpoint_a_0b, fus[0].breakpoint_b_0b),
        (1500, 2140)
    );
    assert!(fus[0].sa_tag.contains("2001,-,10S140M410S,60,7;"));
}

/// #395: with per-chrom transcript spans, accept < 500 kb same-strand clinical fusions
/// (DNAJB1-PRKACA-like 400 kb del, FGFR3-TACC3-like 70 kb tandem dup) across distinct spans,
/// while classifying back-splices inside a single span as circRNA.
#[test]
fn transcript_spans_separate_clinical_fusions_from_circrna() {
    let mut x = 0x517C_C1B7_2722_0A95u64;
    let seq: Vec<u8> = (0..450_000)
        .map(|_| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            b"ACGT"[(x & 3) as usize]
        })
        .collect();
    let idx = VariantSplicedIndex::build(
        &[IndexContig {
            name: "chr1".into(),
            seq,
        }],
        &[],
        &[],
    );
    let mk = |start: u32, end: u32| LongReadAlignment {
        start,
        end,
        q_end: end - start,
        mapq: 60,
        ..Default::default()
    };
    let spans = [(10_000, 20_000), (80_000, 90_000), (410_000, 420_000)];
    // 1. DNAJB1-PRKACA-like 400 kb deletion across distinct spans (10-20k -> 410-420k).
    let (fus, bsj) = run_split(
        &idx,
        &spans,
        (0, 500, 900, false),
        (&mk(12_000, 12_500), &mk(412_000, 412_400)),
    );
    assert_eq!((fus.len(), bsj.len()), (1, 0));
    assert_eq!(
        (fus[0].breakpoint_a_0b, fus[0].breakpoint_b_0b),
        (12_500, 412_000)
    );
    // 2. FGFR3-TACC3-like 70 kb tandem duplication (80-90k -> 10-20k; s3 < s5, <= 100 kb).
    let (fus, bsj) = run_split(
        &idx,
        &spans,
        (1, 500, 900, false),
        (&mk(82_000, 82_500), &mk(12_000, 12_400)),
    );
    assert_eq!((fus.len(), bsj.len()), (1, 0));
    assert_eq!(
        (fus[0].breakpoint_a_0b, fus[0].breakpoint_b_0b),
        (82_500, 12_000)
    );
    // 3. True same-gene circRNA (both breakpoints inside 10_000..=20_000).
    let (fus, bsj) = run_split(
        &idx,
        &spans,
        (2, 500, 900, false),
        (&mk(15_000, 15_500), &mk(12_000, 12_400)),
    );
    assert_eq!((fus.len(), bsj.len()), (0, 1));
    assert_eq!(
        bsj.get(&(0, 15_500, 12_000, SpliceStrand::Forward)),
        Some(&1)
    );
}

/// `a` is the 5' partner also when the read aligns to the reverse strand, and a collinear step no
/// longer than an unannotated intron (70 kb) is an intron, not a fusion.
#[test]
fn reverse_strand_fusions_start_at_the_5p_partner_and_short_steps_are_introns() {
    let seq = (0..450_000u32).map(|i| b"ACGT"[(i.wrapping_mul(i ^ 0x9E37) >> 7) as usize & 3]);
    let c1 = [IndexContig {
        name: "chr1".into(),
        seq: seq.collect(),
    }];
    let idx = VariantSplicedIndex::build(&c1, &[], &[]);
    let mk = |start: u32, end: u32, is_rc| LongReadAlignment {
        is_rc,
        start,
        end,
        q_end: end - start,
        mapq: 60,
        ..Default::default()
    };
    let spans = [(10_000, 20_000), (80_000, 90_000), (410_000, 420_000)];
    let split = |is_rc, b: u32| {
        let pair = (&mk(12_000, 12_500, is_rc), &mk(b, b + 400, false));
        run_split(&idx, &spans, (0, 500, 900, false), pair).0
    };
    let ends = |f: &FusionCandidate| (f.breakpoint_a_0b, f.strand_a, f.breakpoint_b_0b);
    let (fwd, rev) = (split(false, 412_000), split(true, 412_000));
    assert_eq!(ends(&fwd[0]), (12_500, SpliceStrand::Forward, 412_000));
    assert_eq!(ends(&rev[0]), (412_000, SpliceStrand::Reverse, 12_500));
    assert!(split(false, 82_000).is_empty() && split(true, 82_000).is_empty());
}

/// #395: longer non-low-complexity clip is aligned first (5' vs 3'), falling back to the
/// shorter clip if the longer one fails to map with `MAPQ >= 20`.
#[test]
fn clip_selector_prefers_longer_clip_and_falls_back_on_unmapped() {
    let mut x = 0x9E37_79B9_7F4A_7C15u64;
    let mut mk_seq = |n: usize| -> Vec<u8> {
        (0..n)
            .map(|_| {
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                b"ACGT"[(x & 3) as usize]
            })
            .collect()
    };
    let (c1, c2) = (mk_seq(2_000), mk_seq(2_000));
    let idx = VariantSplicedIndex::build(
        &[
            IndexContig {
                name: "chr1".into(),
                seq: c1.clone(),
            },
            IndexContig {
                name: "chr2".into(),
                seq: c2.clone(),
            },
        ],
        &[],
        &[],
    );
    let junk_3p = mk_seq(45); // non-low-complexity 3' clip that does not map
    let read = [&c2[400..700], &c1[500..1_000], &junk_3p[..]].concat();
    let pri = LongReadAlignment {
        chrom_id: 0,
        start: 500,
        end: 1_000,
        q_start: 300,
        q_end: 800,
        mapq: 60,
        spans: vec![AlignedSpan::new(500, 1_000, 500)],
        ..Default::default()
    };
    let (fus, _) = detect_fusions_and_circrna(&idx, &[read], &[Some(pri)], &AlignConfig::default());
    assert_eq!(fus.len(), 1);
    assert_eq!((fus[0].chrom_a, fus[0].chrom_b), (1, 0));
    // Fallback: longer 5' clip (200 bp) is unmapped junk -> falls back to shorter 3' clip (120 bp).
    let read2 = [&mk_seq(200)[..], &c1[500..1_000], &c2[800..920]].concat();
    let pri2 = LongReadAlignment {
        chrom_id: 0,
        start: 500,
        end: 1_000,
        q_start: 200,
        q_end: 700,
        mapq: 60,
        spans: vec![AlignedSpan::new(500, 1_000, 500)],
        ..Default::default()
    };
    let (fus2, _) =
        detect_fusions_and_circrna(&idx, &[read2], &[Some(pri2)], &AlignConfig::default());
    assert_eq!(fus2.len(), 1);
    assert_eq!((fus2[0].chrom_a, fus2[0].chrom_b), (0, 1));
}

#[test]
fn try_rescue_softclip_guards_adj_q_past_seq_len() {
    let ref_seq = vec![b'A'; 400];
    let seq = vec![b'A'; 18];
    let mut aln = LongReadAlignment {
        start: 100,
        end: 130,
        q_start: 15,
        q_end: 18,
        spans: vec![AlignedSpan::new(100, 130, 30)],
        ..Default::default()
    };
    let mut partners = PartnerMap::default();
    // delta = +4 gives adj_q = 19 > seq.len() (18); previously panicked slicing &seq[..19].
    partners.insert((0, 104), vec![(50, SpliceStrand::Forward, 3)]);
    assert!(!try_rescue_softclip(
        &ref_seq, &seq, &mut aln, &partners, false
    ));
}

#[test]
fn circ_rnas_tie_breaks_deterministically_by_strand() {
    let mut x = 0xCAFE_BABE_1234_5678u64;
    let seq: Vec<u8> = (0..4_000)
        .map(|_| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            b"ACGT"[(x & 3) as usize]
        })
        .collect();
    let idx = VariantSplicedIndex::build(
        &[IndexContig {
            name: "chr1".into(),
            seq: seq.clone(),
        }],
        &[],
        &[],
    );
    // Back-splice read: [2000..2300] followed by [1000..1300] (tail maps upstream to 1000..1300).
    let read = [&seq[2_000..2_300], &seq[1_000..1_300]].concat();
    let mk_pri = |st: SpliceStrand| LongReadAlignment {
        chrom_id: 0,
        start: 2_000,
        end: 2_300,
        q_start: 0,
        q_end: 300,
        mapq: 60,
        spans: vec![AlignedSpan::new(2_000, 2_300, 300)],
        junctions: vec![CandidateJunction::new(2_100, 2_200, 50, 50, st)],
        ..Default::default()
    };
    let reads = [read.clone(), read];
    let cfg = AlignConfig::default();
    let (_, c_rf) = detect_fusions_and_circrna(
        &idx,
        &reads,
        &[
            Some(mk_pri(SpliceStrand::Reverse)),
            Some(mk_pri(SpliceStrand::Forward)),
        ],
        &cfg,
    );
    let (_, c_fr) = detect_fusions_and_circrna(
        &idx,
        &reads,
        &[
            Some(mk_pri(SpliceStrand::Forward)),
            Some(mk_pri(SpliceStrand::Reverse)),
        ],
        &cfg,
    );
    assert_eq!(c_rf.len(), 2);
    assert_eq!(c_rf, c_fr);
    assert_eq!(
        (c_rf[0].strand, c_rf[1].strand),
        (SpliceStrand::Forward, SpliceStrand::Reverse)
    );
}

//! Gene ASE from a `--vcf` run must not orient unphased (`0/1`) het SNPs as if their ALT were on H1.
//! H11/focused NCBP2 (NMD on H2, truth H1 share 0.63 at phased sites): one unphased site added with
//! the wrong orientation pulled PULSAR's gene count to 62/57 (0.52) and the `PTC_NMD` call was lost.
//! The same holds for two phased sites in different VCF phase sets (`FORMAT/PS`).

use pulsar_core::aligner::{
    AlignConfig, IndexContig, IndexSnp, IndexTranscript, PairedStreamState, VariantSplicedIndex,
    align_paired_batch,
};
use pulsar_core::quant::{GeneFragmentCounts, GeneQuantIndex, QuantTranscript};
use pulsar_core::seq::PackedRead2Bit;
use pulsar_core::splicing::SpliceStrand;
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;

const EXON_A: (u32, u32) = (2_000, 2_400);
const EXON_B: (u32, u32) = (9_000, 9_400);
/// Phased het, ALT on H1, covered only by reads with a 70-bp exon-A part.
const PHASED: usize = 2_350;
/// Unphased het, ALT really on H2, covered only by reads with an 80-bp exon-B part.
const UNPHASED: usize = 9_060;

fn other(b: u8) -> u8 {
    if b == b'A' { b'C' } else { b'A' }
}

fn reference() -> Vec<u8> {
    let mut rng = ChaCha8Rng::seed_from_u64(0x4153_4550_4841);
    let mut s: Vec<u8> = (0..12_000).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect();
    let (d, a) = (EXON_A.1 as usize, EXON_B.0 as usize);
    s[d..d + 2].copy_from_slice(b"GT");
    s[a - 2..a].copy_from_slice(b"AG");
    s
}

/// `n` spliced H1 fragments over each site; H1 carries the phased ALT and the unphased REF.
fn h1_fragments(refs: &[u8], n: usize) -> Vec<(PackedRead2Bit, PackedRead2Bit)> {
    let mut h1 = refs.to_vec();
    h1[PHASED] = other(refs[PHASED]);
    let (don, acc) = (EXON_A.1 as usize, EXON_B.0 as usize);
    let q = [b'I'; 100];
    let mut out = Vec::new();
    for i in 0..n {
        for left in [70usize, 20] {
            let l = left - i % 3;
            let seq = [&h1[don - l..don], &h1[acc..acc + 100 - l]].concat();
            let r2 = PackedRead2Bit::from_ascii(&h1[acc + 200 + i..acc + 300 + i], &q).revcomp();
            out.push((PackedRead2Bit::from_ascii(&seq, &q), r2));
        }
    }
    out
}

/// Gene ASE of the two-site gene, after `mark` sets the site phasing on the built index.
fn gene_ase(mark: impl FnOnce(&mut VariantSplicedIndex)) -> (u32, u32, f64) {
    let s = reference();
    let snps = [PHASED, UNPHASED].map(|p| IndexSnp {
        chrom_id: 0,
        pos_0b: u32::try_from(p).unwrap_or(0),
        alt_base: other(s[p]), // upper case: what the VCF loader stores for `1|0` and for `0/1`
    });
    let tx = IndexTranscript {
        chrom_id: 0,
        strand: SpliceStrand::Forward,
        exons: vec![EXON_A, EXON_B],
    };
    let ctg = IndexContig {
        name: "c1".into(),
        seq: s.clone(),
    };
    let mut index = VariantSplicedIndex::build(&[ctg], &snps, &[tx]);
    mark(&mut index);
    let summary = align_paired_batch(&index, &h1_fragments(&s, 20), &AlignConfig::default());
    let gidx = GeneQuantIndex::build(
        1,
        &[QuantTranscript {
            transcript_id: "T1".into(),
            gene_id: "G1".into(),
            gene_name: "G1".into(),
            chrom_id: 0,
            strand: SpliceStrand::Forward,
            exons: vec![EXON_A, EXON_B],
        }],
    );
    let g = &gidx.quantify_counts(GeneFragmentCounts::default(), &summary)[0];
    (g.h1_alt_count, g.h2_ref_count, g.ase_p_value)
}

#[test]
fn unphased_het_does_not_cancel_phased_gene_ase() {
    let unphased = u32::try_from(UNPHASED).unwrap();
    let (h1, h2, p) = gene_ase(|idx| idx.chroms[0].unphased_het_snps = vec![unphased]);
    assert!(
        h1 + h2 >= 15 && h1.min(h2) == 0,
        "every fragment is H1: got {h1}/{h2}"
    );
    assert!(p < 1e-3, "p {p}");
}

/// Both sites `1|0`, but in phase sets whose H1 labels disagree: true H1 carries ALT in set 100 and
/// REF in set 200. Pooled as one block (or via fragment tags) the gene looks balanced.
#[test]
fn phase_sets_with_disagreeing_orientation_are_not_pooled() {
    let ps = [(PHASED, 100), (UNPHASED, 200)].map(|(p, s)| (u32::try_from(p).unwrap(), s));
    let (h1, h2, p) = gene_ase(|idx| idx.chroms[0].het_phase_sets = ps.to_vec());
    assert!(
        h1 + h2 >= 15 && h1.min(h2) == 0,
        "one phase set, one haplotype: got {h1}/{h2}"
    );
    assert!(p < 1e-3, "p {p}");
}

/// `n` pairs of the gene whose mates sit in one exon each and cover the het
/// SNPs of both; 3 of 5 are H1.
fn two_exon_pairs(hap1: &[u8], hap2: &[u8], n: usize) -> Vec<(PackedRead2Bit, PackedRead2Bit)> {
    let q = [b'I'; 100];
    (0..n)
        .map(|i| {
            let h = if i % 5 < 3 { hap1 } else { hap2 };
            let read = |at: usize| PackedRead2Bit::from_ascii(&h[at..at + 100], &q);
            (read(2_290 + i % 7), read(9_020 + i % 9).revcomp())
        })
        .collect()
}

/// Q1/Q2: 100 fragments (60 H1, 40 H2) that each cover a het in both exons, 6.7 kb apart on the
/// genome. `trans` puts the exon-B ALT on H2, `phased` says whether the index knows it.
fn two_het_gene(
    (trans, phased): (bool, bool),
    mark: impl FnOnce(&mut VariantSplicedIndex),
) -> (u32, u32) {
    let s = reference();
    let (mut h1, mut h2) = (s.clone(), s.clone());
    h1[PHASED] = other(s[PHASED]);
    let on_b = if trans { &mut h2 } else { &mut h1 };
    on_b[UNPHASED] = other(s[UNPHASED]);
    let snp = |p: usize, h2: bool| IndexSnp {
        chrom_id: 0,
        pos_0b: u32::try_from(p).unwrap_or(0),
        alt_base: if h2 {
            other(s[p]).to_ascii_lowercase()
        } else {
            other(s[p])
        },
    };
    let exons = vec![EXON_A, EXON_B];
    let tx = IndexTranscript {
        chrom_id: 0,
        strand: SpliceStrand::Forward,
        exons: exons.clone(),
    };
    let ctg = IndexContig {
        name: "c1".into(),
        seq: s.clone(),
    };
    let snps = [snp(PHASED, false), snp(UNPHASED, trans && phased)];
    let mut index = VariantSplicedIndex::build(&[ctg], &snps, &[tx]);
    mark(&mut index);
    let quant = GeneQuantIndex::build(
        1,
        &[QuantTranscript {
            transcript_id: "T1".into(),
            gene_id: "G1".into(),
            gene_name: "G1".into(),
            chrom_id: 0,
            strand: SpliceStrand::Forward,
            exons,
        }],
    );
    let cfg = AlignConfig::default();
    let mut st = PairedStreamState::with_gene_quant(&cfg, quant);
    st.align_and_record_chunk(
        &index,
        &two_exon_pairs(&h1, &h2, 100),
        &cfg,
        &mut Vec::new(),
    );
    let g = &st.finish_with_gene_quant(&index, &cfg, &[]).1[0];
    (g.h1_alt_count, g.h2_ref_count)
}

#[test]
fn a_fragment_over_two_phased_hets_counts_once() {
    assert_eq!(two_het_gene((false, true), |_| {}), (60, 40));
    assert_eq!(two_het_gene((true, true), |_| {}), (60, 40));
}

/// Unphased hets in trans: each site is counted from its own bases; the ALT (H1) count of the
/// deepest site is the gene's.
#[test]
fn unphased_trans_hets_do_not_cancel() {
    let sites = [PHASED, UNPHASED].map(|p| u32::try_from(p).unwrap());
    let got = two_het_gene((true, false), |idx| {
        idx.chroms[0].unphased_het_snps = sites.to_vec();
    });
    assert_eq!(got, (60, 40));
}

//! #369: `phase_long_alignments_in_place` (no reverse-complemented read copies) must give the same
//! report, haplotags and SAM `SEQ` as `phase_long_alignments`, on a mix of forward and reverse
//! reads, lowercase / `U` / `IUPAC` bases, a low-MAPQ read and an unmapped read.
use crate::aligner_long::{idx, make_aln, sp};
use pulsar_core::aligner_long::format_long_sam_record;
use pulsar_core::phasing::{PhasingConfig, phase_long_alignments, phase_long_alignments_in_place};
use pulsar_core::splicing::SpliceStrand;
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;

fn revcomp(s: &[u8]) -> Vec<u8> {
    let c = |&b: &u8| match b {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        _ => b'A',
    };
    s.iter().rev().map(c).collect()
}

#[test]
fn in_place_phasing_matches_copying_phasing() {
    let mut rng = ChaCha8Rng::seed_from_u64(369);
    let refs: Vec<u8> = (0..6_000).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect();
    let mut index = idx(&refs, &[vec![(1_900, 2_700)]], SpliceStrand::Forward);
    let alt = |b: u8| if b == b'A' { b'C' } else { b'A' };
    let (mut reads, mut alns) = (Vec::new(), Vec::new());
    for i in 0..16 {
        let mut seq = refs[2_000..2_600].to_vec();
        let (x, y) = if i % 2 == 0 { (100, 400) } else { (250, 500) };
        (seq[x], seq[y]) = (alt(seq[x]), alt(seq[y]));
        let mut aln = make_aln(vec![sp(2_000, 2_600)], vec![]);
        aln.is_rc = i % 3 != 0;
        if aln.is_rc {
            seq = revcomp(&seq);
        }
        match i {
            1 => seq[10..40].make_ascii_lowercase(),
            2 => seq[50] = b'U',
            3 => seq[20..30].make_ascii_lowercase(), // forward read: the forward rewrite path
            4 => seq[60] = b'R',
            5 => aln.mapq = 5,
            _ => {}
        }
        reads.push(seq);
        alns.push((i != 7).then_some(aln));
    }
    let cfg = PhasingConfig {
        min_depth: 2,
        min_alt_count: 1,
        ..PhasingConfig::default()
    };
    let (mut alns_copy, mut reads_ip) = (alns.clone(), reads.clone());
    let rep = phase_long_alignments(&index, &reads, &mut alns_copy, &cfg);
    index.release_search_tables();
    let rep_ip = phase_long_alignments_in_place(&index, &mut reads_ip, &mut alns, &cfg);
    assert_ne!(rep.variants.len(), 0);
    assert_eq!(format!("{rep:?}"), format!("{rep_ip:?}"));
    assert_eq!(alns_copy, alns);
    for ((raw, now), a) in reads.iter().zip(&reads_ip).zip(&alns) {
        match a.as_ref().filter(|a| a.mapq >= 15) {
            Some(a) => {
                let sam = |s: &[u8]| format_long_sam_record("q", s, &[], a, "c", 1, 1);
                assert_eq!(sam(raw), sam(now));
            }
            None => assert_eq!(raw, now),
        }
    }
}

#[test]
fn release_search_tables_preserves_whole_genome_flag() {
    let refs = vec![b'A'; 4_000];
    let mut index = idx(&refs, &[vec![(1_000, 2_000)]], SpliceStrand::Forward);
    index.total_seeds = 60_000_000;
    index.release_search_tables();
    assert!(index.is_whole_genome());
    assert_eq!(index.hash_index.records.len(), 0);
    assert_eq!(index.virtual_windows.len(), 0);
    assert!(index.long_seeds.is_none());
    assert_eq!(index.chroms[0].blocks.len(), 0);
    assert_eq!(index.chroms[0].ref_seq.len(), 4_000);
}

#[test]
fn long_index_without_bitplanes_matches_full_index() {
    use pulsar_core::aligner::{IndexContig, IndexTranscript, VariantSplicedIndex};
    use pulsar_core::aligner_long::align_long_read;
    use pulsar_core::config::AlignConfig;

    let mut rng = ChaCha8Rng::seed_from_u64(404);
    let refs: Vec<u8> = (0..5_000).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect();
    let contigs = vec![IndexContig {
        name: "c1".into(),
        seq: refs.clone(),
    }];
    let txs = vec![IndexTranscript {
        chrom_id: 0,
        strand: SpliceStrand::Forward,
        exons: vec![(500, 1_500), (2_500, 3_500)],
    }];
    let full = VariantSplicedIndex::try_build_owned_with_mode(contigs.clone(), &[], &txs, false)
        .expect("full build");
    let long_only =
        VariantSplicedIndex::try_build_owned_long(contigs, &[], &txs, false).expect("long build");
    assert_eq!(long_only.chroms[0].blocks.len(), 0);
    assert_ne!(full.chroms[0].blocks.len(), 0);
    let mut read = refs[700..1_500].to_vec();
    read.extend_from_slice(&refs[2_500..3_200]);
    let cfg = AlignConfig::default();
    assert_eq!(
        align_long_read(&full, &read, &cfg),
        align_long_read(&long_only, &read, &cfg)
    );
}

mod indel_split;
mod stitch;
mod tiled;

use pulsar_core::index::RefAltCacheBlock;
use pulsar_core::realign::discover_vcf_cryptic_splice_masks;
use pulsar_core::seq::PackedRead2Bit;

#[test]
fn dual_bitplane_cryptic_splice_detector_finds_patient_vcf_created_gt_ag() {
    let mut ref_seq = [b'C'; 128];
    ref_seq[12] = b'A';
    ref_seq[13] = b'T';
    ref_seq[40] = b'A';
    ref_seq[41] = b'A';

    let mut alt_seq = ref_seq;
    alt_seq[12] = b'G'; // AT -> GT novel cryptic donor
    alt_seq[41] = b'G'; // AA -> AG novel cryptic acceptor

    let block = &RefAltCacheBlock::encode_ref_alt_slices(&ref_seq, &alt_seq)[0];
    let masks = discover_vcf_cryptic_splice_masks(block);

    assert_eq!((masks.novel_vcf_donor_gt[0] >> 12) & 1, 1);
    assert_eq!((masks.ref_donor_gt[0] >> 12) & 1, 0);
    assert_eq!((masks.novel_vcf_acceptor_ag[0] >> 40) & 1, 1);
    assert_eq!((masks.ref_acceptor_ag[0] >> 40) & 1, 0);
}

#[test]
fn tiled_300bp_read_with_splice_junction_in_overlap_preserves_both_exons() {
    use pulsar_core::aligner::{AlignConfig, IndexContig, IndexTranscript, VariantSplicedIndex};
    use pulsar_core::realign::align_tiled_short_read;
    use pulsar_core::seq::mix64;
    use pulsar_core::splicing::SpliceStrand;

    let seq: Vec<u8> = (0..1_200u64)
        .map(|i| b"ACGT"[(mix64(i ^ 0x9E37_79B9) & 3) as usize])
        .collect();
    let ctg = [IndexContig {
        name: "c1".into(),
        seq: seq.clone(),
    }];
    let txs = [IndexTranscript {
        chrom_id: 0,
        strand: SpliceStrand::Forward,
        exons: vec![(100, 350), (600, 950)],
    }];
    let idx = VariantSplicedIndex::build(&ctg, &[], &txs);
    // 181 bp of Exon 1 [169..350) + 119 bp of Exon 2 [600..719): junction at read offset 181 (inside 171..192 tile overlap)
    let spliced_300 = [&seq[169..350], &seq[600..719]].concat();
    assert_eq!(spliced_300.len(), 300);
    let aln = align_tiled_short_read(&idx, &spliced_300, &[b'I'; 300], &AlignConfig::default())
        .unwrap_or_else(|| unreachable!());
    assert_eq!((aln.span_cnt, aln.junc_cnt, aln.edit_distance), (2, 1, 0));
    assert_eq!((aln.spans[0].start, aln.spans[0].end), (169, 350));
    assert_eq!((aln.spans[1].start, aln.spans[1].end), (600, 719));
}

#[test]
fn pe300_and_ultima400_split_and_align_spliced_end_to_end() {
    use pulsar_core::aligner::{AlignConfig, IndexContig, IndexTranscript, VariantSplicedIndex};
    use pulsar_core::realign::align_tiled_short_read;
    use pulsar_core::seq::mix64;
    use pulsar_core::splicing::SpliceStrand;

    let seq: Vec<u8> = (0..1_600u64)
        .map(|i| b"ACGT"[(mix64(i ^ 0x9E37_79B9) & 3) as usize])
        .collect();
    let ctg = [IndexContig {
        name: "c1".into(),
        seq: seq.clone(),
    }];
    let txs = [IndexTranscript {
        chrom_id: 0,
        strand: SpliceStrand::Forward,
        exons: vec![(100, 350), (600, 950)],
    }];
    let (idx, cfg) = (
        VariantSplicedIndex::build(&ctg, &[], &txs),
        AlignConfig::default(),
    );
    let spliced_300 = [&seq[200..350], &seq[600..750]].concat();
    let aln = align_tiled_short_read(&idx, &spliced_300, &[b'I'; 300], &cfg).unwrap();
    assert_eq!((aln.span_cnt, aln.junc_cnt, aln.edit_distance), (2, 1, 0));
    assert_eq!(aln.r_end, 300);
    assert_eq!((aln.spans[0].start, aln.spans[0].end), (200, 350));
    assert_eq!((aln.spans[1].start, aln.spans[1].end), (600, 750));

    let del_300 = [&seq[600..870], &seq[871..901]].concat();
    let a_fwd = align_tiled_short_read(&idx, &del_300, &[b'I'; 300], &cfg).unwrap();
    assert_eq!(
        (a_fwd.is_rc, a_fwd.r_end_u16(), a_fwd.indels_u16()),
        (false, 300, ([(272, 1), (0, 0)], 1))
    );
    let d1 = PackedRead2Bit::from_ascii(&del_300[..150], &[b'I'; 150]);
    let d2 = PackedRead2Bit::from_ascii(&del_300[150..], &[b'I'; 150]);
    let rc_seq = [d2.revcomp().to_ascii(), d1.revcomp().to_ascii()].concat();
    let a_rc = align_tiled_short_read(&idx, &rc_seq, &[b'I'; 300], &cfg).unwrap();
    assert_eq!(
        (a_rc.is_rc, a_rc.r_end_u16(), a_rc.indels_u16()),
        (true, 300, ([(272, 1), (0, 0)], 1))
    );

    let two_del_300 = [&seq[600..630], &seq[631..871], &seq[872..902]].concat();
    let a_two = align_tiled_short_read(&idx, &two_del_300, &[b'I'; 300], &cfg).unwrap();
    assert_eq!(
        (a_two.indels_u16(), a_two.r_end_u16()),
        (([(30, 1), (271, 1)], 2), 300)
    );
    let ov_del_300 = [&seq[600..782], &seq[783..901]].concat();
    let m_ov = align_tiled_short_read(&idx, &ov_del_300, &[b'I'; 300], &cfg).unwrap();
    assert_eq!(
        (m_ov.indels_u16(), m_ov.r_end_u16()),
        (([(183, 1), (0, 0)], 1), 300)
    );
}

#[test]
fn short_multi_indel_reads() {
    use pulsar_core::aligner::{
        AlignConfig, IndexContig, IndexTranscript, VariantSplicedIndex, align_pair_mates,
    };
    use pulsar_core::seq::mix64;
    use pulsar_core::splicing::SpliceStrand;

    let seq: Vec<u8> = (0..1_600u64)
        .map(|i| b"ACGT"[(mix64(i ^ 0x517C_C1B7) & 3) as usize])
        .collect();
    let ctg = [IndexContig {
        name: "c1".into(),
        seq: seq.clone(),
    }];
    let txs = [IndexTranscript {
        chrom_id: 0,
        strand: SpliceStrand::Forward,
        exons: vec![(100, 350), (600, 950)],
    }];
    let idx = VariantSplicedIndex::build(&ctg, &[], &txs);
    let (cfg, empty) = (AlignConfig::default(), PackedRead2Bit::from_ascii(&[], &[]));
    let m_two = align_pair_mates(
        &idx,
        &PackedRead2Bit::from_ascii(
            &[
                &seq[1000..1045],
                &[seq[1044]; 3],
                &seq[1045..1102],
                &seq[1107..1152],
            ]
            .concat(),
            &[b'I'; 150],
        ),
        &empty,
        &cfg,
    )
    .0
    .unwrap();
    assert_eq!(
        (m_two.start_pos(), m_two.end_pos(), m_two.indels_u16()),
        (1000, 1152, ([(45, -3), (105, 5)], 2))
    );
}

#[test]
fn tiled_short_read_overlap_indel_dedup_unmappable_tile0_and_195bp_tail() {
    use pulsar_core::aligner::{AlignConfig, IndexContig, IndexTranscript, VariantSplicedIndex};
    use pulsar_core::realign::align_tiled_short_read;
    use pulsar_core::seq::mix64;
    use pulsar_core::splicing::SpliceStrand;

    let seq: Vec<u8> = (0..1_600u64)
        .map(|i| b"ACGT"[(mix64(i ^ 0x9E37_79B9) & 3) as usize])
        .collect();
    let ctg = [IndexContig {
        name: "c1".into(),
        seq: seq.clone(),
    }];
    let txs = [IndexTranscript {
        chrom_id: 0,
        strand: SpliceStrand::Forward,
        exons: vec![(100, 350), (600, 950)],
    }];
    let (idx, cfg) = (
        VariantSplicedIndex::build(&ctg, &[], &txs),
        AlignConfig::default(),
    );

    // #202: 250 bp read with 1 bp deletion in the tile overlap (183) must report r_end_u16() == 250
    let ov_del_250 = [&seq[600..782], &seq[783..851]].concat();
    assert_eq!(ov_del_250.len(), 250);
    let m250 = align_tiled_short_read(&idx, &ov_del_250, &[b'I'; 250], &cfg).unwrap();
    assert_eq!((m250.indels_u16().0[0], m250.r_end_u16()), ((183, 1), 250));

    // #204: 300 bp read where first 180 bp are N's (Tile 0 unmappable) and Tile 1 maps cleanly
    let mut unmap_t0 = vec![b'N'; 180];
    unmap_t0.extend_from_slice(&seq[780..900]);
    let m_t1 = align_tiled_short_read(&idx, &unmap_t0, &[b'I'; 300], &cfg).unwrap();
    assert!(m_t1.r_start >= 108);
    assert_eq!(m_t1.r_end_u16(), 300);
    assert_eq!(m_t1.soft_clipped, m_t1.r_start);

    // #204: 400 bp reverse-strand (3-tile) spliced read aligns full-length with r_start == 0, r_end_u16() == 400
    let fwd_400 = [&seq[150..350], &seq[600..800]].concat();
    let rc_400: Vec<u8> = fwd_400
        .iter()
        .rev()
        .map(|&b| b"TGAC"[((b >> 1) & 3) as usize])
        .collect();
    let m400 = align_tiled_short_read(&idx, &rc_400, &[b'I'; 400], &cfg).unwrap();
    assert_eq!((m400.is_rc, m400.r_start, m400.r_end_u16()), (true, 0, 400));
    assert_eq!(m400.soft_clipped, 0);

    // #205: 195 bp read with a mismatch near the 3' end (pos 190) aligns full-length with edit_distance == 1
    let mut r195 = seq[600..795].to_vec();
    r195[190] = if r195[190] == b'A' { b'C' } else { b'A' };
    let m195 = align_tiled_short_read(&idx, &r195, &[b'I'; 195], &cfg).unwrap();
    assert_eq!(
        (m195.r_start, m195.r_end_u16(), m195.edit_distance),
        (0, 195, 1)
    );
    assert_eq!(m195.soft_clipped, 0);
}

#[test]
fn local_indel_5p_insertion_and_3p_short_tail_probe() {
    use pulsar_core::aligner::{
        AlignConfig, IndexContig, IndexTranscript, VariantSplicedIndex, align_pair_mates,
    };
    use pulsar_core::seq::mix64;

    let seq: Vec<u8> = (0..1_600u64)
        .map(|i| b"ACGT"[(mix64(i ^ 0x517C_C1B7) & 3) as usize])
        .collect();
    let ctg = [IndexContig {
        name: "c1".into(),
        seq: seq.clone(),
    }];
    let idx = VariantSplicedIndex::build(&ctg, &[], &[] as &[IndexTranscript]);
    let (cfg, empty) = (AlignConfig::default(), PackedRead2Bit::from_ascii(&[], &[]));

    // #206a: 5' insertion of 6 bp at read pos 22 (with 4-bp 3' soft-clip so banded full-read solver defers to 5' probe)
    let r_ins5 = [&seq[1006..1028], b"ACGTAC", &seq[1028..1146], b"NNNN"].concat();
    assert_eq!(r_ins5.len(), 150);
    let m_ins5 = align_pair_mates(
        &idx,
        &PackedRead2Bit::from_ascii(&r_ins5, &[b'I'; 150]),
        &empty,
        &cfg,
    )
    .0
    .unwrap();
    assert_eq!(
        (m_ins5.r_start, m_ins5.r_end, m_ins5.indel_delta),
        (0, 146, -6)
    );

    // #206b: 3' 12-bp deletion when m - r1 == 12 (read pos 138 in a 150 bp read)
    let r_del3 = [&seq[1000..1138], &seq[1150..1162]].concat();
    assert_eq!(r_del3.len(), 150);
    let m_del3 = align_pair_mates(
        &idx,
        &PackedRead2Bit::from_ascii(&r_del3, &[b'I'; 150]),
        &empty,
        &cfg,
    )
    .0
    .unwrap();
    assert_eq!(
        (m_del3.r_start, m_del3.r_end, m_del3.indel_delta),
        (0, 150, 12)
    );
}

#[test]
fn spliced_terminal_overhang_bridge_threshold_and_best_shift() {
    use pulsar_core::aligner::{
        AlignConfig, IndexContig, IndexTranscript, VariantSplicedIndex, align_pair_mates,
    };
    use pulsar_core::seq::mix64;

    let mut seq: Vec<u8> = (0..1_600u64)
        .map(|i| b"ACGT"[(mix64(i ^ 0x517C_C1B7) & 3) as usize])
        .collect();
    (seq[350], seq[351], seq[598], seq[599]) = (b'G', b'T', b'A', b'G');
    let ctg = [IndexContig {
        name: "c1".into(),
        seq: seq.clone(),
    }];
    let idx = VariantSplicedIndex::build(&ctg, &[], &[] as &[IndexTranscript]);
    let (cfg, empty) = (AlignConfig::default(), PackedRead2Bit::from_ascii(&[], &[]));

    // #207: 4-bp random terminal overhang on a de novo spliced read is NOT bridged into a false indel,
    // while a 12-bp terminal overhang with a real 2-bp deletion IS bridged.
    let r_overhang = [b"TTTT".as_slice(), &seq[280..350], &seq[600..676]].concat();
    let m_overhang = align_pair_mates(
        &idx,
        &PackedRead2Bit::from_ascii(&r_overhang, &[b'I'; 150]),
        &empty,
        &cfg,
    )
    .0
    .unwrap();
    assert_eq!(
        (
            m_overhang.junc_cnt,
            m_overhang.indel_delta,
            m_overhang.r_start
        ),
        (1, 0, 4)
    );

    let r_bridged = [&seq[268..280], &seq[282..350], &seq[600..670]].concat();
    let m_bridged = align_pair_mates(
        &idx,
        &PackedRead2Bit::from_ascii(&r_bridged, &[b'I'; 150]),
        &empty,
        &cfg,
    )
    .0
    .unwrap();
    assert_eq!(
        (m_bridged.junc_cnt, m_bridged.indel_delta, m_bridged.r_start),
        (1, 2, 0)
    );
}

/// H11 PE250 `CTRL_04:R9726234` (R1): its first 192-bp tile is rescued onto the annotated junction
/// with a 10-bp deletion already in span 0. The splice-indel bridge assumed an ungapped span 0, put
/// the junction at read position 197 of a 192-bp tile and indexed past the error bitplane (panic).
/// Reference: `GRCh38` `chr1:32,669,101-32,669,700`; exons from GENCODE v46 `ENST00000414241`.
#[test]
fn tiled_250bp_read_with_deletion_before_annotated_junction_does_not_panic() {
    use pulsar_core::aligner::{AlignConfig, IndexContig, IndexTranscript, VariantSplicedIndex};
    use pulsar_core::realign::align_tiled_short_read;
    use pulsar_core::splicing::SpliceStrand;

    let seq = [
        "GGGTCAGTTGCTGATGATCAGAAACTTATGATGTGAGTAGAATCCATTCAGAGTTTCTAAATATCTTGTCTAAGTTTTATGTTTAGTCAC",
        "CATTTCAAGGTTTTTTTCCTTTGTTTTTTTTTCACTGAAGTTGGGATACTCGTTCAAACAATACTTCCAAACCAAGCCACTCAGTTGATG",
        "CTCACACTGCTGAAGTGAACTGCCTTTCTTTCAATCCTTATAGTGAGTTCATTCTTGCCACAGGATCAGCTGACAAGGTCAGTTTCGTTT",
        "ATTTTAATAGAAAACATAATTTCTCTAGGTTTTTTTGAATTGCAGAGATATTTTACTTACAGTATTTTTTTTTTCTTAAAAAATTGATTA",
        "CTCTTGCTTTTCTTTTTGTACATAGACTGTTGCCTTGTGGGATCTGAGAAATCTGAAACTTAAGTTGCATTCCTTTGAGTCACATAAGGA",
        "TGAAATATTCCAGGTAAGAGAAACTAATGCTACTATTTTGTTTGTTTTAAGAAAAACCTGCTGGGCGCGGTCGCTCACGCCTGTAATCCC",
        "AGCACTTTGGGAGGCTGAAGCGGGCGGATCACAAGGTCAGGAGATCGAGACCATCCTGGC",
    ]
    .concat();
    let read = [
        "ACAGTCTTGTCAGCAGATCCTGTGGCAAGAATGAACTCACTATAAGGATTGAAAGAGAGGCAGCAGTGTGAGCGTCGCTTCAGCAGTGTG",
        "AGCGTCAACTGAATGGCTTGGTTTGGAAGCACTGTGTGAACAAGTACCCCAAATCATAAGTTTCTGATCACCAGCAACTGACCCAAACAG",
        "AGACTCATGGAGCAGATGCCAGGAAACATCTACTACTGCTGTATGCCCTGTAAACACGGTCTTCACATCC",
    ]
    .concat();
    let qual = [
        "@@A??@7@A@D3A@DC?<?ED>FFFFFEDFDC=A=@ADE8DDH@AFGE8FIEEE>@AGA<EIFIFA?8:>CGE;<=/ACB?F2AEDH:GG",
        "FEHHIGE@GGD5?GIIIG@@:C@;;<:=DB9@II:>IEDC<;CDBDHC<GFA/-,=GEGH=9@:=E@@FHDF>HH;C0<BFF#;DEE<?=",
        "CHDFHDF@DD?9;##87<>DFHFCEB>:BAAB7#/>C;DADDD>E=:#)7.<7<(>$:=;#<B,;=:>?3",
    ]
    .concat();
    let ctg = IndexContig {
        name: "w1".into(),
        seq: seq.into_bytes(),
    };
    let tx = IndexTranscript {
        chrom_id: 0,
        strand: SpliceStrand::Forward,
        exons: vec![(130, 257), (385, 463)],
    };
    let idx = VariantSplicedIndex::build(&[ctg], &[], &[tx]);
    let aln = align_tiled_short_read(
        &idx,
        read.as_bytes(),
        qual.as_bytes(),
        &AlignConfig::default(),
    );
    // The read belongs to chr6 (truth); here it may stay unmapped, but it must not panic.
    assert!(aln.is_none_or(|m| m.r_end_u16() <= 250));
}

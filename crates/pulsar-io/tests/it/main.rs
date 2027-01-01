mod record_invariants;
#[path = "../support/mod.rs"]
mod support;

use std::fs;
use std::path::Path;

use pulsar_core::aligner::{MAX_MATE_JUNCS, MAX_MATE_SPANS, MateAlignment};
use pulsar_core::realign::RealignTier;
use pulsar_core::seq::PackedRead2Bit;
use pulsar_core::splicing::{
    AlignedSpan, CandidateJunction, DEFAULT_JACCARD_PSEUDOCOUNT, SpliceStrand, SpliceTensorConfig,
    SpliceTensorShard, compute_fraser2_jaccard, reduce_splice_shards,
};
use pulsar_io::bam_min::{StreamingBamWriter, read_bam_fragments, write_paired_bam_file};
use pulsar_io::cram::{
    CRAM_FILE_DEF, decode_read_diff, encode_read_diff, read_cram_fragments,
    read_cram_to_observations, write_paired_cram_file,
};
use pulsar_io::fasta::{FastaContig, read_fasta};
use pulsar_io::fastq::{FastqPair, read_fastq_pairs};
use pulsar_io::ga4gh::{
    RecordStyle, append_paired_sam_records_with_style, build_mate_cigar, extract_rg_id,
    format_sam_header_with_rg_and_cl,
};
use pulsar_io::gtf::read_gtf_transcripts;
use pulsar_io::vcf::read_vcf_variants;

#[test]
fn parses_real_rnavar_fasta_gtf_vcf_fastq_and_star_bam() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../data/raw/rnavar");
    if !support::data_or_skip(
        "parses_real_rnavar_fasta_gtf_vcf_fastq_and_star_bam",
        &root,
        &[""],
    ) {
        return;
    }

    let contigs = read_fasta(&root.join("genome.fasta")).unwrap_or_default();
    assert_eq!(contigs.len(), 1);
    assert_eq!(contigs[0].name, "chr22");
    assert_eq!(contigs[0].seq.len(), 40_001);

    let txs = read_gtf_transcripts(&root.join("genome.gtf")).unwrap_or_default();
    assert!(txs.len() >= 2);

    let vcf = read_vcf_variants(&root.join("dbsnp_146.hg38.vcf.gz"));
    assert!(vcf.is_ok());
    let vcf_set = vcf.unwrap_or_default();
    let snps = vcf_set.snps_by_chrom.get("chr22");
    assert!(snps.is_some_and(|v| v.len() > 100));

    let pairs = read_fastq_pairs(
        &root.join("test_rnaseq_1.fastq.gz"),
        &root.join("test_rnaseq_2.fastq.gz"),
        None,
    )
    .unwrap_or_default();
    assert!(pairs.len() > 4_000);
    assert_eq!(pairs[0].r1.len, 97);
    assert!(pairs.iter().any(|p| p.r1.len == 151));

    let bam = read_bam_fragments(&root.join("test.rna.paired_end.sorted.bam"), 20);
    assert!(bam.is_ok());
    let summary = bam.unwrap_or_default();
    assert_eq!(summary.primary_records, 7_042);
    assert!(summary.fragments.len() > 3_000);
}

#[test]
fn parses_real_fraser_clinical_bams_despite_trailing_tab_header() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../data/raw/fraser");
    if !support::data_or_skip(
        "parses_real_fraser_clinical_bams_despite_trailing_tab_header",
        &root,
        &["sample1.bam"],
    ) {
        return;
    }
    let bam_path = root.join("sample1.bam");
    let summary = read_bam_fragments(&bam_path, 2).unwrap_or_default();
    assert!(summary.primary_records > 700);
    assert!(summary.ref_names.iter().any(|n| n == "chr3" || n == "3"));

    let mut shard = SpliceTensorShard::new(SpliceTensorConfig::default());
    for f in &summary.fragments {
        shard.observe_fragment(f);
    }
    let tensor = reduce_splice_shards([shard]);
    let rows = compute_fraser2_jaccard(&tensor, DEFAULT_JACCARD_PSEUDOCOUNT);
    assert!(rows.len() >= 5);
}

fn build_test_mate_alignments() -> Vec<(Option<MateAlignment>, Option<MateAlignment>)> {
    let mut spans1 = [AlignedSpan::new(0, 0, 0); MAX_MATE_SPANS];
    spans1[0] = AlignedSpan::new(100, 120, 20);
    spans1[1] = AlignedSpan::new(300, 320, 20);
    let mut juncs1 = [CandidateJunction::new(0, 0, 0, 0, SpliceStrand::Unknown); MAX_MATE_JUNCS];
    juncs1[0] = CandidateJunction::new(120, 300, 20, 20, SpliceStrand::Forward);
    let m1 = MateAlignment {
        hp: 1,
        ps: 7,
        span_cnt: 2,
        spans: spans1,
        junc_cnt: 1,
        junctions: juncs1,
        ..MateAlignment::single_span(
            (0, false, RealignTier::Tier0HammingVcf),
            (1, 0, 1, 0),
            (0, 40),
            spans1[0],
        )
    };
    let mut spans2 = [AlignedSpan::new(0, 0, 0); MAX_MATE_SPANS];
    spans2[0] = AlignedSpan::new(340, 376, 36);
    let m2 = MateAlignment {
        is_rc: true,
        nh: 2,
        edit_distance: 2,
        core_edits: 2,
        alt_matches: 0,
        hp: 0,
        ps: 0,
        soft_clipped: 2,
        r_start: 2,
        indel_r_pos: 18,
        indel_delta: 2,
        tier: RealignTier::Tier1AMicroWfa,
        span_cnt: 1,
        spans: spans2,
        junc_cnt: 0,
        junctions: [CandidateJunction::new(0, 0, 0, 0, SpliceStrand::Unknown); MAX_MATE_JUNCS],
        ..m1
    };
    let mut spans3 = [AlignedSpan::new(0, 0, 0); MAX_MATE_SPANS];
    spans3[0] = AlignedSpan::new(500, 543, 40);
    let m3 = MateAlignment {
        hp: 2,
        ps: 7,
        indel_r_pos: 20,
        indel_delta: 3,
        is_rc: false,
        r_start: 0,
        soft_clipped: 0,
        spans: spans3,
        ..m2
    };
    vec![(Some(m1), Some(m2)), (Some(m3), None)]
}

#[test]
fn parallel_bgzf_bam_writer_and_reader_roundtrip_spliced_indel_and_phased_mates() {
    use pulsar_core::splicing::HaplotypeTag::{AltH1, RefH2};

    let tmp = std::env::temp_dir().join(format!("pulsar_bam_rt_{}.bam", std::process::id()));
    let contigs = vec![FastaContig {
        name: "chr1".to_owned(),
        seq: b"ACGT".repeat(1_000),
    }];
    let q1: Vec<u8> = (0..40u8).map(|i| 33 + 10 + (i % 30)).collect();
    let q2: Vec<u8> = (0..40u8).map(|i| 33 + 5 + (i % 30)).collect();
    let r1 = PackedRead2Bit::from_ascii(b"ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT", &q1);
    let r2 = PackedRead2Bit::from_ascii(b"TGCATGCATGCATGCATGCATGCATGCATGCATGCATGCA", &q2);
    let pairs = vec![
        FastqPair {
            id: "frag_spliced_indel".to_owned(),
            r1,
            r2,
            q1: q1.clone(),
            q2: q2.clone(),
            long_seqs: None,
        },
        FastqPair {
            id: "frag_del_unmapped".to_owned(),
            r1,
            r2,
            q1,
            q2,
            long_seqs: None,
        },
    ];
    let mates = build_test_mate_alignments();
    assert!(write_paired_bam_file(&tmp, &contigs, &pairs, &mates).is_ok());
    let raw = fs::read(&tmp).unwrap_or_default();
    assert!(raw.len() > 28 && &raw[raw.len() - 28..raw.len() - 24] == b"\x1f\x8b\x08\x04");
    let parsed = read_bam_fragments(&tmp, 0).unwrap_or_default();
    let _ = fs::remove_file(&tmp);
    assert_eq!((parsed.primary_records, parsed.fragments.len()), (3, 2));
    assert!(parsed.fragments.iter().any(|f| {
        f.haplotype == AltH1
            && f.junctions
                .first()
                .is_some_and(|j| j.strand == SpliceStrand::Forward)
    }));
    assert!(
        parsed
            .fragments
            .iter()
            .any(|f| f.haplotype == RefH2 && f.junctions.is_empty())
    );
    let mut stream_w =
        StreamingBamWriter::create(&tmp, &contigs, None).expect("create streaming BAM");
    assert!(stream_w.write_chunk(&pairs[..1], &mates[..1]).is_ok());
    assert!(stream_w.write_chunk(&pairs[1..], &mates[1..]).is_ok());
    assert!(stream_w.finish().is_ok());
    let streamed = read_bam_fragments(&tmp, 0).unwrap_or_default();
    let _ = fs::remove_file(&tmp);
    assert_eq!((streamed.primary_records, streamed.fragments.len()), (3, 2));
    verify_cram_roundtrip(&contigs, &pairs, &mates);
}

fn verify_cram_roundtrip(
    contigs: &[FastaContig],
    pairs: &[FastqPair],
    mates: &[(Option<MateAlignment>, Option<MateAlignment>)],
) {
    let cram_tmp = std::env::temp_dir().join(format!("pulsar_cram_rt_{}.pcrm", std::process::id()));
    assert!(write_paired_cram_file(&cram_tmp, contigs, pairs, mates).is_ok());
    assert!(
        fs::read(&cram_tmp)
            .unwrap_or_default()
            .starts_with(&CRAM_FILE_DEF)
    );
    let cram_parsed = read_cram_to_observations(&cram_tmp, contigs).unwrap_or_default();
    let _ = fs::remove_file(&cram_tmp);
    assert_eq!(
        (cram_parsed.primary_records, cram_parsed.fragments.len()),
        (3, 2)
    );
    assert!(
        cram_parsed
            .fragments
            .iter()
            .any(|f| f.haplotype == pulsar_core::splicing::HaplotypeTag::RefH2)
    );
    assert_eq!(
        cram_parsed.frag_loci_by_qname.get("frag_spliced_indel"),
        Some(&(0, 100, 376))
    );
    assert_eq!(
        cram_parsed.frag_loci_by_qname.get("frag_del_unmapped"),
        Some(&(0, 500, 543))
    );
    // #226: mate with deletion (indel_delta = 3 at indel_r_pos = 20) where all bases match shifted ref
    let del_mate = mates[1].0.as_ref();
    let del_seq = [&contigs[0].seq[500..520], &contigs[0].seq[523..543]].concat();
    let del_qual = vec![b'I'; 40];
    let del_r1 = PackedRead2Bit::from_ascii(&del_seq, &del_qual);
    let mut diff_buf = Vec::new();
    encode_read_diff(&mut diff_buf, contigs, (&del_r1, &del_qual), del_mate);
    assert_eq!(diff_buf, vec![1, 40, 0]);
    let obs_del = pulsar_core::splicing::FragmentObservation {
        chrom_id: 0,
        haplotype: pulsar_core::splicing::HaplotypeTag::RefH2,
        spans: del_mate.map(|m| vec![m.spans[0]]).unwrap_or_default(),
        junctions: Vec::new(),
    };
    let mut cur = 0usize;
    let dec = decode_read_diff(
        &diff_buf,
        &mut cur,
        contigs,
        Some(&(obs_del, (0, [(20, 3), (0, 0)]))),
    );
    assert_eq!(dec, Some((del_seq.clone(), del_qual.clone())));
    let mut unmapped_buf = Vec::new();
    encode_read_diff(&mut unmapped_buf, contigs, (&del_r1, &del_qual), None);
    let mut cur_u = 0usize;
    assert_eq!(
        decode_read_diff(&unmapped_buf, &mut cur_u, contigs, None),
        Some((del_seq, del_qual))
    );
}

#[test]
fn long_fastq_reader_parses_single_end_records() -> std::io::Result<()> {
    let fq_tmp = std::env::temp_dir().join(format!("pulsar_long_{}.fastq", std::process::id()));
    let long_seq = b"ACGT".repeat(250);
    let long_qual = vec![b'I'; 1_000];
    let fq_body = format!(
        "@long_read_1/1 extra\n{}\n+\n{}\n",
        String::from_utf8_lossy(&long_seq),
        String::from_utf8_lossy(&long_qual)
    );
    fs::write(&fq_tmp, fq_body)?;
    let long_recs =
        pulsar_io::fastq::read_long_fastq(&fq_tmp, Some(10)).map_err(std::io::Error::other)?;
    let _ = fs::remove_file(&fq_tmp);
    assert_eq!(long_recs.len(), 1);
    assert_eq!(long_recs[0].id, "long_read_1");
    assert_eq!(long_recs[0].seq.len(), 1_000);
    Ok(())
}

#[test]
fn streamed_long_fastq_chunks_match_the_whole_file_and_surface_errors() -> std::io::Result<()> {
    use pulsar_io::{error::IoError, fastq};
    use std::fmt::Write as _;
    let fq = std::env::temp_dir().join(format!("pulsar_long_stream_{}.fastq", std::process::id()));
    let mut body = String::new();
    for i in 0..7 {
        let _ = writeln!(
            body,
            "@r{i}\n{}\n+\n{}",
            "ACGU".repeat(i + 1),
            "I".repeat(4 * i + 4)
        );
    }
    fs::write(&fq, &body)?;
    let whole = fastq::read_long_fastq(&fq, None).map_err(std::io::Error::other)?;
    let mut sizes = Vec::new();
    let mut streamed = Vec::new();
    fastq::stream_long_fastq(&fq, 3, |c| -> Result<(), IoError> {
        sizes.push(c.len());
        streamed.extend(c);
        Ok(())
    })
    .map_err(std::io::Error::other)?;
    assert_eq!(sizes, [3, 3, 1]);
    let ids = |v: &[fastq::LongFastqRecord]| {
        v.iter()
            .map(|r| (r.id.clone(), r.seq.clone(), r.qual.clone()))
            .collect::<Vec<_>>()
    };
    assert_eq!(ids(&streamed), ids(&whole));
    fs::write(&fq, format!("{body}@bad\nACGT\n+\nII\n"))?;
    let mut n = 0;
    let res = fastq::stream_long_fastq(&fq, 3, |c| -> Result<(), IoError> {
        n += c.len();
        Ok(())
    });
    let _ = fs::remove_file(&fq);
    assert!(
        res.is_err() && n == 6,
        "truncated record must fail after the full chunks: {n}"
    );
    Ok(())
}

#[test]
fn offline_vcf_gt_mnp_and_gtf_par_transcript_tests() -> std::io::Result<()> {
    let tmp = std::env::temp_dir().join(format!("pulsar_unit_{}.tmp", std::process::id()));
    let vcf_body = "\
##fileformat=VCFv4.3
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
chr1\t10\t.\tA\tG\t60\tPASS\t.\tGT\t0/0
chr1\t20\t.\tC\tT\t60\tPASS\t.\tGT\t./.
chr1\t30\t.\tG\tA\t60\tPASS\t.\tGT:PS\t0|1:7
chr1\t40\t.\tT\t*,C\t60\tPASS\t.\tGT\t1/2
chr1\t45\t.\tG\tA,*\t60\tPASS\t.\tGT\t0/2
chr1\t48\t.\tC\tG\t10\tLowQual\t.\tGT\t0/1
chr1\t49\t.\tA\tG\t60\tRNA_EDIT\t.\tGT\t0/1
chr1\t50\t.\tACG\tATG\t60\t.\t.\tGT:PS\t1|0:11
chr1\t60\t.\tACG\tA\t60\tPASS\t.\tGT\t0/1
chr1\t70\t.\tAT\tA,GT\t60\tPASS\t.
chr1\t80\t.\tAT\tA,CT\t60\tPASS\t.\tGT\t1/2
chr1\t90\t.\tA\tC,G\t60\tPASS\t.\tGT\t1|2
chr1\t95\t.\tA\tC\t60\tPASS\t.\tGT\t1|1
chr1\t100\t.\tA\t*,G\t60\tPASS\t.\tDP\t1
";
    fs::write(&tmp, vcf_body)?;
    let vset = read_vcf_variants(&tmp).map_err(std::io::Error::other)?;
    let _ = fs::remove_file(&tmp);
    assert_eq!(
        vset.snps_by_chrom.get("chr1").cloned().unwrap_or_default(),
        vec![
            (19, b'C', b'T'), // `./.`: no genotype, an ungenotyped site
            (29, b'G', b'a'),
            (39, b'T', b'C'),
            (50, b'C', b'T'),
            (69, b'A', b'G'),
            (79, b'A', b'C'),
            (89, b'A', b'C'),
            (89, b'A', b'g'),
            (94, b'A', b'C'),
            (99, b'A', b'G'), // no `GT`
        ]
    );
    assert_eq!(vset.ungenotyped_by_chrom["chr1"], [19, 69, 99]);
    assert_eq!(
        (
            vset.hom_alt_by_chrom.get("chr1"),
            vset.unphased_het_by_chrom.get("chr1")
        ),
        (Some(&vec![94]), Some(&vec![19, 39, 69, 79, 99]))
    );
    assert_eq!(vset.phase_set_by_chrom["chr1"], vec![(29, 7), (50, 11)]);
    verify_gtf_par_transcripts(&tmp)
}

fn verify_gtf_par_transcripts(tmp: &Path) -> std::io::Result<()> {
    let gtf_body = "\
chrX\tENSEMBL\texon\t101\t200\t.\t+\t.\tgene_id \"ENSG001\"; transcript_id \"ENST_PAR1\";\n\
chrX\tENSEMBL\texon\t301\t400\t.\t+\t.\tgene_id \"ENSG001\"; transcript_id \"ENST_PAR1\";\n\
chrY\tENSEMBL\texon\t1001\t1100\t.\t+\t.\tgene_id \"ENSG001\"; transcript_id \"ENST_PAR1\";\n\
chrY\tENSEMBL\texon\t1301\t1400\t.\t+\t.\tgene_id \"ENSG001\"; transcript_id \"ENST_PAR1\";\n\
chrX\tENSEMBL\texon\t2001\t2100\t.\t-\t.\tgene_id \"ENSG001\"; transcript_id \"ENST_PAR1\";\n";
    fs::write(tmp, gtf_body)?;
    let txs = read_gtf_transcripts(tmp).map_err(std::io::Error::other)?;
    let _ = fs::remove_file(tmp);
    let ids: Vec<_> = txs.iter().map(|t| (&*t.transcript_id, &*t.chrom)).collect();
    assert_eq!(ids.len(), 3);
    assert_eq!(
        (
            ids[0],
            ids[1],
            ids[2],
            txs[0].exons.len(),
            txs[2].exons.len()
        ),
        (
            ("ENST_PAR1", "chrX"),
            ("ENST_PAR1_chrX_-", "chrX"),
            ("ENST_PAR1_chrY", "chrY"),
            2,
            2
        )
    );
    Ok(())
}

#[test]
fn offline_fasta_and_fastq_validation_tests() -> std::io::Result<()> {
    let pid = std::process::id();
    let fa_tmp = std::env::temp_dir().join(format!("pulsar_bad_{pid}.fa"));
    fs::write(&fa_tmp, "ACGT\n>chr1\nACGT\n")?;
    assert!(read_fasta(&fa_tmp).is_err());
    fs::write(&fa_tmp, ">\nACGT\n")?;
    assert!(read_fasta(&fa_tmp).is_err());
    fs::write(&fa_tmp, "   \n\n")?;
    assert!(read_fasta(&fa_tmp).is_err());
    let _ = fs::remove_file(&fa_tmp);

    let r1_tmp = std::env::temp_dir().join(format!("pulsar_u1_{pid}.fq"));
    let r2_tmp = std::env::temp_dir().join(format!("pulsar_u2_{pid}.fq"));
    fs::write(&r1_tmp, "\n\n@readA/1\nACGT\n+\nIIII\n")?;
    fs::write(&r2_tmp, "\n@readA/2\nTGCA\n+\nIIII\n")?;
    let ok_pairs = read_fastq_pairs(&r1_tmp, &r2_tmp, None).map_err(std::io::Error::other)?;
    assert_eq!(ok_pairs.len(), 1);
    assert_eq!(ok_pairs[0].id, "readA");
    assert_eq!(
        pulsar_io::fastq::read_fastq_pairs_2bit(&r1_tmp, &r2_tmp, None)
            .map_err(std::io::Error::other)?
            .len(),
        1
    );

    fs::write(
        &r1_tmp,
        "@readA/1\nACGT\n+\nIIII\n@readB/1\nACGT\n+\nIIII\n",
    )?;
    fs::write(
        &r2_tmp,
        "@readB/2\nTGCA\n+\nIIII\n@readA/2\nTGCA\n+\nIIII\n",
    )?;
    assert!(pulsar_io::fastq::read_fastq_pairs_2bit(&r1_tmp, &r2_tmp, None).is_err());

    fs::write(&r1_tmp, "\n\n@readA/1\nACGT\n+\nIIII\n")?;
    fs::write(&r2_tmp, "@readB/2\nTGCA\n+\nIIII\n")?;
    assert!(read_fastq_pairs(&r1_tmp, &r2_tmp, None).is_err());

    fs::write(&r2_tmp, "@readA/2\nTGCA\n-\nIIII\n")?;
    assert!(read_fastq_pairs(&r1_tmp, &r2_tmp, None).is_err());

    fs::write(&r2_tmp, "@readA/2\nTGCA\n+\nIII\n")?;
    assert!(read_fastq_pairs(&r1_tmp, &r2_tmp, None).is_err());

    fs::write(&r2_tmp, "@readA/2\nTGCA\n+\nIII \n")?;
    assert!(read_fastq_pairs(&r1_tmp, &r2_tmp, None).is_err());

    fs::write(&r2_tmp, "@readA/2\nTGCA\n+\nIII\x7f\n")?;
    assert!(read_fastq_pairs(&r1_tmp, &r2_tmp, None).is_err());

    fs::write(&r1_tmp, "@\nACGT\n+\nIIII\n")?;
    fs::write(&r2_tmp, "@\nTGCA\n+\nIIII\n")?;
    assert!(read_fastq_pairs(&r1_tmp, &r2_tmp, None).is_err());
    assert!(pulsar_io::fastq::read_long_fastq(&r1_tmp, None).is_err());
    let _ = (fs::remove_file(&r1_tmp), fs::remove_file(&r2_tmp));
    verify_sam_header_rg_and_cl(&ok_pairs[0]);
    Ok(())
}

fn verify_sam_header_rg_and_cl(pair: &FastqPair) {
    let contigs = vec![FastaContig {
        name: "chr1".to_owned(),
        seq: b"ACGT".repeat(16),
    }];
    let rg = "@RG\\tID:rg01\\tSM:sampleA";
    let hdr = format_sam_header_with_rg_and_cl(&contigs, "0.1.0", Some(rg), Some("pulsar align"));
    assert_eq!(hdr.matches("@PG\tID:pulsar").count(), 1);
    assert!(hdr.contains("\tDS:ga4gh:SQ."));
    assert!(!hdr.contains("\tAN:ga4gh:SQ."));
    assert!(hdr.contains("@RG\tID:rg01\tSM:sampleA\n"));
    assert!(hdr.contains("@PG\tID:pulsar\tPN:pulsar\tVN:0.1.0\tCL:pulsar align\n"));
    assert_eq!(extract_rg_id(rg).as_deref(), Some("rg01"));
    let mates = build_test_mate_alignments();
    let mut sam_out = String::new();
    append_paired_sam_records_with_style(
        &mut sam_out,
        pair,
        (mates[1].0.as_ref(), mates[1].1.as_ref()),
        &["chr1"],
        &RecordStyle::new(Some("ID:rg01"), None),
    );
    assert_eq!(sam_out.matches("\tRG:Z:rg01").count(), 2);
}

#[test]
fn bam_reader_compacts_sq_indices_above_255_and_records_qnames() -> std::io::Result<()> {
    let bam_p = std::env::temp_dir().join(format!("pulsar_sq300_{}.bam", std::process::id()));
    let mut raw = Vec::from(&b"BAM\x01\x00\x00\x00\x00"[..]);
    raw.extend_from_slice(&305u32.to_le_bytes());
    for i in 0..305u32 {
        let name = format!("contig_{i}\0");
        let n_len = u32::try_from(name.len()).unwrap_or(0);
        raw.extend_from_slice(&n_len.to_le_bytes());
        raw.extend_from_slice(name.as_bytes());
        raw.extend_from_slice(&1000u32.to_le_bytes());
    }
    let qname = b"frag_on_sq300\0";
    let q_len = u32::try_from(qname.len()).unwrap_or(0);
    let bsz = 32 + q_len + 4;
    for &(tid, l_seq) in &[(255i32, 0i32), (300i32, 0i32), (300i32, 100i32)] {
        raw.extend_from_slice(&bsz.to_le_bytes());
        raw.extend_from_slice(&tid.to_le_bytes());
        raw.extend_from_slice(&100i32.to_le_bytes());
        raw.extend_from_slice(&q_len.to_le_bytes());
        raw.extend_from_slice(&1u32.to_le_bytes());
        raw.extend_from_slice(&l_seq.to_le_bytes());
        raw.extend_from_slice(&(-1i32).to_le_bytes());
        raw.extend_from_slice(&(-1i32).to_le_bytes());
        raw.extend_from_slice(&0i32.to_le_bytes());
        raw.extend_from_slice(qname);
        raw.extend_from_slice(&(50u32 << 4).to_le_bytes());
    }
    let mut file_bytes = pulsar_io::bam_min::compress_bgzf_block(&raw)?;
    file_bytes.extend_from_slice(&pulsar_io::bam_min::BGZF_EOF);
    fs::write(&bam_p, file_bytes)?;
    let s = read_bam_fragments(&bam_p, 0).map_err(std::io::Error::other)?;
    let _ = fs::remove_file(&bam_p);
    assert_eq!(s.primary_records, 2);
    assert_eq!(
        s.ref_names,
        vec!["contig_255".to_owned(), "contig_300".to_owned()]
    );
    assert_eq!(s.fragments.len(), 2);
    assert!(s.fragments.iter().all(|f| f.chrom_id < u8::MAX));
    Ok(())
}

#[test]
fn spliced_and_two_indel_cigar_strings_are_exact() {
    let meta = (0, false, RealignTier::Tier1AMicroWfa);
    let mut m2 = MateAlignment::single_span(
        meta,
        (2, 8, 0, 0),
        (0, 150),
        AlignedSpan::new(1000, 1152, 150),
    );
    (m2.indel_r_pos, m2.indel_delta) = (45, -3);
    m2.set_extra_indel(105, 5);
    assert_eq!(build_mate_cigar(&m2, 150), "45M3I57M5D45M");

    let mut sp =
        MateAlignment::single_span(meta, (1, 4, 0, 0), (0, 150), AlignedSpan::new(286, 350, 64));
    (sp.span_cnt, sp.junc_cnt, sp.spans[1]) = (2, 1, AlignedSpan::new(600, 690, 90));
    (sp.indel_r_pos, sp.indel_delta) = (25, 4);
    assert_eq!(build_mate_cigar(&sp, 150), "25M4D35M250N90M");

    // #168: 56M5D4M250N90M decoded with max_indel_bridge=2 bridges <=20bp D and preserves left_anchor == 60
    let mut sp5d =
        MateAlignment::single_span(meta, (1, 5, 0, 0), (0, 150), AlignedSpan::new(100, 165, 60));
    (sp5d.span_cnt, sp5d.junc_cnt, sp5d.spans[1]) = (2, 1, AlignedSpan::new(415, 505, 90));
    sp5d.junctions[0] = CandidateJunction::new(165, 415, 60, 90, SpliceStrand::Forward);
    (sp5d.indel_r_pos, sp5d.indel_delta) = (56, 5);
    assert_eq!(build_mate_cigar(&sp5d, 150), "56M5D4M250N90M");
    let bam_p = std::env::temp_dir().join(format!("pulsar_bridge20_{}.bam", std::process::id()));
    let contigs = vec![FastaContig {
        name: "chr1".to_owned(),
        seq: b"ACGT".repeat(250),
    }];
    let q = vec![b'I'; 150];
    let r = PackedRead2Bit::from_ascii(&b"ACGTACGTAC".repeat(15), &q);
    let pairs = vec![FastqPair {
        id: "r_56M5D4M250N90M".to_owned(),
        r1: r,
        r2: r,
        q1: q.clone(),
        q2: q,
        long_seqs: None,
    }];
    assert!(write_paired_bam_file(&bam_p, &contigs, &pairs, &[(Some(sp5d), None)]).is_ok());
    let s2 = read_bam_fragments(&bam_p, 2).unwrap_or_default();
    let _ = fs::remove_file(&bam_p);
    assert_eq!(s2.fragments.len(), 1);
    assert_eq!(s2.fragments[0].junctions.len(), 1);
    assert_eq!(s2.fragments[0].junctions[0].left_anchor, 60);
}

#[test]
fn cram_roundtrip_eof_two_indels_and_rg() {
    let cram_p = std::env::temp_dir().join(format!("t{}.cram", std::process::id()));
    let bam_p = std::env::temp_dir().join(format!("t{}.bam", std::process::id()));
    let seq = b"ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT".repeat(10);
    let contigs = vec![FastaContig {
        name: "chr1".into(),
        seq: seq.clone(),
    }];
    let r2_seq = [&seq[100..110], b"TT", &seq[110..125], &seq[127..140]].concat();
    let r1 = PackedRead2Bit::from_ascii(&seq[20..60], &[b'I'; 40]);
    let r2 = PackedRead2Bit::from_ascii(&r2_seq, &[b'I'; 40]);
    let (meta, sp) = ((0, false, RealignTier::Tier0HammingVcf), AlignedSpan::new);
    let m1 = MateAlignment::single_span(meta, (0, 0, 1, 0), (0, 40), sp(20, 60, 40));
    let mut m2 = MateAlignment::single_span(meta, (0, 0, 0, 0), (0, 40), sp(100, 140, 38));
    m2.push_indel_u16(10, -2);
    m2.push_indel_u16(27, 2);
    let pairs: Vec<_> = (0..16)
        .map(|i| FastqPair {
            id: format!("q{i}"),
            r1,
            r2,
            q1: vec![b'I'; 40],
            q2: vec![b'I'; 40],
            long_seqs: None,
        })
        .collect();
    let mates: Vec<_> = (0..16).map(|_| (Some(m1), Some(m2))).collect();
    let rg_cl = Some((Some("@RG\tID:rg1\tSM:s1"), Some("pulsar align")));
    assert!(
        pulsar_io::cram::write_paired_cram_file_with_rg_and_cl(
            &cram_p, &contigs, &pairs, &mates, rg_cl
        )
        .is_ok()
    );
    assert!(write_paired_bam_file(&bam_p, &contigs, &pairs, &mates).is_ok());
    let raw = fs::read(&cram_p).unwrap_or_default();
    let bam_raw = fs::read(&bam_p).unwrap_or_default();
    let _ = fs::remove_file(&bam_p);
    let s = read_cram_fragments(&cram_p, &contigs).unwrap_or_default();
    let _ = fs::write(&cram_p, &raw[..raw.len() - 4]);
    let truncated_err = read_cram_fragments(&cram_p, &contigs).is_err();
    let _ = fs::remove_file(&cram_p);
    assert!(
        raw.starts_with(&CRAM_FILE_DEF)
            && raw.len() < bam_raw.len()
            && s.primary_records == 32
            && truncated_err
            && decode_read_diff(&[1, 40, 2], &mut 0, &contigs, None).is_none()
    );
}

/// A file without one readable row is no VCF; single bad rows, such as a cut last one, are counted.
#[test]
fn vcf_without_a_readable_row_is_an_error() {
    let hdr = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
    let good = "1\t9\t.\tA\tC\t.\tPASS\t.\n";
    let p = std::env::temp_dir().join(format!("pulsar_bad_{}.vcf", std::process::id()));
    for (rows, malformed) in [
        (String::new(), None),
        (format!("{hdr}1 9 . A C . PASS .\n"), None),
        (format!("{hdr}1\tx9\t.\tA\tC\t.\tPASS\t.\n"), None),
        (format!("{hdr}{good}1\t12\t.\tA"), Some(1)),
        (hdr.to_owned(), Some(0)),
        (good.to_owned(), Some(0)),
        (good.replace("\t9", "\t0"), Some(0)), // the telomere
    ] {
        fs::write(&p, &rows).unwrap();
        let got = read_vcf_variants(&p).ok().map(|s| s.malformed_rows);
        assert_eq!(got, malformed, "{rows:?}");
    }
    fs::remove_file(&p).unwrap();
}

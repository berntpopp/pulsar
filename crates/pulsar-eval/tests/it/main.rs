//! Integration and unit tests for `pulsar-eval` (`cohort_screen`, `h9_*`, `short_align`).

mod binning;
mod dense_index;
mod probe;
mod realign_cascade;

use pulsar_core::aligner::{
    AlignConfig, FragmentLocus, IndexContig, IndexSnp, PairedStreamState, VariantSplicedIndex,
};
use pulsar_core::phasing::{DiscoveredRnaVariant, NativePhasingReport, VariantClass};
use pulsar_core::seq::{PackedRead2Bit, mix64};
use pulsar_core::splicing::{
    Fraser2JaccardRow, Fraser2OutlierConfig, PackedJunctionKey, SpliceStrand,
};
use pulsar_eval::cohort_screen::{
    compute_junction_set_comparison, exact_beta_binomial_two_sided_p, intron_jaccard_denom,
    recompute_cohort_beta_binomial,
};
use pulsar_eval::h9_cohort::discover_pe_cohort_samples;
use pulsar_eval::h9_giab::{
    GiabVariantMetrics, HappySummaryMetrics, WhatshapCompareMetrics, evaluate_against_giab_truth,
    format_callable_bed, run_happy_vcfeval, write_hg002_artifacts,
};
use pulsar_eval::h9_shard::load_cached_pe_sample;
use pulsar_eval::long_read::count_differential_junctions;
use pulsar_eval::phasing_eval::compute_locus_agreement;
use pulsar_eval::real_data::{CustomGenomeBenchSpec, align_pairs, run_custom_genome_benchmark};
use pulsar_eval::{load_or_build_spliced_index, open_sam_writer};
use pulsar_io::fasta::FastaContig;
use rustc_hash::{FxHashMap, FxHashSet};

#[expect(clippy::expect_used, reason = "test helper with constant input")]
fn jkey(chrom_id: u8, donor: u32, acceptor: u32, strand: SpliceStrand) -> PackedJunctionKey {
    PackedJunctionKey::new(chrom_id, donor, acceptor, strand).expect("valid junction")
}

fn mk_row(key: PackedJunctionKey, split: u32, u_d: u32, u_a: u32) -> Fraser2JaccardRow {
    let jaccard = (f64::from(split) + 1.0) / (f64::from(split + u_d + u_a) + 2.0);
    Fraser2JaccardRow {
        key,
        split_count: split,
        ambiguous_split: 0,
        h1_alt_count: 0,
        h2_ref_count: 0,
        donor_split_sum: split,
        acceptor_split_sum: split,
        unsplit_donor: u_d,
        unsplit_acceptor: u_a,
        jaccard,
    }
}

#[test]
fn cohort_screen_separates_strands_and_binary_searches_relaxed_junctions() {
    let k_fwd = jkey(0, 1_000, 2_000, SpliceStrand::Forward);
    let k_other = jkey(0, 1_500, 2_500, SpliceStrand::Reverse);
    let k_unk = jkey(0, 1_000, 1_800, SpliceStrand::Unknown);
    // Samples 0..11 express Forward junction at donor 1000; Sample 11 expresses Unknown-strand cryptic junction at donor 1000.
    // Sample 12 only expresses a junction at donor 1500 and must not borrow donor coverage into 1000.
    let mut cohort_rows: Vec<Vec<Fraser2JaccardRow>> =
        (0..11).map(|_| vec![mk_row(k_fwd, 48, 2, 2)]).collect();
    cohort_rows.push(vec![mk_row(k_unk, 45, 3, 2)]);
    cohort_rows.push(vec![mk_row(k_other, 40, 2, 2)]);
    let (uniq, outliers) =
        recompute_cohort_beta_binomial(&cohort_rows, &Fraser2OutlierConfig::default());
    assert_eq!(uniq, 3);
    assert!(
        outliers
            .iter()
            .any(|o| o.sample_idx == 11 && o.row.key == k_unk && o.delta_jaccard > 0.5)
    );
    assert!(
        !outliers
            .iter()
            .any(|o| o.sample_idx == 12 && o.row.key == k_fwd)
    );

    let mut p_set = FxHashSet::default();
    p_set.insert((0u8, 1_003u32, 1_998u32));
    let mut o_set = FxHashSet::default();
    o_set.insert((0u8, 1_000u32, 2_000u32));
    o_set.insert((0u8, 1_005u32, 2_000u32));
    let cmp = compute_junction_set_comparison(&p_set, &o_set);
    assert_eq!(cmp.exact_junction_matches, 0);
    assert_eq!(cmp.relaxed_tol10bp_matches, 1);
    assert_eq!(cmp.relaxed_tol10bp_recalled, 1);
    assert!(cmp.relaxed_tol10bp_recall <= 1.0);
}

#[test]
fn write_hg002_artifacts_writes_callable_bed_independent_of_called_variants() {
    let tmp_dir =
        std::env::temp_dir().join(format!("pulsar_hg002_bed_test_{}", std::process::id()));
    let contig_names = vec!["chr22".to_owned()];
    let contigs = vec![("chr22".to_owned(), 50_818_468usize)];
    let callable_dp4 = vec![(0u8, 1_000u32, 2_000u32), (0u8, 5_000u32, 6_500u32)];
    let expected_bed = format_callable_bed(&callable_dp4, &contig_names);

    let ph_empty = NativePhasingReport::default();
    let (_, bed_path_empty) = write_hg002_artifacts(&tmp_dir, &contigs, &ph_empty, &callable_dp4)
        .expect("write artifacts");
    let written_empty = std::fs::read_to_string(&bed_path_empty).unwrap_or_default();
    assert_eq!(written_empty, expected_bed);

    let mut ph_with_var = NativePhasingReport::default();
    ph_with_var.variants.push(DiscoveredRnaVariant {
        chrom_id: 0,
        pos_0b: 1_500,
        ref_base: b'A',
        alt_base: b'G',
        ref_count: 12,
        alt_count: 14,
        depth: 26,
        af: 14.0 / 26.0,
        gq: 35,
        strand: SpliceStrand::Forward,
        class: VariantClass::GermlineHet,
        phase_set_1b: Some(1_501),
        alt_on_hap1: true,
        linkage_r2: 1.0,
    });
    let (_, bed_path_var) = write_hg002_artifacts(&tmp_dir, &contigs, &ph_with_var, &callable_dp4)
        .expect("write artifacts");
    let written_var = std::fs::read_to_string(&bed_path_var).unwrap_or_default();
    assert_eq!(written_var, expected_bed);
    let _ = std::fs::remove_dir_all(&tmp_dir);
}

#[test]
fn cohort_screen_logit_svd_denoises_batch_confounder_and_recovers_outlier() {
    let keys: Vec<PackedJunctionKey> = (0..8u32)
        .filter_map(|i| {
            PackedJunctionKey::new(0, 1_000 + i * 500, 1_200 + i * 500, SpliceStrand::Forward)
        })
        .collect();
    let mut cohort_rows: Vec<Vec<Fraser2JaccardRow>> = vec![Vec::new(); 12];
    // Add 300 single-sample junctions on chrom 0 before multi-sample junctions (#182).
    for r_idx in 0..300u32 {
        if let Some(rk) =
            PackedJunctionKey::new(0, 100 + r_idx * 2, 150 + r_idx * 2, SpliceStrand::Forward)
        {
            cohort_rows[(r_idx as usize) % 12].push(mk_row(rk, 10, 5, 5));
        }
    }
    for (s_idx, sample) in cohort_rows.iter_mut().enumerate() {
        let is_batch_b = s_idx >= 6;
        for (j_idx, &k) in keys.iter().enumerate() {
            let (split, u) = if s_idx == 0 && j_idx == 0 {
                (2, 45)
            } else if is_batch_b {
                (25, 35)
            } else {
                (75, 10)
            };
            sample.push(mk_row(k, split, u, u));
        }
    }
    let (_, outliers) =
        recompute_cohort_beta_binomial(&cohort_rows, &Fraser2OutlierConfig::default());
    assert!(
        outliers
            .iter()
            .any(|o| o.sample_idx == 0 && o.row.key == keys[0])
    );
    assert!(
        !outliers
            .iter()
            .any(|o| o.sample_idx >= 6 && keys.contains(&o.row.key))
    );

    // Verify sample-order invariance (#181): reversing sample order yields identical p-value.
    let mut rev_rows = cohort_rows.clone();
    rev_rows.reverse();
    let (_, rev_outliers) =
        recompute_cohort_beta_binomial(&rev_rows, &Fraser2OutlierConfig::default());
    let orig_p = outliers
        .iter()
        .find(|o| o.sample_idx == 0 && o.row.key == keys[0])
        .map_or(1.0, |o| o.p_value);
    let rev_p = rev_outliers
        .iter()
        .find(|o| o.sample_idx == 11 && o.row.key == keys[0])
        .map_or(1.0, |o| o.p_value);
    assert!((pulsar_core::fmath::ln(orig_p) - pulsar_core::fmath::ln(rev_p)).abs() < 1e-9);
}

#[test]
fn cohort_splice_csr_reconstructs_zero_split_and_calls_bidirectional_outliers() {
    let k_canon = jkey(0, 1_000, 2_000, SpliceStrand::Forward);
    let k_cryptic = jkey(0, 1_000, 1_500, SpliceStrand::Forward);
    let mut cohort_rows: Vec<Vec<Fraser2JaccardRow>> =
        (0..11).map(|_| vec![mk_row(k_canon, 48, 2, 2)]).collect();
    cohort_rows.push(vec![mk_row(k_cryptic, 45, 3, 2)]);
    let (uniq_j, outliers) =
        recompute_cohort_beta_binomial(&cohort_rows, &Fraser2OutlierConfig::default());
    assert_eq!(uniq_j, 2);
    assert!(
        outliers
            .iter()
            .any(|o| o.row.key == k_cryptic && o.sample_idx == 11 && o.delta_jaccard > 0.5)
    );
    assert!(outliers.iter().any(|o| o.row.key == k_canon
        && o.sample_idx == 11
        && o.row.split_count == 0
        && o.total_denom == 48
        && o.delta_jaccard < -0.5));
}

#[test]
fn regression_tests_for_eval_bugfixes() {
    // #190: count_differential_junctions separates chromosomes and strands.
    let k0 = jkey(0, 1_000, 2_000, SpliceStrand::Forward);
    let k1 = jkey(1, 1_000, 2_000, SpliceStrand::Forward);
    let s0 = vec![mk_row(k0, 10, 40, 40)];
    let s1 = vec![mk_row(k1, 80, 5, 5)];
    assert_eq!(count_differential_junctions(&[s0, s1]), 0);

    // #191: relative tolerance in exact_beta_binomial_two_sided_p at n = 4096.
    let p_mid = exact_beta_binomial_two_sided_p(2_048, 4_096, 0.5, 0.05);
    assert!((p_mid - 1.0).abs() < 1e-9);
    let p_lo = exact_beta_binomial_two_sided_p(1_800, 4_096, 0.5, 0.05);
    let p_hi = exact_beta_binomial_two_sided_p(2_296, 4_096, 0.5, 0.05);
    assert!((p_lo - p_hi).abs() < 1e-6);
}

#[test]
fn open_sam_writer_and_custom_bench_emit_single_pg_and_rg_tag() {
    let tmp_dir =
        std::env::temp_dir().join(format!("pulsar_sam_rg_pg_test_{}", std::process::id()));
    let _ = std::fs::create_dir_all(&tmp_dir);
    let seq = "ACGTACGTACGTACGTTGCATGCATGCATGCAACGTACGTACGTACGTTGCATGCATGCATGCAACGTACGTACGTACGTTGCATGCATGCATGCA";
    let read_seq = &seq[..80];
    let fa_contigs = vec![FastaContig {
        name: "chr1".to_owned(),
        seq: seq.as_bytes().to_vec(),
    }];
    let (hdr_sam, fa_p, r1_p, r2_p, out_sam) = (
        tmp_dir.join("hdr.sam"),
        tmp_dir.join("ref.fa"),
        tmp_dir.join("r1.fq"),
        tmp_dir.join("r2.fq"),
        tmp_dir.join("out.sam"),
    );
    let (rg, pg) = (
        "ID:rg1\\tSM:sample1",
        "@PG\tID:PULSAR\tPN:pulsar\tVN:0.9.0\tCL:pulsar align",
    );
    if let Ok(w) = open_sam_writer(&hdr_sam, &fa_contigs, Some(rg), Some(pg)) {
        assert!(!hdr_sam.exists(), "published by finish, not at open");
        assert!(w.finish().is_ok_and(|d| d.is_some()));
    }
    let hdr_text = std::fs::read_to_string(&hdr_sam).unwrap_or_default();
    assert_eq!(hdr_text.matches("@PG\tID:PULSAR").count(), 1);
    assert!(hdr_text.contains("@RG\tID:rg1\tSM:sample1\n"));

    let _ = std::fs::write(
        &fa_p,
        format!(">chr1\n{}{seq}{}\n", "A".repeat(200), "T".repeat(200)),
    );
    let _ = std::fs::write(
        &r1_p,
        format!("@read1/1\n{read_seq}\n+\n{}\n", "I".repeat(80)),
    );
    let _ = std::fs::write(
        &r2_p,
        format!("@read1/2\n{read_seq}\n+\n{}\n", "I".repeat(80)),
    );
    let spec = CustomGenomeBenchSpec {
        fasta: fa_p,
        fastq_pairs: vec![(r1_p, r2_p)],
        align_cfg: AlignConfig::default(),
        rg_line: Some(rg.to_owned()),
        pg_line: Some(pg.to_owned()),
        out_sam: Some(out_sam.clone()),
        ..CustomGenomeBenchSpec::default()
    };
    assert!(run_custom_genome_benchmark(&spec).is_ok());
    let sam_text = std::fs::read_to_string(&out_sam).unwrap_or_default();
    assert_eq!(sam_text.matches("@PG\tID:PULSAR").count(), 1);
    assert!(sam_text.contains("\tRG:Z:rg1"));
    let _ = std::fs::remove_dir_all(&tmp_dir);
}

#[test]
fn h9a_precision_floor_needs_500_true_positives() {
    // #188, #278: H9A precision-floor gate requires >= 500 TP when F1 < 0.85.
    let ph = NativePhasingReport::default();
    let happy_499_tp = HappySummaryMetrics {
        snp_pass: GiabVariantMetrics {
            tp: 499,
            fp: 100,
            fn_count: 1_000,
            precision_pct: 83.3,
            recall_pct: 33.3,
            f1_pct: 47.6,
        },
        ..HappySummaryMetrics::default()
    };
    let happy_500_tp = HappySummaryMetrics {
        snp_pass: GiabVariantMetrics {
            tp: 500,
            fp: 100,
            fn_count: 1_000,
            precision_pct: 83.3,
            recall_pct: 33.3,
            f1_pct: 47.6,
        },
        ..HappySummaryMetrics::default()
    };
    let wh = WhatshapCompareMetrics {
        all_assessed_pairs: 50,
        switch_error_rate: 0.01,
        blockwise_hamming_rate: 0.01,
        ..WhatshapCompareMetrics::default()
    };
    let res_499 = evaluate_against_giab_truth(
        &ph,
        (Some(&happy_499_tp), Some(&wh)),
        (10_000, 5_000),
        (1, 100, 100_000),
        (90, 50, 10.0),
    );
    assert!(!res_499.gate_passed);
    let res_500 = evaluate_against_giab_truth(
        &ph,
        (Some(&happy_500_tp), Some(&wh)),
        (10_000, 5_000),
        (1, 100, 100_000),
        (90, 50, 10.0),
    );
    assert!(res_500.gate_passed);
}

#[test]
fn truncated_shard_cache_file_is_rejected() {
    // #195: load_cached_pe_sample rejects truncated cache file when row count mismatches header.
    let tmp_dir =
        std::env::temp_dir().join(format!("pulsar_shard_cache_test_{}", std::process::id()));
    let _ = std::fs::create_dir_all(&tmp_dir);
    let cache_file = tmp_dir.join("TEST_S1.tsv");
    let _ = std::fs::write(
        &cache_file,
        "TEST_S1\t100\t90\t50\t3\t0\t0\t10.0\t10000.0\tk\t-\n",
    );
    let item = (
        "TEST_S1".to_owned(),
        tmp_dir.join("1.fq"),
        tmp_dir.join("2.fq"),
    );
    let load = || load_cached_pe_sample((&tmp_dir, "k"), &item, false);
    assert!(load().is_none());
    let _ = std::fs::write(
        &cache_file,
        "TEST_S1\t100\t90\t50\t0\t0\t0\t10.0\t10000.0\tk\t-\n",
    );
    assert!(load().is_some());
    let _ = std::fs::remove_dir_all(&tmp_dir);
}

#[test]
fn paired_stream_state_calls_and_ase_dedup_do_not_depend_on_the_chunks() {
    let ref_seq: Vec<u8> = (0..1_024u64)
        .map(|i| b"ACGT"[(mix64(i ^ 0xA5A5_5A5A) & 3) as usize])
        .collect();
    let ctg = [IndexContig {
        name: "chr1".into(),
        seq: ref_seq.clone(),
    }];
    let snps = [IndexSnp {
        chrom_id: 0,
        pos_0b: 200,
        alt_base: if ref_seq[200] == b'A' { b'G' } else { b'A' },
    }];
    let idx = VariantSplicedIndex::build(&ctg, &snps, &[]);
    let mut alt_seq = ref_seq.clone();
    alt_seq[200] = snps[0].alt_base;
    let q = [b'I'; 100];
    let r1_alt = PackedRead2Bit::from_ascii(&alt_seq[150..250], &q);
    let r2_ov = PackedRead2Bit::from_ascii(&alt_seq[160..260], &q).revcomp();
    let r1_ref = PackedRead2Bit::from_ascii(&ref_seq[150..250], &q);
    let r2_ref = PackedRead2Bit::from_ascii(&ref_seq[160..260], &q).revcomp();
    let mut pairs = vec![(r1_alt, r2_ov); 8];
    pairs.extend(std::iter::repeat_n((r1_ref, r2_ref), 8));
    let cfg = AlignConfig::default();
    let batch = align_pairs(&idx, &pairs, &cfg);
    let mut stream = PairedStreamState::new(&cfg);
    let mut mates = Vec::new();
    stream.align_and_record_chunk(&idx, &pairs[..6], &cfg, &mut mates);
    stream.align_and_record_chunk(&idx, &pairs[6..], &cfg, &mut mates);
    let s = stream.finish(&idx, &cfg);
    assert_eq!((batch.variant_calls.len(), s.mapped_fragments), (1, 16));
    assert_eq!(s.vcf_alt_phased_fragments, batch.vcf_alt_phased_fragments);
    assert_eq!((s.variant_calls, s.loci), (batch.variant_calls, batch.loci));
}

#[test]
fn locus_agreement_needs_a_close_end_as_well_as_a_close_start() {
    let loc = FragmentLocus {
        chrom_id: 0,
        start: 100,
        end: 200,
        ..FragmentLocus::default()
    };
    let mut o_bad = FxHashMap::default();
    o_bad.insert("r1".to_owned(), (0u8, 100u32, 110u32));
    assert_eq!(
        compute_locus_agreement([("r1", Some(loc))], &o_bad, 50).concordant_loci,
        0
    );
    let mut o_ok = FxHashMap::default();
    o_ok.insert("r1".to_owned(), (0u8, 120u32, 220u32));
    assert_eq!(
        compute_locus_agreement([("r1", Some(loc))], &o_ok, 50).concordant_loci,
        1
    );
}

#[test]
fn regression_tests_for_292_296_299_and_300() {
    let k = jkey(0, 100, 200, SpliceStrand::Forward);
    let r_dup = Fraser2JaccardRow {
        key: k,
        split_count: 20,
        ambiguous_split: 0,
        donor_split_sum: 25,
        acceptor_split_sum: 30,
        unsplit_donor: 5,
        unsplit_acceptor: 10,
        h1_alt_count: 0,
        h2_ref_count: 0,
        jaccard: 0.4,
    };
    assert_eq!(intron_jaccard_denom(&r_dup), 50);

    let tmp = std::env::temp_dir().join(format!("pulsar_ws5_v13_{}", std::process::id()));
    let _ = std::fs::create_dir_all(tmp.join("samples"));
    let _ = std::fs::write(tmp.join("samples/GEUV_HG00096_pe.tsv"), "");
    let disc = discover_pe_cohort_samples(&tmp);
    assert_eq!(disc.len(), 1);
    assert_eq!(disc[0].0, "GEUV_HG00096");

    let (fa, fai, vcf, bed) = (
        tmp.join("ref.fa"),
        tmp.join("ref.fa.fai"),
        tmp.join("q.vcf"),
        tmp.join("c.bed"),
    );
    let _ = std::fs::write(&fa, ">chr1\nACGTACGTACGTACGTACGTACGTACGTACGT\n");
    let _ = std::fs::write(&fai, "chr1\t32\t6\t32\t33\n");
    let _ = std::fs::write(&bed, "chr1\t0\t32\n");
    let _ = std::fs::write(
        &vcf,
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr2\t5\t.\tA\tG\t.\tPASS\t.\n",
    );
    let loaded = load_or_build_spliced_index(&fa, None, Some(&vcf), None, false);
    assert!(loaded.is_ok_and(|l| l.snps.is_empty()));
    // A query VCF that can be read but not rewritten with contig headers is an error; the old VCF must
    // not be scored. `/proc/version` refuses writes from root too, which a read-only file does not.
    let locked = tmp.join("locked.vcf");
    std::os::unix::fs::symlink("/proc/version", &locked).expect("symlink");
    assert!(run_happy_vcfeval(&vcf, &locked, &bed, &fa, &tmp.join("out")).is_err());
    let _ = std::fs::remove_dir_all(&tmp);
}

/// One unique spliced pair; alignments in repeats can differ (`docs/known-limits.md`).
#[test]
fn low_mem_mode_thins_non_exonic_seeds_and_preserves_spliced_alignment() {
    use pulsar_core::aligner::{
        AlignConfig, IndexContig, IndexTranscript, VariantSplicedIndex, align_pair_mates,
    };
    use pulsar_core::seq::PackedRead2Bit;
    use pulsar_core::splicing::SpliceStrand;
    use pulsar_io::hugepage::{read_pidx_chrom_planes, read_pidx_tables, write_pidx_with_meta};
    use rand::{Rng, SeedableRng};
    use rand_chacha::ChaCha8Rng;

    let mut rng = ChaCha8Rng::seed_from_u64(0x5EED_2026);
    let mut seq: Vec<u8> = (0..20_000).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect();
    seq[1_200..1_202].copy_from_slice(b"GT");
    seq[2_998..3_000].copy_from_slice(b"AG");
    let txs = [IndexTranscript {
        chrom_id: 0,
        strand: SpliceStrand::Forward,
        exons: vec![(800, 1_200), (3_000, 3_400)],
    }];
    let ctg = vec![IndexContig {
        name: "chr1".into(),
        seq: seq.clone(),
    }];
    let idx_std = VariantSplicedIndex::try_build_owned_with_mode(ctg.clone(), &[], &txs, false)
        .expect("std build");
    let idx_low =
        VariantSplicedIndex::try_build_owned_with_mode(ctg, &[], &txs, true).expect("low_mem");
    assert!(idx_low.total_seeds < idx_std.total_seeds);
    assert!(idx_low.total_seeds * 10 > idx_std.total_seeds * 4);
    assert_eq!(idx_low.virtual_windows.len(), idx_std.virtual_windows.len());

    let mut spliced_r1 = seq[1_150..1_200].to_vec();
    spliced_r1.extend_from_slice(&seq[3_000..3_050]);
    let r1 = PackedRead2Bit::from_ascii(&spliced_r1, &[b'I'; 100]);
    let r2 = PackedRead2Bit::from_ascii(&seq[3_100..3_200], &[b'I'; 100]).revcomp();
    let cfg = AlignConfig::default();
    let (m_std, m_low) = (
        align_pair_mates(&idx_std, &r1, &r2, &cfg),
        align_pair_mates(&idx_low, &r1, &r2, &cfg),
    );
    assert_eq!(m_low.0.map(|m| m.spans), m_std.0.map(|m| m.spans));
    assert!(m_low.0.is_some_and(|m| m.junc_cnt == 1));
    let tmp_pidx = std::env::temp_dir().join(format!("pulsar_lowmem_{}.pidx", std::process::id()));
    let blk0 = idx_low.chroms[0].blocks.to_blocks(); // single-contig index
    let counts = (
        idx_low.total_seeds as u64,
        idx_low.virtual_windows.len() as u64,
    );
    let view = idx_low.hash_index.as_view();
    write_pidx_with_meta(&tmp_pidx, view, &[&blk0], counts, &[]).expect("write pidx");
    let (hdr, dense) = read_pidx_tables(&tmp_pidx).expect("read pidx");
    let r_planes = read_pidx_chrom_planes(&tmp_pidx, &[blk0.len()]).expect("read planes");
    assert_eq!(
        (hdr.total_seeds, &dense, &r_planes[0]),
        (counts.0, &idx_low.hash_index, &idx_low.chroms[0].blocks)
    );
    let _ = std::fs::remove_file(&tmp_pidx);
}

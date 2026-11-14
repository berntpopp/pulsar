mod aligner;
mod aligner_long;
mod ase_phase;
mod denovo_junction;
mod long_seed;
mod noncanonical;
mod novel_site;
mod outrider;
mod phasing_indel;
mod pseudoexon;
mod quant_diff;
mod realign;
mod short_overhang;
mod short_vcf;
mod splicing;
mod splicing_cohort;

use pulsar_core::binning::{BinningConfig, atomic_cursor_bin_baseline, two_stage_radix_bin};
use pulsar_core::index::{
    ProbeQuery, PulsarHashBucket, PulsarHashRecord, RefAltCacheBlock, build_hash_index_from_seeds,
    probe_batch_coroutined, probe_batch_sync,
};
use pulsar_core::seq::{BucketSortKey, PackedRead2Bit, extract_fragment_sort_key};

#[test]
fn packed_read_2bit_roundtrip_and_ry_transition_invariance() {
    let seq_ref = b"ACGTACGTACGTAGCTAGCTAGCTGATCGATCGATCGTAGCTAGCTAG";
    let seq_snp = b"GCATACGTGCGTAGCTAGCTAGCTAATCGATCGATCGTAGCTAGCTAG"; // A<->G and C<->T transitions!
    let qual = vec![b'I'; seq_ref.len()]; // Phred 40 >= 20

    let p_ref = PackedRead2Bit::from_ascii(seq_ref, &qual);
    let p_snp = PackedRead2Bit::from_ascii(seq_snp, &qual);

    assert_eq!(p_ref.to_ascii(), seq_ref);
    assert_eq!(
        p_ref.seq_lo, p_snp.seq_lo,
        "seq_lo must be 100% transition-invariant RY bitplane"
    );
    assert_ne!(
        p_ref.seq_hi, p_snp.seq_hi,
        "seq_hi distinguishes purines (A/G) and pyrimidines (C/T)"
    );

    let rc = p_ref.revcomp();
    assert_eq!(rc.revcomp().to_ascii(), seq_ref);
}

#[test]
fn fragment_sort_key_is_16_bytes_strand_symmetric_and_transition_invariant() {
    assert_eq!(size_of::<BucketSortKey>(), 16);

    let r1 = b"CGTACGTAGCTAGCTAGCTGATCGATCGTAGCTAGCTGATCGATCGTAGCTAGCTAGCTGATCGATCGTAGCTAGCTAGCTGATCGATCG";
    let r2 = b"TGCATGCATCGATCGATCGACTAGCTAGCATCGATCGACTAGCTAGCATCGATCGATCGACTAGCTAGCATCGATCGATCGACTAGCTAG";
    let mut r1_transition = *r1;
    // Inject heterozygous A->G and C->T transitions in the middle of R1:
    r1_transition[34] = b'C'; // was T at idx 34? check and flip transition
    for idx in [25usize, 40, 55] {
        r1_transition[idx] = match r1_transition[idx] {
            b'A' => b'G',
            b'G' => b'A',
            b'C' => b'T',
            b'T' => b'C',
            other => other,
        };
    }
    let qual = vec![b'I'; r1.len()];

    let p1 = PackedRead2Bit::from_ascii(r1, &qual);
    let p2 = PackedRead2Bit::from_ascii(r2, &qual);
    let p1_snp = PackedRead2Bit::from_ascii(&r1_transition, &qual);

    let k_orig = extract_fragment_sort_key(&p1, &p2, 42);
    let k_snp = extract_fragment_sort_key(&p1_snp, &p2, 42);
    assert_eq!(
        k_orig.ry_pivot_hash(),
        k_snp.ry_pivot_hash(),
        "Heterozygous transition SNPs must map to identical RY-syncmer bucket pivot"
    );

    // Reverse-complement mate swap: (RC(R2), RC(R1)) represents the same cDNA fragment on opposite strand
    let k_flipped = extract_fragment_sort_key(&p2.revcomp(), &p1.revcomp(), 42);
    assert_eq!(
        k_orig.ry_pivot_hash(),
        k_flipped.ry_pivot_hash(),
        "Centered open RY-syncmer (k=21, s=15, t=4) must be strand-symmetric across mate swap"
    );
}

#[test]
fn two_stage_radix_bin_handles_zipfian_heavy_hitters_deterministically() {
    let n = 25_000usize;
    let mut keys = Vec::with_capacity(n);
    for i in 0..n {
        // Put 40% of reads into bucket 0 (simulating extreme MT-RNR2 / EEF1A1 Zipfian heavy-hitter > 4096)
        let bucket_top12 = if i % 5 < 2 {
            0u64
        } else {
            ((i as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15) >> 52) & 0xFFF
        };
        let low52 = ((i as u64).wrapping_mul(0xBF58_476D_1CE4_E5B9)) & ((1u64 << 52) - 1);
        keys.push(BucketSortKey {
            sort_key: (bucket_top12 << 52) | low52,
            frag_id: u32::try_from(i).unwrap(),
            flags: 0,
            read_len_r1: 150,
            read_len_r2: 150,
        });
    }

    let cfg = BinningConfig {
        num_buckets_log2: 12,
        heavy_hitter_threshold: 4_096,
    };

    let ws = two_stage_radix_bin(&keys, cfg);
    let baseline = atomic_cursor_bin_baseline(&keys, cfg);

    assert_eq!(ws.sorted_keys.len(), n);
    assert_eq!(baseline.len(), n);
    let bucket0_units = ws
        .work_units
        .iter()
        .filter(|u| u.primary_bucket == 0)
        .count();
    assert_eq!(
        bucket0_units, 3,
        "Heavy-hitter bucket 0 (10,000 items) must split into ceil(10,000 / 4,096) = 3 sub-shards"
    );

    for unit in &ws.work_units {
        let slice = &ws.sorted_keys[unit.start..unit.end];
        assert!(slice.len() <= cfg.heavy_hitter_threshold);
        for pair in slice.windows(2) {
            assert!(
                (pair[0].sort_key, pair[0].frag_id) <= (pair[1].sort_key, pair[1].frag_id),
                "Work unit must be sorted deterministically by (sort_key, frag_id)"
            );
        }
    }

    // Verify zero lost or duplicated fragment IDs
    let mut seen = vec![0u32; n];
    for k in &ws.sorted_keys {
        seen[k.frag_id as usize] += 1;
    }
    assert!(seen.iter().all(|&c| c == 1));
}

#[test]
fn pulsar_hash_bucket_64b_layout_mcs_fallback_and_coroutine_parity() {
    assert_eq!(size_of::<PulsarHashBucket>(), 64);
    assert_eq!(align_of::<PulsarHashBucket>(), 64);
    assert_eq!(size_of::<RefAltCacheBlock>(), 64);

    // Build an index of 2,000 synthetic seeds (including collisions > 8 records to trigger Bloom32 overflow!)
    let mut seeds = Vec::with_capacity(2_020);
    for i in 0..2_000u32 {
        let h = (u64::from(i) + 1).wrapping_mul(0x9E37_79B9_7F4A_7C15);
        let strobe2 = u8::try_from(i & 31).unwrap();
        seeds.push((h, strobe2, i * 100, i & 1 == 1));
    }
    // Force 30 distinct seeds into bucket 7 to exercise CHAIN_BEG_BLOOM32 overflow chaining:
    for j in 0..30u32 {
        let forced_hash = (7u64 << 34) | (u64::from(j + 1) << 15);
        seeds.push((forced_hash, 3, 500_000 + j, false));
    }

    let index = build_hash_index_from_seeds(&seeds, 10); // 1,024 primary 64B buckets

    // Query all seeds + 200 missing seeds + 20 MCS single-syncmer fallback queries (wrong strobe2_tag!)
    let mut queries = Vec::with_capacity(2_240);
    for &(h, s2, _, _) in &seeds {
        queries.push(ProbeQuery::new(h, s2, true));
    }
    for m in 0..200u64 {
        queries.push(ProbeQuery::new(
            m.wrapping_mul(0xBF58_476D_1CE4_E5B9) ^ 0xDEAD,
            9,
            false,
        ));
    }
    // MCS fallback: query seed[0] with wrong strobe2_tag ((s2 + 1) & 31) and allow_mcs = true
    let (h0, s2_0, coord0, _) = seeds[0];
    let mcs_q = ProbeQuery::new(h0, (s2_0 + 1) & 31, true);
    queries.push(mcs_q);

    let sync_hits = probe_batch_sync(&index, &queries);
    let coro_hits = probe_batch_coroutined::<24>(&index, &queries);

    assert_eq!(
        sync_hits, coro_hits,
        "24-slot coroutine AVX-512 bucket probe must match synchronous probe 100%"
    );
    // Verify every inserted seed (including overflowed bucket-7 seeds) was recovered
    for (idx, &(_, _, expected_coord, _)) in seeds.iter().enumerate() {
        assert!(
            coro_hits[idx]
                .iter()
                .any(|r| r.flat_coord() == expected_coord),
            "Seed {idx} at coord {expected_coord} missing from probe results"
        );
    }
    // Verify zero-load MCS single-syncmer fallback recovered coord0 even when strobe2 mismatched
    assert!(
        coro_hits
            .last()
            .unwrap()
            .iter()
            .any(|r| r.flat_coord() == coord0),
        "Single-syncmer MCS mask fallback must recover primary syncmer hit in same 64B bucket"
    );
    assert!(PulsarHashRecord::EMPTY.is_empty());
}

#[test]
fn ref_alt_cache_block_encodes_dual_vcf_alleles_at_half_byte_per_bp() {
    let ref_seq = b"ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\
                    TTTTCCCCGGGGAAAATTTTCCCCGGGGAAAATTTTCCCCGGGGAAAATTTTCCCCGGGGAAAA";
    let mut alt_seq = ref_seq.to_vec();
    alt_seq[5] = b'T'; // C -> T SNP at pos 5
    alt_seq[70] = b'G'; // C -> G SNP at pos 70 (second 64-bp word)

    let blocks = RefAltCacheBlock::encode_ref_alt_slices(ref_seq, &alt_seq);
    assert_eq!(blocks.len(), 1);
    let bp_at = |pos: usize| {
        let (rl, rh, al, ah) = RefAltCacheBlock::extract_u64_planes(&blocks, pos);
        let dec = |lo: u64, hi: u64| b"ACGT"[usize::try_from(((hi & 1) << 1) | (lo & 1)).unwrap()];
        (dec(rl, rh), dec(al, ah))
    };
    assert_eq!(bp_at(5), (b'C', b'T'));
    assert_eq!(bp_at(70), (b'C', b'G'));
    assert_eq!(bp_at(0), (b'A', b'A'));
}

#[test]
fn index_capacity_limits_return_err_when_crossed() {
    use pulsar_core::aligner::{
        IndexContig, IndexLimitError, MAX_INDEX_CONTIGS, MAX_OVERFLOW_INDEX, VIRTUAL_COORD_BASE,
        VariantSplicedIndex, validate_contig_limits,
    };

    assert!(PulsarHashRecord::try_new_chain_bloom(1, MAX_OVERFLOW_INDEX).is_ok());
    assert_eq!(
        PulsarHashRecord::try_new_chain_bloom(1, MAX_OVERFLOW_INDEX + 1),
        Err(IndexLimitError::OverflowChainExhausted {
            index: MAX_OVERFLOW_INDEX + 1,
            max: MAX_OVERFLOW_INDEX,
        })
    );

    let too_many: Vec<IndexContig> = (0..=MAX_INDEX_CONTIGS)
        .map(|i| IndexContig {
            name: format!("c{i}"),
            seq: b"ACGT".to_vec(),
        })
        .collect();
    assert_eq!(
        VariantSplicedIndex::try_build(&too_many, &[], &[]).unwrap_err(),
        IndexLimitError::TooManyContigs {
            count: MAX_INDEX_CONTIGS + 1,
            max: MAX_INDEX_CONTIGS,
        }
    );
    assert_eq!(
        validate_contig_limits(&[("chr1", 2_000_000_000), ("chr2", 1_500_000_000)]),
        Err(IndexLimitError::FlatCoordOverflow {
            contig: "chr2".to_owned(),
            next_offset: 3_500_000_000,
            max: VIRTUAL_COORD_BASE,
        })
    );
}

#[test]
fn seed_repeat_caps_return_err_when_crossed() {
    use pulsar_core::aligner::{
        IndexLimitError, MAX_SEED_OCCURRENCES, MAX_TAG_REPEAT_COPIES, probe_query_checked,
        try_cap_high_copy_tag_repeats,
    };

    let recs: Vec<PulsarHashRecord> = (0..35u32)
        .map(|i| PulsarHashRecord::new_hit(0x1234, 0, false, i * 10))
        .collect();
    let mut capped = Vec::new();
    assert_eq!(
        try_cap_high_copy_tag_repeats(&recs[..34], &mut capped),
        Ok(())
    );
    assert!(matches!(
        try_cap_high_copy_tag_repeats(&recs, &mut capped),
        Err(IndexLimitError::TagRepeatCapExceeded {
            count: 35,
            max: MAX_TAG_REPEAT_COPIES,
            ..
        })
    ));

    let seeds: Vec<(u64, u8, u32, bool)> = (0..34u32)
        .map(|i| (0xCAFE_BABE_1234_5678, 0, i * 8, false))
        .collect();
    let hi = build_hash_index_from_seeds(&seeds, 8);
    let q = ProbeQuery::new(0xCAFE_BABE_1234_5678, 0, true);
    let mut out = Vec::new();
    assert_eq!(
        probe_query_checked(hi.as_view(), &q, MAX_SEED_OCCURRENCES, &mut out),
        Err(IndexLimitError::SeedOccurrenceCapExceeded {
            hash: q.hash,
            hits: 34,
            max: MAX_SEED_OCCURRENCES,
        })
    );
}

#[test]
#[should_panic(expected = "overflow bucket index exceeds 24-bit limit")]
fn new_chain_bloom_panics_above_24bit_limit() {
    use pulsar_core::index::MAX_OVERFLOW_INDEX;
    let _ = PulsarHashRecord::new_chain_bloom(0, MAX_OVERFLOW_INDEX + 1);
}

#[test]
fn fuzz_ed_cascade_and_single_query_match_scalar_oracle() {
    use pulsar_core::realign::{
        BucketReadQuery, SplicedLocusTemplate, verify_bucket_cascade,
        verify_read_banded_edit_oracle, verify_single_query,
    };

    let mut seed = 12_345u64;
    let mut rnd = |n: usize| {
        seed = seed
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        usize::try_from((seed >> 33) % (n as u64)).unwrap_or(0)
    };
    let (mut bad_single, mut bad_casc) = (0usize, 0usize);
    for _ in 0..20_000 {
        let tpl_seq: Vec<u8> = (0..320).map(|_| b"ACGT"[rnd(4)]).collect();
        let tpl = SplicedLocusTemplate::from_ref_alt_ascii(&tpl_seq, &tpl_seq);
        let rlen = 60 + rnd(130);
        let st = 12 + rnd(320 - rlen - 24);
        let mut read = tpl_seq[st..st + rlen].to_vec();
        for _ in 0..rnd(6) {
            let pos = rnd(read.len());
            match rnd(3) {
                0 => read[pos] = b"ACGT"[rnd(4)],
                1 => {
                    read.remove(pos);
                }
                _ => read.insert(pos, b"ACGT"[rnd(4)]),
            }
        }
        read.truncate(192);
        let query = BucketReadQuery {
            read: PackedRead2Bit::from_ascii(&read, &vec![b'I'; read.len()]),
            stagger_offset: u16::try_from(st).unwrap_or(0),
        };
        let ora = verify_read_banded_edit_oracle(&tpl, &query, 10);
        let ed_s = verify_single_query(&tpl, &query, 2, 10).edit_distance;
        let ed_c = verify_bucket_cascade(&tpl, &[query; 8], 2, 10)[0].edit_distance;
        bad_single += usize::from(ed_s != ora && !(ora > 10 && ed_s > 10));
        bad_casc += usize::from(ed_c != ora && !(ora > 10 && ed_c > 10));
    }
    assert_eq!((bad_single, bad_casc), (0, 0));
}

#[test]
fn spliced_mate_ase_dedup_ref_h2_tag_and_dup_cache() {
    use pulsar_core::aligner::{
        AlignConfig, IndexContig, IndexSnp, IndexTranscript, VariantSplicedIndex, align_pair_mates,
        align_paired_batch,
    };
    use pulsar_core::seq::mix64;
    use pulsar_core::splicing::SpliceStrand;

    let mut seq: Vec<u8> = (0..4_000u64)
        .map(|i| b"ACGT"[(mix64(i ^ 0xA5A5_5A5A) & 3) as usize])
        .collect();
    seq[1_200..1_202].copy_from_slice(b"GT");
    seq[1_598..1_600].copy_from_slice(b"AG");
    let flip = |b: u8| if (b | 0x20) == b'a' { b'G' } else { b'A' };
    let (alt_in, alt_ex2) = (flip(seq[1_350]), flip(seq[1_630]));
    let snps = [
        IndexSnp {
            chrom_id: 0,
            pos_0b: 1_350,
            alt_base: alt_in,
        },
        IndexSnp {
            chrom_id: 0,
            pos_0b: 1_630,
            alt_base: alt_ex2,
        },
        IndexSnp {
            chrom_id: 0,
            pos_0b: 1_120,
            alt_base: seq[1_120] | 0x20,
        },
    ];
    let txs = [IndexTranscript {
        chrom_id: 0,
        strand: SpliceStrand::Forward,
        exons: vec![(1_000, 1_200), (1_600, 1_900)],
    }];
    let ctg = [IndexContig {
        name: "c1".into(),
        seq: seq.clone(),
    }];
    let idx = VariantSplicedIndex::build(&ctg, &snps, &txs);
    assert_eq!(idx.chroms[0].het_snps, vec![1_350, 1_630]);

    let mut alt_seq = seq.clone();
    (alt_seq[1_350], alt_seq[1_630]) = (alt_in, alt_ex2);
    let r1_raw = [&alt_seq[1_140..1_200], &alt_seq[1_600..1_660]].concat();
    let r1_sp = PackedRead2Bit::from_ascii(&r1_raw, &[b'I'; 120]);
    let r2_in = PackedRead2Bit::from_ascii(&alt_seq[1_320..1_420], &[b'I'; 100]).revcomp();
    let cfg = AlignConfig::default();
    let batch = align_paired_batch(&idx, &vec![(r1_sp, r2_in); 4], &cfg);
    assert_eq!((batch.mapped_fragments, batch.variant_calls.len()), (4, 2));
    assert!(
        batch
            .variant_calls
            .iter()
            .all(|v| (v.ref_count, v.alt_count) == (0, 4))
    );

    let r1_ref = PackedRead2Bit::from_ascii(&seq[1_580..1_680], &[b'I'; 100]);
    let r2_ref = PackedRead2Bit::from_ascii(&seq[1_700..1_800], &[b'I'; 100]).revcomp();
    let m1_ref = align_pair_mates(&idx, &r1_ref, &r2_ref, &cfg).0.unwrap();
    // REF at the `1|0` site 1630: the H2 allele, so SAM `HP:i:2` in phase set 1.
    let tag = (m1_ref.alt_matches, m1_ref.hp, m1_ref.ps, m1_ref.nm());
    assert_eq!(tag, (0, 2, 1, 0));
}

#[test]
fn virtual_lq_concordant_mate_tiebreak_and_nh_dedup() {
    use pulsar_core::aligner::{
        AlignConfig, IndexContig, IndexTranscript, VariantSplicedIndex, align_pair_mates,
    };
    use pulsar_core::seq::mix64;
    use pulsar_core::splicing::SpliceStrand;

    let mut seq: Vec<u8> = (0..12_000u64)
        .map(|i| b"ACGT"[(mix64(i ^ 0xA5A5_5A5A) & 3) as usize])
        .collect();
    seq[1_200..1_202].copy_from_slice(b"GT");
    seq[1_598..1_600].copy_from_slice(b"AG");
    let paralog = seq[8_000..8_500].to_vec();
    seq[2_500..3_000].copy_from_slice(&paralog);
    // Tx 0 covers primary [8_000..8_260); Tx 1 & Tx 2 have distinct 2nd exons so BOTH create
    // virtual windows covering secondary [2_600..2_760) alongside the genomic diagonal (#134).
    let txs = [
        (SpliceStrand::Forward, vec![(1_000, 1_200), (1_600, 1_900)]),
        (SpliceStrand::Forward, vec![(8_000, 8_260), (8_320, 8_500)]),
        (SpliceStrand::Forward, vec![(2_500, 2_760), (2_820, 3_000)]),
        (
            SpliceStrand::NonCanonical,
            vec![(2_500, 2_760), (2_850, 3_050)],
        ),
    ]
    .map(|(strand, exons)| IndexTranscript {
        chrom_id: 0,
        strand,
        exons,
    });
    let ctg = [IndexContig {
        name: "c1".into(),
        seq: seq.clone(),
    }];
    let idx = VariantSplicedIndex::build(&ctg, &[], &txs);
    assert_eq!(idx.virtual_windows.len(), 4);
    let mut r_virt = [&seq[1_140..1_200], &seq[1_600..1_640]].concat();
    r_virt[98] = if r_virt[98] == b'A' { b'G' } else { b'A' };
    let mut q_virt = [b'I'; 100];
    q_virt[20] = b'#';
    let r2_ref = PackedRead2Bit::from_ascii(&seq[1_700..1_800], &[b'I'; 100]).revcomp();
    let cfg = AlignConfig {
        max_intron_len: 1_000,
        ..AlignConfig::default()
    };
    let m_v = align_pair_mates(
        &idx,
        &PackedRead2Bit::from_ascii(&r_virt, &q_virt),
        &r2_ref,
        &cfg,
    )
    .0
    .unwrap();
    assert_eq!((m_v.span_cnt, m_v.junc_cnt, m_v.soft_clipped), (2, 1, 0));
    assert_eq!(m_v.edit_distance, 1);

    let r1_u = PackedRead2Bit::from_ascii(&seq[7_850..7_950], &[b'I'; 100]);
    let r2_t = PackedRead2Bit::from_ascii(&seq[8_100..8_200], &[b'I'; 100]).revcomp();
    let (m1_p, m2_p) = align_pair_mates(&idx, &r1_u, &r2_t, &cfg);
    let (a_p, b_p) = (m1_p.unwrap(), m2_p.unwrap());
    assert_eq!((a_p.start_pos(), b_p.start_pos()), (7_850, 8_100));
    assert_eq!((a_p.nh, b_p.nh), (1, 1));
    let r1_t = PackedRead2Bit::from_ascii(&seq[8_000..8_100], &[b'I'; 100]);
    let (m1_d, m2_d) = align_pair_mates(&idx, &r1_t, &r2_t, &cfg);
    assert_eq!((m1_d.unwrap().nh, m2_d.unwrap().nh), (2, 2));
}

#[test]
fn rna_u_reference_and_windowed_alt_seed_scan_parity() {
    use pulsar_core::aligner::{
        AlignConfig, IndexContig, IndexSnp, VIRTUAL_COORD_BASE, VariantSplicedIndex,
        align_pair_mates, build_hash_index_from_seed_chunks,
    };
    use pulsar_core::seq::{mix64, scan_ascii_syncmers_into};

    let rna_ref: Vec<u8> = (0..600u64)
        .map(|i| match b"ACGT"[(mix64(i ^ 0xA5A5_5A5A) & 3) as usize] {
            b'T' if i % 2 == 0 => b'U',
            b'T' => b'u',
            b => b,
        })
        .collect();
    let rna_ctg = [IndexContig {
        name: "rna".into(),
        seq: rna_ref.clone(),
    }];
    let rna_idx = VariantSplicedIndex::build(&rna_ctg, &[], &[]);
    let (u1, u2) = (
        PackedRead2Bit::from_ascii(&rna_ref[20..120], &[b'I'; 100]),
        PackedRead2Bit::from_ascii(&rna_ref[200..300], &[b'I'; 100]).revcomp(),
    );
    let (mu1, mu2) = align_pair_mates(&rna_idx, &u1, &u2, &AlignConfig::default());
    assert_eq!(
        (mu1.unwrap().edit_distance, mu2.unwrap().edit_distance),
        (0, 0)
    );

    // #137: Verify windowed ALT scan produces identical hash-index buckets to full-slab scan
    let ref_seq: Vec<u8> = (0..1_000u64)
        .map(|i| b"ACGT"[(mix64(i ^ 0x1357_9BDF) & 3) as usize])
        .collect();
    let mut alt_seq = ref_seq.clone();
    let snps: Vec<IndexSnp> = [150u32, 162, 600]
        .into_iter()
        .map(|pos_0b| {
            let p = pos_0b as usize;
            alt_seq[p] = if ref_seq[p] == b'A' { b'G' } else { b'A' };
            IndexSnp {
                chrom_id: 0,
                pos_0b,
                alt_base: alt_seq[p],
            }
        })
        .collect();
    let ctg = [IndexContig {
        name: "c1".into(),
        seq: ref_seq.clone(),
    }];
    let idx = VariantSplicedIndex::build(&ctg, &snps, &[]);
    let mut full_seeds = Vec::new();
    let mut alt_all = Vec::new();
    scan_ascii_syncmers_into(&ref_seq, 980, 0, VIRTUAL_COORD_BASE, &mut full_seeds);
    scan_ascii_syncmers_into(&alt_seq, 980, 0, VIRTUAL_COORD_BASE, &mut alt_all);
    full_seeds.extend(alt_all.into_iter().filter(|s| {
        let r = s.2 as usize;
        alt_seq[r..r + 21] != ref_seq[r..r + 21]
    }));
    let bucket_bits = idx.hash_index.as_view().primary.len().trailing_zeros();
    let oracle_hi = build_hash_index_from_seed_chunks(vec![full_seeds], bucket_bits);
    let (v1, v2) = (idx.hash_index.as_view(), oracle_hi.as_view());
    assert_eq!((v1.primary, v1.overflow), (v2.primary, v2.overflow));
}

#[test]
fn virtual_windows_reject_overlapping_or_abutting_exons_and_emit_only_junction_seeds() {
    use pulsar_core::aligner::{
        IndexContig, IndexTranscript, VIRTUAL_COORD_BASE, VariantSplicedIndex,
        validate_hash_index_view_chains,
    };
    use pulsar_core::seq::{SYNCMER_K, mix64};
    use pulsar_core::splicing::SpliceStrand;

    let seq: Vec<u8> = (0..4_000u64)
        .map(|i| b"ACGT"[(mix64(i ^ 0xA5A5_5A5A) & 3) as usize])
        .collect();
    let ctg = [IndexContig {
        name: "c1".into(),
        seq,
    }];
    let bad_txs = [
        vec![(500, 1_000), (1_000, 1_500)],
        vec![(500, 1_100), (1_000, 1_500)],
    ]
    .map(|exons| IndexTranscript {
        chrom_id: 0,
        strand: SpliceStrand::Forward,
        exons,
    });
    assert!(
        VariantSplicedIndex::build(&ctg, &[], &bad_txs)
            .virtual_windows
            .is_empty()
    );

    let good_tx = [IndexTranscript {
        chrom_id: 0,
        strand: SpliceStrand::Forward,
        exons: vec![(500, 1_000), (1_500, 2_000)],
    }];
    let idx = VariantSplicedIndex::build(&ctg, &[], &good_tx);
    assert_eq!(idx.virtual_windows.len(), 1);
    let view = idx.hash_index.as_view();
    assert!(validate_hash_index_view_chains(&view).is_ok());

    let (mut has_flank_50bp, mut has_far_120bp) = (false, false);
    for b in view.primary.iter().chain(view.overflow.iter()) {
        for rec in b.records {
            if !rec.is_control() && rec.flat_coord() >= VIRTUAL_COORD_BASE {
                let raw = rec.flat_coord() - VIRTUAL_COORD_BASE;
                let (win_id, tpl_pos) = ((raw >> 9) as usize, (raw & 0x1FF) as usize);
                let c = usize::from(idx.virtual_windows[win_id].segments[1].tpl_offset);
                let end = tpl_pos + SYNCMER_K;
                has_flank_50bp |= tpl_pos > c + 20 && tpl_pos <= c + 60;
                has_far_120bp |= end + 96 < c || tpl_pos > c + 96;
            }
        }
    }
    assert!(has_flank_50bp && !has_far_120bp);
}

#[test]
fn validate_hash_index_view_chains_rejects_oob_and_cyclic_overflow() {
    use pulsar_core::aligner::{
        IndexLimitError, PulsarHashIndex, VariantSplicedIndex, validate_hash_index_view_chains,
    };

    let base = PulsarHashIndex {
        primary: vec![PulsarHashBucket::EMPTY; 64],
        overflow: vec![PulsarHashBucket::EMPTY; 2],
    };
    let mut bad_pri = base.clone();
    bad_pri.primary[0].records[7] = PulsarHashRecord::new_chain_bloom(1, 2);
    assert_eq!(
        validate_hash_index_view_chains(&bad_pri.as_view()),
        Err(IndexLimitError::OverflowChainExhausted { index: 2, max: 2 })
    );
    assert_eq!(
        VariantSplicedIndex::try_from_prebuilt_hash(&[], &[], &[], bad_pri, 0).unwrap_err(),
        IndexLimitError::OverflowChainExhausted { index: 2, max: 2 }
    );
    let mut cyclic_ov = base;
    cyclic_ov.primary[0].records[7] = PulsarHashRecord::new_chain_bloom(1, 0);
    cyclic_ov.overflow[0].records[7] = PulsarHashRecord::new_chain_bloom(1, 1);
    cyclic_ov.overflow[1].records[7] = PulsarHashRecord::new_chain_bloom(1, 1);
    assert_eq!(
        validate_hash_index_view_chains(&cyclic_ov.as_view()),
        Err(IndexLimitError::OverflowChainExhausted { index: 1, max: 2 })
    );
    assert_eq!(
        VariantSplicedIndex::try_from_prebuilt_hash(&[], &[], &[], cyclic_ov, 0).unwrap_err(),
        IndexLimitError::OverflowChainExhausted { index: 1, max: 2 }
    );
}

#[test]
fn sort_key_low10_encodes_losing_mate_so_distinct_r2_mates_separate() {
    use pulsar_core::seq::mix64;

    let mk_read = |seed: u64| -> PackedRead2Bit {
        let seq: Vec<u8> = (0..100u64)
            .map(|i| b"ACGT"[(mix64(seed * 1_000 + i) & 3) as usize])
            .collect();
        PackedRead2Bit::from_ascii(&seq, &[b'I'; 100])
    };
    // Pick R1_A with the highest RY pivot hash46 among candidates so it is the winning mate
    let mut cands: Vec<PackedRead2Bit> = (1..=30).map(mk_read).collect();
    cands.sort_by_key(|r| extract_fragment_sort_key(r, r, 0).ry_pivot_hash());
    let r1_a = *cands.last().unwrap();
    let r2_x = cands[0];
    let r2_y = cands
        .iter()
        .copied()
        .find(|r| {
            let kx = extract_fragment_sort_key(&r1_a, &r2_x, 0);
            let ky = extract_fragment_sort_key(&r1_a, r, 0);
            kx.ry_pivot_hash() == ky.ry_pivot_hash()
                && ((kx.flags >> 2) & 0x3FF) != ((ky.flags >> 2) & 0x3FF)
        })
        .unwrap();

    let k_ax1 = extract_fragment_sort_key(&r1_a, &r2_x, 1);
    let k_ay = extract_fragment_sort_key(&r1_a, &r2_y, 2);
    let k_ax2 = extract_fragment_sort_key(&r1_a, &r2_x, 3);
    assert_eq!(k_ax1.ry_pivot_hash(), k_ay.ry_pivot_hash());
    assert_ne!(
        k_ax1.sort_key, k_ay.sort_key,
        "distinct losing mates R2_X != R2_Y must produce distinct sort_keys"
    );
    assert_eq!(k_ax1.sort_key, k_ax2.sort_key);
    let mut keys = [k_ax1, k_ay, k_ax2];
    keys.sort_by_key(|k| (k.sort_key, k.frag_id));
    assert!(
        (keys[0].frag_id == 1 && keys[1].frag_id == 3)
            || (keys[1].frag_id == 1 && keys[2].frag_id == 3),
        "identical (R1_A, R2_X) duplicates must sort adjacently"
    );
}

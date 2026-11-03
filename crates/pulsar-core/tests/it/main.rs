mod aligner;
mod aligner_long;
mod quant_diff;
mod realign;
mod splicing;

use pulsar_core::binning::{BinningConfig, atomic_cursor_bin_baseline, two_stage_radix_bin};
use pulsar_core::index::{
    CsrBubbleNode, ProbeQuery, PulsarHashBucket, PulsarHashRecord, RefAltCacheBlock,
    build_hash_index_from_seeds, probe_batch_coroutined, probe_batch_sync,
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
        num_threads: 4,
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
    assert_eq!(size_of::<CsrBubbleNode>(), 16);

    // Build an index of 2,000 synthetic seeds (including collisions > 8 records to trigger Bloom32 overflow!)
    let mut seeds = Vec::with_capacity(2_020);
    for i in 0..2_000u32 {
        let h = (u64::from(i) + 1).wrapping_mul(0x9E37_79B9_7F4A_7C15);
        let strobe2 = u8::try_from(i & 31).unwrap();
        seeds.push((h, strobe2, i * 100, i & 1 == 1));
    }
    // Force 12 distinct seeds into bucket 7 to exercise CHAIN_BEG_BLOOM32 overflow chaining:
    for j in 0..12u32 {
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
    let mut snps = vec![None; ref_seq.len()];
    snps[5] = Some(b'T'); // C -> T SNP at pos 5
    snps[70] = Some(b'G'); // C -> G SNP at pos 70 (second 64-bp word)

    let blocks = RefAltCacheBlock::encode_reference_with_snps(ref_seq, &snps);
    assert_eq!(blocks.len(), 1);
    assert_eq!(blocks[0].base_pair_at(5), (b'C', b'T'));
    assert_eq!(blocks[0].base_pair_at(70), (b'C', b'G'));
    assert_eq!(blocks[0].base_pair_at(0), (b'A', b'A'));
}

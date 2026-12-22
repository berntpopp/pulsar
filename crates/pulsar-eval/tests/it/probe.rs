//! `H2` kernel: 64 B bucket probing.

use pulsar_core::index::{ProbeQuery, PulsarHashBucket, PulsarHashRecord, RefAltCacheBlock};
use pulsar_eval::kernels::bucket_index::build_hash_index_from_seeds;
use pulsar_eval::kernels::probe_simd::{
    probe_batch_coroutined, probe_batch_sync, probe_query_checked,
};

#[test]
fn pulsar_hash_bucket_64b_layout_strict_tag_and_coroutine_parity() {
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

    // Query all seeds + 200 missing seeds + one query with the wrong strobe2 tag
    let mut queries = Vec::with_capacity(2_240);
    for &(h, s2, _, _) in &seeds {
        queries.push(ProbeQuery::new(h, s2));
    }
    for m in 0..200u64 {
        queries.push(ProbeQuery::new(
            m.wrapping_mul(0xBF58_476D_1CE4_E5B9) ^ 0xDEAD,
            9,
        ));
    }
    // Same syncmer as seed[0], other strobe2 tag: no hit
    let (h0, s2_0, coord0, _) = seeds[0];
    let other_strobe = ProbeQuery::new(h0, (s2_0 + 1) & 31);
    queries.push(other_strobe);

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
    let last = coro_hits.last().unwrap();
    assert!(last.iter().all(|r| r.flat_coord() != coord0));
    assert!(PulsarHashRecord::EMPTY.is_empty());
}

#[test]
fn seed_repeat_caps_return_err_when_crossed() {
    use pulsar_core::aligner::{
        IndexLimitError, MAX_SEED_OCCURRENCES, MAX_TAG_REPEAT_COPIES, try_cap_high_copy_tag_repeats,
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
    let q = ProbeQuery::new(0xCAFE_BABE_1234_5678, 0);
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
fn a_seed_with_512_copies_is_capped_and_chained() {
    let poly_seeds: Vec<(u64, u8, u32, bool)> = (0..512u32)
        .map(|i| (0xDEAD_BEEF_CAFE_1234, 0, i * 4, false))
        .collect();
    let hi = build_hash_index_from_seeds(&poly_seeds, 10);
    assert_eq!(hi.overflow.len(), 4);
    let hits = probe_batch_sync(&hi, &[ProbeQuery::new(0xDEAD_BEEF_CAFE_1234, 0)]);
    assert_eq!(hits[0].len(), 34);
}

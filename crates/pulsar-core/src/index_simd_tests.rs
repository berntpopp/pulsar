//! Scalar-reference vs AVX-512 parity for every probe kernel (AGENTS.md rule 5).

use super::*;
use crate::index::build_hash_index_from_seeds;
use crate::index_dense::DenseHashIndex;

/// Deterministic xorshift so the core crate needs no RNG dependency in unit tests.
fn next(s: &mut u64) -> u64 {
    *s ^= *s << 13;
    *s ^= *s >> 7;
    *s ^= *s << 17;
    *s
}

/// Records drawn from 4 tags x 4 `strobe2` values plus `EMPTY` and chain controls, so full-tag,
/// MCS-only, control and no-match lanes all occur.
fn random_record(s: &mut u64) -> PulsarHashRecord {
    let r = next(s);
    match r % 10 {
        0 => PulsarHashRecord::EMPTY,
        1 => {
            let (bloom, idx) = (
                u32::try_from(r >> 32).unwrap(),
                u32::try_from(r & 0xFFFF).unwrap(),
            );
            PulsarHashRecord::new_chain_bloom(bloom, idx)
        }
        _ => PulsarHashRecord::new_hit((r >> 4) & 3, ((r >> 6) & 3) as u8, r & 1 == 1, 77),
    }
}

fn random_query(s: &mut u64) -> ProbeQuery {
    let r = next(s);
    ProbeQuery::new(
        ((r & 3) << 9) | (r & !0x3FF_FFFF_FE00),
        ((r >> 2) & 3) as u8,
        r & 16 != 0,
    )
}

#[test]
fn chunk_and_bucket_masks_match_scalar_reference() {
    let mut s = 0x9E37_79B9_7F4A_7C15;
    for _ in 0..20_000 {
        let mut bucket = PulsarHashBucket::EMPTY;
        bucket
            .records
            .iter_mut()
            .for_each(|r| *r = random_record(&mut s));
        let q = random_query(&mut s);
        let len = (next(&mut s) % 9) as usize;
        let scalar = tag_match_mask_scalar(&bucket.records[..len], &q);
        assert_eq!(chunk_match_mask(&bucket.records[..len], &q), scalar);
        let step = probe_single_bucket_scalar(&bucket, &q);
        assert_eq!(probe_single_bucket(&bucket, &q).match_mask, step.match_mask);
        #[cfg(target_arch = "x86_64")]
        if std::arch::is_x86_feature_detected!("avx512f") {
            // SAFETY: `avx512f` support was verified just above.
            let chunk = unsafe { chunk_match_mask_avx512(&bucket.records[..len], &q) };
            // SAFETY: as above.
            let full = unsafe { probe_single_bucket_avx512(&bucket, &q) };
            assert_eq!(chunk, scalar);
            assert_eq!(
                (full.match_mask, full.next_overflow),
                (step.match_mask, step.next_overflow)
            );
        }
    }
}

#[test]
fn coroutine_counts_match_sync_on_scalar_and_simd_paths() {
    let mut s = 0xC0FF_EE00_1234_5678;
    let seeds: Vec<_> = (0..3_000).map(|i| (next(&mut s), 0u8, i, false)).collect();
    let chained = build_hash_index_from_seeds(&seeds, 6);
    let flat = build_hash_index_from_seeds(&seeds[..100], 12);
    let queries: Vec<_> = seeds
        .iter()
        .map(|x| ProbeQuery::new(x.0, 0, true))
        .collect();
    for idx in [&chained, &flat] {
        let want = probe_view_sync_count(idx.as_view(), &queries);
        assert!(want >= 100);
        assert_eq!(
            probe_view_coroutined_count::<4>(idx.as_view(), &queries),
            want
        );
        let scalar = probe_view_coroutined_count_scalar::<4>(idx.as_view(), &queries);
        assert_eq!(scalar, want);
    }
    assert!(chained.overflow.len() > 1 && flat.overflow.is_empty());
    let dense = DenseHashIndex::try_from_buckets(chained.as_view()).unwrap();
    for q in &queries {
        let b = q.bucket_index(dense.num_buckets());
        prefetch_dense_offsets(dense.as_view(), b);
        prefetch_dense_run(dense.as_view(), b);
    }
    assert_eq!(
        sa_binary_search_baseline_count(&[1, 3, 5], &[0, 1, 5, 6]),
        2
    );
}

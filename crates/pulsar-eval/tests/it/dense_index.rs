//! `.pidx` v3 dense table vs the 64 B bucket layout: identical hit lists (order, `max_hits`
//! cut-off, overflow chains, tag-repeat cap) for random and genome-like keys.

use pulsar_core::aligner::{
    IndexContig, IndexLimitError, MAX_SEED_OCCURRENCES, VIRTUAL_COORD_BASE, VariantSplicedIndex,
    validate_hash_index_view_chains,
};
use pulsar_core::index::{MAX_TAG_REPEAT_COPIES, ProbeQuery, PulsarHashBucket, PulsarHashRecord};
use pulsar_core::index_dense::{
    DenseHashIndex, DenseHashIndexView, probe_dense_into, validate_dense_hash_index,
};
use pulsar_core::seq::{PackedRead2Bit, mix64, scan_ascii_syncmers_into};
use pulsar_eval::kernels::bucket_index::{
    PulsarHashIndex, build_hash_index_from_seed_chunks, build_hash_index_from_seeds,
};
use pulsar_eval::kernels::probe_simd::{
    probe_batch_coroutined, probe_batch_sync, probe_query_checked, probe_query_into,
    probe_view_coroutined_count, probe_view_sync_count,
};
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;

type Seed = (u64, u8, u32, bool);

const CAPS: [usize; 11] = [0, 1, 6, 7, 8, 13, 14, 32, 34, 35, usize::MAX];

/// Random keys plus the hard cases: 60-copy repeats (over the 34-copy tag cap), a 200-record
/// bucket with shared `tag25` but distinct `strobe2`, and missing keys.
fn random_seeds(rng: &mut ChaCha8Rng, n: usize) -> Vec<Seed> {
    let mut seeds: Vec<Seed> = (0..n)
        .map(|_| {
            (
                rng.r#gen(),
                rng.gen_range(0..32),
                rng.gen_range(0..0xF000_0000),
                rng.r#gen(),
            )
        })
        .collect();
    for _ in 0..40 {
        let (h, s2) = (rng.r#gen::<u64>(), rng.gen_range(0..4u8));
        let copies = rng.gen_range(1..60);
        seeds.extend((0..copies).map(|_| (h, s2, rng.gen_range(0..0xF000_0000), rng.r#gen())));
    }
    for j in 0..200u32 {
        let h = (3 << 34) | (u64::from(j % 13) << 15);
        seeds.push((h, (j % 32) as u8, 1_000 + j, false));
    }
    seeds
}

fn queries_for(seeds: &[Seed], rng: &mut ChaCha8Rng) -> Vec<ProbeQuery> {
    let mut qs = Vec::new();
    for &(h, s2, _, _) in seeds {
        qs.push(ProbeQuery::new(h, s2));
        qs.push(ProbeQuery::new(h, (s2 + 1) & 31));
        qs.push(ProbeQuery::new(h, 0));
    }
    qs.extend((0..500).map(|_| ProbeQuery::new(rng.r#gen(), rng.gen_range(0..32))));
    qs
}

fn assert_probe_parity(old: &PulsarHashIndex, dense: DenseHashIndexView<'_>, qs: &[ProbeQuery]) {
    let (mut a, mut b) = (Vec::new(), Vec::new());
    for q in qs {
        for cap in CAPS {
            a.clear();
            b.clear();
            let na = probe_query_into(old.as_view(), q, cap, &mut a);
            let nb = probe_dense_into(dense, q, cap, &mut b);
            assert_eq!((na, &a), (nb, &b), "hash {:#x} cap {cap}", q.hash);
        }
    }
}

#[test]
fn dense_table_returns_identical_hits_for_random_keys_and_chains() {
    let mut rng = ChaCha8Rng::seed_from_u64(0xD3_75E);
    for bits in [6, 8, 12] {
        let seeds = random_seeds(&mut rng, 20_000);
        let old = build_hash_index_from_seeds(&seeds, bits);
        assert!(old.overflow.len() > 1);
        let dense = DenseHashIndex::try_from_buckets(old.as_view()).unwrap();
        assert!(validate_dense_hash_index(&dense.as_view()).is_ok());
        assert_eq!(dense.num_buckets(), 1 << bits);
        let held = old.primary.iter().chain(&old.overflow);
        let held = held.flat_map(|b| b.records).filter(|r| !r.is_control());
        assert_eq!(dense.records.len(), held.count());
        let qs = queries_for(&seeds, &mut rng);
        assert_probe_parity(&old, dense.as_view(), &qs);
        let (sync, coro) = (
            probe_batch_sync(&old, &qs),
            probe_batch_coroutined::<8>(&old, &qs),
        );
        assert_eq!(sync, coro);
        let total: usize = sync.iter().map(Vec::len).sum();
        assert_eq!(probe_view_sync_count(old.as_view(), &qs), total);
        assert_eq!(probe_view_coroutined_count::<8>(old.as_view(), &qs), total);
    }
}

#[test]
fn dense_table_matches_bucket_oracle_on_genome_like_keys() {
    let mut rng = ChaCha8Rng::seed_from_u64(0x6E_40E);
    let unit: Vec<u8> = (0..300).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect();
    let mut seq: Vec<u8> = Vec::new();
    for _ in 0..60 {
        seq.extend((0..400).map(|_| b"ACGT"[rng.gen_range(0..4)]));
        seq.extend_from_slice(&unit); // dispersed 300 bp repeat: > MAX_SEED_OCCURRENCES copies
    }
    let ctg = [IndexContig {
        name: "c1".into(),
        seq: seq.clone(),
    }];
    let idx = VariantSplicedIndex::build(&ctg, &[], &[]);
    let mut seeds = Vec::new();
    scan_ascii_syncmers_into(&seq, seq.len() - 20, 0, VIRTUAL_COORD_BASE, &mut seeds);
    let bits = idx.hash_index.num_buckets().trailing_zeros();
    let old = build_hash_index_from_seed_chunks(vec![seeds.clone()], bits);
    assert_eq!(
        idx.hash_index,
        DenseHashIndex::try_from_buckets(old.as_view()).unwrap()
    );
    let qs: Vec<_> = seeds.iter().map(|s| ProbeQuery::new(s.0, 0)).collect();
    assert_probe_parity(&old, idx.hash_index.as_view(), &qs);
    let mut out = Vec::new();
    let deep = qs.iter().map(|q| {
        out.clear();
        probe_dense_into(idx.hash_index.as_view(), q, MAX_SEED_OCCURRENCES, &mut out)
    });
    assert!(deep.max().unwrap() > MAX_SEED_OCCURRENCES);
}

#[test]
fn probe_checked_reports_seed_occurrence_cap() {
    let seeds: Vec<Seed> = (0..40)
        .map(|i| (0xCAFE_BABE_1234_5678, 0, i, false))
        .collect();
    let hi = build_hash_index_from_seeds(&seeds, 8);
    let q = ProbeQuery::new(0xCAFE_BABE_1234_5678, 0);
    let mut out = Vec::new();
    assert_eq!(probe_query_checked(hi.as_view(), &q, 40, &mut out), Ok(34));
    out.clear();
    assert!(matches!(
        probe_query_checked(hi.as_view(), &q, 13, &mut out),
        Err(IndexLimitError::SeedOccurrenceCapExceeded {
            hits: 14,
            max: 13,
            ..
        })
    ));
    assert_eq!(MAX_TAG_REPEAT_COPIES, 34);
}

#[test]
fn bucket_chain_and_dense_offset_validation_reject_corrupt_tables() {
    let base = PulsarHashIndex {
        primary: vec![PulsarHashBucket::EMPTY; 64],
        overflow: vec![PulsarHashBucket::EMPTY; 2],
    };
    let mut bad_pri = base.clone();
    bad_pri.primary[0].records[7] = PulsarHashRecord::new_chain_bloom(1, 2);
    let oob = IndexLimitError::OverflowChainExhausted { index: 2, max: 2 };
    assert_eq!(
        validate_hash_index_view_chains(&bad_pri.as_view()),
        Err(oob.clone())
    );
    assert_eq!(
        DenseHashIndex::try_from_buckets(bad_pri.as_view()),
        Err(oob)
    );
    let mut cyclic_ov = base;
    cyclic_ov.primary[0].records[7] = PulsarHashRecord::new_chain_bloom(1, 0);
    cyclic_ov.overflow[0].records[7] = PulsarHashRecord::new_chain_bloom(1, 1);
    cyclic_ov.overflow[1].records[7] = PulsarHashRecord::new_chain_bloom(1, 1);
    let cyc = IndexLimitError::OverflowChainExhausted { index: 1, max: 2 };
    assert_eq!(
        validate_hash_index_view_chains(&cyclic_ov.as_view()),
        Err(cyc.clone())
    );
    assert_eq!(
        DenseHashIndex::try_from_buckets(cyclic_ov.as_view()),
        Err(cyc)
    );

    let rec = PulsarHashRecord::new_hit(1, 0, false, 7);
    let ok = DenseHashIndex {
        offsets: (0..=64).map(|b| u32::from(b >= 10)).collect(),
        records: vec![rec],
    };
    assert!(validate_dense_hash_index(&ok.as_view()).is_ok());
    for bad in [
        DenseHashIndex {
            offsets: vec![0; 33],
            records: Vec::new(),
        },
        DenseHashIndex {
            records: Vec::new(),
            ..ok.clone()
        },
        DenseHashIndex {
            offsets: (0..=64).map(|b| u32::from(b != 0 && b != 20)).collect(),
            ..ok.clone()
        },
        DenseHashIndex {
            offsets: vec![1; 65],
            ..ok
        },
    ] {
        assert!(validate_dense_hash_index(&bad.as_view()).is_err());
        let r = VariantSplicedIndex::try_from_prebuilt_hash(&[], &[], &[], bad, 0);
        assert!(r.is_err());
    }
}

#[test]
fn rna_u_reference_and_windowed_alt_seed_scan_parity() {
    use pulsar_core::aligner::{AlignConfig, IndexSnp, align_pair_mates};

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
    let bucket_bits = idx.hash_index.num_buckets().trailing_zeros();
    let oracle_hi = build_hash_index_from_seed_chunks(vec![full_seeds], bucket_bits);
    let oracle = DenseHashIndex::try_from_buckets(oracle_hi.as_view());
    assert_eq!(Ok(&idx.hash_index), oracle.as_ref());
}

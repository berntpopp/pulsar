//! `H1` kernel: fragment sort key and radix binning.

use pulsar_core::seq::PackedRead2Bit;
use pulsar_eval::kernels::binning::{
    BinningConfig, atomic_cursor_bin_baseline, two_stage_radix_bin,
};
use pulsar_eval::kernels::sort_key::{BucketSortKey, extract_fragment_sort_key};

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

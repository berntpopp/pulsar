//! `.pidx` v3 / legacy v2 file round trips, corruption guards and `HugePageBuffer`.

use std::io::Write as _;
use std::path::Path;
use std::{fs, io};

use pulsar_core::index::zerocopy::IntoBytes;
use pulsar_core::index::{
    PulsarHashBucket, PulsarHashIndexView, PulsarHashRecord, RefAltCacheBlock,
};
use pulsar_core::index_dense::{DenseHashIndex, DenseHashIndexView};
use pulsar_core::ref_planes::ChromPlanes;

use super::{
    HugePageBuffer, PIDX_MAGIC, PIDX_MAGIC_V2, PageMode, read_pidx_chrom_planes,
    read_pidx_meta_from_file, read_pidx_tables, write_pidx_stream, write_pidx_with_meta,
    write_pidx_with_planes,
};

/// Write a legacy v2 `.pidx` (64 B bucket tables, no metadata); kept to test the v2 -> v3 migration.
fn write_pidx_raw_tables(
    path: &Path,
    primary: &[PulsarHashBucket],
    overflow: &[PulsarHashBucket],
    block_slices: &[&[RefAltCacheBlock]],
    counts: (u64, u64),
) -> io::Result<()> {
    let tables: [&[u8]; 2] = [primary.as_bytes(), overflow.as_bytes()];
    let hash = (PIDX_MAGIC_V2, primary.len() as u64, overflow.len() as u64);
    let n: u64 = block_slices.iter().map(|s| s.len() as u64).sum();
    write_pidx_stream(path, (hash, &tables), (n, counts.0, counts.1), &[], |w| {
        block_slices
            .iter()
            .try_for_each(|s| w.write_all(s.as_bytes()))
    })
}

#[test]
fn pidx_roundtrip_and_corruption_guards() -> io::Result<()> {
    let tmp = std::env::temp_dir().join(format!("pulsar_idx_rt_{}.pidx", std::process::id()));
    let mut b0 = PulsarHashBucket::EMPTY;
    b0.records[0] = PulsarHashRecord::new_hit(7, 3, false, 123_456);
    let primary = vec![b0; 64];
    let overflow = vec![PulsarHashBucket::EMPTY; 2];
    let buckets = PulsarHashIndexView {
        primary: &primary,
        overflow: &overflow,
    };
    let dense = DenseHashIndex::try_from_buckets(buckets).expect("valid buckets");
    let ref_seq = b"ACGT".repeat(32);
    let blocks = RefAltCacheBlock::encode_ref_alt_slices(&ref_seq, &ref_seq);
    let block_slices = [blocks.as_slice()];

    write_pidx_with_meta(
        &tmp,
        dense.as_view(),
        &block_slices,
        (42, 19),
        b"pidx-fp-v1",
    )?;
    assert_eq!(read_pidx_meta_from_file(&tmp)?, b"pidx-fp-v1");
    let (hdr, read) = read_pidx_tables(&tmp)?;
    assert_eq!(hdr.magic, PIDX_MAGIC);
    assert_eq!(hdr.total_seeds, 42);
    assert_eq!(hdr.reserved[0], (1u64 << 63) + 19);
    assert_eq!(read, dense);
    assert_eq!(read.as_view().bucket(0)[0].flat_coord(), 123_456);
    let planes = read_pidx_chrom_planes(&tmp, &[blocks.len()])?;
    assert_eq!(planes[0].to_blocks(), blocks);

    check_v2_migration(&tmp, (&primary, &overflow), &blocks, &dense)?;
    let _ = fs::remove_file(&tmp);
    Ok(())
}

#[test]
fn hugepage_buffer_rejects_overflow_and_roundtrips_buckets() -> io::Result<()> {
    let mut b0 = PulsarHashBucket::EMPTY;
    b0.records[0] = PulsarHashRecord::new_hit(7, 3, false, 123_456);
    assert!(HugePageBuffer::<u64>::new_zeroed(usize::MAX, PageMode::Standard4K).is_err());
    let mut hbuf = HugePageBuffer::<PulsarHashBucket>::new_zeroed(8, PageMode::Standard4K)?;
    assert_eq!(hbuf.len(), 8);
    assert!(!hbuf.is_empty());
    hbuf.as_mut_slice()[0] = b0;
    assert_eq!(hbuf.as_slice()[0].records[0].flat_coord(), 123_456);
    Ok(())
}

#[test]
fn pidx_blocks_stream_into_per_contig_planes() -> io::Result<()> {
    let tmp = std::env::temp_dir().join(format!("pulsar_planes_{}.pidx", std::process::id()));
    let r1 = b"ACGTN".repeat(1_700_000); // 66,407 blocks: more than one 65,536-block read piece
    let mut a2 = b"TTGCA".repeat(41);
    let r2 = a2.clone();
    a2[150] = b'A';
    let (b1, b2) = (
        RefAltCacheBlock::encode_ref_alt_slices(&r1, &r1),
        RefAltCacheBlock::encode_ref_alt_slices(&r2, &a2),
    );
    let primary = vec![PulsarHashBucket::EMPTY; 64];
    write_pidx_raw_tables(&tmp, &primary, &[], &[&b1, &b2], (0, 0))?;
    let planes = read_pidx_chrom_planes(&tmp, &[b1.len(), b2.len()])?;
    assert!(read_pidx_chrom_planes(&tmp, &[b1.len(), b2.len() + 1]).is_err());
    let _ = fs::remove_file(&tmp);
    assert_eq!(planes.len(), 2);
    assert_eq!(
        (planes[0].to_blocks(), planes[1].to_blocks()),
        (b1.clone(), b2.clone())
    );
    assert_eq!(planes[0].heap_bytes(), b1.len() * 32); // no ALT planes stored for an ALT-free contig
    assert_eq!(planes[1].heap_bytes(), b2.len() * 64);
    Ok(())
}

/// A legacy v2 file converts exactly at load.
fn check_v2_migration(
    tmp: &Path,
    (primary, overflow): (&[PulsarHashBucket], &[PulsarHashBucket]),
    blocks: &[RefAltCacheBlock],
    dense: &DenseHashIndex,
) -> io::Result<()> {
    let block_slices = [blocks];
    write_pidx_raw_tables(tmp, primary, overflow, &block_slices, (42, 19))?;
    let (hdr2, dense2) = read_pidx_tables(tmp)?;
    assert_eq!((hdr2.magic, &dense2), (PIDX_MAGIC_V2, dense));
    assert_eq!(
        read_pidx_chrom_planes(tmp, &[blocks.len()])?[0].to_blocks(),
        blocks
    );
    verify_corrupt_pidx_tables(tmp, primary, overflow, blocks);
    Ok(())
}

fn verify_corrupt_pidx_tables(
    tmp: &Path,
    primary: &[PulsarHashBucket],
    overflow: &[PulsarHashBucket],
    blocks: &[RefAltCacheBlock],
) {
    let block_slices = [blocks];
    let mut bad_pri = primary.to_vec();
    bad_pri[0].records[7] = PulsarHashRecord::new_chain_bloom(0, 5);
    let _ = write_pidx_raw_tables(tmp, &bad_pri, overflow, &block_slices, (42, 0));
    assert!(read_pidx_tables(tmp).is_err());

    let mut bad_ov = overflow.to_vec();
    bad_ov[0].records[7] = PulsarHashRecord::new_chain_bloom(0, 0);
    let _ = write_pidx_raw_tables(tmp, primary, &bad_ov, &block_slices, (42, 0));
    assert!(read_pidx_tables(tmp).is_err());

    let _ = write_pidx_raw_tables(
        tmp,
        &vec![primary[0]; 100],
        overflow,
        &block_slices,
        (42, 0),
    );
    assert!(read_pidx_tables(tmp).is_err());

    let records = vec![PulsarHashRecord::new_hit(1, 0, false, 9); 2];
    let offsets: Vec<u32> = (0..=64u32).map(|b| [0, 2, 1][b.min(2) as usize]).collect();
    let bad_dense = DenseHashIndexView {
        offsets: &offsets,
        records: &records,
    };
    let _ = write_pidx_with_meta(tmp, bad_dense, &block_slices, (42, 0), &[]);
    assert!(read_pidx_tables(tmp).is_err());

    let _ = fs::write(tmp, b"short");
    assert!(read_pidx_tables(tmp).is_err());
    let _ = fs::write(tmp, [0u8; 128]);
    assert!(read_pidx_tables(tmp).is_err());
}

#[test]
fn write_pidx_with_planes_matches_write_pidx_with_meta_byte_for_byte() -> io::Result<()> {
    let pid = std::process::id();
    let p_meta = std::env::temp_dir().join(format!("pulsar_pidx_meta_{pid}.pidx"));
    let p_planes = std::env::temp_dir().join(format!("pulsar_pidx_planes_{pid}.pidx"));
    let mut b0 = PulsarHashBucket::EMPTY;
    b0.records[0] = PulsarHashRecord::new_hit(11, 5, true, 98_765);
    let primary = vec![b0; 64];
    let dense = DenseHashIndex::try_from_buckets(PulsarHashIndexView {
        primary: &primary,
        overflow: &[],
    })
    .expect("valid buckets");
    // Mix a large RefOnly contig (> 65,536-block streaming chunk) with a Dual (ALT != REF) contig.
    let r1 = b"ACGTN".repeat(1_700_000);
    let mut a2 = b"TTGCA".repeat(41);
    let r2 = a2.clone();
    a2[150] = b'A';
    let b1 = RefAltCacheBlock::encode_ref_alt_slices(&r1, &r1);
    let b2 = RefAltCacheBlock::encode_ref_alt_slices(&r2, &a2);
    let pl1 = ChromPlanes::from_blocks(&b1);
    let pl2 = ChromPlanes::from_blocks(&b2);
    assert!(matches!(pl1, ChromPlanes::RefOnly(_)));
    assert!(matches!(pl2, ChromPlanes::Dual(_)));

    write_pidx_with_meta(&p_meta, dense.as_view(), &[&b1, &b2], (123, 7), b"meta-v3")?;
    write_pidx_with_planes(
        &p_planes,
        dense.as_view(),
        &[&pl1, &pl2],
        (123, 7),
        b"meta-v3",
    )?;
    let (bytes_meta, bytes_planes) = (fs::read(&p_meta)?, fs::read(&p_planes)?);
    let _ = fs::remove_file(&p_meta);
    let _ = fs::remove_file(&p_planes);
    assert_eq!(bytes_planes, bytes_meta);
    Ok(())
}

/// IO-8: a flipped bit anywhere in the file fails the load instead of changing alignments.
#[test]
fn every_flipped_bit_of_a_pidx_is_refused() -> io::Result<()> {
    let tmp = std::env::temp_dir().join(format!("pulsar_pidx_flip_{}.pidx", std::process::id()));
    let mut b0 = PulsarHashBucket::EMPTY;
    b0.records[0] = PulsarHashRecord::new_hit(7, 3, false, 123_456);
    let primary = vec![b0; 64];
    let buckets = PulsarHashIndexView {
        primary: &primary,
        overflow: &[],
    };
    let dense = DenseHashIndex::try_from_buckets(buckets).expect("valid buckets");
    let blocks = RefAltCacheBlock::encode_ref_alt_slices(&[b'C'; 300], &[b'C'; 300]);
    write_pidx_with_meta(&tmp, dense.as_view(), &[&blocks], (64, 0), b"meta")?;
    let load = || {
        read_pidx_meta_from_file(&tmp)?;
        read_pidx_tables(&tmp)?;
        read_pidx_chrom_planes(&tmp, &[blocks.len()])
    };
    assert!(load().is_ok());
    let good = fs::read(&tmp)?;
    for i in 0..good.len() {
        let mut bad = good.clone();
        bad[i] ^= 1 << (i % 8);
        fs::write(&tmp, &bad)?;
        assert!(load().is_err(), "byte {i} of {}", good.len());
    }
    fs::remove_file(&tmp)
}

#[test]
fn huge_advised_zeroed_handles_zero_zst_small_exact_2m_and_large() {
    assert_eq!(super::huge_advised_zeroed::<u64>(0), [0u64; 0]);
    assert_eq!(super::huge_advised_zeroed::<()>(5).len(), 5);
    for n in [17usize, 1 << 18, (5 << 17) + 3] {
        let v = super::huge_advised_zeroed::<u64>(n);
        assert_eq!(v.len(), n);
        assert!(v.iter().all(|&x| x == 0));
    }
}

#[test]
fn pidx_magic_errors_name_unsupported_versions() {
    let hdr = |magic: [u8; 8]| pulsar_core::index::PidxHeader {
        magic,
        num_primary: 64,
        num_overflow: 0,
        num_blocks: 0,
        total_seeds: 0,
        meta_len: 0,
        reserved: [0; 2],
    };
    let msg = |m| {
        super::parse_pidx_counts(&hdr(m), 0)
            .err()
            .map(|e| e.to_string())
            .unwrap_or_default()
    };
    assert!(msg(*b"PULSAR\x04\x00").contains("unsupported .pidx version 4"));
    assert!(msg(*b"NOTPIDX\x00").contains("invalid .pidx magic header"));
}

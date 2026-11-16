//! `.pidx` v3 / legacy v2 file round trips, corruption guards and `HugePageBuffer`.

use std::fs;
use std::path::Path;

use pulsar_core::index::{
    PulsarHashBucket, PulsarHashIndexView, PulsarHashRecord, RefAltCacheBlock,
};
use pulsar_core::index_dense::{DenseHashIndex, DenseHashIndexView};
use pulsar_io::hugepage::{
    HugePageBuffer, MmapFile, PIDX_MAGIC, PIDX_MAGIC_V2, PageMode, read_pidx_chrom_planes,
    read_pidx_meta, read_pidx_tables, view_pidx_tables, write_pidx_raw_tables,
    write_pidx_with_meta,
};

#[test]
fn zero_copy_pidx_mmap_roundtrip_and_corruption_guards() -> std::io::Result<()> {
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
    let m = MmapFile::open_huge(&tmp)?;
    assert!(!m.is_empty());
    assert!(m.len() >= 64);
    assert_eq!(read_pidx_meta(&m)?, b"pidx-fp-v1");
    let (hdr, view, blk) = view_pidx_tables(&m)?;
    assert_eq!(hdr.magic, PIDX_MAGIC);
    assert_eq!(hdr.total_seeds, 42);
    assert_eq!(hdr.reserved[0], (1u64 << 63) + 19);
    assert_eq!(
        (view.offsets, view.records),
        (&dense.offsets[..], &dense.records[..])
    );
    assert_eq!(blk, &blocks[..]);
    assert_eq!(view.bucket(0)[0].flat_coord(), 123_456);
    assert_eq!(read_pidx_tables(&tmp)?.1, dense);
    let planes = read_pidx_chrom_planes(&tmp, &[blocks.len()])?;
    assert_eq!(planes[0].to_blocks(), blocks);

    check_v2_migration(&tmp, (&primary, &overflow), &blocks, &dense)?;
    let _ = fs::remove_file(&tmp);
    Ok(())
}

#[test]
fn hugepage_buffer_rejects_overflow_and_roundtrips_buckets() -> std::io::Result<()> {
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
fn pidx_blocks_stream_into_per_contig_planes() -> std::io::Result<()> {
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

/// A legacy v2 file converts exactly at load; it has no zero-copy view.
fn check_v2_migration(
    tmp: &Path,
    (primary, overflow): (&[PulsarHashBucket], &[PulsarHashBucket]),
    blocks: &[RefAltCacheBlock],
    dense: &DenseHashIndex,
) -> std::io::Result<()> {
    let block_slices = [blocks];
    write_pidx_raw_tables(tmp, primary, overflow, &block_slices, (42, 19))?;
    let (hdr2, dense2) = read_pidx_tables(tmp)?;
    assert_eq!((hdr2.magic, &dense2), (PIDX_MAGIC_V2, dense));
    assert!(MmapFile::open_huge(tmp).is_ok_and(|m| view_pidx_tables(&m).is_err()));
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
    assert!(MmapFile::open_huge(tmp).is_ok_and(|m| view_pidx_tables(&m).is_err()));
    assert!(read_pidx_tables(tmp).is_err());

    let _ = fs::write(tmp, b"short");
    assert!(MmapFile::open_huge(tmp).is_err());
    let _ = fs::write(tmp, [0u8; 128]);
    assert!(MmapFile::open_huge(tmp).is_ok_and(|m| view_pidx_tables(&m).is_err()));
}

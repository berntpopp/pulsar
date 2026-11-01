use pulsar_io::hugepage::{HugePageBuffer, PageMode};

#[test]
fn hugepage_mmap_buffer_allocates_64b_aligned_zeroed_slices() {
    for mode in [PageMode::Standard4K, PageMode::TransparentHuge2M] {
        let mut buf: HugePageBuffer<u64> = HugePageBuffer::new_zeroed(65_536, mode).unwrap();
        assert_eq!(buf.len(), 65_536);
        assert_eq!(buf.as_slice().as_ptr() as usize % 64, 0);
        buf.as_mut_slice()[0] = 0xCAFE_BABE_1234_5678;
        buf.as_mut_slice()[65_535] = 0xDEAD_BEEF_8765_4321;
        assert_eq!(buf.as_slice()[0], 0xCAFE_BABE_1234_5678);
        assert_eq!(buf.as_slice()[65_535], 0xDEAD_BEEF_8765_4321);
    }
}

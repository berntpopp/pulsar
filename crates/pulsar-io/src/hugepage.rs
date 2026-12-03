//! Linux `mmap` / `HugePage` (`MADV_HUGEPAGE`, `MADV_NOHUGEPAGE`, `MAP_HUGETLB`) buffer backing.
#![allow(
    unsafe_code,
    reason = "OS-level anonymous and file-backed mmap/madvise/munmap for 2 MiB HugePage STLB elimination"
)]

use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::marker::PhantomData;
use std::os::fd::AsRawFd;
use std::path::Path;
use std::ptr::NonNull;

use pulsar_core::index::rayon::prelude::*;
pub use pulsar_core::index::{PIDX_MAGIC, PIDX_MAGIC_V2, PidxHeader};
use pulsar_core::index::{
    PulsarHashBucket, PulsarHashIndexView, PulsarHashRecord, RefAltCacheBlock,
    zerocopy::{FromBytes, FromZeros, IntoBytes},
};
use pulsar_core::index_dense::{DenseHashIndex, DenseHashIndexView, validate_dense_hash_index};
use pulsar_core::ref_planes::ChromPlanes;

use crate::retry_io::{RetryIo, retry_read_exact_at};

const HUGE_PAGE_2M: usize = 2 * 1024 * 1024;

/// Virtual memory page backing policy for large index buffers (Smoke Test 2).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PageMode {
    /// Force 4 KiB standard pages (`MADV_NOHUGEPAGE`) to measure baseline 4KB STLB walk cost.
    Standard4K,
    /// 2 MiB-aligned `mmap` advised with `MADV_HUGEPAGE` (with optional `MAP_HUGETLB` fast path).
    TransparentHuge2M,
}

/// Page-aligned zero-initialized buffer for `Copy` POD structures (`PulsarHashBucket`, etc.).
#[derive(Debug)]
pub struct HugePageBuffer<T: Copy> {
    ptr: NonNull<T>,
    len: usize,
    raw_ptr: *mut libc::c_void,
    raw_map_bytes: usize,
    _marker: PhantomData<T>,
}

// SAFETY: `HugePageBuffer<T>` owns an exclusive anonymous `mmap` region containing `T: Copy + Send + Sync`.
unsafe impl<T: Copy + Send> Send for HugePageBuffer<T> {}
// SAFETY: Shared `&HugePageBuffer<T>` hands out `&[T]` only when `T: Sync`.
unsafe impl<T: Copy + Sync> Sync for HugePageBuffer<T> {}

impl<T: Copy> HugePageBuffer<T> {
    /// Allocate `len` zero-initialized elements backed by `mode` (`Standard4K` or `TransparentHuge2M`).
    pub fn new_zeroed(len: usize, mode: PageMode) -> io::Result<Self>
    where
        T: FromZeros,
    {
        if size_of::<T>() == 0 || align_of::<T>() > HUGE_PAGE_2M {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "HugePageBuffer requires non-ZST element with alignment <= 2 MiB",
            ));
        }
        let byte_len = len
            .checked_mul(size_of::<T>())
            .ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "HugePageBuffer allocation size overflow",
                )
            })?
            .max(4096);
        let (ptr, raw_ptr, raw_map_bytes) = alloc_zeroed_region::<T>(byte_len, mode)?;
        Ok(Self {
            ptr,
            len,
            raw_ptr,
            raw_map_bytes,
            _marker: PhantomData,
        })
    }

    /// Number of elements of type `T`.
    #[inline]
    #[must_use]
    pub const fn len(&self) -> usize {
        self.len
    }

    /// Return `true` iff `len == 0`.
    #[inline]
    #[must_use]
    pub const fn is_empty(&self) -> bool {
        self.len == 0
    }

    /// Shared slice view over the mapped region.
    #[inline]
    #[must_use]
    pub const fn as_slice(&self) -> &[T] {
        // SAFETY: `self.ptr` points to `self.len` valid zero-initialized `T` elements for `&self`.
        unsafe { core::slice::from_raw_parts(self.ptr.as_ptr(), self.len) }
    }

    /// Exclusive mutable slice view over the mapped region.
    #[inline]
    #[must_use]
    pub const fn as_mut_slice(&mut self) -> &mut [T] {
        // SAFETY: `&mut self` guarantees exclusive access to `self.len` valid `T` elements.
        unsafe { core::slice::from_raw_parts_mut(self.ptr.as_ptr(), self.len) }
    }
}

impl<T: Copy> Drop for HugePageBuffer<T> {
    fn drop(&mut self) {
        // SAFETY: `self.raw_ptr` and `self.raw_map_bytes` came directly from `libc::mmap`.
        unsafe {
            let _ = libc::munmap(self.raw_ptr, self.raw_map_bytes);
        }
    }
}

fn alloc_zeroed_region<T: Copy + FromZeros>(
    byte_len: usize,
    mode: PageMode,
) -> io::Result<(NonNull<T>, *mut libc::c_void, usize)> {
    if mode == PageMode::TransparentHuge2M
        && let Some((raw_ptr, map_bytes)) = try_map_hugetlb(byte_len)
    {
        // SAFETY: `raw_ptr` is 2 MiB-aligned (`>= align_of::<T>()`) and non-null.
        let typed = unsafe { NonNull::new_unchecked(raw_ptr.cast::<T>()) };
        return Ok((typed, raw_ptr, map_bytes));
    }
    let raw_map_bytes = byte_len.checked_add(HUGE_PAGE_2M).ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            "HugePageBuffer allocation size overflow",
        )
    })?;
    // SAFETY: Anonymous private `mmap` with fd = -1 has no aliasing and initializes pages to zero.
    let raw_ptr = unsafe {
        libc::mmap(
            core::ptr::null_mut(),
            raw_map_bytes,
            libc::PROT_READ | libc::PROT_WRITE,
            libc::MAP_PRIVATE | libc::MAP_ANONYMOUS,
            -1,
            0,
        )
    };
    if raw_ptr == libc::MAP_FAILED {
        return Err(io::Error::last_os_error());
    }
    let align_off = raw_ptr.addr().wrapping_neg() & (HUGE_PAGE_2M - 1);
    debug_assert!(align_off + byte_len <= raw_map_bytes);
    let aligned_void = raw_ptr
        .cast::<u8>()
        .wrapping_add(align_off)
        .cast::<libc::c_void>();
    let aligned_bytes = (byte_len + 4095) & !4095;
    let advice = match mode {
        PageMode::Standard4K => libc::MADV_NOHUGEPAGE,
        PageMode::TransparentHuge2M => libc::MADV_HUGEPAGE,
    };
    // SAFETY: `aligned_void .. aligned_void + aligned_bytes` lies strictly inside `raw_ptr .. raw_ptr + raw_map_bytes`.
    unsafe {
        let _ = libc::madvise(aligned_void, aligned_bytes, advice);
    }
    // SAFETY: `aligned_void` is non-null and 2 MiB-aligned (`>= align_of::<T>()`).
    let ptr = unsafe { NonNull::new_unchecked(aligned_void.cast::<T>()) };
    Ok((ptr, raw_ptr, raw_map_bytes))
}

fn try_map_hugetlb(byte_len: usize) -> Option<(*mut libc::c_void, usize)> {
    let map_bytes = byte_len.checked_add(HUGE_PAGE_2M - 1)? & !(HUGE_PAGE_2M - 1);
    let base = libc::MAP_PRIVATE | libc::MAP_ANONYMOUS | libc::MAP_HUGETLB;
    for flags in [base | (21 << libc::MAP_HUGE_SHIFT), base] {
        // SAFETY: Probes explicit 2 MiB `MAP_HUGETLB` first, falling back to default `MAP_HUGETLB`.
        let ptr = unsafe {
            libc::mmap(
                core::ptr::null_mut(),
                map_bytes,
                libc::PROT_READ | libc::PROT_WRITE,
                flags,
                -1,
                0,
            )
        };
        if ptr != libc::MAP_FAILED {
            return Some((ptr, map_bytes));
        }
    }
    None
}

/// Read-only `MADV_HUGEPAGE`-advised file mapping for zero-copy `.pidx` index views (tests only;
/// `align` loads through [`read_pidx_tables`]).
#[derive(Debug)]
pub struct MmapFile {
    ptr: NonNull<u8>,
    len: usize,
}

// SAFETY: Read-only private file mapping has no mutable aliasing across threads.
unsafe impl Send for MmapFile {}
// SAFETY: Shared `&MmapFile` exposes only immutable `&[u8]` slices.
unsafe impl Sync for MmapFile {}

impl MmapFile {
    /// Open `path` as a read-only private `mmap` region advised with `MADV_HUGEPAGE` + `MADV_WILLNEED`.
    pub fn open_huge(path: &Path) -> io::Result<Self> {
        let file = File::open(path)?;
        let len = usize::try_from(file.metadata()?.len()).unwrap_or(0);
        if len < size_of::<PidxHeader>() {
            return Err(invalid_pidx("truncated .pidx file"));
        }
        // SAFETY: Read-only private mapping of a valid open file descriptor.
        let raw = unsafe {
            libc::mmap(
                core::ptr::null_mut(),
                len,
                libc::PROT_READ,
                libc::MAP_PRIVATE,
                file.as_raw_fd(),
                0,
            )
        };
        if raw == libc::MAP_FAILED {
            return Err(io::Error::last_os_error());
        }
        let ptr = NonNull::new(raw.cast::<u8>()).ok_or_else(io::Error::last_os_error)?;
        let mmap = Self { ptr, len };
        let willneed_len = PidxHeader::ref_from_prefix(mmap.as_bytes())
            .ok()
            .and_then(|(hdr, _)| size_of::<PidxHeader>().checked_add(pidx_hash_bytes(hdr)?))
            .map_or(len, |off| off.min(len));
        // SAFETY: `raw .. raw + len` is a valid mapped range; advise THP across mapping.
        let _ = unsafe { libc::madvise(raw, len, libc::MADV_HUGEPAGE) };
        // SAFETY: `raw .. raw + willneed_len` (`willneed_len <= len`) is a valid mapped range.
        let _ = unsafe { libc::madvise(raw, willneed_len, libc::MADV_WILLNEED) };
        Ok(mmap)
    }

    /// Mapped byte length.
    #[inline]
    #[must_use]
    pub const fn len(&self) -> usize {
        self.len
    }

    /// Return `true` iff `len == 0`.
    #[inline]
    #[must_use]
    pub const fn is_empty(&self) -> bool {
        self.len == 0
    }

    /// Borrow the mapped file bytes.
    #[inline]
    #[must_use]
    pub const fn as_bytes(&self) -> &[u8] {
        // SAFETY: `self.ptr` is valid for `self.len` immutable bytes for the lifetime of `self`.
        unsafe { core::slice::from_raw_parts(self.ptr.as_ptr(), self.len) }
    }
}

impl Drop for MmapFile {
    fn drop(&mut self) {
        // SAFETY: `self.ptr` and `self.len` came directly from `libc::mmap` in `open_huge`.
        unsafe {
            let _ = libc::munmap(self.ptr.as_ptr().cast::<libc::c_void>(), self.len);
        }
    }
}

/// Write a legacy v2 `.pidx` (64 B bucket tables, no metadata); kept to test the v2 -> v3 migration.
pub fn write_pidx_raw_tables(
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

/// Write a v3 `.pidx`: header, the dense `offsets` and `records` tables (each zero-padded to 64 B),
/// the `RefAltCacheBlock` table, then the trailing fingerprint/metadata `meta` bytes.
pub fn write_pidx_with_meta(
    path: &Path,
    index: DenseHashIndexView<'_>,
    block_slices: &[&[RefAltCacheBlock]],
    counts: (u64, u64),
    meta: &[u8],
) -> io::Result<()> {
    let n: u64 = block_slices.iter().map(|s| s.len() as u64).sum();
    write_pidx_v3(path, index, (n, counts.0, counts.1), meta, |w| {
        block_slices
            .iter()
            .try_for_each(|s| w.write_all(s.as_bytes()))
    })
}

/// Write a v3 `.pidx` streaming `ChromPlanes` directly (no 1.55 GiB full-genome `RefAltCacheBlock`
/// materialization for `REF`-only contigs); output is byte-identical to [`write_pidx_with_meta`].
pub fn write_pidx_with_planes(
    path: &Path,
    index: DenseHashIndexView<'_>,
    planes: &[&ChromPlanes],
    counts: (u64, u64),
    meta: &[u8],
) -> io::Result<()> {
    let n: u64 = planes.iter().map(|p| p.len() as u64).sum();
    write_pidx_v3(path, index, (n, counts.0, counts.1), meta, |wtr| {
        let mut scratch = Vec::new();
        for p in planes {
            match p {
                ChromPlanes::Dual(v) => wtr.write_all(v.as_bytes())?,
                ChromPlanes::RefOnly(refs) => {
                    for chunk in refs.chunks(1 << 16) {
                        scratch.clear();
                        scratch.extend(chunk.iter().map(|r| r.to_dual()));
                        wtr.write_all(scratch.as_bytes())?;
                    }
                }
            }
        }
        Ok(())
    })
}

fn write_pidx_v3(
    path: &Path,
    index: DenseHashIndexView<'_>,
    counts: (u64, u64, u64),
    meta: &[u8],
    write_blocks: impl FnOnce(&mut BufWriter<RetryIo<File>>) -> io::Result<()>,
) -> io::Result<()> {
    let (o, r) = (index.offsets.as_bytes(), index.records.as_bytes());
    let (o_len, r_len) = dense_table_bytes(index.num_buckets(), index.records.len())
        .ok_or_else(|| invalid_pidx(".pidx table size overflow"))?;
    let pad = [0u8; 64];
    let tables = [o, &pad[..o_len - o.len()], r, &pad[..r_len - r.len()]];
    let hash = (
        PIDX_MAGIC,
        index.num_buckets() as u64,
        index.records.len() as u64,
    );
    write_pidx_stream(path, (hash, &tables), counts, meta, write_blocks)
}

type PidxHashTables<'a> = (([u8; 8], u64, u64), &'a [&'a [u8]]);

fn write_pidx_stream(
    path: &Path,
    ((magic, num_primary, num_overflow), tables): PidxHashTables<'_>,
    (num_blocks, total_seeds, virtual_windows): (u64, u64, u64),
    meta: &[u8],
    write_blocks: impl FnOnce(&mut BufWriter<RetryIo<File>>) -> io::Result<()>,
) -> io::Result<()> {
    let hdr = PidxHeader {
        magic,
        num_primary,
        num_overflow,
        num_blocks,
        total_seeds,
        meta_len: meta.len() as u64,
        reserved: [virtual_windows | (1u64 << 63), 0],
    };
    let mut wtr = BufWriter::with_capacity(4 * 1024 * 1024, RetryIo::new(File::create(path)?));
    wtr.write_all(hdr.as_bytes())?;
    for t in tables {
        wtr.write_all(t)?;
    }
    write_blocks(&mut wtr)?;
    wtr.write_all(meta)?;
    wtr.flush()
}

/// Padded byte lengths of the v3 `offsets` (`n_buckets + 1` x `u32`) and `records` tables.
fn dense_table_bytes(n_buckets: usize, n_records: usize) -> Option<(usize, usize)> {
    let pad = |b: usize| b.checked_next_multiple_of(64);
    Some((
        pad(n_buckets.checked_add(1)?.checked_mul(4)?)?,
        pad(n_records.checked_mul(size_of::<PulsarHashRecord>())?)?,
    ))
}

/// Byte length of the hash tables between the header and the reference blocks.
fn pidx_hash_bytes(hdr: &PidxHeader) -> Option<usize> {
    let n_pri = usize::try_from(hdr.num_primary).ok()?;
    let n_ov = usize::try_from(hdr.num_overflow).ok()?;
    if hdr.magic == PIDX_MAGIC_V2 {
        return n_pri
            .checked_add(n_ov)?
            .checked_mul(size_of::<PulsarHashBucket>());
    }
    let (o, r) = dense_table_bytes(n_pri, n_ov)?;
    o.checked_add(r)
}

/// Borrow the trailing metadata bytes appended after the `RefAltCacheBlock` table in a `.pidx` file.
pub fn read_pidx_meta(mmap: &MmapFile) -> io::Result<&[u8]> {
    let bytes = mmap.as_bytes();
    let (hdr, _) = PidxHeader::ref_from_prefix(bytes)
        .map_err(|_| invalid_pidx("invalid .pidx header alignment or size"))?;
    let (_, _, _, meta_len) = parse_pidx_counts(hdr, bytes.len())?;
    Ok(&bytes[bytes.len() - meta_len..])
}

/// Borrowed zero-copy slices of a memory-mapped v3 `.pidx` index file.
pub type PidxTableViews<'a> = (PidxHeader, DenseHashIndexView<'a>, &'a [RefAltCacheBlock]);

/// Owned `.pidx` hash table read directly from disk without an intermediate `mmap` copy.
pub type OwnedPidxTables = (PidxHeader, DenseHashIndex);

fn parse_pidx_counts(
    hdr: &PidxHeader,
    file_len: usize,
) -> io::Result<(usize, usize, usize, usize)> {
    if hdr.magic != PIDX_MAGIC && hdr.magic != PIDX_MAGIC_V2 {
        if hdr.magic[..6] == PIDX_MAGIC[..6] {
            let v = hdr.magic[6];
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("unsupported .pidx version {v} (this build reads v2 and v3)"),
            ));
        }
        return Err(invalid_pidx("invalid .pidx magic header"));
    }
    let n_pri = usize::try_from(hdr.num_primary).unwrap_or(usize::MAX);
    if n_pri < 64 || !n_pri.is_power_of_two() {
        return Err(invalid_pidx(
            "invalid .pidx num_primary (must be power of two >= 64)",
        ));
    }
    let n_ov = usize::try_from(hdr.num_overflow).unwrap_or(usize::MAX);
    let n_blk = usize::try_from(hdr.num_blocks).unwrap_or(usize::MAX);
    let meta_len = usize::try_from(hdr.meta_len).unwrap_or(usize::MAX);
    let expected = pidx_hash_bytes(hdr)
        .and_then(|v| v.checked_add(size_of::<PidxHeader>()))
        .and_then(|v| v.checked_add(n_blk.checked_mul(size_of::<RefAltCacheBlock>())?))
        .and_then(|v| v.checked_add(meta_len))
        .ok_or_else(|| invalid_pidx(".pidx table size overflow"))?;
    if file_len != expected {
        return Err(invalid_pidx("truncated or mismatched .pidx file length"));
    }
    Ok((n_pri, n_ov, n_blk, meta_len))
}

/// Borrow `(PidxHeader, dense table, blocks)` zero-copy from a memory-mapped v3 `.pidx` file
/// (a legacy v2 file is refused: load it with [`read_pidx_tables`], which converts it).
pub fn view_pidx_tables(mmap: &MmapFile) -> io::Result<PidxTableViews<'_>> {
    let bytes = mmap.as_bytes();
    let (hdr, rest) = PidxHeader::ref_from_prefix(bytes)
        .map_err(|_| invalid_pidx("invalid .pidx header alignment or size"))?;
    let (n_pri, n_ov, n_blk, meta_len) = parse_pidx_counts(hdr, bytes.len())?;
    if hdr.magic != PIDX_MAGIC {
        return Err(invalid_pidx(
            "legacy v2 .pidx has no zero-copy view; rebuild it",
        ));
    }
    let truncated = || invalid_pidx("truncated .pidx tables");
    let (o_len, r_len) = dense_table_bytes(n_pri, n_ov).ok_or_else(truncated)?;
    let (o_bytes, rest) = rest.split_at_checked(o_len).ok_or_else(truncated)?;
    let (r_bytes, rest) = rest.split_at_checked(r_len).ok_or_else(truncated)?;
    let (offsets, _) =
        <[u32]>::ref_from_prefix_with_elems(o_bytes, n_pri + 1).map_err(|_| truncated())?;
    let (records, _) =
        <[PulsarHashRecord]>::ref_from_prefix_with_elems(r_bytes, n_ov).map_err(|_| truncated())?;
    let (blk, rest) = <[RefAltCacheBlock]>::ref_from_prefix_with_elems(rest, n_blk)
        .map_err(|_| invalid_pidx("truncated .pidx reference blocks"))?;
    if rest.len() != meta_len {
        return Err(invalid_pidx("mismatched .pidx trailing metadata length"));
    }
    let view = DenseHashIndexView { offsets, records };
    validate_dense_hash_index(&view).map_err(|_| invalid_pidx("corrupt .pidx dense offsets"))?;
    Ok((*hdr, view, blk))
}

/// Read `(PidxHeader, dense table)` directly into owned vectors without a transient `mmap`
/// duplicate; the tables are `MADV_HUGEPAGE`-advised before they are first touched. A legacy v2
/// file is converted exactly. The reference blocks are left on disk (see [`read_pidx_chrom_planes`]).
pub fn read_pidx_tables(path: &Path) -> io::Result<OwnedPidxTables> {
    let (file, hdr, (n_pri, n_ov, _)) = open_pidx(path)?;
    let off = size_of::<PidxHeader>() as u64;
    if hdr.magic == PIDX_MAGIC_V2 {
        return Ok((hdr, read_v2_as_dense(&file, (n_pri, n_ov), off)?));
    }
    let (o_len, _) =
        dense_table_bytes(n_pri, n_ov).ok_or_else(|| invalid_pidx(".pidx table size overflow"))?;
    let mut offsets = huge_advised_zeroed::<u32>(n_pri + 1);
    let mut records = huge_advised_zeroed::<PulsarHashRecord>(n_ov);
    read_exact_at_par(&file, offsets.as_mut_bytes(), off)?;
    read_exact_at_par(&file, records.as_mut_bytes(), off + o_len as u64)?;
    let dense = DenseHashIndex { offsets, records };
    validate_dense_hash_index(&dense.as_view())
        .map_err(|_| invalid_pidx("corrupt .pidx dense offsets"))?;
    Ok((hdr, dense))
}

/// ponytail: a v2 file holds its 64 B bucket tables (8.4 GiB for `GRCh38`) while it is converted;
/// rebuild it with `pulsar index` to load a v3 file without that peak.
fn read_v2_as_dense(
    file: &File,
    (n_pri, n_ov): (usize, usize),
    off: u64,
) -> io::Result<DenseHashIndex> {
    let mut pri = vec![PulsarHashBucket::EMPTY; n_pri];
    let mut ov = vec![PulsarHashBucket::EMPTY; n_ov];
    read_exact_at_par(file, pri.as_mut_bytes(), off)?;
    read_exact_at_par(file, ov.as_mut_bytes(), off + pri.as_bytes().len() as u64)?;
    let view = PulsarHashIndexView {
        primary: &pri,
        overflow: &ov,
    };
    let dense = DenseHashIndex::try_from_buckets(view)
        .map_err(|_| invalid_pidx("corrupt .pidx overflow chain"))?;
    drop((pri, ov));
    let mut offsets = huge_advised_zeroed::<u32>(dense.offsets.len());
    let mut records = huge_advised_zeroed::<PulsarHashRecord>(dense.records.len());
    offsets.copy_from_slice(&dense.offsets);
    records.copy_from_slice(&dense.records);
    Ok(DenseHashIndex { offsets, records })
}

fn open_pidx(path: &Path) -> io::Result<(File, PidxHeader, (usize, usize, usize))> {
    let file = File::open(path)?;
    let file_len = usize::try_from(file.metadata()?.len()).unwrap_or(0);
    if file_len < size_of::<PidxHeader>() {
        return Err(invalid_pidx("truncated .pidx file"));
    }
    let mut hdr = PidxHeader::new_zeroed();
    retry_read_exact_at(&file, hdr.as_mut_bytes(), 0)?;
    let (n_pri, n_ov, n_blk, _) = parse_pidx_counts(&hdr, file_len)?;
    Ok((file, hdr, (n_pri, n_ov, n_blk)))
}

/// Read the `.pidx` reference blocks as one [`ChromPlanes`] per contig of `block_counts[i]` blocks,
/// in 4 MiB pieces, so the 64 B block table (`1.55 GB` for `GRCh38`) is never held whole.
pub fn read_pidx_chrom_planes(path: &Path, block_counts: &[usize]) -> io::Result<Vec<ChromPlanes>> {
    const PIECE: usize = 1 << 16;
    let (file, hdr, (_, _, n_blk)) = open_pidx(path)?;
    if block_counts
        .iter()
        .try_fold(0usize, |a, &n| a.checked_add(n))
        != Some(n_blk)
    {
        return Err(invalid_pidx("mismatched .pidx reference block count"));
    }
    let blk_sz = size_of::<RefAltCacheBlock>();
    let mut start = size_of::<PidxHeader>() + pidx_hash_bytes(&hdr).unwrap_or(0);
    let starts: Vec<usize> = block_counts
        .iter()
        .map(|&n| {
            start += n * blk_sz;
            start - n * blk_sz
        })
        .collect();
    block_counts
        .par_iter()
        .zip(starts)
        .with_max_len(1)
        .map(|(&n, off)| {
            let (mut planes, mut buf) = (
                ChromPlanes::with_capacity(n),
                vec![RefAltCacheBlock::ZERO; PIECE.min(n)],
            );
            for done in (0..n).step_by(PIECE) {
                let piece = &mut buf[..PIECE.min(n - done)];
                retry_read_exact_at(&file, piece.as_mut_bytes(), (off + done * blk_sz) as u64)?;
                planes.extend_from_blocks(piece);
            }
            Ok(planes)
        })
        .collect()
}

/// Fill `buf` from `file` at byte `off` with parallel 64 MiB positional reads (page faults and
/// page-cache copies of the multi-GB tables then run on every core instead of one).
fn read_exact_at_par(file: &File, buf: &mut [u8], off: u64) -> io::Result<()> {
    const PIECE: usize = 64 << 20;
    buf.par_chunks_mut(PIECE)
        .enumerate()
        .try_for_each(|(i, c)| retry_read_exact_at(file, c, off + (i * PIECE) as u64))
}

/// `n` zeroed `T`s whose 2 MiB-aligned interior is advised `MADV_HUGEPAGE` before the first touch,
/// so the randomly probed hash tables fault in as huge pages. Uses `alloc_zeroed` (`calloc`) so
/// the kernel supplies anonymous zero pages without a redundant 3.6 GiB zero-fill pass before disk
/// reads overwrite them. A no-op where THP is `never`.
fn huge_advised_zeroed<T: Copy + FromZeros>(n: usize) -> Vec<T> {
    use std::alloc::{Layout, alloc_zeroed, handle_alloc_error};
    if n == 0 || size_of::<T>() == 0 {
        return vec![T::new_zeroed(); n];
    }
    let Ok(layout) = Layout::array::<T>(n) else {
        return vec![T::new_zeroed(); n];
    };
    // SAFETY: `layout.size() > 0` (checked above); `T: FromZeros` permits an all-zero bit pattern.
    let raw = unsafe { alloc_zeroed(layout) };
    if raw.is_null() {
        handle_alloc_error(layout);
    }
    let start = raw.addr();
    let lo = start.next_multiple_of(HUGE_PAGE_2M);
    let hi = (start + layout.size()) & !(HUGE_PAGE_2M - 1);
    if hi > lo {
        let aligned = raw.wrapping_add(lo - start);
        // SAFETY: `aligned .. aligned + (hi - lo)` lies inside the untouched `layout.size()`-byte
        // allocation at `raw`; `MADV_HUGEPAGE` only changes the page backing, never the contents.
        let _ =
            unsafe { libc::madvise(aligned.cast::<libc::c_void>(), hi - lo, libc::MADV_HUGEPAGE) };
    }
    // SAFETY: `raw` was allocated by the global allocator with `Layout::array::<T>(n)` and holds
    // `n` zero-initialized `T` values (`T: FromZeros`).
    unsafe { Box::from_raw(std::ptr::slice_from_raw_parts_mut(raw.cast::<T>(), n)) }.into_vec()
}

/// Read the trailing `.pidx` metadata section directly from disk by seeking past the hash/block tables.
pub fn read_pidx_meta_from_file(path: &Path) -> io::Result<Vec<u8>> {
    let file = File::open(path)?;
    let file_len = usize::try_from(file.metadata()?.len()).unwrap_or(0);
    if file_len < size_of::<PidxHeader>() {
        return Err(invalid_pidx("truncated .pidx file"));
    }
    let mut hdr = PidxHeader::new_zeroed();
    retry_read_exact_at(&file, hdr.as_mut_bytes(), 0)?;
    let (_, _, _, meta_len) = parse_pidx_counts(&hdr, file_len)?;
    if meta_len == 0 {
        return Ok(Vec::new());
    }
    let mut meta = vec![0u8; meta_len];
    retry_read_exact_at(&file, &mut meta, (file_len - meta_len) as u64)?;
    Ok(meta)
}

fn invalid_pidx(msg: &'static str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg)
}

#[cfg(test)]
mod tests {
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
}

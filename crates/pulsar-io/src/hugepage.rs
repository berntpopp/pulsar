//! Linux `mmap` / `HugePage` (`MADV_HUGEPAGE`, `MADV_NOHUGEPAGE`, `MAP_HUGETLB`) buffer backing.
#![allow(
    unsafe_code,
    reason = "OS-level anonymous mmap/madvise/munmap for 2 MiB HugePage STLB elimination"
)]

use std::io;
use std::marker::PhantomData;
use std::ptr::NonNull;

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
    pub fn new_zeroed(len: usize, mode: PageMode) -> io::Result<Self> {
        assert!(align_of::<T>() <= HUGE_PAGE_2M);
        let elem_size = size_of::<T>();
        let byte_len = len.checked_mul(elem_size).unwrap_or(0).max(4096);

        if mode == PageMode::TransparentHuge2M
            && let Some((raw_ptr, map_bytes)) = try_map_hugetlb(byte_len)
        {
            // SAFETY: `raw_ptr` is 2 MiB-aligned (`>= align_of::<T>()`) and non-null.
            let typed = unsafe { NonNull::new_unchecked(raw_ptr.cast::<T>()) };
            return Ok(Self {
                ptr: typed,
                len,
                raw_ptr,
                raw_map_bytes: map_bytes,
                _marker: PhantomData,
            });
        }

        // Over-allocate by 2 MiB so the usable pointer can be aligned cleanly to a 2 MiB PMD boundary!
        let raw_map_bytes = byte_len + HUGE_PAGE_2M;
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

        let addr = raw_ptr as usize;
        let aligned_addr = (addr + HUGE_PAGE_2M - 1) & !(HUGE_PAGE_2M - 1);
        let aligned_void = aligned_addr as *mut libc::c_void;
        let aligned_bytes = byte_len.div_ceil(4096) * 4096;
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
    pub fn as_mut_slice(&mut self) -> &mut [T] {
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

fn try_map_hugetlb(byte_len: usize) -> Option<(*mut libc::c_void, usize)> {
    let map_bytes = byte_len.div_ceil(HUGE_PAGE_2M) * HUGE_PAGE_2M;
    // SAFETY: Probes explicit `MAP_HUGETLB`; cleanly returns `MAP_FAILED` if `nr_hugepages == 0`.
    let ptr = unsafe {
        libc::mmap(
            core::ptr::null_mut(),
            map_bytes,
            libc::PROT_READ | libc::PROT_WRITE,
            libc::MAP_PRIVATE | libc::MAP_ANONYMOUS | libc::MAP_HUGETLB,
            -1,
            0,
        )
    };
    if ptr == libc::MAP_FAILED {
        None
    } else {
        Some((ptr, map_bytes))
    }
}

//! Compact 4-bit flat sequence store for long reads (`#378` / `#369`).
//!
//! Packs two bases per byte in a single contiguous `Vec<u8>` with a sparse `(base_idx, byte)`
//! exception list for non-`ACGTNacgtn` bytes, giving 50 % RAM and zero per-read heap headers
//! with 100 % lossless byte-for-byte round-trip fidelity.

use std::borrow::Cow;

use crate::aligner_long_cigar::orient_seq;

const EXC_CODE: u8 = 15;
const DECODE_LUT: [u8; 16] = *b"ACGTNacgtnNNNNNN";

#[inline]
const fn encode_base(b: u8) -> u8 {
    match b {
        b'A' => 0,
        b'C' => 1,
        b'G' => 2,
        b'T' => 3,
        b'N' => 4,
        b'a' => 5,
        b'c' => 6,
        b'g' => 7,
        b't' => 8,
        b'n' => 9,
        _ => EXC_CODE,
    }
}

/// Flat 4-bit packed storage for arbitrary-length reads with lossless exception overlay.
#[derive(Debug, Clone, Default)]
pub struct FlatSeqStore {
    data: Vec<u8>,
    /// Cumulative base offsets (`offsets.len() == n_reads + 1`, `offsets[0] == 0`).
    offsets: Vec<u64>,
    /// Sorted `(global_base_idx, raw_byte)` for any byte outside `ACGTNacgtn`.
    exceptions: Vec<(u64, u8)>,
}

impl FlatSeqStore {
    /// Construct an empty store.
    #[must_use]
    pub fn new() -> Self {
        Self {
            data: Vec::new(),
            offsets: vec![0],
            exceptions: Vec::new(),
        }
    }

    /// Number of stored reads.
    #[must_use]
    pub const fn len(&self) -> usize {
        self.offsets.len().saturating_sub(1)
    }

    /// Cumulative base offsets (`len() == self.len() + 1`, `offsets[0] == 0`), shared by
    /// parallel per-base stores such as [`crate::phasing::FlatQualBins`].
    #[must_use]
    pub fn offsets(&self) -> &[u64] {
        &self.offsets
    }

    /// Return `true` iff no reads have been pushed.
    #[must_use]
    pub const fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Length in bases of read `idx` (`0` if out of range).
    #[must_use]
    pub fn seq_len(&self, idx: usize) -> usize {
        let Some(&start) = self.offsets.get(idx) else {
            return 0;
        };
        let Some(&end) = self.offsets.get(idx + 1) else {
            return 0;
        };
        usize::try_from(end.saturating_sub(start)).unwrap_or(0)
    }

    /// Total heap capacity in bytes held by this store.
    #[must_use]
    pub fn heap_bytes(&self) -> usize {
        self.data.capacity()
            + self.offsets.capacity() * size_of::<u64>()
            + self.exceptions.capacity() * size_of::<(u64, u8)>()
    }

    /// Append one read sequence into the 4-bit packed buffer.
    pub fn push(&mut self, seq: &[u8]) {
        if self.offsets.is_empty() {
            self.offsets.push(0);
        }
        let base_start = *self.offsets.last().unwrap_or(&0);
        let new_total = base_start + seq.len() as u64;
        let need_bytes = usize::try_from(new_total.div_ceil(2)).unwrap_or(usize::MAX);
        if need_bytes > self.data.len() {
            self.data.resize(need_bytes, 0);
        }
        for (base_idx, &b) in (base_start..).zip(seq.iter()) {
            let code = encode_base(b);
            if code == EXC_CODE {
                self.exceptions.push((base_idx, b));
            }
            let byte_idx = usize::try_from(base_idx >> 1).unwrap_or(0);
            if (base_idx & 1) == 0 {
                self.data[byte_idx] |= code;
            } else {
                self.data[byte_idx] |= code << 4;
            }
        }
        self.offsets.push(new_total);
    }

    /// Decode read `idx` verbatim into `buf` (clearing `buf` first).
    pub fn decode_into(&self, idx: usize, buf: &mut Vec<u8>) {
        buf.clear();
        let Some(&start) = self.offsets.get(idx) else {
            return;
        };
        let Some(&end) = self.offsets.get(idx + 1) else {
            return;
        };
        let len = usize::try_from(end.saturating_sub(start)).unwrap_or(0);
        buf.reserve(len);
        let mut p = start;
        if (p & 1) == 1 && p < end {
            let nib = (self.data[usize::try_from(p >> 1).unwrap_or(0)] >> 4) & 0xF;
            buf.push(DECODE_LUT[usize::from(nib)]);
            p += 1;
        }
        while p + 1 < end {
            let byte = self.data[usize::try_from(p >> 1).unwrap_or(0)];
            buf.push(DECODE_LUT[usize::from(byte & 0xF)]);
            buf.push(DECODE_LUT[usize::from(byte >> 4)]);
            p += 2;
        }
        if p < end {
            let nib = self.data[usize::try_from(p >> 1).unwrap_or(0)] & 0xF;
            buf.push(DECODE_LUT[usize::from(nib)]);
        }
        if !self.exceptions.is_empty() {
            let lo = self.exceptions.partition_point(|&(pos, _)| pos < start);
            for &(pos, raw) in &self.exceptions[lo..] {
                if pos >= end {
                    break;
                }
                buf[usize::try_from(pos - start).unwrap_or(0)] = raw;
            }
        }
    }
}

/// Read-sequence collection accessible by index without forcing per-read `Vec<u8>` ownership.
pub trait ReadSeqs: Sync {
    /// Number of reads in the collection.
    fn len(&self) -> usize;

    /// Length in bases of read `idx`.
    fn seq_len(&self, idx: usize) -> usize;

    /// Return `true` iff empty.
    fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Borrow read `idx` (decoding into `buf` when backed by a packed store).
    fn with_seq<R>(&self, idx: usize, buf: &mut Vec<u8>, f: impl FnOnce(&[u8]) -> R) -> R;

    /// Borrow read `idx` oriented to the forward reference (`is_rc` reverse-complements it).
    fn with_oriented_seq<R>(
        &self,
        idx: usize,
        is_rc: bool,
        buf: &mut Vec<u8>,
        f: impl FnOnce(&[u8]) -> R,
    ) -> R {
        self.with_seq(idx, buf, |raw| match orient_seq(raw, is_rc) {
            Cow::Borrowed(s) => f(s),
            Cow::Owned(v) => f(&v),
        })
    }
}

impl<S: AsRef<[u8]> + Sync> ReadSeqs for [S] {
    fn len(&self) -> usize {
        <[S]>::len(self)
    }

    fn seq_len(&self, idx: usize) -> usize {
        self[idx].as_ref().len()
    }

    fn with_seq<R>(&self, idx: usize, _buf: &mut Vec<u8>, f: impl FnOnce(&[u8]) -> R) -> R {
        f(self[idx].as_ref())
    }
}

impl ReadSeqs for FlatSeqStore {
    fn len(&self) -> usize {
        Self::len(self)
    }

    fn seq_len(&self, idx: usize) -> usize {
        Self::seq_len(self, idx)
    }

    fn with_seq<R>(&self, idx: usize, buf: &mut Vec<u8>, f: impl FnOnce(&[u8]) -> R) -> R {
        self.decode_into(idx, buf);
        f(buf)
    }

    fn with_oriented_seq<R>(
        &self,
        idx: usize,
        is_rc: bool,
        buf: &mut Vec<u8>,
        f: impl FnOnce(&[u8]) -> R,
    ) -> R {
        self.decode_into(idx, buf);
        if is_rc {
            buf.reverse();
            for b in buf.iter_mut() {
                *b = match *b {
                    b'A' | b'a' => b'T',
                    b'C' | b'c' => b'G',
                    b'G' | b'g' => b'C',
                    b'T' | b't' | b'U' | b'u' => b'A',
                    _ => b'N',
                };
            }
        } else {
            // Match `orient_seq(raw, false)` byte-for-byte: uppercase ASCII and fold RNA `U`/`u` -> `T`.
            for b in buf.iter_mut() {
                if (*b | 0x20) == b'u' {
                    *b = b'T';
                } else if b.is_ascii_lowercase() {
                    *b = b.to_ascii_uppercase();
                }
            }
        }
        f(buf)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn flat_seq_store_round_trips_all_bytes_and_odd_lengths() {
        let mut store = FlatSeqStore::new();
        let all_bytes: Vec<u8> = (0u8..=255).collect();
        let inputs: Vec<&[u8]> = vec![
            b"",
            b"A",
            b"AC",
            b"ACG",
            b"ACGTNacgtn",
            b"RYKMSWBDHVrykmswbdhv",
            &all_bytes,
            b"tgcA",
        ];
        for s in &inputs {
            store.push(s);
        }
        assert_eq!(store.len(), inputs.len());
        let mut buf = Vec::new();
        for (i, want) in inputs.iter().enumerate() {
            store.decode_into(i, &mut buf);
            assert_eq!(buf.as_slice(), *want, "mismatch at read {i}");
        }
        let mut oriented = Vec::new();
        for (i, raw) in inputs.iter().enumerate() {
            for is_rc in [false, true] {
                let want = orient_seq(raw, is_rc);
                store.with_oriented_seq(i, is_rc, &mut oriented, |s| {
                    assert_eq!(
                        s,
                        want.as_ref(),
                        "orient parity mismatch at read {i} rc={is_rc}"
                    );
                });
            }
        }
        // Direct-RNA U/u bases fold to T on the forward strand identically to orient_seq.
        let mut rna = FlatSeqStore::new();
        rna.push(b"ACGUacguNn");
        rna.with_oriented_seq(0, false, &mut oriented, |s| {
            assert_eq!(s, b"ACGTACGTNN");
        });
    }
}

//! Compact 4-bit flat sequence store for long reads (`#378` / `#369`).
//!
//! Packs two bases per byte in a single contiguous `Vec<u8>` with a sparse `(base_idx, byte)`
//! exception list for non-`ACGTNacgtn` bytes, giving 50 % RAM and zero per-read heap headers
//! with 100 % lossless byte-for-byte round-trip fidelity.

use std::borrow::Cow;
use std::ops::Range;

use crate::aligner_long_cigar::orient_seq;

const EXC_CODE: u8 = 15;
const DECODE_LUT: [u8; 16] = *b"NCGTNacgtnANNNNN";

#[inline]
const fn encode_base(b: u8) -> u8 {
    match b {
        b'A' => 10, // 0 is never written, so a hole in a spill file shows as a zero byte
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

/// [`encode_base`] by byte: bases are random, so a `match` per base mispredicts most of the time.
const ENCODE_LUT: [u8; 256] = {
    let (mut lut, mut b) = ([0; 256], 0u8);
    loop {
        lut[b as usize] = encode_base(b);
        if b == u8::MAX {
            break lut;
        }
        b += 1;
    }
};

/// Flat 4-bit packed storage for arbitrary-length reads with lossless exception overlay.
#[derive(Debug, Clone, Default)]
pub struct FlatSeqStore {
    data: Vec<u8>,
    /// Packed bytes already moved out by [`Self::take_packed`]; `data` starts after them.
    taken: usize,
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
            taken: 0,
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
        let code = |b: u8| ENCODE_LUT[usize::from(b)];
        let mut rest = seq;
        if base_start & 1 == 1
            && let (Some(half), Some((&b, tail))) = (self.data.last_mut(), seq.split_first())
        {
            *half |= code(b) << 4;
            rest = tail;
        }
        let pack = |two: &[u8]| code(two[0]) | two.get(1).map_or(0, |&b| code(b) << 4);
        self.data.extend(rest.chunks(2).map(pack));
        let bases = (base_start..).zip(seq.iter().copied());
        self.exceptions
            .extend(bases.filter(|&(_, b)| code(b) == EXC_CODE));
        self.offsets.push(base_start + seq.len() as u64);
    }

    /// Move the packed bytes that no later [`Self::push`] can change out of the store; with `last`
    /// also a half-filled final byte (no `push` may follow). The returned parts
    /// follow each other in the [`Self::packed_range`] coordinates; their reads can then only be
    /// decoded with [`Self::decode_packed_into`].
    pub fn take_packed(&mut self, last: bool) -> Vec<u8> {
        let odd = self.offsets.last().is_some_and(|n| n & 1 == 1);
        let keep = usize::from(odd && !last).min(self.data.len());
        let tail = self.data.split_off(self.data.len() - keep);
        let out = std::mem::replace(&mut self.data, tail);
        self.taken += out.len();
        out
    }

    /// Put back all the packed bytes moved out by [`Self::take_packed`].
    pub fn restore_packed(&mut self, data: Vec<u8>) {
        self.data = data;
        self.taken = 0;
    }

    /// Number of bytes moved out by [`Self::take_packed`].
    #[must_use]
    pub const fn taken_bytes(&self) -> usize {
        self.taken
    }

    /// Byte range of read `idx` in the packed data (`0..0` if out of range).
    #[must_use]
    pub fn packed_range(&self, idx: usize) -> Range<u64> {
        match (self.offsets.get(idx), self.offsets.get(idx + 1)) {
            (Some(&s), Some(&e)) => (s >> 1)..e.div_ceil(2),
            _ => 0..0,
        }
    }

    /// Decode read `idx` verbatim into `buf` (clearing `buf` first).
    pub fn decode_into(&self, idx: usize, buf: &mut Vec<u8>) {
        let r = self.packed_range(idx);
        let at = |p: u64| usize::try_from(p).unwrap_or(usize::MAX);
        let packed = self.data.get(at(r.start)..at(r.end)).unwrap_or(&[]);
        self.decode_packed_into(idx, packed, buf);
    }

    /// [`Self::decode_into`] from the bytes `packed` at [`Self::packed_range`] of read `idx`.
    pub fn decode_packed_into(&self, idx: usize, packed: &[u8], buf: &mut Vec<u8>) {
        buf.clear();
        let Some(&start) = self.offsets.get(idx) else {
            return;
        };
        let Some(&end) = self.offsets.get(idx + 1) else {
            return;
        };
        let len = usize::try_from(end.saturating_sub(start)).unwrap_or(0);
        buf.reserve(len);
        let first = start >> 1;
        let byte_at = |p: u64| packed[usize::try_from((p >> 1) - first).unwrap_or(0)];
        let mut p = start;
        if (p & 1) == 1 && p < end {
            let nib = (byte_at(p) >> 4) & 0xF;
            buf.push(DECODE_LUT[usize::from(nib)]);
            p += 1;
        }
        while p + 1 < end {
            let byte = byte_at(p);
            buf.push(DECODE_LUT[usize::from(byte & 0xF)]);
            buf.push(DECODE_LUT[usize::from(byte >> 4)]);
            p += 2;
        }
        if p < end {
            let nib = byte_at(p) & 0xF;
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

/// `orient_seq` without an allocation.
pub fn orient_in_place(is_rc: bool, buf: &mut [u8]) {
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
        orient_in_place(is_rc, buf);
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
        let mut parts = FlatSeqStore::new();
        let mut spilled = Vec::new();
        for (i, s) in inputs.iter().enumerate() {
            parts.push(s);
            spilled.extend(parts.take_packed(i + 1 == inputs.len()));
        }
        for (i, want) in inputs.iter().enumerate() {
            let r = parts.packed_range(i);
            let at = |p| usize::try_from(p).unwrap();
            parts.decode_packed_into(i, &spilled[at(r.start)..at(r.end)], &mut buf);
            assert_eq!(buf.as_slice(), *want, "mismatch at spilled read {i}");
        }
        // Direct-RNA U/u bases fold to T on the forward strand identically to orient_seq.
        let mut rna = FlatSeqStore::new();
        rna.push(b"ACGUacguNn");
        rna.with_oriented_seq(0, false, &mut oriented, |s| {
            assert_eq!(s, b"ACGTACGTNN");
        });
    }
}

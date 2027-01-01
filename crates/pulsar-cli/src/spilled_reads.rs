//! Packed long-read sequences kept in an unlinked spill file while the seed tables are in memory,
//! read back one read at a time until [`SpilledReads::reload`].

use std::fs::File;
use std::io::{self, Write};
use std::path::Path;
use std::sync::OnceLock;

use pulsar_core::index::rayon::prelude::*;
use pulsar_core::seq_flat::{FlatSeqStore, ReadSeqs, orient_in_place};
use pulsar_eval::real_data::EvalError;
use pulsar_io::fastq::LongFastqRecord;
use pulsar_io::retry_io::{RetryIo, retry_read_exact_at};

use crate::cmd_align::map_file_err;

/// A [`FlatSeqStore`] whose packed bytes are in `file`, or in memory without one.
#[derive(Debug)]
pub(crate) struct SpilledReads {
    store: FlatSeqStore,
    file: Option<File>,
    /// First failed read; the stages that read sequences cannot return it themselves.
    error: OnceLock<io::Error>,
}

/// The spill file has no path of its own, and naming an output instead would mislead.
fn spill_err(e: io::Error) -> EvalError {
    map_file_err(Path::new("read spill file"), e)
}

/// One record of the spill file that the SAM writer reads back.
pub(crate) fn write_id_qual(w: &mut impl Write, r: &LongFastqRecord) -> io::Result<()> {
    let rec = [r.id.as_bytes(), b"\n", &r.qual, b"\n"];
    rec.iter().try_for_each(|b| w.write_all(b))
}

/// Bytes that one task of [`SpilledReads::reload`] reads (small in tests, to need several).
const RELOAD_PART: usize = if cfg!(test) { 2 } else { 16 << 20 };

/// No packed byte is zero, so a zero is a part of the file that was never stored.
fn read_packed(file: &File, buf: &mut [u8], off: u64) -> io::Result<()> {
    retry_read_exact_at(file, buf, off)?;
    if buf.contains(&0) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "a part was never stored",
        ));
    }
    Ok(())
}

impl SpilledReads {
    pub(crate) fn new(file: Option<File>) -> Self {
        Self {
            store: FlatSeqStore::new(),
            file,
            error: OnceLock::new(),
        }
    }

    pub(crate) fn push(&mut self, seq: &[u8]) {
        self.store.push(seq);
    }

    /// Move the sequences pushed so far to the file; `last` after the final `push`.
    pub(crate) fn flush(&mut self, last: bool) -> Result<(), EvalError> {
        let Some(file) = &self.file else {
            return Ok(());
        };
        let packed = self.store.take_packed(last);
        RetryIo::new(file).write_all(&packed).map_err(spill_err)
    }

    /// The first read error, if any; check it before publishing results.
    pub(crate) fn check(&self) -> Result<(), EvalError> {
        self.error.get().map_or(Ok(()), |e| {
            Err(spill_err(io::Error::new(e.kind(), e.to_string())))
        })
    }

    /// Read all sequences back into memory and drop the file; call it once the seed tables are freed.
    pub(crate) fn reload(&mut self) -> Result<(), EvalError> {
        if let Some(file) = self.file.take() {
            let mut packed = vec![0; self.store.taken_bytes()];
            let parts = packed.par_chunks_mut(RELOAD_PART).enumerate();
            parts
                .try_for_each(|(i, part)| read_packed(&file, part, (i * RELOAD_PART) as u64))
                .map_err(spill_err)?;
            self.store.restore_packed(packed);
        }
        self.check()
    }

    pub(crate) fn offsets(&self) -> &[u64] {
        self.store.offsets()
    }

    pub(crate) fn heap_bytes(&self) -> usize {
        self.store.heap_bytes()
    }

    /// Decode read `idx` verbatim into `buf`; after a read error it is all `N` (see [`Self::check`]).
    pub(crate) fn decode_into(&self, idx: usize, buf: &mut Vec<u8>) {
        let Some(file) = &self.file else {
            return self.store.decode_into(idx, buf);
        };
        let r = self.store.packed_range(idx);
        let mut packed = vec![0; usize::try_from(r.end - r.start).unwrap_or(0)];
        let res = match self.error.get() {
            Some(e) => Err(e.kind().into()),
            None => read_packed(file, &mut packed, r.start),
        };
        match res {
            Ok(()) => self.store.decode_packed_into(idx, &packed, buf),
            Err(e) => {
                let _ = self.error.set(e);
                buf.clear();
                buf.resize(self.store.seq_len(idx), b'N');
            }
        }
    }
}

impl ReadSeqs for SpilledReads {
    fn len(&self) -> usize {
        self.store.len()
    }

    fn seq_len(&self, idx: usize) -> usize {
        self.store.seq_len(idx)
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

    fn disk_copy(seqs: &[&[u8]], path: &Path) -> Result<SpilledReads, EvalError> {
        let file = pulsar_io::partial_file::create_unlinked(path).map_err(spill_err)?;
        let mut disk = SpilledReads::new(Some(file));
        for s in seqs {
            disk.push(s);
            disk.flush(false)?;
        }
        disk.flush(true)?;
        Ok(disk)
    }

    #[test]
    fn spilled_reads_equal_memory_and_report_a_truncated_file() -> Result<(), EvalError> {
        let seqs: [&[u8]; 5] = [b"ACGTN", b"", b"acgUR", b"T", b"GGC"];
        let path = std::env::temp_dir().join(format!("pulsar-rs-{}", std::process::id()));
        let mut mem = SpilledReads::new(None);
        for s in seqs {
            mem.push(s);
        }
        let disk = disk_copy(&seqs, &path)?;
        let (mut a, mut b) = (Vec::new(), Vec::new());
        for (i, s) in seqs.iter().enumerate() {
            disk.decode_into(i, &mut a);
            mem.decode_into(i, &mut b);
            assert_eq!((a.as_slice(), b.as_slice()), (*s, *s));
        }
        disk.check()?;
        let mut again = disk_copy(&seqs, &path)?;
        again.reload()?;
        again.decode_into(2, &mut a);
        assert_eq!((again.file.is_none(), a.as_slice()), (true, seqs[2]));
        if let Some(f) = &disk.file {
            f.set_len(2).map_err(spill_err)?;
        }
        disk.decode_into(4, &mut a);
        assert_eq!(a, b"NNN");
        let err = disk.check().map_err(|e| e.to_string());
        assert!(err.is_err_and(|e| e.contains("read spill file")));
        let mut holed = disk_copy(&seqs, &path)?;
        if let Some(f) = &holed.file {
            let len = f.metadata().map_err(spill_err)?.len();
            f.set_len(0)
                .and_then(|()| f.set_len(len))
                .map_err(spill_err)?;
        }
        let err = holed.reload().map_err(|e| e.to_string());
        assert!(err.is_err_and(|e| e.contains("never stored")));
        Ok(())
    }
}

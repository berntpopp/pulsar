//! What a `.pidx` was built from (`PIDN0001` metadata section), so `align` can refuse an index of
//! another reference or annotation, and the CRC-32 helpers behind it and the file's checksums.
//!
//! CRC-32 detects mix-ups and damage, not forgery. It runs at memory speed, so checking a 3.1 Gbp
//! reference costs a fraction of a second where re-hashing it for its refget digests costs many.

use std::fs::File;
use std::io::{self, Write};
use std::path::Path;

use flate2::Crc;
use pulsar_core::index::rayon::prelude::*;

use crate::fasta::ContigView;
use crate::partial_file::OutputFile;
use crate::retry_io::retry_read_exact_at;

const PIDX_ID_MAGIC: &[u8; 8] = b"PIDN0001";
/// Bytes per CRC task: fits the L2 cache, so data just read is hashed without a second memory pass.
pub(crate) const CRC_PIECE: usize = 1 << 20;

/// Byte length and CRC-32 of a file's content.
pub type FileId = (u64, u32);

/// One contig an index was built from, in index order.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ContigId {
    pub name: String,
    pub len: u64,
    /// CRC-32 of the uppercase sequence.
    pub crc: u32,
}

/// The inputs of an index build.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct IndexSources {
    pub contigs: Vec<ContigId>,
    /// The GTF; `None` when there was none, or when it was a pipe.
    pub gtf: Option<FileId>,
}

/// CRC-32 of `bytes`, computed in parallel pieces.
pub(crate) fn crc_par(bytes: &[u8]) -> Crc {
    bytes
        .par_chunks(CRC_PIECE)
        .map(|c| {
            let mut crc = Crc::new();
            crc.update(c);
            crc
        })
        .reduce(Crc::new, crc_concat)
}

/// The CRC of `a`'s bytes followed by `b`'s.
#[expect(clippy::needless_pass_by_value, reason = "the shape `reduce` takes")]
pub(crate) fn crc_concat(mut a: Crc, b: Crc) -> Crc {
    a.combine(&b);
    a
}

/// Name, length and sequence CRC of every contig.
#[must_use]
pub fn contig_ids<C: ContigView>(contigs: &[C]) -> Vec<ContigId> {
    contigs
        .par_iter()
        .map(|c| ContigId {
            name: c.contig_name().to_owned(),
            len: c.contig_seq().len() as u64,
            crc: crc_par(c.contig_seq()).sum(),
        })
        .collect()
}

/// Length and CRC of the regular file `path`; `None` for a pipe or device, which can be read once.
///
/// # Errors
/// If the file cannot be read.
pub fn file_id(path: &Path) -> io::Result<Option<FileId>> {
    let meta = std::fs::metadata(path)?;
    if !meta.is_file() {
        return Ok(None);
    }
    let (file, len) = (File::open(path)?, meta.len());
    let piece = CRC_PIECE as u64;
    let crc = (0..len.div_ceil(piece))
        .into_par_iter()
        .map_init(Vec::new, |buf, i| {
            let n = usize::try_from(piece.min(len - i * piece)).map_err(io::Error::other)?;
            buf.resize(n, 0);
            retry_read_exact_at(&file, buf, i * piece)?;
            let mut crc = Crc::new();
            crc.update(buf);
            Ok(crc)
        })
        .try_reduce(Crc::new, |a, b| Ok::<_, io::Error>(crc_concat(a, b)))?;
    Ok(Some((len, crc.sum())))
}

/// `PidxHeader::reserved[1]` of a file whose metadata ends in a [`Checksums`] trailer.
pub(crate) const HAS_CHECKSUMS: u64 = 1;
const CHECKSUM_MAGIC: &[u8; 8] = b"PCRC0001";
pub(crate) const CHECKSUM_LEN: usize = 24;

/// CRC-32 of each part of a v3 `.pidx`, stored as the last 24 bytes of its metadata: parts are
/// checked as they are read, and a part that a run does not need is not read.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct Checksums {
    /// The padded `offsets` table.
    pub(crate) offsets: u32,
    /// The padded `records` table.
    pub(crate) records: u32,
    pub(crate) blocks: u32,
    /// The header and the metadata before the trailer.
    pub(crate) meta: u32,
}

impl Checksums {
    pub(crate) fn to_bytes(self) -> [u8; CHECKSUM_LEN] {
        let mut out = [0u8; CHECKSUM_LEN];
        let words = [self.offsets, self.records, self.blocks, self.meta];
        for (o, w) in out.as_chunks_mut::<4>().0.iter_mut().zip(words) {
            *o = w.to_le_bytes();
        }
        out[16..].copy_from_slice(CHECKSUM_MAGIC);
        out
    }

    pub(crate) fn from_bytes(b: &[u8; CHECKSUM_LEN]) -> Option<Self> {
        let w = |i: usize| b.as_chunks::<4>().0.get(i).map(|&x| u32::from_le_bytes(x));
        (&b[16..] == CHECKSUM_MAGIC).then_some(Self {
            offsets: w(0)?,
            records: w(1)?,
            blocks: w(2)?,
            meta: w(3)?,
        })
    }
}

/// Fail unless `got` is the stored checksum of `part` (older files have none).
pub(crate) fn check_crc(stored: Option<u32>, got: &Crc, part: &str) -> io::Result<()> {
    if stored.is_none_or(|want| want == got.sum()) {
        return Ok(());
    }
    Err(io::Error::new(
        io::ErrorKind::InvalidData,
        format!("damaged .pidx (checksum mismatch in its {part}); rebuild it with `pulsar index`"),
    ))
}

/// A writer that keeps the CRC of what was written since it was last taken.
pub(crate) struct CrcWriter {
    pub(crate) out: OutputFile,
    pub(crate) crc: Crc,
}

impl CrcWriter {
    pub(crate) fn take_crc(&mut self) -> u32 {
        std::mem::take(&mut self.crc).sum()
    }
}

impl Write for CrcWriter {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        let n = self.out.write(buf)?;
        self.crc.update(&buf[..n]);
        Ok(n)
    }

    fn flush(&mut self) -> io::Result<()> {
        self.out.flush()
    }
}

/// Append `src` as a metadata section; earlier metadata stays an untouched prefix.
///
/// # Errors
/// If a contig name is longer than 65,535 bytes.
pub fn append_index_sources(meta: &mut Vec<u8>, src: &IndexSources) -> io::Result<()> {
    let start = meta.len();
    let (gtf_len, gtf_crc) = src.gtf.unwrap_or_default();
    meta.push(u8::from(src.gtf.is_some()));
    meta.extend_from_slice(&gtf_len.to_le_bytes());
    meta.extend_from_slice(&gtf_crc.to_le_bytes());
    for c in &src.contigs {
        let n = u16::try_from(c.name.len()).map_err(io::Error::other)?;
        meta.extend_from_slice(&n.to_le_bytes());
        meta.extend_from_slice(c.name.as_bytes());
        meta.extend_from_slice(&c.len.to_le_bytes());
        meta.extend_from_slice(&c.crc.to_le_bytes());
    }
    meta.extend_from_slice(&((meta.len() - start) as u64).to_le_bytes());
    meta.extend_from_slice(PIDX_ID_MAGIC);
    Ok(())
}

/// Split `.pidx` metadata into the leading bytes and the recorded [`IndexSources`]
/// (`None` for an index written before they were recorded).
#[must_use]
pub fn split_index_sources(meta: &[u8]) -> (&[u8], Option<IndexSources>) {
    split_section(meta, *PIDX_ID_MAGIC)
        .and_then(|(head, sec)| Some((head, Some(parse_sources(sec)?))))
        .unwrap_or((meta, None))
}

fn parse_sources(sec: &[u8]) -> Option<IndexSources> {
    let (&has_gtf, rest) = sec.split_first()?;
    let (gtf, mut rest) = take_len_crc(rest)?;
    let mut contigs = Vec::new();
    while let Some((n, tail)) = rest.split_first_chunk::<2>() {
        let (name, tail) = tail.split_at_checked(usize::from(u16::from_le_bytes(*n)))?;
        let ((len, crc), tail) = take_len_crc(tail)?;
        let name = core::str::from_utf8(name).ok()?.to_owned();
        contigs.push(ContigId { name, len, crc });
        rest = tail;
    }
    let gtf = (has_gtf == 1).then_some(gtf);
    rest.is_empty().then_some(IndexSources { contigs, gtf })
}

fn take_len_crc(b: &[u8]) -> Option<(FileId, &[u8])> {
    let (len, b) = b.split_first_chunk::<8>()?;
    let (crc, b) = b.split_first_chunk::<4>()?;
    Some(((u64::from_le_bytes(*len), u32::from_le_bytes(*crc)), b))
}

/// Split off a trailing `[section][u64 section length][magic]`: `(leading bytes, section)`.
pub(crate) fn split_section(meta: &[u8], magic: [u8; 8]) -> Option<(&[u8], &[u8])> {
    let rest = meta.strip_suffix(&magic)?;
    let (rest, len) = rest.split_last_chunk::<8>()?;
    let len = usize::try_from(u64::from_le_bytes(*len)).ok()?;
    rest.split_at_checked(rest.len().checked_sub(len)?)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sources_round_trip_and_damaged_sections_are_rejected() -> io::Result<()> {
        let contig = |name: &str, len, crc| ContigId {
            name: name.to_owned(),
            len,
            crc,
        };
        for gtf in [None, Some((9, 7))] {
            let src = IndexSources {
                contigs: vec![contig("chr1", 5, 1), contig("chrM", 0, u32::MAX)],
                gtf,
            };
            let mut meta = b"head".to_vec();
            append_index_sources(&mut meta, &src)?;
            assert_eq!(split_index_sources(&meta), (&b"head"[..], Some(src)));
            meta.pop();
            assert_eq!(split_index_sources(&meta), (&meta[..], None));
        }
        let hostile = [&[1u8; 3][..], &u64::MAX.to_le_bytes(), PIDX_ID_MAGIC].concat();
        assert_eq!(split_index_sources(&hostile).1, None);
        Ok(())
    }

    #[test]
    fn piecewise_crcs_equal_the_serial_one() -> io::Result<()> {
        let bytes: Vec<u8> = (0..=250).cycle().take(CRC_PIECE * 2 + 77).collect();
        let mut want = Crc::new();
        want.update(&bytes);
        assert_eq!(crc_par(&bytes).sum(), want.sum());
        let p = std::env::temp_dir().join(format!("pulsar_crc_{}", std::process::id()));
        std::fs::write(&p, &bytes)?;
        assert_eq!(file_id(&p)?, Some((bytes.len() as u64, want.sum())));
        std::fs::write(&p, b"")?;
        assert_eq!(file_id(&p)?, Some((0, 0)));
        assert_eq!(file_id(Path::new("/dev/null"))?, None);
        std::fs::remove_file(&p)
    }
}

//! What a `.pidx` was built from (`PIDN0001` metadata section), so `align` can refuse an index of
//! another reference or annotation and tell when the variants differ, and the CRC-32 helpers behind
//! it and the file's checksums.
//!
//! CRC-32 detects mix-ups and damage, not forgery. It runs at memory speed, so checking a 3.1 Gbp
//! reference costs a fraction of a second where re-hashing it for its refget digests costs many.

use std::fs::File;
use std::io::{self, Write};
use std::path::Path;

use flate2::Crc;
use pulsar_core::aligner::IndexedChrom;
use pulsar_core::index::RefAltCacheBlock;
use pulsar_core::index::rayon::prelude::*;
use pulsar_core::index::zerocopy::IntoBytes;
use pulsar_core::ref_planes::{ChromPlanes, encode_blocks_range};

use crate::fasta::ContigView;
use crate::partial_file::OutputFile;
use crate::retry_io::retry_read_exact_at;

const PIDX_ID_MAGIC: &[u8; 8] = b"PIDN0001";
/// Flags in the first byte of the section: a GTF was given; the variants' id follows the GTF's.
const HAS_GTF: u8 = 1;
const HAS_VARIANTS: u8 = 2;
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
    /// [`variants_id`], `(0, 0)` for an index without a VCF; `None` when an older build wrote it.
    pub variants: Option<FileId>,
}

/// Number and CRC-32 of the SNP alleles in an index: sorted `(contig, position, ALT)`, so VCF row
/// order (that of the two ALTs of a site included), compression, headers, phase and zygosity do not
/// matter (seeds do not depend on them).
#[must_use]
pub fn variants_id(chroms: &[IndexedChrom]) -> FileId {
    let n: usize = (chroms.iter())
        .map(|c| c.alt_bases.len() + c.alt2_bases.len())
        .sum();
    let crc = (chroms.par_iter().enumerate())
        .map(|(i, c)| {
            let mut buf = Vec::with_capacity(6 * (c.alt_bases.len() + c.alt2_bases.len()));
            for (nth, list) in [&c.alt_bases, &c.alt2_bases].into_iter().enumerate() {
                let others = [&c.alt2_bases, &c.alt_bases][nth];
                for &(pos, alt) in list {
                    // The smaller ALT of a site goes with the first list, whichever row came first.
                    let mut alts = [alt.to_ascii_uppercase(); 2];
                    if let Ok(o) = others.binary_search_by_key(&pos, |e| e.0) {
                        alts[1] = others[o].1.to_ascii_uppercase();
                        alts.sort_unstable();
                    }
                    let alt = alts[nth];
                    #[expect(clippy::cast_possible_truncation, reason = "<= 255 contigs, 2 lists")]
                    buf.extend_from_slice(&[i as u8, alt | ((nth as u8) << 7)]);
                    buf.extend_from_slice(&pos.to_le_bytes());
                }
            }
            let mut crc = Crc::new();
            crc.update(&buf);
            crc
        })
        .reduce(Crc::new, crc_concat);
    (n as u64, crc.sum())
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

/// Parallel CRC-32 of `bytes` followed by `pad` (`<= 64`) zero padding bytes.
pub(crate) fn crc_par_padded(bytes: &[u8], pad: usize) -> Crc {
    let mut crc = crc_par(bytes);
    if pad > 0 {
        crc.update(&[0u8; 64][..pad]);
    }
    crc
}

/// Write `bytes` to `out` while computing their parallel CRC-32 and combining it into `crc`.
pub(crate) fn write_bytes_crc_par(out: &mut OutputFile, bytes: &[u8], crc: Crc) -> io::Result<Crc> {
    let (res, part) = pulsar_core::index::rayon::join(|| out.write_all(bytes), || crc_par(bytes));
    res?;
    Ok(crc_concat(crc, part))
}

/// Stream one [`ChromPlanes`] in 4 MiB chunks to `out`, updating `crc` with parallel CRC-32.
pub(crate) fn write_planes_chunked(
    out: &mut OutputFile,
    planes: &ChromPlanes,
    mut crc: Crc,
    scratch: &mut Vec<RefAltCacheBlock>,
) -> io::Result<Crc> {
    const PIECE: usize = 1 << 16;
    match planes {
        ChromPlanes::Dual(v) => write_bytes_crc_par(out, v.as_bytes(), crc),
        ChromPlanes::RefOnly(refs) => {
            for chunk in refs.chunks(PIECE) {
                scratch.clear();
                scratch.extend(chunk.iter().map(|r| r.to_dual()));
                crc = write_bytes_crc_par(out, scratch.as_bytes(), crc)?;
            }
            Ok(crc)
        }
    }
}

/// Stream every chromosome's 64 B [`RefAltCacheBlock`]s in 4 MiB chunks (`65,536` blocks) to `out`,
/// returning their combined CRC-32. Contigs whose `blocks` were skipped (`skip_blocks = true`) are
/// encoded on the fly from `ref_seq`/`alt_bases`/`alt2_bases` without materializing full planes.
pub(crate) fn write_chrom_blocks_4m(
    out: &mut OutputFile,
    chroms: &[IndexedChrom],
) -> io::Result<Crc> {
    const PIECE: usize = 1 << 16;
    let (mut crc, mut scratch) = (Crc::new(), Vec::<RefAltCacheBlock>::new());
    for chr in chroms {
        let n_blk = chr.ref_seq.len().div_ceil(128);
        if chr.blocks.len() == n_blk {
            crc = write_planes_chunked(out, &chr.blocks, crc, &mut scratch)?;
            continue;
        }
        for start in (0..n_blk).step_by(PIECE) {
            let len = PIECE.min(n_blk - start);
            scratch.resize(len, RefAltCacheBlock::ZERO);
            encode_blocks_range(
                &chr.ref_seq,
                [&chr.alt_bases, &chr.alt2_bases],
                start,
                &mut scratch,
            );
            crc = write_bytes_crc_par(out, scratch.as_bytes(), crc)?;
        }
    }
    Ok(crc)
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

/// A writer that keeps the CRC of what was written to it.
#[cfg(test)]
pub(crate) struct CrcWriter<'a> {
    pub(crate) out: &'a mut OutputFile,
    pub(crate) crc: Crc,
}

#[cfg(test)]
impl Write for CrcWriter<'_> {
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
    let (has_gtf, has_variants) = (src.gtf.is_some(), src.variants.is_some());
    meta.push((u8::from(has_gtf) * HAS_GTF) | (u8::from(has_variants) * HAS_VARIANTS));
    for (len, crc) in [Some(src.gtf.unwrap_or_default()), src.variants]
        .into_iter()
        .flatten()
    {
        meta.extend_from_slice(&len.to_le_bytes());
        meta.extend_from_slice(&crc.to_le_bytes());
    }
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
    let (&flags, rest) = sec.split_first()?;
    let (gtf, mut rest) = take_len_crc(rest)?;
    let mut variants = None;
    if flags & HAS_VARIANTS != 0 {
        let (id, tail) = take_len_crc(rest)?;
        (variants, rest) = (Some(id), tail);
    }
    let mut contigs = Vec::new();
    while let Some((n, tail)) = rest.split_first_chunk::<2>() {
        let (name, tail) = tail.split_at_checked(usize::from(u16::from_le_bytes(*n)))?;
        let ((len, crc), tail) = take_len_crc(tail)?;
        let name = core::str::from_utf8(name).ok()?.to_owned();
        contigs.push(ContigId { name, len, crc });
        rest = tail;
    }
    rest.is_empty().then_some(IndexSources {
        contigs,
        gtf: (flags & HAS_GTF != 0).then_some(gtf),
        variants,
    })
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
        for (gtf, variants) in [
            (None, None),
            (Some((9, 7)), None),
            (None, Some((0, 0))),
            (Some((9, 7)), Some((3, 5))),
        ] {
            let src = IndexSources {
                contigs: vec![contig("chr1", 5, 1), contig("chrM", 0, u32::MAX)],
                gtf,
                variants,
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
    fn variants_id_follows_alleles_and_their_contig_not_their_phase() {
        let chrom = |alt: &[(u32, u8)], alt2: &[(u32, u8)]| IndexedChrom {
            alt_bases: alt.to_vec(),
            alt2_bases: alt2.to_vec(),
            ..IndexedChrom::default()
        };
        let empty = chrom(&[], &[]);
        let id = variants_id(&[chrom(&[(5, b'A'), (9, b'c')], &[]), empty.clone()]);
        assert_eq!(id.0, 2);
        assert_eq!(variants_id(&[empty.clone(), empty.clone()]), (0, 0));
        let phase = [chrom(&[(5, b'a'), (9, b'C')], &[]), empty.clone()];
        assert_eq!(variants_id(&phase), id);
        for other in [
            [empty, chrom(&[(5, b'A'), (9, b'C')], &[])],
            [chrom(&[(5, b'A')], &[]), chrom(&[(9, b'C')], &[])],
            [chrom(&[(5, b'A'), (9, b'T')], &[]), chrom(&[], &[])],
            [chrom(&[(5, b'A'), (10, b'C')], &[]), chrom(&[], &[])],
            [chrom(&[(5, b'A')], &[(9, b'C')]), chrom(&[], &[])],
        ] {
            assert_ne!(variants_id(&other), id);
        }
        // R2Q-5: a `1/2` site split over two rows, in either row order.
        let split = |a: u8, b: u8| variants_id(&[chrom(&[(5, a), (9, b'C')], &[(5, b)])]);
        assert_eq!(split(b'A', b'g'), split(b'G', b'a'));
        assert_ne!(split(b'A', b'G'), split(b'A', b'T'));
    }

    #[test]
    fn piecewise_crcs_equal_the_serial_one() -> io::Result<()> {
        let bytes: Vec<u8> = (0..=250).cycle().take(CRC_PIECE * 2 + 77).collect();
        let mut want = Crc::new();
        want.update(&bytes);
        assert_eq!(crc_par(&bytes).sum(), want.sum());
        for pad in [0usize, 1, 7, 63] {
            let mut padded = Crc::new();
            padded.update(&bytes);
            padded.update(&[0u8; 64][..pad]);
            assert_eq!(crc_par_padded(&bytes, pad).sum(), padded.sum(), "pad {pad}");
        }
        let p = std::env::temp_dir().join(format!("pulsar_crc_{}", std::process::id()));
        std::fs::write(&p, &bytes)?;
        assert_eq!(file_id(&p)?, Some((bytes.len() as u64, want.sum())));
        std::fs::write(&p, b"")?;
        assert_eq!(file_id(&p)?, Some((0, 0)));
        assert_eq!(file_id(Path::new("/dev/null"))?, None);
        std::fs::remove_file(&p)
    }

    #[test]
    fn chrom_blocks_4m_streams_skipped_blocks_across_chunk_boundary() -> io::Result<()> {
        const BP_BOUNDARY: u32 = (1 << 16) * 128; // 8,388,608 bp = 4 MiB block chunk boundary
        let seq = b"ACGTN".repeat((BP_BOUNDARY as usize).div_ceil(5) + 40);
        let alt = vec![(0, b'C'), (BP_BOUNDARY - 1, b'G'), (BP_BOUNDARY, b'T')];
        let alt2 = vec![(BP_BOUNDARY - 1, b'A'), (BP_BOUNDARY + 5, b'C')];
        let mut built = ChromPlanes::encode_dual_from_ref(&seq);
        for &(p, b) in &alt {
            built.set_alt_base(p as usize, b);
        }
        for &(p, b) in &alt2 {
            built.set_ref_base(p as usize, b);
        }
        let populated = IndexedChrom {
            ref_seq: seq.clone(),
            alt_bases: alt.clone(),
            alt2_bases: alt2.clone(),
            blocks: built,
            ..IndexedChrom::default()
        };
        let skipped = IndexedChrom {
            ref_seq: seq,
            alt_bases: alt,
            alt2_bases: alt2,
            blocks: ChromPlanes::default(),
            ..IndexedChrom::default()
        };
        let pid = std::process::id();
        let (p_pop, p_skip) = (
            std::env::temp_dir().join(format!("pulsar_4m_pop_{pid}.bin")),
            std::env::temp_dir().join(format!("pulsar_4m_skip_{pid}.bin")),
        );
        let (mut f_pop, mut f_skip) = (
            OutputFile::create(&p_pop, false)?,
            OutputFile::create(&p_skip, false)?,
        );
        let c_pop = write_chrom_blocks_4m(&mut f_pop, &[populated])?;
        let c_skip = write_chrom_blocks_4m(&mut f_skip, &[skipped])?;
        f_pop.finish()?;
        f_skip.finish()?;
        let (b_pop, b_skip) = (std::fs::read(&p_pop)?, std::fs::read(&p_skip)?);
        let _ = (std::fs::remove_file(&p_pop), std::fs::remove_file(&p_skip));
        assert_eq!(c_skip.sum(), c_pop.sum());
        assert_eq!(b_skip, b_pop);
        Ok(())
    }
}

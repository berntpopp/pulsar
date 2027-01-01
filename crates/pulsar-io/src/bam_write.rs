//! Minimal pure-Rust binary BAM v1 and BGZF writer of short-read pairs.

use std::cell::RefCell;
use std::fs::File;
use std::io::{self, BufWriter, ErrorKind, Write};
use std::path::Path;

use flate2::{Compress, Compression, Crc, FlushCompress, Status};
use pulsar_core::aligner::MateAlignment;
use pulsar_core::index::rayon::prelude::*;
use pulsar_core::seq::PackedRead2Bit;

use crate::bai::{BaiBuilder, RecMeta, RecSpan, flush_bgzf_with_spans, parse_rec_meta};
use crate::bam_min::bad_bam;
use crate::error::IoError;
use crate::fasta::ContigView;
use crate::fastq::FastqPair;
use crate::ga4gh::{RecordStyle, format_sam_header_with_rg_and_cl};
use crate::retry_io::RetryIo;

/// The two mates of one fragment (`None` = unmapped).
pub type MatePair = (Option<MateAlignment>, Option<MateAlignment>);

/// Mandatory 28-byte RFC 1952 `BGZF` end-of-file marker required by `samtools`.
pub const BGZF_EOF: [u8; 28] = [
    0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43, 0x02, 0x00,
    0x1b, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
];

thread_local! {
    static BGZF_COMPRESS: RefCell<Compress> =
        RefCell::new(Compress::new(Compression::default(), false));
}

fn deflate_into(uncompressed: &[u8], blk: &mut Vec<u8>) -> io::Result<()> {
    BGZF_COMPRESS.with(|cell| {
        let mut comp = cell.borrow_mut();
        comp.reset();
        loop {
            let off = usize::try_from(comp.total_in()).unwrap_or(uncompressed.len());
            let prev_len = blk.len();
            match comp
                .compress_vec(&uncompressed[off..], blk, FlushCompress::Finish)
                .map_err(io::Error::other)?
            {
                Status::StreamEnd => return Ok(()),
                Status::Ok | Status::BufError => {
                    let extra = uncompressed.len().saturating_sub(off).max(4_096);
                    let stalled = blk.len() == prev_len
                        && usize::try_from(comp.total_in()).unwrap_or(0) == off;
                    let grow = if stalled {
                        (blk.capacity() - blk.len()).saturating_add(extra)
                    } else {
                        extra
                    };
                    blk.reserve(grow);
                }
            }
        }
    })
}

/// Compress an uncompressed `<= 65,280`-byte slice into a single RFC 1952 `BGZF` block via `zlib-rs`.
pub fn compress_bgzf_block(uncompressed: &[u8]) -> io::Result<Vec<u8>> {
    if uncompressed.len() > 65_280 {
        return Err(io::Error::new(ErrorKind::InvalidInput, "BGZF > 65,280 B"));
    }
    let mut blk = Vec::with_capacity((uncompressed.len() >> 1) + 82);
    blk.extend_from_slice(&[
        0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0x00, 0xff, 0x06, 0x00, b'B', b'C', 0x02, 0x00, 0, 0,
    ]);
    deflate_into(uncompressed, &mut blk)?;
    let mut crc = Crc::new();
    crc.update(uncompressed);
    blk.extend_from_slice(&crc.sum().to_le_bytes());
    #[expect(clippy::cast_possible_truncation, reason = "BGZF block <= 65280 B")]
    blk.extend_from_slice(&(uncompressed.len() as u32).to_le_bytes());
    if blk.len() > 65_536 {
        return Err(bad_bam("compressed BGZF block > 65,536 B"));
    }
    #[expect(clippy::cast_possible_truncation, reason = "total BGZF block <= 65536")]
    let bsize = (blk.len() - 1) as u16;
    blk[16..18].copy_from_slice(&bsize.to_le_bytes());
    Ok(blk)
}

/// Streaming `BGZF` BAM writer that emits header blocks, chunked alignment batches, and `BGZF_EOF`.
#[derive(Debug)]
pub struct StreamingBamWriter<W: Write> {
    wtr: W,
    pub(crate) style: RecordStyle,
    bytes_written: u64,
}

impl StreamingBamWriter<BufWriter<RetryIo<File>>> {
    /// Create a buffered streaming BAM file writer and emit the `BGZF`-compressed header.
    pub fn create<C: ContigView>(
        path: &Path,
        contigs: &[C],
        rg_and_cl: Option<(Option<&str>, Option<&str>)>,
    ) -> Result<Self, IoError> {
        if let Some(parent) = path.parent().filter(|p| !p.as_os_str().is_empty()) {
            std::fs::create_dir_all(parent).map_err(|source| IoError::File {
                path: parent.to_path_buf(),
                source,
            })?;
        }
        File::create(path)
            .map(|f| BufWriter::with_capacity(4 << 20, RetryIo::new(f)))
            .and_then(|w| Self::new(w, contigs, rg_and_cl.unwrap_or_default()))
            .map_err(|source| IoError::File {
                path: path.to_path_buf(),
                source,
            })
    }
}

impl<W: Write> StreamingBamWriter<W> {
    /// Initialize a streaming BAM writer and emit the `BGZF`-compressed `SO:coordinate` header.
    pub fn new<C: ContigView>(
        mut wtr: W,
        contigs: &[C],
        rg_and_cl: (Option<&str>, Option<&str>),
    ) -> io::Result<Self> {
        let bytes_written = write_bam_header_counted(&mut wtr, contigs, rg_and_cl)?;
        Ok(Self {
            wtr,
            style: RecordStyle::new(rg_and_cl.0, None),
            bytes_written,
        })
    }

    /// Compress and write a coordinate-sorted chunk of paired-end alignments.
    pub fn write_chunk(
        &mut self,
        pairs: &[FastqPair],
        mates: &[(Option<MateAlignment>, Option<MateAlignment>)],
    ) -> io::Result<()> {
        self.write_chunk_indexed(pairs, mates, &mut None)
    }

    /// Compress and write a coordinate-sorted chunk, updating `bai` with exact virtual offsets.
    pub(crate) fn write_chunk_indexed(
        &mut self,
        pairs: &[FastqPair],
        mates: &[(Option<MateAlignment>, Option<MateAlignment>)],
        bai: &mut Option<BaiBuilder>,
    ) -> io::Result<()> {
        let want_bai = bai.is_some();
        let records = chunk_records(pairs, mates);
        for sup in records.chunks(4_096 * 32) {
            let style = &self.style;
            let packed = sup
                .par_chunks(4_096)
                .map(|c| encode_and_compress_record_chunk(c, pairs, mates, style, want_bai))
                .collect::<io::Result<Vec<_>>>()?;
            for (blocks, spans) in packed {
                let base = self.bytes_written;
                self.write_raw(&blocks)?;
                if let Some(idx) = bai.as_mut() {
                    idx.push_group(base, &spans)?;
                }
            }
        }
        Ok(())
    }

    /// Compressed bytes written to the underlying BAM stream so far (for BGZF virtual offsets).
    pub(crate) const fn bytes_written(&self) -> u64 {
        self.bytes_written
    }

    /// Write already-compressed `BGZF` blocks (the external-sort merge in `bam_sort`).
    pub(crate) fn write_raw(&mut self, blocks: &[u8]) -> io::Result<()> {
        self.wtr.write_all(blocks)?;
        self.bytes_written += u64::try_from(blocks.len()).map_err(io::Error::other)?;
        Ok(())
    }

    /// Emit the mandatory 28-byte `BGZF_EOF` block and flush the underlying writer.
    pub fn finish(mut self) -> io::Result<W> {
        write_bam_eof_block(&mut self.wtr).map(|()| self.wtr)
    }
}

/// Write the `BGZF`-compressed `SO:coordinate` `BAM\1` header and reference dictionary to `wtr`.
pub fn write_bam_header_to_writer<W: Write, C: ContigView>(
    wtr: &mut W,
    contigs: &[C],
    rg_and_cl: (Option<&str>, Option<&str>),
) -> io::Result<()> {
    write_bam_header_counted(wtr, contigs, rg_and_cl).map(drop)
}

fn write_bam_header_counted<W: Write, C: ContigView>(
    wtr: &mut W,
    contigs: &[C],
    rg_and_cl: (Option<&str>, Option<&str>),
) -> io::Result<u64> {
    let mut written = 0u64;
    for slice in encode_bam_header_bytes(contigs, rg_and_cl.0, rg_and_cl.1).chunks(60_000) {
        let blk = compress_bgzf_block(slice)?;
        wtr.write_all(&blk)?;
        written += u64::try_from(blk.len()).map_err(io::Error::other)?;
    }
    Ok(written)
}

/// Coordinate-sort a batch of paired-end alignments and write it as `BGZF` BAM blocks to `wtr`.
pub fn write_bam_records_chunk<W: Write>(
    wtr: &mut W,
    pairs: &[FastqPair],
    mates: &[(Option<MateAlignment>, Option<MateAlignment>)],
    style: &RecordStyle,
) -> io::Result<()> {
    let records = chunk_records(pairs, mates);
    for sup in records.chunks(4_096 * 32) {
        for (b, _) in sup
            .par_chunks(4_096)
            .map(|c| encode_and_compress_record_chunk(c, pairs, mates, style, false))
            .collect::<io::Result<Vec<_>>>()?
        {
            wtr.write_all(&b)?;
        }
    }
    Ok(())
}

/// `(pair index, is_r2)` of every BAM record of a batch, in coordinate order.
pub(crate) fn chunk_records(
    pairs: &[FastqPair],
    mates: &[(Option<MateAlignment>, Option<MateAlignment>)],
) -> Vec<(usize, bool)> {
    let n_pairs = pairs.len().min(mates.len());
    let records = (0..n_pairs).flat_map(|i| {
        let is_pe = !pairs[i].r2.is_unpaired() || mates[i].1.is_some();
        [Some((i, false)), is_pe.then_some((i, true))]
            .into_iter()
            .flatten()
    });
    // Keys are unique (`i`, `is_r2`), so the parallel sort gives the same order as a serial one.
    let mut keyed: Vec<_> = records
        .map(|(i, is_r2)| (record_position(mates, i, is_r2), i, is_r2))
        .collect();
    keyed.par_sort_unstable();
    keyed.into_iter().map(|(_, i, is_r2)| (i, is_r2)).collect()
}

/// Coordinate sort position `(chrom_id, start)` of one record; unmapped pairs sort last.
pub(crate) fn record_position(
    mates: &[(Option<MateAlignment>, Option<MateAlignment>)],
    i: usize,
    is_r2: bool,
) -> (u8, u32) {
    let (a, b) = (mates[i].0.as_ref(), mates[i].1.as_ref());
    let m = if is_r2 { b.or(a) } else { a.or(b) };
    m.map_or((u8::MAX, u32::MAX), |x| (x.chrom_id, x.start_pos()))
}

/// Write the 28-byte RFC 1952 `BGZF_EOF` marker and flush `wtr`.
pub fn write_bam_eof_block<W: Write>(wtr: &mut W) -> io::Result<()> {
    wtr.write_all(&BGZF_EOF).and_then(|()| wtr.flush())
}

/// Write paired-end alignments directly to a coordinate-sorted multi-threaded `zlib-rs` `BGZF` `.bam` file.
pub fn write_paired_bam_file<C: ContigView>(
    path: &Path,
    contigs: &[C],
    pairs: &[FastqPair],
    mates: &[(Option<MateAlignment>, Option<MateAlignment>)],
) -> Result<(), IoError> {
    write_paired_bam_file_with_rg_and_cl(path, contigs, pairs, mates, (None, None))
}

/// Write paired-end alignments to a coordinate-sorted `.bam` file with optional `@RG` and `@PG` headers.
pub fn write_paired_bam_file_with_rg_and_cl<C: ContigView>(
    path: &Path,
    contigs: &[C],
    pairs: &[FastqPair],
    mates: &[(Option<MateAlignment>, Option<MateAlignment>)],
    rg_and_cl: (Option<&str>, Option<&str>),
) -> Result<(), IoError> {
    let mut w = StreamingBamWriter::create(path, contigs, Some(rg_and_cl))?;
    w.write_chunk(pairs, mates)
        .and_then(|()| w.finish().map(drop))
        .map_err(|source| IoError::File {
            path: path.to_path_buf(),
            source,
        })
}

pub(crate) fn encode_bam_header_bytes<C: ContigView>(
    contigs: &[C],
    read_group: Option<&str>,
    command_line: Option<&str>,
) -> Vec<u8> {
    let ver = env!("CARGO_PKG_VERSION");
    let text = format_sam_header_with_rg_and_cl(contigs, ver, read_group, command_line)
        .replace("@HD\tVN:1.6\tSO:unsorted", "@HD\tVN:1.6\tSO:coordinate");
    let mut out = Vec::with_capacity(text.len() + contigs.len() * 24 + 16);
    out.extend_from_slice(b"BAM\x01");
    out.extend_from_slice(&u32::try_from(text.len()).unwrap_or(0).to_le_bytes());
    out.extend_from_slice(text.as_bytes());
    out.extend_from_slice(&u32::try_from(contigs.len()).unwrap_or(0).to_le_bytes());
    for c in contigs {
        let (name, slen) = (c.contig_name(), c.contig_seq().len());
        out.extend_from_slice(&u32::try_from(name.len() + 1).unwrap_or(1).to_le_bytes());
        out.extend_from_slice(name.as_bytes());
        out.push(0);
        out.extend_from_slice(&u32::try_from(slen).unwrap_or(0).to_le_bytes());
    }
    out
}

/// Reusable scratch buffers for encoding a group of BAM records without per-record allocations.
#[derive(Default)]
pub(crate) struct BamScratch {
    pub(crate) rec: Vec<u8>,
    aux: Vec<u8>,
    cigar: Vec<u32>,
}

fn encode_and_compress_record_chunk(
    rec_chunk: &[(usize, bool)],
    pairs: &[FastqPair],
    mates: &[(Option<MateAlignment>, Option<MateAlignment>)],
    style: &RecordStyle,
    want_bai: bool,
) -> io::Result<(Vec<u8>, Vec<RecSpan>)> {
    let mut packer = BgzfPacker::new(want_bai);
    let mut scratch = BamScratch::default();
    for &(i, is_r2) in rec_chunk {
        scratch.rec.clear();
        encode_bam_record(&mut scratch, (pairs, mates), (i, is_r2), style);
        packer.push(&scratch.rec)?;
    }
    packer.finish_indexed()
}

/// Append the binary BAM record of mate `is_r2` of pair `i` to `scratch.rec`.
pub(crate) fn encode_bam_record(
    scratch: &mut BamScratch,
    (pairs, mates): (&[FastqPair], &[MatePair]),
    (i, is_r2): (usize, bool),
    style: &RecordStyle,
) {
    let (p, (m1, m2)) = (&pairs[i], &mates[i]);
    let (s1, s2) = crate::ga4gh::long_mate_seqs(p);
    let (rq, pair) = if is_r2 {
        ((&p.r2, s2, p.q2.as_slice()), (m2.as_ref(), m1.as_ref()))
    } else {
        ((&p.r1, s1, p.q1.as_slice()), (m1.as_ref(), m2.as_ref()))
    };
    let role = (!p.r2.is_unpaired() || m2.is_some()).then_some(!is_r2);
    append_bam_mate_record(scratch, (&p.id, role, style), rq, pair);
}

/// Packs one record group into BGZF blocks: a block closes before the record that would push it
/// past 65,280 bytes. In-memory and merged (external-sort) BAM output share this rule, so both
/// give the same bytes. When `index` is enabled, relative BGZF virtual offsets are recorded too.
#[derive(Default)]
pub(crate) struct BgzfPacker {
    raw: Vec<u8>,
    out: Vec<u8>,
    index: bool,
    pending: Vec<(RecMeta, usize, usize)>,
    spans: Vec<RecSpan>,
}

impl BgzfPacker {
    pub(crate) fn new(index: bool) -> Self {
        Self {
            index,
            ..Self::default()
        }
    }

    pub(crate) fn push(&mut self, rec: &[u8]) -> io::Result<()> {
        if !self.raw.is_empty() && self.raw.len() + rec.len() > 65_280 {
            self.flush_raw()?;
        }
        let u_start = self.raw.len();
        self.raw.extend_from_slice(rec);
        if self.index {
            self.pending
                .push((parse_rec_meta(rec)?, u_start, self.raw.len()));
        }
        Ok(())
    }

    fn flush_raw(&mut self) -> io::Result<()> {
        if self.raw.is_empty() {
            return Ok(());
        }
        if self.index {
            flush_bgzf_with_spans(&mut self.out, &self.raw, &mut self.pending, &mut self.spans)?;
        } else {
            flush_bgzf_blocks(&mut self.out, &self.raw)?;
        }
        self.raw.clear();
        Ok(())
    }

    pub(crate) fn finish_indexed(mut self) -> io::Result<(Vec<u8>, Vec<RecSpan>)> {
        self.flush_raw()?;
        Ok((self.out, self.spans))
    }
}

/// Compress `raw` as consecutive `<= 65,280`-byte BGZF blocks; one oversized record (a `> ~43 kb`
/// mate) may span several blocks (`SAMv1` 4.1).
pub(crate) fn flush_bgzf_blocks(out: &mut Vec<u8>, raw: &[u8]) -> io::Result<()> {
    for part in raw.chunks(65_280) {
        out.extend_from_slice(&compress_bgzf_block(part)?);
    }
    Ok(())
}

fn append_bam_mate_record(
    scratch: &mut BamScratch,
    (qname, mate_role, style): (&str, Option<bool>, &RecordStyle),
    (read, raw, raw_qual): (&PackedRead2Bit, Option<&[u8]>, &[u8]),
    (this_mate, other_mate): (Option<&MateAlignment>, Option<&MateAlignment>),
) {
    let q_bytes = &qname.as_bytes()[..qname.len().min(254)];
    #[expect(clippy::cast_possible_truncation, reason = "q_bytes.len() <= 254")]
    let l_rn = (q_bytes.len() + 1) as u8;
    let r_len = raw.map_or(usize::from(read.len), <[u8]>::len);
    let l_seq = u32::try_from(r_len).unwrap_or(0);
    let hdr_words = compute_bam_core_fields(
        (this_mate, other_mate),
        (mate_role, style),
        l_rn,
        l_seq,
        &mut scratch.cigar,
    );
    let is_rc = this_mate.is_some_and(|m| m.is_rc);
    let oriented = if is_rc { read.revcomp() } else { *read };
    scratch.aux.clear();
    if let Some(m) = this_mate {
        append_bam_aux_tags(&mut scratch.aux, m);
    }
    if let Some(id) = style.rg_id.as_ref().filter(|s| !s.is_empty()) {
        scratch.aux.extend_from_slice(b"RGZ");
        scratch.aux.extend_from_slice(id.as_bytes());
        scratch.aux.push(0);
    }
    let seq_b = (r_len + 1) >> 1;
    let bsz = 32 + usize::from(l_rn) + scratch.cigar.len() * 4 + seq_b + r_len + scratch.aux.len();
    let buf = &mut scratch.rec;
    #[expect(clippy::cast_possible_truncation, reason = "record < 64 KiB")]
    buf.extend_from_slice(&(bsz as u32).to_le_bytes());
    buf.extend(hdr_words.into_iter().flat_map(u32::to_le_bytes));
    buf.extend_from_slice(q_bytes);
    buf.push(0);
    buf.extend(scratch.cigar.iter().copied().flat_map(u32::to_le_bytes));
    if let Some(seq) = raw {
        append_ascii_bam_seq_and_qual(buf, seq, raw_qual, is_rc);
    } else {
        append_packed_bam_seq_and_qual(buf, &oriented, raw_qual, is_rc);
    }
    buf.extend_from_slice(&scratch.aux);
}

fn compute_bam_core_fields(
    (this_mate, other_mate): (Option<&MateAlignment>, Option<&MateAlignment>),
    (mate_role, style): (Option<bool>, &RecordStyle),
    l_rn: u8,
    read_len: u32,
    cigar: &mut Vec<u32>,
) -> [u32; 8] {
    cigar.clear();
    let mut flag: u16 = mate_role.map_or(0x0000, |f| if f { 0x0041 } else { 0x0081 });
    let (mut next_ref, mut next_pos) = if let Some(o) = other_mate {
        flag |= u16::from(o.is_rc) << 5;
        (
            i32::from(o.chrom_id),
            i32::try_from(o.start_pos()).unwrap_or(0),
        )
    } else {
        if mate_role.is_some() {
            flag |= 0x0008;
        }
        (-1, -1)
    };
    let (ref_id, pos, mapq, bin, tlen) = if let Some(m) = this_mate {
        flag |= u16::from(m.is_rc) << 4;
        let (r, p) = (
            i32::from(m.chrom_id),
            i32::try_from(m.start_pos()).unwrap_or(0),
        );
        if other_mate.is_none() && mate_role.is_some() {
            (next_ref, next_pos) = (r, p);
        }
        let tl = mate_role.map_or(0, |is_first| {
            crate::ga4gh::compute_pair_tlen(m, other_mate, is_first, &mut flag)
        });
        let b = bam_reg2bin(m.start_pos(), m.end_pos().max(m.start_pos() + 1));
        crate::ga4gh::encode_mate_cigar_ops_into(m, read_len, cigar);
        (r, p, style.mapq(m), b, tl)
    } else {
        flag |= 0x0004;
        let b = u32::try_from(next_pos).map_or(4680, |p| bam_reg2bin(p, p + 1));
        (next_ref, next_pos, 0, b, 0)
    };
    #[expect(clippy::cast_possible_truncation, reason = "cigar ops <= 16")]
    let n_cigar = cigar.len() as u16;
    let w2 = u32::from(l_rn) | (u32::from(mapq) << 8) | (u32::from(bin) << 16);
    let w3 = u32::from(n_cigar) | (u32::from(flag) << 16);
    let [r, p, nr, np, tl] = [ref_id, pos, next_ref, next_pos, tlen].map(i32::cast_unsigned);
    [r, p, w2, w3, read_len, nr, np, tl]
}

fn append_packed_bam_seq_and_qual(
    buf: &mut Vec<u8>,
    read: &PackedRead2Bit,
    raw_qual: &[u8],
    is_rc: bool,
) {
    let len = usize::from(read.len);
    for i in (0..len).step_by(2) {
        buf.push((bam_nt_code(read, i) << 4) | bam_nt_code(read, i + 1));
    }
    if raw_qual.len() != len {
        buf.extend((0..len).map(|pos| {
            let hq = ((read.hq_mask[pos >> 6] >> (pos & 63)) & 1) != 0;
            if hq { 37 } else { 10 }
        }));
    } else if is_rc {
        buf.extend(raw_qual.iter().rev().map(|q| q.saturating_sub(33)));
    } else {
        buf.extend(raw_qual.iter().map(|q| q.saturating_sub(33)));
    }
}

/// Encode an ASCII sequence (`acgt`/`ACGT`/`Uu`) as BAM 4-bit `SEQ` nibbles plus Phred `QUAL`.
pub(crate) fn append_ascii_bam_seq_and_qual(
    buf: &mut Vec<u8>,
    seq: &[u8],
    raw_qual: &[u8],
    is_rc: bool,
) {
    let fwd = |b: u8| match b | 0x20 {
        b'a' => 1u8,
        b'c' => 2,
        b'g' => 4,
        b't' | b'u' => 8,
        _ => 15,
    };
    let rc = |b: u8| match b | 0x20 {
        b'a' => 8u8,
        b'c' => 4,
        b'g' => 2,
        b't' | b'u' => 1,
        _ => 15,
    };
    if is_rc {
        let mut it = seq.iter().rev().copied();
        while let Some(a) = it.next() {
            buf.push((rc(a) << 4) | it.next().map_or(0, rc));
        }
    } else {
        buf.extend(
            seq.chunks(2)
                .map(|c| (fwd(c[0]) << 4) | c.get(1).copied().map_or(0, fwd)),
        );
    }
    if raw_qual.len() != seq.len() {
        buf.extend(core::iter::repeat_n(0xFF, seq.len()));
    } else if is_rc {
        buf.extend(raw_qual.iter().rev().map(|q| q.saturating_sub(33)));
    } else {
        buf.extend(raw_qual.iter().map(|q| q.saturating_sub(33)));
    }
}

#[inline]
#[expect(clippy::cast_possible_truncation, reason = "2-bit index < 4")]
const fn bam_nt_code(r: &PackedRead2Bit, p: usize) -> u8 {
    if p >= r.len as usize {
        0
    } else if ((r.n_mask[p >> 6] >> (p & 63)) & 1) != 0 {
        15
    } else {
        let idx =
            (((r.seq_hi[p >> 6] >> (p & 63)) & 1) << 1) | ((r.seq_lo[p >> 6] >> (p & 63)) & 1);
        [1, 2, 4, 8][idx as usize]
    }
}

fn append_bam_aux_tags(aux: &mut Vec<u8>, m: &MateAlignment) {
    let (nh, nm, [as_lo, as_hi]) = (m.nh.max(1), m.nm(), m.as_score().to_le_bytes());
    aux.extend_from_slice(&[
        b'N', b'H', b'C', nh, b'H', b'I', b'C', 1, b'A', b'S', b'S', as_lo, as_hi, b'N', b'M',
        b'C', nm,
    ]);
    if let Some(xs) = m.xs_strand() {
        aux.extend_from_slice(&[b'X', b'S', b'A', xs as u8]);
    }
    if m.hp != 0 {
        aux.extend_from_slice(&[b'H', b'P', b'C', m.hp, b'P', b'S', b'I']);
        aux.extend_from_slice(&m.ps.to_le_bytes());
    }
}

#[expect(clippy::cast_possible_truncation, reason = "BAI bin <= 37449")]
pub(crate) fn bam_reg2bin(beg: u32, end_excl: u32) -> u16 {
    let end = end_excl.saturating_sub(1);
    for &(sh, base) in &[(14, 4681u32), (17, 585), (20, 73), (23, 9), (26, 1)] {
        if (beg >> sh) == (end >> sh) {
            return (base + (beg >> sh)) as u16;
        }
    }
    0
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn xs_comes_from_the_first_junction_with_a_known_strand() {
        use pulsar_core::splicing::{AlignedSpan, CandidateJunction, SpliceStrand};
        let span = AlignedSpan::new(0, 50, 50);
        let tier = pulsar_core::realign::RealignTier::Tier0HammingVcf;
        let mut mate = MateAlignment::single_span((0, false, tier), (0, 0, 0, 0), (0, 50), span);
        let junc = |strand| CandidateJunction::new(50, 200, 50, 50, strand);
        for strands in [
            [SpliceStrand::NonCanonical, SpliceStrand::Reverse],
            [SpliceStrand::Reverse, SpliceStrand::NonCanonical],
        ] {
            (mate.junctions[0], mate.junctions[1]) = (junc(strands[0]), junc(strands[1]));
            mate.junc_cnt = 2;
            let mut aux = Vec::new();
            append_bam_aux_tags(&mut aux, &mate);
            assert!(aux.ends_with(b"XSA-"), "{strands:?}");
        }
    }

    #[test]
    fn compress_bgzf_block_matches_fresh_deflate_encoder_byte_for_byte() -> io::Result<()> {
        use flate2::write::DeflateEncoder;

        fn ref_bgzf(uncompressed: &[u8]) -> io::Result<Vec<u8>> {
            let mut blk = Vec::with_capacity((uncompressed.len() >> 1) + 64);
            blk.extend_from_slice(&[
                0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0x00, 0xff, 0x06, 0x00, b'B', b'C', 0x02, 0x00,
                0, 0,
            ]);
            let mut enc = DeflateEncoder::new(&mut blk, Compression::default());
            enc.write_all(uncompressed).and_then(|()| enc.finish())?;
            let mut crc = Crc::new();
            crc.update(uncompressed);
            blk.extend_from_slice(&crc.sum().to_le_bytes());
            #[expect(clippy::cast_possible_truncation, reason = "BGZF block <= 65280 B")]
            blk.extend_from_slice(&(uncompressed.len() as u32).to_le_bytes());
            #[expect(clippy::cast_possible_truncation, reason = "total BGZF block <= 65536")]
            let bsize = (blk.len() - 1) as u16;
            blk[16..18].copy_from_slice(&bsize.to_le_bytes());
            Ok(blk)
        }

        let mut x = 0x9e37_79b9_7f4a_7c15u64;
        let mut pseudo_random = |n: usize| -> Vec<u8> {
            (0..n)
                .map(|_| {
                    x ^= x << 13;
                    x ^= x >> 7;
                    x ^= x << 17;
                    (x >> 56) as u8
                })
                .collect()
        };
        let blocks: Vec<Vec<u8>> = vec![
            Vec::new(),
            b"A".to_vec(),
            b"ACGTACGTACGT".repeat(100),
            (0..32_768).map(|i| b"ACGTN"[i % 5]).collect(),
            b"BAM\x01@HD\tVN:1.6\tSO:coordinate\n".repeat(2_000),
            pseudo_random(1_024),
            pseudo_random(65_280),
            b"ACGT".repeat(16_320),
        ];
        // Run twice consecutively on the same thread to exercise `Compress::reset()` across blocks.
        for round in 0..2 {
            for (idx, payload) in blocks.iter().enumerate() {
                let got = compress_bgzf_block(payload)?;
                let want = ref_bgzf(payload)?;
                assert_eq!(
                    got,
                    want,
                    "round {round} block {idx} (len {})",
                    payload.len()
                );
            }
        }
        Ok(())
    }
}

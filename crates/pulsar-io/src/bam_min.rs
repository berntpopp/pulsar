//! Minimal pure-Rust binary BAM v1 reader for `STAR` and `FRASER 2.0` golden validation.
//!
//! Decompresses BGZF streams directly via `flate2::read::MultiGzDecoder` and parses
//! binary BAM v1 alignment blocks without invoking external `samtools`, grouping primary
//! paired-end mates by `(qname, chrom_id)` into [`FragmentObservation`]s.

use std::fs::File;
use std::io::{self, BufReader, BufWriter, ErrorKind, Read, Write};
use std::path::Path;

use flate2::read::MultiGzDecoder;
use flate2::write::DeflateEncoder;
use flate2::{Compression, Crc};
use pulsar_core::aligner::MateAlignment;
use pulsar_core::index::rayon::prelude::*;
use pulsar_core::seq::PackedRead2Bit;
use pulsar_core::splicing::{
    AlignedSpan, CandidateJunction, FragmentObservation, HaplotypeTag, SpliceStrand,
};
use rustc_hash::FxHashMap;

use crate::error::IoError;
use crate::fasta::FastaContig;
use crate::fastq::FastqPair;
use crate::ga4gh::format_sam_header;

/// Mandatory 28-byte RFC 1952 `BGZF` end-of-file marker required by `samtools`.
pub const BGZF_EOF: [u8; 28] = [
    0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43, 0x02, 0x00,
    0x1b, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
];

/// Summary of primary alignments and deduplicated paired-end fragments parsed from a BAM.
#[derive(Debug, Default)]
pub struct BamFragmentSummary {
    pub ref_names: Vec<String>,
    pub primary_records: usize,
    pub fragments: Vec<FragmentObservation>,
    pub frag_loci_by_qname: FxHashMap<String, (u8, u32, u32)>,
}

/// Read all primary alignments (`(flag & 0x904) == 0`) from a BAM file and group mates by `(qname, chrom_id)`.
///
/// Small indels `<= max_indel_bridge` (typically `2` bp) are bridged within a single [`AlignedSpan`]
/// to match `FRASER 2.0` unspliced site counting semantics.
///
/// # Errors
/// Returns [`IoError`] on file I/O failure or invalid `BAM\1` magic bytes.
pub fn read_bam_fragments(
    path: &Path,
    max_indel_bridge: u32,
) -> Result<BamFragmentSummary, IoError> {
    let file = File::open(path).map_err(|source| IoError::File {
        path: path.to_path_buf(),
        source,
    })?;
    let mut rdr = BufReader::with_capacity(128 * 1024, MultiGzDecoder::new(file));
    let ref_names = read_bam_header(&mut rdr, path)?;

    let mut primary_records = 0usize;
    let mut grouped: FxHashMap<(String, u8), FragmentObservation> = FxHashMap::default();
    let mut loci: FxHashMap<String, (u8, u32, u32)> = FxHashMap::default();
    let mut rec_buf: Vec<u8> = Vec::with_capacity(1_024);

    while read_next_record_bytes(&mut rdr, path, &mut rec_buf)? {
        if let Some(parsed) = decode_primary_bam_record(&rec_buf, max_indel_bridge) {
            primary_records += 1;
            update_qname_locus(&mut loci, &parsed);
            let entry = grouped
                .entry((parsed.qname, parsed.chrom_id))
                .or_insert_with(|| FragmentObservation {
                    chrom_id: parsed.chrom_id,
                    haplotype: HaplotypeTag::Unknown,
                    spans: Vec::new(),
                    junctions: Vec::new(),
                });
            entry.spans.extend(parsed.spans);
            entry.junctions.extend(parsed.junctions);
        }
    }

    let mut keys: Vec<(String, u8)> = grouped.keys().cloned().collect();
    keys.sort_unstable();
    let mut fragments = Vec::with_capacity(keys.len());
    for k in keys {
        if let Some(f) = grouped.remove(&k) {
            fragments.push(f);
        }
    }

    Ok(BamFragmentSummary {
        ref_names,
        primary_records,
        fragments,
        frag_loci_by_qname: loci,
    })
}

struct ParsedBamRecord {
    qname: String,
    chrom_id: u8,
    spans: Vec<AlignedSpan>,
    junctions: Vec<CandidateJunction>,
}

fn update_qname_locus(loci: &mut FxHashMap<String, (u8, u32, u32)>, rec: &ParsedBamRecord) {
    let Some(first) = rec.spans.first() else {
        return;
    };
    let last_end = rec.spans.last().map_or(first.end, |s| s.end);
    let entry = loci
        .entry(rec.qname.clone())
        .or_insert((rec.chrom_id, first.start, last_end));
    if entry.0 == rec.chrom_id {
        entry.1 = entry.1.min(first.start);
        entry.2 = entry.2.max(last_end);
    }
}

fn read_bam_header(rdr: &mut impl Read, path: &Path) -> Result<Vec<String>, IoError> {
    let mut magic = [0u8; 4];
    read_exact_io(rdr, &mut magic, path)?;
    if &magic != b"BAM\x01" {
        return Err(IoError::Parse {
            path: path.to_path_buf(),
            detail: "invalid BAM\\1 magic header".to_owned(),
        });
    }
    let l_text = read_u32_le(rdr, path)? as usize;
    let mut text = vec![0u8; l_text];
    read_exact_io(rdr, &mut text, path)?;

    let n_ref = read_u32_le(rdr, path)? as usize;
    let mut names = Vec::with_capacity(n_ref);
    for _ in 0..n_ref {
        let l_name = read_u32_le(rdr, path)? as usize;
        let mut name_buf = vec![0u8; l_name];
        read_exact_io(rdr, &mut name_buf, path)?;
        let _l_ref = read_u32_le(rdr, path)?;
        if name_buf.last() == Some(&0) {
            name_buf.pop();
        }
        names.push(String::from_utf8_lossy(&name_buf).into_owned());
    }
    Ok(names)
}

fn read_next_record_bytes(
    rdr: &mut impl Read,
    path: &Path,
    buf: &mut Vec<u8>,
) -> Result<bool, IoError> {
    let mut sz_bytes = [0u8; 4];
    match rdr.read_exact(&mut sz_bytes) {
        Ok(()) => {}
        Err(e) if e.kind() == ErrorKind::UnexpectedEof => return Ok(false),
        Err(source) => {
            return Err(IoError::File {
                path: path.to_path_buf(),
                source,
            });
        }
    }
    let block_size = u32::from_le_bytes(sz_bytes) as usize;
    buf.resize(block_size, 0);
    read_exact_io(rdr, buf, path)?;
    Ok(true)
}

fn decode_primary_bam_record(rec: &[u8], max_indel_bridge: u32) -> Option<ParsedBamRecord> {
    if rec.len() < 32 {
        return None;
    }
    let ref_id = i32::from_le_bytes([rec[0], rec[1], rec[2], rec[3]]);
    let pos = i32::from_le_bytes([rec[4], rec[5], rec[6], rec[7]]);
    let l_read_name = usize::from(rec[8]);
    let n_cigar_op = usize::from(u16::from_le_bytes([rec[12], rec[13]]));
    let flag = u16::from_le_bytes([rec[14], rec[15]]);
    // Exclude unmapped (0x4), secondary (0x100), supplementary (0x800), QC-fail (0x200), duplicate (0x400)
    if (flag & 0x0F04) != 0 || ref_id < 0 || pos < 0 || l_read_name == 0 {
        return None;
    }
    let chrom_id = u8::try_from(ref_id).ok()?;
    #[expect(clippy::cast_sign_loss, reason = "pos >= 0 checked above")]
    let pos_u32 = pos as u32;

    let cigar_off = 32 + l_read_name;
    let cigar_end = cigar_off + 4 * n_cigar_op;
    if cigar_end > rec.len() || n_cigar_op == 0 {
        return None;
    }
    let qname_raw = &rec[32..32 + l_read_name];
    let qname_trim = qname_raw.strip_suffix(&[0]).unwrap_or(qname_raw);
    let qname = String::from_utf8_lossy(qname_trim).into_owned();

    let (spans, junctions) =
        decode_cigar_blocks(&rec[cigar_off..cigar_end], pos_u32, max_indel_bridge);
    Some(ParsedBamRecord {
        qname,
        chrom_id,
        spans,
        junctions,
    })
}

struct CigarDecodeState {
    spans: Vec<AlignedSpan>,
    pending_introns: Vec<(u32, u32, u16)>,
    junctions: Vec<CandidateJunction>,
    ref_cursor: u32,
    blk_start: u32,
    blk_matched: u32,
}

impl CigarDecodeState {
    fn flush(&mut self) {
        if self.blk_matched == 0 || self.ref_cursor <= self.blk_start {
            return;
        }
        let matched_u16 = u16::try_from(self.blk_matched).unwrap_or(u16::MAX);
        self.spans.push(AlignedSpan::new(
            self.blk_start,
            self.ref_cursor,
            matched_u16,
        ));
        for (donor, acceptor, left_anchor) in self.pending_introns.drain(..) {
            self.junctions.push(CandidateJunction::new(
                donor,
                acceptor,
                left_anchor,
                matched_u16,
                SpliceStrand::Unknown,
            ));
        }
    }
}

fn decode_cigar_blocks(
    cigar_bytes: &[u8],
    start_pos: u32,
    max_indel_bridge: u32,
) -> (Vec<AlignedSpan>, Vec<CandidateJunction>) {
    let mut st = CigarDecodeState {
        spans: Vec::new(),
        pending_introns: Vec::new(),
        junctions: Vec::new(),
        ref_cursor: start_pos,
        blk_start: start_pos,
        blk_matched: 0,
    };

    for &chunk in cigar_bytes.as_chunks::<4>().0 {
        let raw = u32::from_le_bytes(chunk);
        let op = raw & 0xF;
        let len = raw >> 4;
        match op {
            0 | 7 | 8 => {
                if st.blk_matched == 0 {
                    st.blk_start = st.ref_cursor;
                }
                st.ref_cursor += len;
                st.blk_matched += len;
            }
            2 => {
                if st.blk_matched > 0 && len <= max_indel_bridge {
                    st.ref_cursor += len;
                } else {
                    st.flush();
                    st.ref_cursor += len;
                    st.blk_start = st.ref_cursor;
                    st.blk_matched = 0;
                }
            }
            3 => {
                let left_anchor = u16::try_from(st.blk_matched).unwrap_or(u16::MAX);
                st.flush();
                let donor = st.ref_cursor;
                st.ref_cursor += len;
                if len > 0 {
                    st.pending_introns.push((donor, st.ref_cursor, left_anchor));
                }
                st.blk_start = st.ref_cursor;
                st.blk_matched = 0;
            }
            _ => {}
        }
    }
    st.flush();
    (st.spans, st.junctions)
}

fn read_exact_io(rdr: &mut impl Read, buf: &mut [u8], path: &Path) -> Result<(), IoError> {
    rdr.read_exact(buf).map_err(|source| IoError::File {
        path: path.to_path_buf(),
        source,
    })
}

fn read_u32_le(rdr: &mut impl Read, path: &Path) -> Result<u32, IoError> {
    let mut b = [0u8; 4];
    read_exact_io(rdr, &mut b, path)?;
    Ok(u32::from_le_bytes(b))
}

/// Compress an uncompressed `<= 65,280`-byte slice into a single RFC 1952 `BGZF` block via `zlib-rs`.
pub fn compress_bgzf_block(uncompressed: &[u8]) -> io::Result<Vec<u8>> {
    let mut blk = Vec::with_capacity((uncompressed.len() >> 1) + 64);
    blk.extend_from_slice(&[
        0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0x00, 0xff, 0x06, 0x00, b'B', b'C', 0x02, 0x00, 0, 0,
    ]);
    let mut enc = DeflateEncoder::new(&mut blk, Compression::default());
    enc.write_all(uncompressed)?;
    enc.finish()?;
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

/// Write paired-end alignments directly to a multi-threaded `zlib-rs` `BGZF` `.bam` file.
pub fn write_paired_bam_file(
    path: &Path,
    contigs: &[FastaContig],
    pairs: &[FastqPair],
    mates: &[(Option<MateAlignment>, Option<MateAlignment>)],
) -> Result<(), IoError> {
    let file = File::create(path).map_err(|s| map_file_err(path, s))?;
    let mut wtr = BufWriter::with_capacity(4 * 1024 * 1024, file);
    let hdr_raw = encode_bam_header_bytes(contigs);
    for slice in hdr_raw.chunks(60_000) {
        let gz = compress_bgzf_block(slice).map_err(|s| map_file_err(path, s))?;
        wtr.write_all(&gz).map_err(|s| map_file_err(path, s))?;
    }
    let mut indices: Vec<usize> = (0..pairs.len().min(mates.len())).collect();
    indices.sort_unstable_by_key(|&i| {
        let locus = mates[i]
            .0
            .or(mates[i].1)
            .map_or((u8::MAX, u32::MAX), |m| (m.chrom_id, m.start_pos()));
        (locus, i)
    });
    let chunks: io::Result<Vec<Vec<u8>>> = indices
        .par_chunks(2_048)
        .map(|idx_chunk| encode_and_compress_pair_chunk(idx_chunk, pairs, mates))
        .collect();
    for compressed in chunks.map_err(|s| map_file_err(path, s))? {
        wtr.write_all(&compressed)
            .map_err(|s| map_file_err(path, s))?;
    }
    wtr.write_all(&BGZF_EOF)
        .map_err(|s| map_file_err(path, s))?;
    wtr.flush().map_err(|s| map_file_err(path, s))
}

fn map_file_err(path: &Path, source: io::Error) -> IoError {
    IoError::File {
        path: path.to_path_buf(),
        source,
    }
}

fn encode_bam_header_bytes(contigs: &[FastaContig]) -> Vec<u8> {
    let text = format_sam_header(contigs, env!("CARGO_PKG_VERSION"));
    let mut out = Vec::with_capacity(text.len() + contigs.len() * 24 + 16);
    out.extend_from_slice(b"BAM\x01");
    let l_text = u32::try_from(text.len()).unwrap_or(0);
    out.extend_from_slice(&l_text.to_le_bytes());
    out.extend_from_slice(text.as_bytes());
    let n_ref = u32::try_from(contigs.len()).unwrap_or(0);
    out.extend_from_slice(&n_ref.to_le_bytes());
    for c in contigs {
        let l_name = u32::try_from(c.name.len() + 1).unwrap_or(1);
        let l_ref = u32::try_from(c.seq.len()).unwrap_or(0);
        out.extend_from_slice(&l_name.to_le_bytes());
        out.extend_from_slice(c.name.as_bytes());
        out.push(0);
        out.extend_from_slice(&l_ref.to_le_bytes());
    }
    out
}

fn encode_and_compress_pair_chunk(
    idx_chunk: &[usize],
    pairs: &[FastqPair],
    mates: &[(Option<MateAlignment>, Option<MateAlignment>)],
) -> io::Result<Vec<u8>> {
    let mut raw = Vec::with_capacity(48 * 1024);
    let mut out = Vec::with_capacity(24 * 1024);
    for &i in idx_chunk {
        let p = &pairs[i];
        let (m1, m2) = &mates[i];
        append_bam_mate_record(
            &mut raw,
            (&p.id, true),
            (&p.r1, &p.q1),
            (m1.as_ref(), m2.as_ref()),
        );
        append_bam_mate_record(
            &mut raw,
            (&p.id, false),
            (&p.r2, &p.q2),
            (m2.as_ref(), m1.as_ref()),
        );
        if raw.len() >= 56 * 1024 {
            out.extend_from_slice(&compress_bgzf_block(&raw)?);
            raw.clear();
        }
    }
    if !raw.is_empty() {
        out.extend_from_slice(&compress_bgzf_block(&raw)?);
    }
    Ok(out)
}

struct BamCoreFields {
    flag: u16,
    ref_id: i32,
    pos: i32,
    mapq: u8,
    bin: u16,
    next_ref: i32,
    next_pos: i32,
    tlen: i32,
    cigar: Vec<u32>,
}

fn append_bam_mate_record(
    buf: &mut Vec<u8>,
    meta: (&str, bool),
    rq: (&PackedRead2Bit, &[u8]),
    pair: (Option<&MateAlignment>, Option<&MateAlignment>),
) {
    let (qname, is_first) = meta;
    let (read, raw_qual) = rq;
    let (this_mate, other_mate) = pair;
    let q_bytes = &qname.as_bytes()[..qname.len().min(254)];
    #[expect(clippy::cast_possible_truncation, reason = "q_bytes.len() <= 254")]
    let l_read_name = (q_bytes.len() + 1) as u8;
    let l_seq = u32::from(read.len);
    let c = compute_bam_core_fields(this_mate, other_mate, is_first, l_seq);
    let is_rc = this_mate.is_some_and(|m| m.is_rc);
    let oriented = if is_rc { read.revcomp() } else { *read };
    let mut aux = Vec::with_capacity(16);
    if let Some(m) = this_mate {
        append_bam_aux_tags(&mut aux, m);
    }
    let seq_bytes_len = (usize::from(read.len) + 1) >> 1;
    let block_size = 32
        + usize::from(l_read_name)
        + c.cigar.len() * 4
        + seq_bytes_len
        + usize::from(read.len)
        + aux.len();
    #[expect(clippy::cast_possible_truncation, reason = "record < 64 KiB")]
    buf.extend_from_slice(&(block_size as u32).to_le_bytes());
    buf.extend_from_slice(&c.ref_id.to_le_bytes());
    buf.extend_from_slice(&c.pos.to_le_bytes());
    buf.push(l_read_name);
    buf.push(c.mapq);
    buf.extend_from_slice(&c.bin.to_le_bytes());
    #[expect(clippy::cast_possible_truncation, reason = "cigar ops <= 16")]
    buf.extend_from_slice(&(c.cigar.len() as u16).to_le_bytes());
    buf.extend_from_slice(&c.flag.to_le_bytes());
    buf.extend_from_slice(&l_seq.to_le_bytes());
    buf.extend_from_slice(&c.next_ref.to_le_bytes());
    buf.extend_from_slice(&c.next_pos.to_le_bytes());
    buf.extend_from_slice(&c.tlen.to_le_bytes());
    buf.extend_from_slice(q_bytes);
    buf.push(0);
    for op in c.cigar {
        buf.extend_from_slice(&op.to_le_bytes());
    }
    append_packed_bam_seq_and_qual(buf, &oriented, raw_qual, is_rc);
    buf.extend_from_slice(&aux);
}

fn compute_bam_core_fields(
    this_mate: Option<&MateAlignment>,
    other_mate: Option<&MateAlignment>,
    is_first: bool,
    read_len: u32,
) -> BamCoreFields {
    let mut flag: u16 = if is_first { 0x0041 } else { 0x0081 };
    let (mut next_ref, mut next_pos) = if let Some(o) = other_mate {
        flag |= u16::from(o.is_rc) << 5;
        let op = i32::try_from(o.start_pos()).unwrap_or(0);
        (i32::from(o.chrom_id), op)
    } else {
        flag |= 0x0008;
        (-1, -1)
    };
    let Some(m) = this_mate else {
        flag |= 0x0004;
        return BamCoreFields {
            flag,
            ref_id: next_ref,
            pos: next_pos,
            mapq: 0,
            bin: 4680,
            next_ref,
            next_pos,
            tlen: 0,
            cigar: Vec::new(),
        };
    };
    flag |= u16::from(m.is_rc) << 4;
    let ref_id = i32::from(m.chrom_id);
    let pos = i32::try_from(m.start_pos()).unwrap_or(0);
    if other_mate.is_none() {
        (next_ref, next_pos) = (ref_id, pos);
    }
    let tlen = compute_pair_tlen(m, other_mate, is_first, &mut flag);
    BamCoreFields {
        flag,
        ref_id,
        pos,
        mapq: m.mapq(),
        bin: bam_reg2bin(m.start_pos(), m.end_pos().max(m.start_pos() + 1)),
        next_ref,
        next_pos,
        tlen,
        cigar: encode_mate_cigar_ops(m, read_len),
    }
}

fn compute_pair_tlen(
    m: &MateAlignment,
    other_mate: Option<&MateAlignment>,
    is_first: bool,
    flag: &mut u16,
) -> i32 {
    let Some(o) = other_mate else {
        return 0;
    };
    if m.chrom_id != o.chrom_id {
        return 0;
    }
    if m.is_proper_pair(o) {
        *flag |= 0x0002;
    }
    let (lo, hi) = (
        m.start_pos().min(o.start_pos()),
        m.end_pos().max(o.end_pos()),
    );
    let span = i32::try_from(hi.saturating_sub(lo)).unwrap_or(0);
    if m.start_pos() < o.start_pos() || (m.start_pos() == o.start_pos() && is_first) {
        span
    } else {
        -span
    }
}

pub(crate) fn encode_mate_cigar_ops(m: &MateAlignment, read_len: u32) -> Vec<u32> {
    let s5 = u32::from(m.r_start).min(read_len);
    let r_end = u32::from(m.r_end).min(read_len);
    if m.indel_delta != 0
        && r_end > s5 + 2
        && let Some(ops) = encode_indel_cigar_ops(m, read_len, s5, r_end)
    {
        return ops;
    }
    let spans = m.spans_slice();
    let q_sum: u32 = spans.iter().map(|s| s.end.saturating_sub(s.start)).sum();
    if spans.is_empty() || q_sum == 0 || s5 + q_sum > read_len {
        return vec![read_len << 4];
    }
    let s3 = read_len - (s5 + q_sum);
    let mut ops = Vec::with_capacity(spans.len() * 2 + 2);
    if s5 > 0 {
        ops.push((s5 << 4) | 4);
    }
    for (i, sp) in spans.iter().enumerate() {
        if i > 0 {
            let gap = sp.start.saturating_sub(spans[i - 1].end);
            if gap > 0 {
                ops.push((gap << 4) | if m.junc_cnt > 0 || gap > 4 { 3 } else { 2 });
            }
        }
        ops.push(sp.end.saturating_sub(sp.start) << 4);
    }
    if s3 > 0 {
        ops.push((s3 << 4) | 4);
    }
    ops
}

pub(crate) fn encode_indel_cigar_ops(
    m: &MateAlignment,
    read_len: u32,
    s5: u32,
    r_end: u32,
) -> Option<Vec<u32>> {
    let spans = m.spans_slice();
    if spans.is_empty() || r_end <= s5 + 2 {
        return None;
    }
    let (indels, n_ind) = m.indels();
    let mut ops = Vec::with_capacity(spans.len() * 2 + n_ind * 2 + 2);
    if s5 > 0 {
        ops.push((s5 << 4) | 4);
    }
    let mut state = (s5, 0usize);
    for (i, sp) in spans.iter().enumerate() {
        if i > 0 {
            let gap = sp.start.saturating_sub(spans[i - 1].end);
            if gap > 0 {
                ops.push((gap << 4) | if m.junc_cnt > 0 || gap > 4 { 3 } else { 2 });
            }
        }
        let info = (sp.end.saturating_sub(sp.start), r_end, i + 1 == spans.len());
        crate::ga4gh::push_span_indels(indels, n_ind, info, &mut state, &mut ops)?;
    }
    if state.1 < n_ind || state.0 != r_end {
        return None;
    }
    let s3 = read_len.saturating_sub(r_end);
    if s3 > 0 {
        ops.push((s3 << 4) | 4);
    }
    Some(ops)
}

fn append_packed_bam_seq_and_qual(
    buf: &mut Vec<u8>,
    read: &PackedRead2Bit,
    raw_qual: &[u8],
    is_rc: bool,
) {
    let len = usize::from(read.len);
    for i in (0..len).step_by(2) {
        let hi_nib = bam_nt_code(read, i);
        let lo_nib = if i + 1 < len {
            bam_nt_code(read, i + 1)
        } else {
            0
        };
        buf.push((hi_nib << 4) | lo_nib);
    }
    if raw_qual.len() == len {
        if is_rc {
            buf.extend(raw_qual.iter().rev().map(|q| q.saturating_sub(33)));
        } else {
            buf.extend(raw_qual.iter().map(|q| q.saturating_sub(33)));
        }
    } else {
        for pos in 0..len {
            let hq = ((read.hq_mask[pos >> 6] >> (pos & 63)) & 1) != 0;
            buf.push(if hq { 37 } else { 10 });
        }
    }
}

#[inline]
#[expect(clippy::cast_possible_truncation, reason = "2-bit index < 4")]
const fn bam_nt_code(read: &PackedRead2Bit, pos: usize) -> u8 {
    let (w, b) = (pos >> 6, pos & 63);
    if ((read.n_mask[w] >> b) & 1) != 0 {
        return 15;
    }
    let idx = (((read.seq_hi[w] >> b) & 1) << 1) | ((read.seq_lo[w] >> b) & 1);
    [1, 2, 4, 8][idx as usize]
}

fn append_bam_aux_tags(aux: &mut Vec<u8>, m: &MateAlignment) {
    let (nh, nm, as_sc) = (m.nh.max(1), m.nm(), m.as_score());
    aux.extend_from_slice(&[
        b'N', b'H', b'C', nh, b'H', b'I', b'C', 1, b'A', b'S', b'C', as_sc, b'N', b'M', b'C', nm,
    ]);
    if let Some(jn) = m.junctions_slice().first() {
        match jn.strand {
            SpliceStrand::Forward => aux.extend_from_slice(b"XSA+"),
            SpliceStrand::Reverse => aux.extend_from_slice(b"XSA-"),
            SpliceStrand::Unknown | SpliceStrand::NonCanonical => {}
        }
    }
    if m.alt_matches > 0 {
        aux.extend_from_slice(&[b'H', b'P', b'C', 1]);
    }
}

#[expect(
    clippy::cast_possible_truncation,
    reason = "BAI bin index <= 37449 fits in u16"
)]
fn bam_reg2bin(beg: u32, end_excl: u32) -> u16 {
    let end = end_excl.saturating_sub(1);
    for &(sh, base) in &[(14, 4681u32), (17, 585), (20, 73), (23, 9), (26, 1)] {
        if (beg >> sh) == (end >> sh) {
            return (base + (beg >> sh)) as u16;
        }
    }
    0
}

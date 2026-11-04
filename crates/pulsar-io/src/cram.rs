//! Pure-Rust reference-delta columnar `CRAM` container encoder and decoder for `PULSAR`.
//!
//! Implements PULSAR's columnar container framing with a `CRAM 3.0` header preamble and
//! `samtools`-compatible `@SQ` reference dictionary, organizing coordinate-sorted paired-end
//! alignments into 4 homogeneous columnar streams (`qname_stream`, `coord_flags_stream`,
//! `spans_cigar_stream`, `ref_diff_qual_stream`) per slice container before `Deflate` compression.

use std::fs::File;
use std::io::{self, BufReader, BufWriter, ErrorKind, Read, Write};
use std::path::Path;

use flate2::Compression;
use flate2::read::DeflateDecoder;
use flate2::write::DeflateEncoder;
use pulsar_core::aligner::MateAlignment;
use pulsar_core::index::rayon::prelude::*;
use pulsar_core::seq::PackedRead2Bit;
use pulsar_core::splicing::{
    AlignedSpan, CandidateJunction, FragmentObservation, HaplotypeTag, SpliceStrand,
};
use rustc_hash::FxHashMap;

use crate::bam_min::{BamFragmentSummary, record_mate_observation};
use crate::error::IoError;
use crate::fasta::FastaContig;
use crate::fastq::FastqPair;
use crate::ga4gh::format_sam_header;

/// 26-byte PULSAR columnar container header with `CRAM` v3.0 magic preamble and format ID.
pub const CRAM_FILE_DEF: [u8; 26] = *b"CRAM\x03\x00pulsar-cram-v3.0    ";

const SLICE_PAIRS_CHUNK: usize = 4_096;
const MAX_CRAM_STREAM_BYTES: usize = 256 * 1024 * 1024;
type ColumnarStreams = [Vec<u8>; 4];

/// Write paired-end alignments to a coordinate-sorted reference-delta columnar `.cram` v3.0 file.
///
/// # Errors
/// Returns [`IoError`] on file creation or compression failure.
pub fn write_paired_cram_file(
    path: &Path,
    contigs: &[FastaContig],
    pairs: &[FastqPair],
    mates: &[(Option<MateAlignment>, Option<MateAlignment>)],
) -> Result<(), IoError> {
    let io_err = |source| IoError::File {
        path: path.to_path_buf(),
        source,
    };
    let mut wtr = BufWriter::with_capacity(4 * 1024 * 1024, File::create(path).map_err(io_err)?);
    wtr.write_all(&CRAM_FILE_DEF).map_err(io_err)?;
    let hdr = format_sam_header(contigs, env!("CARGO_PKG_VERSION"))
        .replace("@HD\tVN:1.6\tSO:unsorted", "@HD\tVN:1.6\tSO:coordinate");
    write_deflate_stream(&mut wtr, hdr.as_bytes()).map_err(io_err)?;
    let mut indices: Vec<usize> = (0..pairs.len().min(mates.len())).collect();
    indices.sort_unstable_by_key(|&i| {
        let locus = mates[i]
            .0
            .or(mates[i].1)
            .map_or((u8::MAX, u32::MAX), |a| (a.chrom_id, a.start_pos()));
        (locus, i)
    });
    for sup in indices.chunks(SLICE_PAIRS_CHUNK * 32) {
        let slices: Vec<_> = sup
            .par_chunks(SLICE_PAIRS_CHUNK)
            .map(|c| encode_and_compress_slice(c, contigs, pairs, mates))
            .collect::<io::Result<_>>()
            .map_err(io_err)?;
        for b in slices {
            wtr.write_all(&b).map_err(io_err)?;
        }
    }
    wtr.write_all(&0u32.to_le_bytes()).map_err(io_err)?;
    wtr.flush().map_err(io_err)
}

/// Read all primary alignments from a `.cram` v3.0 file and group mates by `(qname, chrom_id)`.
///
/// # Errors
/// Returns [`IoError`] on file I/O failure or invalid `CRAM` v3.0 structure.
pub fn read_cram_fragments(
    path: &Path,
    contigs: &[FastaContig],
) -> Result<BamFragmentSummary, IoError> {
    let map_err = |source: io::Error| match source.kind() {
        ErrorKind::InvalidData => IoError::Parse {
            path: path.to_path_buf(),
            detail: source.to_string(),
        },
        _ => IoError::File {
            path: path.to_path_buf(),
            source,
        },
    };
    let mut rdr = BufReader::with_capacity(256 * 1024, File::open(path).map_err(map_err)?);
    let ref_names = read_cram_headers(&mut rdr, contigs).map_err(map_err)?;
    let (mut primary, mut grouped, mut loci) = (0usize, FxHashMap::default(), FxHashMap::default());
    while let Some(num_pairs) = read_slice_pair_count(&mut rdr).map_err(map_err)? {
        let streams = [
            read_deflate_stream(&mut rdr).map_err(map_err)?,
            read_deflate_stream(&mut rdr).map_err(map_err)?,
            read_deflate_stream(&mut rdr).map_err(map_err)?,
            read_deflate_stream(&mut rdr).map_err(map_err)?,
        ];
        let acc = (&mut primary, &mut grouped, &mut loci);
        decode_slice_into_summary(num_pairs, &streams, contigs, acc)
            .ok_or_else(|| map_err(io::Error::new(ErrorKind::InvalidData, "corrupt CRAM slice")))?;
    }
    Ok(BamFragmentSummary::from_maps(
        ref_names, primary, grouped, loci,
    ))
}

fn write_deflate_stream(wtr: &mut impl Write, raw: &[u8]) -> io::Result<()> {
    let cap = (raw.len() >> 2) + 32;
    let mut enc = DeflateEncoder::new(Vec::with_capacity(cap), Compression::best());
    enc.write_all(raw)?;
    let z = enc.finish()?;
    wtr.write_all(&u32::try_from(z.len()).unwrap_or(u32::MAX).to_le_bytes())?;
    wtr.write_all(&z)
}

fn read_deflate_stream(rdr: &mut impl Read) -> io::Result<Vec<u8>> {
    let mut sz = [0u8; 4];
    rdr.read_exact(&mut sz)?;
    let comp_len = u32::from_le_bytes(sz) as usize;
    if comp_len > MAX_CRAM_STREAM_BYTES {
        return Err(io::Error::new(ErrorKind::InvalidData, "CRAM stream > 256M"));
    }
    let mut compressed = vec![0u8; comp_len];
    rdr.read_exact(&mut compressed)?;
    let mut out = Vec::with_capacity(comp_len.saturating_mul(3).min(16 * 1024 * 1024));
    DeflateDecoder::new(&compressed[..])
        .take((MAX_CRAM_STREAM_BYTES as u64) + 1)
        .read_to_end(&mut out)?;
    if out.len() > MAX_CRAM_STREAM_BYTES {
        return Err(io::Error::new(ErrorKind::InvalidData, "CRAM raw > 256M"));
    }
    Ok(out)
}

fn read_cram_headers(rdr: &mut impl Read, contigs: &[FastaContig]) -> io::Result<Vec<String>> {
    let mut magic = [0u8; 26];
    rdr.read_exact(&mut magic)?;
    if magic != CRAM_FILE_DEF {
        return Err(io::Error::new(ErrorKind::InvalidData, "bad CRAM v3 header"));
    }
    let hdr_bytes = read_deflate_stream(rdr)?;
    let hdr_text = String::from_utf8_lossy(&hdr_bytes);
    let mut names: Vec<String> = hdr_text
        .lines()
        .filter_map(|l| l.strip_prefix("@SQ\tSN:")?.split('\t').next())
        .map(str::to_owned)
        .collect();
    if names.is_empty() {
        names = contigs.iter().map(|c| c.name.clone()).collect();
    }
    Ok(names)
}

fn read_slice_pair_count(rdr: &mut impl Read) -> io::Result<Option<usize>> {
    let mut b = [0u8; 4];
    match rdr.read_exact(&mut b) {
        Ok(()) => Ok((u32::from_le_bytes(b) > 0).then_some(u32::from_le_bytes(b) as usize)),
        Err(e) if e.kind() == ErrorKind::UnexpectedEof => Ok(None),
        Err(e) => Err(e),
    }
}

fn encode_and_compress_slice(
    idx_chunk: &[usize],
    contigs: &[FastaContig],
    pairs: &[FastqPair],
    mates: &[(Option<MateAlignment>, Option<MateAlignment>)],
) -> io::Result<Vec<u8>> {
    let mut st: ColumnarStreams = Default::default();
    let (mut prev_qname, mut prev_coord) = (&[][..], None);

    for &i in idx_chunk {
        let (p, (m1, m2)) = (&pairs[i], &mates[i]);
        encode_qname_delta(&mut st[0], &mut prev_qname, &p.id);
        for (read, qual, mate_opt) in [
            (&p.r1, p.q1.as_slice(), m1.as_ref()),
            (&p.r2, p.q2.as_slice(), m2.as_ref()),
        ] {
            encode_mate_coord_flag(&mut st[1], &mut prev_coord, mate_opt);
            if let Some(m) = mate_opt {
                encode_mate_spans_cigar(&mut st[2], m, read.len);
            }
            encode_read_diff(&mut st[3], contigs, (read, qual), mate_opt);
        }
    }

    let mut out = Vec::with_capacity(16 * 1024);
    out.extend_from_slice(&u32::try_from(idx_chunk.len()).unwrap_or(0).to_le_bytes());
    for raw in &st {
        write_deflate_stream(&mut out, raw)?;
    }
    Ok(out)
}

#[inline]
fn write_uleb128(buf: &mut Vec<u8>, mut val: u32) {
    loop {
        let mut byte = (val & 0x7F) as u8;
        val >>= 7;
        if val != 0 {
            byte |= 0x80;
        }
        buf.push(byte);
        if val == 0 {
            break;
        }
    }
}

#[inline]
fn read_uleb128(slice: &[u8], cur: &mut usize) -> Option<u32> {
    let (mut val, mut shift) = (0u32, 0u32);
    loop {
        let byte = read_u8(slice, cur)?;
        val |= u32::from(byte & 0x7F).checked_shl(shift)?;
        if (byte & 0x80) == 0 {
            return Some(val);
        }
        shift += 7;
    }
}

#[inline]
fn read_u8(slice: &[u8], cur: &mut usize) -> Option<u8> {
    let b = *slice.get(*cur)?;
    *cur += 1;
    Some(b)
}

fn encode_qname_delta<'a>(buf: &mut Vec<u8>, prev: &mut &'a [u8], qname: &'a str) {
    let q_bytes = &qname.as_bytes()[..qname.len().min(255)];
    let common = prev.iter().zip(q_bytes).take_while(|(a, b)| a == b).count();
    let suffix = &q_bytes[common..];
    #[expect(clippy::cast_possible_truncation, reason = "q_bytes.len() <= 255")]
    buf.extend_from_slice(&[common as u8, suffix.len() as u8]);
    buf.extend_from_slice(suffix);
    *prev = q_bytes;
}

fn decode_qname_delta(slice: &[u8], cur: &mut usize, prev: &mut Vec<u8>) -> Option<String> {
    let common = usize::from(read_u8(slice, cur)?);
    let suf_len = usize::from(read_u8(slice, cur)?);
    if common > prev.len() || *cur + suf_len > slice.len() {
        return None;
    }
    prev.truncate(common);
    prev.extend_from_slice(&slice[*cur..*cur + suf_len]);
    *cur += suf_len;
    Some(String::from_utf8_lossy(prev).into_owned())
}

fn encode_mate_coord_flag(
    buf: &mut Vec<u8>,
    prev: &mut Option<(u8, u32)>,
    mate: Option<&MateAlignment>,
) {
    let Some(m) = mate else {
        buf.push(0);
        return;
    };
    let same_chrom = prev.is_some_and(|(pc, _)| pc == m.chrom_id);
    let flags = 0x01
        | (u8::from(m.is_rc) << 1)
        | (u8::from((m.alt_matches & 0x7F) > 0) << 2)
        | (u8::from(same_chrom) << 3)
        | (u8::from(m.alt_matches == 0x80) << 5);
    buf.push(flags);
    if same_chrom && let Some((_, pp)) = *prev {
        let diff = i64::from(m.start_pos()) - i64::from(pp);
        #[expect(clippy::cast_sign_loss, reason = "zigzag maps signed i64 to u64")]
        let zz = ((diff << 1) ^ (diff >> 63)) as u64;
        write_uleb128(buf, u32::try_from(zz).unwrap_or(u32::MAX));
    } else {
        buf.push(m.chrom_id);
        write_uleb128(buf, m.start_pos());
    }
    *prev = Some((m.chrom_id, m.start_pos()));
}

fn decode_mate_coord_flag(
    slice: &[u8],
    cur: &mut usize,
    prev: &mut Option<(u8, u32)>,
) -> Option<(bool, (u8, u32), HaplotypeTag)> {
    let flags = read_u8(slice, cur)?;
    if (flags & 0x01) == 0 {
        return Some((false, (0, 0), HaplotypeTag::Unknown));
    }
    let coord = if (flags & 0x08) != 0 {
        let (pc, pp) = (*prev)?;
        let zz = i64::from(read_uleb128(slice, cur)?);
        (
            pc,
            u32::try_from(i64::from(pp) + ((zz >> 1) ^ -(zz & 1))).ok()?,
        )
    } else {
        (read_u8(slice, cur)?, read_uleb128(slice, cur)?)
    };
    *prev = Some(coord);
    let hap = match (flags & 0x04 != 0, flags & 0x20 != 0) {
        (true, _) => HaplotypeTag::AltH1,
        (false, true) => HaplotypeTag::RefH2,
        (false, false) => HaplotypeTag::Unknown,
    };
    Some((true, coord, hap))
}

fn encode_mate_spans_cigar(buf: &mut Vec<u8>, m: &MateAlignment, read_len: u8) {
    let (spans, juncs) = (m.spans_slice(), m.junctions_slice());
    let has_clip_indel = m.r_start != 0 || m.r_end != read_len || m.indel_delta != 0;
    let has_custom_mb = spans
        .iter()
        .any(|s| u32::from(s.matched_bases) != s.end.saturating_sub(s.start));
    let has_juncs = !juncs.is_empty();
    let hdr = (m.span_cnt & 0x07)
        | (u8::from(has_clip_indel) << 3)
        | (u8::from(has_custom_mb) << 4)
        | (u8::from(has_juncs) << 5);
    buf.push(hdr);
    if let Some(first) = spans.first() {
        write_uleb128(buf, first.end.saturating_sub(first.start));
        for idx in 1..spans.len() {
            write_uleb128(buf, spans[idx].start.saturating_sub(spans[idx - 1].end));
            write_uleb128(buf, spans[idx].end.saturating_sub(spans[idx].start));
        }
    }
    if has_clip_indel {
        let ind = m.indel_delta.to_le_bytes()[0];
        buf.extend_from_slice(&[m.r_start, m.r_end, ind, m.indel_r_pos]);
    }
    if has_custom_mb {
        for sp in spans {
            write_uleb128(buf, u32::from(sp.matched_bases));
        }
    }
    if has_juncs {
        buf.push(m.junc_cnt);
        for jn in juncs {
            write_uleb128(buf, jn.donor_pos.saturating_sub(m.start_pos()));
            write_uleb128(buf, jn.acceptor_pos.saturating_sub(jn.donor_pos));
            write_uleb128(buf, u32::from(jn.left_anchor));
            write_uleb128(buf, u32::from(jn.right_anchor));
            buf.push(jn.strand as u8);
        }
    }
}

fn decode_mate_spans_cigar(
    slice: &[u8],
    cur: &mut usize,
    coord: (u8, u32),
    haplotype: HaplotypeTag,
) -> Option<(FragmentObservation, u8)> {
    let hdr = read_u8(slice, cur)?;
    let span_cnt = usize::from(hdr & 0x07);
    let (mut spans, mut prev_end) = (Vec::with_capacity(span_cnt), coord.1);
    for i in 0..span_cnt {
        let gap = if i == 0 { 0 } else { read_uleb128(slice, cur)? };
        let st = prev_end.checked_add(gap)?;
        let slen = read_uleb128(slice, cur)?;
        let en = st.checked_add(slen)?;
        let mb = u16::try_from(slen).unwrap_or(u16::MAX);
        spans.push(AlignedSpan::new(st, en, mb));
        prev_end = en;
    }
    let r_start = if (hdr & 0x08) != 0 {
        let rs = read_u8(slice, cur)?;
        slice.get(*cur..*cur + 3)?;
        *cur += 3;
        rs
    } else {
        0
    };
    if (hdr & 0x10) != 0 {
        for sp in &mut spans {
            sp.matched_bases = u16::try_from(read_uleb128(slice, cur)?).ok()?;
        }
    }
    let junctions = if (hdr & 0x20) != 0 {
        decode_mate_junctions(slice, cur, coord.1)?
    } else {
        Vec::new()
    };
    let obs = FragmentObservation {
        chrom_id: coord.0,
        haplotype,
        spans,
        junctions,
    };
    Some((obs, r_start))
}

fn decode_mate_junctions(
    slice: &[u8],
    cur: &mut usize,
    start_pos: u32,
) -> Option<Vec<CandidateJunction>> {
    let junc_cnt = usize::from(read_u8(slice, cur)?);
    let mut junctions = Vec::with_capacity(junc_cnt);
    for _ in 0..junc_cnt {
        let donor = start_pos.checked_add(read_uleb128(slice, cur)?)?;
        let acceptor = donor.checked_add(read_uleb128(slice, cur)?)?;
        let la = u16::try_from(read_uleb128(slice, cur)?).ok()?;
        let ra = u16::try_from(read_uleb128(slice, cur)?).ok()?;
        let strand = SpliceStrand::from_bits(u64::from(read_u8(slice, cur)?));
        junctions.push(CandidateJunction::new(donor, acceptor, la, ra, strand));
    }
    Some(junctions)
}

#[inline]
const fn read_base_code(read: &PackedRead2Bit, pos: usize) -> u8 {
    let (w, b) = (pos >> 6, pos & 63);
    if ((read.n_mask[w] >> b) & 1) != 0 {
        return 4;
    }
    let lo = ((read.seq_lo[w] >> b) & 1) as u8;
    let hi = ((read.seq_hi[w] >> b) & 1) as u8;
    (hi << 1) | lo
}

fn expected_ref_base_at_read_pos(
    spans: &[AlignedSpan],
    r_start: u8,
    ref_seq: &[u8],
    r_pos: usize,
) -> Option<u8> {
    let mut cur = usize::from(r_start);
    if r_pos < cur {
        return None;
    }
    for sp in spans {
        let slen = (sp.end.saturating_sub(sp.start)) as usize;
        if r_pos < cur + slen {
            return match *ref_seq.get((sp.start as usize) + (r_pos - cur))? | 0x20 {
                b'a' => Some(0),
                b'c' => Some(1),
                b'g' => Some(2),
                b't' => Some(3),
                _ => None,
            };
        }
        cur += slen;
    }
    None
}

fn inferred_aligned_len(r_start: u8, spans: &[AlignedSpan]) -> usize {
    let sp_sum: usize = spans
        .iter()
        .map(|s| s.end.saturating_sub(s.start) as usize)
        .sum();
    usize::from(r_start) + sp_sum
}

fn append_oriented_qual(buf: &mut Vec<u8>, qual: &[u8], r_len: usize, is_rc: bool) {
    if qual.len() != r_len {
        buf.resize(buf.len() + r_len, b'I');
    } else if is_rc {
        buf.extend(qual.iter().rev().copied());
    } else {
        buf.extend_from_slice(qual);
    }
}

#[expect(
    clippy::cast_possible_truncation,
    reason = "read length and mismatch counts <= 192"
)]
fn encode_read_diff(
    buf: &mut Vec<u8>,
    contigs: &[FastaContig],
    rq: (&PackedRead2Bit, &[u8]),
    mate: Option<&MateAlignment>,
) {
    let (read, qual) = rq;
    let r_len = usize::from(read.len);
    let all_q40 = qual.len() == r_len && qual.iter().all(|&q| q == b'I');
    let Some(m) = mate else {
        buf.push(read.len);
        let mut n_pos = Vec::new();
        for chunk_start in (0..r_len).step_by(4) {
            let mut b = 0u8;
            for k in 0..4.min(r_len - chunk_start) {
                let code = read_base_code(read, chunk_start + k);
                if code == 4 {
                    n_pos.push((chunk_start + k) as u8);
                } else {
                    b |= code << (k << 1);
                }
            }
            buf.push(b);
        }
        buf.push(n_pos.len() as u8);
        buf.extend_from_slice(&n_pos);
        buf.push(u8::from(!all_q40));
        if !all_q40 {
            append_oriented_qual(buf, qual, r_len, false);
        }
        return;
    };
    let oriented = if m.is_rc { read.revcomp() } else { *read };
    let ref_seq = contigs
        .get(usize::from(m.chrom_id))
        .map_or(&[][..], |c| c.seq.as_slice());
    let spans = m.spans_slice();
    let mut mm_bytes = Vec::new();
    for pos in 0..r_len {
        let code = read_base_code(&oriented, pos);
        if expected_ref_base_at_read_pos(spans, m.r_start, ref_seq, pos) != Some(code) {
            mm_bytes.extend_from_slice(&[pos as u8, code]);
        }
    }
    let mm_cnt = mm_bytes.len() >> 1;
    let simple = all_q40 && r_len == inferred_aligned_len(m.r_start, spans) && m.indel_delta == 0;
    if simple && mm_cnt == 0 {
        buf.push(0);
    } else if simple && mm_cnt <= 14 {
        buf.push((mm_cnt as u8) << 1);
        buf.extend_from_slice(&mm_bytes);
    } else {
        let hdr = if all_q40 { 1u8 } else { 3u8 };
        buf.extend_from_slice(&[hdr, oriented.len, mm_cnt as u8]);
        buf.extend_from_slice(&mm_bytes);
        if !all_q40 {
            append_oriented_qual(buf, qual, r_len, m.is_rc);
        }
    }
}

fn decode_qual_slice(slice: &[u8], cur: &mut usize, r_len: usize, has_q: bool) -> Option<Vec<u8>> {
    if !has_q {
        return Some(vec![b'I'; r_len]);
    }
    let end = cur.checked_add(r_len)?;
    let q = slice.get(*cur..end)?.to_vec();
    *cur = end;
    Some(q)
}

/// Reconstruct `(seq, qual)` in SAM/BAM orientation from a `CRAM` v3.0 `ref_diff_qual_stream` record.
pub(crate) fn decode_read_diff(
    slice: &[u8],
    cur: &mut usize,
    contigs: &[FastaContig],
    mate: Option<&(FragmentObservation, u8)>,
) -> Option<(Vec<u8>, Vec<u8>)> {
    let Some((frag, r_start)) = mate else {
        let r_len = usize::from(read_u8(slice, cur)?);
        let packed_end = cur.checked_add((r_len + 3) >> 2)?;
        let packed = slice.get(*cur..packed_end)?;
        *cur = packed_end;
        let mut seq: Vec<u8> = (0..r_len)
            .map(|p| b"ACGT"[usize::from((packed[p >> 2] >> ((p & 3) << 1)) & 3)])
            .collect();
        for _ in 0..usize::from(read_u8(slice, cur)?) {
            *seq.get_mut(usize::from(read_u8(slice, cur)?))? = b'N';
        }
        let has_q = read_u8(slice, cur)? != 0;
        return Some((seq, decode_qual_slice(slice, cur, r_len, has_q)?));
    };
    let hdr = read_u8(slice, cur)?;
    let (r_len, mm_cnt, has_q) = if (hdr & 1) == 0 {
        let len = inferred_aligned_len(*r_start, &frag.spans);
        (len, usize::from(hdr >> 1), false)
    } else {
        let len = usize::from(read_u8(slice, cur)?);
        let cnt = usize::from(read_u8(slice, cur)?);
        (len, cnt, (hdr & 2) != 0)
    };
    let ref_seq = contigs
        .get(usize::from(frag.chrom_id))
        .map_or(&[][..], |c| c.seq.as_slice());
    let mut seq: Vec<u8> = (0..r_len)
        .map(|p| {
            expected_ref_base_at_read_pos(&frag.spans, *r_start, ref_seq, p)
                .map_or(b'N', |c| b"ACGT"[usize::from(c)])
        })
        .collect();
    for _ in 0..mm_cnt {
        let pos = usize::from(read_u8(slice, cur)?);
        let code = usize::from(read_u8(slice, cur)?);
        *seq.get_mut(pos)? = *b"ACGTN".get(code)?;
    }
    Some((seq, decode_qual_slice(slice, cur, r_len, has_q)?))
}

type SummaryAcc<'a> = (
    &'a mut usize,
    &'a mut FxHashMap<(String, u8), FragmentObservation>,
    &'a mut FxHashMap<String, (u8, u32, u32)>,
);

fn decode_slice_into_summary(
    num_pairs: usize,
    st: &ColumnarStreams,
    contigs: &[FastaContig],
    acc: SummaryAcc<'_>,
) -> Option<()> {
    let (primary_records, grouped, loci) = acc;
    let (mut q_cur, mut c_cur, mut s_cur, mut d_cur) = (0usize, 0usize, 0usize, 0usize);
    let mut prev_qname = Vec::with_capacity(64);
    let mut prev_coord = None;

    for _ in 0..num_pairs {
        let qname = decode_qname_delta(&st[0], &mut q_cur, &mut prev_qname)?;
        for _ in 0..2 {
            let (mapped, coord, hap) = decode_mate_coord_flag(&st[1], &mut c_cur, &mut prev_coord)?;
            let m = if mapped {
                Some(decode_mate_spans_cigar(&st[2], &mut s_cur, coord, hap)?)
            } else {
                None
            };
            // shortcut: decodes stream 3 to validate integrity; skip when CRAM is a production input
            decode_read_diff(&st[3], &mut d_cur, contigs, m.as_ref())?;
            if let Some((frag, _)) = m {
                *primary_records += 1;
                record_mate_observation(&qname, frag, grouped, loci);
            }
        }
    }
    Some(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bam_min::write_paired_bam_file;
    use pulsar_core::realign::RealignTier::Tier0HammingVcf;

    #[test]
    fn cram_v3_roundtrip_preserves_fragments_n_bases_qualities_and_beats_bam_size() {
        let (dir, pid) = (std::env::temp_dir(), std::process::id());
        let (cram_p, bam_p) = (
            dir.join(format!("t{pid}.cram")),
            dir.join(format!("t{pid}.bam")),
        );
        let seq = b"ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT".repeat(50);
        let contigs = vec![FastaContig {
            name: "chr1".into(),
            seq: seq.clone(),
        }];
        let mut raw_seq = seq[100..140].to_vec();
        (raw_seq[5], raw_seq[19], raw_seq[33]) = (b'N', b'N', b'T');
        let raw_qual: Vec<u8> = (0..40u8).map(|i| b'!' + (i % 40)).collect();
        let r1 = PackedRead2Bit::from_ascii(&raw_seq, &raw_qual);
        let r2 = PackedRead2Bit::from_ascii(&seq[300..340], &[37; 40]).revcomp();
        let (meta, sp) = ((0, false, Tier0HammingVcf), AlignedSpan::new);
        let mut m1 = MateAlignment::single_span(meta, (0, 0, 1, 0), (0, 40), sp(100, 120, 20));
        (m1.span_cnt, m1.spans[1], m1.junc_cnt) = (2, sp(200, 220, 20), 1);
        m1.junctions[0] = CandidateJunction::new(120, 200, 20, 20, SpliceStrand::Forward);
        let m2 =
            MateAlignment::single_span((0, true, meta.2), (0, 0, 0, 0), (0, 40), sp(300, 340, 40));
        let pairs: Vec<_> = (0..64)
            .map(|i| FastqPair {
                id: format!("ERR188383.{}", 10_000 + i),
                r1,
                r2,
                q1: raw_qual.clone(),
                q2: vec![b'I'; 40],
            })
            .collect();
        let mates = vec![(Some(m1), Some(m2)); 64];
        assert!(write_paired_cram_file(&cram_p, &contigs, &pairs, &mates).is_ok());
        assert!(write_paired_bam_file(&bam_p, &contigs, &pairs, &mates).is_ok());
        let cram_sz = std::fs::metadata(&cram_p).map_or(0, |m| m.len());
        let bam_sz = std::fs::metadata(&bam_p).map_or(0, |m| m.len());
        let s = read_cram_fragments(&cram_p, &contigs).unwrap_or_default();
        let _ = (std::fs::remove_file(&cram_p), std::fs::remove_file(&bam_p));
        assert!(cram_sz > 26 && cram_sz < bam_sz && s.primary_records == 128);
        assert_eq!(
            (s.fragments.len(), s.frag_loci_by_qname["ERR188383.10000"]),
            (64, (0, 100, 340))
        );
        let m_s = MateAlignment::single_span(meta, (0, 3, 0, 0), (0, 40), sp(100, 140, 40));
        let obs = FragmentObservation {
            chrom_id: 0,
            haplotype: HaplotypeTag::Unknown,
            spans: vec![m_s.spans[0]],
            junctions: Vec::new(),
        };
        let (mut buf, mut cur) = (Vec::new(), 0usize);
        encode_read_diff(&mut buf, &contigs, (&r1, &raw_qual), Some(&m_s));
        encode_read_diff(&mut buf, &contigs, (&r1, &raw_qual), None);
        let dec1 = decode_read_diff(&buf, &mut cur, &contigs, Some(&(obs, 0)));
        let dec2 = decode_read_diff(&buf, &mut cur, &contigs, None);
        assert_eq!(dec1, Some((raw_seq.clone(), raw_qual.clone())));
        assert_eq!(dec2, Some((raw_seq, raw_qual)));
        assert!(
            decode_mate_spans_cigar(&[9, 20, 0, 40], &mut 0, (0, 9), HaplotypeTag::AltH1).is_none()
        );
    }
}

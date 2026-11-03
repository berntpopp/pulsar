//! Pure-Rust reference-delta columnar `CRAM` v3.0 encoder and decoder for `PULSAR`.
//!
//! Organizes coordinate-sorted paired-end alignments into 4 homogeneous columnar streams
//! (`qname_stream`, `coord_flags_stream`, `spans_cigar_stream`, `ref_diff_qual_stream`)
//! per slice container before `Deflate` (`Compression::best()`) compression.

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

use crate::bam_min::BamFragmentSummary;
use crate::error::IoError;
use crate::fasta::FastaContig;
use crate::fastq::FastqPair;
use crate::ga4gh::format_sam_header;

/// 26-byte `CRAM` v3.0 file definition header (`CRAM` magic + `3.0` version + 20-byte format ID).
pub const CRAM_FILE_DEF: [u8; 26] = *b"CRAM\x03\x00pulsar-cram-v3.0    ";

const SLICE_PAIRS_CHUNK: usize = 4_096;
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
    write_cram_inner(path, contigs, pairs, mates).map_err(|source| IoError::File {
        path: path.to_path_buf(),
        source,
    })
}

fn write_cram_inner(
    path: &Path,
    contigs: &[FastaContig],
    pairs: &[FastqPair],
    mates: &[(Option<MateAlignment>, Option<MateAlignment>)],
) -> io::Result<()> {
    let mut wtr = BufWriter::with_capacity(4 * 1024 * 1024, File::create(path)?);
    wtr.write_all(&CRAM_FILE_DEF)?;
    let hdr = format_sam_header(contigs, env!("CARGO_PKG_VERSION"));
    write_deflate_stream(&mut wtr, hdr.as_bytes())?;
    let mut indices: Vec<usize> = (0..pairs.len().min(mates.len())).collect();
    indices.sort_unstable_by_key(|&i| {
        let m = mates[i].0.or(mates[i].1);
        (
            m.map_or((u8::MAX, u32::MAX), |a| (a.chrom_id, a.start_pos())),
            i,
        )
    });
    let slices: io::Result<Vec<Vec<u8>>> = indices
        .par_chunks(SLICE_PAIRS_CHUNK)
        .map(|chunk| encode_and_compress_slice(chunk, contigs, pairs, mates))
        .collect();
    for slice_bytes in slices? {
        wtr.write_all(&slice_bytes)?;
    }
    wtr.write_all(&0u32.to_le_bytes())?;
    wtr.flush()
}

/// Read all primary alignments from a `.cram` v3.0 file and group mates by `(qname, chrom_id)`.
///
/// # Errors
/// Returns [`IoError`] on file I/O failure or invalid `CRAM` v3.0 structure.
pub fn read_cram_fragments(
    path: &Path,
    contigs: &[FastaContig],
) -> Result<BamFragmentSummary, IoError> {
    read_cram_inner(path, contigs).map_err(|e| match e.kind() {
        ErrorKind::InvalidData => IoError::Parse {
            path: path.to_path_buf(),
            detail: e.to_string(),
        },
        _ => IoError::File {
            path: path.to_path_buf(),
            source: e,
        },
    })
}

fn read_cram_inner(path: &Path, contigs: &[FastaContig]) -> io::Result<BamFragmentSummary> {
    let mut rdr = BufReader::with_capacity(256 * 1024, File::open(path)?);
    let ref_names = read_cram_headers(&mut rdr, contigs)?;
    let mut primary_records = 0usize;
    let mut grouped: FxHashMap<(String, u8), FragmentObservation> = FxHashMap::default();
    let mut loci: FxHashMap<String, (u8, u32, u32)> = FxHashMap::default();

    while let Some(num_pairs) = read_slice_pair_count(&mut rdr)? {
        let streams = [
            read_deflate_stream(&mut rdr)?,
            read_deflate_stream(&mut rdr)?,
            read_deflate_stream(&mut rdr)?,
            read_deflate_stream(&mut rdr)?,
        ];
        decode_slice_into_summary(
            num_pairs,
            &streams,
            (&mut primary_records, &mut grouped, &mut loci),
        )
        .ok_or_else(|| io::Error::new(ErrorKind::InvalidData, "corrupt CRAM v3.0 slice"))?;
    }

    let mut keys: Vec<(String, u8)> = grouped.keys().cloned().collect();
    keys.sort_unstable();
    let fragments = keys
        .into_iter()
        .filter_map(|k| grouped.remove(&k))
        .collect();
    Ok(BamFragmentSummary {
        ref_names,
        primary_records,
        fragments,
        frag_loci_by_qname: loci,
    })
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
    let mut compressed = vec![0u8; u32::from_le_bytes(sz) as usize];
    rdr.read_exact(&mut compressed)?;
    let mut out = Vec::with_capacity(compressed.len() * 3);
    DeflateDecoder::new(&compressed[..]).read_to_end(&mut out)?;
    Ok(out)
}

fn read_cram_headers(rdr: &mut impl Read, contigs: &[FastaContig]) -> io::Result<Vec<String>> {
    let mut magic = [0u8; 26];
    rdr.read_exact(&mut magic)?;
    if magic != CRAM_FILE_DEF {
        return Err(io::Error::new(
            ErrorKind::InvalidData,
            "invalid CRAM v3.0 header",
        ));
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
        for (read, mate_opt) in [(&p.r1, m1.as_ref()), (&p.r2, m2.as_ref())] {
            encode_mate_coord_flag(&mut st[1], &mut prev_coord, mate_opt);
            if let Some(m) = mate_opt {
                encode_mate_spans_cigar(&mut st[2], m, read.len);
            }
            encode_read_diff(&mut st[3], contigs, read, mate_opt);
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
        | (u8::from(m.alt_matches > 0) << 2)
        | (u8::from(same_chrom) << 3);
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
    let hap = if (flags & 0x04) != 0 {
        HaplotypeTag::AltH1
    } else {
        HaplotypeTag::Unknown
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
    buf.push(
        (m.span_cnt & 0x07)
            | (u8::from(has_clip_indel) << 3)
            | (u8::from(has_custom_mb) << 4)
            | (u8::from(has_juncs) << 5),
    );
    if let Some(first) = spans.first() {
        write_uleb128(buf, first.end.saturating_sub(first.start));
        for idx in 1..spans.len() {
            write_uleb128(buf, spans[idx].start.saturating_sub(spans[idx - 1].end));
            write_uleb128(buf, spans[idx].end.saturating_sub(spans[idx].start));
        }
    }
    if has_clip_indel {
        buf.extend_from_slice(&[
            m.r_start,
            m.r_end,
            m.indel_delta.to_le_bytes()[0],
            m.indel_r_pos,
        ]);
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
    let mut spans = Vec::with_capacity(span_cnt);
    let mut prev_end = coord.1;
    for i in 0..span_cnt {
        let gap = if i == 0 { 0 } else { read_uleb128(slice, cur)? };
        let st = prev_end.checked_add(gap)?;
        let slen = read_uleb128(slice, cur)?;
        let en = st.checked_add(slen)?;
        spans.push(AlignedSpan::new(
            st,
            en,
            u16::try_from(slen).unwrap_or(u16::MAX),
        ));
        prev_end = en;
    }
    let r_start = if (hdr & 0x08) != 0 {
        let rs = read_u8(slice, cur)?;
        *cur = cur.checked_add(3)?;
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
const fn read_base_2bit(read: &PackedRead2Bit, pos: usize) -> (u8, bool) {
    let (w, b) = (pos >> 6, pos & 63);
    let lo = ((read.seq_lo[w] >> b) & 1) as u8;
    let hi = ((read.seq_hi[w] >> b) & 1) as u8;
    ((hi << 1) | lo, ((read.hq_mask[w] >> b) & 1) != 0)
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
    usize::from(r_start)
        + spans
            .iter()
            .map(|s| (s.end - s.start) as usize)
            .sum::<usize>()
}

#[expect(
    clippy::cast_possible_truncation,
    reason = "read length and mismatch counts <= 192"
)]
fn encode_read_diff(
    buf: &mut Vec<u8>,
    contigs: &[FastaContig],
    read: &PackedRead2Bit,
    mate: Option<&MateAlignment>,
) {
    let Some(m) = mate else {
        let n = usize::from(read.len);
        buf.push(read.len);
        for chunk_start in (0..n).step_by(4) {
            let mut b = 0u8;
            for k in 0..4.min(n - chunk_start) {
                b |= read_base_2bit(read, chunk_start + k).0 << (k << 1);
            }
            buf.push(b);
        }
        return;
    };
    let oriented = if m.is_rc { read.revcomp() } else { *read };
    let r_len = usize::from(oriented.len);
    let ref_seq = contigs
        .get(usize::from(m.chrom_id))
        .map_or(&[][..], |c| c.seq.as_slice());
    let spans = m.spans_slice();
    let (mut mm_bytes, mut low_qual) = (Vec::new(), Vec::new());
    for pos in 0..r_len {
        let (b2, hq) = read_base_2bit(&oriented, pos);
        if expected_ref_base_at_read_pos(spans, m.r_start, ref_seq, pos) != Some(b2) {
            mm_bytes.extend_from_slice(&[pos as u8, b2]);
        }
        if !hq {
            low_qual.push(pos as u8);
        }
    }
    let mm_cnt = mm_bytes.len() >> 1;
    let simple = low_qual.is_empty()
        && r_len == inferred_aligned_len(m.r_start, spans)
        && m.indel_delta == 0;
    if simple && mm_cnt == 0 {
        buf.push(0);
    } else if simple && mm_cnt <= 14 {
        buf.push((mm_cnt as u8) << 1);
        buf.extend_from_slice(&mm_bytes);
    } else {
        buf.extend_from_slice(&[1, oriented.len, mm_cnt as u8]);
        buf.extend_from_slice(&mm_bytes);
        buf.push(low_qual.len() as u8);
        buf.extend_from_slice(&low_qual);
    }
}

fn consume_read_diff(
    slice: &[u8],
    cur: &mut usize,
    mate: Option<&(FragmentObservation, u8)>,
) -> Option<usize> {
    let Some((frag, r_start)) = mate else {
        let r_len = usize::from(read_u8(slice, cur)?);
        *cur = cur.checked_add((r_len + 3) >> 2)?;
        return (*cur <= slice.len()).then_some(r_len);
    };
    let hdr = read_u8(slice, cur)?;
    if hdr == 0 {
        return Some(inferred_aligned_len(*r_start, &frag.spans));
    }
    if (hdr & 1) == 0 {
        *cur = cur.checked_add(usize::from(hdr >> 1) * 2)?;
        return (*cur <= slice.len()).then_some(inferred_aligned_len(*r_start, &frag.spans));
    }
    let r_len = usize::from(read_u8(slice, cur)?);
    let mm_cnt = usize::from(read_u8(slice, cur)?);
    *cur = cur.checked_add(mm_cnt * 2)?;
    let lq_cnt = usize::from(read_u8(slice, cur)?);
    *cur = cur.checked_add(lq_cnt)?;
    (*cur <= slice.len()).then_some(r_len)
}

type SummaryAcc<'a> = (
    &'a mut usize,
    &'a mut FxHashMap<(String, u8), FragmentObservation>,
    &'a mut FxHashMap<String, (u8, u32, u32)>,
);

fn decode_slice_into_summary(
    num_pairs: usize,
    st: &ColumnarStreams,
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
            consume_read_diff(&st[3], &mut d_cur, m.as_ref())?;
            if let Some((frag, _)) = m {
                *primary_records += 1;
                record_decoded_mate(&qname, frag, grouped, loci);
            }
        }
    }
    Some(())
}

fn record_decoded_mate(
    qname: &str,
    m: FragmentObservation,
    grouped: &mut FxHashMap<(String, u8), FragmentObservation>,
    loci: &mut FxHashMap<String, (u8, u32, u32)>,
) {
    if let Some(first) = m.spans.first() {
        let last_end = m.spans.last().map_or(first.end, |s| s.end);
        let loc = loci
            .entry(qname.to_owned())
            .or_insert((m.chrom_id, first.start, last_end));
        if loc.0 == m.chrom_id {
            loc.1 = loc.1.min(first.start);
            loc.2 = loc.2.max(last_end);
        }
    }
    let entry = grouped
        .entry((qname.to_owned(), m.chrom_id))
        .or_insert_with(|| FragmentObservation {
            chrom_id: m.chrom_id,
            haplotype: HaplotypeTag::Unknown,
            spans: Vec::new(),
            junctions: Vec::new(),
        });
    if m.haplotype == HaplotypeTag::AltH1 {
        entry.haplotype = HaplotypeTag::AltH1;
    }
    entry.spans.extend(m.spans);
    entry.junctions.extend(m.junctions);
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bam_min::write_paired_bam_file;
    use pulsar_core::realign::RealignTier::Tier0HammingVcf;

    fn sample_cram_mates() -> (MateAlignment, MateAlignment) {
        let sp0 = AlignedSpan::new(100, 120, 20);
        let mut m1 =
            MateAlignment::single_span((0, false, Tier0HammingVcf), (0, 0, 1, 0), (0, 40), sp0);
        m1.span_cnt = 2;
        m1.spans[1] = AlignedSpan::new(200, 220, 20);
        m1.junc_cnt = 1;
        m1.junctions[0] = CandidateJunction::new(120, 200, 20, 20, SpliceStrand::Forward);
        let sp2 = AlignedSpan::new(300, 340, 40);
        let m2 = MateAlignment::single_span((0, true, Tier0HammingVcf), (0, 0, 0, 0), (0, 40), sp2);
        (m1, m2)
    }

    #[test]
    fn cram_v3_roundtrip_preserves_fragments_and_beats_bam_size() {
        let (dir, pid) = (std::env::temp_dir(), std::process::id());
        let cram_p = dir.join(format!("t_{pid}.cram"));
        let bam_p = dir.join(format!("t_{pid}.bam"));
        let seq = b"ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT".repeat(50);
        let contigs = vec![FastaContig {
            name: "chr1".to_owned(),
            seq: seq.clone(),
        }];
        let r1 = PackedRead2Bit::from_ascii(&seq[100..140], &[37; 40]);
        let r2 = PackedRead2Bit::from_ascii(&seq[300..340], &[37; 40]).revcomp();
        let (m1, m2) = sample_cram_mates();
        let pairs: Vec<_> = (0..64)
            .map(|i| FastqPair {
                id: format!("ERR188383.{}", 10_000 + i),
                r1,
                r2,
                q1: vec![b'I'; 40],
                q2: vec![b'I'; 40],
            })
            .collect();
        let mates = vec![(Some(m1), Some(m2)); 64];

        assert!(write_paired_cram_file(&cram_p, &contigs, &pairs, &mates).is_ok());
        assert!(write_paired_bam_file(&bam_p, &contigs, &pairs, &mates).is_ok());
        let (cram_sz, bam_sz) = (
            std::fs::metadata(&cram_p).map_or(0, |m| m.len()),
            std::fs::metadata(&bam_p).map_or(0, |m| m.len()),
        );
        let s = read_cram_fragments(&cram_p, &contigs).unwrap_or_default();
        let _ = (std::fs::remove_file(&cram_p), std::fs::remove_file(&bam_p));

        assert!(cram_sz > 26 && cram_sz < bam_sz);
        assert_eq!((s.primary_records, s.fragments.len()), (128, 64));
        assert_eq!(s.ref_names, vec!["chr1".to_owned()]);
        assert_eq!(
            s.frag_loci_by_qname.get("ERR188383.10000"),
            Some(&(0, 100, 340))
        );
        assert_eq!(
            s.fragments[0].spans,
            vec![m1.spans[0], m1.spans[1], m2.spans[0]]
        );
        assert_eq!(
            (&s.fragments[0].junctions[..], s.fragments[0].haplotype),
            (&[m1.junctions[0]][..], HaplotypeTag::AltH1)
        );
    }
}

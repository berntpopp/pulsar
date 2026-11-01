//! Minimal pure-Rust binary BAM v1 reader for `STAR` and `FRASER 2.0` golden validation.
//!
//! Decompresses BGZF streams directly via `flate2::read::MultiGzDecoder` and parses
//! binary BAM v1 alignment blocks without invoking external `samtools`, grouping primary
//! paired-end mates by `(qname, chrom_id)` into [`FragmentObservation`]s.

use std::fs::File;
use std::io::{BufReader, ErrorKind, Read};
use std::path::Path;

use flate2::read::MultiGzDecoder;
use pulsar_core::splicing::{
    AlignedSpan, CandidateJunction, FragmentObservation, HaplotypeTag, SpliceStrand,
};
use rustc_hash::FxHashMap;

use crate::error::IoError;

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

//! `GA4GH` `refget` v2.0 (`sha512t24u`), `SAM` v1.6, and `VRS` v1.3 / `VCF` v4.3 standards module.

use std::fmt::Write;

use pulsar_core::aligner::{IndexSnp, MateAlignment};
use pulsar_core::seq::PackedRead2Bit;
use pulsar_core::splicing::{AlignedSpan, Fraser2CohortOutlier, HaplotypeTag, SpliceStrand};
use serde::{Deserialize, Serialize};

use crate::fasta::FastaContig;
pub use crate::fastq::{FastqPair, read_fastq_pairs};

/// `SHA-512` round constants from FIPS 180-4.
#[rustfmt::skip]
const K512: [u64; 80] = [
    0x428a_2f98_d728_ae22, 0x7137_4491_23ef_65cd, 0xb5c0_fbcf_ec4d_3b2f, 0xe9b5_dba5_8189_dbbc,
    0x3956_c25b_f348_b538, 0x59f1_11f1_b605_d019, 0x923f_82a4_af19_4f9b, 0xab1c_5ed5_da6d_8118,
    0xd807_aa98_a303_0242, 0x1283_5b01_4570_6fbe, 0x2431_85be_4ee4_b28c, 0x550c_7dc3_d5ff_b4e2,
    0x72be_5d74_f27b_896f, 0x80de_b1fe_3b16_96b1, 0x9bdc_06a7_25c7_1235, 0xc19b_f174_cf69_2694,
    0xe49b_69c1_9ef1_4ad2, 0xefbe_4786_384f_25e3, 0x0fc1_9dc6_8b8c_d5b5, 0x240c_a1cc_77ac_9c65,
    0x2de9_2c6f_592b_0275, 0x4a74_84aa_6ea6_e483, 0x5cb0_a9dc_bd41_fbd4, 0x76f9_88da_8311_53b5,
    0x983e_5152_ee66_dfab, 0xa831_c66d_2db4_3210, 0xb003_27c8_98fb_213f, 0xbf59_7fc7_beef_0ee4,
    0xc6e0_0bf3_3da8_8fc2, 0xd5a7_9147_930a_a725, 0x06ca_6351_e003_826f, 0x1429_2967_0a0e_6e70,
    0x27b7_0a85_46d2_2ffc, 0x2e1b_2138_5c26_c926, 0x4d2c_6dfc_5ac4_2aed, 0x5338_0d13_9d95_b3df,
    0x650a_7354_8baf_63de, 0x766a_0abb_3c77_b2a8, 0x81c2_c92e_47ed_aee6, 0x9272_2c85_1482_353b,
    0xa2bf_e8a1_4cf1_0364, 0xa81a_664b_bc42_3001, 0xc24b_8b70_d0f8_9791, 0xc76c_51a3_0654_be30,
    0xd192_e819_d6ef_5218, 0xd699_0624_5565_a910, 0xf40e_3585_5771_202a, 0x106a_a070_32bb_d1b8,
    0x19a4_c116_b8d2_d0c8, 0x1e37_6c08_5141_ab53, 0x2748_774c_df8e_eb99, 0x34b0_bcb5_e19b_48a8,
    0x391c_0cb3_c5c9_5a63, 0x4ed8_aa4a_e341_8acb, 0x5b9c_ca4f_7763_e373, 0x682e_6ff3_d6b2_b8a3,
    0x748f_82ee_5def_b2fc, 0x78a5_636f_4317_2f60, 0x84c8_7814_a1f0_ab72, 0x8cc7_0208_1a64_39ec,
    0x90be_fffa_2363_1e28, 0xa450_6ceb_de82_bde9, 0xbef9_a3f7_b2c6_7915, 0xc671_78f2_e372_532b,
    0xca27_3ece_ea26_619c, 0xd186_b8c7_21c0_c207, 0xeada_7dd6_cde0_eb1e, 0xf57d_4f7f_ee6e_d178,
    0x06f0_67aa_7217_6fba, 0x0a63_7dc5_a2c8_98a6, 0x113f_9804_bef9_0dae, 0x1b71_0b35_131c_471b,
    0x28db_77f5_2304_7d84, 0x32ca_ab7b_40c7_2493, 0x3c9e_be0a_15c9_bebc, 0x431d_67c4_9c10_0d4c,
    0x4cc5_d4be_cb3e_42b6, 0x597f_299c_fc65_7e2a, 0x5fcb_6fab_3ad6_faec, 0x6c44_198c_4a47_5817,
];

/// Initial `SHA-512` state vector from FIPS 180-4.
#[rustfmt::skip]
const H512_INIT: [u64; 8] = [
    0x6a09_e667_f3bc_c908, 0xbb67_ae85_84ca_a73b, 0x3c6e_f372_fe94_f82b, 0xa54f_f53a_5f1d_36f1,
    0x510e_527f_ade6_82d1, 0x9b05_688c_2b3e_6c1f, 0x1f83_d9ab_fb41_bd6b, 0x5be0_cd19_137e_2179,
];

/// RFC 4648 `Base64url` characters without padding.
const BASE64URL: &[u8; 64] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789-_";

#[inline]
#[rustfmt::skip]
fn sha512_compress(state: &mut [u64; 8], block: &[u8; 128]) {
    let mut w = [0u64; 80];
    for (slot, chunk) in w.iter_mut().take(16).zip(block.as_chunks::<8>().0) {
        *slot = u64::from_be_bytes(*chunk);
    }
    for t in 16..80 {
        let s0 = w[t - 15].rotate_right(1) ^ w[t - 15].rotate_right(8) ^ (w[t - 15] >> 7);
        let s1 = w[t - 2].rotate_right(19) ^ w[t - 2].rotate_right(61) ^ (w[t - 2] >> 6);
        w[t] = w[t - 16].wrapping_add(s0).wrapping_add(w[t - 7]).wrapping_add(s1);
    }
    let mut r = *state;
    for (t, &kt) in K512.iter().enumerate() {
        let s1 = r[4].rotate_right(14) ^ r[4].rotate_right(18) ^ r[4].rotate_right(41);
        let ch = (r[4] & r[5]) ^ ((!r[4]) & r[6]);
        let t1 = r[7].wrapping_add(s1.wrapping_add(ch)).wrapping_add(kt.wrapping_add(w[t]));
        let s0 = r[0].rotate_right(28) ^ r[0].rotate_right(34) ^ r[0].rotate_right(39);
        let maj = (r[0] & r[1]) ^ (r[0] & r[2]) ^ (r[1] & r[2]);
        r = [t1.wrapping_add(s0).wrapping_add(maj), r[0], r[1], r[2], r[3].wrapping_add(t1), r[4], r[5], r[6]];
    }
    for (s, rv) in state.iter_mut().zip(r) {
        *s = s.wrapping_add(rv);
    }
}

struct Sha512Digest {
    state: [u64; 8],
    buf: [u8; 128],
    buf_len: usize,
    total_len: u128,
}

impl Sha512Digest {
    const fn new() -> Self {
        Self {
            state: H512_INIT,
            buf: [0u8; 128],
            buf_len: 0,
            total_len: 0,
        }
    }

    fn update_normalized_seq(&mut self, seq: &[u8]) {
        for chunk in seq.chunks(128) {
            if self.buf_len == 0
                && let Ok(raw) = <&[u8; 128]>::try_from(chunk)
                && !raw.iter().any(u8::is_ascii_whitespace)
            {
                let mut blk = *raw;
                blk.make_ascii_uppercase();
                sha512_compress(&mut self.state, &blk);
                self.total_len += 128;
                continue;
            }
            for &b in chunk {
                if !b.is_ascii_whitespace() {
                    self.buf[self.buf_len] = b.to_ascii_uppercase();
                    self.buf_len += 1;
                    self.total_len += 1;
                    if self.buf_len == 128 {
                        sha512_compress(&mut self.state, &self.buf);
                        self.buf_len = 0;
                    }
                }
            }
        }
    }

    fn finish_24(mut self) -> [u8; 24] {
        let bit_len = self.total_len << 3;
        self.buf[self.buf_len] = 0x80;
        self.buf_len += 1;
        if self.buf_len > 112 {
            self.buf[self.buf_len..128].fill(0);
            sha512_compress(&mut self.state, &self.buf);
            self.buf_len = 0;
        }
        self.buf[self.buf_len..112].fill(0);
        self.buf[112..128].copy_from_slice(&bit_len.to_be_bytes());
        sha512_compress(&mut self.state, &self.buf);
        let mut out = [0u8; 24];
        for (i, w) in self.state.iter().take(3).enumerate() {
            out[i * 8..(i + 1) * 8].copy_from_slice(&w.to_be_bytes());
        }
        out
    }
}

fn base64url_24(bytes: &[u8; 24]) -> String {
    let mut out = String::with_capacity(32);
    for &[b0, b1, b2] in bytes.as_chunks::<3>().0 {
        out.push(BASE64URL[(b0 >> 2) as usize] as char);
        out.push(BASE64URL[(((b0 & 0x03) << 4) | (b1 >> 4)) as usize] as char);
        out.push(BASE64URL[(((b1 & 0x0f) << 2) | (b2 >> 6)) as usize] as char);
        out.push(BASE64URL[(b2 & 0x3f) as usize] as char);
    }
    out
}

/// Compute `GA4GH` `refget` v2.0 / `VRS` v1.3 `sha512t24u` sequence identifier.
#[must_use]
pub fn ga4gh_sha512t24u(seq: &[u8]) -> String {
    let mut hasher = Sha512Digest::new();
    hasher.update_normalized_seq(seq);
    base64url_24(&hasher.finish_24())
}

/// Compute `GA4GH` sequence identifier CURIE (`ga4gh:SQ.<sha512t24u>`).
#[must_use]
pub fn ga4gh_sq_curie(seq: &[u8]) -> String {
    format!("ga4gh:SQ.{}", ga4gh_sha512t24u(seq))
}

/// `GA4GH` `VRS` v1.3 0-based interbase `SequenceLocation`.
#[derive(Debug, Clone, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub struct VrsSequenceLocation {
    pub sequence_id: String,
    pub start: u32,
    pub end: u32,
}

/// Normalize `VCF` v4.3 allele by parsimonious left-alignment (Tan et al., 2015).
#[must_use]
pub fn normalize_vcf_allele(
    ref_seq: &[u8],
    mut pos_0b: u32,
    ref_allele: &[u8],
    alt_allele: &[u8],
) -> (u32, Vec<u8>, Vec<u8>) {
    if ref_allele == alt_allele {
        return (pos_0b, ref_allele.to_vec(), alt_allele.to_vec());
    }
    let (mut r, mut a) = (ref_allele.to_vec(), alt_allele.to_vec());
    loop {
        if !r.is_empty() && !a.is_empty() && r.last() == a.last() {
            r.pop();
            a.pop();
        } else if !((r.is_empty() || a.is_empty()) && pos_0b > 0) {
            break;
        }
        if (r.is_empty() || a.is_empty()) && pos_0b > 0 {
            pos_0b -= 1;
            let base = ref_seq.get(pos_0b as usize).copied().unwrap_or(b'N');
            r.insert(0, base);
            a.insert(0, base);
        }
    }
    while r.len() > 1 && a.len() > 1 && r.first() == a.first() {
        r.remove(0);
        a.remove(0);
        pos_0b += 1;
    }
    (pos_0b, r, a)
}

/// Extract the read-group identifier (`ID:<id>`) from an `@RG` line or tag specification.
#[must_use]
pub fn extract_rg_id(read_group: &str) -> Option<String> {
    read_group
        .replace("\\t", "\t")
        .split('\t')
        .find_map(|tok| tok.strip_prefix("ID:").map(str::trim))
        .filter(|id| !id.is_empty())
        .map(str::to_owned)
}

/// Format `GA4GH` `SAM` v1.6 header with optional `@RG` and single merged `@PG` line.
#[must_use]
pub fn format_sam_header_with_rg_and_cl(
    contigs: &[FastaContig],
    program_version: &str,
    read_group: Option<&str>,
    command_line: Option<&str>,
) -> String {
    let mut out = String::from("@HD\tVN:1.6\tSO:unsorted\n");
    for c in contigs {
        let curie = ga4gh_sq_curie(&c.seq);
        let _ = writeln!(out, "@SQ\tSN:{}\tLN:{}\tAN:{curie}", c.name, c.seq.len());
    }
    if let Some(rg) = read_group.map(str::trim).filter(|s| !s.is_empty()) {
        let norm = rg.replace("\\t", "\t");
        let pfx = ["@RG\t", ""][usize::from(norm.starts_with("@RG\t"))];
        let _ = writeln!(out, "{pfx}{norm}");
    }
    match command_line.map(str::trim).filter(|s| !s.is_empty()) {
        Some(cl) if cl.starts_with("@PG\t") => {
            let _ = writeln!(out, "{cl}");
        }
        Some(cl) => {
            let _ = writeln!(
                out,
                "@PG\tID:pulsar\tPN:pulsar\tVN:{program_version}\tCL:{cl}"
            );
        }
        None => {
            let _ = writeln!(out, "@PG\tID:PULSAR\tPN:pulsar\tVN:{program_version}");
        }
    }
    out
}

/// Format `GA4GH` `SAM` v1.6 header with `AN` tags carrying `ga4gh:SQ.<digest>`.
#[must_use]
pub fn format_sam_header(contigs: &[FastaContig], program_version: &str) -> String {
    format_sam_header_with_rg_and_cl(contigs, program_version, None, None)
}

/// Specification for formatting a `SAM` v1.6 alignment record.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SamRecordSpec<'a> {
    pub qname: &'a str,
    pub flag: u16,
    pub rname: &'a str,
    pub mapq: u8,
    pub seq: &'a [u8],
    pub qual: &'a [u8],
    pub edit_distance: u8,
    pub spans: &'a [AlignedSpan],
    pub strand: SpliceStrand,
    pub haplotype: HaplotypeTag,
}

fn build_cigar(spans: &[AlignedSpan]) -> String {
    let mut cigar = String::new();
    for (i, span) in spans.iter().enumerate() {
        if i > 0 {
            let gap = span.start.saturating_sub(spans[i - 1].end);
            if gap > 0 {
                let op = if gap > 2 { 'N' } else { 'D' };
                let _ = write!(cigar, "{gap}{op}");
            }
        }
        let _ = write!(cigar, "{}M", span.end.saturating_sub(span.start));
    }
    cigar
}

/// Format a single `GA4GH` `SAM` v1.6 alignment line (without trailing newline).
#[must_use]
pub fn format_sam_record(spec: &SamRecordSpec<'_>) -> String {
    let rname = ["*", spec.rname][usize::from(!spec.rname.is_empty())];
    let seq_f = std::str::from_utf8(spec.seq)
        .ok()
        .filter(|s| !s.is_empty())
        .unwrap_or("*");
    let qual_f = std::str::from_utf8(spec.qual)
        .ok()
        .filter(|s| !s.is_empty())
        .unwrap_or("*");
    if spec.spans.is_empty() || (spec.flag & 0x0004) != 0 {
        let (qname, flag) = (spec.qname, spec.flag | 0x0004);
        return format!("{qname}\t{flag}\t{rname}\t0\t0\t*\t*\t0\t0\t{seq_f}\t{qual_f}");
    }
    let pos = spec.spans.first().map_or(0, |s| s.start + 1);
    let cigar = build_cigar(spec.spans);
    let (qname, flag, mapq, ed) = (spec.qname, spec.flag, spec.mapq, spec.edit_distance);
    let mut record = format!(
        "{qname}\t{flag}\t{rname}\t{pos}\t{mapq}\t{cigar}\t*\t0\t0\t{seq_f}\t{qual_f}\tNM:i:{ed}"
    );
    if spec.spans.len() > 1 {
        match spec.strand {
            SpliceStrand::Forward => record.push_str("\tXS:A:+"),
            SpliceStrand::Reverse => record.push_str("\tXS:A:-"),
            SpliceStrand::Unknown | SpliceStrand::NonCanonical => {}
        }
    }
    match spec.haplotype {
        HaplotypeTag::AltH1 => record.push_str("\tHP:i:1"),
        HaplotypeTag::RefH2 => record.push_str("\tHP:i:2"),
        HaplotypeTag::Unknown => {}
    }
    record
}

/// Append both `R1` and `R2` `GA4GH` `SAM` v1.6 lines for a paired-end [`FastqPair`] to `out`.
pub fn append_paired_sam_records(
    out: &mut String,
    pair: &FastqPair,
    mates: (Option<&MateAlignment>, Option<&MateAlignment>),
    chrom_names: &[&str],
) {
    append_paired_sam_records_with_rg(out, pair, mates, chrom_names, None);
}

/// Append both `R1` and `R2` `GA4GH` `SAM` v1.6 lines with an optional `RG:Z:<id>` tag.
pub fn append_paired_sam_records_with_rg(
    out: &mut String,
    pair: &FastqPair,
    mates: (Option<&MateAlignment>, Option<&MateAlignment>),
    chrom_names: &[&str],
    rg_id: Option<&str>,
) {
    let (m1, m2) = mates;
    let id = pair.id.as_str();
    append_one_mate_sam(
        out,
        (id, true, rg_id),
        (&pair.r1, &pair.q1),
        (m1, m2),
        chrom_names,
    );
    append_one_mate_sam(
        out,
        (id, false, rg_id),
        (&pair.r2, &pair.q2),
        (m2, m1),
        chrom_names,
    );
}

fn format_sam_qual(qual: &[u8], is_rc: bool, read_len: usize) -> String {
    if qual.len() != read_len || qual.is_empty() {
        return "*".to_owned();
    }
    if is_rc {
        let rev: Vec<u8> = qual.iter().rev().copied().collect();
        String::from_utf8_lossy(&rev).into_owned()
    } else {
        String::from_utf8_lossy(qual).into_owned()
    }
}

fn append_one_mate_sam(
    out: &mut String,
    meta: (&str, bool, Option<&str>),
    rq: (&PackedRead2Bit, &[u8]),
    pair: (Option<&MateAlignment>, Option<&MateAlignment>),
    chrom_names: &[&str],
) {
    let (qname, is_first, rg_id) = meta;
    let (read, qual) = rq;
    let (this_mate, other_mate) = pair;
    let read_len = usize::from(read.len);
    let mut flag: u16 = if is_first { 0x0041 } else { 0x0081 };
    let Some(m) = this_mate else {
        let (rname, pos, rnext, pnext) = if let Some(o) = other_mate {
            flag |= if o.is_rc { 0x0024 } else { 0x0004 };
            let rn = chrom_names
                .get(usize::from(o.chrom_id))
                .copied()
                .unwrap_or("*");
            let p = o.start_pos() + 1;
            (rn, p, "=", p)
        } else {
            flag |= 0x000C;
            ("*", 0, "*", 0)
        };
        let seq_bytes = read.to_ascii();
        let seq_str = std::str::from_utf8(&seq_bytes).unwrap_or("*");
        let qual_str = format_sam_qual(qual, false, read_len);
        let _ = writeln!(
            out,
            "{qname}\t{flag}\t{rname}\t{pos}\t0\t*\t{rnext}\t{pnext}\t0\t{seq_str}\t{qual_str}"
        );
        return;
    };
    if m.is_rc {
        flag |= 0x0010;
    }
    let (rnext, pnext, tlen) =
        resolve_mate_sam_fields(m, other_mate, is_first, &mut flag, chrom_names);
    let oriented = if m.is_rc { read.revcomp() } else { *read };
    let seq_bytes = oriented.to_ascii();
    let seq_str = std::str::from_utf8(&seq_bytes).unwrap_or("*");
    let qual_str = format_sam_qual(qual, m.is_rc, read_len);
    let rname = chrom_names
        .get(usize::from(m.chrom_id))
        .copied()
        .unwrap_or("*");
    let (pos, mapq, nh, cigar) = (
        m.start_pos() + 1,
        m.mapq(),
        m.nh.max(1),
        build_mate_cigar(m, read_len),
    );
    let _ = write!(
        out,
        "{qname}\t{flag}\t{rname}\t{pos}\t{mapq}\t{cigar}\t{rnext}\t{pnext}\t{tlen}\t{seq_str}\t{qual_str}\tNH:i:{nh}\tNM:i:{}",
        m.nm()
    );
    append_mate_sam_tags(out, m, rg_id);
    out.push('\n');
}

fn resolve_mate_sam_fields<'a>(
    m: &MateAlignment,
    other: Option<&MateAlignment>,
    is_first: bool,
    flag: &mut u16,
    chrom_names: &[&'a str],
) -> (&'a str, u32, i64) {
    let Some(o) = other else {
        *flag |= 0x0008;
        return ("=", m.start_pos() + 1, 0);
    };
    if o.is_rc {
        *flag |= 0x0020;
    }
    if m.chrom_id == o.chrom_id {
        if m.is_proper_pair(o) {
            *flag |= 0x0002;
        }
        let span = i64::from(
            m.end_pos()
                .max(o.end_pos())
                .saturating_sub(m.start_pos().min(o.start_pos())),
        );
        let is_left = m.start_pos() < o.start_pos() || (m.start_pos() == o.start_pos() && is_first);
        ("=", o.start_pos() + 1, if is_left { span } else { -span })
    } else {
        let rnext = chrom_names
            .get(usize::from(o.chrom_id))
            .copied()
            .unwrap_or("*");
        (rnext, o.start_pos() + 1, 0)
    }
}

fn build_mate_cigar(m: &MateAlignment, read_len: usize) -> String {
    let rl_u32 = u32::try_from(read_len).unwrap_or(0);
    pulsar_core::aligner_long_cigar::cigar_to_string(&crate::bam_min::encode_mate_cigar_ops(
        m, rl_u32,
    ))
}

pub(crate) fn push_span_indels(
    indels: [(u8, i8); 2],
    n_ind: usize,
    span_info: (u32, u32, bool),
    state: &mut (u32, usize),
    ops: &mut Vec<u32>,
) -> Option<()> {
    let (mut ref_rem, r_end, is_last) = span_info;
    while state.1 < n_ind {
        let (r_pos, delta) = (u32::from(indels[state.1].0), indels[state.1].1);
        let len = u32::from(delta.unsigned_abs());
        let (ins, del) = if delta < 0 { (len, 0) } else { (0, len) };
        let raw_m = r_pos.saturating_sub(state.0).max(1);
        if !is_last && raw_m + del >= ref_rem {
            break;
        }
        let max_m = r_end.saturating_sub(state.0 + ins + 1);
        if max_m == 0 {
            return None;
        }
        let m_len = raw_m.min(max_m);
        ops.push(m_len << 4);
        ops.push((len << 4) | if delta < 0 { 1 } else { 2 });
        state.0 += m_len + ins;
        ref_rem = ref_rem.saturating_sub(m_len + del);
        state.1 += 1;
    }
    let tail_m = if is_last {
        r_end.checked_sub(state.0)?
    } else {
        ref_rem
    };
    (tail_m > 0).then(|| {
        ops.push(tail_m << 4);
        state.0 += tail_m;
    })
}

fn append_mate_sam_tags(out: &mut String, m: &MateAlignment, rg_id: Option<&str>) {
    let _ = write!(out, "\tHI:i:1\tAS:i:{}", m.as_score());
    if let Some(jn) = m.junctions_slice().first() {
        match jn.strand {
            SpliceStrand::Forward => out.push_str("\tXS:A:+"),
            SpliceStrand::Reverse => out.push_str("\tXS:A:-"),
            SpliceStrand::Unknown | SpliceStrand::NonCanonical => {}
        }
    }
    if m.alt_matches > 0 {
        out.push_str("\tHP:i:1");
    }
    if let Some(id) = rg_id.filter(|s| !s.is_empty()) {
        let _ = write!(out, "\tRG:Z:{id}");
    }
}

/// Nearest phased `VCF` v4.3 / `GA4GH VRS` v1.3 variant paired with a splice junction.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct PhasedVrsVariant {
    pub vcf_id_chr: String,
    pub vcf_id_bare: String,
    pub distance_bp: i32,
    pub vrs_location: VrsSequenceLocation,
    pub ref_allele: String,
    pub alt_allele: String,
}

/// Aberrant splice junction outlier record with `GA4GH VRS` v1.3 variant coordinates.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Fraser2SpliceRecord {
    pub sample_id: String,
    pub chrom: String,
    pub donor_0b: u32,
    pub acceptor_0b: u32,
    pub strand: char,
    pub n_split: u32,
    pub u_nonsplit: u32,
    pub total_denom: u32,
    pub jaccard: f64,
    pub cohort_mean_jaccard: f64,
    pub delta_jaccard: f64,
    pub z_score: f64,
    pub p_value: f64,
    pub padj_fdr: f64,
    pub nearest_variant: Option<PhasedVrsVariant>,
}

fn find_nearest_vrs_variant(
    contig: &FastaContig,
    sq_curie: &str,
    out: &Fraser2CohortOutlier,
    snps: &[IndexSnp],
) -> Option<PhasedVrsVariant> {
    let key = out.row.key;
    let chr_start = snps.partition_point(|s| s.chrom_id < key.chrom_id());
    let chr_end = snps.partition_point(|s| s.chrom_id <= key.chrom_id());
    let chr_snps = &snps[chr_start..chr_end];
    if chr_snps.is_empty() {
        return None;
    }
    let lo_pos = key.donor_pos().min(key.acceptor_pos()).saturating_sub(500);
    let hi_pos = key.donor_pos().max(key.acceptor_pos()).saturating_add(500);
    let start_idx = chr_snps.partition_point(|s| s.pos_0b < lo_pos);
    let end_idx = chr_snps.partition_point(|s| s.pos_0b <= hi_pos);
    let nearby = if start_idx < end_idx {
        &chr_snps[start_idx..end_idx]
    } else {
        let idx = start_idx.min(chr_snps.len() - 1);
        &chr_snps[idx.saturating_sub(1)..(idx + 2).min(chr_snps.len())]
    };
    let best = nearby.iter().min_by_key(|s| {
        s.pos_0b
            .abs_diff(key.donor_pos())
            .min(s.pos_0b.abs_diff(key.acceptor_pos()))
    })?;
    let d_don = i64::from(best.pos_0b) - i64::from(key.donor_pos());
    let d_acc = i64::from(best.pos_0b) - i64::from(key.acceptor_pos());
    let dist_i64 = [d_acc, d_don][usize::from(d_don.abs() <= d_acc.abs())];
    let distance_bp = i32::try_from(dist_i64).unwrap_or(i32::MAX);
    let ref_b = *contig.seq.get(best.pos_0b as usize).unwrap_or(&b'N');
    let alt_up = [best.alt_base.to_ascii_uppercase()];
    let (norm_pos, r_vec, a_vec) =
        normalize_vcf_allele(&contig.seq, best.pos_0b, &[ref_b], &alt_up);
    let ref_allele = String::from_utf8_lossy(&r_vec).into_owned();
    let alt_allele = String::from_utf8_lossy(&a_vec).into_owned();
    let (pos_1b, bare_chr) = (
        norm_pos + 1,
        contig.name.strip_prefix("chr").unwrap_or(&contig.name),
    );
    #[expect(clippy::cast_possible_truncation, reason = "normalized allele < 4Gbp")]
    let end_0b = norm_pos + (r_vec.len() as u32);
    Some(PhasedVrsVariant {
        vcf_id_chr: format!("chr{bare_chr}-{pos_1b}-{ref_allele}-{alt_allele}"),
        vcf_id_bare: format!("{bare_chr}-{pos_1b}-{ref_allele}-{alt_allele}"),
        distance_bp,
        vrs_location: VrsSequenceLocation {
            sequence_id: sq_curie.to_owned(),
            start: norm_pos,
            end: end_0b,
        },
        ref_allele,
        alt_allele,
    })
}

/// Pair `FRASER 2.0` cohort splice outliers with `GA4GH VRS` v1.3 variants.
#[must_use]
pub fn build_fraser2_records(
    sample_id: &str,
    contigs: &[FastaContig],
    outliers: &[Fraser2CohortOutlier],
    snps: &[IndexSnp],
) -> Vec<Fraser2SpliceRecord> {
    if outliers.is_empty() {
        return Vec::new();
    }
    let mut sorted_snps = snps.to_vec();
    sorted_snps.sort_unstable_by_key(|s| (s.chrom_id, s.pos_0b));
    let mut curies: Vec<Option<String>> = vec![None; contigs.len()];
    outliers
        .iter()
        .map(|o| {
            let key = o.row.key;
            let cid = usize::from(key.chrom_id());
            let chrom = contigs
                .get(cid)
                .map_or_else(|| format!("chr{cid}"), |c| c.name.clone());
            let nearest_variant = contigs.get(cid).and_then(|c| {
                let sq = curies[cid].get_or_insert_with(|| ga4gh_sq_curie(&c.seq));
                find_nearest_vrs_variant(c, sq, o, &sorted_snps)
            });
            let strand = match key.strand() {
                SpliceStrand::Forward => '+',
                SpliceStrand::Reverse => '-',
                SpliceStrand::Unknown | SpliceStrand::NonCanonical => '.',
            };
            Fraser2SpliceRecord {
                sample_id: sample_id.to_owned(),
                chrom,
                donor_0b: key.donor_pos(),
                acceptor_0b: key.acceptor_pos(),
                strand,
                n_split: o.row.split_count,
                u_nonsplit: o.row.unsplit_donor.saturating_add(o.row.unsplit_acceptor),
                total_denom: o.total_denom,
                jaccard: o.row.jaccard,
                cohort_mean_jaccard: o.cohort_mean_jaccard,
                delta_jaccard: o.delta_jaccard,
                z_score: o.z_score,
                p_value: o.p_value,
                padj_fdr: o.padj_fdr,
                nearest_variant,
            }
        })
        .collect()
}

/// Format `FRASER 2.0` / `DROP` aberrant splicing outlier table as deterministic TSV.
#[must_use]
pub fn format_fraser2_tsv(records: &[Fraser2SpliceRecord]) -> String {
    let mut out = String::from(
        "sample_id\tchrom\tdonor_0b\tacceptor_0b\tstrand\tn_split\tu_nonsplit\ttotal_denom\tjaccard\tcohort_mean_jaccard\tdelta_jaccard\tz_score\tp_value\tpadj_fdr\tvcf_variant\tvrs_sequence_id\n",
    );
    for r in records {
        let (vcf_id, vrs_sq) = r.nearest_variant.as_ref().map_or((".", "."), |v| {
            (v.vcf_id_chr.as_str(), v.vrs_location.sequence_id.as_str())
        });
        let _ = writeln!(
            out,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.6}\t{:.6}\t{:.6}\t{:.4}\t{:.6e}\t{:.6e}\t{vcf_id}\t{vrs_sq}",
            r.sample_id,
            r.chrom,
            r.donor_0b,
            r.acceptor_0b,
            r.strand,
            r.n_split,
            r.u_nonsplit,
            r.total_denom,
            r.jaccard,
            r.cohort_mean_jaccard,
            r.delta_jaccard,
            r.z_score,
            r.p_value,
            r.padj_fdr
        );
    }
    out
}

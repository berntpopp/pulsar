//! `GA4GH` `refget` v2.0 (`sha512t24u`), `SAM` v1.6, and `VRS` v1.3 / `VCF` v4.3 standards module.

use std::fmt::Write;

use pulsar_core::aligner::MateAlignment;
use pulsar_core::seq::PackedRead2Bit;
use pulsar_core::splicing::{AlignedSpan, HaplotypeTag, SpliceStrand};

use crate::fasta::FastaContig;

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
fn sha512_compress(state: &mut [u64; 8], block: &[u8; 128]) {
    let mut w = [0u64; 80];
    for (slot, chunk) in w.iter_mut().take(16).zip(block.as_chunks::<8>().0) {
        *slot = u64::from_be_bytes(*chunk);
    }
    for t in 16..80 {
        let s0 = w[t - 15].rotate_right(1) ^ w[t - 15].rotate_right(8) ^ (w[t - 15] >> 7);
        let s1 = w[t - 2].rotate_right(19) ^ w[t - 2].rotate_right(61) ^ (w[t - 2] >> 6);
        w[t] = w[t - 16]
            .wrapping_add(s0)
            .wrapping_add(w[t - 7])
            .wrapping_add(s1);
    }
    let [
        mut ra,
        mut rb,
        mut rc,
        mut rd,
        mut re,
        mut rf,
        mut rg,
        mut rh,
    ] = *state;
    for (t, &kt) in K512.iter().enumerate() {
        let s1 = re.rotate_right(14) ^ re.rotate_right(18) ^ re.rotate_right(41);
        let ch = (re & rf) ^ ((!re) & rg);
        let t1 = rh
            .wrapping_add(s1)
            .wrapping_add(ch)
            .wrapping_add(kt)
            .wrapping_add(w[t]);
        let s0 = ra.rotate_right(28) ^ ra.rotate_right(34) ^ ra.rotate_right(39);
        let maj = (ra & rb) ^ (ra & rc) ^ (rb & rc);
        let t2 = s0.wrapping_add(maj);

        rh = rg;
        rg = rf;
        rf = re;
        re = rd.wrapping_add(t1);
        rd = rc;
        rc = rb;
        rb = ra;
        ra = t1.wrapping_add(t2);
    }
    state[0] = state[0].wrapping_add(ra);
    state[1] = state[1].wrapping_add(rb);
    state[2] = state[2].wrapping_add(rc);
    state[3] = state[3].wrapping_add(rd);
    state[4] = state[4].wrapping_add(re);
    state[5] = state[5].wrapping_add(rf);
    state[6] = state[6].wrapping_add(rg);
    state[7] = state[7].wrapping_add(rh);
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
        for &b in seq {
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

    fn finish_24(mut self) -> [u8; 24] {
        let bit_len = self.total_len << 3;
        self.buf[self.buf_len] = 0x80;
        self.buf_len += 1;
        if self.buf_len > 112 {
            self.buf[self.buf_len..128].fill(0);
            sha512_compress(&mut self.state, &self.buf);
            self.buf.fill(0);
        } else {
            self.buf[self.buf_len..112].fill(0);
        }
        self.buf[112..128].copy_from_slice(&bit_len.to_be_bytes());
        sha512_compress(&mut self.state, &self.buf);

        let mut out = [0u8; 24];
        out[0..8].copy_from_slice(&self.state[0].to_be_bytes());
        out[8..16].copy_from_slice(&self.state[1].to_be_bytes());
        out[16..24].copy_from_slice(&self.state[2].to_be_bytes());
        out
    }
}

fn base64url_24(bytes: &[u8; 24]) -> String {
    let mut out = String::with_capacity(32);
    for chunk in bytes.as_chunks::<3>().0 {
        let b0 = chunk[0];
        let b1 = chunk[1];
        let b2 = chunk[2];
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
    let raw = hasher.finish_24();
    base64url_24(&raw)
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
    let mut r = ref_allele.to_vec();
    let mut a = alt_allele.to_vec();

    loop {
        if !r.is_empty() && !a.is_empty() && r.last() == a.last() {
            r.pop();
            a.pop();
            if (r.is_empty() || a.is_empty()) && pos_0b > 0 {
                pos_0b -= 1;
                let base = ref_seq.get(pos_0b as usize).copied().unwrap_or(b'N');
                r.insert(0, base);
                a.insert(0, base);
            }
        } else if (r.is_empty() || a.is_empty()) && pos_0b > 0 {
            pos_0b -= 1;
            let base = ref_seq.get(pos_0b as usize).copied().unwrap_or(b'N');
            r.insert(0, base);
            a.insert(0, base);
        } else {
            break;
        }
    }

    while r.len() > 1 && a.len() > 1 && r.first() == a.first() {
        r.remove(0);
        a.remove(0);
        pos_0b += 1;
    }

    (pos_0b, r, a)
}

/// Format `GA4GH` `SAM` v1.6 header with `AN` tags carrying `ga4gh:SQ.<digest>`.
#[must_use]
pub fn format_sam_header(contigs: &[FastaContig], program_version: &str) -> String {
    let mut out = String::from("@HD\tVN:1.6\tSO:unsorted\n");
    for contig in contigs {
        let curie = ga4gh_sq_curie(&contig.seq);
        let _ = writeln!(
            out,
            "@SQ\tSN:{}\tLN:{}\tAN:{}",
            contig.name,
            contig.seq.len(),
            curie
        );
    }
    let _ = writeln!(out, "@PG\tID:PULSAR\tPN:pulsar\tVN:{program_version}");
    out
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
            let prev = &spans[i - 1];
            let gap = span.start.saturating_sub(prev.end);
            if gap > 2 {
                let _ = write!(cigar, "{gap}N");
            } else if gap > 0 {
                let _ = write!(cigar, "{gap}D");
            }
        }
        let span_len = span.end.saturating_sub(span.start);
        let _ = write!(cigar, "{span_len}M");
    }
    cigar
}

/// Format a single `GA4GH` `SAM` v1.6 alignment line (without trailing newline).
#[must_use]
pub fn format_sam_record(spec: &SamRecordSpec<'_>) -> String {
    let is_unmapped = spec.spans.is_empty() || (spec.flag & 0x0004) != 0;
    let rname = if spec.rname.is_empty() {
        "*"
    } else {
        spec.rname
    };
    let seq_str = std::str::from_utf8(spec.seq).unwrap_or("*");
    let seq_field = if seq_str.is_empty() { "*" } else { seq_str };
    let qual_str = std::str::from_utf8(spec.qual).unwrap_or("*");
    let qual_field = if qual_str.is_empty() { "*" } else { qual_str };

    if is_unmapped {
        let flag = spec.flag | 0x0004;
        return format!(
            "{}\t{}\t{}\t0\t0\t*\t*\t0\t0\t{}\t{}",
            spec.qname, flag, rname, seq_field, qual_field
        );
    }

    let pos = spec.spans.first().map_or(0, |s| s.start + 1);
    let cigar = build_cigar(spec.spans);
    let mut record = format!(
        "{}\t{}\t{}\t{}\t{}\t{}\t*\t0\t0\t{}\t{}\tNM:i:{}",
        spec.qname,
        spec.flag,
        rname,
        pos,
        spec.mapq,
        cigar,
        seq_field,
        qual_field,
        spec.edit_distance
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

/// Append both `R1` and `R2` `GA4GH` `SAM` v1.6 lines for a paired-end fragment to `out`.
pub fn append_paired_sam_records(
    out: &mut String,
    qname: &str,
    reads: (&PackedRead2Bit, &PackedRead2Bit),
    mates: (Option<&MateAlignment>, Option<&MateAlignment>),
    chrom_names: &[&str],
) {
    let (r1, r2) = reads;
    let (m1, m2) = mates;
    append_one_mate_sam(out, (qname, true), r1, (m1, m2), chrom_names);
    append_one_mate_sam(out, (qname, false), r2, (m2, m1), chrom_names);
}

fn append_one_mate_sam(
    out: &mut String,
    meta: (&str, bool),
    read: &PackedRead2Bit,
    pair: (Option<&MateAlignment>, Option<&MateAlignment>),
    chrom_names: &[&str],
) {
    let (qname, is_first) = meta;
    let (this_mate, other_mate) = pair;
    let mut flag: u16 = if is_first {
        0x0001 | 0x0040
    } else {
        0x0001 | 0x0080
    };
    let Some(m) = this_mate else {
        flag |= 0x0004;
        if let Some(o) = other_mate {
            if o.is_rc {
                flag |= 0x0020;
            }
        } else {
            flag |= 0x0008;
        }
        let seq_bytes = read.to_ascii();
        let seq_str = std::str::from_utf8(&seq_bytes).unwrap_or("*");
        let _ = writeln!(out, "{qname}\t{flag}\t*\t0\t0\t*\t*\t0\t0\t{seq_str}\t*");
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
    let rname = chrom_names
        .get(usize::from(m.chrom_id))
        .copied()
        .unwrap_or("*");
    let pos = m.start_pos() + 1;
    let cigar = build_mate_cigar(m, usize::from(read.len));
    let _ = write!(
        out,
        "{qname}\t{flag}\t{rname}\t{pos}\t60\t{cigar}\t{rnext}\t{pnext}\t{tlen}\t{seq_str}\t*\tNH:i:1\tNM:i:{}",
        m.edit_distance
    );
    append_mate_sam_tags(out, m);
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
        return ("*", 0, 0);
    };
    if o.is_rc {
        *flag |= 0x0020;
    }
    if m.chrom_id == o.chrom_id {
        if m.is_rc != o.is_rc {
            *flag |= 0x0002;
        }
        let span = i64::from(
            m.end_pos()
                .max(o.end_pos())
                .saturating_sub(m.start_pos().min(o.start_pos())),
        );
        let tlen = if m.start_pos() < o.start_pos() || (m.start_pos() == o.start_pos() && is_first)
        {
            span
        } else {
            -span
        };
        ("=", o.start_pos() + 1, tlen)
    } else {
        let rnext = chrom_names
            .get(usize::from(o.chrom_id))
            .copied()
            .unwrap_or("*");
        (rnext, o.start_pos() + 1, 0)
    }
}

fn build_mate_cigar(m: &MateAlignment, read_len: usize) -> String {
    let spans = m.spans_slice();
    let s5 = usize::from(m.r_start).min(read_len);
    let q_sum: usize = spans
        .iter()
        .map(|s| s.end.saturating_sub(s.start) as usize)
        .sum();
    if spans.is_empty() || q_sum == 0 || s5 + q_sum > read_len {
        return format!("{read_len}M");
    }
    let s3 = read_len - (s5 + q_sum);
    let mut cigar = String::with_capacity(24);
    if s5 > 0 {
        let _ = write!(cigar, "{s5}S");
    }
    for (i, sp) in spans.iter().enumerate() {
        if i > 0 {
            let gap = sp.start.saturating_sub(spans[i - 1].end);
            if gap > 0 {
                let op = if m.junc_cnt > 0 || gap > 4 { 'N' } else { 'D' };
                let _ = write!(cigar, "{gap}{op}");
            }
        }
        let len = sp.end.saturating_sub(sp.start);
        let _ = write!(cigar, "{len}M");
    }
    if s3 > 0 {
        let _ = write!(cigar, "{s3}S");
    }
    cigar
}

fn append_mate_sam_tags(out: &mut String, m: &MateAlignment) {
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
}

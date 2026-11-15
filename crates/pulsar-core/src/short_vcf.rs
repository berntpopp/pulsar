//! Native inline short-read VCF 4.2 genotyper (`--out-vcf`) and `KING-robust` cohort kinship engine.
use crate::aligner::{IndexSnp, IndexedChrom, MateAlignment};
use crate::pos_sums::PosSums;
use crate::seq::{MAX_PACKED_READ_LEN, PackedRead2Bit};
use crate::splicing::AlignedSpan;
use crate::stats::beta_binomial_log_pmf;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::fmt::Write as _;
const DIPLOID_BB_PARAMS: [(f64, f64); 3] = [(0.005, 0.005), (0.50, 0.02), (0.995, 0.005)];
const KINSHIP_LABELS: [&str; 5] = [
    "DUPLICATE_OR_MZ",
    "FIRST_DEGREE",
    "SECOND_DEGREE",
    "THIRD_DEGREE",
    "UNRELATED",
];
/// Configuration thresholds for streaming short-read VCF genotyping (`--out-vcf`).
#[derive(Debug, Copy, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct ShortVcfConfig {
    pub min_depth: u32,
    pub min_alt_count: u32,
    pub min_gq: u8,
    pub min_base_qual: u8,
    pub min_mapq: u8,
    pub sj_margin: u32,
}
impl Default for ShortVcfConfig {
    fn default() -> Self {
        Self {
            min_depth: 8,
            min_alt_count: 3,
            min_gq: 20,
            min_base_qual: 20,
            min_mapq: 20,
            sj_margin: 5,
        }
    }
}
/// Diploid genotype call at a short-read variant site.
#[derive(Debug, Copy, Clone, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum GenotypeCall {
    HomRef = 0,
    Het = 1,
    HomAlt = 2,
    Missing = 3,
}
use GenotypeCall::{Het, HomAlt, HomRef, Missing};
impl GenotypeCall {
    /// Standard VCF `GT` string representation (`"0/0"`, `"0/1"`, `"1/1"`, or `"./."`).
    #[must_use]
    pub const fn as_vcf_str(self) -> &'static str {
        ["0/0", "0/1", "1/1", "./."][self as usize]
    }
    /// Return `true` iff this genotype call is non-missing (`0/0`, `0/1`, or `1/1`).
    #[must_use]
    pub const fn is_called(self) -> bool {
        !matches!(self, Self::Missing)
    }
}
/// Single-sample short-read VCF record with Beta-Binomial diploid genotype likelihoods.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ShortVcfRecord {
    pub chrom_id: u8,
    pub pos_0b: u32,
    pub ref_base: u8,
    pub alt_base: u8,
    pub ref_count: u32,
    pub alt_count: u32,
    pub depth: u32,
    pub af: f64,
    pub gt: GenotypeCall,
    pub gq: u8,
    pub pl: [u8; 3],
    pub is_target_site: bool,
}
impl ShortVcfRecord {
    #[must_use]
    fn new(
        (chrom_id, pos_0b, ref_base, alt_base): (u8, u32, u8, u8),
        (ref_count, alt_count, depth): (u32, u32, u32),
        (gt, gq, pl): (GenotypeCall, u8, [u8; 3]),
        is_target_site: bool,
    ) -> Self {
        let info = ref_count.saturating_add(alt_count);
        let af = if info > 0 {
            f64::from(alt_count) / f64::from(info)
        } else {
            0.0
        };
        Self {
            chrom_id,
            pos_0b,
            ref_base,
            alt_base,
            ref_count,
            alt_count,
            depth,
            af,
            gt,
            gq,
            pl,
            is_target_site,
        }
    }
}
#[inline]
fn base_to_idx(b: u8) -> Option<usize> {
    b"ACGT".iter().position(|&c| c == b.to_ascii_uppercase())
}
/// Compute RNA-seq overdispersed Beta-Binomial diploid genotype likelihoods `(gt, gq, pl)`.
#[must_use]
#[expect(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    reason = "PL clamped to 0..=255 and GQ to 0..=99"
)]
pub fn compute_diploid_genotype_likelihoods(
    ref_count: u32,
    alt_count: u32,
) -> (GenotypeCall, u8, [u8; 3]) {
    let n = ref_count.saturating_add(alt_count);
    if n == 0 {
        return (Missing, 0, [0, 0, 0]);
    }
    let k = alt_count.min(n);
    let lls = DIPLOID_BB_PARAMS.map(|(mu, rho)| {
        let theta = (1.0 - rho) / rho;
        beta_binomial_log_pmf(k, n, mu * theta, (1.0 - mu) * theta)
    });
    let best = if lls[2] > lls[1] && lls[2] > lls[0] {
        2
    } else {
        usize::from(lls[1] >= lls[0])
    };
    let (max_ll, scale) = (lls[best], 10.0 / core::f64::consts::LN_10);
    let mut pl = lls.map(|ll| (((max_ll - ll).max(0.0) * scale).round()).clamp(0.0, 255.0) as u8);
    pl[best] = 0;
    let mut sorted = pl;
    sorted.sort_unstable();
    ([HomRef, Het, HomAlt][best], sorted[1].min(99), pl)
}
/// One pair for [`ShortReadVcfAccumulator::observe_pairs`]: `(m1, m2)`, `(r1, r2)`, `(q1, q2)`.
pub type VcfPairObs<'a> = (
    (Option<&'a MateAlignment>, Option<&'a MateAlignment>),
    (&'a PackedRead2Bit, &'a PackedRead2Bit),
    (&'a [u8], &'a [u8]),
);
/// Streaming short-read allele accumulator supporting target SNP panels and de novo SNV discovery.
#[derive(Debug, Default, Clone)]
pub struct ShortReadVcfAccumulator {
    target_sites: BTreeMap<(u8, u32), (u8, u8)>,
    /// HQ counts of non-reference bases only (ref slot stays `0`), so size tracks alt sites, not covered bp.
    site_counts: PosSums<[u32; 4]>,
    /// Ref-matching HQ base depth as `+1`/`-1` run-boundary deltas; prefix sums give the ref count.
    ref_deltas: PosSums<i32>,
    cfg: ShortVcfConfig,
}
impl ShortReadVcfAccumulator {
    /// Construct an empty accumulator in de novo expressed variant discovery mode.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }
    /// Construct an empty accumulator using quality/splice filtering thresholds from `cfg`.
    #[must_use]
    pub fn with_config(cfg: &ShortVcfConfig) -> Self {
        Self {
            target_sites: BTreeMap::new(),
            site_counts: PosSums::default(),
            ref_deltas: PosSums::default(),
            cfg: *cfg,
        }
    }
    /// Construct an accumulator pre-registering target panel `snps` for uniform cohort genotyping.
    #[must_use]
    pub fn from_target_snps(chroms: &[IndexedChrom], snps: &[IndexSnp]) -> Self {
        let mut acc = Self::new();
        for snp in snps {
            let cid = usize::from(snp.chrom_id);
            let Some(&raw) = chroms
                .get(cid)
                .and_then(|c| c.ref_seq.get(snp.pos_0b as usize))
            else {
                continue;
            };
            let (rb, ab) = (
                raw.to_ascii_uppercase(),
                ((snp.alt_base & 0x7F) | 0x40).to_ascii_uppercase(),
            );
            if base_to_idx(rb).is_some() && base_to_idx(ab).is_some() && rb != ab {
                acc.target_sites
                    .entry((snp.chrom_id, snp.pos_0b))
                    .or_insert((rb, ab));
            }
        }
        acc
    }
    /// Return the number of pre-registered target SNP sites.
    #[must_use]
    pub fn target_site_count(&self) -> usize {
        self.target_sites.len()
    }
    /// Accumulate high-quality base observations from a single aligned short-read mate in `O(1)`.
    pub fn observe_mate(
        &mut self,
        chroms: &[IndexedChrom],
        mate: &MateAlignment,
        read: &PackedRead2Bit,
        qual: &[u8],
    ) {
        let empty = PackedRead2Bit::unpaired_empty();
        self.observe_pair(chroms, (Some(mate), None), (read, &empty), (qual, &[]));
    }
    /// Accumulate high-quality base observations from a single aligned ASCII short read in `O(1)`.
    pub fn observe_mate_ascii(
        &mut self,
        chroms: &[IndexedChrom],
        mate: &MateAlignment,
        seq: &[u8],
        qual: &[u8],
    ) {
        self.observe_mate(chroms, mate, &PackedRead2Bit::from_ascii(seq, qual), qual);
    }
    /// Accumulate a paired-end fragment `(R1, R2)`, deduplicating overlapping mate bases on the same molecule.
    pub fn observe_pair(
        &mut self,
        chroms: &[IndexedChrom],
        (m1, m2): (Option<&MateAlignment>, Option<&MateAlignment>),
        (r1, r2): (&PackedRead2Bit, &PackedRead2Bit),
        (q1, q2): (&[u8], &[u8]),
    ) {
        let mut b1 = [(0u32, 0u8, 0u8); MAX_PACKED_READ_LEN];
        let mut b2 = b1;
        let m2 = m2.filter(|_| !r2.is_unpaired());
        let (cid1, cid2) = (m1.map_or(0, |m| m.chrom_id), m2.map_or(0, |m| m.chrom_id));
        let n1 = m1.map_or(0, |m| self.collect_mate_bases(chroms, m, (r1, q1), &mut b1));
        let n2 = m2.map_or(0, |m| self.collect_mate_bases(chroms, m, (r2, q2), &mut b2));
        let (s1, s2) = (&b1[..n1], &b2[..n2]);
        let find = |s: &[(u32, u8, u8)], pos: u32| {
            let i = s.binary_search_by_key(&pos, |e| e.0).ok()?;
            (cid1 == cid2).then_some((s[i].1, s[i].2))
        };
        let mut run = None;
        for &(pos, b, q) in s1 {
            if let Some(base) = find(s2, pos).map_or(Some(b), |o| mate_consensus((b, q), o)) {
                self.count_base(chroms, (cid1, pos, base), &mut run);
            }
        }
        self.flush_run(cid1, run.take());
        for &(pos, b, _) in s2.iter().filter(|e| find(s1, e.0).is_none()) {
            self.count_base(chroms, (cid2, pos, b), &mut run);
        }
        self.flush_run(cid2, run);
    }
    /// [`Self::observe_pair`] for pairs `0..len` (`get(i)` yields pair `i`), in parallel shards of
    /// 1,024 pairs merged in order; counts are integer sums, so identical to the serial loop.
    pub fn observe_pairs<'a, F>(&mut self, chroms: &[IndexedChrom], len: usize, get: F)
    where
        F: Fn(usize) -> VcfPairObs<'a> + Sync,
    {
        const SHARD: usize = 1_024;
        let shards: Vec<Self> = (0..len.div_ceil(SHARD))
            .into_par_iter()
            .map(|k| {
                let mut s = Self::with_config(&self.cfg);
                for i in k * SHARD..len.min((k + 1) * SHARD) {
                    let (m, r, q) = get(i);
                    s.observe_pair(chroms, m, r, q);
                }
                s
            })
            .collect();
        for s in shards {
            self.merge(s);
        }
    }
    /// Count one HQ base: non-ref into `site_counts`; ref extends the ascending run `(first, last)`.
    fn count_base(
        &mut self,
        chroms: &[IndexedChrom],
        (cid, pos, base): (u8, u32, u8),
        run: &mut Option<(u32, u32)>,
    ) {
        if ref_idx(chroms, (cid, pos)) != Some(usize::from(base)) {
            let mut one = [0; 4];
            one[usize::from(base)] = 1;
            self.site_counts.add((cid, pos), one);
            return;
        }
        match run {
            Some((_, last)) if last.saturating_add(1) == pos => *last = pos,
            _ => {
                let prev = run.replace((pos, pos));
                self.flush_run(cid, prev);
            }
        }
    }
    fn flush_run(&mut self, cid: u8, run: Option<(u32, u32)>) {
        if let Some((first, last)) = run {
            self.ref_deltas.add((cid, first), 1);
            self.ref_deltas.add((cid, last.saturating_add(1)), -1);
        }
    }
    /// Merge another [`ShortReadVcfAccumulator`] shard deterministically into `self`.
    pub fn merge(&mut self, other: Self) {
        for (k, v) in other.target_sites {
            self.target_sites.entry(k).or_insert(v);
        }
        self.site_counts.merge(&other.site_counts);
        self.ref_deltas.merge(&other.ref_deltas);
    }
    /// Finalize accumulated base counts into coordinate-sorted [`ShortVcfRecord`] calls.
    #[must_use]
    pub fn finish(&self, chroms: &[IndexedChrom], cfg: &ShortVcfConfig) -> Vec<ShortVcfRecord> {
        let n_target = self
            .target_sites
            .last_key_value()
            .map_or(0, |(k, _)| usize::from(k.0) + 1);
        let n = n_target
            .max(self.site_counts.n_chroms())
            .max(self.ref_deltas.n_chroms())
            .min(256);
        // Ref depth entering each chromosome: all deltas of the earlier ones (0 unless a run
        // spilled past its last site), exactly as one genome-wide prefix sum.
        let totals: Vec<i64> = (0..n)
            .into_par_iter()
            .map(|c| self.ref_deltas.raw_values(c).map(i64::from).sum())
            .collect();
        let carry: Vec<i64> = totals
            .iter()
            .scan(0i64, |acc, &t| Some(std::mem::replace(acc, *acc + t)))
            .collect();
        let per_chrom: Vec<Vec<ShortVcfRecord>> = (0..n)
            .into_par_iter()
            .map(|c| self.chrom_records(chroms, c, carry[c], cfg))
            .collect();
        per_chrom.concat()
    }
    fn chrom_records(
        &self,
        chroms: &[IndexedChrom],
        cid: usize,
        mut ref_depth: i64,
        cfg: &ShortVcfConfig,
    ) -> Vec<ShortVcfRecord> {
        let c8 = u8::try_from(cid).unwrap_or(u8::MAX);
        let mut sites = self.site_counts.chrom_iter(cid).peekable();
        let mut deltas = self.ref_deltas.chrom_iter(cid).peekable();
        // Only alt or target sites can yield a record (an all-ref site is `0/0`, never emitted).
        let targets = self.target_sites.range((c8, 0)..=(c8, u32::MAX));
        let mut keys: Vec<u32> = targets.map(|(k, _)| k.1).collect();
        keys.extend(self.site_counts.chrom_iter(cid).map(|e| e.0));
        keys.sort_unstable();
        keys.dedup();
        let mut out = Vec::new();
        for pos in keys {
            // ref depth at `pos` = sum of the ref-run deltas at or before it
            while let Some((_, d)) = deltas.next_if(|e| e.0 <= pos) {
                ref_depth += i64::from(d);
            }
            let counts = sites.next_if(|e| e.0 == pos).map_or([0; 4], |e| e.1);
            out.extend(self.record_at(chroms, (c8, pos), (counts, ref_depth), cfg));
        }
        out
    }
    fn record_at(
        &self,
        chroms: &[IndexedChrom],
        key: (u8, u32),
        (mut counts, ref_depth): ([u32; 4], i64),
        cfg: &ShortVcfConfig,
    ) -> Option<ShortVcfRecord> {
        if let Some(i) = ref_idx(chroms, key) {
            counts[i] = u32::try_from(ref_depth).unwrap_or(u32::MAX);
        }
        match self.target_sites.get(&key) {
            Some(&alleles) => Some(target_record(key, alleles, counts, cfg)),
            None => build_denovo_record(chroms, key, counts, cfg),
        }
    }
    fn collect_mate_bases(
        &self,
        chroms: &[IndexedChrom],
        mate: &MateAlignment,
        (read, qual): (&PackedRead2Bit, &[u8]),
        out: &mut [(u32, u8, u8); MAX_PACKED_READ_LEN],
    ) -> usize {
        let read_len = usize::from(read.len).min(MAX_PACKED_READ_LEN);
        let Some(chr) = chroms.get(usize::from(mate.chrom_id)) else {
            return 0;
        };
        if mate.mapq() < self.cfg.min_mapq || read_len == 0 || mate.span_cnt == 0 {
            return 0;
        }
        let oriented = if mate.is_rc { read.revcomp() } else { *read };
        let spans = mate.spans_slice();
        let mut r_pos = usize::from(mate.r_start).min(read_len);
        let r_end = usize::from(mate.r_end_u16()).min(read_len);
        let ((indels, n_ind), mut ind_idx, mut count) = (mate.indels_u16(), 0usize, 0usize);
        for (s_idx, sp) in spans.iter().enumerate() {
            let mut g_pos = sp.start;
            while g_pos < sp.end && r_pos < r_end && count < MAX_PACKED_READ_LEN {
                if ind_idx < n_ind && r_pos == usize::from(indels[ind_idx].0) {
                    let delta = indels[ind_idx].1;
                    let len = u32::from(delta.unsigned_abs());
                    ind_idx += 1;
                    if delta < 0 {
                        r_pos = (r_pos + len as usize).min(r_end);
                    } else {
                        g_pos = g_pos.saturating_add(len).min(sp.end);
                    }
                    continue;
                }
                let near_sj =
                    is_near_sj(mate, (s_idx, spans.len(), *sp), g_pos, self.cfg.sj_margin);
                let r_ctx = (r_pos, read_len, mate.is_rc);
                if (g_pos as usize) < chr.ref_seq.len()
                    && !near_sj
                    && let Some((b, q)) =
                        extract_hq_base(&oriented, qual, r_ctx, self.cfg.min_base_qual)
                {
                    (out[count], count) = ((g_pos, b, q), count + 1);
                }
                (r_pos, g_pos) = (r_pos + 1, g_pos + 1);
            }
        }
        count
    }
}
#[inline]
fn is_near_sj(
    mate: &MateAlignment,
    (s_idx, n_spans, sp): (usize, usize, AlignedSpan),
    g_pos: u32,
    margin: u32,
) -> bool {
    margin > 0
        && (n_spans > 1 || mate.junc_cnt > 0)
        && ((s_idx > 0 && g_pos < sp.start.saturating_add(margin))
            || (s_idx + 1 < n_spans && g_pos.saturating_add(margin) > sp.end)
            || mate.junctions_slice().iter().any(|j| {
                g_pos.abs_diff(j.donor_pos) < margin || g_pos.abs_diff(j.acceptor_pos) < margin
            }))
}
#[inline]
#[expect(clippy::cast_possible_truncation, reason = "2-bit base index in 0..4")]
fn extract_hq_base(
    oriented: &PackedRead2Bit,
    qual: &[u8],
    (r_pos, read_len, is_rc): (usize, usize, bool),
    min_base_qual: u8,
) -> Option<(u8, u8)> {
    let (w, b) = (r_pos >> 6, r_pos & 63);
    if ((oriented.n_mask[w] >> b) & 1) != 0 {
        return None;
    }
    let phred = if qual.len() == read_len {
        let q = qual[if is_rc { read_len - 1 - r_pos } else { r_pos }];
        if q >= 33 { q - 33 } else { q }
    } else if ((oriented.hq_mask[w] >> b) & 1) != 0 {
        37
    } else {
        0
    };
    let bits = (((oriented.seq_hi[w] >> b) & 1) << 1) | ((oriented.seq_lo[w] >> b) & 1);
    (phred >= min_base_qual).then_some((bits as u8, phred))
}
/// One call per molecule where mates overlap: agreeing bases count once; on disagreement the mate
/// at least `10` Phred higher wins (>= 90% posterior that it is the correct one), else no call.
fn mate_consensus((b1, q1): (u8, u8), (b2, q2): (u8, u8)) -> Option<u8> {
    (b1 == b2 || q1 >= q2.saturating_add(10))
        .then_some(b1)
        .or_else(|| (q2 >= q1.saturating_add(10)).then_some(b2))
}
#[inline]
fn ref_idx(chroms: &[IndexedChrom], (cid, pos): (u8, u32)) -> Option<usize> {
    base_to_idx(*chroms.get(usize::from(cid))?.ref_seq.get(pos as usize)?)
}
fn target_record(
    (cid, pos): (u8, u32),
    (rb, ab): (u8, u8),
    counts: [u32; 4],
    cfg: &ShortVcfConfig,
) -> ShortVcfRecord {
    let rc = base_to_idx(rb).map_or(0, |i| counts[i]);
    let ac = base_to_idx(ab).map_or(0, |i| counts[i]);
    let dp: u32 = counts.iter().sum();
    let (gt, gq, pl) = if dp < cfg.min_depth || rc + ac == 0 {
        (Missing, 0, [0, 0, 0])
    } else {
        compute_diploid_genotype_likelihoods(rc, ac)
    };
    ShortVcfRecord::new((cid, pos, rb, ab), (rc, ac, dp), (gt, gq, pl), true)
}
fn build_denovo_record(
    chroms: &[IndexedChrom],
    (chrom_id, pos_0b): (u8, u32),
    counts: [u32; 4],
    cfg: &ShortVcfConfig,
) -> Option<ShortVcfRecord> {
    let depth: u32 = counts.iter().sum();
    if depth < cfg.min_depth {
        return None;
    }
    let raw_ref = *chroms
        .get(usize::from(chrom_id))?
        .ref_seq
        .get(pos_0b as usize)?;
    let ref_idx = base_to_idx(raw_ref)?;
    let (alt_idx, alt_count) = (0..4usize)
        .filter(|&i| i != ref_idx)
        .map(|i| (i, counts[i]))
        .max_by_key(|&(_, c)| c)?;
    let ref_count = counts[ref_idx];
    let (gt, gq, pl) = compute_diploid_genotype_likelihoods(ref_count, alt_count);
    if alt_count < cfg.min_alt_count || !matches!(gt, Het | HomAlt) || gq < cfg.min_gq {
        return None;
    }
    let loc = (chrom_id, pos_0b, b"ACGT"[ref_idx], b"ACGT"[alt_idx]);
    Some(ShortVcfRecord::new(
        loc,
        (ref_count, alt_count, depth),
        (gt, gq, pl),
        false,
    ))
}
const VCF_HEADER_BODY: &str = concat!(
    "##FILTER=<ID=PASS,Description=\"All filters passed\">\n",
    "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Informative read depth\">\n",
    "##INFO=<ID=AF,Number=A,Type=Float,Description=\"Observed alternate allele fraction\">\n",
    "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n",
    "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Sample informative read depth\">\n",
    "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths (ref,alt)\">\n",
    "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Phred-scaled Genotype Quality\">\n",
    "##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"Normalized Phred-scaled likelihoods for genotypes (0/0,0/1,1/1)\">\n",
);
/// Format coordinate-sorted [`ShortVcfRecord`] calls as a standards-compliant `VCFv4.2` document.
#[must_use]
pub fn format_short_read_vcf(
    records: &[ShortVcfRecord],
    contigs: &[(String, usize)],
    sample_name: &str,
) -> String {
    let sample = if sample_name.trim().is_empty() {
        "SAMPLE"
    } else {
        sample_name.trim()
    };
    let mut s = String::with_capacity(records.len() * 80 + 768);
    s.push_str("##fileformat=VCFv4.2\n##source=PULSAR\n");
    for (name, len) in contigs {
        if *len > 0 {
            let _ = writeln!(s, "##contig=<ID={name},length={len}>");
        } else {
            let _ = writeln!(s, "##contig=<ID={name}>");
        }
    }
    let _ = writeln!(
        s,
        "{VCF_HEADER_BODY}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}"
    );
    for r in records {
        let cname = contigs
            .get(usize::from(r.chrom_id))
            .map_or("unknown", |(n, _)| n.as_str());
        let ref_c = char::from(r.ref_base.to_ascii_uppercase());
        let alt_c = char::from(r.alt_base.to_ascii_uppercase());
        let qual = r.pl[0].min(99);
        let (gt_str, [p0, p1, p2], pos_1b) = (r.gt.as_vcf_str(), r.pl, r.pos_0b + 1);
        let _ = writeln!(
            s,
            "{cname}\t{pos_1b}\t.\t{ref_c}\t{alt_c}\t{qual}\tPASS\tDP={};AF={:.4}\tGT:DP:AD:GQ:PL\t{gt_str}:{}:{},{}:{}:{p0},{p1},{p2}",
            r.depth, r.af, r.depth, r.ref_count, r.alt_count, r.gq,
        );
    }
    s
}
/// Categorical degree of relatedness inferred from `KING-robust` kinship coefficient $\hat{\phi}_{ij}$.
#[derive(Debug, Copy, Clone, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum KinshipRelation {
    DuplicateOrMonozygotic = 0,
    FirstDegree = 1,
    SecondDegree = 2,
    ThirdDegree = 3,
    Unrelated = 4,
}
impl KinshipRelation {
    /// Classify a `KING-robust` kinship coefficient $\hat{\phi}$ using standard Manichaikul et al. (2010) cutoffs.
    #[must_use]
    pub fn from_kinship(phi: f64) -> Self {
        match () {
            () if phi >= 0.354 => Self::DuplicateOrMonozygotic,
            () if phi >= 0.177 => Self::FirstDegree,
            () if phi >= 0.0884 => Self::SecondDegree,
            () if phi >= 0.0442 => Self::ThirdDegree,
            () => Self::Unrelated,
        }
    }
    /// Standard TSV string label for `--out-kinship`.
    #[must_use]
    pub const fn as_str(self) -> &'static str {
        KINSHIP_LABELS[self as usize]
    }
}
/// Pairwise `KING-robust` cohort kinship and `IBS0` relatedness summary between two samples.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct KingKinshipPair {
    pub sample_a: String,
    pub sample_b: String,
    pub shared_sites: u32,
    pub n_het_a: u32,
    pub n_het_b: u32,
    pub n_both_het: u32,
    pub n_ibs0: u32,
    pub ibs0_rate: f64,
    pub kinship: f64,
    pub relation: KinshipRelation,
}
type SiteKey = (u8, u32, u8, u8);
fn index_called_sites(records: &[ShortVcfRecord], min_depth: u32) -> Vec<(SiteKey, GenotypeCall)> {
    let mut sites: Vec<(SiteKey, GenotypeCall)> = records
        .iter()
        .filter(|r| r.is_target_site && r.depth >= min_depth && r.gt.is_called())
        .map(|r| {
            let (rb, ab) = (
                r.ref_base.to_ascii_uppercase(),
                r.alt_base.to_ascii_uppercase(),
            );
            ((r.chrom_id, r.pos_0b, rb, ab), r.gt)
        })
        .collect();
    sites.sort_unstable_by_key(|&(k, _)| k);
    sites.dedup_by_key(|&mut (k, _)| k);
    sites
}
fn compute_pair_kinship(
    name_a: &str,
    sites_a: &[(SiteKey, GenotypeCall)],
    name_b: &str,
    sites_b: &[(SiteKey, GenotypeCall)],
) -> KingKinshipPair {
    let (mut ia, mut ib) = (0usize, 0usize);
    let (mut shared, mut het_a, mut het_b, mut both_het, mut ibs0) = (0u32, 0u32, 0u32, 0u32, 0u32);
    while ia < sites_a.len() && ib < sites_b.len() {
        let ((ka, ga), (kb, gb)) = (sites_a[ia], sites_b[ib]);
        match ka.cmp(&kb) {
            core::cmp::Ordering::Less => ia += 1,
            core::cmp::Ordering::Greater => ib += 1,
            core::cmp::Ordering::Equal => {
                let (a_het, b_het) = (ga == Het, gb == Het);
                let opp = (ga == HomRef && gb == HomAlt) || (ga == HomAlt && gb == HomRef);
                shared += 1;
                (het_a, het_b) = (het_a + u32::from(a_het), het_b + u32::from(b_het));
                (both_het, ibs0) = (both_het + u32::from(a_het && b_het), ibs0 + u32::from(opp));
                (ia, ib) = (ia + 1, ib + 1);
            }
        }
    }
    let denom = het_a.saturating_add(het_b);
    let kinship = if denom > 0 {
        (f64::from(both_het) - 2.0 * f64::from(ibs0)) / f64::from(denom)
    } else {
        0.0
    };
    let ibs0_rate = if shared > 0 {
        f64::from(ibs0) / f64::from(shared)
    } else {
        0.0
    };
    KingKinshipPair {
        sample_a: name_a.to_owned(),
        sample_b: name_b.to_owned(),
        shared_sites: shared,
        n_het_a: het_a,
        n_het_b: het_b,
        n_both_het: both_het,
        n_ibs0: ibs0,
        ibs0_rate,
        kinship,
        relation: KinshipRelation::from_kinship(kinship),
    }
}
/// Compute pairwise Manichaikul et al. (*Bioinformatics* 2010) `KING-robust` kinship across a cohort.
#[must_use]
pub fn compute_king_kinship(
    samples: &[(String, Vec<ShortVcfRecord>)],
    min_depth: u32,
) -> Vec<KingKinshipPair> {
    let indexed: Vec<(&str, Vec<(SiteKey, GenotypeCall)>)> = samples
        .iter()
        .map(|(name, recs)| (name.as_str(), index_called_sites(recs, min_depth)))
        .collect();
    let mut pairs = Vec::with_capacity((samples.len().saturating_sub(1) * samples.len()) >> 1);
    for i in 0..indexed.len() {
        for j in (i + 1)..indexed.len() {
            let (na, sa) = (indexed[i].0, &indexed[i].1);
            pairs.push(compute_pair_kinship(na, sa, indexed[j].0, &indexed[j].1));
        }
    }
    pairs
}
/// Format pairwise `KING-robust` cohort kinship results as a tab-separated table.
#[must_use]
pub fn format_kinship_tsv(pairs: &[KingKinshipPair]) -> String {
    let mut out = String::with_capacity(pairs.len() * 80 + 96);
    out.push_str("sample_a\tsample_b\tshared_sites\tn_het_a\tn_het_b\tn_both_het\tn_ibs0\tibs0_rate\tkinship\trelation\n");
    for p in pairs {
        let (sa, sb, rel) = (&p.sample_a, &p.sample_b, p.relation.as_str());
        let (sh, ha, hb, bh, ib) = (p.shared_sites, p.n_het_a, p.n_het_b, p.n_both_het, p.n_ibs0);
        let _ = writeln!(
            out,
            "{sa}\t{sb}\t{sh}\t{ha}\t{hb}\t{bh}\t{ib}\t{:.6}\t{:.6}\t{rel}",
            p.ibs0_rate, p.kinship
        );
    }
    out
}
#[cfg(test)]
#[path = "short_vcf_tests.rs"]
mod tests;

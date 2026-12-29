//! Native inline short-read VCF 4.2 genotyper (`--out-vcf`).
use crate::aligner::{IndexSnp, IndexedChrom, MateAlignment};
use crate::pos_sums::PosSums;
use crate::seq::{MAX_PACKED_READ_LEN, PackedRead2Bit};
use crate::short_vcf_genotype::build_indel_site;
pub(crate) use crate::short_vcf_indel::extract_hq_base;
use crate::short_vcf_indel::{
    CLIP_END_MARGIN, CLIP_END_MIN_CLIP, MateIndels, SrIndelKey, extract_mate_indels,
    filter_indel_shadow_snvs, flag_chrom_rna_editing, flag_clipped_end_snvs, is_near_sj,
    record_pair_indels,
};
use crate::short_vcf_span::{
    Carriers, MateEvidence, SpanDelta, SpanningDepth, TrustedSpans, indel_ref_depth,
};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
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
    /// `0/2`, `1/2` and `2/2` over the record's [`ShortVcfRecord::second_alt`].
    HetAlt2 = 4,
    HetAlts = 5,
    HomAlt2 = 6,
}
use GenotypeCall::Missing;
impl GenotypeCall {
    /// Standard VCF `GT` string representation (`"0/0"`, `"0/1"`, `"1/2"`, `"./."`, ...).
    #[must_use]
    pub const fn as_vcf_str(self) -> &'static str {
        ["0/0", "0/1", "1/1", "./.", "0/2", "1/2", "2/2"][self as usize]
    }
    /// Return `true` iff this genotype call is non-missing.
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
    /// Full REF/ALT alleles for indels (`#380`); empty for SNVs (which use `ref_base`/`alt_base`).
    #[serde(default)]
    pub ref_allele: Vec<u8>,
    #[serde(default)]
    pub alt_allele: Vec<u8>,
    /// Non-destructive `FILTER=RNA_EDIT` annotation (`#382`).
    #[serde(default)]
    pub is_rna_edit: bool,
    /// `FILTER=LowGQ`: an ALT is certain, the genotype is not (`GQ` below `min_gq`).
    #[serde(default)]
    pub is_low_gq: bool,
    /// The second ALT of a multi-allelic record.
    #[serde(default)]
    pub second_alt: Option<Box<SecondAlt>>,
}
impl ShortVcfRecord {
    #[must_use]
    pub(crate) fn new(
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
            ref_allele: Vec::new(),
            alt_allele: Vec::new(),
            is_rna_edit: false,
            is_low_gq: false,
            second_alt: None,
        }
    }
}
#[inline]
fn base_to_idx(b: u8) -> Option<usize> {
    b"ACGT".iter().position(|&c| c == b.to_ascii_uppercase())
}
/// `(pos, 2-bit base, Phred)` observations of one mate.
type MateBases<'a> = &'a [(u32, u8, u8)];
/// `(indel-end bounds, soft-clip-end bounds)` of one mate.
type MateBounds = ((u32, u32), (u32, Option<u32>));
/// One pair for [`ShortReadVcfAccumulator::observe_pairs`]: `(m1, m2)`, `(r1, r2)`, `(q1, q2)`.
pub type VcfPairObs<'a> = (
    (Option<&'a MateAlignment>, Option<&'a MateAlignment>),
    (&'a PackedRead2Bit, &'a PackedRead2Bit),
    (&'a [u8], &'a [u8]),
);
/// Streaming short-read allele accumulator supporting target SNP panels and de novo SNV discovery.
#[derive(Debug, Default, Clone)]
pub struct ShortReadVcfAccumulator {
    /// Per chromosome, ascending: `(pos, REF, ALT)` of the target sites.
    target_sites: Vec<Vec<(u32, u8, u8)>>,
    /// Also emit target sites without a read (a uniform panel across samples).
    uncovered_targets: bool,
    /// HQ counts of non-reference bases only (ref slot stays `0`), so size tracks alt sites, not covered bp.
    site_counts: PosSums<[u32; 4]>,
    /// Subset of `site_counts` from indel-explaining read ends (`#406`), subtracted only near called indels.
    end_site_counts: PosSums<[u32; 4]>,
    /// Subset of `site_counts` within [`CLIP_END_MARGIN`] of a `>= CLIP_END_MIN_CLIP` soft clip (`#407`).
    clip_end_counts: PosSums<[u32; 4]>,
    /// Ref-matching HQ base depth as `+1`/`-1` run-boundary deltas; prefix sums give the ref count.
    ref_deltas: PosSums<i32>,
    /// Fragments that can tell REF from an indel, by position (see [`crate::short_vcf_span`]).
    span_deltas: PosSums<SpanDelta>,
    /// Left-normalized CIGAR indels (`#380`).
    indel_counts: BTreeMap<SrIndelKey, Carriers>,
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
            cfg: *cfg,
            ..Self::default()
        }
    }
    /// Construct an accumulator pre-registering target panel `snps` for uniform cohort genotyping.
    #[must_use]
    pub fn from_target_snps(chroms: &[IndexedChrom], snps: &[IndexSnp]) -> Self {
        let mut acc = Self::new();
        acc.target_sites = vec![Vec::new(); chroms.len()];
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
                acc.target_sites[cid].push((snp.pos_0b, rb, ab));
            }
        }
        acc.target_sites.iter_mut().for_each(sort_targets);
        acc
    }
    /// Emit every target site, a `./.` record with `DP=0` where no read covers it. Cohort tools that
    /// need the same sites in every sample use this; by default uncovered targets are left out.
    #[must_use]
    pub const fn with_uncovered_targets(mut self) -> Self {
        self.uncovered_targets = true;
        self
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
        let mut indels: [MateIndels; 2] = Default::default();
        let n1 = m1.map_or(0, |m| {
            self.collect_mate_bases(chroms, m, (r1, q1), (&mut b1, &mut indels[0]))
        });
        let n2 = m2.map_or(0, |m| {
            self.collect_mate_bases(chroms, m, (r2, q2), (&mut b2, &mut indels[1]))
        });
        let (s1, s2) = (&b1[..n1], &b2[..n2]);
        let (chr1, chr2) = (chroms.get(usize::from(cid1)), chroms.get(usize::from(cid2)));
        let ref1 = chr1.map_or(&[][..], |c| c.ref_seq.as_slice());
        let ref2 = chr2.map_or(&[][..], |c| c.ref_seq.as_slice());
        let evidence = |mate, bases, indels, chr| MateEvidence {
            mate,
            bases,
            indels,
            chr,
        };
        let tails = self.count_indel_evidence([
            evidence(m1, s1, &indels[0], chr1),
            evidence(m2, s2, &indels[1], chr2),
        ]);
        let bounds = [
            (tails[0], indels[0].clip_ends),
            (tails[1], indels[1].clip_ends),
        ];
        let overlap = cid1 == cid2
            && !s1.is_empty()
            && !s2.is_empty()
            && s1[0].0 <= s2[n2 - 1].0
            && s2[0].0 <= s1[n1 - 1].0;
        if overlap {
            self.count_overlap_bases(cid1, ref1, [s1, s2], bounds);
        } else {
            self.count_mate_bases(cid1, ref1, s1, bounds[0]);
            self.count_mate_bases(cid2, ref2, s2, bounds[1]);
        }
    }
    fn count_overlap_bases(
        &mut self,
        cid: u8,
        ref_seq: &[u8],
        [s1, s2]: [MateBases<'_>; 2],
        bounds: [MateBounds; 2],
    ) {
        let flags_of = |(t, c): MateBounds, p: u32| {
            (p < t.0 || p >= t.1, p < c.0 || c.1.is_some_and(|h| p >= h))
        };
        let (mut i, mut j, mut run) = (0usize, 0usize, None);
        while i < s1.len() || j < s2.len() {
            if j == s2.len() || (i < s1.len() && s1[i].0 < s2[j].0) {
                let p = s1[i].0;
                self.count_base_ref(cid, ref_seq, (p, s1[i].1, flags_of(bounds[0], p)), &mut run);
                i += 1;
            } else if i == s1.len() || s2[j].0 < s1[i].0 {
                let p = s2[j].0;
                self.count_base_ref(cid, ref_seq, (p, s2[j].1, flags_of(bounds[1], p)), &mut run);
                j += 1;
            } else {
                let p = s1[i].0;
                if let Some(base) = mate_consensus((s1[i].1, s1[i].2), (s2[j].1, s2[j].2)) {
                    let flags = if s1[i].1 == s2[j].1 {
                        let (f1, f2) = (flags_of(bounds[0], p), flags_of(bounds[1], p));
                        (f1.0 && f2.0, f1.1 && f2.1)
                    } else {
                        flags_of(bounds[usize::from(s1[i].1 != base)], p)
                    };
                    self.count_base_ref(cid, ref_seq, (p, base, flags), &mut run);
                }
                (i, j) = (i + 1, j + 1);
            }
        }
        self.flush_run(cid, run);
    }
    /// Count the fragment's indels, and where it can tell REF from one.
    fn count_indel_evidence(&mut self, mates: [MateEvidence<'_>; 2]) -> [(u32, u32); 2] {
        let (spans, tails) = TrustedSpans::of_pair(mates);
        for (cid, f) in &spans {
            f.add_to(*cid, &mut self.span_deltas);
        }
        record_pair_indels(&mut self.indel_counts, &mates, &spans);
        tails
    }
    fn count_mate_bases(
        &mut self,
        cid: u8,
        ref_seq: &[u8],
        bases: MateBases<'_>,
        (tail, clip): MateBounds,
    ) {
        let mut run = None;
        for &(p, b, _) in bases {
            let flags = (
                p < tail.0 || p >= tail.1,
                p < clip.0 || clip.1.is_some_and(|h| p >= h),
            );
            self.count_base_ref(cid, ref_seq, (p, b, flags), &mut run);
        }
        self.flush_run(cid, run);
    }
    /// [`Self::observe_pair`] for pairs `0..len` (`get(i)` yields pair `i`), in parallel shards of
    /// 1,024 pairs merged in order; counts are integer sums, so identical to the serial loop.
    pub fn observe_pairs<'a, F>(&mut self, chroms: &[IndexedChrom], len: usize, get: F)
    where
        F: Fn(usize) -> VcfPairObs<'a> + Sync,
    {
        for s in self.observe_shards(chroms, len, get) {
            self.merge(s);
        }
    }
    /// The shards of [`Self::observe_pairs`] (empty accumulators with `self`'s config), for the
    /// caller to [`Self::merge`] in order, e.g. while it observes the next batch.
    #[must_use]
    pub fn observe_shards<'a, F>(&self, chroms: &[IndexedChrom], len: usize, get: F) -> Vec<Self>
    where
        F: Fn(usize) -> VcfPairObs<'a> + Sync,
    {
        const SHARD: usize = 1_024;
        (0..len.div_ceil(SHARD))
            .into_par_iter()
            .map(|k| {
                let mut s = Self::with_config(&self.cfg);
                for i in k * SHARD..len.min((k + 1) * SHARD) {
                    let (m, r, q) = get(i);
                    s.observe_pair(chroms, m, r, q);
                }
                s
            })
            .collect()
    }
    /// Count one HQ base against a pre-fetched `ref_seq`: non-ref into `site_counts`; ref extends
    /// the ascending run `(first, last)`.
    #[inline]
    fn count_base_ref(
        &mut self,
        cid: u8,
        ref_seq: &[u8],
        (pos, base, (is_end, is_clip)): (u32, u8, (bool, bool)),
        run: &mut Option<(u32, u32)>,
    ) {
        const BASES: [u8; 4] = *b"ACGT";
        let is_ref = ref_seq
            .get(pos as usize)
            .is_some_and(|&rb| rb.to_ascii_uppercase() == BASES[usize::from(base)]);
        if !is_ref {
            let mut one = [0; 4];
            one[usize::from(base)] = 1;
            self.site_counts.add((cid, pos), one);
            if is_end {
                self.end_site_counts.add((cid, pos), one);
            }
            if is_clip {
                self.clip_end_counts.add((cid, pos), one);
            }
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
    /// The filtering thresholds this accumulator counts with.
    #[must_use]
    pub const fn config(&self) -> &ShortVcfConfig {
        &self.cfg
    }
    /// Merge another [`ShortReadVcfAccumulator`] shard deterministically into `self`.
    pub fn merge(&mut self, other: Self) {
        for (cid, more) in other.target_sites.into_iter().enumerate() {
            if !more.is_empty() {
                self.target_sites
                    .resize(self.target_sites.len().max(cid + 1), Vec::new());
                self.target_sites[cid].extend(more);
                sort_targets(&mut self.target_sites[cid]);
            }
        }
        self.site_counts.merge(&other.site_counts);
        self.end_site_counts.merge(&other.end_site_counts);
        self.clip_end_counts.merge(&other.clip_end_counts);
        self.ref_deltas.merge(&other.ref_deltas);
        self.span_deltas.merge(&other.span_deltas);
        other
            .indel_counts
            .into_iter()
            .for_each(|(k, c)| self.indel_counts.entry(k).or_default().merge(c));
    }
    /// Finalize accumulated base counts into coordinate-sorted [`ShortVcfRecord`] calls.
    #[must_use]
    pub fn finish(&self, chroms: &[IndexedChrom], cfg: &ShortVcfConfig) -> Vec<ShortVcfRecord> {
        let mut out = Vec::new();
        let Ok(()) = self.finish_chroms(chroms, cfg, |recs| {
            out.extend(recs);
            Ok::<(), core::convert::Infallible>(())
        });
        out
    }
    /// [`Self::finish`], handing each chromosome's records to `sink` in order, so that only a few
    /// chromosomes are held in memory.
    ///
    /// # Errors
    /// Returns the first error of `sink`.
    pub fn finish_chroms<E>(
        &self,
        chroms: &[IndexedChrom],
        cfg: &ShortVcfConfig,
        mut sink: impl FnMut(Vec<ShortVcfRecord>) -> Result<(), E>,
    ) -> Result<(), E> {
        /// Chromosomes genotyped in parallel; a constant bounds memory on many-core machines.
        const BATCH: usize = 4;
        let n_ind = self
            .indel_counts
            .last_key_value()
            .map_or(0, |(k, _)| usize::from(k.0) + 1);
        let n = n_ind
            .max(self.target_sites.len())
            .max(self.site_counts.n_chroms())
            .max(self.ref_deltas.n_chroms());
        // A ref run's `+1`/`-1` share one chromosome, so each chromosome starts at ref depth 0
        // and chromosomes finish independently.
        for lo in (0..n).step_by(BATCH) {
            let per_chrom: Vec<Vec<ShortVcfRecord>> = (lo..n.min(lo + BATCH))
                .into_par_iter()
                .map(|c| self.chrom_records(chroms, c, cfg))
                .collect();
            per_chrom.into_iter().try_for_each(&mut sink)?;
        }
        Ok(())
    }
    fn chrom_records(
        &self,
        chroms: &[IndexedChrom],
        cid: usize,
        cfg: &ShortVcfConfig,
    ) -> Vec<ShortVcfRecord> {
        let Ok(c8) = u8::try_from(cid) else {
            return Vec::new();
        };
        let mut sites = self.site_counts.chrom_iter(cid).peekable();
        let mut deltas = self.ref_deltas.chrom_iter(cid).peekable();
        // Only alt or target sites can yield a record (an all-ref site is `0/0`, never emitted).
        let targets = self.target_sites.get(cid).map_or(&[][..], Vec::as_slice);
        let mut targets = targets.iter().peekable();
        let lo_ind = (c8, 0, Vec::new(), Vec::new());
        let hi_ind = (c8, u32::MAX, vec![u8::MAX], vec![u8::MAX]);
        let mut indels = self.indel_counts.range(lo_ind..=hi_ind).peekable();
        let mut spanning = SpanningDepth::new(self.span_deltas.chrom_iter(cid));
        let (mut out, mut ref_depth) = (Vec::new(), 0i64);
        while let Some(pos) = [
            sites.peek().map(|s| s.0),
            targets.peek().map(|t| t.0),
            indels.peek().map(|(k, _)| k.1),
        ]
        .into_iter()
        .flatten()
        .min()
        {
            let target = targets.next_if(|t| t.0 == pos).map(|&(_, r, a)| (r, a));
            while let Some((_, d)) = deltas.next_if(|e| e.0 <= pos) {
                ref_depth += i64::from(d);
            }
            let counts = sites.next_if(|e| e.0 == pos).map_or([0; 4], |e| e.1);
            out.extend(self.record_at(chroms, ((c8, pos), target), (counts, ref_depth), cfg));
            let mut keys = Vec::new();
            while let Some((k, carriers)) = indels.next_if(|(k, _)| k.1 == pos) {
                keys.push((k, carriers));
            }
            if !keys.is_empty() {
                keys.sort_by_key(|(_, c)| core::cmp::Reverse(c.fragments)); // stable: key order on ties
                let seq = chroms.get(cid).map_or(&[][..], |c| c.ref_seq.as_slice());
                let coverage = ref_depth + counts.iter().copied().map(i64::from).sum::<i64>();
                let ref_c = indel_ref_depth(&mut spanning, seq, &keys);
                out.extend(build_indel_site(&keys, ref_c, (seq, coverage), cfg));
            }
        }
        self.post_filter_chrom(chroms, (cid, c8), &mut out, cfg);
        out
    }
    fn post_filter_chrom(
        &self,
        chroms: &[IndexedChrom],
        (cid, c8): (usize, u8),
        out: &mut Vec<ShortVcfRecord>,
        cfg: &ShortVcfConfig,
    ) {
        filter_indel_shadow_snvs(
            chroms,
            cid,
            (
                self.end_site_counts.chrom_iter(cid).peekable(),
                self.site_counts.chrom_iter(cid).peekable(),
            ),
            out,
            |pos, mut counts, ref_count| {
                if let Some(i) = ref_idx(chroms, (c8, pos)) {
                    counts[i] = ref_count;
                }
                build_denovo_record(chroms, (c8, pos), counts, cfg)
            },
        );
        if let Some(chr) = chroms.get(cid) {
            flag_chrom_rna_editing(chr, out);
        }
        flag_clipped_end_snvs(self.clip_end_counts.chrom_iter(cid).peekable(), out, cfg);
    }
    fn record_at(
        &self,
        chroms: &[IndexedChrom],
        (key, target): ((u8, u32), Option<(u8, u8)>),
        (mut counts, ref_depth): ([u32; 4], i64),
        cfg: &ShortVcfConfig,
    ) -> Option<ShortVcfRecord> {
        if let Some(i) = ref_idx(chroms, key) {
            counts[i] = u32::try_from(ref_depth).unwrap_or(u32::MAX);
        }
        let Some(alleles) = target else {
            return build_denovo_record(chroms, key, counts, cfg);
        };
        (self.uncovered_targets || counts != [0; 4])
            .then(|| target_record(key, alleles, counts, cfg))
    }
    fn collect_mate_bases(
        &self,
        chroms: &[IndexedChrom],
        mate: &MateAlignment,
        (read, qual): (&PackedRead2Bit, &[u8]),
        (out, indels_out): (&mut [(u32, u8, u8); MAX_PACKED_READ_LEN], &mut MateIndels),
    ) -> usize {
        let read_len = usize::from(read.len).min(MAX_PACKED_READ_LEN);
        let Some(chr) = chroms.get(usize::from(mate.chrom_id)) else {
            return 0;
        };
        if mate.mapq() < self.cfg.min_mapq || read_len == 0 || mate.span_cnt == 0 {
            return 0;
        }
        let oriented = if mate.is_rc { read.revcomp() } else { *read };
        extract_mate_indels(chr, mate, (&oriented, qual), &self.cfg, indels_out);
        let spans = mate.spans_slice();
        let r_start = usize::from(mate.r_start).min(read_len);
        let mut r_pos = r_start;
        let r_end = usize::from(mate.r_end_u16()).min(read_len);
        let (clip_l, clip_r) = (
            r_start >= CLIP_END_MIN_CLIP,
            read_len.saturating_sub(r_end) >= CLIP_END_MIN_CLIP,
        );
        let ((indels, n_ind), mut ind_idx, mut count) = (mate.indels_u16(), 0usize, 0usize);
        for (s_idx, sp) in spans.iter().enumerate() {
            let mut g_pos = sp.start;
            while g_pos < sp.end && r_pos < r_end && count < MAX_PACKED_READ_LEN {
                while ind_idx < n_ind && usize::from(indels[ind_idx].0) < r_pos {
                    ind_idx += 1;
                }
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
                    if clip_l && r_pos < r_start + CLIP_END_MARGIN {
                        indels_out.clip_ends.0 = g_pos.saturating_add(1);
                    }
                    if clip_r
                        && r_pos + CLIP_END_MARGIN >= r_end
                        && indels_out.clip_ends.1.is_none()
                    {
                        indels_out.clip_ends.1 = Some(g_pos);
                    }
                    (out[count], count) = ((g_pos, b, q), count + 1);
                }
                (r_pos, g_pos) = (r_pos + 1, g_pos + 1);
            }
        }
        count
    }
}
/// One call per molecule where mates overlap: agreeing bases count once; on disagreement the mate
/// at least `10` Phred higher wins (>= 90% posterior that it is the correct one), else no call.
pub(crate) fn mate_consensus((b1, q1): (u8, u8), (b2, q2): (u8, u8)) -> Option<u8> {
    (b1 == b2 || q1 >= q2.saturating_add(10))
        .then_some(b1)
        .or_else(|| (q2 >= q1.saturating_add(10)).then_some(b2))
}
#[inline]
fn ref_idx(chroms: &[IndexedChrom], (cid, pos): (u8, u32)) -> Option<usize> {
    base_to_idx(*chroms.get(usize::from(cid))?.ref_seq.get(pos as usize)?)
}
/// Ascending by position; of several ALTs at one site the first registered is kept.
fn sort_targets(sites: &mut Vec<(u32, u8, u8)>) {
    sites.sort_by_key(|t| t.0); // stable
    sites.dedup_by_key(|t| t.0);
    sites.shrink_to_fit();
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
    let mut rec = ShortVcfRecord::new((cid, pos, rb, ab), (rc, ac, dp), (gt, gq, pl), true);
    let other = (0..4).filter(|&i| ![rb, ab].contains(&b"ACGT"[i]));
    if let Some(i) = other.max_by_key(|&i| counts[i])
        && dp >= cfg.min_depth
    {
        rec.consider_second_alt(vec![b"ACGT"[i]], counts[i], cfg);
    }
    rec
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
    let mut alts: Vec<usize> = (0..4).filter(|&i| i != ref_idx).collect();
    alts.sort_by_key(|&i| core::cmp::Reverse((counts[i], i)));
    let (alt_idx, second) = (alts[0], alts[1]);
    let (ref_count, alt_count) = (counts[ref_idx], counts[alt_idx]);
    let (gt, gq, pl) = compute_diploid_genotype_likelihoods(ref_count, alt_count);
    let loc = (chrom_id, pos_0b, b"ACGT"[ref_idx], b"ACGT"[alt_idx]);
    let ad = (ref_count, alt_count, depth);
    let mut rec = ShortVcfRecord::new(loc, ad, (gt, gq, pl), false);
    rec.consider_second_alt(vec![b"ACGT"[second]], counts[second], cfg);
    rec.has_certain_alt(depth, cfg).then_some(rec)
}
pub use crate::short_vcf_format::{
    append_short_read_vcf_rows, format_short_read_vcf, short_read_vcf_header,
};
pub use crate::short_vcf_genotype::{SecondAlt, compute_diploid_genotype_likelihoods};
#[cfg(test)]
#[path = "short_vcf_tests.rs"]
mod tests;

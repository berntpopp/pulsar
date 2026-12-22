//! Inline `seqtk fqchk`, `samtools idxstats`, and `Monorail` (`recount3` `PMC8628444 #Sec29`) QC engine.
//!
//! Accumulates per-cycle base composition (`%A/%C/%G/%T/%N`), Phred quality distributions
//! (`mean_q`, `%Q20`, `%Q30`), empirical paired-end insert-size statistics (`mean`, `sd`, `median`),
//! mitochondrial read fraction (`%chrM`), exonic coverage fraction (`%exonic`), and per-contig
//! `idxstats` in a single streaming pass over reads and alignments.

use std::fmt::Write as _;

use rayon::prelude::*;
use serde::{Deserialize, Serialize};

use crate::aligner::IndexedChrom;
use crate::aligner_verify::MateAlignment;
use crate::coverage::CoverageSummary;
use crate::quant_diff::CalledVariant;
use crate::seq::PackedRead2Bit;

/// Alias for [`MonorailQcReport`].
pub type QcReport = MonorailQcReport;

/// DROP `BamVcfMatch` sample-identity concordance summary across `0/1` and `1/1` VCF SNP sites.
#[derive(Debug, Clone, Copy, Default, PartialEq, Serialize, Deserialize)]
pub struct BamVcfMatchSummary {
    pub evaluated_sites: usize,
    pub concordant_sites: usize,
    pub monoallelic_ase_sites: usize,
    pub concordance_rate: f64,
    pub swap_suspected: bool,
}

/// Maximum sequencing cycle tracked in per-cycle `seqtk fqchk` tables (`512` bp); later cycles
/// still count toward read-level totals.
pub const MAX_QC_CYCLES: usize = 512;
const MAX_INSERT_HIST_BP: usize = 1_000;
const QC_PAR_CHUNK: usize = 1_024;

/// Per-cycle `seqtk fqchk` base composition and mean Phred quality metrics (`1`-based cycle).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CycleQcMetrics {
    pub cycle: usize,
    pub total_bases: u64,
    pub pct_a: f64,
    pub pct_c: f64,
    pub pct_g: f64,
    pub pct_t: f64,
    pub pct_n: f64,
    pub mean_phred_qual: f64,
    pub pct_q20: f64,
    pub pct_q30: f64,
}

/// Per-contig `samtools idxstats` and `Megadepth` `AUC` summary (`PMC8628444 #Sec29`).
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct ContigIdxStat {
    pub chrom: String,
    pub length: u64,
    pub mapped_reads: u64,
    pub unique_mapped_reads: u64,
    pub auc_all: u64,
    pub auc_q10: u64,
}

/// Complete `Monorail` / `recount3` quality-control report (`seqtk fqchk` + `idxstats` + `Megadepth`).
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct MonorailQcReport {
    pub total_fragments: u64,
    pub total_reads: u64,
    pub total_bases: u64,
    pub min_read_len: u32,
    pub max_read_len: u32,
    pub mean_read_len: f64,
    pub gc_pct: f64,
    pub n_pct: f64,
    pub mean_phred_qual: f64,
    pub q20_pct: f64,
    pub q30_pct: f64,
    pub mapped_fragments: u64,
    pub mapped_pct: f64,
    pub mapped_reads: u64,
    pub unique_mapped_reads: u64,
    pub multi_mapped_reads: u64,
    pub unmapped_reads: u64,
    pub spliced_fragments: u64,
    pub concordant_pairs: u64,
    pub discordant_pairs: u64,
    pub mean_insert_size: f64,
    pub std_insert_size: f64,
    pub median_insert_size: u32,
    pub chr_m_mapped_reads: u64,
    pub chr_m_pct: f64,
    pub auc_all: u64,
    pub auc_q10: u64,
    pub exonic_auc_all: u64,
    pub exonic_auc_q10: u64,
    pub exonic_coverage_pct: f64,
    pub idxstats: Vec<ContigIdxStat>,
    pub per_cycle: Vec<CycleQcMetrics>,
}

#[derive(Debug, Copy, Clone, Default)]
struct CycleRaw {
    acgtn: [u64; 5],
    qual_sum: u64,
    q20: u64,
    q30: u64,
}

impl CycleRaw {
    fn add(&mut self, src: &Self) {
        for k in 0..5 {
            self.acgtn[k] += src.acgtn[k];
        }
        self.qual_sum += src.qual_sum;
        self.q20 += src.q20;
        self.q30 += src.q30;
    }
}

/// One mate's read for QC and ASE: packed read, ASCII qualities, and the ASCII sequence of a
/// `> 192` bp mate (whose packed read is empty).
pub type QcRead<'a> = (PackedRead2Bit, &'a [u8], Option<&'a [u8]>);
/// One fragment's reads, as `(read 1, read 2)`.
pub type FragmentReads<'a> = (QcRead<'a>, QcRead<'a>);

/// Streaming accumulator for `seqtk fqchk`, `idxstats`, and insert-size distributions.
#[derive(Debug, Default, Clone)]
pub struct QcAccumulator {
    cycles: Vec<CycleRaw>,
    /// Cycles past `MAX_QC_CYCLES`, pooled for read-level totals only.
    beyond: CycleRaw,
    total_fragments: u64,
    total_reads: u64,
    min_len: u32,
    max_len: u32,
    mapped_fragments: u64,
    spliced_fragments: u64,
    mapped_reads: u64,
    unique_reads: u64,
    unmapped_reads: u64,
    concordant_pairs: u64,
    pub discordant_pairs: u64,
    chrom_mapped: Vec<u64>,
    chrom_unique: Vec<u64>,
    insert_hist: Vec<u64>,
}

impl QcAccumulator {
    /// Initialize a streaming QC accumulator for `num_chroms` reference contigs.
    #[must_use]
    pub fn new(num_chroms: usize) -> Self {
        Self {
            cycles: vec![CycleRaw::default(); MAX_QC_CYCLES],
            min_len: u32::MAX,
            chrom_mapped: vec![0; num_chroms],
            chrom_unique: vec![0; num_chroms],
            insert_hist: vec![0; MAX_INSERT_HIST_BP + 1],
            ..Self::default()
        }
    }

    /// Accumulate a chunk of `(r1, q1, r2, q2)` reads and `(m1, m2)` alignments in parallel.
    pub fn record_chunk<'a, F>(
        &mut self,
        len: usize,
        mates: &[(Option<MateAlignment>, Option<MateAlignment>)],
        get_read: F,
    ) where
        F: Fn(usize) -> FragmentReads<'a> + Sync,
    {
        let num_chroms = self.chrom_mapped.len();
        let n = len.min(mates.len());
        let partials: Vec<Self> = mates[..n]
            .par_chunks(QC_PAR_CHUNK)
            .enumerate()
            .map(|(chunk_idx, m_slice)| {
                let mut acc = Self::new(num_chroms);
                let base = chunk_idx * QC_PAR_CHUNK;
                for (off, m_pair) in m_slice.iter().enumerate() {
                    acc.observe_fragment(get_read(base + off), m_pair);
                }
                acc
            })
            .collect();
        for p in partials {
            self.merge_from(&p);
        }
    }

    fn observe_fragment(
        &mut self,
        (r1, r2): FragmentReads<'_>,
        (m1, m2): &(Option<MateAlignment>, Option<MateAlignment>),
    ) {
        self.total_fragments += 1;
        self.observe_read(r1);
        self.observe_mate(&r1.0, m1.as_ref());
        if !r2.0.is_unpaired() {
            self.observe_read(r2);
            self.observe_mate(&r2.0, m2.as_ref());
        }
        let any_map = m1.is_some() || m2.is_some();
        let any_junc = m1.as_ref().is_some_and(|m| m.junc_cnt > 0)
            || m2.as_ref().is_some_and(|m| m.junc_cnt > 0);
        self.mapped_fragments += u64::from(any_map);
        self.spliced_fragments += u64::from(any_junc);
        if let (Some(a), Some(b)) = (m1.as_ref(), m2.as_ref()) {
            if a.is_proper_pair(b) {
                self.concordant_pairs += 1;
                let cdna_span = cdna_insert_span(a, b);
                if cdna_span <= MAX_INSERT_HIST_BP {
                    self.insert_hist[cdna_span] += 1;
                }
            } else {
                self.discordant_pairs += 1;
            }
        }
    }

    fn observe_read(&mut self, (read, qual, long): QcRead<'_>) {
        if read.is_unpaired() {
            return;
        }
        let rlen = long.map_or(usize::from(read.len), <[u8]>::len);
        self.total_reads += 1;
        let rlen_u32 = u32::try_from(rlen).unwrap_or(u32::MAX);
        self.min_len = self.min_len.min(rlen_u32);
        self.max_len = self.max_len.max(rlen_u32);
        for pos in 0..rlen {
            let (w, b) = (pos >> 6, pos & 63);
            let nt_idx = match long {
                Some(seq) => {
                    let c = seq[pos].to_ascii_uppercase(); // raw FASTQ bytes may be lower case
                    b"ACGT".iter().position(|&x| x == c).unwrap_or(4)
                }
                None if ((read.n_mask[w] >> b) & 1) != 0 => 4usize,
                #[expect(clippy::cast_possible_truncation, reason = "2-bit base < 4")]
                None => ((((read.seq_hi[w] >> b) & 1) << 1) | ((read.seq_lo[w] >> b) & 1)) as usize,
            };
            let hq = long.is_none() && ((read.hq_mask[w] >> b) & 1) != 0;
            let phred = qual
                .get(pos)
                .map_or_else(|| [10, 37][usize::from(hq)], |&q| q.saturating_sub(33));
            let cyc = self.cycles.get_mut(pos).unwrap_or(&mut self.beyond);
            cyc.acgtn[nt_idx] += 1;
            cyc.qual_sum += u64::from(phred);
            cyc.q20 += u64::from(phred >= 20);
            cyc.q30 += u64::from(phred >= 30);
        }
    }

    fn observe_mate(&mut self, read: &PackedRead2Bit, mate: Option<&MateAlignment>) {
        if read.is_unpaired() {
            return;
        }
        let Some(m) = mate else {
            self.unmapped_reads += 1;
            return;
        };
        self.mapped_reads += 1;
        let is_uniq = u64::from(m.nh <= 1);
        self.unique_reads += is_uniq;
        let cid = usize::from(m.chrom_id);
        if let Some(slot) = self.chrom_mapped.get_mut(cid) {
            *slot += 1;
            self.chrom_unique[cid] += is_uniq;
        }
    }

    fn merge_from(&mut self, other: &Self) {
        for (dst, src) in self.cycles.iter_mut().zip(&other.cycles) {
            dst.add(src);
        }
        self.beyond.add(&other.beyond);
        self.total_fragments += other.total_fragments;
        self.total_reads += other.total_reads;
        self.min_len = self.min_len.min(other.min_len);
        self.max_len = self.max_len.max(other.max_len);
        self.mapped_fragments += other.mapped_fragments;
        self.spliced_fragments += other.spliced_fragments;
        self.mapped_reads += other.mapped_reads;
        self.unique_reads += other.unique_reads;
        self.unmapped_reads += other.unmapped_reads;
        self.concordant_pairs += other.concordant_pairs;
        self.discordant_pairs += other.discordant_pairs;
        for (d, &s) in self.chrom_mapped.iter_mut().zip(&other.chrom_mapped) {
            *d += s;
        }
        for (d, &s) in self.chrom_unique.iter_mut().zip(&other.chrom_unique) {
            *d += s;
        }
        for (d, &s) in self.insert_hist.iter_mut().zip(&other.insert_hist) {
            *d += s;
        }
    }

    /// Finalize the `MonorailQcReport` combining per-cycle FASTQ stats, `idxstats`, and `CoverageSummary`.
    #[must_use]
    #[expect(clippy::cast_precision_loss, reason = "QC counters fit in f64")]
    pub fn finish(self, contigs: &[(&str, usize)], cov: &CoverageSummary) -> MonorailQcReport {
        let (per_cycle, mut tot) = build_cycle_metrics(&self.cycles);
        tot.add(&self.beyond);
        let total_bases: u64 = tot.acgtn.iter().sum();
        let b_denom = (total_bases.max(1)) as f64;
        let (mean_ins, std_ins, med_ins) = compute_insert_stats(&self.insert_hist);
        let (idxstats, chr_m_reads) =
            build_idxstats(contigs, &self.chrom_mapped, &self.chrom_unique, cov);
        let mapped_pct =
            100.0 * (self.mapped_fragments as f64) / (self.total_fragments.max(1) as f64);
        let chr_m_pct = 100.0 * (chr_m_reads as f64) / (self.mapped_reads.max(1) as f64);
        let exonic_pct = 100.0 * (cov.exonic_auc_all as f64) / (cov.auc_all.max(1) as f64);
        MonorailQcReport {
            total_fragments: self.total_fragments,
            total_reads: self.total_reads,
            total_bases,
            min_read_len: if self.min_len == u32::MAX {
                0
            } else {
                self.min_len
            },
            max_read_len: self.max_len,
            mean_read_len: (total_bases as f64) / (self.total_reads.max(1) as f64),
            gc_pct: 100.0 * ((tot.acgtn[1] + tot.acgtn[2]) as f64) / b_denom,
            n_pct: 100.0 * (tot.acgtn[4] as f64) / b_denom,
            mean_phred_qual: (tot.qual_sum as f64) / b_denom,
            q20_pct: 100.0 * (tot.q20 as f64) / b_denom,
            q30_pct: 100.0 * (tot.q30 as f64) / b_denom,
            mapped_fragments: self.mapped_fragments,
            mapped_pct,
            mapped_reads: self.mapped_reads,
            unique_mapped_reads: self.unique_reads,
            multi_mapped_reads: self.mapped_reads.saturating_sub(self.unique_reads),
            unmapped_reads: self.unmapped_reads,
            spliced_fragments: self.spliced_fragments,
            concordant_pairs: self.concordant_pairs,
            discordant_pairs: self.discordant_pairs,
            mean_insert_size: mean_ins,
            std_insert_size: std_ins,
            median_insert_size: med_ins,
            chr_m_mapped_reads: chr_m_reads,
            chr_m_pct,
            auc_all: cov.auc_all,
            auc_q10: cov.auc_q10,
            exonic_auc_all: cov.exonic_auc_all,
            exonic_auc_q10: cov.exonic_auc_q10,
            exonic_coverage_pct: exonic_pct,
            idxstats,
            per_cycle,
        }
    }
}

fn cdna_insert_span(a: &MateAlignment, b: &MateAlignment) -> usize {
    let outer = a
        .end_pos()
        .max(b.end_pos())
        .saturating_sub(a.start_pos().min(b.start_pos()));
    let mut juncs = [(0u32, 0u32); 6];
    let mut n = 0usize;
    for jn in a.junctions_slice().iter().chain(b.junctions_slice()) {
        let pair = (jn.donor_pos, jn.acceptor_pos);
        if pair.0 < pair.1 && !juncs[..n].contains(&pair) && n < juncs.len() {
            juncs[n] = pair;
            n += 1;
        }
    }
    let intron_sum: u32 = juncs[..n].iter().map(|&(d, ac)| ac - d).sum();
    outer.saturating_sub(intron_sum) as usize
}

#[expect(clippy::cast_precision_loss, reason = "cycle counters fit in f64")]
fn build_cycle_metrics(cycles: &[CycleRaw]) -> (Vec<CycleQcMetrics>, CycleRaw) {
    let mut out = Vec::new();
    let mut tot = CycleRaw::default();
    for (i, c) in cycles.iter().enumerate() {
        let sum: u64 = c.acgtn.iter().sum();
        if sum == 0 {
            continue;
        }
        tot.add(c);
        let denom = sum as f64;
        out.push(CycleQcMetrics {
            cycle: i + 1,
            total_bases: sum,
            pct_a: 100.0 * (c.acgtn[0] as f64) / denom,
            pct_c: 100.0 * (c.acgtn[1] as f64) / denom,
            pct_g: 100.0 * (c.acgtn[2] as f64) / denom,
            pct_t: 100.0 * (c.acgtn[3] as f64) / denom,
            pct_n: 100.0 * (c.acgtn[4] as f64) / denom,
            mean_phred_qual: (c.qual_sum as f64) / denom,
            pct_q20: 100.0 * (c.q20 as f64) / denom,
            pct_q30: 100.0 * (c.q30 as f64) / denom,
        });
    }
    (out, tot)
}

#[expect(clippy::cast_precision_loss, reason = "histogram counts fit in f64")]
fn compute_insert_stats(hist: &[u64]) -> (f64, f64, u32) {
    let total: u64 = hist.iter().sum();
    if total == 0 {
        return (0.0, 0.0, 0);
    }
    let denom = total as f64;
    let sum: f64 = hist
        .iter()
        .enumerate()
        .map(|(len, &cnt)| (len as f64) * (cnt as f64))
        .sum();
    let mean = sum / denom;
    let var: f64 = hist
        .iter()
        .enumerate()
        .map(|(len, &cnt)| {
            let d = (len as f64) - mean;
            d * d * (cnt as f64)
        })
        .sum::<f64>()
        / denom;
    let half = total.div_ceil(2);
    let mut cum = 0u64;
    let mut med = 0u32;
    for (len, &cnt) in hist.iter().enumerate() {
        cum += cnt;
        if cum >= half {
            med = u32::try_from(len).unwrap_or(0);
            break;
        }
    }
    (mean, var.sqrt(), med)
}

fn build_idxstats(
    contigs: &[(&str, usize)],
    chrom_mapped: &[u64],
    chrom_unique: &[u64],
    cov: &CoverageSummary,
) -> (Vec<ContigIdxStat>, u64) {
    let mut idxstats = Vec::with_capacity(contigs.len());
    let mut chr_m_reads = 0u64;
    for (i, &(name, len)) in contigs.iter().enumerate() {
        let mapped = chrom_mapped.get(i).copied().unwrap_or(0);
        let uniq = chrom_unique.get(i).copied().unwrap_or(0);
        let auc_all = cov.chrom_auc_all.get(i).copied().unwrap_or(0);
        let auc_q10 = cov.chrom_auc_q10.get(i).copied().unwrap_or(0);
        if matches!(name, "chrM" | "MT" | "chrMT") {
            chr_m_reads += mapped;
        }
        idxstats.push(ContigIdxStat {
            chrom: name.to_owned(),
            length: len as u64,
            mapped_reads: mapped,
            unique_mapped_reads: uniq,
            auc_all,
            auc_q10,
        });
    }
    (idxstats, chr_m_reads)
}

impl MonorailQcReport {
    /// Serialize the `MonorailQcReport` as pretty-printed deterministic JSON.
    #[must_use]
    pub fn to_pretty_json(&self) -> String {
        let mut s = String::with_capacity(4_096);
        let _ = writeln!(
            s,
            "{{\n  \"total_fragments\": {},\n  \"total_reads\": {},\n  \"total_bases\": {},\n  \
             \"min_read_len\": {},\n  \"max_read_len\": {},\n  \"mean_read_len\": {:.4},\n  \
             \"gc_pct\": {:.4},\n  \"n_pct\": {:.4},\n  \"mean_phred_qual\": {:.4},\n  \
             \"q20_pct\": {:.4},\n  \"q30_pct\": {:.4},\n  \"mapped_fragments\": {},\n  \
             \"mapped_pct\": {:.4},\n  \"mapped_reads\": {},\n  \"unique_mapped_reads\": {},\n  \
             \"multi_mapped_reads\": {},\n  \"unmapped_reads\": {},\n  \"spliced_fragments\": {},\n  \
             \"concordant_pairs\": {},\n  \"discordant_pairs\": {},\n  \"mean_insert_size\": {:.4},\n  \"std_insert_size\": {:.4},\n  \
             \"median_insert_size\": {},\n  \"chr_m_mapped_reads\": {},\n  \"chr_m_pct\": {:.4},\n  \
             \"auc_all\": {},\n  \"auc_q10\": {},\n  \"exonic_auc_all\": {},\n  \
             \"exonic_auc_q10\": {},\n  \"exonic_coverage_pct\": {:.4},",
            self.total_fragments,
            self.total_reads,
            self.total_bases,
            self.min_read_len,
            self.max_read_len,
            self.mean_read_len,
            self.gc_pct,
            self.n_pct,
            self.mean_phred_qual,
            self.q20_pct,
            self.q30_pct,
            self.mapped_fragments,
            self.mapped_pct,
            self.mapped_reads,
            self.unique_mapped_reads,
            self.multi_mapped_reads,
            self.unmapped_reads,
            self.spliced_fragments,
            self.concordant_pairs,
            self.discordant_pairs,
            self.mean_insert_size,
            self.std_insert_size,
            self.median_insert_size,
            self.chr_m_mapped_reads,
            self.chr_m_pct,
            self.auc_all,
            self.auc_q10,
            self.exonic_auc_all,
            self.exonic_auc_q10,
            self.exonic_coverage_pct,
        );
        self.write_idxstats_json(&mut s);
        self.write_cycles_json(&mut s);
        s.push_str("}\n");
        s
    }

    fn write_idxstats_json(&self, s: &mut String) {
        s.push_str("  \"idxstats\": [\n");
        for (i, st) in self.idxstats.iter().enumerate() {
            let sep = ["", ","][usize::from(i + 1 < self.idxstats.len())];
            let (ch, l, mr, uq) = (
                &st.chrom,
                st.length,
                st.mapped_reads,
                st.unique_mapped_reads,
            );
            let (aa, aq) = (st.auc_all, st.auc_q10);
            let _ = writeln!(
                s,
                "    {{\"chrom\": {ch:?}, \"length\": {l}, \"mapped_reads\": {mr}, \"unique_mapped_reads\": {uq}, \"auc_all\": {aa}, \"auc_q10\": {aq}}}{sep}"
            );
        }
        s.push_str("  ],\n");
    }

    fn write_cycles_json(&self, s: &mut String) {
        s.push_str("  \"per_cycle\": [\n");
        for (i, c) in self.per_cycle.iter().enumerate() {
            let sep = ["", ","][usize::from(i + 1 < self.per_cycle.len())];
            let (cy, tb, pa, pc) = (c.cycle, c.total_bases, c.pct_a, c.pct_c);
            let (pg, pt, pn, mq, q2, q3) = (
                c.pct_g,
                c.pct_t,
                c.pct_n,
                c.mean_phred_qual,
                c.pct_q20,
                c.pct_q30,
            );
            let _ = writeln!(
                s,
                "    {{\"cycle\": {cy}, \"total_bases\": {tb}, \"pct_a\": {pa:.4}, \"pct_c\": {pc:.4}, \"pct_g\": {pg:.4}, \"pct_t\": {pt:.4}, \"pct_n\": {pn:.4}, \"mean_phred_qual\": {mq:.4}, \"pct_q20\": {q2:.4}, \"pct_q30\": {q3:.4}}}{sep}"
            );
        }
        s.push_str("  ]\n");
    }
}

/// Compute `DROP` `BamVcfMatch` sample-identity concordance across `0/1` (`het_snps`) and `1/1` (`hom_alt_snps`) VCF sites (`DP >= 10`).
#[must_use]
#[expect(clippy::cast_precision_loss, reason = "site counts fit in f64")]
pub fn compute_bam_vcf_match(
    chroms: &[IndexedChrom],
    called_variants: &[CalledVariant],
) -> BamVcfMatchSummary {
    let (mut evaluated_sites, mut concordant_sites, mut monoallelic_ase_sites) = (0usize, 0, 0);
    for v in called_variants {
        let depth = v.ref_count + v.alt_count;
        let Some(chr) = chroms.get(usize::from(v.chrom_id)).filter(|_| depth >= 10) else {
            continue;
        };
        let is_het = chr.het_snps.binary_search(&v.pos_0b).is_ok();
        let is_hom = !is_het && chr.hom_alt_snps.binary_search(&v.pos_0b).is_ok();
        if !is_het && !is_hom {
            continue;
        }
        evaluated_sites += 1;
        let af = f64::from(v.alt_count) / f64::from(depth);
        if is_het {
            concordant_sites += usize::from((0.15..=0.85).contains(&af));
            monoallelic_ase_sites += usize::from(!(0.05..=0.95).contains(&af));
        } else {
            concordant_sites += usize::from(af >= 0.90);
        }
    }
    let eff = [
        evaluated_sites,
        evaluated_sites.saturating_sub(monoallelic_ase_sites),
    ][usize::from(monoallelic_ase_sites.saturating_mul(5) <= evaluated_sites)];
    let concordance_rate = if evaluated_sites == 0 {
        0.0
    } else {
        (concordant_sites as f64) / (eff.max(1) as f64)
    };
    BamVcfMatchSummary {
        evaluated_sites,
        concordant_sites,
        monoallelic_ase_sites,
        concordance_rate,
        swap_suspected: evaluated_sites >= 5 && concordance_rate < 0.70,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::coverage::CoverageSummary;
    use crate::realign::RealignTier;
    use crate::splicing::AlignedSpan;

    fn mock_mate(chrom_id: u8, start: u32, end: u32, is_rc: bool) -> MateAlignment {
        MateAlignment::single_span(
            (chrom_id, is_rc, RealignTier::Tier0HammingVcf),
            (0, 0, 0, 0),
            (0, u8::try_from(end - start).unwrap_or(50)),
            AlignedSpan::new(start, end, u16::try_from(end - start).unwrap_or(0)),
        )
    }

    #[test]
    fn test_qc_accumulator_seqtk_and_idxstats() {
        let r1 = PackedRead2Bit::from_ascii(b"ACGTN", b"IIIII");
        let r2 = PackedRead2Bit::from_ascii(b"GGCCT", b"55555");
        let (m1, m2) = (mock_mate(0, 100, 105, false), mock_mate(0, 200, 205, true));
        let (m3, m4) = (mock_mate(0, 100, 105, false), mock_mate(1, 200, 205, true));
        let mates = [(Some(m1), Some(m2)), (Some(m3), Some(m4))];
        let mut qc = QcAccumulator::new(2);
        qc.record_chunk(2, &mates, |_| ((r1, b"IIIII", None), (r2, b"55555", None)));
        let cov = CoverageSummary {
            auc_all: 10,
            auc_q10: 10,
            exonic_auc_all: 8,
            exonic_auc_q10: 8,
            chrom_auc_all: vec![10, 0],
            chrom_auc_q10: vec![10, 0],
            ..CoverageSummary::default()
        };
        let rep = qc.finish(&[("chr1", 1000), ("chrM", 16569)], &cov);
        assert_eq!(
            (
                rep.total_fragments,
                rep.concordant_pairs,
                rep.discordant_pairs
            ),
            (2, 1, 1)
        );
        assert_eq!(rep.median_insert_size, 105);
        assert!((rep.exonic_coverage_pct - 80.0).abs() < 1e-6);
        assert!(rep.to_pretty_json().contains("\"discordant_pairs\": 1"));
    }

    #[test]
    fn test_compute_bam_vcf_match_matched_vs_swapped() {
        let chr = IndexedChrom {
            het_snps: vec![100, 200, 300, 400, 500],
            hom_alt_snps: vec![600, 700],
            ..IndexedChrom::default()
        };
        let mk = |list: &[(u32, u32, u32)]| -> Vec<CalledVariant> {
            list.iter()
                .map(|&(pos_0b, ref_count, alt_count)| CalledVariant {
                    pos_0b,
                    ref_count,
                    alt_count,
                    ..CalledVariant::default()
                })
                .collect()
        };
        let m_sites = [
            (100, 12, 13),
            (200, 10, 11),
            (300, 14, 12),
            (400, 11, 9),
            (500, 20, 0),
            (600, 0, 22),
            (700, 1, 19),
        ];
        let m_sum = compute_bam_vcf_match(std::slice::from_ref(&chr), &mk(&m_sites));
        assert_eq!(
            (
                m_sum.evaluated_sites,
                m_sum.concordant_sites,
                m_sum.monoallelic_ase_sites
            ),
            (7, 6, 1)
        );
        assert!(!m_sum.swap_suspected && m_sum.concordance_rate >= 0.99);
        let s_sites = [
            (100, 25, 0),
            (200, 22, 0),
            (300, 0, 24),
            (400, 10, 10),
            (500, 20, 0),
            (600, 12, 12),
            (700, 20, 0),
        ];
        let s_sum = compute_bam_vcf_match(&[chr], &mk(&s_sites));
        assert!(s_sum.swap_suspected && s_sum.concordance_rate < 0.30);
    }
}

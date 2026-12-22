//! Pre-sweep interval subtraction and composite target builders for `IRFinder-S` intron retention
//! (`Middleton et al. Genome Biology 2017`) and `ARTDeco` 3' `DoG` read-through (`Roth et al. 2020`).

use std::collections::BTreeMap;
use std::fmt::Write as _;

use serde::{Deserialize, Serialize};

use crate::coverage::DisjointExonInterval;
use crate::splicing::SpliceStrand;

/// Per-region (`IRFinder-S` clean intron or `ARTDeco` 3' `DoG` window) base-coverage summary (`#326`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct RegionCoverageRecord {
    pub chrom_id: u8,
    pub start: u32,
    pub end: u32,
    pub strand: SpliceStrand,
    pub gene_id: String,
    pub gene_name: String,
    pub clean_length: u32,
    pub base_sum_all: u64,
    pub base_sum_q10: u64,
    pub mean_depth_all: f64,
    pub mean_depth_q10: f64,
}

/// Clean intronic region coverage record (`IRFinder-S`, Middleton et al. *Genome Biology* 2017).
pub type IntronRetentionRecord = RegionCoverageRecord;
/// 3' Downstream-of-Gene (`DoG`) read-through region coverage record (`ARTDeco`, Roth et al. 2020).
pub type DogReadthroughRecord = RegionCoverageRecord;

pub(crate) struct RegionTarget {
    pub start: u32,
    pub end: u32,
    pub strand: SpliceStrand,
    pub gene_id: String,
    pub gene_name: String,
    pub clean_length: u32,
    pub is_dog: bool,
}

type GeneChromMap<'a> = BTreeMap<&'a str, (&'a str, SpliceStrand, Vec<(u32, u32)>)>;

/// Subtract sorted non-overlapping (or coalesced) `[c_s, c_e)` intervals from `target = (t_s, t_e)`.
#[must_use]
pub fn subtract_sorted_intervals(target: (u32, u32), cuts: &[(u32, u32)]) -> Vec<(u32, u32)> {
    let (mut cur, t_e) = target;
    if cur >= t_e {
        return Vec::new();
    }
    let mut out = Vec::new();
    for &(cs, ce) in &cuts[cuts.partition_point(|&(_, ce)| ce <= cur)..] {
        if cs >= t_e {
            break;
        }
        if cs < ce {
            if cs > cur {
                out.push((cur, cs.min(t_e)));
            }
            cur = cur.max(ce);
            if cur >= t_e {
                break;
            }
        }
    }
    if cur < t_e {
        out.push((cur, t_e));
    }
    out
}

/// Compute `IRFinder-S` intron retention ratio (`IRratio = d_I / (d_I + d_E)`).
#[must_use]
pub fn compute_ir_ratio(intron_depth: f64, flank_exon_depth: f64) -> f64 {
    if intron_depth + flank_exon_depth > 0.0 {
        intron_depth / (intron_depth + flank_exon_depth)
    } else {
        0.0
    }
}

fn coalesce_intervals(mut raw: Vec<(u32, u32)>) -> Vec<(u32, u32)> {
    raw.sort_unstable();
    let mut out: Vec<(u32, u32)> = Vec::with_capacity(raw.len());
    for (s, e) in raw {
        if s >= e {
            continue;
        }
        if let Some(last) = out.last_mut()
            && s <= last.1
        {
            last.1 = last.1.max(e);
        } else {
            out.push((s, e));
        }
    }
    out
}

pub(crate) fn build_chrom_region_targets(
    exons: &[&DisjointExonInterval],
    contig_len: u32,
) -> (Vec<RegionTarget>, Vec<(u32, u32, usize)>) {
    let mut by_gene = GeneChromMap::new();
    let mut all_exons = Vec::with_capacity(exons.len());
    for ex in exons {
        all_exons.push((ex.start, ex.end));
        by_gene
            .entry(ex.gene_id.as_str())
            .or_insert_with(|| (ex.gene_name.as_str(), ex.strand, Vec::new()))
            .2
            .push((ex.start, ex.end));
    }
    let all_exons = coalesce_intervals(all_exons);
    let mut merged_genes = Vec::with_capacity(by_gene.len());
    let mut all_genes = Vec::with_capacity(by_gene.len());
    for (gid, (gname, strand, raw_ex)) in by_gene {
        let mex = coalesce_intervals(raw_ex);
        if let (Some(&(gs, _)), Some(&(_, ge))) = (mex.first(), mex.last()) {
            all_genes.push((gs, ge));
            merged_genes.push((gid, gname, strand, mex, (gs, ge)));
        }
    }
    let all_genes = coalesce_intervals(all_genes);
    let (mut targets, mut subs) = (Vec::new(), Vec::new());
    for (gid, gname, strand, mex, (gs, ge)) in merged_genes {
        for w in mex.windows(2) {
            let (ts, te) = (w[0].1.saturating_add(5), w[1].0.saturating_sub(5));
            if ts < te {
                push_target_if_clean(
                    &mut targets,
                    &mut subs,
                    ((w[0].1, w[1].0), (ts, te), 10, false),
                    (gid, gname, strand),
                    &all_exons,
                );
            }
        }
        let dog = match strand {
            SpliceStrand::Forward => Some((ge, ge.saturating_add(4_000).min(contig_len).max(ge))),
            SpliceStrand::Reverse => Some((gs.saturating_sub(4_000), gs)),
            SpliceStrand::Unknown | SpliceStrand::NonCanonical => None,
        };
        if let Some(win) = dog {
            push_target_if_clean(
                &mut targets,
                &mut subs,
                (win, win, 50, true),
                (gid, gname, strand),
                &all_genes,
            );
        }
    }
    subs.sort_unstable();
    (targets, subs)
}

fn push_target_if_clean(
    targets: &mut Vec<RegionTarget>,
    subs: &mut Vec<(u32, u32, usize)>,
    (span, query, min_len, is_dog): ((u32, u32), (u32, u32), u32, bool),
    (gene_id, gene_name, strand): (&str, &str, SpliceStrand),
    cuts: &[(u32, u32)],
) {
    let clean = subtract_sorted_intervals(query, cuts);
    let clean_length: u32 = clean.iter().map(|&(s, e)| e - s).sum();
    if clean_length >= min_len {
        let idx = targets.len();
        for (s, e) in clean {
            subs.push((s, e, idx));
        }
        targets.push(RegionTarget {
            start: span.0,
            end: span.1,
            strand,
            gene_id: gene_id.to_owned(),
            gene_name: gene_name.to_owned(),
            clean_length,
            is_dog,
        });
    }
}

pub(crate) fn accumulate_subinterval_overlaps(
    pieces: &[(u32, u32, usize)],
    totals: &mut [(u64, u64)],
    cursor: &mut usize,
    (seg_s, seg_e): (u32, u32),
    (val_all, val_q10): (u32, u32),
) {
    while *cursor < pieces.len() && pieces[*cursor].1 <= seg_s {
        *cursor += 1;
    }
    let mut idx = *cursor;
    while idx < pieces.len() && pieces[idx].0 < seg_e {
        let (iv_s, iv_e, target_idx) = pieces[idx];
        let ov_s = seg_s.max(iv_s);
        let ov_e = seg_e.min(iv_e);
        if ov_s < ov_e {
            let bp = u64::from(ov_e - ov_s);
            totals[target_idx].0 += bp * u64::from(val_all);
            totals[target_idx].1 += bp * u64::from(val_q10);
        }
        idx += 1;
    }
}

pub(crate) fn finalize_region_records(
    chrom_id: u8,
    targets: Vec<RegionTarget>,
    sums: &[(u64, u64)],
) -> (Vec<IntronRetentionRecord>, Vec<DogReadthroughRecord>) {
    let (mut ir, mut dog) = (Vec::new(), Vec::new());
    for (t, &(sum_all, sum_q10)) in targets.into_iter().zip(sums) {
        let len = f64::from(t.clean_length.max(1));
        #[expect(clippy::cast_precision_loss, reason = "region base sum fits in f64")]
        let (mean_depth_all, mean_depth_q10) = (sum_all as f64 / len, sum_q10 as f64 / len);
        let rec = RegionCoverageRecord {
            chrom_id,
            start: t.start,
            end: t.end,
            strand: t.strand,
            gene_id: t.gene_id,
            gene_name: t.gene_name,
            clean_length: t.clean_length,
            base_sum_all: sum_all,
            base_sum_q10: sum_q10,
            mean_depth_all,
            mean_depth_q10,
        };
        if t.is_dog {
            dog.push(rec);
        } else {
            ir.push(rec);
        }
    }
    ir.sort_by(|a, b| (a.start, a.end, &a.gene_id).cmp(&(b.start, b.end, &b.gene_id)));
    dog.sort_by(|a, b| (a.start, a.end, &a.gene_id).cmp(&(b.start, b.end, &b.gene_id)));
    (ir, dog)
}

/// Format `IRFinder-S` intron retention or `ARTDeco` 3' `DoG` coverage records as TSV.
#[must_use]
pub fn format_region_coverage_tsv(
    records: &[RegionCoverageRecord],
    chrom_names: &[&str],
) -> String {
    let mut out = String::from(
        "chrom\tstart\tend\tstrand\tgene_id\tgene_name\tclean_length\tbase_sum_all\tbase_sum_q10\tmean_depth_all\tmean_depth_q10\n",
    );
    for r in records {
        let chr = chrom_names
            .get(usize::from(r.chrom_id))
            .copied()
            .unwrap_or("*");
        let strand = match r.strand {
            SpliceStrand::Forward => '+',
            SpliceStrand::Reverse => '-',
            SpliceStrand::Unknown | SpliceStrand::NonCanonical => '.',
        };
        let _ = writeln!(
            out,
            "{chr}\t{}\t{}\t{strand}\t{}\t{}\t{}\t{}\t{}\t{:.4}\t{:.4}",
            r.start,
            r.end,
            r.gene_id,
            r.gene_name,
            r.clean_length,
            r.base_sum_all,
            r.base_sum_q10,
            r.mean_depth_all,
            r.mean_depth_q10,
        );
    }
    out
}

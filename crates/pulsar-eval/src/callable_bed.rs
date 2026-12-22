//! Callable RNA-seq BED intervals: GIAB high-confidence regions with enough RNA depth.

use std::collections::BTreeMap;

use pulsar_core::splicing::AlignedSpan;
use rustc_hash::FxHashMap;
use serde::{Deserialize, Serialize};

/// Callable RNA-seq BED regions intersected with GIAB high-confidence intervals (`#6`).
#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct CallableRnaBed {
    pub dp4_intervals: Vec<(u8, u32, u32)>,
    pub dp10_intervals: Vec<(u8, u32, u32)>,
    pub dp4_bases: usize,
    pub dp10_bases: usize,
}

fn coalesce_intervals(mut ivs: Vec<(u8, u32, u32)>) -> Vec<(u8, u32, u32)> {
    ivs.retain(|&(_, s, e)| s < e);
    ivs.sort_unstable();
    let mut out: Vec<(u8, u32, u32)> = Vec::with_capacity(ivs.len());
    for (c, s, e) in ivs {
        if let Some(last) = out.last_mut()
            && last.0 == c
            && s <= last.2
        {
            last.2 = last.2.max(e);
        } else {
            out.push((c, s, e));
        }
    }
    out
}

fn intersect_interval_sets(
    left: &[(u8, u32, u32)],
    right: &[(u8, u32, u32)],
) -> Vec<(u8, u32, u32)> {
    let (mut idx_a, mut idx_b, mut out) = (0usize, 0usize, Vec::new());
    while idx_a < left.len() && idx_b < right.len() {
        let ((ca, sa, ea), (cb, sb, eb)) = (left[idx_a], right[idx_b]);
        if ca < cb || (ca == cb && ea <= sb) {
            idx_a += 1;
        } else if cb < ca || (ca == cb && eb <= sa) {
            idx_b += 1;
        } else {
            let start = sa.max(sb);
            let end = ea.min(eb);
            if start < end {
                out.push((ca, start, end));
            }
            if ea < eb {
                idx_a += 1;
            } else {
                idx_b += 1;
            }
        }
    }
    coalesce_intervals(out)
}

fn intervals_at_min_dp(rna_spans: &[(u8, u32, u32)], min_dp: u32) -> Vec<(u8, u32, u32)> {
    let mut deltas: BTreeMap<(u8, u32), i32> = BTreeMap::new();
    for &(cid, s, e) in rna_spans {
        if s < e {
            *deltas.entry((cid, s)).or_insert(0) += 1;
            *deltas.entry((cid, e)).or_insert(0) -= 1;
        }
    }
    let mut raw = Vec::new();
    let (mut cur_cid, mut prev_pos, mut dp) = (u8::MAX, 0u32, 0i32);
    let min_dp_i = i32::try_from(min_dp).unwrap_or(i32::MAX);
    for ((cid, pos), d) in deltas {
        if cid != cur_cid {
            cur_cid = cid;
            prev_pos = pos;
            dp = d;
            continue;
        }
        if dp >= min_dp_i && pos > prev_pos {
            raw.push((cid, prev_pos, pos));
        }
        prev_pos = pos;
        dp += d;
    }
    coalesce_intervals(raw)
}

/// Build callable RNA-seq BED intervals (`GIAB_highconf.bed ∩ (RNA_DP >= min_dp)`) for `DP >= 4` and `DP >= 10` (`#6`).
#[must_use]
pub fn build_callable_rna_bed(
    giab_highconf_bed: &[(u8, u32, u32)],
    rna_aligned_spans: &[(u8, u32, u32)],
) -> CallableRnaBed {
    let hc = coalesce_intervals(giab_highconf_bed.to_vec());
    let dp4_raw = intervals_at_min_dp(rna_aligned_spans, 4);
    let dp10_raw = intervals_at_min_dp(rna_aligned_spans, 10);
    let dp4_intervals = intersect_interval_sets(&hc, &dp4_raw);
    let dp10_intervals = intersect_interval_sets(&hc, &dp10_raw);
    let dp4_bases = dp4_intervals
        .iter()
        .map(|&(_, s, e)| (e - s) as usize)
        .sum();
    let dp10_bases = dp10_intervals
        .iter()
        .map(|&(_, s, e)| (e - s) as usize)
        .sum();
    CallableRnaBed {
        dp4_intervals,
        dp10_intervals,
        dp4_bases,
        dp10_bases,
    }
}

/// Convert aligned spans on a single chromosome into `(chrom_id, start, end)` tuples for [`build_callable_rna_bed`].
#[must_use]
pub fn spans_to_bed_tuples(chrom_id: u8, spans: &[AlignedSpan]) -> Vec<(u8, u32, u32)> {
    spans
        .iter()
        .filter(|s| s.end > s.start)
        .map(|s| (chrom_id, s.start, s.end))
        .collect()
}

/// Parse 3-column BED text (`chrom\tstart\tend`) into `(chrom_id, start_0b, end_0b)` intervals.
#[must_use]
#[expect(
    clippy::implicit_hasher,
    reason = "FxHashMap is standard across pulsar-eval"
)]
pub fn parse_bed_intervals(
    bed_text: &str,
    cname_map: &FxHashMap<String, u8>,
) -> Vec<(u8, u32, u32)> {
    let mut out = Vec::new();
    for line in bed_text.lines() {
        let s = line.trim();
        if s.is_empty() || s.starts_with('#') || s.starts_with("track") || s.starts_with("browser")
        {
            continue;
        }
        let mut cols = s.split('\t');
        let (Some(chr), Some(st_s), Some(en_s)) = (cols.next(), cols.next(), cols.next()) else {
            continue;
        };
        if let (Some(&cid), Ok(st), Ok(en)) =
            (cname_map.get(chr), st_s.parse::<u32>(), en_s.parse::<u32>())
            && st < en
        {
            out.push((cid, st, en));
        }
    }
    coalesce_intervals(out)
}

/// Format `(chrom_id, start_0b, end_0b)` intervals as standard 3-column BED text.
#[must_use]
pub fn format_callable_bed(intervals: &[(u8, u32, u32)], contig_names: &[String]) -> String {
    let mut out = String::new();
    for &(cid, s, e) in intervals {
        if let Some(name) = contig_names.get(cid as usize) {
            out.push_str(name);
            out.push('\t');
            out.push_str(&s.to_string());
            out.push('\t');
            out.push_str(&e.to_string());
            out.push('\n');
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn callable_bed_is_highconf_intersected_with_rna_depth() {
        let names: FxHashMap<String, u8> = [("c1".to_owned(), 0)].into_iter().collect();
        let hc = parse_bed_intervals(
            "track x\n# c\n\nc1\t0\t50\nc1\t40\t100\nc9\t0\t9\nc1\t5\t5\nbad\n",
            &names,
        );
        assert_eq!(
            hc,
            [(0, 0, 100)],
            "merged, unknown contig and empty dropped"
        );
        let span = |s: u32, e: u32| AlignedSpan::new(s, e, 0);
        let mut spans = spans_to_bed_tuples(0, &[span(10, 60), span(70, 70)]);
        spans.extend(std::iter::repeat_n((0, 20, 40), 9));
        let bed = build_callable_rna_bed(&hc, &spans);
        assert_eq!(bed.dp4_intervals, [(0, 20, 40)]);
        assert_eq!(bed.dp10_intervals, [(0, 20, 40)]);
        assert_eq!((bed.dp4_bases, bed.dp10_bases), (20, 20));
        let text = format_callable_bed(&[(0, 20, 40), (5, 1, 2)], &["c1".to_owned()]);
        assert_eq!(text, "c1\t20\t40\n");
    }
}

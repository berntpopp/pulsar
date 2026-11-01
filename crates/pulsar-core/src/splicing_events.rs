//! `Outrigger`-style CSR local splice-graph motif extraction (`SE` and `MXE` `Psi`).

use rustc_hash::FxHashMap;
use serde::{Deserialize, Serialize};

use crate::splicing::{ReducedSpliceTensor, SpliceStrand};

/// `Outrigger` Skipped Exon (`SE`) cassette triad event and inclusion `Psi`.
#[derive(Debug, Copy, Clone, PartialEq, Serialize, Deserialize)]
pub struct SkippedExonEvent {
    pub chrom_id: u8,
    pub strand: SpliceStrand,
    pub upstream_donor: u32,
    pub cassette_start: u32,
    pub cassette_end: u32,
    pub downstream_acceptor: u32,
    pub inc1_count: u32,
    pub inc2_count: u32,
    pub skip_count: u32,
    pub psi: f64,
}

/// `Outrigger` Mutually Exclusive Exons (`MXE`) quartet event and Exon-A `Psi`.
#[derive(Debug, Copy, Clone, PartialEq, Serialize, Deserialize)]
pub struct MutuallyExclusiveExonEvent {
    pub chrom_id: u8,
    pub strand: SpliceStrand,
    pub upstream_donor: u32,
    pub exon_a_start: u32,
    pub exon_a_end: u32,
    pub exon_b_start: u32,
    pub exon_b_end: u32,
    pub downstream_acceptor: u32,
    pub path_a_count: u32,
    pub path_b_count: u32,
    pub psi: f64,
}

/// Extracted `Outrigger` local alternative-splicing events across a [`ReducedSpliceTensor`].
#[derive(Debug, Default, Clone, Serialize, Deserialize)]
pub struct OutriggerEventSummary {
    pub skipped_exons: Vec<SkippedExonEvent>,
    pub mutually_exclusive_exons: Vec<MutuallyExclusiveExonEvent>,
}

type EdgeList = Vec<(u32, u32)>; // (acceptor_pos, split_count)
type EdgePair<'a> = (&'a [(u32, u32)], &'a [(u32, u32)]);

/// Extract all `Outrigger` `SE` and `MXE` alternative splicing events with cassette exons `<= max_exon_len`.
#[must_use]
pub fn extract_outrigger_se_mxe(
    tensor: &ReducedSpliceTensor,
    max_exon_len: u32,
) -> OutriggerEventSummary {
    let mut adj_by_group: FxHashMap<(u8, SpliceStrand), FxHashMap<u32, EdgeList>> =
        FxHashMap::default();

    for (&k, acc) in &tensor.junctions {
        if acc.split == 0 {
            continue;
        }
        adj_by_group
            .entry((k.chrom_id(), k.strand()))
            .or_default()
            .entry(k.donor_pos())
            .or_default()
            .push((k.acceptor_pos(), acc.split));
    }

    let mut summary = OutriggerEventSummary::default();
    let mut groups: Vec<(u8, SpliceStrand)> = adj_by_group.keys().copied().collect();
    groups.sort_unstable();

    for grp in groups {
        if let Some(adj) = adj_by_group.get_mut(&grp) {
            let donors = sort_group_adjacency(adj);
            scan_group_se(grp, adj, &donors, max_exon_len, &mut summary.skipped_exons);
            scan_group_mxe(
                grp,
                adj,
                &donors,
                max_exon_len,
                &mut summary.mutually_exclusive_exons,
            );
        }
    }
    summary
}

fn sort_group_adjacency(adj: &mut FxHashMap<u32, EdgeList>) -> Vec<u32> {
    for edges in adj.values_mut() {
        edges.sort_unstable_by_key(|&(a, _)| a);
    }
    let mut donors: Vec<u32> = adj.keys().copied().collect();
    donors.sort_unstable();
    donors
}

fn scan_group_se(
    grp: (u8, SpliceStrand),
    adj: &FxHashMap<u32, EdgeList>,
    donors: &[u32],
    max_exon_len: u32,
    out: &mut Vec<SkippedExonEvent>,
) {
    for &d1 in donors {
        let Some(edges_d1) = adj.get(&d1) else {
            continue;
        };
        if edges_d1.len() < 2 {
            continue;
        }
        for (i, &(a1, n_in1)) in edges_d1.iter().enumerate() {
            for &(a2, n_skip) in &edges_d1[i + 1..] {
                find_se_cassette_for_pair(
                    grp,
                    adj,
                    donors,
                    max_exon_len,
                    (d1, a1, n_in1, a2, n_skip),
                    out,
                );
            }
        }
    }
}

#[expect(clippy::too_many_arguments, reason = "internal SE triad match helper")]
fn find_se_cassette_for_pair(
    grp: (u8, SpliceStrand),
    adj: &FxHashMap<u32, EdgeList>,
    donors: &[u32],
    max_exon_len: u32,
    pair: (u32, u32, u32, u32, u32),
    out: &mut Vec<SkippedExonEvent>,
) {
    let (d1, a1, n_in1, a2, n_skip) = pair;
    let start_idx = donors.partition_point(|&d| d <= a1);
    for &d2 in &donors[start_idx..] {
        if d2 >= a2 || (d2 - a1) > max_exon_len {
            break;
        }
        let Some(edges_d2) = adj.get(&d2) else {
            continue;
        };
        if let Ok(pos) = edges_d2.binary_search_by_key(&a2, |&(acc, _)| acc) {
            let n_in2 = edges_d2[pos].1;
            let inc_mean = f64::midpoint(f64::from(n_in1), f64::from(n_in2));
            let denom = inc_mean + f64::from(n_skip);
            let psi = if denom > 0.0 { inc_mean / denom } else { 0.0 };
            out.push(SkippedExonEvent {
                chrom_id: grp.0,
                strand: grp.1,
                upstream_donor: d1,
                cassette_start: a1,
                cassette_end: d2,
                downstream_acceptor: a2,
                inc1_count: n_in1,
                inc2_count: n_in2,
                skip_count: n_skip,
                psi,
            });
        }
    }
}

fn scan_group_mxe(
    grp: (u8, SpliceStrand),
    adj: &FxHashMap<u32, EdgeList>,
    donors: &[u32],
    max_exon_len: u32,
    out: &mut Vec<MutuallyExclusiveExonEvent>,
) {
    for &d1 in donors {
        let Some(edges_d1) = adj.get(&d1) else {
            continue;
        };
        if edges_d1.len() < 2 {
            continue;
        }
        for (i, &(a1, cnt_first)) in edges_d1.iter().enumerate() {
            for &(a2, cnt_alt) in &edges_d1[i + 1..] {
                find_mxe_for_acceptors(
                    grp,
                    adj,
                    donors,
                    max_exon_len,
                    (d1, a1, cnt_first, a2, cnt_alt),
                    out,
                );
            }
        }
    }
}

#[expect(
    clippy::too_many_arguments,
    reason = "internal MXE quartet match helper"
)]
fn find_mxe_for_acceptors(
    grp: (u8, SpliceStrand),
    adj: &FxHashMap<u32, EdgeList>,
    donors: &[u32],
    max_exon_len: u32,
    branches: (u32, u32, u32, u32, u32),
    out: &mut Vec<MutuallyExclusiveExonEvent>,
) {
    let (d1, a1, cnt_first, a2, cnt_alt) = branches;
    let idx_a = donors.partition_point(|&d| d <= a1);
    let idx_b = donors.partition_point(|&d| d <= a2);

    for &d1p in &donors[idx_a..] {
        if d1p >= a2 || (d1p - a1) > max_exon_len {
            break;
        }
        let Some(edges_a) = adj.get(&d1p) else {
            continue;
        };
        for &d2p in &donors[idx_b..] {
            if (d2p - a2) > max_exon_len {
                break;
            }
            let Some(edges_b) = adj.get(&d2p) else {
                continue;
            };
            emit_common_mxe_acceptors(
                grp,
                (d1, a1, d1p, a2, d2p),
                (cnt_first, cnt_alt),
                (edges_a, edges_b),
                out,
            );
        }
    }
}

fn emit_common_mxe_acceptors(
    grp: (u8, SpliceStrand),
    coords: (u32, u32, u32, u32, u32),
    in_counts: (u32, u32),
    out_edges: EdgePair<'_>,
    out: &mut Vec<MutuallyExclusiveExonEvent>,
) {
    let (d1, a1, d1p, a2, d2p) = coords;
    let (cnt_first, cnt_alt) = in_counts;
    let (edges_a, edges_b) = out_edges;
    for &(a3, cnt_down_first) in edges_a {
        if a3 <= d2p {
            continue;
        }
        if let Ok(pos) = edges_b.binary_search_by_key(&a3, |&(acc, _)| acc) {
            let cnt_down_alt = edges_b[pos].1;
            let sum_a = cnt_first + cnt_down_first;
            let sum_b = cnt_alt + cnt_down_alt;
            let denom = f64::from(sum_a) + f64::from(sum_b);
            let psi = if denom > 0.0 {
                f64::from(sum_a) / denom
            } else {
                0.0
            };
            out.push(MutuallyExclusiveExonEvent {
                chrom_id: grp.0,
                strand: grp.1,
                upstream_donor: d1,
                exon_a_start: a1,
                exon_a_end: d1p,
                exon_b_start: a2,
                exon_b_end: d2p,
                downstream_acceptor: a3,
                path_a_count: sum_a,
                path_b_count: sum_b,
                psi,
            });
        }
    }
}

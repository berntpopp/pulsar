//! `PULSAR_MEM_REPORT=1` diagnostics: heap bytes of each loaded index component and the process RSS
//! (`/proc/self/status`), printed to stderr. Off by default; never touches any output file.
#![expect(
    clippy::print_stderr,
    reason = "opt-in PULSAR_MEM_REPORT diagnostics go to stderr"
)]

use std::mem::size_of;

use crate::LoadedSplicedIndex;

/// `true` iff `PULSAR_MEM_REPORT` is set to a non-empty value other than `0`.
#[must_use]
pub fn enabled() -> bool {
    std::env::var("PULSAR_MEM_REPORT").is_ok_and(|v| !v.is_empty() && v != "0")
}

/// Print `VmRSS`/`VmHWM`/`RssAnon`/`RssFile` from `/proc/self/status` under `label`.
pub fn log_rss(label: &str) {
    if !enabled() {
        return;
    }
    let status = std::fs::read_to_string("/proc/self/status").unwrap_or_default();
    let keys = ["VmRSS:", "VmHWM:", "RssAnon:", "RssFile:"];
    let kv: Vec<String> = status
        .lines()
        .filter(|l| keys.iter().any(|k| l.starts_with(k)))
        .map(|l| l.split_whitespace().take(2).collect::<Vec<_>>().join("="))
        .collect();
    eprintln!("[mem] {label}: {} (kB)", kv.join(" "));
}

/// Heap bytes of each [`LoadedSplicedIndex`] component, as `(name, bytes)` rows.
#[must_use]
pub fn index_component_bytes(l: &LoadedSplicedIndex) -> Vec<(&'static str, usize)> {
    let ix = &l.index;
    let sum = |f: &dyn Fn(&pulsar_core::aligner::IndexedChrom) -> usize| -> usize {
        ix.chroms.iter().map(f).sum()
    };
    let jn = size_of::<(u32, u32, pulsar_core::splicing::SpliceStrand)>();
    let vw_heap: usize = ix
        .virtual_windows
        .iter()
        .map(|w| size_of_val::<[_]>(&w.segments))
        .sum();
    let q_heap: usize = l
        .q_txs
        .iter()
        .map(|q| {
            q.transcript_id.len()
                + q.gene_id.len()
                + q.gene_name.len()
                + size_of_val::<[_]>(&q.exons)
        })
        .sum();
    vec![
        ("hash.offsets", size_of_val::<[_]>(&ix.hash_index.offsets)),
        ("hash.records", size_of_val::<[_]>(&ix.hash_index.records)),
        ("chrom.ref_seq", sum(&|c| c.ref_seq.len())),
        // virtual only: untouched spare capacity is not resident
        (
            "chrom.ref_seq.spare_cap",
            sum(&|c| c.ref_seq.capacity() - c.ref_seq.len()),
        ),
        (
            "chrom.alt_bases",
            sum(&|c| size_of_val::<[_]>(&c.alt_bases)),
        ),
        ("chrom.blocks", sum(&|c| c.blocks.heap_bytes())),
        (
            "chrom.junctions",
            sum(&|c| (c.annotated_donors.len() + c.annotated_acceptors.len()) * jn),
        ),
        ("chrom.n_runs", sum(&|c| size_of_val::<[_]>(&c.n_runs))),
        (
            "virtual_windows",
            size_of_val::<[_]>(&ix.virtual_windows) + vw_heap,
        ),
        (
            "txs",
            l.txs
                .iter()
                .map(|t| size_of_val::<[_]>(&t.exons))
                .sum::<usize>()
                + size_of_val::<[_]>(&l.txs),
        ),
        ("q_txs", size_of_val::<[_]>(&l.q_txs) + q_heap),
        ("snps", size_of_val::<[_]>(&l.snps)),
    ]
}

/// Print [`index_component_bytes`] and the RSS after index load.
pub fn log_index(l: &LoadedSplicedIndex) {
    if !enabled() {
        return;
    }
    let rows = index_component_bytes(l);
    let total: usize = rows.iter().map(|r| r.1).sum();
    for (name, b) in rows {
        eprintln!("[mem] index {name}: {b} B");
    }
    eprintln!("[mem] index total: {total} B");
    log_rss("after index load");
}

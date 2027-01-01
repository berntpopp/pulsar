//! Run totals in two of STAR's file formats: `ReadsPerGene.out.tab` and `Log.final.out`.
//!
//! Written from STAR's manual and its output files. A fragment is counted for a gene if it has one
//! locus and its aligned blocks overlap the exons of exactly one gene.

use std::collections::BTreeMap;
use std::fmt::Write as _;

use rayon::prelude::*;

use crate::aligner::{AlignConfig, FragmentLocus, MateAlignment, VariantSplicedIndex};
use crate::aligner_exec::{has_many_loci, read1_is_rc, select_mates_to_merge};
use crate::config::LibraryStrand;
use crate::mate_ops::{OP_D, OP_I, OP_M, OP_N};
use crate::quant::GeneQuantIndex;
use crate::splicing::{SpliceStrand, intron_motif_code, sj_out::is_annotated_intron};

/// Columns 2 to 4 of `ReadsPerGene.out.tab`: any strand, read 1 sense, read 2 sense.
const STRANDS: [LibraryStrand; 3] = [
    LibraryStrand::Unstranded,
    LibraryStrand::Forward,
    LibraryStrand::Reverse,
];

/// Counts of a whole run; integer sums, so chunking and threads do not change them.
#[derive(Debug, Clone, Default)]
pub struct StarTally {
    /// Per column: fragments of each gene (by index).
    genes: [BTreeMap<u32, u64>; 3],
    no_feature: [u64; 3],
    ambiguous: [u64; 3],
    fragments: u64,
    unique: u64,
    multi: u64,
    read_bases: u64,
    // Below: uniquely mapped fragments only, both mates added up.
    mapped_bases: u64,
    mismatches: u64,
    /// `(bases, events)`.
    deletions: (u64, u64),
    insertions: (u64, u64),
    annotated_splices: u64,
    /// By intron motif: none, `GT/AG`, `GC/AG`, `AT/AC`.
    splices: [u64; 4],
}

impl StarTally {
    /// Add a chunk of aligned fragments; `read_len(i)` are the lengths of the reads of `mates[i]`.
    pub fn record(
        &mut self,
        (index, quant, cfg): (&VariantSplicedIndex, &GeneQuantIndex, &AlignConfig),
        mates: &[(Option<MateAlignment>, Option<MateAlignment>)],
        read_len: impl Fn(usize) -> (usize, usize) + Sync,
    ) {
        let parts: Vec<Self> = mates
            .par_chunks(1_024)
            .enumerate()
            .map(|(k, chunk)| {
                let mut part = Self::default();
                for (i, (m1, m2)) in chunk.iter().enumerate() {
                    let (l1, l2) = read_len(k * 1_024 + i);
                    part.fragments += 1;
                    part.read_bases += (l1 + l2) as u64;
                    let Some(m) = select_mates_to_merge(m1.as_ref(), m2.as_ref(), cfg) else {
                        continue;
                    };
                    if has_many_loci(m) {
                        part.multi += 1;
                        continue;
                    }
                    part.unique += 1;
                    part.count_gene(quant, m);
                    for (mate, len) in [(m.0, l1), (m.1, l2)] {
                        if let Some(mate) = mate {
                            part.count_alignment(index, mate, len);
                        }
                    }
                }
                part
            })
            .collect();
        for part in parts {
            self.merge(part);
        }
    }

    fn count_gene(
        &mut self,
        quant: &GeneQuantIndex,
        mates: (Option<&MateAlignment>, Option<&MateAlignment>),
    ) {
        let Some(chrom_id) = mates.0.or(mates.1).map(|m| m.chrom_id) else {
            return;
        };
        for (col, library) in STRANDS.into_iter().enumerate() {
            let loc = FragmentLocus {
                chrom_id,
                strand: library.transcript_strand(read1_is_rc(mates)),
                ..FragmentLocus::default()
            };
            match quant.best_mates_gene(&loc, mates) {
                (None, _) => self.no_feature[col] += 1,
                (Some(_), true) => self.ambiguous[col] += 1,
                (Some(g), false) => *self.genes[col].entry(g).or_default() += 1,
            }
        }
    }

    fn count_alignment(&mut self, index: &VariantSplicedIndex, m: &MateAlignment, len: usize) {
        let (mut pos, mut indel_bases) = (m.start_pos(), 0);
        for &(op, n) in m.cigar_ops(u32::try_from(len).unwrap_or(0)).as_slice() {
            let bases = u64::from(n);
            match op {
                OP_M => self.mapped_bases += bases,
                OP_I => self.insertions = (self.insertions.0 + bases, self.insertions.1 + 1),
                OP_D => self.deletions = (self.deletions.0 + bases, self.deletions.1 + 1),
                OP_N => self.count_splice(index, m.chrom_id, (pos, pos + n)),
                _ => {}
            }
            if matches!(op, OP_I | OP_D) {
                indel_bases += bases;
            }
            if matches!(op, OP_M | OP_D | OP_N) {
                pos += n;
            }
        }
        self.mismatches += u64::from(m.nm()).saturating_sub(indel_bases);
    }

    fn count_splice(&mut self, index: &VariantSplicedIndex, chrom_id: u8, (d, a): (u32, u32)) {
        let Some(chr) = index.chroms.get(usize::from(chrom_id)) else {
            return;
        };
        // Codes 1/2, 3/4 and 5/6 are one motif on the two strands.
        self.splices[usize::from(intron_motif_code(&chr.ref_seq, d, a).div_ceil(2))] += 1;
        let annotated = is_annotated_intron(chr, d, a, SpliceStrand::Unknown);
        self.annotated_splices += u64::from(annotated);
    }

    fn merge(&mut self, o: Self) {
        for (col, genes) in o.genes.into_iter().enumerate() {
            for (g, n) in genes {
                *self.genes[col].entry(g).or_default() += n;
            }
            self.no_feature[col] += o.no_feature[col];
            self.ambiguous[col] += o.ambiguous[col];
        }
        self.fragments += o.fragments;
        self.unique += o.unique;
        self.multi += o.multi;
        self.read_bases += o.read_bases;
        self.mapped_bases += o.mapped_bases;
        self.mismatches += o.mismatches;
        for (a, b) in [
            (&mut self.deletions, o.deletions),
            (&mut self.insertions, o.insertions),
        ] {
            *a = (a.0 + b.0, a.1 + b.1);
        }
        self.annotated_splices += o.annotated_splices;
        for (a, b) in self.splices.iter_mut().zip(o.splices) {
            *a += b;
        }
    }

    const fn unmapped(&self) -> u64 {
        self.fragments - self.unique - self.multi
    }

    /// `ReadsPerGene.out.tab`: four `N_` rows, then every gene, zeros included. `gtf_order` ranks the
    /// gene ids as STAR lists them, by first `exon` row; unranked genes follow in genome order.
    #[must_use]
    pub fn format_reads_per_gene(
        &self,
        quant: &GeneQuantIndex,
        gtf_order: &BTreeMap<String, usize>,
    ) -> String {
        let mut out = String::new();
        for (name, [a, b, c]) in [
            ("N_unmapped", [self.unmapped(); 3]),
            ("N_multimapping", [self.multi; 3]),
            ("N_noFeature", self.no_feature),
            ("N_ambiguous", self.ambiguous),
        ] {
            let _ = writeln!(out, "{name}\t{a}\t{b}\t{c}");
        }
        // A gene id on two chromosomes (X and Y in Ensembl) is one row, as in STAR.
        let (mut rows, mut row_of) = (Vec::<(&str, [u64; 3])>::new(), BTreeMap::new());
        for (i, g) in (0u32..).zip(&quant.genes) {
            let row = *row_of.entry(g.gene_id.as_str()).or_insert(rows.len());
            if row == rows.len() {
                rows.push((&g.gene_id, [0; 3]));
            }
            for (n, genes) in rows[row].1.iter_mut().zip(&self.genes) {
                *n += genes.get(&i).copied().unwrap_or(0);
            }
        }
        rows.sort_by_key(|(id, _)| gtf_order.get(*id).copied().unwrap_or(usize::MAX));
        for (id, [a, b, c]) in rows {
            let _ = writeln!(out, "{id}\t{a}\t{b}\t{c}");
        }
        out
    }

    /// `Log.final.out` without the time stamps, which would differ between equal runs, and without
    /// the chimeric section. pulsar gives no reason for an unmapped read, so all are `other`.
    #[must_use]
    pub fn format_log(&self) -> String {
        let pct = |n: u64| format!("{:.2}%", 100.0 * ratio(n, self.fragments));
        let per_base = |n: u64| format!("{:.2}%", 100.0 * ratio(n, self.mapped_bases));
        let mean = |(bases, events)| format!("{:.2}", ratio(bases, events));
        let n = |n: u64| n.to_string();
        let splices = self.splices;
        let rows = [
            // MultiQC shows these rates next to those of STAR; the file must say whose they are.
            (
                "Written by",
                "pulsar, not STAR: rates are not comparable".to_owned(),
            ),
            ("Number of input reads", n(self.fragments)),
            (
                "Average input read length",
                n(self.read_bases.checked_div(self.fragments).unwrap_or(0)),
            ),
            ("UNIQUE READS:", String::new()),
            ("Uniquely mapped reads number", n(self.unique)),
            ("Uniquely mapped reads %", pct(self.unique)),
            (
                "Average mapped length",
                mean((self.mapped_bases, self.unique)),
            ),
            ("Number of splices: Total", n(splices.iter().sum())),
            (
                "Number of splices: Annotated (sjdb)",
                n(self.annotated_splices),
            ),
            ("Number of splices: GT/AG", n(splices[1])),
            ("Number of splices: GC/AG", n(splices[2])),
            ("Number of splices: AT/AC", n(splices[3])),
            ("Number of splices: Non-canonical", n(splices[0])),
            ("Mismatch rate per base, %", per_base(self.mismatches)),
            ("Deletion rate per base", per_base(self.deletions.0)),
            ("Deletion average length", mean(self.deletions)),
            ("Insertion rate per base", per_base(self.insertions.0)),
            ("Insertion average length", mean(self.insertions)),
            ("MULTI-MAPPING READS:", String::new()),
            ("Number of reads mapped to multiple loci", n(self.multi)),
            ("% of reads mapped to multiple loci", pct(self.multi)),
            ("Number of reads mapped to too many loci", n(0)),
            ("% of reads mapped to too many loci", pct(0)),
            ("UNMAPPED READS:", String::new()),
            ("Number of reads unmapped: too many mismatches", n(0)),
            ("% of reads unmapped: too many mismatches", pct(0)),
            ("Number of reads unmapped: too short", n(0)),
            ("% of reads unmapped: too short", pct(0)),
            ("Number of reads unmapped: other", n(self.unmapped())),
            ("% of reads unmapped: other", pct(self.unmapped())),
        ];
        let mut out = String::new();
        for (name, value) in rows {
            let _ = if value.is_empty() {
                writeln!(out, "{name:>49}")
            } else {
                writeln!(out, "{:>49}\t{value}", format!("{name} |"))
            };
        }
        out
    }
}

/// `a / b`; 0 if `b` is 0.
#[expect(
    clippy::cast_precision_loss,
    reason = "read and base counts fit in f64"
)]
fn ratio(a: u64, b: u64) -> f64 {
    if b == 0 { 0.0 } else { a as f64 / b as f64 }
}

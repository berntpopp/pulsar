//! The one walk of a short-read [`MateAlignment`] over its exon blocks and inline indels: CIGAR
//! operations, read bases per block, and the consistency check every emitted record satisfies.
//!
//! An indel belongs to one block. A deletion that ends at a donor stays in the block before the
//! junction (`xM kD gN yM`), one that starts at an acceptor in the block after it (`xM gN kD yM`);
//! an insertion at a junction is written after it (`xM gN kI yM`).

use crate::aligner_mate::{MAX_MATE_SPANS, MateAlignment};
use crate::splicing::SpliceStrand;

/// BAM operation codes used here: `M I D N S`.
pub const OP_M: u8 = 0;
pub const OP_I: u8 = 1;
pub const OP_D: u8 = 2;
pub const OP_N: u8 = 3;
pub const OP_S: u8 = 4;

/// Two clips, [`MAX_MATE_SPANS`] blocks and the gaps between them, two indels with their extra `M`.
const MAX_OPS: usize = 2 * MAX_MATE_SPANS + 6;

/// CIGAR operations of a mate, read bases per block, and whether the mate's fields agree.
#[derive(Debug, Copy, Clone)]
pub struct MateOps {
    ops: [(u8, u32); MAX_OPS],
    len: usize,
    /// Read bases (`M` + `I`) of each block.
    pub block_read_bp: [u32; MAX_MATE_SPANS],
    /// Blocks, indels, clips and `r_end` describe one alignment of exactly `read_len` bases.
    pub consistent: bool,
}

impl MateOps {
    /// `(BAM operation code, length)` pairs; their query length is always the read length.
    #[must_use]
    pub fn as_slice(&self) -> &[(u8, u32)] {
        &self.ops[..self.len]
    }

    fn push(&mut self, op: u8, n: u32) {
        if n == 0 {
            return;
        }
        if let Some(last) = self.ops[..self.len].last_mut().filter(|o| o.0 == op) {
            last.1 += n;
        } else if let Some(slot) = self.ops.get_mut(self.len) {
            (*slot, self.len) = ((op, n), self.len + 1);
        } else {
            self.consistent = false;
        }
    }

    /// Append `n` read-consuming bases of block `i`, cut at the read end.
    fn push_read(&mut self, (op, n): (u8, u32), i: usize, q: &mut u32, read_len: u32) {
        let fit = n.min(read_len - *q);
        self.consistent &= fit == n;
        self.push(op, fit);
        self.block_read_bp[i] += fit;
        *q += fit;
    }
}

impl MateAlignment {
    /// CIGAR operations for a read of `read_len` bases. A mate whose fields disagree (`consistent`
    /// is false; the aligner never emits one) gets its leading part only, the rest soft-clipped:
    /// no base is ever written on a position that was not aligned.
    #[must_use]
    pub fn cigar_ops(&self, read_len: u32) -> MateOps {
        let mut out = MateOps {
            ops: [(OP_M, 0); MAX_OPS],
            len: 0,
            block_read_bp: [0; MAX_MATE_SPANS],
            consistent: self.span_cnt > 0,
        };
        let mut q = u32::from(self.r_start).min(read_len);
        out.push(OP_S, q);
        let (inds, n_ind) = self.indels_u16();
        let mut inds = inds[..n_ind].iter().peekable();
        let spans = self.spans_slice();
        for (i, sp) in spans.iter().enumerate() {
            if let Some(prev) = i.checked_sub(1).map(|p| spans[p]) {
                let gap = sp.start.saturating_sub(prev.end);
                out.consistent &= sp.start >= prev.end;
                let intron = self.junc_cnt > 0 || gap > 4;
                out.push(if intron { OP_N } else { OP_D }, gap);
            }
            let (mut g, last) = (sp.end.saturating_sub(sp.start), i + 1 == spans.len());
            while let Some(&&(r, d)) = inds.peek() {
                let k = u32::from(d.unsigned_abs());
                let walked = u32::from(r).saturating_sub(q);
                let del = if d > 0 { k } else { 0 };
                // An insertion at the block end opens the next block; a deletion that does not fit
                // before it starts there.
                if walked + del > g || (d < 0 && walked == g && !last) {
                    break;
                }
                out.consistent &= u32::from(r) >= q;
                out.push_read((OP_M, walked), i, &mut q, read_len);
                if d > 0 {
                    out.push(OP_D, k);
                } else {
                    out.push_read((OP_I, k), i, &mut q, read_len);
                }
                g -= walked + del;
                inds.next();
            }
            out.push_read((OP_M, g), i, &mut q, read_len);
        }
        out.consistent &= inds.peek().is_none() && q == u32::from(self.r_end_u16());
        out.push(OP_S, read_len - q);
        out
    }

    /// `XS` transcript strand: that of the first junction whose motif or annotation gives one.
    #[must_use]
    pub fn xs_strand(&self) -> Option<char> {
        self.junctions_slice().iter().find_map(|j| match j.strand {
            SpliceStrand::Forward => Some('+'),
            SpliceStrand::Reverse => Some('-'),
            SpliceStrand::Unknown | SpliceStrand::NonCanonical => None,
        })
    }

    /// Whether blocks, indels and clips describe one alignment of a `read_len`-base read inside a
    /// contig of `contig_len` bases.
    #[must_use]
    pub fn is_consistent(&self, read_len: usize, contig_len: usize) -> bool {
        self.end_pos() as usize <= contig_len
            && self.start_pos() < self.end_pos()
            && u32::try_from(read_len).is_ok_and(|n| self.cigar_ops(n).consistent)
    }

    /// Set `matched_bases` of every block to its read bases (the `AlignedSpan::q_len` cursor of the
    /// variant and ASE callers) and the junction anchors to those of the flanking blocks. Only a
    /// mate with an inline indel can differ from its reference lengths.
    pub(crate) fn sync_block_read_bases(&mut self, read_len: usize) {
        if self.indel_delta == 0 {
            return;
        }
        let ops = self.cigar_ops(u32::try_from(read_len).unwrap_or(0));
        let n = usize::from(self.span_cnt);
        for (sp, &bp) in self.spans[..n].iter_mut().zip(&ops.block_read_bp) {
            sp.matched_bases = u16::try_from(bp).unwrap_or(u16::MAX);
        }
        let j = usize::from(self.junc_cnt);
        crate::aligner_long_cigar::sync_junction_anchors(
            &self.spans[..n],
            &mut self.junctions[..j],
        );
    }
}

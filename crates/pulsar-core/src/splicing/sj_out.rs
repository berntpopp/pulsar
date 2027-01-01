//! STAR 9-column `SJ.out.tab` formatter (`--out-sj`, short-read only).
//!
//! Reads the raw reduced junction tensor (never `jaccard_rows`, which adds zero-split GTF introns
//! and pools paralogs). Columns follow STAR's specification:
//! 1. `chrom`
//! 2. intron first base (1-based: `donor_pos + 1`)
//! 3. intron last base (1-based: `acceptor_pos`)
//! 4. strand (`0` undefined, `1` `+`, `2` `-`)
//! 5. intron motif (`0` non-canonical, `1` `GT/AG`, `2` `CT/AC`, `3` `GC/AG`, `4` `CT/GC`, `5` `AT/AC`, `6` `GT/AT`)
//! 6. annotated (`0` novel, `1` annotated in GTF)
//! 7. uniquely mapping fragment count (`split - ambiguous`)
//! 8. multi-mapping fragment count (`ambiguous`)
//! 9. maximum spliced alignment overhang (`max_overhang`)

use std::fmt::Write as _;

use crate::aligner::IndexedChrom;

use super::{JunctionAcc, PackedJunctionKey, ReducedSpliceTensor, SpliceStrand};

/// Raw reduced splice-junction entry for STAR `SJ.out.tab` emission.
#[derive(Debug, Copy, Clone, PartialEq, Eq)]
pub struct RawSjEntry {
    pub key: PackedJunctionKey,
    pub acc: JunctionAcc,
    pub max_overhang: u16,
}

/// Convert [`SpliceStrand`] to STAR `SJ.out.tab` column 4 (`0` undefined, `1` `+`, `2` `-`).
#[inline]
#[must_use]
pub const fn star_strand(strand: SpliceStrand) -> u8 {
    match strand {
        SpliceStrand::Forward => 1,
        SpliceStrand::Reverse => 2,
        SpliceStrand::Unknown | SpliceStrand::NonCanonical => 0,
    }
}

/// Look up STAR `SJ.out.tab` column 5 intron motif code (`0..=6`) from `ref_seq` at 0-based
/// half-open intron `[donor_pos, acceptor_pos)`.
#[inline]
#[must_use]
pub fn intron_motif_code(ref_seq: &[u8], donor_pos: u32, acceptor_pos: u32) -> u8 {
    let (d, a) = (donor_pos as usize, acceptor_pos as usize);
    if a < d.saturating_add(4) || a > ref_seq.len() {
        return 0;
    }
    match (
        ref_seq[d] | 0x20,
        ref_seq[d + 1] | 0x20,
        ref_seq[a - 2] | 0x20,
        ref_seq[a - 1] | 0x20,
    ) {
        (b'g', b't', b'a', b'g') => 1, // GT/AG (+)
        (b'c', b't', b'a', b'c') => 2, // CT/AC (-)
        (b'g', b'c', b'a', b'g') => 3, // GC/AG (+)
        (b'c', b't', b'g', b'c') => 4, // CT/GC (-)
        (b'a', b't', b'a', b'c') => 5, // AT/AC (+)
        (b'g', b't', b'a', b't') => 6, // GT/AT (-)
        _ => 0,                        // non-canonical
    }
}

pub(crate) fn is_annotated_intron(
    chr: &IndexedChrom,
    donor: u32,
    acceptor: u32,
    strand: SpliceStrand,
) -> bool {
    let i = chr.annotated_donors.partition_point(|s| s.0 < donor);
    chr.annotated_donors[i..]
        .iter()
        .take_while(|s| s.0 == donor)
        .any(|&(_, a, st)| {
            a == acceptor
                && match strand {
                    SpliceStrand::Forward | SpliceStrand::Reverse => {
                        st == strand || st == SpliceStrand::Unknown
                    }
                    SpliceStrand::Unknown | SpliceStrand::NonCanonical => true,
                }
        })
}

fn sort_raw_sj(entries: &mut [RawSjEntry]) {
    entries.sort_unstable_by_key(|e| {
        (
            e.key.chrom_id(),
            e.key.donor_pos(),
            e.key.acceptor_pos(),
            star_strand(e.key.strand()),
            e.key.0,
        )
    });
}

/// Extract all observed junctions from a raw [`ReducedSpliceTensor`], deterministically sorted by
/// `(chrom_id, donor_pos, acceptor_pos, star_strand, raw_key)`.
#[must_use]
pub fn extract_raw_sj(tensor: &ReducedSpliceTensor) -> Vec<RawSjEntry> {
    let mut entries: Vec<RawSjEntry> = tensor
        .junctions
        .iter()
        .map(|(&key, &acc)| RawSjEntry {
            key,
            acc,
            max_overhang: tensor.max_overhang.get(key),
        })
        .collect();
    sort_raw_sj(&mut entries);
    entries
}

/// Format raw reduced splice junctions as STAR 9-column `SJ.out.tab` (no header, sorted
/// deterministically by chrom index, start, end, strand).
#[must_use]
pub fn format_sj_out_tab(chroms: &[IndexedChrom], entries: &[RawSjEntry]) -> String {
    let mut sorted = entries.to_vec();
    sort_raw_sj(&mut sorted);
    let mut out = String::with_capacity(sorted.len() * 48);
    for e in &sorted {
        let Some(chr) = chroms.get(usize::from(e.key.chrom_id())) else {
            continue;
        };
        let (donor, acceptor) = (e.key.donor_pos(), e.key.acceptor_pos());
        let start_1b = u64::from(donor) + 1;
        let end_1b = u64::from(acceptor);
        let strand = star_strand(e.key.strand());
        let motif = intron_motif_code(&chr.ref_seq, donor, acceptor);
        let annotated = u8::from(is_annotated_intron(chr, donor, acceptor, e.key.strand()));
        let unique = e.acc.split.saturating_sub(e.acc.ambiguous);
        let multi = e.acc.ambiguous;
        let _ = writeln!(
            out,
            "{}\t{start_1b}\t{end_1b}\t{strand}\t{motif}\t{annotated}\t{unique}\t{multi}\t{}",
            chr.name, e.max_overhang
        );
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::splicing::{
        AlignedSpan, CandidateJunction, HaplotypeTag, SpliceTensorConfig, SpliceTensorShard,
        reduce_splice_shards,
    };

    fn make_chrom(name: &str, len: usize, motifs: &[(usize, usize, &[u8; 4])]) -> IndexedChrom {
        let mut ref_seq = vec![b'A'; len];
        for &(d, a, m) in motifs {
            ref_seq[d] = m[0];
            ref_seq[d + 1] = m[1];
            ref_seq[a - 2] = m[2];
            ref_seq[a - 1] = m[3];
        }
        IndexedChrom {
            name: name.to_owned(),
            ref_seq,
            ..IndexedChrom::default()
        }
    }

    #[test]
    fn intron_motif_codes_cover_all_seven_star_values_and_bounds() {
        let mut chr = make_chrom(
            "chr1",
            400,
            &[
                (10, 50, b"GTAG"),
                (60, 100, b"CTAC"),
                (110, 150, b"GCAG"),
                (160, 200, b"CTGC"),
                (210, 250, b"ATAC"),
                (260, 300, b"GTAT"),
                (310, 350, b"AATT"),
            ],
        );
        // Lowercase soft-masked reference bases must classify identically.
        chr.ref_seq[10] = b'g';
        chr.ref_seq[49] = b'g';
        assert_eq!(intron_motif_code(&chr.ref_seq, 10, 50), 1);
        assert_eq!(intron_motif_code(&chr.ref_seq, 60, 100), 2);
        assert_eq!(intron_motif_code(&chr.ref_seq, 110, 150), 3);
        assert_eq!(intron_motif_code(&chr.ref_seq, 160, 200), 4);
        assert_eq!(intron_motif_code(&chr.ref_seq, 210, 250), 5);
        assert_eq!(intron_motif_code(&chr.ref_seq, 260, 300), 6);
        assert_eq!(intron_motif_code(&chr.ref_seq, 310, 350), 0);
        // Short intron (< 4 bp) and out-of-bounds return 0 without panicking.
        assert_eq!(intron_motif_code(&chr.ref_seq, 10, 13), 0);
        assert_eq!(intron_motif_code(&chr.ref_seq, 390, 410), 0);
    }

    #[test]
    fn hand_built_fixture_pins_coords_strand_motif_annotated_counts_and_overhang() {
        // chr1: 0-based [100, 200) GT/AG (+), annotated; [300, 420) CT/AC (-), novel;
        //       [500, 600) AATT (non-canonical), novel (3 fragments so it survives reduction).
        // chr2: [50, 150) GC/AG (+), annotated; [200, 300) AT/AC (+), novel.
        let mut chr1 = make_chrom(
            "chr1",
            700,
            &[
                (100, 200, b"GTAG"),
                (300, 420, b"CTAC"),
                (500, 600, b"AATT"),
            ],
        );
        chr1.annotated_donors = vec![(100, 200, SpliceStrand::Forward)];
        let mut chr2 = make_chrom("chr2", 400, &[(50, 150, b"GCAG"), (200, 300, b"ATAC")]);
        chr2.annotated_donors = vec![(50, 150, SpliceStrand::Forward)];

        let cfg = SpliceTensorConfig { min_anchor: 5 };
        let mut s1 = SpliceTensorShard::new_with_overhang(cfg, true);
        let mut s2 = SpliceTensorShard::new_with_overhang(cfg, true);

        // Fragment 1 on chr1 [100, 200) Forward: R1 unique (12, 40), R2 ambiguous (35, 30).
        // Deduped as 1 unique fragment; max_overhang = max(min(12,40), min(35,30)) = 30.
        let j1_r1 = CandidateJunction::new(100, 200, 12, 40, SpliceStrand::Forward);
        let mut j1_r2 = CandidateJunction::new(100, 200, 35, 30, SpliceStrand::Forward);
        j1_r2.ambiguous = true;
        s1.observe_raw(
            0,
            HaplotypeTag::Unknown,
            &[AlignedSpan::new(88, 100, 12)],
            &[j1_r1, j1_r2],
        );

        // Fragment 2 on chr1 [100, 200) Forward: ambiguous (22, 25) -> multi +1, overhang 22 < 30.
        let mut j2 = CandidateJunction::new(100, 200, 22, 25, SpliceStrand::Forward);
        j2.ambiguous = true;
        s2.observe_raw(0, HaplotypeTag::Unknown, &[], &[j2]);

        // Fragment on chr1 [300, 420) Reverse: unique (18, 9) -> overhang 9.
        let j3 = CandidateJunction::new(300, 420, 18, 9, SpliceStrand::Reverse);
        s2.observe_raw(0, HaplotypeTag::Unknown, &[], &[j3]);

        // 3 fragments on chr1 [500, 600) NonCanonical: overhangs 7, 15, 11 -> max 15.
        for ov in [7u16, 15, 11] {
            let jnc = CandidateJunction::new(500, 600, ov, ov + 10, SpliceStrand::NonCanonical);
            s1.observe_raw(0, HaplotypeTag::Unknown, &[], &[jnc]);
        }

        // Fragment on chr2 [50, 150) Forward: unique (25, 20) -> overhang 20.
        let j4 = CandidateJunction::new(50, 150, 25, 20, SpliceStrand::Forward);
        s1.observe_raw(1, HaplotypeTag::Unknown, &[], &[j4]);

        // Fragment on chr2 [200, 300) Forward: unique (14, 16) -> overhang 14.
        let j5 = CandidateJunction::new(200, 300, 14, 16, SpliceStrand::Forward);
        s2.observe_raw(1, HaplotypeTag::Unknown, &[], &[j5]);

        let tensor = reduce_splice_shards([s1, s2]);
        let entries = extract_raw_sj(&tensor);
        let text = format_sj_out_tab(&[chr1, chr2], &entries);
        let want = concat!(
            "chr1\t101\t200\t1\t1\t1\t1\t1\t30\n",
            "chr1\t301\t420\t2\t2\t0\t1\t0\t9\n",
            "chr1\t501\t600\t0\t0\t0\t3\t0\t15\n",
            "chr2\t51\t150\t1\t3\t1\t1\t0\t20\n",
            "chr2\t201\t300\t1\t5\t0\t1\t0\t14\n",
        );
        assert_eq!(text, want);
    }

    #[test]
    fn overhang_map_stays_unallocated_when_disabled() {
        let mut sh = SpliceTensorShard::new(SpliceTensorConfig::default());
        assert!(!sh.tracks_overhang());
        let j = CandidateJunction::new(100, 200, 20, 25, SpliceStrand::Forward);
        sh.observe_raw(0, HaplotypeTag::Unknown, &[], &[j]);
        let tensor = reduce_splice_shards([sh]);
        assert!(tensor.max_overhang.as_map().is_none());
    }

    #[test]
    fn annotated_check_respects_strand_and_ignores_unobserved_introns() {
        let mut chr = make_chrom("chr1", 300, &[(100, 200, b"GTAG")]);
        // Only annotated on Reverse strand, while observed junction is Forward -> annotated = 0.
        chr.annotated_donors = vec![
            (100, 200, SpliceStrand::Reverse),
            (50, 90, SpliceStrand::Forward), // unobserved annotated intron must NOT appear
        ];
        let mut sh = SpliceTensorShard::new_with_overhang(SpliceTensorConfig::default(), true);
        let j = CandidateJunction::new(100, 200, 10, 12, SpliceStrand::Forward);
        sh.observe_raw(0, HaplotypeTag::Unknown, &[], &[j]);
        let tensor = reduce_splice_shards([sh]);
        let text = format_sj_out_tab(&[chr], &extract_raw_sj(&tensor));
        assert_eq!(text, "chr1\t101\t200\t1\t1\t0\t1\t0\t10\n");
    }
}

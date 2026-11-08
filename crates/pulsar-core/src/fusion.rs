//! Discordant paired-end gene fusion discovery and TSV formatting (`#327`).
//!
//! Clusters unique (`NH == 1`, `MAPQ >= 30`) inter-chromosomal and long-range (`> 1 Mb`)
//! intra-chromosomal discordant paired-end alignments into canonical gene-pair or 10 kb
//! locus-bin fusion candidates while filtering out self-gene and paralog/pseudogene artifacts.

use std::collections::BTreeMap;
use std::fmt::Write as _;

use serde::{Deserialize, Serialize};

use crate::aligner::{FragmentLocus, MateAlignment};
use crate::quant::GeneQuantIndex;

const FUSION_BIN_BP: u32 = 10_000;
const MIN_INTRA_FUSION_DIST_BP: u32 = 1_000_000;
const MIN_FUSION_MAPQ: u8 = 30;

/// A candidate gene fusion supported by discordant paired-end RNA-seq fragments.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct FusionCandidate {
    pub chrom_a: u8,
    pub pos_a: u32,
    pub gene_a: String,
    pub chrom_b: u8,
    pub pos_b: u32,
    pub gene_b: String,
    pub discordant_pairs: u32,
    pub mean_mapq: u8,
    pub is_interchromosomal: bool,
}

#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
struct EndpointKey {
    chrom_id: u8,
    bin_or_gene: String,
    bin_idx: u32,
}

#[derive(Debug, Default)]
struct FusionClusterAcc {
    chrom_a: u8,
    pos_a_sum: u64,
    gene_a: String,
    chrom_b: u8,
    pos_b_sum: u64,
    gene_b: String,
    discordant_pairs: u32,
    mapq_sum: u64,
}

/// Detect candidate gene fusions from discordant paired-end alignments (`NH == 1`, `MAPQ >= 30`).
#[must_use]
pub fn detect_paired_fusions(
    mates: &[(Option<MateAlignment>, Option<MateAlignment>)],
    gene_index: Option<&GeneQuantIndex>,
    min_support: u32,
) -> Vec<FusionCandidate> {
    let min_pairs = min_support.max(2);
    let mut clusters: BTreeMap<(EndpointKey, EndpointKey), FusionClusterAcc> = BTreeMap::new();
    for (m1_opt, m2_opt) in mates {
        let (Some(m1), Some(m2)) = (m1_opt.as_ref(), m2_opt.as_ref()) else {
            continue;
        };
        if !is_eligible_fusion_pair(m1, m2) {
            continue;
        }
        let (ep1, pos1, id1) = resolve_endpoint(m1, gene_index);
        let (ep2, pos2, id2) = resolve_endpoint(m2, gene_index);
        if is_same_or_paralog(id1, &ep1.bin_or_gene, id2, &ep2.bin_or_gene) {
            continue;
        }
        let ((ka, pa), (kb, pb)) = if (ep1.chrom_id, ep1.bin_idx, &ep1.bin_or_gene, pos1)
            <= (ep2.chrom_id, ep2.bin_idx, &ep2.bin_or_gene, pos2)
        {
            ((ep1, pos1), (ep2, pos2))
        } else {
            ((ep2, pos2), (ep1, pos1))
        };
        let pair_mapq = u64::midpoint(u64::from(m1.mapq()), u64::from(m2.mapq()));
        let acc = clusters
            .entry((ka.clone(), kb.clone()))
            .or_insert_with(|| FusionClusterAcc {
                chrom_a: ka.chrom_id,
                gene_a: ka.bin_or_gene,
                chrom_b: kb.chrom_id,
                gene_b: kb.bin_or_gene,
                ..FusionClusterAcc::default()
            });
        acc.pos_a_sum += u64::from(pa);
        acc.pos_b_sum += u64::from(pb);
        acc.discordant_pairs += 1;
        acc.mapq_sum += pair_mapq;
    }
    finalize_fusion_candidates(clusters, min_pairs)
}

fn is_eligible_fusion_pair(m1: &MateAlignment, m2: &MateAlignment) -> bool {
    if m1.nh != 1 || m2.nh != 1 || m1.mapq() < MIN_FUSION_MAPQ || m2.mapq() < MIN_FUSION_MAPQ {
        return false;
    }
    m1.chrom_id != m2.chrom_id || m1.start_pos().abs_diff(m2.start_pos()) > MIN_INTRA_FUSION_DIST_BP
}

fn resolve_endpoint(
    m: &MateAlignment,
    gene_index: Option<&GeneQuantIndex>,
) -> (EndpointKey, u32, Option<u32>) {
    let pos = m.start_pos();
    let bin = pos.div_euclid(FUSION_BIN_BP);
    if let Some(gidx) = gene_index {
        let loc = FragmentLocus {
            chrom_id: m.chrom_id,
            start: pos,
            end: m.end_pos().max(pos + 1),
            is_spliced: m.junc_cnt > 0,
            edit_distance: m.edit_distance,
        };
        if let Some(gid) = gidx.lookup_fragment_gene(&loc)
            && let Some(g) = gidx.genes.get(gid as usize)
        {
            let label = if g.gene_name.is_empty() {
                g.gene_id.clone()
            } else {
                g.gene_name.clone()
            };
            let g_bin = g.start.div_euclid(FUSION_BIN_BP);
            return (
                EndpointKey {
                    chrom_id: m.chrom_id,
                    bin_or_gene: label,
                    bin_idx: g_bin,
                },
                pos,
                Some(gid),
            );
        }
    }
    let label = format!("loc_{}_{}", m.chrom_id, bin * FUSION_BIN_BP);
    (
        EndpointKey {
            chrom_id: m.chrom_id,
            bin_or_gene: label,
            bin_idx: bin,
        },
        pos,
        None,
    )
}

fn is_same_or_paralog(id1: Option<u32>, g1: &str, id2: Option<u32>, g2: &str) -> bool {
    if (id1.is_some() && id1 == id2) || g1.eq_ignore_ascii_case(g2) {
        return true;
    }
    let (u1, u2) = (g1.to_ascii_uppercase(), g2.to_ascii_uppercase());
    if u1.starts_with("HLA-") && u2.starts_with("HLA-") {
        return true;
    }
    is_paralog_or_antisense_suffix(&u1, &u2) || is_paralog_or_antisense_suffix(&u2, &u1)
}

fn is_paralog_or_antisense_suffix(base: &str, other: &str) -> bool {
    if base.len() < 3 || base.starts_with("LOC_") || base.starts_with("GENE") {
        return false;
    }
    let Some(rem) = other.strip_prefix(base) else {
        return false;
    };
    rem.starts_with("-AS")
        || rem
            .strip_prefix('P')
            .is_some_and(|s| !s.is_empty() && s.bytes().all(|b| b.is_ascii_digit()))
}

fn finalize_fusion_candidates(
    clusters: BTreeMap<(EndpointKey, EndpointKey), FusionClusterAcc>,
    min_pairs: u32,
) -> Vec<FusionCandidate> {
    let mut out = Vec::new();
    for (_, acc) in clusters {
        if acc.discordant_pairs < min_pairs {
            continue;
        }
        let n = u64::from(acc.discordant_pairs);
        let pos_a = u32::try_from(acc.pos_a_sum.div_euclid(n)).unwrap_or(0);
        let pos_b = u32::try_from(acc.pos_b_sum.div_euclid(n)).unwrap_or(0);
        let mean_mapq = u8::try_from(acc.mapq_sum.div_euclid(n).min(60)).unwrap_or(60);
        out.push(FusionCandidate {
            chrom_a: acc.chrom_a,
            pos_a,
            gene_a: acc.gene_a,
            chrom_b: acc.chrom_b,
            pos_b,
            gene_b: acc.gene_b,
            discordant_pairs: acc.discordant_pairs,
            mean_mapq,
            is_interchromosomal: acc.chrom_a != acc.chrom_b,
        });
    }
    out.sort_by(|a, b| {
        b.discordant_pairs.cmp(&a.discordant_pairs).then_with(|| {
            (a.chrom_a, a.pos_a, a.chrom_b, a.pos_b).cmp(&(b.chrom_a, b.pos_a, b.chrom_b, b.pos_b))
        })
    });
    out
}

/// Format [`FusionCandidate`] records as a deterministic TSV table.
#[must_use]
pub fn format_fusions_tsv(fusions: &[FusionCandidate], chrom_names: &[String]) -> String {
    let mut out = String::from(
        "chrom_a\tpos_a\tgene_a\tchrom_b\tpos_b\tgene_b\tdiscordant_pairs\tmean_mapq\tis_interchromosomal\n",
    );
    for f in fusions {
        let ca = chrom_names
            .get(usize::from(f.chrom_a))
            .cloned()
            .unwrap_or_else(|| format!("chr{}", f.chrom_a + 1));
        let cb = chrom_names
            .get(usize::from(f.chrom_b))
            .cloned()
            .unwrap_or_else(|| format!("chr{}", f.chrom_b + 1));
        let _ = writeln!(
            out,
            "{ca}\t{}\t{}\t{cb}\t{}\t{}\t{}\t{}\t{}",
            f.pos_a,
            f.gene_a,
            f.pos_b,
            f.gene_b,
            f.discordant_pairs,
            f.mean_mapq,
            f.is_interchromosomal
        );
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::aligner::{IndexContig, IndexTranscript, VariantSplicedIndex};
    use crate::aligner_long_cigar::orient_seq;
    use crate::phasing::{PhasingConfig, pair_to_pseudo_long, phase_long_alignments};
    use crate::quant::QuantTranscript;
    use crate::realign::RealignTier;
    use crate::splicing::{AlignedSpan, SpliceStrand};

    fn mk_mate(chrom_id: u8, start: u32, is_rc: bool, nh: u8) -> MateAlignment {
        let mut m = MateAlignment::single_span(
            (chrom_id, is_rc, RealignTier::Tier0HammingVcf),
            (0, 0, 0, 0),
            (0, 100),
            AlignedSpan::new(start, start + 100, 100),
        );
        m.nh = nh;
        m
    }

    fn mk_tx(id: &str, name: &str, chrom_id: u8, start: u32) -> QuantTranscript {
        QuantTranscript {
            transcript_id: id.into(),
            gene_id: id.into(),
            gene_name: name.into(),
            chrom_id,
            strand: SpliceStrand::Forward,
            exons: vec![(start, start + 2_000)],
        }
    }

    #[test]
    fn test_detect_paired_fusions_inter_and_intra_with_paralog_filter() {
        let txs = vec![
            mk_tx("ENSG1", "BCR", 0, 10_000),
            mk_tx("ENSG2", "GENE2", 1, 50_000),
            mk_tx("ENSG3", "BCRP1", 1, 90_000),
            mk_tx("ENSG4", "EML4", 0, 2_500_000),
        ];
        let gidx = GeneQuantIndex::build(2, &txs);
        let mut pairs = Vec::new();
        for i in 0..4u32 {
            pairs.push((
                Some(mk_mate(1, 50_100 + i * 10, true, 1)),
                Some(mk_mate(0, 10_200 + i * 10, false, 1)),
            ));
        }
        for i in 0..3u32 {
            pairs.push((
                Some(mk_mate(0, 10_300 + i * 10, false, 1)),
                Some(mk_mate(0, 2_500_500 + i * 10, true, 1)),
            ));
            pairs.push((
                Some(mk_mate(0, 10_300, false, 1)),
                Some(mk_mate(1, 90_300, true, 1)),
            ));
            pairs.push((
                Some(mk_mate(0, 10_300, false, 2)),
                Some(mk_mate(1, 50_300, true, 1)),
            ));
        }
        let fusions = detect_paired_fusions(&pairs, Some(&gidx), 3);
        assert_eq!(fusions.len(), 2);
        assert_eq!(
            (
                &fusions[0].gene_a[..],
                &fusions[0].gene_b[..],
                fusions[0].discordant_pairs,
                fusions[0].is_interchromosomal
            ),
            ("BCR", "GENE2", 4, true)
        );
        assert_eq!(
            (
                &fusions[1].gene_a[..],
                &fusions[1].gene_b[..],
                fusions[1].discordant_pairs,
                fusions[1].is_interchromosomal
            ),
            ("BCR", "EML4", 3, false)
        );
        let tsv = format_fusions_tsv(&fusions, &["chr22".into(), "chr9".into()]);
        assert!(tsv.contains("chr22\t10215\tBCR\tchr9\t50115\tGENE2\t4\t60\ttrue"));
    }

    fn build_non_repetitive_ref(len: usize) -> Vec<u8> {
        let mut s = Vec::with_capacity(len);
        let mut x = 0x9E37_79B9_7F4A_7C15_u64;
        for i in 0..len {
            x ^= x >> 12;
            x ^= x << 25;
            x ^= x >> 27;
            let mut b = b"ACGT"[((x.wrapping_mul(0x2545_F491_4F6C_DD1D) >> 62) & 3) as usize];
            if i >= 2 && s[i - 1] == b && s[i - 2] == b {
                b = match b {
                    b'A' => b'C',
                    b'C' => b'G',
                    b'G' => b'T',
                    _ => b'A',
                };
            }
            s.push(b);
        }
        s
    }

    fn push_spliced_cohort(
        ref_seq: &[u8],
        reads: &mut Vec<Vec<u8>>,
        alns: &mut Vec<Option<crate::aligner_long::LongReadAlignment>>,
    ) {
        for i in 0..4usize {
            let mut s = [&ref_seq[450..1_200], &ref_seq[1_400..1_750]].concat();
            if i < 2 {
                (s[50], s[750 + 300]) = (b'T', b'A');
            }
            let spans = vec![
                AlignedSpan::new(450, 1_200, 750),
                AlignedSpan::new(1_400, 1_750, 350),
            ];
            let junc = crate::splicing::CandidateJunction::new(
                1_200,
                1_400,
                750,
                350,
                SpliceStrand::Forward,
            );
            alns.push(Some(crate::aligner_long::LongReadAlignment {
                start: 450,
                end: 1_750,
                q_end: u32::try_from(s.len()).unwrap_or(0),
                mapq: 60,
                spans,
                junctions: vec![junc],
                ..crate::aligner_long::LongReadAlignment::default()
            }));
            reads.push(s);
        }
    }

    #[test]
    fn test_pair_to_pseudo_long_unsequenced_intron_gap_has_zero_exclusion_reads() {
        let mut ref_seq = build_non_repetitive_ref(2_400);
        (ref_seq[500], ref_seq[1_700]) = (b'A', b'C');
        ref_seq[1_200..1_202].copy_from_slice(b"GT");
        ref_seq[1_398..1_400].copy_from_slice(b"AG");
        let tx = IndexTranscript {
            chrom_id: 0,
            strand: SpliceStrand::Forward,
            exons: vec![(400, 1_200), (1_400, 1_900)],
        };
        let ctg = IndexContig {
            name: "chr1".into(),
            seq: ref_seq.clone(),
        };
        let idx = VariantSplicedIndex::build(&[ctg], &[], &[tx]);
        let (mut reads, mut alns) = (Vec::new(), Vec::new());
        for i in 0..4usize {
            let (mut r1, mut r2_f) = (ref_seq[450..550].to_vec(), ref_seq[1_650..1_750].to_vec());
            if i < 2 {
                (r1[50], r2_f[50]) = (b'T', b'A');
            }
            let r2_rc: Vec<u8> = orient_seq(&r2_f, true).into_owned();
            let tier = RealignTier::Tier0HammingVcf;
            let m1 = MateAlignment::single_span(
                (0, false, tier),
                (1, 1, 0, 0),
                (0, 100),
                AlignedSpan::new(450, 550, 100),
            );
            let m2 = MateAlignment::single_span(
                (0, true, tier),
                (1, 1, 0, 0),
                (0, 100),
                AlignedSpan::new(1_650, 1_750, 100),
            );
            let q = vec![b'I'; 100];
            let (pq, pseudo_aln) =
                pair_to_pseudo_long(Some(&m1), Some(&m2), (&r1, &q), (&r2_rc, &q), 1).unwrap();
            reads.push(pq);
            alns.push(Some(pseudo_aln));
        }
        push_spliced_cohort(&ref_seq, &mut reads, &mut alns);
        let rep = phase_long_alignments(&idx, &reads, &mut alns, &PhasingConfig::default());
        assert_eq!(rep.asj_rows.len(), 1);
        assert_eq!((rep.asj_rows[0].h1_exc, rep.asj_rows[0].h2_exc), (0, 0));
    }

    #[test]
    fn test_pair_to_pseudo_long_mate1_deletion_causes_zero_mate2_offset_drift() {
        let mut ref_seq = build_non_repetitive_ref(2_000);
        ref_seq[240] = b'A';
        ref_seq[950] = b'C';
        ref_seq[1_020] = b'G';
        let idx = VariantSplicedIndex::build(
            &[IndexContig {
                name: "chr1".into(),
                seq: ref_seq.clone(),
            }],
            &[],
            &[],
        );
        let (mut reads, mut alns) = (Vec::new(), Vec::new());
        for i in 0..8usize {
            let is_alt = i < 4;
            let mut r1 = ref_seq[200..300].to_vec();
            let mut r2_f = ref_seq[900..1_050].to_vec();
            if is_alt {
                r1.drain(50..52);
                r2_f[50] = b'T';
                r2_f[120] = b'A';
            }
            let r1_len = u8::try_from(r1.len()).unwrap_or(98);
            let r1_q = vec![b'I'; r1.len()];
            let r2_q = vec![b'I'; r2_f.len()];
            let r2_rc: Vec<u8> = orient_seq(&r2_f, true).into_owned();
            let m1 = MateAlignment::single_span(
                (0, false, RealignTier::Tier1AMicroWfa),
                (2, 2, 0, 0),
                (0, r1_len),
                AlignedSpan::new(200, 300, u16::from(r1_len)),
            );
            let m2 = MateAlignment::single_span(
                (0, true, RealignTier::Tier0HammingVcf),
                (2, 2, 0, 0),
                (0, 150),
                AlignedSpan::new(900, 1_050, 150),
            );
            let (pq, pseudo_aln) =
                pair_to_pseudo_long(Some(&m1), Some(&m2), (&r1, &r1_q), (&r2_rc, &r2_q), 2)
                    .unwrap();
            assert_eq!(pseudo_aln.spans[0].q_len(), u32::from(r1_len));
            assert_eq!(pseudo_aln.spans[1].q_len(), 150);
            reads.push(pq);
            alns.push(Some(pseudo_aln));
        }
        let rep = phase_long_alignments(&idx, &reads, &mut alns, &PhasingConfig::default());
        assert!(
            rep.variants
                .iter()
                .any(|v| v.pos_0b == 950 && v.alt_base == b'T')
        );
        assert!(
            rep.variants
                .iter()
                .any(|v| v.pos_0b == 1_020 && v.alt_base == b'A')
        );
        assert!(!rep.indels.is_empty() && rep.indels[0].delta_len == -2);
    }
}

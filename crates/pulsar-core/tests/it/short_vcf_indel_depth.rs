//! Indel `AD` and genotypes of `--out-vcf`: only fragments that can tell the alleles apart are REF
//! observations, and a site with a clear ALT is always written (QR1, QR2, QR5).

use pulsar_core::aligner::{
    AlignConfig, IndexContig, IndexSnp, IndexedChrom, MateAlignment, PairedStreamState,
    VariantSplicedIndex,
};
use pulsar_core::realign::RealignTier;
use pulsar_core::seq::PackedRead2Bit;
use pulsar_core::short_vcf::{ShortReadVcfAccumulator, ShortVcfConfig, format_short_read_vcf};
use pulsar_core::splicing::AlignedSpan;
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;

const READ: usize = 100;
/// Distance between two variant sites.
const STEP: usize = 1_000;

/// `[POS, REF, ALT, FILTER, GT, AD, GQ]` of each VCF row.
fn rows(acc: &ShortReadVcfAccumulator, chroms: &[IndexedChrom]) -> Vec<[String; 7]> {
    let recs = acc.finish(chroms, &ShortVcfConfig::default());
    let vcf = format_short_read_vcf(&recs, &[("c1".into(), chroms[0].ref_seq.len())], "S");
    (vcf.lines().filter(|l| !l.starts_with('#')))
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            let s: Vec<&str> = f[9].split(':').collect();
            [f[1], f[3], f[4], f[6], s[0], s[2], s[3]].map(String::from)
        })
        .collect()
}

fn index(seq: Vec<u8>) -> VariantSplicedIndex {
    let name = "c1".into();
    VariantSplicedIndex::build(&[IndexContig { name, seq }], &[], &[])
}

fn random(rng: &mut ChaCha8Rng, n: usize) -> Vec<u8> {
    (0..n).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect()
}

fn other(not: [u8; 2]) -> u8 {
    (b"ACGT".iter().copied())
        .find(|b| !not.contains(b))
        .unwrap_or(b'N')
}

/// Put the variant `kind` after base `p`: `(reference allele length, ALT allele)`.
fn plant(g: &mut [u8], p: usize, kind: (&str, usize), rng: &mut ChaCha8Rng) -> (usize, Vec<u8>) {
    let (name, n) = kind;
    match name {
        "ins" => {
            let mut alt = random(rng, n + 1);
            alt[0] = g[p];
            alt[1] = other([g[p + 1], g[p]]);
            alt[n] = other([g[p], g[p + 1]]);
            (1, alt)
        }
        "dup" => (1, g[p..=p + n].to_vec()),
        "del" => (n + 1, vec![g[p]]),
        _ => {
            // An 8-base homopolymer that grows ("hp+") or shrinks by `n`.
            g[p + 1..p + 9].fill(b'A');
            (g[p], g[p + 9]) = (b'C', b'G');
            let len = if name == "hp+" { 8 + n } else { 8 - n };
            (9, [vec![b'C'], vec![b'A'; len]].concat())
        }
    }
}

/// Fragments of mean depth 40 over the site from `haps`, in both orientations; mates overlap in
/// about half of them.
fn fragments(haps: [&[u8]; 2], rng: &mut ChaCha8Rng) -> Vec<(PackedRead2Bit, PackedRead2Bit)> {
    let q = [b'I'; READ];
    (0..160)
        .map(|i| {
            let hap = haps[i & 1];
            let len = rng.gen_range(READ + 10..300);
            let at = rng.gen_range(0..hap.len() - len);
            let left = PackedRead2Bit::from_ascii(&hap[at..at + READ], &q);
            let right = PackedRead2Bit::from_ascii(&hap[at + len - READ..at + len], &q).revcomp();
            if rng.gen_bool(0.5) {
                (left, right)
            } else {
                (right, left)
            }
        })
        .collect()
}

/// `(GT, AD, FILTER)` of the indel row at each of 6 sites, aligned with the real aligner.
fn call_sites(kind: (&str, usize), hom: bool) -> Vec<Option<(String, String, String)>> {
    let mut rng = ChaCha8Rng::seed_from_u64(0x5152_3031);
    let mut g = random(&mut rng, 7 * STEP);
    let sites: Vec<usize> = (1..7).map(|i| i * STEP).collect();
    let alleles: Vec<_> = (sites.iter())
        .map(|&p| plant(&mut g, p, kind, &mut rng))
        .collect();
    let mut pairs = Vec::new();
    for (&p, (ref_len, alt)) in sites.iter().zip(&alleles) {
        let (lo, hi) = (p - 350, p + 360);
        let alt_hap = [&g[lo..p], &alt[..], &g[p + ref_len..hi]].concat();
        let first = if hom { &alt_hap[..] } else { &g[lo..hi] };
        pairs.extend(fragments([first, &alt_hap], &mut rng));
    }
    let index = index(g);
    let mut mates = Vec::new();
    PairedStreamState::align_chunk(&index, &pairs, &AlignConfig::default(), &mut mates);
    let mut acc = ShortReadVcfAccumulator::new();
    let q = [b'I'; READ];
    for ((m1, m2), (r1, r2)) in mates.iter().zip(&pairs) {
        let pair = (m1.as_ref(), m2.as_ref());
        acc.observe_pair(&index.chroms, pair, (r1, r2), (&q, &q));
    }
    let rows = rows(&acc, &index.chroms);
    let near = |p: usize| {
        let mut hits = rows.iter().filter(|r| {
            let pos: usize = r[0].parse().unwrap_or(0);
            pos.abs_diff(p + 1) < 20 && r[1].len() != r[2].len()
        });
        hits.next().filter(|_| hits.next().is_none())
    };
    (sites.iter())
        .map(|&p| near(p).map(|r| (r[4].clone(), r[5].clone(), r[3].clone())))
        .collect()
}

const KINDS: [(&str, usize); 10] = [
    ("ins", 1),
    ("ins", 3),
    ("ins", 8),
    ("dup", 4),
    ("dup", 8),
    ("hp+", 1),
    ("hp-", 1),
    ("del", 1),
    ("del", 3),
    ("del", 12),
];

/// Reads that end or are clipped near a homozygous indel are no REF fragments.
#[test]
fn homozygous_indels_are_called_homozygous() {
    for kind in KINDS {
        for call in call_sites(kind, true) {
            let (gt, ad, filter) = call.unwrap_or_else(|| panic!("{kind:?}: not one row"));
            assert_eq!((&gt[..], &filter[..]), ("1/1", "PASS"), "{kind:?} AD {ad}");
        }
    }
}

/// The same rule leaves heterozygous indels heterozygous, and their REF and ALT depths balanced.
#[test]
fn heterozygous_indels_keep_balanced_depths() {
    for kind in KINDS {
        let mut sum = [0u32; 2];
        for call in call_sites(kind, false) {
            let (gt, ad, filter) = call.unwrap_or_else(|| panic!("{kind:?}: not one row"));
            assert_eq!((&gt[..], &filter[..]), ("0/1", "PASS"), "{kind:?} AD {ad}");
            let ad: Vec<u32> = ad.split(',').map(|n| n.parse().unwrap()).collect();
            (sum[0], sum[1]) = (sum[0] + ad[0], sum[1] + ad[1]);
        }
        let af = f64::from(sum[1]) / f64::from(sum[0] + sum[1]);
        assert!((0.4..0.6).contains(&af), "{kind:?}: ALT share {af:.3}");
    }
}

/// One hand-built 80-base mate from 40 that carries `gap` (`> 0` deleted, `< 0` inserted bases)
/// after its base 40 (anchor: reference position 79).
fn mate(refs: &[u8], gap: i8) -> (MateAlignment, PackedRead2Bit) {
    let del = usize::from(gap.max(0).unsigned_abs());
    let ins = usize::from((-gap.min(0)).unsigned_abs());
    let after = 80 + del;
    let seq = [
        &refs[40..80],
        &b"TTTTTTTT"[..ins],
        &refs[after..after + 40 - ins],
    ]
    .concat();
    let sp = AlignedSpan::new(40, u32::try_from(after + 40 - ins).unwrap_or(0), 80);
    let tier = if gap == 0 {
        RealignTier::Tier0HammingVcf
    } else {
        RealignTier::Tier1AMicroWfa
    };
    let mut m = MateAlignment::single_span((0, false, tier), (1, 1, 1, 0), (0, 80), sp);
    if gap != 0 {
        (m.indel_r_pos, m.indel_delta) = (40, gap);
    }
    (m, PackedRead2Bit::from_ascii(&seq, &[b'I'; 80]))
}

/// The indel rows after `n` hand-built mates of each `gap`.
fn gap_rows(gaps: &[(i8, usize)]) -> Vec<[String; 7]> {
    let refs = b"ACGGTCATGCAAGCTC".repeat(20); // no T next to the anchor: gaps stay in place
    let index = index(refs.clone());
    let mut acc = ShortReadVcfAccumulator::new();
    for &(gap, n) in gaps {
        let (m, r) = mate(&refs, gap);
        for _ in 0..n {
            acc.observe_mate(&index.chroms, &m, &r, &[b'I'; 80]);
        }
    }
    let mut rows = rows(&acc, &index.chroms);
    rows.retain(|r| r[1].len() > 1 || r[2].len() > 1);
    rows
}

/// QR5: an insertion and a deletion at one position. Carriers of the insertion cover the base after
/// the anchor and those of the deletion do not; neither are REF, and every fragment counts once.
#[test]
fn insertion_and_deletion_at_one_site_have_exact_depths() {
    for (reference, gt) in [(0, "1/2"), (1, "1/2")] {
        let rows = gap_rows(&[(-2, 14), (3, 12), (0, reference)]);
        assert_eq!(rows.len(), 1, "{rows:?}");
        let r = &rows[0];
        assert_eq!((r[1].len(), &r[4][..]), (4, gt), "{r:?}");
        assert_eq!(r[5], format!("{reference},14,12"), "{r:?}");
    }
    let het = gap_rows(&[(-2, 14), (0, 16)]);
    assert_eq!((&het[0][4][..], &het[0][5][..]), ("0/1", "16,14"));
    let het = gap_rows(&[(3, 14), (0, 16)]);
    assert_eq!((&het[0][4][..], &het[0][5][..]), ("0/1", "16,14"));
}

/// A gap that is not good enough for the ALT count (here a low-quality inserted base) does not
/// make its fragment a REF one.
#[test]
fn unreadable_insertion_is_no_reference_fragment() {
    let refs = b"ACGGTCATGCAAGCTC".repeat(20);
    let index = index(refs.clone());
    let mut acc = ShortReadVcfAccumulator::new();
    let (m, _) = mate(&refs, -2);
    for low in [false, true] {
        for _ in 0..12 {
            let mut q = [b'I'; 80];
            q[40] = if low { b'#' } else { b'I' };
            let seq = [&refs[40..80], b"TT", &refs[80..118]].concat();
            let r = PackedRead2Bit::from_ascii(&seq, &q);
            acc.observe_mate(&index.chroms, &m, &r, &q);
        }
    }
    let rows = rows(&acc, &index.chroms);
    let row = rows.iter().find(|r| r[2].len() > 1).unwrap();
    assert_eq!((&row[4][..], &row[5][..]), ("1/1", "0,12"));
}

/// QR2: two indels at one position at low depth: whatever the genotype, the site has a row, and
/// `PASS` only with `GQ >= 20`.
#[test]
fn compound_indel_site_never_vanishes() {
    for (a, b) in [(12, 3), (10, 3), (8, 4), (7, 3), (6, 5), (30, 3), (4, 4)] {
        let rows = gap_rows(&[(3, a), (5, b)]);
        assert_eq!(rows.len(), 1, "{a}+{b}: {rows:?}");
        let gq: u32 = rows[0][6].parse().unwrap();
        assert_eq!(
            rows[0][3],
            if gq < 20 { "LowGQ" } else { "PASS" },
            "{a}+{b}"
        );
        assert_ne!(rows[0][4], "0/1", "{a}+{b}: {rows:?}");
    }
}

/// QR1: a homozygous SNV with a few reads of a third base keeps its row.
#[test]
fn hom_snv_with_a_minor_third_base_never_vanishes() {
    let refs = b"ACGGTCATGCAAGCTC".repeat(20);
    let index = index(refs.clone());
    let p = 80; // reference A
    for (n, third) in [(20, 3), (30, 3), (30, 4), (60, 7), (100, 12), (27, 0)] {
        let mut acc = ShortReadVcfAccumulator::new();
        for i in 0..n + third {
            let (m, _) = mate(&refs, 0);
            let mut seq = refs[40..120].to_vec();
            seq[p - 40] = if i < n { b'G' } else { b'T' };
            let r = PackedRead2Bit::from_ascii(&seq, &[b'I'; 80]);
            acc.observe_mate(&index.chroms, &m, &r, &[b'I'; 80]);
        }
        let rows = rows(&acc, &index.chroms);
        assert_eq!(rows.len(), 1, "{n}+{third}");
        let (gt, gq) = (&rows[0][4], rows[0][6].parse::<u32>().unwrap());
        assert!(gt == "1/1" || gt == "1/2", "{n}+{third}: {gt}");
        assert_eq!(rows[0][3], if gq < 20 { "LowGQ" } else { "PASS" });
        assert!(gt == "1/1" || gq < 20, "{n}+{third}: confident {gt}");
    }
}

/// Hand-built 80-base mates over a 400-base reference: `(alignment, sequence, how many)`.
type Mates = Vec<(MateAlignment, Vec<u8>, usize)>;

/// A mate without an indel at `start`, or one that carries `gap` deleted or the `ins` inserted bases
/// from its base `at` on.
#[expect(clippy::cast_possible_truncation, reason = "80-base mates")]
fn gapped(refs: &[u8], start: u32, at: u16, gap: i8, ins: &[u8]) -> (MateAlignment, Vec<u8>) {
    let (from, del) = (start as usize, usize::from(gap.unsigned_abs()));
    let (p, n) = (from + usize::from(at), 80 - usize::from(at) - ins.len());
    let seq = [&refs[from..p], ins, &refs[p + del..p + del + n]].concat();
    let mut m = MateAlignment::single_span(
        (0, false, RealignTier::Tier0HammingVcf),
        (1, 1, 1, 0),
        (0, 80),
        AlignedSpan::new(start, start + (p + del + n - from) as u32, 80),
    );
    if del + ins.len() > 0 {
        (m.indel_r_pos, m.indel_delta) = (at, gap - ins.len() as i8);
    }
    (m, seq)
}

/// `[FILTER, GT, AD, GQ, PL]` of the indel rows of `mates`.
fn indel_rows(refs: &[u8], snps: &[IndexSnp], mates: &Mates) -> Vec<[String; 5]> {
    let (name, seq) = ("c1".into(), refs.to_vec());
    let index = VariantSplicedIndex::build(&[IndexContig { name, seq }], snps, &[]);
    let mut acc = ShortReadVcfAccumulator::new();
    let q = [b'I'; 80];
    for (m, seq, n) in mates {
        let r = PackedRead2Bit::from_ascii(seq, &q);
        for _ in 0..*n {
            acc.observe_mate(&index.chroms, m, &r, &q);
        }
    }
    let calls = acc.finish(&index.chroms, &ShortVcfConfig::default());
    let vcf = format_short_read_vcf(&calls, &[("c1".into(), refs.len())], "S");
    (vcf.lines().filter(|l| !l.starts_with('#')))
        .map(|l| l.split('\t').collect::<Vec<_>>())
        .filter(|f| f[3].len() > 1 || f[4].len() > 1)
        .map(|f| {
            let s: Vec<&str> = f[9].split(':').collect();
            [f[6], s[0], s[2], s[3], s[4]].map(String::from)
        })
        .collect()
}

/// 400 random bases with `at` written over them from 120 on.
fn reference(at: &[u8]) -> Vec<u8> {
    let mut refs = random(&mut ChaCha8Rng::seed_from_u64(0x5232), 400);
    refs[120..120 + at.len()].copy_from_slice(at);
    refs
}

fn call(rows: &[[String; 5]]) -> Vec<[&str; 3]> {
    rows.iter().map(|r| [&r[0][..], &r[1], &r[2]]).collect()
}

/// R2Q-1: depth and carriers are counted over the same span, that of the allele itself. One read
/// with a slipped repeat unit, whose allele only reads over the whole repeat can tell from REF, does
/// not take the REF fragments away.
#[test]
fn a_stray_read_does_not_define_the_span() {
    let refs = reference(&[b"GG", &b"CA".repeat(20)[..], b"TT"].concat());
    let mates = |stray: usize| -> Mates {
        let (reference, r) = gapped(&refs, 80, 0, 0, b"");
        let (ins, i) = gapped(&refs, 82, 40, 0, b"TGT");
        let (slip, s) = gapped(&refs, 82, 40, 0, b"CA");
        vec![(reference, r, 15), (ins, i, 15), (slip, s, stray)]
    };
    for stray in [0, 1, 2] {
        let rows = indel_rows(&refs, &[], &mates(stray));
        assert_eq!(call(&rows), [["PASS", "0/1", "15,15"]], "{stray}: {rows:?}");
    }
}

/// R2Q-1: the other haplotype of a het site can have an indel longer than those reported, as a gap or
/// a clip. Its reads are evidence against the reported one, not uninformative.
#[test]
fn a_haplotype_with_a_long_indel_is_no_missing_one() {
    let refs = reference(b"GG");
    let (short, s) = gapped(&refs, 82, 40, 2, b"");
    let (gap, g) = gapped(&refs, 82, 40, 20, b"");
    let mut left = gap;
    (left.indel_r_pos, left.indel_delta) = (0, 0);
    let mut right = left;
    (left.r_end, left.spans[0].end) = (40, 122);
    (right.r_start, right.spans[0].start) = (40, 142);
    for long in [gap, left] {
        let rows = indel_rows(
            &refs,
            &[],
            &vec![(short, s.clone(), 14), (long, g.clone(), 14)],
        );
        assert_eq!(call(&rows), [["PASS", "0/1", "14,14"]], "{rows:?}");
    }
    // Clipped behind the site only, the reads say nothing about it.
    let rows = indel_rows(&refs, &[], &vec![(short, s, 14), (right, g, 14)]);
    assert_eq!(call(&rows), [["PASS", "1/1", "0,14"]], "{rows:?}");
}

/// R2Q-2: reads of a REF haplotype with SNVs every 5 bases span the site, listed in `--vcf` or not.
#[test]
fn snvs_do_not_make_a_read_uninformative() {
    let refs = reference(b"GG");
    let (short, s) = gapped(&refs, 82, 40, 2, b"");
    let (plain, mut r) = gapped(&refs, 82, 0, 0, b"");
    let snps: Vec<IndexSnp> = (125..162)
        .step_by(5)
        .map(|p| {
            let alt_base = other([refs[p], refs[p]]);
            r[p - 82] = alt_base;
            let pos_0b = u32::try_from(p).unwrap();
            IndexSnp {
                chrom_id: 0,
                pos_0b,
                alt_base,
            }
        })
        .collect();
    let mates = vec![(short, s, 14), (plain, r, 14)];
    for known in [&snps[..], &[]] {
        let rows = indel_rows(&refs, known, &mates);
        assert_eq!(call(&rows), [["PASS", "0/1", "14,14"]], "{rows:?}");
    }
}

/// R2Q-3: in an SNV cluster the aligner places gaps in a few reads. They need the share of all
/// reads at the site that rules out `0/0`; elsewhere that of the informative ones does.
#[test]
fn gaps_in_an_snv_cluster_need_a_share_of_all_reads() {
    let refs = reference(b"GG");
    let (gap, clean) = gapped(&refs, 82, 40, 2, b"");
    let mut odd = clean.clone();
    for p in [10, 20, 60] {
        odd[p] = other([odd[p], odd[p]]);
    }
    let (whole, w) = gapped(&refs, 82, 0, 0, b"");
    let (ends, e) = gapped(&refs, 45, 0, 0, b"");
    for (seq, want) in [(clean, 1), (odd, 0)] {
        let mates = vec![(gap, seq, 4), (whole, w.clone(), 9), (ends, e.clone(), 30)];
        let rows = indel_rows(&refs, &[], &mates);
        assert_eq!(rows.len(), want, "{rows:?}");
    }
}

/// R2Q-4: no `PASS` below 8 informative fragments, and `GQ` stays the second smallest `PL`.
#[test]
fn few_informative_fragments_are_low_gq() {
    let refs = reference(b"GG");
    let (gap, g) = gapped(&refs, 82, 40, 2, b"");
    let (whole, w) = gapped(&refs, 82, 0, 0, b"");
    let (ends, e) = gapped(&refs, 45, 0, 0, b"");
    for (alt, reference, filter) in [
        (7, 0, "LowGQ"),
        (4, 3, "LowGQ"),
        (8, 0, "PASS"),
        (5, 3, "PASS"),
    ] {
        let mates = vec![
            (gap, g.clone(), alt),
            (whole, w.clone(), reference),
            (ends, e.clone(), 10),
        ];
        let rows = indel_rows(&refs, &[], &mates);
        assert_eq!(rows.len(), 1, "{alt}+{reference}");
        assert_eq!(rows[0][0], filter, "{rows:?}");
        let mut pl: Vec<u32> = rows[0][4].split(',').map(|x| x.parse().unwrap()).collect();
        pl.sort_unstable();
        let gq: u32 = rows[0][3].parse().unwrap();
        assert_eq!(
            (pl[0], pl[1].min(99), gq < 20),
            (0, gq, filter == "LowGQ"),
            "{rows:?}"
        );
    }
}

/// An indel in a repeat that starts at an exon's first base is normalized to the intron base before
/// it, which no spliced read covers: the reads that go on over the exon start count.
#[test]
fn a_repeat_at_the_exon_start_keeps_its_reference_reads() {
    let mut refs = reference(b"");
    refs[199..209].copy_from_slice(b"GAAAAAAAAC");
    let spliced = |del: usize| {
        let seq = [&refs[60..100], &refs[200 + del..240 + del]].concat();
        let (mut m, _) = gapped(&refs, 60, 0, 0, b"");
        (m.span_cnt, m.junc_cnt) = (2, 1);
        m.spans[0] = AlignedSpan::new(60, 100, 40);
        m.spans[1] = AlignedSpan::new(200, u32::try_from(240 + del).unwrap(), 40);
        if del > 0 {
            (m.indel_r_pos, m.indel_delta) = (47, 1);
        }
        (m, seq)
    };
    let (plain, p) = spliced(0);
    let (gap, s) = spliced(1);
    let het = vec![(plain, p, 14), (gap, s.clone(), 14)];
    let rows = indel_rows(&refs, &[], &het);
    assert_eq!(call(&rows), [["PASS", "0/1", "14,14"]], "{rows:?}");
    let rows = indel_rows(&refs, &[], &vec![(gap, s, 14)]);
    assert_eq!(call(&rows), [["PASS", "1/1", "0,14"]], "{rows:?}");
}

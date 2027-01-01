use super::*;
use crate::aligner::{IndexContig, VariantSplicedIndex};
use crate::realign::RealignTier;
use crate::short_vcf_genotype::triallelic_call;
use crate::short_vcf_span::{Carriers, RefDepth};
use crate::splicing::AlignedSpan;
use GenotypeCall::{Het, HomAlt, HomRef};
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;
use rustc_hash::FxHashMap;
fn make_test_chroms() -> (Vec<IndexedChrom>, Vec<IndexSnp>) {
    let mut seq: Vec<u8> = (0..400).map(|i| b"ACGT"[i & 3]).collect();
    (seq[50], seq[100], seq[150]) = (b'A', b'C', b'G');
    let s = |pos_0b, alt_base| IndexSnp {
        chrom_id: 0,
        pos_0b,
        alt_base,
    };
    let snps = vec![s(50, b'G'), s(100, b'T'), s(150, b'A')];
    let c = IndexContig {
        name: "chr1".into(),
        seq,
    };
    (VariantSplicedIndex::build(&[c], &snps, &[]).chroms, snps)
}
#[test]
fn target_panel_denovo_pair_dedup_and_vcf42_formatting() {
    let (chroms, snps) = make_test_chroms();
    let mut shard_a =
        ShortReadVcfAccumulator::from_target_snps(&chroms, &snps).with_uncovered_targets();
    let mut shard_b = ShortReadVcfAccumulator::from_target_snps(&chroms, &snps);
    assert_eq!(shard_a.target_sites.iter().map(Vec::len).sum::<usize>(), 3);
    let (ref_slice, qual) = (&chroms[0].ref_seq[40..120], vec![b'I'; 80]);
    let (sp, tier) = (AlignedSpan::new(40, 120, 80), RealignTier::Tier0HammingVcf);
    let m1 = MateAlignment::single_span((0, false, tier), (1, 1, 1, 0), (0, 80), sp);
    let m2 = MateAlignment::single_span((0, true, tier), (1, 1, 1, 0), (0, 80), sp);
    for i in 0..12u8 {
        let mut read_seq = ref_slice.to_vec();
        if i < 5 {
            read_seq[50 - 40] = b'G';
        }
        if i < 7 {
            read_seq[72 - 40] = b'C';
        }
        let r1 = PackedRead2Bit::from_ascii(&read_seq, &qual);
        let r2 = r1.revcomp();
        if i < 6 {
            shard_a.observe_pair(&chroms, (Some(&m1), Some(&m2)), (&r1, &r2), (&qual, &qual));
        } else {
            shard_b.observe_mate(&chroms, &m1, &r1, &qual);
        }
    }
    shard_a.merge(shard_b);
    let recs = shard_a.finish(&chroms, &ShortVcfConfig::default());
    assert_eq!(
        (recs.len(), recs[0].gt, recs[0].ref_count, recs[0].alt_count),
        (4, Het, 7, 5)
    );
    assert_eq!(
        (recs[1].gt, recs[1].pos_0b, recs[2].gt, recs[3].gt),
        (Het, 72, HomRef, Missing)
    );
    let vcf = format_short_read_vcf(&recs, &[("chr1".into(), 400)], "HG002");
    assert!(vcf.starts_with("##fileformat=VCFv4.2\n") && vcf.contains("0/1:12:7,5:"));
    assert!(vcf.contains(
        "chr1\t151\t.\tG\tA\t0\tPASS\tDP=0;AF=0.0000\tGT:DP:AD:GQ:PL\t./.:0:0,0:0:0,0,0"
    ));
    // By default a target site without a read is not written.
    shard_a.uncovered_targets = false;
    let covered = shard_a.finish(&chroms, &ShortVcfConfig::default());
    assert_eq!(covered, recs[..3]);
}
type Pair = (
    MateAlignment,
    Option<MateAlignment>,
    [PackedRead2Bit; 2],
    [Vec<u8>; 2],
);
const HOT: [u32; 4] = [2_000, 6_000, 11_000, 16_000];
/// Two random 100 kb contigs (with an `N` run and a soft-masked lowercase exon) plus het SNPs inside the expressed "exons".
fn synth_genome(rng: &mut ChaCha8Rng) -> (Vec<IndexedChrom>, Vec<IndexSnp>) {
    let contigs: Vec<IndexContig> = (0..2)
        .map(|c| {
            let mut seq: Vec<u8> = (0..100_000).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect();
            seq[9_000..9_040].fill(b'N');
            seq[6_200..6_600].make_ascii_lowercase();
            let name = format!("chr{c}");
            IndexContig { name, seq }
        })
        .collect();
    let snps = (0..48u8)
        .map(|i| IndexSnp {
            chrom_id: i & 1,
            pos_0b: HOT[usize::from(i >> 1) & 3] + rng.gen_range(0..1_200),
            alt_base: b"ACGT"[rng.gen_range(0..4)],
        })
        .collect();
    (VariantSplicedIndex::build(&contigs, &[], &[]).chroms, snps)
}
/// One mate: ref copy over `spans` with het alleles, 0.2% errors, 3'-biased low-quality tails, and
/// if `junk`, random soft-clip/indel records (bases then misalign: fine, the oracle shares parsing).
fn synth_mate(
    rng: &mut ChaCha8Rng,
    (chr, is_rc, junk): ((&IndexedChrom, u8), bool, bool),
    spans: &[(u32, u32)],
    het: &[(u32, u8)],
) -> (MateAlignment, PackedRead2Bit, Vec<u8>) {
    let (mut seq, mut qual) = (Vec::new(), Vec::new());
    for &(s, e) in spans {
        for g in s..e {
            let mut b = chr.0.ref_seq[g as usize].to_ascii_uppercase();
            if let Some(&(_, alt)) = het.iter().find(|h| h.0 == g) {
                b = alt;
            } else if rng.gen_bool(0.002) {
                b = b"ACGT"[rng.gen_range(0..4)];
            }
            let tail = f64::from(u8::try_from(seq.len()).unwrap_or(u8::MAX)) / 150.0;
            let low = rng.gen_bool(0.02 + 0.2 * tail.powi(4));
            seq.push(b);
            qual.push(if low { rng.gen_range(2..20) } else { 37 } + 33);
        }
    }
    let sp = |&(s, e): &(u32, u32)| AlignedSpan::new(s, e, u16::try_from(e - s).unwrap());
    let tier = RealignTier::Tier0HammingVcf;
    let mut clip = || {
        if junk {
            rng.gen_range(0..8u16).saturating_sub(5)
        } else {
            0
        }
    };
    let clip = (clip(), 150 - clip());
    let mut m = MateAlignment::single_span((chr.1, is_rc, tier), (1, 1, 1, 0), clip, sp(&spans[0]));
    for (i, s) in spans.iter().enumerate() {
        m.spans[i] = sp(s);
    }
    m.span_cnt = u8::try_from(spans.len()).unwrap();
    m.nh = if rng.gen_bool(0.05) { 2 } else { 1 };
    if junk && rng.gen_bool(0.1) {
        (m.indel_r_pos, m.indel_delta) = (rng.gen_range(20..130), rng.gen_range(-3..=3));
    }
    let read = PackedRead2Bit::from_ascii(&seq, &qual);
    if is_rc {
        qual.reverse();
        return (m, read.revcomp(), qual);
    }
    (m, read, qual)
}
/// A fragment: 70% from hot exons, 15% spliced R1, 5% unpaired, 2% mates on different contigs.
fn synth_pair(
    rng: &mut ChaCha8Rng,
    chroms: &[IndexedChrom],
    snps: &[IndexSnp],
    junk: bool,
) -> Pair {
    let cid = rng.gen_range(0..2u8);
    let start = if rng.gen_bool(0.7) {
        HOT[rng.gen_range(0..4)] + rng.gen_range(0..1_200)
    } else {
        rng.gen_range(0..98_000)
    };
    let alt_hap = rng.gen_bool(0.5);
    let het: Vec<(u32, u8)> = snps
        .iter()
        .filter(|s| alt_hap && s.chrom_id == cid)
        .map(|s| (s.pos_0b, s.alt_base))
        .collect();
    let r1_spans: Vec<(u32, u32)> = if rng.gen_bool(0.15) {
        let gap = start + 70 + rng.gen_range(200..800);
        vec![(start, start + 70), (gap, gap + 80)]
    } else {
        vec![(start, start + 150)]
    };
    let r1_rc = rng.gen_bool(0.5);
    let chr1 = (&chroms[usize::from(cid)], cid);
    let (m1, r1, q1) = synth_mate(rng, (chr1, r1_rc, junk), &r1_spans, &het);
    let cid2 = if rng.gen_bool(0.02) { cid ^ 1 } else { cid };
    let st2 = start + rng.gen_range(0..300);
    let chr2 = (&chroms[usize::from(cid2)], cid2);
    let (m2, r2, q2) = synth_mate(rng, (chr2, !r1_rc, junk), &[(st2, st2 + 150)], &het);
    let m2 = (!rng.gen_bool(0.05)).then_some(m2);
    (m1, m2, [r1, r2], [q1, q2])
}
/// Pre-fix `observe_pair`: hash every HQ base, ref-matching or not (the byte-identity oracle).
fn oracle_counts(
    acc: &ShortReadVcfAccumulator,
    chroms: &[IndexedChrom],
    pairs: &[Pair],
) -> FxHashMap<(u8, u32), [u32; 4]> {
    let mut map: FxHashMap<(u8, u32), [u32; 4]> = FxHashMap::default();
    for (m1, m2, [r1, r2], [q1, q2]) in pairs {
        let (mut b1, mut b2) = (
            [(0u32, 0u8, 0u8); MAX_PACKED_READ_LEN],
            [(0, 0, 0); MAX_PACKED_READ_LEN],
        );
        let mut ind = MateIndels::default();
        let n1 = acc.collect_mate_bases(chroms, m1, (r1, q1), (&mut b1, &mut ind));
        let n2 = m2.as_ref().map_or(0, |m| {
            acc.collect_mate_bases(chroms, m, (r2, q2), (&mut b2, &mut ind))
        });
        let (cid1, cid2) = (m1.chrom_id, m2.as_ref().map_or(0, |m| m.chrom_id));
        let s1 = without_end_bases(Some(m1), &b1[..n1]);
        let s2 = without_end_bases(m2.as_ref(), &b2[..n2]);
        let find = |s: &[(u32, u8, u8)], pos: u32| {
            let i = s.binary_search_by_key(&pos, |e| e.0).ok()?;
            (cid1 == cid2).then_some((s[i].1, s[i].2))
        };
        for &(pos, b, q) in s1 {
            if let Some(base) = find(s2, pos).map_or(Some(b), |o| mate_consensus((b, q), o)) {
                map.entry((cid1, pos)).or_insert([0; 4])[usize::from(base)] += 1;
            }
        }
        for &(pos, b, _) in s2.iter().filter(|e| find(s1, e.0).is_none()) {
            map.entry((cid2, pos)).or_insert([0; 4])[usize::from(b)] += 1;
        }
    }
    map
}
/// Pre-fix `finish` over the full per-base count map.
fn oracle_finish(
    acc: &ShortReadVcfAccumulator,
    counts_map: &FxHashMap<(u8, u32), [u32; 4]>,
    chroms: &[IndexedChrom],
    cfg: &ShortVcfConfig,
) -> Vec<ShortVcfRecord> {
    let mut out = Vec::new();
    let mut targets = BTreeMap::new();
    for (cid, sites) in (0u8..).zip(&acc.target_sites) {
        targets.extend(sites.iter().map(|&(pos, r, a)| ((cid, pos), (r, a))));
    }
    for (&(cid, pos), &(rb, ab)) in &targets {
        let Some(&counts) = counts_map.get(&(cid, pos)) else {
            continue;
        };
        let rc = base_to_idx(rb).map_or(0, |i| counts[i]);
        let ac = base_to_idx(ab).map_or(0, |i| counts[i]);
        let dp: u32 = counts.iter().sum();
        let (gt, gq, pl) = if dp < cfg.min_depth || rc + ac == 0 {
            (Missing, 0, [0, 0, 0])
        } else {
            compute_diploid_genotype_likelihoods(rc, ac)
        };
        let mut rec = ShortVcfRecord::new((cid, pos, rb, ab), (rc, ac, dp), (gt, gq, pl), true);
        let other = (0..4).filter(|&i| ![rb, ab].contains(&b"ACGT"[i]));
        let third = other.max_by_key(|&i| counts[i]).unwrap();
        if dp >= cfg.min_depth {
            rec.consider_second_alt(vec![b"ACGT"[third]], counts[third], cfg);
        }
        out.push(rec);
    }
    for (&loc, &counts) in counts_map {
        if !targets.contains_key(&loc)
            && let Some(rec) = build_denovo_record(chroms, loc, counts, cfg)
        {
            out.push(rec);
        }
    }
    out.sort_unstable_by_key(|r| (r.chrom_id, r.pos_0b, r.ref_base, r.alt_base));
    for block in out.chunk_by_mut(|a, b| a.chrom_id == b.chrom_id) {
        if let Some(chr) = chroms.get(usize::from(block[0].chrom_id)) {
            flag_chrom_rna_editing(chr, block);
        }
    }
    out
}
fn observe_all(acc: &mut ShortReadVcfAccumulator, chroms: &[IndexedChrom], pairs: &[Pair]) {
    for (m1, m2, [r1, r2], [q1, q2]) in pairs {
        acc.observe_pair(chroms, (Some(m1), m2.as_ref()), (r1, r2), (q1, q2));
    }
}
#[test]
fn vcf_is_byte_identical_to_hashing_every_base() {
    let (dflt, loose) = (
        ShortVcfConfig::default(),
        ShortVcfConfig {
            min_depth: 1,
            min_alt_count: 1,
            min_gq: 0,
            ..ShortVcfConfig::default()
        },
    );
    for seed in 0..6u64 {
        let mut rng = ChaCha8Rng::seed_from_u64(seed);
        let (chroms, snps) = synth_genome(&mut rng);
        let pairs: Vec<Pair> = (0..1_500)
            .map(|_| synth_pair(&mut rng, &chroms, &snps, true))
            .collect();
        let contigs: Vec<(String, usize)> = chroms
            .iter()
            .map(|c| (c.name.clone(), c.ref_seq.len()))
            .collect();
        for (targeted, cfg) in [(false, dflt), (true, dflt), (false, loose), (true, loose)] {
            let fresh = || {
                if targeted {
                    ShortReadVcfAccumulator::from_target_snps(&chroms, &snps)
                } else {
                    ShortReadVcfAccumulator::new()
                }
            };
            let (mut a, mut b) = (fresh(), fresh());
            let (left, right) = pairs.split_at(500);
            observe_all(&mut a, &chroms, right);
            observe_all(&mut b, &chroms, left);
            a.merge(b);
            let want = oracle_finish(&a, &oracle_counts(&a, &chroms, &pairs), &chroms, &cfg);
            assert!(
                want.iter().filter(|r| matches!(r.gt, Het | HomAlt)).count() > 5,
                "seed {seed}"
            );
            let finished = a.finish(&chroms, &cfg);
            let called_snvs: Vec<ShortVcfRecord> = finished
                .into_iter()
                .filter(|r| r.ref_allele.is_empty())
                .collect();
            let got = format_short_read_vcf(&called_snvs, &contigs, "S");
            let want = format_short_read_vcf(&want, &contigs, "S");
            assert_eq!(got, want, "seed {seed} targeted={targeted}");
        }
    }
}
/// The outermost aligned bases of a mate count neither as REF nor as ALT, next to a clip or not,
/// unless the other mate covers the position with an inner base.
#[test]
fn outermost_aligned_bases_are_no_evidence() {
    let (chroms, _) = make_test_chroms();
    let mate = |s: u32, clip: u16, odd: &[usize]| {
        let (sp, tier) = (
            AlignedSpan::new(s, s + 80, 80),
            RealignTier::Tier0HammingVcf,
        );
        let m = MateAlignment::single_span((0, false, tier), (1, 1, 1, 0), (clip, clip + 80), sp);
        let mut seq = vec![b'T'; usize::from(clip)];
        seq.extend_from_slice(&chroms[0].ref_seq[s as usize..s as usize + 80]);
        for &i in odd {
            seq[usize::from(clip) + i] = b"CATG"[(s as usize + i) & 3];
        }
        (m, PackedRead2Bit::from_ascii(&seq, &[]))
    };
    let counts = |(m1, r1): &(MateAlignment, _), (m2, r2): &(MateAlignment, _)| {
        let mut acc = ShortReadVcfAccumulator::new();
        acc.observe_pair(&chroms, (Some(m1), Some(m2)), (r1, r2), (&[], &[]));
        let alts: Vec<u32> = acc.site_counts.chrom_iter(0).map(|s| s.0).collect();
        (alts, acc.ref_deltas.chrom_iter(0).collect::<Vec<_>>())
    };
    let (ends, far) = (mate(200, 0, &[0, 1, 79]), mate(300, 2, &[0, 78, 79]));
    let (alts, refs) = counts(&ends, &far);
    assert_eq!(alts, [201, 378]);
    assert_eq!(refs, [(202, 1), (279, -1), (301, 1), (378, -1)]);
    assert_eq!(counts(&ends, &mate(190, 0, &[10])).0, [200]);
}
#[test]
fn denovo_memory_tracks_alt_sites_not_covered_bases() {
    let mut rng = ChaCha8Rng::seed_from_u64(7);
    let (chroms, snps) = synth_genome(&mut rng);
    let pairs: Vec<Pair> = (0..4_000)
        .map(|_| synth_pair(&mut rng, &chroms, &snps, false))
        .collect();
    let mut acc = ShortReadVcfAccumulator::new();
    observe_all(&mut acc, &chroms, &pairs);
    // hashbrown: one control byte per slot on top of the `(key, value)` tuple.
    let old = oracle_counts(&acc, &chroms, &pairs).len();
    let old_bytes = old * (size_of::<((u8, u32), [u32; 4])>() + 1);
    let new_bytes = acc.site_counts.entry_bytes()
        + acc.ref_deltas.entry_bytes()
        + acc.span_deltas.entry_bytes();
    eprintln!("covered {old}: old {old_bytes} B, new {new_bytes} B");
    assert!(
        new_bytes * 3 < old_bytes,
        "old {old_bytes} B, new {new_bytes} B"
    );
}

/// Q3 likelihood model: with no second-ALT read it is the biallelic model (up to rounding), and
/// clear mixtures give their genotype.
#[test]
fn triallelic_call_extends_the_biallelic_model() {
    for (r, a) in [(30, 0), (0, 30), (15, 15), (40, 8), (3, 60)] {
        let ((gt, _, pl), (gt3, _, pl3)) = (
            compute_diploid_genotype_likelihoods(r, a),
            triallelic_call([r, a, 0]),
        );
        assert_eq!(gt, gt3, "{r},{a}");
        assert!(
            (0..3).all(|i| pl[i].abs_diff(pl3[i]) <= 1),
            "{pl:?} {pl3:?}"
        );
    }
    let gt = |c| triallelic_call(c).0;
    assert_eq!(gt([0, 30, 30]), GenotypeCall::HetAlts);
    assert_eq!(gt([1, 20, 9]), GenotypeCall::HetAlts);
    assert_eq!(gt([30, 1, 30]), GenotypeCall::HetAlt2);
    assert_eq!(gt([0, 1, 60]), GenotypeCall::HomAlt2);
    assert_eq!(gt([0, 200, 3]), HomAlt);
    assert_eq!(gt([100, 100, 4]), Het);
    assert_eq!(triallelic_call([20, 10, 10]).1, 0); // three equal alleles: no diploid genotype
}

fn site_record(counts: [u32; 4], cfg: &ShortVcfConfig) -> Option<ShortVcfRecord> {
    build_denovo_record(&make_test_chroms().0, (0, 50), counts, cfg) // REF A
}

#[test]
fn compound_het_snv_is_one_multiallelic_record() {
    let cfg = ShortVcfConfig::default();
    let rec = site_record([0, 30, 0, 28], &cfg).unwrap();
    let row = format_short_read_vcf(&[rec], &[("chr1".into(), 400)], "S");
    let row: Vec<&str> = row.lines().last().unwrap().split('\t').collect();
    assert_eq!((row[3], row[4]), ("A", "C,T"));
    assert_eq!(row[7], "DP=58;AF=0.5172,0.4828");
    let f: Vec<&str> = row[9].split(':').collect();
    assert_eq!((f[0], f[1], f[2]), ("1/2", "58", "0,30,28"));
    let pl: Vec<u32> = f[4].split(',').map(|p| p.parse().unwrap()).collect();
    assert!(pl.len() == 6 && pl[4] == 0 && pl.iter().filter(|&&p| p >= 20).count() == 5);
    // Errors do not make a site multi-allelic; three real alleles are a row without a sure genotype.
    assert_eq!(site_record([0, 200, 0, 3], &cfg).unwrap().gt, HomAlt);
    assert_eq!(
        site_record([100, 100, 0, 4], &cfg).unwrap().second_alt,
        None
    );
    let three = site_record([20, 10, 0, 10], &cfg).unwrap();
    assert!(three.is_low_gq && three.gq == 0 && three.second_alt.is_some());
}

/// QR1: a minor third base never removes a clear variant. The model decides when it is listed: about
/// 1 read in 9 next to a homozygous ALT, 1 in 3 next to a het.
#[test]
fn second_alt_needs_a_share_not_a_count() {
    let cfg = ShortVcfConfig::default();
    for (n, sites) in [
        (20, [[0, 1, 0, 0], [1, 1, 0, 0]]),
        (60, [[0, 1, 0, 0], [1, 1, 0, 0]]),
        (200, [[0, 1, 0, 0], [1, 1, 0, 0]]),
    ] {
        for (site, (lo, hi)) in sites.iter().zip([(0.08, 0.16), (0.27, 0.36)]) {
            let is_het = site[0]; // one of two alleles
            let mut listed_at = None;
            for third in 0..=(n >> 1) {
                let mut counts = site.map(|c| c * ((n - third) >> is_het));
                counts[3] = third;
                let r = site_record(counts, &cfg).expect("clear variant");
                assert_eq!(r.is_low_gq, r.gq < cfg.min_gq, "{counts:?}");
                if r.second_alt.is_some() {
                    listed_at.get_or_insert(f64::from(third) / f64::from(n));
                }
            }
            let share = listed_at.expect("a real second ALT is listed");
            assert!((lo..hi).contains(&share), "n {n} {site:?}: {share}");
        }
    }
    // An uncertain zygosity is visible as such.
    let r = site_record([3, 30, 0, 0], &cfg).unwrap();
    assert!(r.is_low_gq && r.gq < 20);
    let row = format_short_read_vcf(&[r], &[("chr1".into(), 400)], "S");
    assert!(row.contains("##FILTER=<ID=LowGQ,") && row.contains("\tLowGQ\t"));
}

/// Two indels at one position: one record with a shared REF, `1/2`, `AD` summing to the depth.
#[test]
fn compound_het_indels_are_one_multiallelic_record() {
    let cfg = ShortVcfConfig::default();
    let key = |r: &str, a: &str| (0u8, 90u32, r.as_bytes().to_vec(), a.as_bytes().to_vec());
    let (d3, d6, i2) = (key("TCCC", "T"), key("TCCCGCC", "T"), key("T", "TAA"));
    // ALT fragments per indel, and REF ones.
    let run = |keys: &[(&SrIndelKey, u32)], reference: u32| {
        let carriers = |&(k, fragments): &(_, u32)| {
            let mut c = Carriers::default();
            c.fragments = fragments;
            (k, c)
        };
        let keys: Vec<_> = keys.iter().map(carriers).collect();
        let keys: Vec<_> = keys.iter().map(|(k, c)| (*k, c)).collect();
        let depth = RefDepth {
            vs_first: reference,
            vs_two: reference,
        };
        let r = build_indel_site(&keys, depth, (&[], 60), &cfg)?;
        let alt = |b: &[u8]| String::from_utf8(b.to_vec()).unwrap();
        let ad = (
            r.ref_count,
            r.alt_count,
            r.second_alt.as_ref().map(|b| b.count),
        );
        let alts = (
            alt(&r.alt_allele),
            r.second_alt.as_ref().map(|b| alt(&b.allele)),
        );
        Some((r.gt.as_vcf_str(), alt(&r.ref_allele), alts, ad))
    };
    let tri = |r: &str, a: &str, b: &str, ad: (u32, u32, u32)| {
        let alts = (a.to_owned(), Some(b.to_owned()));
        Some(("1/2", r.to_owned(), alts, (ad.0, ad.1, Some(ad.2))))
    };
    assert_eq!(
        run(&[(&d3, 30), (&d6, 28)], 0),
        tri("TCCCGCC", "TGCC", "T", (0, 30, 28))
    );
    assert_eq!(
        run(&[(&i2, 30), (&d3, 28)], 0),
        tri("TCCC", "TAACCC", "T", (0, 30, 28))
    );
    // Stutter next to a homozygous or heterozygous deletion does not add a record.
    let one = |r: &str, gt, ad: (u32, u32)| {
        Some((gt, r.to_owned(), ("T".to_owned(), None), (ad.0, ad.1, None)))
    };
    let hom = [(&d3, 120), (&d6, 3)];
    assert_eq!(run(&hom, 0), one("TCCC", "1/1", (0, 120)));
    let het = [(&d3, 30), (&d6, 3)];
    assert_eq!(run(&het, 30), one("TCCC", "0/1", (30, 30)));
}

/// A target site whose reads carry another ALT reports it instead of a confident `1/1` or `./.`.
#[test]
fn target_site_reports_a_supported_other_alt() {
    let cfg = ShortVcfConfig::default();
    let run = |counts| {
        let r = target_record((0, 50), (b'A', b'G'), counts, &cfg);
        (r.gt.as_vcf_str(), r.second_alt.map(|b| (b.allele, b.count)))
    };
    assert_eq!(run([0, 0, 20, 20]), ("1/2", Some((b"T".to_vec(), 20))));
    assert_eq!(run([0, 0, 0, 20]), ("2/2", Some((b"T".to_vec(), 20))));
    assert_eq!(run([20, 0, 20, 1]), ("0/1", None));
    // #403: biallelic `--vcf` target sites at DP=8..15 with GQ < 20 stay PASS, while a target site
    // disrupted into a low-GQ multi-allelic call by a third allele still flags LowGQ.
    assert!(!target_record((0, 50), (b'A', b'G'), [0, 0, 8, 0], &cfg).is_low_gq);
    assert!(!target_record((0, 50), (b'A', b'G'), [4, 0, 4, 0], &cfg).is_low_gq);
    assert!(target_record((0, 50), (b'A', b'G'), [10, 0, 10, 10], &cfg).is_low_gq);
}

/// Audit #5: a 5'-soft-clipped mate with 2 indels where `indels[0].0 < r_start` must still apply
/// `indels[1]` in `collect_mate_bases` instead of shifting every subsequent base out of frame.
#[test]
fn collect_mate_bases_advances_past_soft_clipped_first_indel() {
    use crate::realign::RealignTier;
    let ref_seq = b"ACGTACGTACGTTGCATGCATGCAAGTCGATCGTACGTTAGCTAACGTTAGC".to_vec();
    let idx = VariantSplicedIndex::build(
        &[IndexContig {
            name: "chr1".into(),
            seq: ref_seq.clone(),
        }],
        &[],
        &[],
    );
    // 4-bp 5' soft clip + ref[10..26] + 2-bp deletion of ref[26..28] + ref[28..48].
    let seq = [&b"NNNN"[..], &ref_seq[10..26], &ref_seq[28..48]].concat();
    let qual = vec![b'I'; seq.len()];
    let read = PackedRead2Bit::from_ascii(&seq, &qual);
    let mut mate = MateAlignment::single_span(
        (0, false, RealignTier::Tier1AMicroWfa),
        (1, 0, 0, 0),
        (4, u16::try_from(seq.len()).unwrap_or(0)),
        AlignedSpan::new(10, 48, 36),
    );
    (mate.indel_r_pos, mate.indel_delta) = (2, 1); // stale soft-clipped indel before r_start=4
    mate.set_extra_indel(20, 2); // real 2-bp deletion at r_pos=20 (g_pos=26)
    let mut acc = ShortReadVcfAccumulator::new();
    for _ in 0..12 {
        acc.observe_mate(&idx.chroms, &mate, &read, &qual);
    }
    let recs = acc.finish(&idx.chroms, &ShortVcfConfig::default());
    let snvs: Vec<_> = recs.iter().filter(|r| r.ref_allele.is_empty()).collect();
    let indels: Vec<_> = recs.iter().filter(|r| !r.ref_allele.is_empty()).collect();
    assert!(
        snvs.is_empty(),
        "stale indel shifted bases into false SNVs: {snvs:?}"
    );
    assert_eq!(indels.len(), 1);
    assert_eq!(indels[0].gt, HomAlt);
}

/// Issue #406: gap-free reads ending 1–4 bp past (or starting 1–4 bp before) a called `1/1`
/// deletion or insertion must not emit false `0/1 PASS` SNVs, while `--vcf` target SNVs and
/// interior-supported real SNVs stay intact.
#[test]
fn hom_indel_end_of_read_mismatches_do_not_emit_false_snvs_on_either_side() {
    let mut ref_seq = Vec::with_capacity(240);
    let mut s = 0x243f_6a88_85a3_08d3u64;
    for _ in 0..240 {
        s = s.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
        ref_seq.push(b"ACGT"[usize::try_from((s >> 32) & 3).unwrap_or(0)]);
    }
    ref_seq[116..128].copy_from_slice(b"ACTAGCGATCTG");
    for is_ins in [false, true] {
        check_indel_shadow_case(&ref_seq, is_ins);
    }
}

fn shadow_mate(gs: u32, ge: u32) -> MateAlignment {
    MateAlignment::single_span(
        (0, false, RealignTier::Tier0HammingVcf),
        (1, 0, 0, 0),
        (0, 60),
        AlignedSpan::new(gs, ge, 58),
    )
}

fn check_indel_shadow_case(ref_seq: &[u8], is_ins: bool) {
    let flip = |b: u8| if b == b'A' { b'C' } else { b'A' };
    let hap = if is_ins {
        [&ref_seq[..121], b"AT", &ref_seq[121..]].concat()
    } else {
        [&ref_seq[..121], &ref_seq[123..]].concat()
    };
    let snp = IndexSnp {
        chrom_id: 0,
        pos_0b: 122,
        alt_base: flip(ref_seq[122]),
    };
    let ctg = IndexContig {
        name: "chr1".into(),
        seq: ref_seq.to_vec(),
    };
    let idx = VariantSplicedIndex::build(&[ctg], &[snp], &[]);
    let mut acc = ShortReadVcfAccumulator::from_target_snps(&idx.chroms, &[snp]);
    let q60 = [b'I'; 60];
    let mut span_m = shadow_mate(90, if is_ins { 148 } else { 152 });
    (span_m.indel_r_pos, span_m.indel_delta) = (31, if is_ins { -2 } else { 2 });
    let mut snv_s = hap[90..150].to_vec();
    snv_s[if is_ins { 38 } else { 34 }] = flip(ref_seq[126]);
    let h5 = if is_ins { 122 } else { 118 };
    let reads = [
        (20, span_m, PackedRead2Bit::from_ascii(&hap[90..150], &q60)),
        (
            15,
            shadow_mate(64, 124),
            PackedRead2Bit::from_ascii(&hap[64..124], &q60),
        ),
        (
            15,
            shadow_mate(120, 180),
            PackedRead2Bit::from_ascii(&hap[h5..h5 + 60], &q60),
        ),
        (12, span_m, PackedRead2Bit::from_ascii(&snv_s, &q60)),
    ];
    for (n, m, r) in &reads {
        for _ in 0..*n {
            acc.observe_mate(&idx.chroms, m, r, &q60);
        }
    }
    let recs = acc.finish(&idx.chroms, &ShortVcfConfig::default());
    assert!(
        recs.iter()
            .any(|r| !r.ref_allele.is_empty() && r.gt == HomAlt)
    );
    assert!(recs.iter().any(|r| r.is_target_site && r.pos_0b == 122));
    assert!(
        recs.iter()
            .any(|r| !r.is_target_site && r.ref_allele.is_empty() && r.pos_0b == 126)
    );
    let bad: Vec<_> = recs
        .iter()
        .filter(|r| r.ref_allele.is_empty() && !r.is_target_site && r.pos_0b != 126)
        .collect();
    assert!(bad.is_empty(), "false SNVs (is_ins={is_ins}): {bad:?}");
}

#[test]
fn call_preset_sensitive_recovers_low_depth_snps_and_min_af_gates_low_vaf() {
    use crate::config::{CallPreset, ShortVcfParams};
    let dflt = ShortVcfConfig::default();
    assert_eq!(dflt, ShortVcfConfig::from(ShortVcfParams::default()));
    assert_eq!(dflt, ShortVcfConfig::from(CallPreset::Balanced));
    let sens = ShortVcfConfig::from(CallPreset::Sensitive);
    assert_eq!(
        (sens.min_depth, sens.min_alt_count, sens.min_gq),
        (4, 2, 12)
    );
    // DP=4..7 SNPs filtered out by default (min_depth=8) are recovered by Sensitive.
    for (counts, want_gt, low_gq) in [
        ([2, 2, 0, 0], Het, false),
        ([0, 4, 0, 0], HomAlt, true), // BB(rho=0.02) gives GQ=11 < 12 at 0/4
        ([0, 5, 0, 0], HomAlt, false),
        ([2, 3, 0, 0], Het, false),
        ([3, 3, 0, 0], Het, false),
        ([3, 4, 0, 0], Het, false),
    ] {
        assert!(site_record(counts, &dflt).is_none(), "default: {counts:?}");
        let r = site_record(counts, &sens).expect("sensitive recovers DP=4..7");
        assert_eq!((r.gt, r.is_low_gq), (want_gt, low_gq), "{counts:?}");
    }
    // min_af > 0.0 deterministically filters calls below the AF floor while default (0.0) keeps them.
    let low_af = [32, 8, 0, 0]; // AF = 8/40 = 0.20
    assert!(site_record(low_af, &dflt).is_some());
    let af_cut = ShortVcfConfig {
        min_af: 0.25,
        ..dflt
    };
    assert!(site_record(low_af, &af_cut).is_none());
    assert!(site_record([30, 10, 0, 0], &af_cut).is_some());
    let strict = ShortVcfConfig::from(CallPreset::Strict);
    assert!(site_record([5, 5, 0, 0], &strict).is_none(), "DP=10 < 12");
    assert!(site_record(low_af, &strict).is_none(), "AF=0.20 < 0.25");
    assert!(site_record([10, 10, 0, 0], &strict).is_some());
}

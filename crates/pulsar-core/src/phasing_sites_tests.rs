//! Tests for long-read candidate genotyping & observation packing (`phasing_sites.rs`).

use super::*;
use crate::splicing::SpliceStrand;
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;

#[test]
fn het_read_obs_matches_a_per_site_walk() {
    let mut rng = ChaCha8Rng::seed_from_u64(37);
    let n_sites = 40;
    let per_read: Vec<Vec<u64>> = (0..300)
        .map(|_| {
            let n = rng.gen_range(0..12);
            (0..n)
                .map(|_| rng.gen_range(0..n_sites) << 1 | rng.gen_range(0..2))
                .collect()
        })
        .collect();
    let het_idx: Vec<usize> = (0..n_sites)
        .map(|s| {
            if rng.gen_bool(0.4) {
                usize::try_from(s).unwrap_or(usize::MAX)
            } else {
                usize::MAX
            }
        })
        .collect();
    // The v0.21 order: transpose to sites, then push each het site's reads in read order.
    let mut want: ReadVarObs = vec![Vec::new(); per_read.len()];
    for (s, &v) in het_idx.iter().enumerate().filter(|e| *e.1 != usize::MAX) {
        for (r, obs) in per_read.iter().enumerate() {
            for &o in obs.iter().filter(|&&o| (o >> 1) as usize == s) {
                want[r].push((v, o & 1 == 1));
            }
        }
    }
    let mut flat = FlatReadObs {
        data: Vec::new(),
        offsets: vec![0],
    };
    for r in &per_read {
        flat.data.extend_from_slice(&pack(r));
        flat.offsets.push(flat.data.len() as u64);
    }
    assert_eq!(het_read_obs(&flat, &het_idx), want);
}

fn pack(obs: &[u64]) -> Vec<u8> {
    let (mut buf, mut prev) = (Vec::new(), 0);
    for &o in obs {
        push_obs(&mut buf, &mut prev, o);
    }
    buf
}

#[test]
fn packed_observations_round_trip_in_push_order() {
    let mut rng = ChaCha8Rng::seed_from_u64(369);
    let big = 1u64 << 40;
    for _ in 0..200 {
        let n = rng.gen_range(0..50);
        // ascending runs, repeats, backward jumps and huge indices
        let obs: Vec<u64> = (0..n)
            .map(|_| {
                let hi = [64, big][usize::from(rng.gen_bool(0.1))];
                rng.gen_range(0..hi) << 1 | rng.gen_range(0..2)
            })
            .collect();
        assert_eq!(decode_obs(&pack(&obs)).collect::<Vec<_>>(), obs);
    }
    let run: Vec<u64> = (1_000..1_500).map(|s| s << 1 | (s & 1)).collect();
    // site +1 steps after the first: one byte per observation
    assert_eq!(pack(&run).len(), 2 + 499);
    let mut flat = FlatReadObs {
        data: Vec::new(),
        offsets: vec![0],
    };
    for r in [&[4u64, 5, 5][..], &[5u64][..]] {
        flat.data.extend_from_slice(&pack(r));
        flat.offsets.push(flat.data.len() as u64);
    }
    let cands = [(10, b'A'), (20, b'C'), (30, b'G')]
        .map(|(pos, alt)| CandSite::new((0, pos, alt, SpliceStrand::Forward), true));
    assert_eq!(
        site_counts_by_chrom(&flat, &cands, &[vec![0, 1]]),
        vec![[0, 0], [0, 0], [4, 3]]
    );
    // a corrupt over-long varint (11 continuation bytes) ends the stream, no shift overflow
    let mut bad = pack(&[6]);
    bad.extend([0x80; 11]);
    assert_eq!(decode_obs(&bad).collect::<Vec<_>>(), vec![6]);
}

/// Reference oracle matching the original linear-scan `probe_9mer_allele`.
fn probe_9mer_oracle(
    ref_seq: &[u8],
    seq: &[u8],
    (g_pos, q_center): (usize, usize),
    (alt_b, max_mm): (u8, usize),
) -> Option<(bool, isize)> {
    if g_pos < 4 || g_pos + 5 > ref_seq.len() || seq.len() < 9 {
        return None;
    }
    let (l_flank, r_flank) = (&ref_seq[g_pos - 4..g_pos], &ref_seq[g_pos + 1..g_pos + 5]);
    let (ref_b, lo, hi) = (
        ref_seq[g_pos].to_ascii_uppercase(),
        q_center.saturating_sub(48).max(4),
        (q_center + 48).min(seq.len() - 5),
    );
    let mut best: Option<((usize, usize), (bool, isize))> = None;
    for q in lo..=hi {
        let b = seq[q].to_ascii_uppercase();
        if b != alt_b && b != ref_b {
            continue;
        }
        let mm: usize = (0..4)
            .map(|i| {
                let (l, r) = (seq[q - 4 + i], seq[q + 1 + i]);
                let n = l.eq_ignore_ascii_case(&b'N') || r.eq_ignore_ascii_case(&b'N');
                usize::from(!l.eq_ignore_ascii_case(&l_flank[i]))
                    + usize::from(!r.eq_ignore_ascii_case(&r_flank[i]))
                    + 2 * usize::from(n)
            })
            .sum();
        let dq = [0, q.cast_signed() - q_center.cast_signed()][usize::from(mm == 0)];
        if mm <= max_mm && best.is_none_or(|(k, _)| (mm, q.abs_diff(q_center)) < k) {
            best = Some(((mm, q.abs_diff(q_center)), (b == alt_b, dq)));
        }
    }
    best.map(|(_, hit)| hit)
}

#[test]
fn probe_9mer_spiral_matches_linear_oracle() {
    let mut rng = ChaCha8Rng::seed_from_u64(9_001);
    let alphabet = b"ACGTacgtNnR!0";
    for case in 0..25_000 {
        let rlen: usize = rng.gen_range(9..140);
        let qlen: usize = rng.gen_range(7..160);
        let ref_seq: Vec<u8> = (0..rlen)
            .map(|_| alphabet[rng.gen_range(0..if case % 5 == 0 { alphabet.len() } else { 8 })])
            .collect();
        let mut seq: Vec<u8> = (0..qlen)
            .map(|_| alphabet[rng.gen_range(0..if case % 5 == 0 { alphabet.len() } else { 8 })])
            .collect();
        let g_pos = rng.gen_range(0..rlen);
        let q_center = rng.gen_range(0..qlen + 64);
        let alt_b = b"ACGT"[rng.gen_range(0..4)];
        let max_mm = rng.gen_range(0..=2);
        // Plant exact or 1-mm windows at symmetric distances to stress tie-breaking.
        let mid = q_center.clamp(4, qlen.saturating_sub(5).max(4));
        if case % 3 == 0
            && g_pos >= 4
            && g_pos + 5 <= rlen
            && qlen >= 19
            && mid >= 6
            && mid + 7 <= qlen
        {
            let d: usize = rng.gen_range(0..=2);
            for p in [mid.saturating_sub(d), (mid + d).min(qlen - 5)] {
                seq[p - 4..p + 5].copy_from_slice(&ref_seq[g_pos - 4..g_pos + 5]);
                if rng.gen_bool(0.5) {
                    seq[p] = alt_b;
                }
                if rng.gen_bool(0.3) {
                    seq[p - 4..p + 5].make_ascii_lowercase();
                }
            }
        }
        let got = crate::phasing_probe::probe_9mer_allele(
            &ref_seq,
            &seq,
            (g_pos, q_center),
            (alt_b, max_mm, 48),
        );
        let want = probe_9mer_oracle(&ref_seq, &seq, (g_pos, q_center), (alt_b, max_mm));
        assert_eq!(got, want, "case {case} g={g_pos} qc={q_center} mm={max_mm}");
    }
}

#[test]
fn het_call_keeps_high_gq_ase_skewed_minor_hap_and_drops_shallow_noise() {
    use crate::aligner::IndexContig;
    let idx = VariantSplicedIndex::build(
        &[IndexContig {
            name: "chr1".into(),
            seq: vec![b'G'; 100],
        }],
        &[],
        &[],
    );
    let cfg = PhasingConfig::default();
    let site = CandSite::new((0, 50, b'A', SpliceStrand::Forward), true);
    let deep = het_call(&idx, site, [100, 27], &cfg).expect("high-GQ ASE het");
    assert!(deep.gq >= 30 && deep.class == VariantClass::GermlineHet);
    assert!(het_call(&idx, site, [15, 4], &cfg).is_none());
}

/// ID-07 (`#412`): ONT 4-bp HP flank `het_call` requires `gq >= 30 && af >= 0.35`.
#[test]
fn id07_hp4_het_call_enforces_gq30_and_af035() {
    use crate::aligner::IndexContig;
    let idx = VariantSplicedIndex::build(
        &[IndexContig {
            name: "chr1".into(),
            seq: vec![b'G'; 100],
        }],
        &[],
        &[],
    );
    let cfg = PhasingConfig::default();
    let mut hp4 = CandSite::new((0, 50, b'A', SpliceStrand::Forward), true);
    hp4.hp4_het_only = true;
    // Strong balanced het (af = 0.50, gq >= 30) passes.
    let pass = het_call(&idx, hp4, [20, 10], &cfg).expect("hp4 gq>=30 af>=0.35");
    assert!(pass.gq >= 30 && pass.af >= 0.35);
    // High GQ but af = 0.30 < 0.35 fails on hp4 (would pass on non-hp4).
    assert!(het_call(&idx, hp4, [100, 30], &cfg).is_none());
    // Balanced af = 0.50 but low depth (4, 2 -> gq < 30) passes non-hp4, fails hp4.
    let mut non_hp4 = hp4;
    non_hp4.hp4_het_only = false;
    assert!(het_call(&idx, non_hp4, [4, 2], &cfg).is_some_and(|v| v.gq < 30));
    assert!(het_call(&idx, hp4, [4, 2], &cfg).is_none());
}

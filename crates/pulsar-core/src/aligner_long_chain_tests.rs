use super::*;

#[test]
fn drifting_noisy_read_anchors_stay_in_one_chain() {
    // ONT cDNA: deletions outnumber insertions, so anchors drift ~30 bp over 600 bp of read.
    let a = |r_pos, g_pos| LongAnchor {
        r_pos,
        g_pos,
        is_vwin: false,
        len: INDEX_SEED_LEN,
    };
    let anchors = [a(0, 1000), a(600, 1630), a(1200, 2260)];
    let (chain, _) =
        dp_collinear_chain(&IndexedChrom::default(), &anchors, &AlignConfig::default())
            .unwrap_or_default();
    assert_eq!(chain, anchors);
    // #394: DP_LOOKBACK = 256 bridges > 64 intervening non-collinear repeat anchors.
    let mut wide = vec![a(0, 1_000)];
    wide.extend((0..80u32).map(|k| a(100 + k, 9_000 - k)));
    wide.push(a(250, 2_250));
    let (c2, _) = dp_collinear_chain(&IndexedChrom::default(), &wide, &AlignConfig::default())
        .unwrap_or_default();
    assert_eq!(c2, [a(0, 1_000), a(250, 2_250)]);
}

#[test]
fn rescue_5p_3p_7bp_overhangs_and_truncate_dangling_terminal_junction() {
    let r: Vec<u8> = (0..6000).map(|i| b"ACGT"[(i * 29) & 3]).collect();
    let st = SpliceStrand::Forward;
    let chr = IndexedChrom {
        name: "c".into(),
        ref_seq: r.clone(),
        annotated_donors: vec![(1500, 4000, st)],
        annotated_acceptors: vec![(4000, 1500, st)],
        ..IndexedChrom::default()
    };
    let ec = |r_start, r_end, g_start, g_end| ExonCluster {
        r_start,
        r_end,
        g_start,
        g_end,
    };
    let len = |c: ExonCluster| (c.r_end - c.r_start, c.g_end - c.g_start);
    let (mut c5, mut c3) = (vec![ec(10, 107, 4003, 4100)], vec![ec(0, 97, 1400, 1497)]);
    rescue_5p_terminal_splice(&chr, &[&r[1493..1500], &r[4000..4100]].concat(), &mut c5);
    rescue_3p_terminal_splice(&chr, &[&r[1400..1500], &r[4000..4007]].concat(), &mut c3);
    assert_eq!((len(c5[0]), len(c3[1])), ((7, 7), (7, 7)));
    let rj = |cl: &[_]| {
        let (s, j) = resolve_exon_chain_junctions(&chr, &r, cl, true);
        (s.len(), j.len())
    };
    let c1 = [ec(0, 99, 1380, 1480), ec(99, 119, 3975, 3995)];
    let c2 = [
        ec(0, 50, 500, 550),
        ec(50, 76, 2005, 2026),
        ec(40, 90, 4500, 4550),
    ];
    assert_eq!((rj(&c1), rj(&c2)), ((1, 0), (3, 2)));
    let la = |r_pos| LongAnchor {
        r_pos,
        g_pos: 1000,
        is_vwin: false,
        len: 21,
    };
    assert_eq!(
        group_into_exon_clusters(&[la(100), la(500)], 1000, 5000).len(),
        1
    );
}

/// Unoptimized reference transition scorer for bit-exact parity verification.
fn ref_score_transition(
    chr: &IndexedChrom,
    p: LongAnchor,
    nx: LongAnchor,
    cfg: &AlignConfig,
) -> Option<i32> {
    if nx.r_pos <= p.r_pos || nx.g_pos <= p.g_pos {
        return None;
    }
    let (dr, dg) = (nx.r_pos - p.r_pos, nx.g_pos - p.g_pos);
    let diag_diff = dg.abs_diff(dr);
    let bonus = if nx.is_vwin { VWIN_BONUS } else { 0 };
    if dr <= 2_500 && dg < dr + 45 && diag_diff <= 20 + (dr >> 3) {
        let step_w = i32::try_from(dr).map_or(0, |d| d.min(anchor_weight(nx))) + bonus;
        let log_pen = diag_diff.checked_ilog2().map_or(0, |l| l >> 1);
        let pen = i32::try_from((diag_diff >> 2) + log_pen + (dr >> 7)).unwrap_or(i32::MAX);
        return Some(step_w - pen);
    }
    let (_, intron_est) = intron_step(p, nx, cfg)?;
    let idx = chr
        .annotated_donors
        .partition_point(|&(d, _, _)| d < p.g_pos);
    let near = chr.annotated_donors[idx..]
        .iter()
        .take_while(|&&(d, _, _)| d <= p.g_pos.saturating_add(dr + 48))
        .any(|&(d, a, _)| a.saturating_sub(d).abs_diff(intron_est) <= 32 + (dr >> 2));
    let pen = if near {
        ANNOTATED_INTRON_PEN
    } else {
        novel_intron_pen(intron_est)
    };
    let step_w = i32::try_from(dr).map_or(0, |d| d.min(anchor_weight(nx)));
    Some(step_w + bonus - pen)
}

/// Unoptimized reference implementation of `dp_collinear_chain` for bit-exact parity verification.
fn ref_dp_collinear_chain(
    chr: &IndexedChrom,
    anchors: &[LongAnchor],
    cfg: &AlignConfig,
) -> Option<(Vec<LongAnchor>, i32)> {
    let n = anchors.len();
    if n == 0 {
        return None;
    }
    let (mut dp, mut prev, mut best_idx) = (vec![0i32; n], vec![usize::MAX; n], 0usize);
    for i in 0..n {
        dp[i] = anchor_weight(anchors[i]) + if anchors[i].is_vwin { VWIN_BONUS } else { 0 };
        let mut stagnant = 0usize;
        for j in (i.saturating_sub(DP_LOOKBACK)..i).rev() {
            if let Some(d) = ref_score_transition(chr, anchors[j], anchors[i], cfg) {
                let cand = dp[j] + d;
                if cand > dp[i] {
                    (dp[i], prev[i], stagnant) = (cand, j, 0);
                } else {
                    stagnant += 1;
                    if i - j >= DP_MIN_LOOKBACK && stagnant >= DP_STAGNATION {
                        break;
                    }
                }
            }
        }
        if dp[i] > dp[best_idx] {
            best_idx = i;
        }
    }
    if dp[best_idx] < 21 {
        return None;
    }
    let (mut chain, mut cur) = (Vec::new(), best_idx);
    while cur < n {
        chain.push(anchors[cur]);
        cur = prev[cur];
    }
    chain.reverse();
    let discount = if cfg.junction.neutral_rank {
        annotation_discount(chr, &chain, cfg)
    } else {
        0
    };
    Some((chain, dp[best_idx] - discount))
}

#[test]
fn dp_collinear_chain_is_bit_exact_against_reference_across_random_anchors_and_donors() {
    let mut state = 0x5EED_CAFE_1234_5678u64;
    let mut next_u32 = || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        u32::try_from((state >> 16) & u64::from(u32::MAX)).unwrap_or(0)
    };
    let mut donors: Vec<(u32, u32, SpliceStrand)> = Vec::new();
    for k in 0..400u32 {
        let d = 5_000 + k * 2_300 + (next_u32() % 400);
        let len = 80 + (next_u32() % 18_000);
        donors.push((d, d + len, SpliceStrand::Forward));
    }
    donors.sort_unstable_by_key(|&(d, a, _)| (d, a));
    let chr_ann = IndexedChrom {
        annotated_donors: donors,
        ..IndexedChrom::default()
    };
    let chr_empty = IndexedChrom::default();

    for trial in 0..40u32 {
        let n = 10 + (next_u32() as usize % 340);
        let mut anchors = Vec::with_capacity(n);
        let mut g_base = 20_000 + trial * 15_000;
        let mut r_pos = 0u32;
        for idx in 0..n {
            if idx % 35 == 0 {
                g_base += 400 + (next_u32() % 9_000);
            }
            let r_step = next_u32() % 45;
            let g_step = r_step.saturating_add(next_u32() % 15).saturating_sub(5);
            r_pos = r_pos.saturating_add(r_step);
            g_base = g_base.saturating_add(g_step);
            let noise = if next_u32() % 11 == 0 {
                next_u32() % 8_000
            } else {
                0
            };
            anchors.push(LongAnchor {
                r_pos,
                g_pos: g_base.saturating_add(noise),
                is_vwin: next_u32().trailing_zeros() >= 2,
                len: 15 + u8::try_from(next_u32() % 10).unwrap_or(0),
            });
        }
        anchors.sort_unstable();
        for chr in [&chr_ann, &chr_empty] {
            for neutral_rank in [false, true] {
                let mut cfg = AlignConfig::default();
                cfg.junction.neutral_rank = neutral_rank;
                let got = dp_collinear_chain(chr, &anchors, &cfg);
                let want = ref_dp_collinear_chain(chr, &anchors, &cfg);
                assert_eq!(got, want, "trial={trial} neutral={neutral_rank}");
            }
        }
    }
}

#[test]
fn match_win6_matches_count_exact_oracle() {
    let a = b"ACGTacgtNNACGT";
    let b = b"acgtACGTTNACGa";
    for r in 0..=a.len() {
        for g in 0..=b.len() {
            let got = match_win6(a, r, b, g);
            let want = a
                .get(r..r + 6)
                .zip(b.get(g..g + 6))
                .is_some_and(|(x, y)| count_exact(x, y) >= 5);
            assert_eq!(got, want, "r={r} g={g}");
        }
    }
}

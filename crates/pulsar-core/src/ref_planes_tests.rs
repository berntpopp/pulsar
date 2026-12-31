use super::{ChromPlanes, RefAltCacheBlock, simd};

fn seqs() -> (Vec<u8>, Vec<u8>) {
    let r: Vec<u8> = (0..1_000u32)
        .map(|i| b"ACGTNacgtR"[(i * 7 % 10) as usize])
        .collect();
    let mut a = r.clone();
    (a[300], a[777]) = (b'T', b'G');
    (r, a)
}

#[test]
fn direct_encoders_and_range_match_encode_across_lengths_and_alleles() {
    let (r, _) = seqs();
    for len in [0usize, 1, 63, 64, 65, 127, 128, 129, 1_000] {
        let s = &r[..len];
        let ro = ChromPlanes::encode_ref_only(s);
        let du = ChromPlanes::encode_dual_from_ref(s);
        assert!(matches!(ro, ChromPlanes::RefOnly(_)) && matches!(du, ChromPlanes::Dual(_)));
        assert_eq!(ro, ChromPlanes::encode(s, s));
        assert_eq!(du.to_blocks(), ro.to_blocks());
    }
    let alt = [(0u32, b'C'), (127, b'T'), (128, b'G'), (777, b'A')];
    let alt2 = [(127u32, b'G'), (300, b'C'), (999, b'T')];
    let mut want = ChromPlanes::encode(&r, &r);
    for &(p, b) in &alt {
        want.set_alt_base(p as usize, b);
    }
    for &(p, b) in &alt2 {
        want.set_ref_base(p as usize, b);
    }
    let want = want.to_blocks();
    for step in [1usize, 3, want.len()] {
        let mut got = vec![RefAltCacheBlock::ZERO; want.len()];
        for start in (0..want.len()).step_by(step) {
            let end = (start + step).min(want.len());
            super::encode_blocks_range(&r, [&alt, &alt2], start, &mut got[start..end]);
        }
        assert_eq!(got, want, "step {step}");
    }
}

#[test]
fn alt_in_first_block_is_kept() {
    let (r, mut a) = seqs();
    a.clone_from(&r);
    a[0] = b'C';
    let blocks = RefAltCacheBlock::encode_ref_alt_slices(&r, &a);
    assert_eq!(ChromPlanes::from_blocks(&blocks).to_blocks(), blocks);
}

#[test]
fn planes_match_blocks_with_and_without_alt() {
    let (r, a) = seqs();
    for alt in [&r, &a] {
        let blocks = RefAltCacheBlock::encode_ref_alt_slices(&r, alt);
        let mut streamed = ChromPlanes::default();
        for piece in blocks.chunks(3) {
            streamed.extend_from_blocks(piece);
        }
        let p = ChromPlanes::from_blocks(&blocks);
        assert_eq!(p, streamed);
        assert_eq!((p.len(), p.to_blocks()), (blocks.len(), blocks.clone()));
        assert_eq!(matches!(p, ChromPlanes::Dual(_)), alt != &r);
        for pos in (0..1_100).chain([usize::MAX >> 8]) {
            let want = RefAltCacheBlock::extract_u64_planes(&blocks, pos);
            assert_eq!(p.extract_u64_planes(pos), want, "pos {pos}");
        }
    }
}

#[test]
fn set_ref_base_matches_blocks_and_keeps_alt() {
    let (r, a) = seqs();
    for alt in [&a, &r] {
        let mut blocks = RefAltCacheBlock::encode_ref_alt_slices(&r, alt);
        let mut p = ChromPlanes::encode(&r, alt);
        for (pos, b) in [(5, b'G'), (300, b'C'), (999, b'T'), (5_000, b'A')] {
            RefAltCacheBlock::set_ref_base(&mut blocks, pos, b);
            p.set_ref_base(pos, b);
        }
        assert_eq!(p.to_blocks(), blocks);
    }
}

fn scalar_oracle_scan(
    planes: &ChromPlanes,
    (s_lo, s_hi): (usize, usize),
    (pat_lo, pat_hi): (&[u64], &[u64]),
    limit: usize,
) -> Vec<usize> {
    let k = pat_lo.len();
    (s_lo..=s_hi.saturating_sub(k))
        .filter(|&pos| {
            (0..k).all(|i| {
                let (rl, rh, al, ah) = planes.extract_u64_planes(pos + i);
                let m_r = ((rl & 1) == (pat_lo[i] & 1)) && ((rh & 1) == (pat_hi[i] & 1));
                let m_a = ((al & 1) == (pat_lo[i] & 1)) && ((ah & 1) == (pat_hi[i] & 1));
                m_r || m_a
            })
        })
        .take(limit)
        .collect()
}

#[test]
fn scan_pattern_matches_scalar_oracle_across_word_and_snp_boundaries() {
    let (r, a) = seqs();
    for alt in [&r, &a] {
        let planes = ChromPlanes::encode(&r, alt);
        let mut pat_lo = [0u64; 12];
        let mut pat_hi = [0u64; 12];
        for &(s_lo, s_hi, src_pos, k) in &[
            (0usize, 1000, 60, 10),
            (55, 200, 62, 12),
            (290, 320, 295, 8),
            (63, 65, 63, 2),
            (770, 790, 773, 10),
            (0, 1000, 0, 1),
        ] {
            for i in 0..k {
                let (rl, rh, _, _) = planes.extract_u64_planes(src_pos + i);
                pat_lo[i] = 0u64.wrapping_sub(rl & 1);
                pat_hi[i] = 0u64.wrapping_sub(rh & 1);
            }
            let mut got = [0usize; 32];
            let n = planes.scan_pattern((s_lo, s_hi), (&pat_lo[..k], &pat_hi[..k]), &mut got);
            let want = scalar_oracle_scan(&planes, (s_lo, s_hi), (&pat_lo[..k], &pat_hi[..k]), 32);
            assert_eq!(&got[..n], &want[..], "range=({s_lo},{s_hi}) k={k}");
        }
    }
    // Edge cases: empty/released planes, plen > 64 (would overflow shrd64), overflow s_lo.
    let mut out = [0usize; 8];
    assert_eq!(
        ChromPlanes::default().scan_pattern((0, 20), (&[0; 10], &[0; 10]), &mut out),
        0
    );
    let planes = ChromPlanes::encode(&r, &r);
    assert_eq!(
        planes.scan_pattern((0, 200), (&[0; 65], &[0; 65]), &mut out),
        0
    );
    assert_eq!(
        planes.scan_pattern((usize::MAX - 3, usize::MAX), (&[0; 8], &[0; 8]), &mut out),
        0
    );
}

fn check_vec4(
    planes: &ChromPlanes,
    r: (usize, usize),
    pat: (&[u64], &[u64]),
    want: &[usize],
    cap: usize,
) {
    let mut out = vec![0usize; cap];
    let n = match planes {
        ChromPlanes::RefOnly(p) => simd::scan_vec4_blocks(p, r, pat, &mut out),
        ChromPlanes::Dual(d) => simd::scan_vec4_blocks(d, r, pat, &mut out),
    };
    assert_eq!(&out[..n], want, "vec4 r={r:?} k={}", pat.0.len());
    if let Some(n) = planes.scan_avx2(r, pat, &mut out) {
        assert_eq!(&out[..n], want, "avx2 r={r:?} k={}", pat.0.len());
    }
}

/// Exercise both `scalar` and `vec4` scan paths directly against the scalar oracle across
/// word/block/4-word boundaries, dense SNPs (including at `p2[0]` boundaries), lengths `1..=64`,
/// tight output caps, and ranges past the end of `planes`.
#[test]
fn scan_scalar_and_vec4_paths_match_oracle_exhaustively() {
    let mut state = 0xD00D_F00D_1357_2468u64;
    let mut next_b = || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        b"ACGT"[(state & 3) as usize]
    };
    let r: Vec<u8> = (0..4_096).map(|_| next_b()).collect();
    let mut a = r.clone();
    // Place SNPs at critical 64-bp / 128-bp / 256-bp word boundaries and interior positions.
    for pos in [
        0usize, 63, 64, 127, 128, 255, 256, 383, 384, 511, 512, 767, 768, 1_024, 2_047, 2_048,
        3_500,
    ] {
        a[pos] = if r[pos] == b'A' { b'G' } else { b'A' };
    }
    let ref_only = ChromPlanes::encode_ref_only(&r);
    let dual = ChromPlanes::encode(&r, &a);

    for (s_lo, s_hi, src, k, use_alt, cap) in [
        (0usize, 4_096, 510, 10, false, 64usize),
        (1, 4_095, 252, 12, true, 64),
        (63, 3_900, 380, 8, true, 64),
        (64, 3_840, 765, 6, true, 3),
        (127, 3_000, 125, 10, true, 1),
        (128, 2_560, 2_044, 16, true, 64),
        (255, 4_096, 3_495, 64, false, 64),
        (256, 4_096, 505, 5, true, 64),
        (3_900, 4_300, 3_950, 10, false, 64), // extends past planes.len()
        (4_200, 4_500, 0, 8, false, 8),       // completely past planes.len()
    ] {
        let mut pat_lo = [0u64; 64];
        let mut pat_hi = [0u64; 64];
        for i in 0..k {
            let (rl, rh, al, ah) = dual.extract_u64_planes(src + i);
            let (bl, bh) = if use_alt { (al, ah) } else { (rl, rh) };
            pat_lo[i] = 0u64.wrapping_sub(bl & 1);
            pat_hi[i] = 0u64.wrapping_sub(bh & 1);
        }
        let pat = (&pat_lo[..k], &pat_hi[..k]);
        let last_start = s_hi - k;
        for planes in [&ref_only, &dual] {
            let want = scalar_oracle_scan(planes, (s_lo, s_hi), pat, cap);
            let mut o_api = vec![0usize; cap];
            let n_api = planes.scan_pattern((s_lo, s_hi), pat, &mut o_api);
            assert_eq!(&o_api[..n_api], &want[..], "api s=({s_lo},{s_hi}) k={k}");
            let mut o_sc = vec![0usize; cap];
            let n_sc = planes.scan_scalar((s_lo, last_start), pat, &mut o_sc);
            assert_eq!(&o_sc[..n_sc], &want[..], "scalar s=({s_lo},{s_hi}) k={k}");
            if k >= 6 {
                check_vec4(planes, (s_lo, last_start), pat, &want, cap);
            }
        }
    }
}

#[test]
fn planes_window_diff_words_matches_genomic_diff_across_shifts_and_snps() {
    use crate::aligner::{IndexContig, IndexSnp, VariantSplicedIndex};
    use crate::aligner_verify::compute_genomic_diff_words;
    use crate::seq::PackedRead2Bit;

    let r: Vec<u8> = (0..1_000u32)
        .map(|i| b"ACGTacgt"[(i * 7 % 8) as usize])
        .collect();
    let mut a = r.clone();
    (a[100], a[300], a[777]) = (b'G', b'T', b'C');
    let snps: Vec<IndexSnp> = (0..r.len())
        .filter(|&i| !a[i].eq_ignore_ascii_case(&r[i]))
        .map(|i| IndexSnp {
            chrom_id: 0,
            pos_0b: u32::try_from(i).unwrap_or(0),
            alt_base: a[i],
        })
        .collect();
    for with_snps in [false, true] {
        let idx = VariantSplicedIndex::build(
            &[IndexContig {
                name: "c1".into(),
                seq: r.clone(),
            }],
            if with_snps { &snps } else { &[] },
            &[],
        );
        let chr = &idx.chroms[0];
        assert_eq!(chr.n_runs, []);
        for (diag, m) in [
            (60usize, 150usize),
            (63, 192),
            (83, 192),
            (295, 76),
            (700, 100),
        ] {
            let mut qseq = a[diag..diag + m].to_vec();
            qseq[5] = b'N';
            qseq[m - 7] = b'N';
            let qual = vec![b'I'; m];
            let read = PackedRead2Bit::from_ascii(&qseq, &qual);
            let win = chr.blocks.load_window(diag - 20);
            for s in -20i8..=20 {
                let gu = diag.checked_add_signed(isize::from(s)).unwrap_or(0);
                let d = i64::try_from(diag).unwrap_or(0) + i64::from(s);
                let got = win.diff_words(&read, gu);
                let want = compute_genomic_diff_words(chr, &read, d);
                assert_eq!(got, want, "snps={with_snps} diag={diag} m={m} s={s}");
            }
        }
    }
}

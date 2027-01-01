//! Scalar parity oracle tests for 64-bp word-scan `aligner_rescue` (`#419.3`).

use super::{CoreContext, OVERHANG_XDROP, count_block_edits, extend_exon_left, extend_exon_right};
use crate::aligner::{IndexContig, IndexSnp, IndexedChrom, VariantSplicedIndex, is_acgt};
use crate::aligner_exec::AlignConfig;
use crate::aligner_site_pair::read_equals_ref;
use crate::aligner_verify::{compute_genomic_diff_words, diff_dual_chunk};
use crate::seq::PackedRead2Bit;
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;

/// Original scalar `base_matches_dual`, kept as the bit-exact parity oracle.
fn scalar_base_matches_dual(
    chr: &IndexedChrom,
    read: &PackedRead2Bit,
    rp: usize,
    gp: usize,
) -> (bool, bool) {
    if !is_acgt(chr.ref_seq[gp]) {
        return (false, false);
    }
    let (rl, rh, al, ah) = chr.blocks.extract_u64_planes(gp);
    let ql = (read.seq_lo[rp >> 6] >> (rp & 63)) & 1;
    let qh = (read.seq_hi[rp >> 6] >> (rp & 63)) & 1;
    let r_eq = ((rl & 1) == ql) && ((rh & 1) == qh);
    let a_eq = ((al & 1) == ql) && ((ah & 1) == qh);
    (r_eq || a_eq, !r_eq && a_eq)
}

/// Original scalar `step_overhang_base`, kept as the bit-exact parity oracle.
fn scalar_step_overhang_base(
    chr: &IndexedChrom,
    read: &PackedRead2Bit,
    rp: usize,
    gp: usize,
    state: &mut (i32, u8, u8),
) {
    let q_valid = ((read.n_mask[rp >> 6] >> (rp & 63)) & 1) == 0;
    let hq = ((read.hq_mask[rp >> 6] >> (rp & 63)) & 1) != 0;
    let (matched, is_alt) = if q_valid {
        scalar_base_matches_dual(chr, read, rp, gp)
    } else {
        (false, false)
    };
    if matched {
        state.0 += i32::from(hq);
        state.2 = state.2.saturating_add(u8::from(is_alt));
    } else {
        state.0 -= if hq { 3 } else { 2 };
        state.1 = state.1.saturating_add(1);
    }
}

/// Original scalar `extend_exon_right`, kept as the bit-exact parity oracle.
fn scalar_extend_exon_right(
    chr: &IndexedChrom,
    read: &PackedRead2Bit,
    r_from: usize,
    g_from: usize,
) -> (usize, u8, u8) {
    let m = usize::from(read.len);
    let max_len = (m - r_from).min(chr.ref_seq.len().saturating_sub(g_from));
    let mut state = (0i32, 0u8, 0u8);
    let (mut best_score, mut best_r, mut best_ed, mut best_alt) = (0i32, r_from, 0u8, 0u8);
    for k in 0..max_len {
        scalar_step_overhang_base(chr, read, r_from + k, g_from + k, &mut state);
        if state.0 >= best_score {
            (best_score, best_r, best_ed, best_alt) = (state.0, r_from + k + 1, state.1, state.2);
        } else if best_score - state.0 >= OVERHANG_XDROP {
            break;
        }
    }
    (best_r, best_ed, best_alt)
}

/// Original scalar `extend_exon_left`, kept as the bit-exact parity oracle.
fn scalar_extend_exon_left(
    chr: &IndexedChrom,
    read: &PackedRead2Bit,
    r_until: usize,
    g_until: usize,
) -> (usize, u8, u8) {
    let max_len = r_until.min(g_until);
    let mut state = (0i32, 0u8, 0u8);
    let (mut best_score, mut best_l, mut best_ed, mut best_alt) = (0i32, r_until, 0u8, 0u8);
    for k in 1..=max_len {
        let (rp, gp) = (r_until - k, g_until - k);
        if gp >= chr.ref_seq.len() {
            break;
        }
        scalar_step_overhang_base(chr, read, rp, gp, &mut state);
        if state.0 >= best_score {
            (best_score, best_l, best_ed, best_alt) = (state.0, rp, state.1, state.2);
        } else if best_score - state.0 >= OVERHANG_XDROP {
            break;
        }
    }
    (best_l, best_ed, best_alt)
}

/// Original scalar `count_block_edits`, kept as the bit-exact parity oracle.
fn scalar_count_block_edits(
    chr: &IndexedChrom,
    read: &PackedRead2Bit,
    r: usize,
    g: usize,
    len: usize,
) -> (u8, u8) {
    let mut state = (0i32, 0u8, 0u8);
    for k in 0..len {
        scalar_step_overhang_base(chr, read, r + k, g + k, &mut state);
    }
    (state.1, state.2)
}

fn build_oracle_index() -> VariantSplicedIndex {
    let mut rng = ChaCha8Rng::seed_from_u64(0x4193_0A11);
    let mut seq: Vec<u8> = (0..512).map(|_| b"ACGT"[rng.gen_range(0..4)]).collect();
    // Plant N runs and IUPAC ambiguity codes around key word boundaries (0/63/64/127/128/256).
    seq[10..15].copy_from_slice(b"NNNNN");
    seq[62..66].copy_from_slice(b"NRYS");
    seq[126..131].copy_from_slice(b"WKMBN");
    seq[200..210].copy_from_slice(b"NNNHDVNNNN");
    seq[320..324].copy_from_slice(b"acgt");
    seq[495..500].copy_from_slice(b"NNNNN");
    // Plant C bases adjacent to N runs for 1/2 ALT2 (C -> G, A) testing.
    let alt2_sites = [8u32, 16, 61, 67, 125, 132, 199, 211, 494];
    let mut snps = Vec::new();
    for &pos in &alt2_sites {
        seq[pos as usize] = b'C';
        snps.push(IndexSnp {
            chrom_id: 0,
            pos_0b: pos,
            alt_base: b'G',
        });
        snps.push(IndexSnp {
            chrom_id: 0,
            pos_0b: pos,
            alt_base: b'A',
        });
    }
    // Plant regular biallelic het/hom SNPs across the contig.
    for pos in (3u32..505).step_by(11) {
        if is_acgt(seq[pos as usize]) && !alt2_sites.contains(&pos) {
            let alt = match seq[pos as usize] | 0x20 {
                b'a' => b'G',
                b'c' => b'T',
                b'g' => b'A',
                _ => b'C',
            };
            snps.push(IndexSnp {
                chrom_id: 0,
                pos_0b: pos,
                alt_base: alt,
            });
        }
    }
    VariantSplicedIndex::build(
        &[IndexContig {
            name: "oracle_chr".into(),
            seq,
        }],
        &snps,
        &[],
    )
}

fn dummy_ctx<'a>(
    chr: &'a IndexedChrom,
    read: &'a PackedRead2Bit,
    cfg: &'a AlignConfig,
) -> CoreContext<'a> {
    CoreContext {
        chr,
        read,
        cfg,
        chrom_id: 0,
        is_rc: false,
        diag: 0,
        err_words: [0; 3],
        alt_words: [0; 3],
        min_denovo_core: 32,
        far_scan: false,
        pair_sites: true,
        partner_bound: (0, usize::MAX),
        exact_only: false,
    }
}

#[test]
fn alt2_next_to_n_run_and_q2_plateaus_match_scalar_oracle() {
    let idx = build_oracle_index();
    let chr = &idx.chroms[0];
    assert!(
        !chr.alt2_bases.is_empty(),
        "oracle index must contain 1/2 ALT2 sites"
    );

    // 1. ALT2 (C -> A) next to an N run: both diff_dual_chunk and compute_genomic_diff_words
    // (fixed in P3.5 via !is_acgt masking) must treat A as a match (not N).
    let mut alt2_seq = chr.ref_seq[0..80].to_vec();
    for p in [8, 16, 61, 67] {
        alt2_seq[p] = b'A';
    }
    let alt2_read = PackedRead2Bit::from_ascii(&alt2_seq, &[b'I'; 80]);
    let (err_c, alt_c) = diff_dual_chunk(chr, &alt2_read, 0, 0, 64);
    assert_eq!((err_c >> 8) & 1, 0, "ALT2 C->A at pos 8 must match");
    assert_eq!((err_c >> 16) & 1, 0, "ALT2 C->A at pos 16 must match");
    assert_eq!((err_c >> 61) & 1, 0, "ALT2 C->A at pos 61 must match");
    assert_eq!(
        (alt_c >> 8) & 1,
        0,
        "ALT2 lives on REF plane so alt bit is 0"
    );
    let (verify_err, _) = compute_genomic_diff_words(chr, &alt2_read, 0);
    assert_eq!(
        (verify_err[0] >> 8) & 1,
        0,
        "P3.5 !is_acgt mask scores ALT2 C->A next to N run as match"
    );

    // 2. Q2 tie plateaus extending outward across 64-bp boundaries in both directions.
    let mut q2_seq = chr.ref_seq[220..412].to_vec();
    let mut q2_qual = vec![b'#'; 192];
    q2_qual[0..10].fill(b'I');
    q2_qual[182..192].fill(b'I');
    q2_seq[100] = b'N';
    let q2_read = PackedRead2Bit::from_ascii(&q2_seq, &q2_qual);
    for off in [0usize, 63, 64, 127, 128, 192] {
        assert_eq!(
            extend_exon_right(chr, &q2_read, off, 220 + off),
            scalar_extend_exon_right(chr, &q2_read, off, 220 + off),
        );
        assert_eq!(
            extend_exon_left(chr, &q2_read, off, 220 + off),
            scalar_extend_exon_left(chr, &q2_read, off, 220 + off),
        );
    }
}

#[test]
fn contig_ends_and_lengths_match_scalar_oracle() {
    let idx = build_oracle_index();
    let chr = &idx.chroms[0];
    let cfg = AlignConfig::default();
    let ref_len = chr.ref_seq.len();
    let full_read = PackedRead2Bit::from_ascii(&chr.ref_seq[0..192], &[b'I'; 192]);

    // g_until > ref_seq.len() or r_until > read.len must return empty (r_until, 0, 0), never panic.
    for extra in [1usize, 2, 64, 128] {
        let got = extend_exon_left(chr, &full_read, 100, ref_len + extra);
        let want = scalar_extend_exon_left(chr, &full_read, 100, ref_len + extra);
        assert_eq!(got, (100, 0, 0));
        assert_eq!(got, want);
        assert_eq!(
            extend_exon_left(chr, &full_read, 192 + extra, 100),
            (192 + extra, 0, 0)
        );
    }

    // Contig ends & lengths 0..=192 for extend_exon_{left,right} and count_block_edits.
    let ctx = dummy_ctx(chr, &full_read, &cfg);
    for len in 0..=192 {
        let sub = PackedRead2Bit::from_ascii(&chr.ref_seq[0..len], &vec![b'I'; len]);
        for g in [0usize, 1, 63, 64, 127, 128, ref_len - 1, ref_len] {
            assert_eq!(
                extend_exon_right(chr, &sub, 0, g),
                scalar_extend_exon_right(chr, &sub, 0, g)
            );
            assert_eq!(
                extend_exon_left(chr, &sub, len, g),
                scalar_extend_exon_left(chr, &sub, len, g)
            );
        }
        assert_eq!(
            count_block_edits(&ctx, 0, 0, len),
            scalar_count_block_edits(chr, &full_read, 0, 0, len)
        );
    }
}

fn build_read_pool(chr: &IndexedChrom, rng: &mut ChaCha8Rng, count: usize) -> Vec<PackedRead2Bit> {
    let ref_len = chr.ref_seq.len();
    let mut pool = Vec::with_capacity(count);
    for i in 0..count {
        let len = if i < 193 { i } else { rng.gen_range(0..=192) };
        let g0 = rng.gen_range(0..ref_len);
        let mut seq = Vec::with_capacity(len);
        let mut qual = Vec::with_capacity(len);
        let q2_mode = rng.gen_range(0..4);
        for k in 0..len {
            let mut b = chr.ref_seq[(g0 + k) % ref_len];
            let roll = rng.gen_range(0..100u8);
            if roll < 12 {
                b = b"ACGTN"[rng.gen_range(0..5)];
            } else if roll < 18 {
                b = b'A'; // frequently exercises ALT2 C->A
            }
            seq.push(b);
            let q = match q2_mode {
                0 => b'#',
                1 if rng.gen_bool(0.5) => b'#',
                _ => b'I',
            };
            qual.push(q);
        }
        pool.push(PackedRead2Bit::from_ascii(&seq, &qual));
    }
    pool
}

fn scalar_read_equals_ref(
    chr: &IndexedChrom,
    rd: &PackedRead2Bit,
    q: usize,
    (g, k): (usize, usize),
) -> bool {
    q + k <= usize::from(rd.len)
        && g + k <= chr.ref_seq.len()
        && (0..k).all(|i| scalar_base_matches_dual(chr, rd, q + i, g + i).0)
}

#[test]
fn read_equals_ref_matches_scalar_oracle_with_n_on_both_strands() {
    let idx = build_oracle_index();
    let chr = &idx.chroms[0];
    let mut seq = chr.ref_seq[240..368].to_vec();
    // Plant N over an A (fwd match) and over a T (revcomp match -> N revcomp encodes T=(1,1)).
    let pos_a = seq.iter().position(|&b| b == b'A').unwrap_or(0);
    let pos_t = seq.iter().position(|&b| b == b'T').unwrap_or(1);
    let pos_c = seq.iter().position(|&b| b == b'C').unwrap_or(2);
    seq[pos_a] = b'N';
    let fwd = PackedRead2Bit::from_ascii(&seq, &[b'I'; 128]);
    assert!(read_equals_ref(chr, &fwd, 0, (240, 128)));
    assert_eq!(
        read_equals_ref(chr, &fwd, 0, (240, 128)),
        scalar_read_equals_ref(chr, &fwd, 0, (240, 128))
    );

    // Revcomp strand: N in fwd has 2-bit (0,0), so revcomp flips to (1,1) = T.
    let mut rc_src = vec![b'A'; 128];
    for (i, &b) in chr.ref_seq[240..368].iter().enumerate() {
        rc_src[127 - i] = match b | 0x20 {
            b'a' => b'T',
            b'c' => b'G',
            b'g' => b'C',
            _ => b'A',
        };
    }
    rc_src[127 - pos_t] = b'N';
    let rc_read = PackedRead2Bit::from_ascii(&rc_src, &[b'I'; 128]).revcomp();
    assert!(read_equals_ref(chr, &rc_read, 0, (240, 128)));
    assert_eq!(
        read_equals_ref(chr, &rc_read, 0, (240, 128)),
        scalar_read_equals_ref(chr, &rc_read, 0, (240, 128))
    );

    // N over C must fail on forward strand, matching scalar oracle.
    seq[pos_c] = b'N';
    let fwd_bad = PackedRead2Bit::from_ascii(&seq, &[b'I'; 128]);
    assert!(!read_equals_ref(chr, &fwd_bad, 0, (240, 128)));
    assert_eq!(
        read_equals_ref(chr, &fwd_bad, 0, (240, 128)),
        scalar_read_equals_ref(chr, &fwd_bad, 0, (240, 128))
    );
}

#[test]
fn read_equals_ref_seeded_sweep_matches_scalar_oracle() {
    let idx = build_oracle_index();
    let chr = &idx.chroms[0];
    let mut rng = ChaCha8Rng::seed_from_u64(0x4193_517E);
    let pool = build_read_pool(chr, &mut rng, 512);
    for case in 0..20_000usize {
        let base = &pool[rng.gen_range(0..pool.len())];
        let rd = if (case & 1) == 0 {
            *base
        } else {
            base.revcomp()
        };
        let m = usize::from(rd.len);
        let q = rng.gen_range(0..=m);
        let g = rng.gen_range(0..=chr.ref_seq.len());
        let k = rng.gen_range(0..=m.saturating_sub(q).min(192));
        assert_eq!(
            read_equals_ref(chr, &rd, q, (g, k)),
            scalar_read_equals_ref(chr, &rd, q, (g, k)),
            "read_equals_ref case={case} q={q} g={g} k={k}"
        );
    }
}

/// 1,000,000 seeded parity cases comparing `(end, edits, alt)` against the scalar oracle (0 diffs).
#[test]
fn seeded_parity_1m_cases_match_scalar_oracle() {
    let idx = build_oracle_index();
    let chr = &idx.chroms[0];
    let cfg = AlignConfig::default();
    let ref_len = chr.ref_seq.len();
    let mut rng = ChaCha8Rng::seed_from_u64(0x4193_0001);
    let pool = build_read_pool(chr, &mut rng, 4_096);
    let key_offsets = [0usize, 1, 63, 64, 65, 127, 128, 129];

    for case in 0..1_000_000usize {
        let read = &pool[rng.gen_range(0..pool.len())];
        let m = usize::from(read.len);
        let right = (case & 1) == 0;
        let r_pos = if m == 0 {
            0
        } else if case.trailing_zeros() >= 3 {
            key_offsets[rng.gen_range(0..key_offsets.len())].min(m)
        } else {
            rng.gen_range(0..=m)
        };
        let g_pos = match case % 16 {
            0 => key_offsets[rng.gen_range(0..key_offsets.len())],
            1 => ref_len + rng.gen_range(0..=8), // includes g_until > ref_len and contig end
            2 => ref_len.saturating_sub(rng.gen_range(0..=8)),
            _ => rng.gen_range(0..=ref_len),
        };
        if right {
            let got = extend_exon_right(chr, read, r_pos, g_pos);
            let want = scalar_extend_exon_right(chr, read, r_pos, g_pos);
            assert_eq!(got, want, "right case={case} m={m} r={r_pos} g={g_pos}");
        } else {
            let got = extend_exon_left(chr, read, r_pos, g_pos);
            let want = scalar_extend_exon_left(chr, read, r_pos, g_pos);
            assert_eq!(got, want, "left case={case} m={m} r={r_pos} g={g_pos}");
        }
        if case.trailing_zeros() >= 5 && g_pos <= ref_len {
            let max_l = (m - r_pos).min(ref_len - g_pos);
            let len = if max_l == 0 {
                0
            } else {
                rng.gen_range(0..=max_l)
            };
            let ctx = dummy_ctx(chr, read, &cfg);
            assert_eq!(
                count_block_edits(&ctx, r_pos, g_pos, len),
                scalar_count_block_edits(chr, read, r_pos, g_pos, len),
                "block case={case} r={r_pos} g={g_pos} len={len}"
            );
        }
    }
}

//! Tier 0 (`u64x8` AVX-512 `vpshrdvq` + `vpopcntq`) and Tier 1A (`XOR + tzcnt` Micro-WFA).
#![allow(
    unsafe_code,
    reason = "AVX-512 u64x8 vpshrdvq and vpopcntq horizontal Tier-0 dual-bitplane kernel"
)]
#![allow(
    clippy::similar_names,
    reason = "canonical lo/hi dual-bitplane SIMD register names"
)]

use crate::aligner::{IndexedChrom, VirtualTranscriptWindow};
use crate::aligner_exec::AlignConfig;
use crate::aligner_rescue::{is_adapter_3p_at, is_adapter_5p_at};
use crate::aligner_verify::{
    MateAlignment, build_virtual_mate, compute_genomic_diff_words, compute_template_diff_words,
    count_range_ones, score_with_softclip, update_best_mate,
};
use crate::realign::{
    BucketReadQuery, BucketVerifyResult, RealignTier, SplicedLocusTemplate, best_range_indel_split,
    realign_abridged_gapped,
};
use crate::seq::PackedRead2Bit;

const MAX_WFA_S: usize = 3;

pub(crate) fn run_tier0_batches(
    tpl: &SplicedLocusTemplate,
    queries: &[BucketReadQuery],
    max_subs: u8,
    out: &mut [BucketVerifyResult],
) {
    #[cfg(target_arch = "x86_64")]
    let has_zen5_t0 = std::arch::is_x86_feature_detected!("avx512f")
        && std::arch::is_x86_feature_detected!("avx512vbmi2")
        && std::arch::is_x86_feature_detected!("avx512vpopcntdq");

    let mut base = 0usize;
    while base + 8 <= queries.len() {
        #[cfg(target_arch = "x86_64")]
        if has_zen5_t0 {
            // SAFETY: `avx512f`, `avx512vbmi2`, and `avx512vpopcntdq` were checked at runtime.
            unsafe {
                tier0_u64x8_avx512(
                    tpl,
                    &queries[base..base + 8],
                    max_subs,
                    &mut out[base..base + 8],
                );
            }
            base += 8;
            continue;
        }
        for i in base..base + 8 {
            tier0_scalar_one(tpl, &queries[i], max_subs, &mut out[i]);
        }
        base += 8;
    }
    for i in base..queries.len() {
        tier0_scalar_one(tpl, &queries[i], max_subs, &mut out[i]);
    }
}

pub(crate) fn run_tier1a_pending(
    tpl: &SplicedLocusTemplate,
    queries: &[BucketReadQuery],
    band: u8,
    out: &mut [BucketVerifyResult],
) -> Vec<usize> {
    let mut pending = Vec::new();
    for (idx, res) in out.iter_mut().enumerate() {
        if res.edit_distance != u8::MAX {
            continue;
        }
        if let Some(d) = try_tier1a_microwfa_k3(tpl, &queries[idx], band) {
            res.edit_distance = d;
            res.tier = RealignTier::Tier1AMicroWfa;
        } else {
            pending.push(idx);
        }
    }
    pending
}

pub(crate) fn tier0_scalar_one(
    tpl: &SplicedLocusTemplate,
    q: &BucketReadQuery,
    max_subs: u8,
    dst: &mut BucketVerifyResult,
) {
    let m = usize::from(q.read.len);
    let delta = usize::from(q.stagger_offset);
    if m == 0 || delta + m > tpl.valid_len() {
        return;
    }
    let mut errs = 0u32;
    let mut alts = 0u32;
    let mut edge_err = false;
    for w in 0..3 {
        let valid_bits = m.saturating_sub(w * 64).min(64);
        if valid_bits == 0 {
            break;
        }
        let mask = if valid_bits == 64 {
            u64::MAX
        } else {
            (1u64 << valid_bits) - 1
        };
        let off = delta + w * 64;
        let rl = SplicedLocusTemplate::extract_u64(&tpl.ref_lo, off);
        let rh = SplicedLocusTemplate::extract_u64(&tpl.ref_hi, off);
        let al = SplicedLocusTemplate::extract_u64(&tpl.alt_lo, off);
        let ah = SplicedLocusTemplate::extract_u64(&tpl.alt_hi, off);
        let tv = SplicedLocusTemplate::extract_u64(&tpl.valid_mask, off);
        let valid_hq = (!q.read.n_mask[w]) & tv & mask;
        let diff_ref = (q.read.seq_lo[w] ^ rl) | (q.read.seq_hi[w] ^ rh);
        let diff_alt = (q.read.seq_lo[w] ^ al) | (q.read.seq_hi[w] ^ ah);
        let true_err = ((diff_ref & diff_alt) | !valid_hq) & mask;
        let alt_hit = diff_ref & !diff_alt & valid_hq;
        edge_err |= has_word_edge_err(w, true_err, m);
        errs += true_err.count_ones();
        alts += alt_hit.count_ones();
    }
    let non_hp = has_non_homopolymer_5p(&q.read);
    #[expect(
        clippy::cast_possible_truncation,
        reason = "errs <= 255 and alts <= 192"
    )]
    if errs == 0
        || (errs <= u32::from(max_subs)
            && !edge_err
            && non_hp
            && try_tier1a_microwfa_k3(tpl, q, (errs as u8) - 1).is_none())
    {
        dst.edit_distance = errs as u8;
        dst.vcf_alt_matches = alts as u8;
        dst.tier = RealignTier::Tier0HammingVcf;
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx512f,avx512vbmi2,avx512vpopcntdq")]
#[expect(
    clippy::too_many_lines,
    reason = "single-pass 8-lane AVX-512 Tier-0 funnel-shift kernel"
)]
unsafe fn tier0_u64x8_avx512(
    tpl: &SplicedLocusTemplate,
    batch: &[BucketReadQuery],
    max_subs: u8,
    out: &mut [BucketVerifyResult],
) {
    use core::arch::x86_64::{
        _mm512_add_epi64, _mm512_and_si512, _mm512_andnot_si512, _mm512_loadu_si512,
        _mm512_or_si512, _mm512_permutexvar_epi64, _mm512_popcnt_epi64, _mm512_set1_epi64,
        _mm512_shrdv_epi64, _mm512_storeu_si512, _mm512_xor_si512,
    };

    let load_5 = |arr: &[u64; 5]| {
        let padded = [arr[0], arr[1], arr[2], arr[3], arr[4], 0, 0, 0];
        // SAFETY: `padded` is 64 bytes on stack.
        unsafe { _mm512_loadu_si512(padded.as_ptr().cast()) }
    };
    let load_8 = |arr: &[u64; 8]| {
        // SAFETY: `arr` is 64 bytes on stack.
        unsafe { _mm512_loadu_si512(arr.as_ptr().cast()) }
    };

    let v_ref_lo = load_5(&tpl.ref_lo);
    let v_ref_hi = load_5(&tpl.ref_hi);
    let v_alt_lo = load_5(&tpl.alt_lo);
    let v_alt_hi = load_5(&tpl.alt_hi);
    let v_tpl_val = load_5(&tpl.valid_mask);

    let mut q_word_idx = [0u64; 8];
    let mut bit_shifts = [0u64; 8];
    let mut fits_tpl = [false; 8];
    for l in 0..8 {
        let d = usize::from(batch[l].stagger_offset);
        let m = usize::from(batch[l].read.len);
        fits_tpl[l] = m > 0 && d + m <= tpl.valid_len();
        q_word_idx[l] = (d >> 6) as u64;
        bit_shifts[l] = (d & 63) as u64;
    }

    let v_bshift = load_8(&bit_shifts);
    let v_one = _mm512_set1_epi64(1);
    let mut v_widx = load_8(&q_word_idx);
    let mut v_err_sum = _mm512_set1_epi64(0);
    let mut v_alt_sum = _mm512_set1_epi64(0);
    let mut true_errs_host = [[0u64; 8]; 3];

    for (w, err_slot) in true_errs_host.iter_mut().enumerate() {
        let mut ql_arr = [0u64; 8];
        let mut qh_arr = [0u64; 8];
        let mut qv_arr = [0u64; 8];
        let mut mask_arr = [0u64; 8];
        for l in 0..8 {
            ql_arr[l] = batch[l].read.seq_lo[w];
            qh_arr[l] = batch[l].read.seq_hi[w];
            qv_arr[l] = !batch[l].read.n_mask[w];
            let vb = usize::from(batch[l].read.len)
                .saturating_sub(w * 64)
                .min(64);
            mask_arr[l] = if vb == 64 {
                u64::MAX
            } else if vb == 0 {
                0
            } else {
                (1u64 << vb) - 1
            };
        }
        let v_ql = load_8(&ql_arr);
        let v_qh = load_8(&qh_arr);
        let v_qv = load_8(&qv_arr);
        let v_mask = load_8(&mask_arr);

        let v_widx1 = _mm512_add_epi64(v_widx, v_one);
        let rl = _mm512_shrdv_epi64(
            _mm512_permutexvar_epi64(v_widx, v_ref_lo),
            _mm512_permutexvar_epi64(v_widx1, v_ref_lo),
            v_bshift,
        );
        let rh = _mm512_shrdv_epi64(
            _mm512_permutexvar_epi64(v_widx, v_ref_hi),
            _mm512_permutexvar_epi64(v_widx1, v_ref_hi),
            v_bshift,
        );
        let al = _mm512_shrdv_epi64(
            _mm512_permutexvar_epi64(v_widx, v_alt_lo),
            _mm512_permutexvar_epi64(v_widx1, v_alt_lo),
            v_bshift,
        );
        let ah = _mm512_shrdv_epi64(
            _mm512_permutexvar_epi64(v_widx, v_alt_hi),
            _mm512_permutexvar_epi64(v_widx1, v_alt_hi),
            v_bshift,
        );
        let tv = _mm512_shrdv_epi64(
            _mm512_permutexvar_epi64(v_widx, v_tpl_val),
            _mm512_permutexvar_epi64(v_widx1, v_tpl_val),
            v_bshift,
        );
        let v_valid = _mm512_and_si512(_mm512_and_si512(v_qv, tv), v_mask);

        let diff_ref = _mm512_or_si512(_mm512_xor_si512(v_ql, rl), _mm512_xor_si512(v_qh, rh));
        let diff_alt = _mm512_or_si512(_mm512_xor_si512(v_ql, al), _mm512_xor_si512(v_qh, ah));
        let raw_err = _mm512_and_si512(_mm512_and_si512(diff_ref, diff_alt), v_mask);
        let true_err = _mm512_or_si512(raw_err, _mm512_andnot_si512(v_valid, v_mask));
        let alt_geno = _mm512_and_si512(_mm512_andnot_si512(diff_alt, diff_ref), v_valid);

        // SAFETY: `err_slot` is 64 bytes on stack.
        unsafe { _mm512_storeu_si512(err_slot.as_mut_ptr().cast(), true_err) };
        v_err_sum = _mm512_add_epi64(v_err_sum, _mm512_popcnt_epi64(true_err));
        v_alt_sum = _mm512_add_epi64(v_alt_sum, _mm512_popcnt_epi64(alt_geno));
        v_widx = v_widx1;
    }

    let mut errs = [0u64; 8];
    let mut alts = [0u64; 8];
    // SAFETY: `errs` is 64 bytes on stack.
    unsafe { _mm512_storeu_si512(errs.as_mut_ptr().cast(), v_err_sum) };
    // SAFETY: `alts` is 64 bytes on stack.
    unsafe { _mm512_storeu_si512(alts.as_mut_ptr().cast(), v_alt_sum) };
    let summary = Tier0LaneSummary {
        fits_tpl,
        true_errs: true_errs_host,
        errs,
        alts,
        max_subs,
    };
    commit_tier0_lanes(tpl, batch, &summary, out);
}

struct Tier0LaneSummary {
    fits_tpl: [bool; 8],
    true_errs: [[u64; 8]; 3],
    errs: [u64; 8],
    alts: [u64; 8],
    max_subs: u8,
}

#[inline]
const fn has_non_homopolymer_5p(read: &PackedRead2Bit) -> bool {
    read.len < 16
        || (((read.seq_lo[0] ^ (read.seq_lo[0] >> 1)) | (read.seq_hi[0] ^ (read.seq_hi[0] >> 1)))
            & 0xFF)
            != 0
}

#[inline]
const fn has_word_edge_err(w: usize, true_err: u64, m: usize) -> bool {
    if true_err == 0 {
        return false;
    }
    let first_pos = w * 64 + (true_err.trailing_zeros() as usize);
    let last_pos = w * 64 + 63 - (true_err.leading_zeros() as usize);
    first_pos < 8 || (last_pos >= 8 && last_pos + 8 >= m)
}

fn commit_tier0_lanes(
    tpl: &SplicedLocusTemplate,
    batch: &[BucketReadQuery],
    sum: &Tier0LaneSummary,
    out: &mut [BucketVerifyResult],
) {
    for l in 0..8 {
        if !sum.fits_tpl[l] {
            continue;
        }
        let m = usize::from(batch[l].read.len);
        let edge_err =
            (0..sum.true_errs.len()).any(|w| has_word_edge_err(w, sum.true_errs[w][l], m));
        let non_hp = has_non_homopolymer_5p(&batch[l].read);
        #[expect(clippy::cast_possible_truncation, reason = "errs <= max_subs <= 255")]
        if sum.errs[l] == 0
            || (sum.errs[l] <= u64::from(sum.max_subs)
                && !edge_err
                && non_hp
                && try_tier1a_microwfa_k3(tpl, &batch[l], (sum.errs[l] as u8) - 1).is_none())
        {
            out[l].edit_distance = sum.errs[l] as u8;
            out[l].vcf_alt_matches = sum.alts[l] as u8;
            out[l].tier = RealignTier::Tier0HammingVcf;
        }
    }
}

pub(crate) fn try_tier1a_microwfa_k3(
    tpl: &SplicedLocusTemplate,
    q: &BucketReadQuery,
    band: u8,
) -> Option<u8> {
    let m = usize::from(q.read.len);
    if m == 0 {
        return Some(0);
    }
    let b = usize::from(band);
    let delta = usize::from(q.stagger_offset);
    let t_start = delta.saturating_sub(b);
    let t_end = (delta + m + b).min(tpl.valid_len());
    if t_end <= t_start || b > 12 {
        return None;
    }

    let max_s_eff = MAX_WFA_S.min(b);
    let mut best_s = MAX_WFA_S + 1;
    let last_t0 = t_end.checked_sub(m.saturating_sub(max_s_eff).max(1))?;
    if t_start > last_t0 {
        return None;
    }

    for t0 in t_start..=last_t0 {
        let cap = max_s_eff.min(best_s - 1);
        if let Some(s) = wfa_from_origin(tpl, &q.read, t0, t_end, cap) {
            if s == 0 {
                return Some(0);
            }
            best_s = best_s.min(s);
        }
    }
    if best_s <= max_s_eff {
        #[expect(clippy::cast_possible_truncation, reason = "best_s <= 3")]
        Some(best_s as u8)
    } else {
        None
    }
}

fn wfa_from_origin(
    tpl: &SplicedLocusTemplate,
    read: &PackedRead2Bit,
    t0: usize,
    t_end: usize,
    max_s_eff: usize,
) -> Option<usize> {
    let m = usize::from(read.len);
    let mut wf = [-1i32; 2 * MAX_WFA_S + 1];
    let lcp0 = vcf_lcp_advance(tpl, read, 0, t0, t_end);
    if lcp0 >= m {
        return Some(0);
    }
    #[expect(
        clippy::cast_possible_truncation,
        clippy::cast_possible_wrap,
        reason = "lcp0 <= 192"
    )]
    {
        wf[MAX_WFA_S] = lcp0 as i32;
    }

    for s in 1..=max_s_eff {
        let mut next_wf = [-1i32; 2 * MAX_WFA_S + 1];
        for (d, slot) in next_wf
            .iter_mut()
            .enumerate()
            .take(MAX_WFA_S + s + 1)
            .skip(MAX_WFA_S - s)
        {
            let reach = expand_wfa_diagonal(&wf, d);
            if reach < 0 {
                continue;
            }
            #[expect(clippy::cast_sign_loss, reason = "reach >= 0 checked")]
            let q_pos = (reach as usize).min(m);
            #[expect(clippy::cast_possible_wrap, reason = "small offsets <= 512")]
            let t_pos_i = (t0 as isize) + (q_pos as isize) + (d as isize) - (MAX_WFA_S as isize);
            if t_pos_i < 0 {
                continue;
            }
            #[expect(clippy::cast_sign_loss, reason = "t_pos_i >= 0 checked")]
            let adv = vcf_lcp_advance(tpl, read, q_pos, t_pos_i as usize, t_end);
            if q_pos + adv >= m {
                return Some(s);
            }
            #[expect(
                clippy::cast_possible_truncation,
                clippy::cast_possible_wrap,
                reason = "q_pos+adv <= 192"
            )]
            {
                *slot = (q_pos + adv) as i32;
            }
        }
        wf = next_wf;
    }
    None
}

#[inline]
fn expand_wfa_diagonal(wf: &[i32; 2 * MAX_WFA_S + 1], d: usize) -> i32 {
    let sub = if wf[d] >= 0 { wf[d] + 1 } else { -1 };
    let ins = if d < 2 * MAX_WFA_S && wf[d + 1] >= 0 {
        wf[d + 1] + 1
    } else {
        -1
    };
    let del = if d > 0 && wf[d - 1] >= 0 {
        wf[d - 1]
    } else {
        -1
    };
    sub.max(ins).max(del)
}

#[inline]
fn vcf_lcp_advance(
    tpl: &SplicedLocusTemplate,
    read: &PackedRead2Bit,
    mut q_pos: usize,
    mut t_pos: usize,
    t_end: usize,
) -> usize {
    let m = usize::from(read.len);
    let mut matched = 0usize;
    while q_pos < m && t_pos < t_end {
        let rem = (m - q_pos).min(t_end - t_pos).min(64);
        let mask = if rem == 64 {
            u64::MAX
        } else {
            (1u64 << rem) - 1
        };
        let ql = PackedRead2Bit::slice_plane(&read.seq_lo, q_pos, rem);
        let qh = PackedRead2Bit::slice_plane(&read.seq_hi, q_pos, rem);
        let qv = !PackedRead2Bit::slice_plane(&read.n_mask, q_pos, rem) & mask;
        let rl = SplicedLocusTemplate::extract_u64(&tpl.ref_lo, t_pos) & mask;
        let rh = SplicedLocusTemplate::extract_u64(&tpl.ref_hi, t_pos) & mask;
        let al = SplicedLocusTemplate::extract_u64(&tpl.alt_lo, t_pos) & mask;
        let ah = SplicedLocusTemplate::extract_u64(&tpl.alt_hi, t_pos) & mask;
        let tv = SplicedLocusTemplate::extract_u64(&tpl.valid_mask, t_pos) & mask;
        let err = ((((ql ^ rl) | (qh ^ rh)) & ((ql ^ al) | (qh ^ ah))) | !(qv & tv)) & mask;
        if err != 0 {
            return matched + (err.trailing_zeros() as usize);
        }
        matched += rem;
        q_pos += rem;
        t_pos += rem;
    }
    matched
}

type VirtualGappedCtx<'a> = (
    (&'a [u64; 3], &'a [u64; 3]),
    (usize, usize),
    &'a AlignConfig,
);

pub(crate) fn try_full_virtual_gapped(
    win: &VirtualTranscriptWindow,
    read: &PackedRead2Bit,
    info: (i32, bool, usize, bool),
    ctx: VirtualGappedCtx<'_>,
    best: &mut Option<MateAlignment>,
) {
    let (diag, is_rc, total_errs, full_ok) = info;
    let ((err_words, alt_words), core, cfg) = ctx;
    let (m, max_ed) = (usize::from(read.len), cfg.max_edits_for_len(read.len));
    if full_ok && total_errs <= usize::from(max_ed) {
        let (ed, alts) = (
            u8::try_from(total_errs).unwrap_or(u8::MAX),
            u8::try_from(count_range_ones(alt_words, 0, m)).unwrap_or(0),
        );
        let tier = RealignTier::Tier0HammingVcf;
        if let Some(c) = build_virtual_mate(win, is_rc, (diag, diag, 0, m), (ed, ed, alts, 0), tier)
        {
            update_best_mate(best, c);
        }
    }
    if total_errs >= 2
        && let Some(hit) =
            realign_abridged_gapped(read, (err_words, alt_words), core, max_ed, |s| {
                compute_template_diff_words(&win.template, read, diag + i32::from(s))
            })
    {
        let coords = (
            diag + i32::from(hit.left_shift),
            diag + i32::from(hit.right_shift),
            0,
            m,
        );
        let sc = (hit.score, hit.core_edits, hit.alt_matches, 0);
        if let Some(mut c) = build_virtual_mate(win, is_rc, coords, sc, RealignTier::Tier1AMicroWfa)
        {
            (c.indel_r_pos, c.indel_delta) = hit.indel1;
            if let Some((r2, d2)) = hit.indel2 {
                c.set_extra_indel(u16::from(r2), d2);
            }
            update_best_mate(best, c);
        }
    }
}

/// Bridge 5' or 3' exonic `1..=10 bp` indels on a rescued spliced alignment and score soft-clips.
pub(crate) fn finalize_rescued_mate(
    chr: &IndexedChrom,
    read: &PackedRead2Bit,
    max_edits: u8,
    pen: u8,
    mut mate: MateAlignment,
) -> Option<MateAlignment> {
    let m = usize::from(read.len);
    if mate.junc_cnt > 0 && mate.span_cnt >= 2 {
        if mate.r_start >= 4 && !is_adapter_5p_at(read, 0) {
            bridge_left_splice_indel(chr, read, &mut mate);
        }
        let r_e = usize::from(mate.r_end);
        if m.saturating_sub(r_e) >= 4 && !is_adapter_3p_at(read, r_e) {
            bridge_right_splice_indel(chr, read, &mut mate);
        }
    }
    let (r_s, r_e) = (usize::from(mate.r_start), usize::from(mate.r_end));
    let aligned_len = r_e.saturating_sub(r_s);
    if aligned_len < 28 || aligned_len * 2 < count_range_ones(&read.hq_mask, 0, m) {
        return None;
    }
    let (_, n_ind) = mate.indels();
    let base_score = if n_ind == 0 {
        mate.core_edits.saturating_add(pen)
    } else {
        let indel_bp = mate.core_edits.saturating_sub(mate.sub_edits());
        let ind_pen = u8::try_from(n_ind).unwrap_or(1) + (indel_bp >> 3);
        mate.sub_edits().saturating_add(ind_pen).saturating_add(pen)
    };
    let (score, soft_clipped) = score_with_softclip(read, r_s, r_e, base_score);
    if score > max_edits
        || (soft_clipped > 0
            && mate.junc_cnt == 0
            && usize::from(mate.core_edits) * 8 > aligned_len)
    {
        return None;
    }
    (mate.edit_distance, mate.soft_clipped) = (score, soft_clipped);
    Some(mate)
}

fn bridge_left_splice_indel(chr: &IndexedChrom, read: &PackedRead2Bit, mate: &mut MateAlignment) {
    let r_s = usize::from(mate.r_start);
    let mut sp0 = mate.spans[0];
    let r_j0 = r_s + usize::from(sp0.matched_bases);
    let d_0 = i64::from(sp0.start) - i64::try_from(r_s).unwrap_or(0);
    let (ew_0, aw_0) = compute_genomic_diff_words(chr, read, d_0);
    let old_ed = count_range_ones(&ew_0, r_s, r_j0);
    let old_alt = count_range_ones(&aw_0, r_s, r_j0);

    for mag in 1..=10i8 {
        for delta in [-mag, mag] {
            let d_l = d_0 - i64::from(delta);
            let ins = usize::try_from((-delta).max(0)).unwrap_or(0);
            if d_l < 0 || r_j0 < ins + 8 {
                continue;
            }
            let (ew_l, aw_l) = compute_genomic_diff_words(chr, read, d_l);
            if let Some((b, ed_sum)) = best_range_indel_split(&ew_l, &ew_0, (0, r_j0), ins)
                && ed_sum <= 1
                && ed_sum <= old_ed + 1
                && let (Ok(s_u32), Ok(b_u8)) = (u32::try_from(d_l), u8::try_from(b))
                && sp0.end > s_u32
                && let Ok(mb) = u16::try_from(sp0.end - s_u32)
            {
                (sp0.start, sp0.matched_bases) = (s_u32, mb);
                mate.spans[0] = sp0;
                mate.junctions[0].left_anchor = mb;
                mate.r_start = 0;
                (mate.indel_r_pos, mate.indel_delta) = (b_u8, delta);
                mate.tier = RealignTier::Tier1AMicroWfa;
                let new_alt =
                    count_range_ones(&aw_l, 0, b) + count_range_ones(&aw_0, b + ins, r_j0);
                let (o_ed, n_ed) = (
                    u8::try_from(old_ed).unwrap_or(0),
                    u8::try_from(ed_sum).unwrap_or(0),
                );
                mate.core_edits = mate
                    .core_edits
                    .saturating_sub(o_ed)
                    .saturating_add(n_ed)
                    .saturating_add(delta.unsigned_abs());
                let (o_al, n_al) = (
                    u8::try_from(old_alt).unwrap_or(0),
                    u8::try_from(new_alt).unwrap_or(0),
                );
                mate.alt_matches = mate.alt_matches.saturating_sub(o_al).saturating_add(n_al);
                return;
            }
        }
    }
}

fn bridge_right_splice_indel(chr: &IndexedChrom, read: &PackedRead2Bit, mate: &mut MateAlignment) {
    let (m, r_e) = (usize::from(read.len), usize::from(mate.r_end));
    let last = usize::from(mate.span_cnt - 1);
    let mut sp_l = mate.spans[last];
    let r_j = r_e.saturating_sub(usize::from(sp_l.matched_bases));
    let d_last = i64::from(sp_l.end) - i64::try_from(r_e).unwrap_or(0);
    let (ew_0, aw_0) = compute_genomic_diff_words(chr, read, d_last);
    let old_ed = count_range_ones(&ew_0, r_j, r_e);
    let old_alt = count_range_ones(&aw_0, r_j, r_e);
    let chr_len_i = i64::try_from(chr.ref_seq.len()).unwrap_or(0);

    for mag in 1..=10i8 {
        for delta in [-mag, mag] {
            let d_r = d_last + i64::from(delta);
            let ins = usize::try_from((-delta).max(0)).unwrap_or(0);
            let g_stop = d_r + i64::try_from(m).unwrap_or(0);
            if g_stop <= i64::from(sp_l.start) || g_stop > chr_len_i || m < r_j + ins + 8 {
                continue;
            }
            let (ew_r, aw_r) = compute_genomic_diff_words(chr, read, d_r);
            if let Some((b, ed_sum)) = best_range_indel_split(&ew_0, &ew_r, (r_j, m), ins)
                && ed_sum <= 1
                && ed_sum <= old_ed + 1
                && let (Ok(e_u32), Ok(b_u8)) = (u32::try_from(g_stop), u8::try_from(b))
                && let Ok(mb) = u16::try_from(e_u32 - sp_l.start)
            {
                (sp_l.end, sp_l.matched_bases) = (e_u32, mb);
                mate.spans[last] = sp_l;
                mate.junctions[usize::from(mate.junc_cnt - 1)].right_anchor = mb;
                mate.r_end = read.len;
                if mate.indel_delta == 0 {
                    (mate.indel_r_pos, mate.indel_delta) = (b_u8, delta);
                } else {
                    mate.set_extra_indel(u16::from(b_u8), delta);
                }
                mate.tier = RealignTier::Tier1AMicroWfa;
                let new_alt = count_range_ones(&aw_0, r_j, b) + count_range_ones(&aw_r, b + ins, m);
                let (o_ed, n_ed) = (
                    u8::try_from(old_ed).unwrap_or(0),
                    u8::try_from(ed_sum).unwrap_or(0),
                );
                mate.core_edits = mate
                    .core_edits
                    .saturating_sub(o_ed)
                    .saturating_add(n_ed)
                    .saturating_add(delta.unsigned_abs());
                let (o_al, n_al) = (
                    u8::try_from(old_alt).unwrap_or(0),
                    u8::try_from(new_alt).unwrap_or(0),
                );
                mate.alt_matches = mate.alt_matches.saturating_sub(o_al).saturating_add(n_al);
                return;
            }
        }
    }
}

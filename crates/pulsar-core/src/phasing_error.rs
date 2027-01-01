//! Clean-room platform-aware error models, biological RNA editing/modification motifs,
//! indel haplotype-consistency (`2x2` Fisher + `r^2`) filters, and singleton calling gates.
//!
//! Strictly derived from published mathematical models: Li (2011), Longshot (Edge & Bansal 2019),
//! `WhatsHap` (Martin et al. 2016), and Clair3-RNA (Zheng et al. 2025).

use rustc_hash::FxHashMap;

use crate::aligner::VariantSplicedIndex;
use crate::aligner_long::LongReadAlignment;
use crate::config::LongReadPlatform;
use crate::fmath;
use crate::phasing::{DiscoveredRnaVariant, PhasingConfig, ReadVarObs, VariantClass};
use crate::phasing_indel::IndelKey;
use crate::phasing_model::HomModel;
use crate::splicing::{HaplotypeTag, SpliceStrand};
use crate::stats::{
    exact_beta_binomial_two_sided_p, exact_binomial_two_sided_p, fisher_exact_two_sided_2x2,
};

const LN_TO_PHRED: f64 = 10.0 / std::f64::consts::LN_10;
const FLAT_INDEL_ERROR: f64 = 0.025;
const ADAR_CLUSTER_MIN: usize = 3;
const ADAR_CLUSTER_WINDOW: u32 = 100;

/// Resolve the effective platform for `cfg`: explicit `Some(p)` is always honored (so
/// `--preset ont-cdna --allow-homopolymer-indels true` stays `OntCdna`), while `None` infers
/// `Hifi` when legacy callers set `allow_homopolymer_indels: true` else `OntCdna`.
#[inline]
pub(crate) const fn effective_platform(cfg: &PhasingConfig) -> LongReadPlatform {
    match cfg.platform {
        Some(p) => p,
        None if cfg.allow_homopolymer_indels => LongReadPlatform::Hifi,
        None => LongReadPlatform::OntCdna,
    }
}

/// Longest homopolymer run flanking `pos` (`>= min_run`), widened to `self_run` when `pos` extends
/// that flank (so shifted-HP MNVs like `AAAAACAAAA -> AAAACAAAAA` hit `>= 5` on both sites, `#412`).
pub(crate) fn homopolymer_flank_len(ref_seq: &[u8], pos: usize, min_run: usize) -> usize {
    let run_left = |end: usize, b: u8| {
        ref_seq[..end]
            .iter()
            .rev()
            .take_while(|c| c.eq_ignore_ascii_case(&b))
            .count()
    };
    let run_right = |start: usize, b: u8| {
        ref_seq[start..]
            .iter()
            .take_while(|c| c.eq_ignore_ascii_case(&b))
            .count()
    };
    let l = pos.checked_sub(1).map_or(0, |p| run_left(pos, ref_seq[p]));
    let r = ref_seq.get(pos + 1).map_or(0, |&b| run_right(pos + 1, b));
    let flank = l.max(r);
    if flank < min_run {
        return 0;
    }
    let pb = ref_seq[pos];
    let self_run = 1 + run_left(pos, pb) + run_right(pos + 1, pb);
    flank.max(self_run)
}

/// Sorted exon-span index over phased reads on one chromosome for `O(log P)` indel `2x2` tallies.
pub(crate) struct PhasedSpanIndex {
    /// `(start, end, r_idx, phase_set_1b, is_h1)` sorted by `(start, end, r_idx)`.
    spans: Vec<(u32, u32, u32, u32, bool)>,
    max_end: Vec<u32>,
}

impl PhasedSpanIndex {
    pub(crate) fn build(
        r_list: &[u32],
        alignments: &[Option<LongReadAlignment>],
        read_ps_tags: &[Option<(u32, HaplotypeTag)>],
    ) -> Self {
        let mut spans = Vec::new();
        for &r_idx in r_list {
            let Some(Some((ps, hap))) = read_ps_tags.get(r_idx as usize) else {
                continue;
            };
            if *hap == HaplotypeTag::Unknown {
                continue;
            }
            let is_h1 = *hap == HaplotypeTag::AltH1;
            if let Some(aln) = alignments.get(r_idx as usize).and_then(Option::as_ref) {
                for sp in &aln.spans {
                    if sp.end > sp.start {
                        spans.push((sp.start, sp.end, r_idx, *ps, is_h1));
                    }
                }
            }
        }
        spans.sort_unstable_by_key(|s| (s.0, s.1, s.2));
        let mut mx = 0u32;
        let max_end = spans
            .iter()
            .map(|s| {
                mx = mx.max(s.1);
                mx
            })
            .collect();
        Self { spans, max_end }
    }

    pub(crate) const fn is_empty(&self) -> bool {
        self.spans.is_empty()
    }

    /// Tally `[H1_ref, H1_alt, H2_ref, H2_alt]` across all phased reads covering `[pos, end_pos]`.
    pub(crate) fn tally_indel_2x2(
        &self,
        pos: u32,
        end_pos: u32,
        alt_reads: &[(usize, SpliceStrand)],
    ) -> Option<(u32, [u32; 4])> {
        let hi = self.spans.partition_point(|s| s.0 <= pos);
        let lo = self.max_end[..hi].partition_point(|&me| me < end_pos);
        let mut by_ps: FxHashMap<u32, [u32; 4]> = FxHashMap::default();
        for &(_, end, r_idx, ps, is_h1) in &self.spans[lo..hi] {
            if end < end_pos {
                continue;
            }
            let is_alt = alt_reads
                .binary_search_by_key(&(r_idx as usize), |&(r, _)| r)
                .is_ok();
            let slot = (usize::from(!is_h1) << 1) | usize::from(is_alt);
            by_ps.entry(ps).or_insert([0; 4])[slot] += 1;
        }
        by_ps
            .into_iter()
            .max_by_key(|&(ps, c)| (c[0] + c[1] + c[2] + c[3], c[1] + c[3], u32::MAX - ps))
    }
}

/// Outcome of the `2x2` haplotype-consistency and phasing check for a candidate indel.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct IndelHapVerdict {
    /// True if systematic bi-haplotype het error (`BOTH_HP`) should be rejected.
    pub(crate) reject_both_hp: bool,
    pub(crate) phase_set_1b: Option<u32>,
    pub(crate) alt_on_hap1: bool,
    /// True if strongly phased ASE-skewed het indel may be rescued down to `AF >= 0.15`.
    pub(crate) ase_rescue: bool,
    pub(crate) hap_phred: u8,
}

/// Evaluate `[H1_ref, H1_alt, H2_ref, H2_alt]` for bi-haplotype artifacts, strict phasing, and
/// phased ASE rescue (Longshot / `WhatsHap`).
#[expect(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    reason = "clamped to 0..=99"
)]
pub(crate) fn evaluate_indel_haplotype(
    ps: u32,
    [n10, n11, n20, n21]: [u32; 4],
    filter_enabled: bool,
) -> IndelHapVerdict {
    let (h1_tot, h2_tot) = (n10 + n11, n20 + n21);
    let f_h1 = f64::from(n11) / f64::from(h1_tot.max(1));
    let f_h2 = f64::from(n21) / f64::from(h2_tot.max(1));
    let (f_maj, f_min) = (f_h1.max(f_h2), f_h1.min(f_h2));
    let denom = f64::from(h1_tot) * f64::from(h2_tot) * f64::from(n10 + n20) * f64::from(n11 + n21);
    let d = f64::from(n10) * f64::from(n21) - f64::from(n11) * f64::from(n20);
    let r2 = if denom > 0.0 { (d * d) / denom } else { 0.0 };
    let p_hap = fisher_exact_two_sided_2x2(n10, n11, n20, n21);
    let alt_on_hap1 = f_h1 > f_h2;
    let minor_conc = if alt_on_hap1 {
        n11.min(n20)
    } else {
        n10.min(n21)
    };
    let strong_hap_enrichment =
        p_hap <= 1e-3 && f_min <= 0.12 && f_maj >= 4.0 * f_min && minor_conc >= 3;
    let reject_both_hp = filter_enabled
        && h1_tot >= 2
        && h2_tot >= 2
        && n11 >= 2
        && n21 >= 2
        && (r2 < 0.35 || p_hap > 0.05)
        && !strong_hap_enrichment
        && f_maj < 0.80;
    let strict_phase = !reject_both_hp
        && p_hap <= 0.05
        && minor_conc >= 2
        && (r2 >= 0.50 || strong_hap_enrichment);
    let ase_rescue =
        !reject_both_hp && r2 >= 0.65 && p_hap <= 0.01 && f_maj >= 0.50 && f_min <= 0.15;
    let hap_phred = (-fmath::ln(p_hap.max(1e-10)) * LN_TO_PHRED)
        .round()
        .clamp(0.0, 99.0) as u8;
    IndelHapVerdict {
        reject_both_hp,
        phase_set_1b: (strict_phase || ase_rescue).then_some(ps),
        alt_on_hap1: (strict_phase || ase_rescue) && alt_on_hap1,
        ase_rescue,
        hap_phred,
    }
}

/// Exact reference homopolymer run length adjacent to a left-normalized indel (`1` if non-HP).
pub(crate) fn indel_hp_run(ref_seq: &[u8], norm_pos: usize, core: &[u8]) -> usize {
    let Some(&first) = core.first() else {
        return 1;
    };
    let b0 = first.to_ascii_uppercase();
    if !core.iter().all(|b| b.to_ascii_uppercase() == b0) {
        return 1;
    }
    let after = ref_seq.get(norm_pos + 1..).map_or(0, |s| {
        s.iter().take_while(|c| c.eq_ignore_ascii_case(&b0)).count()
    });
    let at_anchor = usize::from(
        ref_seq
            .get(norm_pos)
            .is_some_and(|c| c.eq_ignore_ascii_case(&b0)),
    );
    (after + at_anchor).max(1)
}

/// True when a dinucleotide or trinucleotide tandem repeat (`period 2..=3`, `>= 3` copies) starts
/// immediately after the left-normalized indel anchor.
pub(crate) fn is_str_context(ref_seq: &[u8], norm_pos: usize) -> bool {
    let start = norm_pos + 1;
    for p in 2..=3usize {
        if start + 3 * p > ref_seq.len() {
            continue;
        }
        let unit = &ref_seq[start..start + p];
        if unit.iter().all(|c| c.eq_ignore_ascii_case(&unit[0])) {
            continue;
        }
        let repeats = ref_seq[start..start + 3 * p]
            .iter()
            .zip(unit.iter().cycle())
            .all(|(a, b)| a.eq_ignore_ascii_case(b));
        if repeats {
            return true;
        }
    }
    false
}

/// True if 5-mer `w` matches sense `DRACH` (`[AGT][AG]AC[ACT]`) or antisense `DGTYH`.
pub(crate) fn is_drach_5mer(w: &[u8]) -> bool {
    if w.len() != 5 {
        return false;
    }
    let b = [
        w[0].to_ascii_uppercase(),
        w[1].to_ascii_uppercase(),
        w[2].to_ascii_uppercase(),
        w[3].to_ascii_uppercase(),
        w[4].to_ascii_uppercase(),
    ];
    let sense = matches!(b[0], b'A' | b'G' | b'T')
        && matches!(b[1], b'A' | b'G')
        && b[2] == b'A'
        && b[3] == b'C'
        && matches!(b[4], b'A' | b'C' | b'T');
    let anti = matches!(b[0], b'A' | b'G' | b'T')
        && b[1] == b'G'
        && b[2] == b'T'
        && matches!(b[3], b'C' | b'T')
        && matches!(b[4], b'A' | b'C' | b'T');
    sense || anti
}

/// True if an exact `DRACH` 5-mer (sense or revcomp) overlaps `[norm_pos-2 ..= norm_pos+ref_len+2]`.
pub(crate) fn overlaps_drach(ref_seq: &[u8], norm_pos: usize, ref_len: usize) -> bool {
    let lo = norm_pos.saturating_sub(2);
    let hi = (norm_pos + ref_len + 3).min(ref_seq.len());
    hi >= lo + 5 && ref_seq[lo..hi].windows(5).any(is_drach_5mer)
}

/// Smooth Li (2011) + Clair3-RNA protocol- and context-conditioned per-read indel error rate.
pub(crate) fn indel_context_error(ref_seq: &[u8], key: &IndelKey, cfg: &PhasingConfig) -> f64 {
    if !cfg.context_indel_error {
        return FLAT_INDEL_ERROR;
    }
    let is_del = key.ref_allele.len() > key.alt_allele.len();
    let core = if is_del {
        &key.ref_allele[1..]
    } else {
        &key.alt_allele[1..]
    };
    let len = core.len().max(1);
    let pos = key.pos_0b as usize;
    let hp_run = indel_hp_run(ref_seq, pos, core);
    let plat = effective_platform(cfg);
    let (e0, alpha) = match plat {
        LongReadPlatform::Hifi => {
            let e = if hp_run >= 4 && len == 1 {
                0.01 + 0.04 * f64::from(u32::try_from((hp_run - 3).min(4)).unwrap_or(4))
            } else {
                0.01
            };
            (e, 0.0)
        }
        LongReadPlatform::OntCdna => (if is_del { 0.05 } else { 0.03 }, 0.6),
        LongReadPlatform::OntDrna => (if is_del { 0.10 } else { 0.04 }, 1.2),
    };
    let hp_excess = f64::from(u32::try_from(hp_run.saturating_sub(1)).unwrap_or(u32::MAX));
    let hp_mult = 1.0 + alpha * hp_excess / f64::from(u32::try_from(len).unwrap_or(1));
    let str_mult = if is_str_context(ref_seq, pos) {
        1.5
    } else {
        1.0
    };
    let drach_mult = if plat == LongReadPlatform::OntDrna
        && overlaps_drach(ref_seq, pos, key.ref_allele.len())
    {
        1.8
    } else {
        1.0
    };
    (e0 * hp_mult * str_mult * drach_mult).min(0.45)
}

#[expect(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    reason = "clamped 0..=99"
)]
fn phred_gap(ln_gap: f64) -> u8 {
    let phred = (ln_gap.max(0.0) * LN_TO_PHRED).round();
    (phred as u32).min(99) as u8
}

/// Heterozygous indel `GQ` via Binomial LLR against context error `H0: f <= e_ctx`.
pub(crate) fn compute_indel_het_gq(ref_cnt: u32, alt_cnt: u32, e_ctx: f64, ase_rescue: bool) -> u8 {
    let n = ref_cnt.saturating_add(alt_cnt);
    if n == 0 || alt_cnt == 0 {
        return 0;
    }
    let (r, k) = (f64::from(ref_cnt), f64::from(alt_cnt));
    let af = k / f64::from(n);
    if af <= e_ctx {
        return 0;
    }
    let ll_hom_ref = r * fmath::ln(1.0 - e_ctx) + k * fmath::ln(e_ctx);
    if ase_rescue {
        let ll_mle = k * fmath::ln(af)
            + if ref_cnt == 0 {
                0.0
            } else {
                r * fmath::ln(1.0 - af)
            };
        return phred_gap(ll_mle - ll_hom_ref);
    }
    let ll_het = -(r + k) * std::f64::consts::LN_2;
    let ll_hom_alt = k * fmath::ln(1.0 - e_ctx) + r * fmath::ln(e_ctx);
    phred_gap(ll_het - ll_hom_ref.max(ll_hom_alt))
}

/// Binomial LLR `QUAL` of a homozygous-ALT indel against context error `H0: f <= e_ctx`.
pub(crate) fn compute_indel_hom_qual(ref_cnt: u32, alt_cnt: u32, e_ctx: f64) -> u8 {
    let n = ref_cnt.saturating_add(alt_cnt);
    if n == 0 || alt_cnt == 0 {
        return 0;
    }
    let (r, k) = (f64::from(ref_cnt), f64::from(alt_cnt));
    let af = k / f64::from(n);
    if af <= e_ctx {
        return 0;
    }
    let ll_err = r * fmath::ln(1.0 - e_ctx) + k * fmath::ln(e_ctx);
    let ll_obs = k * fmath::ln(af)
        + if ref_cnt == 0 {
            0.0
        } else {
            r * fmath::ln(1.0 - af)
        };
    phred_gap(ll_obs - ll_err)
}

/// Dual-strand Fisher bias check for indels, STRICTLY on `OntCdna` (NEVER `OntDrna`!).
/// Requires both strands to carry `>= 3` covering reads so single-strand-covered loci are never
/// rejected for lacking an opposite strand to contradict them.
pub(crate) fn fails_indel_strand_bias(
    plat: LongReadPlatform,
    (fwd_r, fwd_a, rev_r, rev_a): (u32, u32, u32, u32),
) -> bool {
    if plat != LongReadPlatform::OntCdna {
        return false;
    }
    let (fwd_tot, rev_tot) = (fwd_r.saturating_add(fwd_a), rev_r.saturating_add(rev_a));
    let alt = fwd_a.saturating_add(rev_a);
    fwd_tot >= 3
        && rev_tot >= 3
        && alt >= 6
        && fwd_a.min(rev_a) == 0
        && fisher_exact_two_sided_2x2(fwd_r, fwd_a, rev_r, rev_a) < 1e-3
}

/// Allele-purity gate (`#101`) rejecting noisy unphased ONT het indels with high non-ref/non-alt
/// read fraction (`other_frac = (DP - AD_ref - AD_alt) / DP`).
pub(crate) fn fails_indel_allele_purity(
    plat: LongReadPlatform,
    (dp, ref_cnt, alt_cnt): (u32, u32, u32),
    has_second_hap: bool,
) -> bool {
    let other = dp.saturating_sub(ref_cnt.saturating_add(alt_cnt));
    let other_frac = f64::from(other) / f64::from(dp.max(1));
    match plat {
        LongReadPlatform::OntDrna => other_frac >= 0.12,
        LongReadPlatform::OntCdna => !has_second_hap && other_frac >= 0.30,
        LongReadPlatform::Hifi => false,
    }
}

/// Pseudouridine (`GUUC` -> DNA `GTTC` / revcomp `GAAC`) motif overlapping `pos`.
pub(crate) fn is_guuc_motif(ref_seq: &[u8], pos: usize) -> bool {
    let lo = pos.saturating_sub(2);
    let hi = (pos + 3).min(ref_seq.len());
    hi >= lo + 4
        && ref_seq[lo..hi]
            .windows(4)
            .any(|w| w.eq_ignore_ascii_case(b"GTTC") || w.eq_ignore_ascii_case(b"GAAC"))
}

/// Exact canonical ADAR `UAG` (`TAG`/`CTA`) or APOBEC1 `WCA` (`[AT]CA`/`TG[AT]`) motif.
pub(crate) fn is_canonical_edit_motif(ref_seq: &[u8], pos: usize, ref_b: u8, alt_b: u8) -> bool {
    if pos == 0 || pos + 1 >= ref_seq.len() {
        return false;
    }
    let (prev, next) = (
        ref_seq[pos - 1].to_ascii_uppercase(),
        ref_seq[pos + 1].to_ascii_uppercase(),
    );
    match (ref_b.to_ascii_uppercase(), alt_b.to_ascii_uppercase()) {
        (b'A', b'G') => prev == b'T' && next == b'G',
        (b'T', b'C') => prev == b'C' && next == b'A',
        (b'C', b'T') => matches!(prev, b'A' | b'T') && next == b'A',
        (b'G', b'A') => prev == b'T' && matches!(next, b'A' | b'T'),
        _ => false,
    }
}

/// True when `pos` sits inside an `OntDrna` RNA-modification motif (`DRACH` m6A or `GUUC` psi).
pub(crate) fn is_drna_mod_context(ref_seq: &[u8], pos: usize) -> bool {
    overlaps_drach(ref_seq, pos, 1) || is_guuc_motif(ref_seq, pos)
}

/// Exact biological RNA-editing / modification motif replacing the old 72%-genome dinucleotide check.
pub(crate) fn is_bio_mod_motif(
    index: &VariantSplicedIndex,
    cid: u8,
    pos: u32,
    (ref_b, alt_b): (u8, u8),
    plat: LongReadPlatform,
) -> bool {
    let Some(chr) = index.chroms.get(usize::from(cid)) else {
        return false;
    };
    let p = pos as usize;
    let canon = is_canonical_edit_motif(&chr.ref_seq, p, ref_b, alt_b);
    let drna = plat == LongReadPlatform::OntDrna && is_drna_mod_context(&chr.ref_seq, p);
    canon || drna
}

/// Skewed (`AF < 0.30`, `BetaBin(n, 0.5, rho=0.005) p < 1e-4`) canonical `TAG`/`CTA`/`WCA` site.
pub(crate) fn is_skewed_canonical_edit(
    index: &VariantSplicedIndex,
    v: &DiscoveredRnaVariant,
) -> bool {
    let Some(chr) = index.chroms.get(usize::from(v.chrom_id)) else {
        return false;
    };
    v.af < 0.30
        && is_canonical_edit_motif(&chr.ref_seq, v.pos_0b as usize, v.ref_base, v.alt_base)
        && exact_beta_binomial_two_sided_p(v.alt_count, v.depth, 0.5, 0.005) < 1e-4
}

/// Mark unphased `GermlineHet` variants belonging to a `>= 3`-site same-type ADAR cluster (`A>G`
/// or `T>C`) within `100 bp` on the same chromosome.
pub(crate) fn find_adar_clusters(variants: &[DiscoveredRnaVariant]) -> Vec<bool> {
    let mut flagged = vec![false; variants.len()];
    for pair in [(b'A', b'G'), (b'T', b'C')] {
        let mut by_chr: FxHashMap<u8, Vec<usize>> = FxHashMap::default();
        for (i, v) in variants.iter().enumerate() {
            if v.class == VariantClass::GermlineHet
                && v.phase_set_1b.is_none()
                && (v.ref_base, v.alt_base) == pair
            {
                by_chr.entry(v.chrom_id).or_default().push(i);
            }
        }
        for mut idxs in by_chr.into_values() {
            idxs.sort_unstable_by_key(|&i| variants[i].pos_0b);
            for win in idxs.windows(ADAR_CLUSTER_MIN) {
                let span = variants[win[ADAR_CLUSTER_MIN - 1]]
                    .pos_0b
                    .saturating_sub(variants[win[0]].pos_0b);
                if span <= ADAR_CLUSTER_WINDOW {
                    for &i in win {
                        flagged[i] = true;
                    }
                }
            }
        }
    }
    flagged
}

/// Per-variant `[fwd_ref, fwd_alt, rev_ref, rev_alt]` from alignment read orientation (`OntCdna`
/// only; returns empty `Vec` on `Hifi` and `OntDrna`).
pub(crate) fn collect_snv_strand_counts(
    num_vars: usize,
    read_obs: &ReadVarObs,
    alignments: &[Option<LongReadAlignment>],
    plat: LongReadPlatform,
) -> Vec<[u32; 4]> {
    if plat != LongReadPlatform::OntCdna {
        return Vec::new();
    }
    let mut counts = vec![[0u32; 4]; num_vars];
    for (r_idx, obs) in read_obs.iter().enumerate() {
        let Some(aln) = alignments.get(r_idx).and_then(Option::as_ref) else {
            continue;
        };
        let strand_bit = usize::from(aln.is_rc) << 1;
        for &(v_idx, is_alt) in obs {
            if let Some(slot) = counts.get_mut(v_idx) {
                slot[strand_bit | usize::from(is_alt)] += 1;
            }
        }
    }
    counts
}

/// True when `OntCdna` dual-strand read counts show opposite-strand contradiction (`>= 3` total
/// reads on BOTH strands and two-sided Fisher `p < 1e-3`).
fn fails_cdna_snv_strand_bias([fr, fa, rr, ra]: [u32; 4]) -> bool {
    fr.saturating_add(fa) >= 3
        && rr.saturating_add(ra) >= 3
        && fisher_exact_two_sided_2x2(fr, fa, rr, ra) < 1e-3
}

/// Platform-calibrated unphased singleton SNV acceptance gate (`#91` Rank 3).
pub(crate) fn singleton_passes_platform(
    index: &VariantSplicedIndex,
    v: &DiscoveredRnaVariant,
    cfg: &PhasingConfig,
    strand_counts: Option<[u32; 4]>,
) -> bool {
    match effective_platform(cfg) {
        LongReadPlatform::Hifi => {
            // A few reads cannot tell an A>G variant from the far more common ADAR editing.
            let edit_depth = [0, 6][usize::from(is_editing_base_pair(v, true, false).0)];
            v.depth >= cfg.min_hom_depth.min(6).max(edit_depth)
                && v.alt_count >= v.depth.div_ceil(2).min(3)
                && (0.20..=0.80).contains(&v.af)
                && v.gq >= 20
        }
        LongReadPlatform::OntCdna => {
            let sb_ok = strand_counts.is_none_or(|sc| !fails_cdna_snv_strand_bias(sc));
            v.depth >= 8 && v.alt_count >= 3 && (0.25..=0.78).contains(&v.af) && v.gq >= 25 && sb_ok
        }
        LongReadPlatform::OntDrna => {
            let is_tr = matches!(
                (v.ref_base, v.alt_base),
                (b'A', b'G') | (b'T', b'C') | (b'C', b'T') | (b'G', b'A')
            );
            let is_mod = index
                .chroms
                .get(usize::from(v.chrom_id))
                .is_some_and(|c| is_drna_mod_context(&c.ref_seq, v.pos_0b as usize));
            if is_mod {
                return false;
            }
            let binom_p = exact_binomial_two_sided_p(v.alt_count, v.depth);
            if is_tr {
                v.depth >= 38 && v.alt_count >= 12 && binom_p >= 0.50 && v.gq >= 90
            } else {
                v.depth >= 25
                    && v.alt_count >= 10
                    && (0.35..=0.70).contains(&v.af)
                    && v.gq >= 70
                    && binom_p >= 0.25
                    && (v.ref_base, v.alt_base) != (b'A', b'T')
            }
        }
    }
}

/// Strand-aware RNA-editing base-pair classifier (`(is_atoi, is_ctou)`).
pub(crate) fn is_editing_base_pair(
    v: &DiscoveredRnaVariant,
    unk_ok: bool,
    any_strand: bool,
) -> (bool, bool) {
    let f_ok = any_strand
        || v.strand == SpliceStrand::Forward
        || (v.strand == SpliceStrand::Unknown && unk_ok);
    let r_ok = any_strand
        || v.strand == SpliceStrand::Reverse
        || (v.strand == SpliceStrand::Unknown && unk_ok);
    let is_atoi = (v.ref_base == b'A' && v.alt_base == b'G' && f_ok)
        || (v.ref_base == b'T' && v.alt_base == b'C' && r_ok);
    let is_ctou = (v.ref_base == b'C' && v.alt_base == b'T' && f_ok)
        || (v.ref_base == b'G' && v.alt_base == b'A' && r_ok);
    (is_atoi, is_ctou)
}

/// The homozygous call of a site with `ref_cnt` REF and `alt_cnt` ALT reads, if `model` supports
/// it. `Hifi` `1/1` calls are never suppressed by editing motifs (`#91` Rank 3).
pub(crate) fn try_build_hom_alt_variant(
    index: &VariantSplicedIndex,
    (cid, pos, ref_b, alt_b): (u8, u32, u8, u8),
    (ref_cnt, alt_cnt): (u32, u32),
    (model, cfg): (HomModel, &PhasingConfig),
    strand: SpliceStrand,
) -> Option<DiscoveredRnaVariant> {
    let dp = ref_cnt + alt_cnt;
    if !model.supports(ref_cnt, alt_cnt) {
        return None;
    }
    let v = DiscoveredRnaVariant {
        chrom_id: cid,
        pos_0b: pos,
        ref_base: ref_b,
        alt_base: alt_b,
        ref_count: ref_cnt,
        alt_count: alt_cnt,
        depth: dp,
        af: f64::from(alt_cnt) / f64::from(dp),
        gq: model.hom_gq(ref_cnt, alt_cnt),
        strand,
        class: VariantClass::GermlineHomAlt,
        phase_set_1b: None,
        alt_on_hap1: false,
        linkage_r2: 0.0,
    };
    let plat = effective_platform(cfg);
    if plat == LongReadPlatform::Hifi {
        return Some(v);
    }
    if plat == LongReadPlatform::OntDrna {
        let is_tr = matches!(
            (ref_b, alt_b),
            (b'A', b'G') | (b'T', b'C') | (b'C', b'T') | (b'G', b'A')
        );
        if !is_tr {
            return Some(v);
        }
        let hp_adj = index
            .chroms
            .get(usize::from(cid))
            .is_some_and(|c| homopolymer_flank_len(&c.ref_seq, pos as usize, 3) >= 3);
        let is_mod = is_bio_mod_motif(index, cid, pos, (ref_b, alt_b), plat);
        return (dp >= 18 && !is_mod && !hp_adj).then_some(v);
    }
    let (atoi, ctou) = is_editing_base_pair(&v, true, false);
    if !atoi && !ctou {
        return Some(v);
    }
    let is_mod = is_bio_mod_motif(index, cid, pos, (ref_b, alt_b), plat);
    (!is_mod || (ref_cnt == 0 && dp >= 18)).then_some(v)
}

/// Platform-calibrated singleton reclassification for unphased `GermlineHet` SNVs (`#91` Rank 3).
pub(crate) fn reclassify_unphased_singleton(
    index: &VariantSplicedIndex,
    v: &mut DiscoveredRnaVariant,
    whole_genome: bool,
    cfg: &PhasingConfig,
    strand_counts: Option<[u32; 4]>,
) {
    if v.class != VariantClass::GermlineHet || v.phase_set_1b.is_some() {
        return;
    }
    if effective_platform(cfg) == LongReadPlatform::OntCdna
        && let Some(sc @ [_, fa, _, ra]) = strand_counts
        && fa + ra >= 6
        && fa.min(ra) == 0
        && fails_cdna_snv_strand_bias(sc)
    {
        v.gq = 0;
        return;
    }
    let pass = singleton_passes_platform(index, v, cfg, strand_counts);
    if pass || (!whole_genome && v.af >= 0.35) {
        return;
    }
    let any_strand = whole_genome && v.strand == SpliceStrand::Unknown;
    let (is_atoi, is_ctou) = is_editing_base_pair(v, whole_genome, any_strand);
    if is_atoi || is_ctou {
        v.class = [VariantClass::RnaEditCtoU, VariantClass::RnaEditAtoI][usize::from(is_atoi)];
    } else if whole_genome {
        v.gq = 0;
    }
}

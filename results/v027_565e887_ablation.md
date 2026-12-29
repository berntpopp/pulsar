# Wave 0 P0.4 — Commit `565e887` Hunk-by-Hunk SR Indel-Dip Ablation (`#421`)

- **Package:** Wave 0 `P0.4` ([`docs/IDEAS_AND_NEXT_STEPS_v0.27.md`](../docs/IDEAS_AND_NEXT_STEPS_v0.27.md) §2 `I8` step 1, §4.2)
- **Baseline Git SHA:** `0370efd` (`v0.26.0` `HEAD`); pre-regression reference tag `v0.25.0` (`2ed7652`)
- **Suspect Commits Audited:** `565e887` (primary), `63d11b9`, `118b0a5`, `7bd44c9`, `3accdab`
- **Simulator & Seed:** `pulsar-sim v0.2.8` (`3fcf80e`), fixed `seed = 42`
- **Hardware:** Local workstation (`AMD Ryzen 9 9950X`, 16C/32T, 64 GiB DDR5, `--threads 16`, `CARGO_BUILD_JOBS=8`)
- **Raw Outputs (gitignored):** `results/raw/v027_565e887_ablation/` (`all_arms_table.json`, `<arm>_summary.json`, `<arm>_10m_score.json`, `<arm>_40k_score.json`)

---

## 1. Executive Verdict (for Wave 3 `P3.1`)

1. **100% of the `v0.25.0 -> v0.26.0` SR VCF delta is isolated to commit `565e887`.**
   Reverting all SR alignment/VCF hunks of `565e887` on top of `HEAD` (`0370efd`, arm `no_565e887_all`) reproduces `v0.25.0` (`2ed7652`) **identically on every single metric** (`PASS` indels `5,029 TP / 1,683 FP`, precision `0.7493`, `near_sj` precision `0.7634`, `PASS` SNPs `185,033 TP / 15,586 FP`, `matched_40k` SR `jx_f1_0bp = 0.8805`). Next suspects `63d11b9`, `118b0a5`, `7bd44c9`, and `3accdab` contribute **`0`** PASS indel TP/FP changes.
2. **Hypothesis H-A (`aligner_virtual.rs` `Gap::inside_one_exon`) is FALSIFIED (`0` effect).**
   Both full reversion (`no_ha`) and exact-match-only sliding (`ha_exact_only`) produce **`0`** PASS indel TP change, **`0`** PASS indel FP change, **`0`** SNP change, and **`0`** `matched_40k` `jx_f1` change. **Do NOT touch `aligner_virtual.rs` in `P3.1`** (saves golden churn on SAM/BAM/PCRM artifacts).
3. **Hypothesis H-B1 (`short_vcf_indel.rs:256-296` `indel_sj_margin` `5 -> 1`) is CONFIRMED as the sole cause of 100% of the PASS indel FP increase (`+13 FP`, `near_sj` precision `-6.07 pp`: `0.7634 -> 0.7027`).**
   - H-B1 admits **19** new PASS indels (`+6 TP / +13 FP`, marginal precision **`31.6%`**), and **`0`** other hunks add any PASS indel.
   - **Insertions (`delta < 0`):** `2 TP / 9 FP` (**`18.2%` marginal precision** — `69.2%` of all added FPs). Restricting `indel_sj_margin = 1` to deletions only (`hb_del_only`) removes `9/13` FPs for `-2` TPs (`near_sj` precision `0.7027 -> 0.7426`, `+3.99 pp`) while preserving `matched_40k` `jx_f1 = 0.8944`.
   - **Deletions (`delta > 0`):** `4 TP / 4 FP` (**`50.0%` marginal precision**). Two of the 4 deletion FPs (`chr9:62925114 CAATA->C`, 4 bp; `chr20:46689124 CACCTT->C`, 5 bp) are multi-base deletions whose right edge reaches the splice boundary and slip through because `is_near_sj` (`short_vcf_indel.rs:28-41`) tests only `g_pos` rather than `[g_pos, g_pos + del_len)`.
   - Reverting H-B1 completely (`no_hb1`) restores `v0.25.0` FP count (`1,683`) and `near_sj` precision (`0.7634`) while keeping `matched_40k` SR `jx_f1 = 0.8944`.
4. **Hunk H-B2 (`right_slide_acceptor_del`), H-C (`flag_clipped_end_snvs`), and H-D (`pairing.rs` 3-span `trim_outer_span`) have `0` PASS indel effect.**
5. **Hunk H-E (high-error overhang rescue: `aligner_overhang_scan.rs` `fallback_second_10mer`, `aligner_rescue.rs` `max_overhang_edits`/`skip_denovo_overhang`, `splice_motif.rs` `denovo_overhang_penalty`) owns 100% of the `+0.0139` `matched_40k` SR `jx_f1` gain (`0.8805 -> 0.8944`) AND causes the `1` lost PASS indel TP (`chr11:117918597`, 15-bp DEL).**
   - `no_he` is the only single-hunk ablation that recovers `chr11:117918597` (`LowGQ DP=13 AD=1,12 GQ=12` -> `PASS DP=17 AD=1,16 GQ=21`, `+1` DEL TP, `+0` FP), because relaxed overhang rescue (`ed <= 4`) diverts 4 indel-carrying reads into spliced alignments; however, reverting H-E drops `matched_40k` SR `jx_f1` to `0.8805` (failing the `>= 0.8944` gate).
6. **Actionable Wave 3 `P3.1` prescription:**
   - **Keep** H-A (`aligner_virtual.rs`), H-B2 (`right_slide_acceptor_del`), H-C, H-D, and H-E intact (preserves `matched_40k` SR `jx_f1 = 0.8944` and avoids SAM/BAM golden churn).
   - **Fix H-B1 (`short_vcf_indel.rs` `indel_sj_margin`):** restrict `indel_sj_margin = 1` strictly to deletions (`delta > 0`) with clean flanking anchors (or revert `indel_sj_margin` for insertions unconditionally and tighten deletion anchor/flank requirements), AND fix `is_near_sj` (`short_vcf_indel.rs:28-41`) to test the full deletion interval `[g_pos, g_pos + del_len)` against `sp.start`, `sp.end`, `donor_pos`, and `acceptor_pos`.
   - **Cluster confirmation note:** Staged `$PULSAR_GATE/b7/sim/sr/sim/CTRL_02` (`sr_full10m_vcf`, `slurm-hpc` only) is not present on this local workstation; this ablation ran on a 10M-pair GRCh38 + GENCODE v46 + GIAB HG002 phased-VCF dataset simulated locally with `pulsar-sim v0.2.8` (`seed = 42`, `aligner_gtf_hide_fraction = 0.05`), which reproduces the `v0.26.0` PASS indel precision (`0.7480` vs cluster `0.7488`). Because cluster `sr_full10m_vcf` showed a larger `-110 TP / +131 FP` shift (`4,926/1,485 -> 4,816/1,616`, total calls `+21`), `P3.1` must verify its final patch against `$PULSAR_GATE` `sr_full10m_vcf` (gate: `TP >= 4,926`, `FP <= 1,485`, precision `>= 0.768`).

---

## 2. Hunk Decomposition of Commit `565e887`

Commit `565e887` (`feat(sr): ID-09 T1/T2 SR fusion shadows, splice-adj indels, clipped-end LowGQ & high-error rescue`) touches 13 files (`+1,038 / -335`). Excluding fusion-only files (`cmd_align_fusion.rs`, `cmd_align_fusion_tests.rs`, `sr_fusion.rs`) and test files, its SR alignment and VCF changes partition into six distinct hunks:

| Hunk ID | File(s) & Symbol(s) | Mechanism | Ablation Arm(s) |
|---|---|---|---|
| **H-A** | `crates/pulsar-core/src/aligner_virtual.rs:447-487` (`Gap::inside_one_exon`) | Replaced exact-match-only left-slide (`!ew_l && !ew_r`) with equal-edit (`ew_l == ew_r`) left-slide + right-slide fallback | `no_ha` (exact revert), `ha_exact_only` (left+right slide with `!ew_l && !ew_r`) |
| **H-B1** | `crates/pulsar-core/src/short_vcf_indel.rs:256-296` (`indel_sj_margin`) | Relaxes `sj_margin` `5 -> 1` for non-`3n` indels (both deletions and insertions) near annotated GTF junctions with `>= 12 bp` anchors | `no_hb1` (disable `indel_sj_margin`), `hb_del_only` (`delta > 0` only) |
| **H-B2** | `crates/pulsar-core/src/short_vcf_indel.rs:300-313` (`right_slide_acceptor_del`) | Right-slides acceptor-boundary deletions (`s_idx > 0 && g_pos == sp.start && delta > 0`) across repeat bases before `is_near_sj` | `no_hb2` (disable right-slide), `no_hb` (disable H-B1 + H-B2) |
| **H-C** | `crates/pulsar-core/src/short_vcf.rs` + `short_vcf_indel.rs:600-642` (`flag_clipped_end_snvs`) | Post-ADAR `LowGQ` tagging of SNVs near `>= 3 bp` soft clips (explicitly skips indels: `if !rec.ref_allele.is_empty() { continue; }`) | Included in `no_565e887_all` |
| **H-D** | `crates/pulsar-core/src/aligner_exec/pairing.rs:320-380` (`trim_outer_span`) | Generalized `trim_outer_span` from `span_cnt == 2` to `span_cnt >= 2` (still skips `indel_delta != 0`) | `no_hd` (`span_cnt == 2`) |
| **H-E** | `aligner_overhang_scan.rs:381-416` (`fallback_second_10mer`), `aligner_rescue.rs:193-225,288,471` (`max_overhang_edits`, `skip_denovo_overhang`), `splice_motif.rs:116` (`denovo_overhang_penalty`) | High-error overhang rescue: secondary disjoint 10-mer scan when core has edits; overhang edits `2 -> 2..=4` (`<= 10%`) | `no_he` (revert all 3 files) |

---

## 3. Hunk-by-Hunk Ablation Results (10M GRCh38 SR PE + `matched_40k` SR)

All 12 arms ran on identical cached inputs (`10,000,000` GRCh38 `2x150` PE pairs, `seed = 42`, warm `sr.pidx`, `--threads 16`, `--vcf truth_variants.vcf`). Wall times include concurrent build/eval background load on some arms and are recorded from `/usr/bin/time -f` (`RSS ~10.90 GiB` across all arms).

| Arm | PASS Indel TP | PASS Indel FP | PASS Indel Prec | INS TP / FP | DEL TP / FP | `dp8` Indel F1 | `near_sj` TP / FP (Prec) | `matched_40k` SR `jx_f1` | PASS SNP TP / FP | 10M Wall (s) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`v0.25.0` (`2ed7652`)** | `5,029` | `1,683` | `0.7493` | `2,453` / `1,569` | `2,576` / `114` | `0.7464` | `71` / `22` (`0.7634`) | `0.8805` | `185,033` / `15,586` | `125.6` |
| **`no_565e887_all`** | `5,029` | `1,683` | `0.7493` | `2,453` / `1,569` | `2,576` / `114` | `0.7464` | `71` / `22` (`0.7634`) | `0.8805` | `185,033` / `15,586` | `82.2` |
| **`head` (`0370efd` / `v0.26.0`)** | `5,034` | `1,696` | `0.7480` | `2,455` / `1,578` | `2,579` / `118` | `0.7466` | `78` / `33` (`0.7027`) | `0.8944` | `185,031` / `15,590` | `212.6` |
| `no_ha` (revert H-A) | `5,034` | `1,696` | `0.7480` | `2,455` / `1,578` | `2,579` / `118` | `0.7466` | `78` / `33` (`0.7027`) | `0.8944` | `185,031` / `15,590` | `146.7` |
| `ha_exact_only` (H-A `0==0`) | `5,034` | `1,696` | `0.7480` | `2,455` / `1,578` | `2,579` / `118` | `0.7466` | `78` / `33` (`0.7027`) | `0.8944` | `185,031` / `15,590` | `185.8` |
| **`no_hb1` (revert H-B1)** | **`5,028`** | **`1,683`** | **`0.7492`** | **`2,453` / `1,569`** | **`2,575` / `114`** | `0.7463` | **`71` / `22` (`0.7634`)** | **`0.8944`** | `185,031` / `15,590` | `302.6` |
| `no_hb2` (revert H-B2) | `5,034` | `1,696` | `0.7480` | `2,455` / `1,578` | `2,579` / `118` | `0.7466` | `78` / `33` (`0.7027`) | `0.8944` | `185,031` / `15,590` | `248.6` |
| `no_hb` (revert H-B1+B2) | `5,028` | `1,683` | `0.7492` | `2,453` / `1,569` | `2,575` / `114` | `0.7463` | `71` / `22` (`0.7634`) | `0.8944` | `185,031` / `15,590` | `155.5` |
| **`hb_del_only` (H-B1 DEL-only)** | **`5,032`** | **`1,687`** | **`0.7489`** | **`2,453` / `1,569`** | `2,579` / `118` | `0.7466` | **`75` / `26` (`0.7426`)** | **`0.8944`** | `185,031` / `15,590` | `128.0` |
| `no_ha_hb` (revert H-A+B) | `5,028` | `1,683` | `0.7492` | `2,453` / `1,569` | `2,575` / `114` | `0.7463` | `71` / `22` (`0.7634`) | `0.8944` | `185,031` / `15,590` | `200.3` |
| `no_hd` (revert H-D) | `5,034` | `1,696` | `0.7480` | `2,455` / `1,578` | `2,579` / `118` | `0.7466` | `78` / `33` (`0.7027`) | `0.8944` | `185,031` / `15,590` | `87.3` |
| `no_he` (revert H-E) | `5,035` | `1,696` | `0.7480` | `2,455` / `1,578` | `2,580` / `118` | `0.7467` | `78` / `33` (`0.7027`) | `0.8805` | `185,033` / `15,582` | `134.9` |

---

## 4. Record-Level Diff Audit (`head` vs `v0.25.0`)

Across all `6,410` `v0.25.0` PASS indels, `head` (`0370efd`) differs on exactly **20** records (`+19` gained, `-1` lost):

- **19/19 gained PASS indels come exclusively from H-B1 (`indel_sj_margin 5 -> 1`):**
  - **Insertions (`11` total: `2 TP / 9 FP`, `18.2%` precision):**
    - `TP (2)`: `chr4:68186224 A->AT`, `chr4:190061447 T->TC`
    - `FP (9)`: `chr2:118185750 C->CACGGCAGG`, `chr8:38917905 A->AG`, `chr9:92417562 C->CT`, `chr10:3166228 C->CCCAG`, `chr10:92637389 A->AGATG`, `chr14:18905257 C->CCA`, `chr15:24570034 T->TC`, `chr19:20080169 A->AT`, `chrY:23988051 A->AC`
  - **Deletions (`8` total: `4 TP / 4 FP`, `50.0%` precision):**
    - `TP (4)`: `chr1:202184685 TACAC->T`, `chr14:72517490 CG->C`, `chr22:34195280 AC->A`, `chr22:50674573 CCG->C`
    - `FP (4)`: `chr9:62925114 CAATA->C` (4 bp), `chr20:46689124 CACCTT->C` (5 bp), `chrY:21972417 ATT->A` (2 bp), `chrY:23984424 AC->A` (1 bp)
- **1/1 lost PASS indel comes exclusively from H-E (high-error overhang rescue):**
  - `chr11:117918597 CGGGCTGGAGATGCCT->C` (15-bp DEL `TP`): `v0.25.0` / `no_he` / `no_565e887_all` call `PASS` (`1/1:17:1,16:21`), while `head` drops to `LowGQ` (`1/1:13:1,12:12`) after 4 reads are diverted to spliced overhang alignments.

---

## 5. Exact Reproduction Commands

```bash
# 1. Build pulsar-sim v0.2.8 (3fcf80e)
CARGO_BUILD_JOBS=8 cargo build --release \
  --manifest-path $HOME/development/pulsar-sim/Cargo.toml \
  --target-dir /tmp/pulsar-sim-target -p sim-cli

# 2. Generate matched_40k (seed = 42) and 10M GRCh38 SR PE dataset (seed = 42)
/tmp/pulsar-sim-target/release/pulsar-sim matched \
  --reads 40000 --seed 42 --threads 16 --out-dir /tmp/p04_ablation/matched_40k

/tmp/pulsar-sim-target/release/pulsar-sim simulate \
  --mode sr --reads 10000000 --seed 42 --threads 16 \
  --fasta $HOME/development/pulsar/data/raw/h9_large/GRCh38.fa \
  --gtf $HOME/development/pulsar/data/raw/h9_large/gencode.v46.gtf \
  --vcf $HOME/development/pulsar/data/raw/h9_large/HG002_GRCh38_v4.2.1_phased.vcf.gz \
  --aligner-gtf-hide-fraction 0.05 --gzip --no-sam \
  --out-dir /tmp/p04_ablation/grch38_sr10m

# 3. Build warm GRCh38 SR .pidx index once (baseline HEAD 0370efd)
/tmp/p04_ablation/bins/pulsar_head index \
  --fasta $HOME/development/pulsar/data/raw/h9_large/GRCh38.fa \
  --gtf /tmp/p04_ablation/grch38_sr10m/aligner.gtf \
  --threads 16 -o /tmp/p04_ablation/grch38_sr10m/sr.pidx

# 4. Run each ablation binary <arm> on 10M GRCh38 SR PE and score against truth
/usr/bin/time -f "WALL=%e USER=%U SYS=%S RSS_KB=%M" -o /tmp/p04_ablation/runs_10m/<arm>/time.txt \
/tmp/p04_ablation/bins/pulsar_<arm> align --preset sr \
  --fasta $HOME/development/pulsar/data/raw/h9_large/GRCh38.fa \
  --gtf /tmp/p04_ablation/grch38_sr10m/aligner.gtf \
  --index /tmp/p04_ablation/grch38_sr10m/sr.pidx \
  --threads 16 \
  --pair /tmp/p04_ablation/grch38_sr10m/R1.fq.gz /tmp/p04_ablation/grch38_sr10m/R2.fq.gz \
  --vcf /tmp/p04_ablation/grch38_sr10m/truth_variants.vcf \
  -o /tmp/p04_ablation/runs_10m/<arm>/x.bam \
  --out-vcf /tmp/p04_ablation/runs_10m/<arm>/v.vcf \
  --out-qc /tmp/p04_ablation/runs_10m/<arm>/qc.json

/tmp/pulsar-sim-target/release/pulsar-sim score \
  --truth-dir /tmp/p04_ablation/grch38_sr10m \
  --sam /tmp/p04_ablation/runs_10m/<arm>/x.bam \
  --vcf /tmp/p04_ablation/runs_10m/<arm>/v.vcf \
  --out results/raw/v027_565e887_ablation/<arm>_10m_score.json

# 5. Run each ablation binary <arm> on matched_40k SR and score
/tmp/p04_ablation/bins/pulsar_<arm> align --preset sr \
  --fasta /tmp/p04_ablation/matched_40k/sr/reference.fa \
  --gtf /tmp/p04_ablation/matched_40k/sr/transcripts.gtf \
  --threads 16 \
  --pair /tmp/p04_ablation/matched_40k/sr/R1.fq /tmp/p04_ablation/matched_40k/sr/R2.fq \
  --vcf /tmp/p04_ablation/matched_40k/sr/truth_variants.vcf \
  -o /tmp/p04_ablation/runs_40k/<arm>/x.bam \
  --out-vcf /tmp/p04_ablation/runs_40k/<arm>/v.vcf

/tmp/pulsar-sim-target/release/pulsar-sim score \
  --truth-dir /tmp/p04_ablation/matched_40k/sr \
  --sam /tmp/p04_ablation/runs_40k/<arm>/x.bam \
  --vcf /tmp/p04_ablation/runs_40k/<arm>/v.vcf \
  --out results/raw/v027_565e887_ablation/<arm>_40k_score.json
```

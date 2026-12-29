# Wave 0 P0.4 — Commit `565e887` Hunk-by-Hunk SR Indel-Dip Ablation (`#421`)

- **Package:** Wave 0 `P0.4` ([`docs/IDEAS_AND_NEXT_STEPS_v0.27.md`](../docs/IDEAS_AND_NEXT_STEPS_v0.27.md) §2 `I8` step 1, §4.2)
- **Baseline Git SHA:** `0370efd` (`v0.26.0` `HEAD`); pre-regression reference tag `v0.25.0` (`2ed7652`)
- **Suspect Commits Audited:** `565e887` (primary), `63d11b9`, `118b0a5`, `7bd44c9`, `3accdab`
- **Simulator & Seed:** `pulsar-sim v0.2.8` (`3fcf80e`), fixed `seed = 42`
- **Hardware:** Local workstation (`AMD Ryzen 9 9950X`, 16C/32T, 64 GiB DDR5, `--threads 16`, `CARGO_BUILD_JOBS=8`)
- **Raw Outputs (gitignored):** `results/raw/v027_565e887_ablation/` (`all_arms_table.json`, `<arm>_summary.json`, `<arm>_10m_score.json`, `<arm>_40k_score.json`)

---

## 1. Executive Verdict (Provisional on Local HG002-VCF 10M Proxy; Cluster `CTRL_02` Confirmation Required Before `P3.1`)

> **Scope limitation & cluster confirmation requirement:** Staged cluster `$PULSAR_GATE/b7/sim/sr/sim/CTRL_02` (`sr_full10m_vcf`, simulated with `pulsar-sim v0.2.2` + `1kGP` VCF on `slurm-hpc`) is not present on this local workstation. This ablation ran on a locally simulated 10M-pair GRCh38 + GENCODE v46 + GIAB HG002 phased-VCF proxy (`pulsar-sim v0.2.8`, `seed = 42`, `aligner_gtf_hide_fraction = 0.05`). On this proxy, `v0.25.0 -> v0.26.0` shifts PASS indels by **`+5 TP / +13 FP`** (net `+18` calls; precision `0.7493 -> 0.7480`), whereas cluster `sr_full10m_vcf` shifted **`-110 TP / +131 FP`** (net `+21` calls; precision `0.7684 -> 0.7488`). Because the local proxy reproduces the FP direction and net call delta (`+18` vs `+21`) but does **not** reproduce the `-110` TP drop or the ~10× larger FP rise seen on `CTRL_02`, **all verdicts below are provisional on the local HG002-VCF proxy**. Before Wave 3 `P3.1` finalizes its code changes, **H-A, H-B1, and H-E must be confirmed on cluster `$PULSAR_GATE` `sr_full10m_vcf` (`CTRL_02`)** (first verifying that `$PULSAR_GATE` on `$DATA_ROOT/unmirrored/.../pulsar-gate` still retains `CTRL_02`, as `$DATA_ROOT/scratch/.../b7/sim/...` was subject to 30-day retention).

1. **On the local proxy, 100% of the `v0.25.0 -> v0.26.0` SR VCF delta is isolated to commit `565e887`.**
   Reverting all SR alignment/VCF hunks of `565e887` on top of `HEAD` (`0370efd`, arm `no_565e887_all`) reproduces `v0.25.0` (`2ed7652`) **identically on every metric** (`PASS` indel alleles `5,029 TP / 1,683 FP`, precision `0.7493`, `near_sj` precision `0.7634`, `PASS` SNPs `185,033 TP / 15,586 FP`, `matched_40k` SR `jx_f1_0bp = 0.8805`). Next suspects `63d11b9`, `118b0a5`, `7bd44c9`, and `3accdab` contribute **`0`** PASS indel TP/FP changes on the proxy.
2. **Hypothesis H-A (`aligner_virtual.rs` `Gap::inside_one_exon`) — PROVISIONALLY FALSIFIED on local proxy (`0` effect; re-check on cluster `CTRL_02`).**
   Both full reversion (`no_ha`) and exact-match-only sliding (`ha_exact_only`) produce **`0`** PASS indel TP change, **`0`** PASS indel FP change, **`0`** SNP change, and **`0`** `matched_40k` `jx_f1` change on the local proxy. If cluster `CTRL_02` confirms `0` effect, `P3.1` should leave `aligner_virtual.rs` untouched (avoiding SAM/BAM/PCRM golden churn); if `CTRL_02` shows H-A contributes to the `-110 TP / +131 FP` shift, `P3.1` should narrow `inside_one_exon` to exact-match (`0 == 0`) slides.
3. **Hypothesis H-B1 (`short_vcf_indel.rs:256-296` `indel_sj_margin` `5 -> 1`) — PROVISIONALLY CONFIRMED on local proxy as the sole source of added PASS indel FPs (`+13 FP`, `near_sj` precision `-6.07 pp`: `0.7634 -> 0.7027`).**
   - H-B1 admits **19** new PASS indel alleles (`+6 TP / +13 FP`, marginal precision **`31.6%`**), and **`0`** other hunks add any PASS indel on the proxy.
   - **Insertions (`delta < 0`):** `2 TP / 9 FP` (**`18.2%` marginal precision** — `69.2%` of all added FPs). Restricting `indel_sj_margin = 1` to deletions only (`hb_del_only`) removes `9/13` exact-match FPs for `-2` exact-match TPs (`near_sj` precision `0.7027 -> 0.7426`, `+3.99 pp`; `-3` TP / `-7` FP in `pulsar-sim score`'s normalized `near_sj` bucket, see §3) while preserving `matched_40k` `jx_f1 = 0.8944`.
   - **Deletions (`delta > 0`):** `4 TP / 4 FP` (**`50.0%` marginal precision**). Two of the 4 deletion FPs (`chr9:62925114 CAATA->C`, 4 bp; `chr20:46689124 CACCTT->C`, 5 bp) are multi-base deletions whose right edge reaches the splice boundary and slip through because `is_near_sj` (`short_vcf_indel.rs:28-41`) tests only `g_pos` rather than `[g_pos, g_pos + del_len)`.
   - Reverting H-B1 completely (`no_hb1`) restores the exact `v0.25.0` FP count (`1,683`) and `near_sj` precision (`0.7634`) while keeping `matched_40k` SR `jx_f1 = 0.8944`.
4. **Hunk H-B2 (`right_slide_acceptor_del`), H-C (`flag_clipped_end_snvs`), and H-D (`pairing.rs` 3-span `trim_outer_span`) have `0` PASS indel effect on the local proxy.**
5. **Hunk H-E (high-error overhang rescue: `aligner_overhang_scan.rs` `fallback_second_10mer`, `aligner_rescue.rs` `max_overhang_edits`/`skip_denovo_overhang`, `splice_motif.rs` `denovo_overhang_penalty`) owns 100% of the `+0.0139` `matched_40k` SR `jx_f1` gain (`0.8805 -> 0.8944`) AND causes the `1` lost PASS indel TP (`chr11:117918597`, 15-bp DEL) on the proxy.**
   - `no_he` is the only single-hunk ablation that recovers `chr11:117918597` (`LowGQ DP=13 AD=1,12 GQ=12` -> `PASS DP=17 AD=1,16 GQ=21`, `+1` DEL TP, `+0` FP), because relaxed overhang rescue (`ed <= 4`) diverts 4 indel-carrying reads into spliced alignments; however, reverting H-E drops `matched_40k` SR `jx_f1` to `0.8805` (failing the `>= 0.8944` gate).
6. **Provisional Wave 3 `P3.1` plan (gated on cluster `CTRL_02` confirmation of H-A, H-B1, H-E):**
   - Run the 3-arm confirmation (`no_ha`, `no_hb1`, `no_he`) plus `hb_del_only` on cluster `$PULSAR_GATE` `sr_full10m_vcf` (`CTRL_02`) to attribute the full `-110 TP / +131 FP` shift.
   - Fix H-B1 (`short_vcf_indel.rs` `indel_sj_margin`: disallow insertions and tighten deletion flank requirements) + fix `is_near_sj` (`short_vcf_indel.rs:28-41`) to test the full deletion interval `[g_pos, g_pos + del_len)` against `sp.start`, `sp.end`, `donor_pos`, and `acceptor_pos`.
   - Keep H-E intact (or narrow only if `CTRL_02` implicates H-E in the `-110` TP loss while preserving `matched_40k` SR `jx_f1 >= 0.8944`), and keep H-A untouched unless `CTRL_02` shows H-A impact.

---

## 2. Hunk Decomposition of Commit `565e887` & Exact Ablation Patch Specifications

Commit `565e887` (`feat(sr): ID-09 T1/T2 SR fusion shadows, splice-adj indels, clipped-end LowGQ & high-error rescue`) touches 13 files (`+1,038 / -335`). Excluding fusion-only files (`cmd_align_fusion.rs`, `cmd_align_fusion_tests.rs`, `sr_fusion.rs`) and test files, its SR alignment and VCF changes partition into six distinct hunks:

| Hunk ID | File(s) & Symbol(s) | Exact Code Toggle Applied on `0370efd` (`HEAD`) | Ablation Arm(s) |
|---|---|---|---|
| **H-A** | `crates/pulsar-core/src/aligner_virtual.rs:447-487` (`Gap::inside_one_exon`) | `no_ha`: restore pre-`565e887` left-only exact-match loop (`git show 565e887~1:crates/pulsar-core/src/aligner_virtual.rs` lines 446-463). `ha_exact_only`: keep left+right slide, change `tied` to `!bit_at(ew_l, p) && !bit_at(ew_r, p) && bit_at(aw_l, p) == bit_at(aw_r, p)`. | `no_ha`, `ha_exact_only` |
| **H-B1** | `crates/pulsar-core/src/short_vcf_indel.rs:256-296,331` (`indel_sj_margin`) | `no_hb1`: replace `let margin = indel_sj_margin(...);` at `:331` with `let margin = cfg.sj_margin;`. `hb_del_only`: replace `:331` with `let margin = if delta > 0 { indel_sj_margin(...) } else { cfg.sj_margin };`. | `no_hb1`, `hb_del_only` |
| **H-B2** | `crates/pulsar-core/src/short_vcf_indel.rs:300-313,326-328` (`right_slide_acceptor_del`) | `no_hb2`: remove the `if s_idx > 0 && g_pos == sp.start && delta > 0 { g_pos = right_slide_acceptor_del(...); }` block at `:326-328`. `no_hb`: combine `no_hb1` + `no_hb2`. | `no_hb2`, `no_hb` |
| **H-C** | `crates/pulsar-core/src/short_vcf.rs:506-508` (`flag_clipped_end_snvs`) | Guard call with `if false { flag_clipped_end_snvs(...); }` (skips indels by construction via `if !rec.ref_allele.is_empty() { continue; }`). | Included in `no_565e887_all` |
| **H-D** | `crates/pulsar-core/src/aligner_exec/pairing.rs:323-324` (`trim_outer_span`) | Change `if s_cnt < 2 \|\| j_cnt + 1 != s_cnt \|\| cand.indel_delta != 0` back to `if s_cnt != 2 \|\| j_cnt + 1 != s_cnt \|\| cand.indel_delta != 0`. | `no_hd` |
| **H-E** | `aligner_overhang_scan.rs:381-383`, `aligner_rescue.rs:194-196,225`, `splice_motif.rs:116` | Disable `fallback_second_10mer` call; set `max_overhang_edits` to return `2`; restore `2 + ((core_len * 3) >> 7)` in `skip_denovo_overhang`; restore `ed <= 1` in `denovo_overhang_penalty`. | `no_he` |

Combined arms: `no_ha_hb` = `no_ha` + `no_hb`; `no_565e887_all` = `no_ha` + `no_hb` + `no_hc` + `no_hd` + `no_he`.

---

## 3. Hunk-by-Hunk Ablation Results (10M GRCh38 SR PE Proxy + `matched_40k` SR)

All 12 arms ran on identical cached inputs (`10,000,000` GRCh38 `2x150` PE pairs, `seed = 42`, warm `sr.pidx`, `--threads 16`, `--vcf truth_variants.vcf`). PASS SNP/INDEL TP and FP columns report **exact allele-level** `(chrom, pos, ref, alt)` matches against `truth_variants.vcf` after splitting multiallelic `ALT` fields (so on `v0.25.0`, `6,410` PASS indel VCF records — `302` of which are multiallelic `1/2` records with two indel ALTs — expand to `6,712` PASS indel alleles = `5,029 TP + 1,683 FP`). The `dp8 Indel F1` and `near_sj` columns are read directly from `pulsar-sim score` (`<arm>_10m_score.json`), which uses position/allele-normalized matching; on `hb_del_only`, `pulsar-sim score`'s normalized `near_sj` bucket counts `-3` TP / `-7` FP (`78/33 -> 75/26`) vs `-2` TP / `-9` FP (`2,455/1,578 -> 2,453/1,569`) by exact allele match because 1 of the 9 exact-match insertion FPs is counted as a normalized `near_sj` TP and 1 of the 11 H-B1 insertions lies outside `pulsar-sim`'s `near_sj` window. Wall times include concurrent build/eval background load on some arms (`RSS ~10.90 GiB` across all arms).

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

Across `6,410` `v0.25.0` PASS indel VCF records (`6,712` PASS indel alleles = `5,029 TP + 1,683 FP`), `head` (`0370efd`, `6,428` records / `6,730` alleles) differs on exactly **20** biallelic records (`+19` gained, `-1` lost):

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

# 2. Generate matched_40k (seed = 42) and 10M GRCh38 SR PE proxy dataset (seed = 42)
/tmp/pulsar-sim-target/release/pulsar-sim matched \
  --reads 40000 --seed 42 --threads 16 --out-dir /tmp/p04_ablation/matched_40k

/tmp/pulsar-sim-target/release/pulsar-sim simulate \
  --mode sr --reads 10000000 --seed 42 --threads 16 \
  --fasta data/raw/h9_large/GRCh38.fa \
  --gtf data/raw/h9_large/gencode.v46.gtf \
  --vcf data/raw/h9_large/HG002_GRCh38_v4.2.1_phased.vcf.gz \
  --aligner-gtf-hide-fraction 0.05 --gzip --no-sam \
  --out-dir /tmp/p04_ablation/grch38_sr10m

# 3. Build baseline (HEAD 0370efd), v0.25.0 (2ed7652), and each §2 toggle binary with CARGO_BUILD_JOBS=8
CARGO_BUILD_JOBS=8 cargo build --release --bin pulsar

# 4. Build warm GRCh38 SR .pidx index once (baseline HEAD 0370efd)
/tmp/p04_ablation/bins/pulsar_head index \
  --fasta data/raw/h9_large/GRCh38.fa \
  --gtf /tmp/p04_ablation/grch38_sr10m/aligner.gtf \
  --threads 16 -o /tmp/p04_ablation/grch38_sr10m/sr.pidx

# 5. Run each ablation binary <arm> on 10M GRCh38 SR PE and score against truth
/usr/bin/time -f "WALL=%e USER=%U SYS=%S RSS_KB=%M" -o /tmp/p04_ablation/runs_10m/<arm>/time.txt \
/tmp/p04_ablation/bins/pulsar_<arm> align --preset sr \
  --fasta data/raw/h9_large/GRCh38.fa \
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

# 6. Exact allele-level PASS SNP / INDEL (INS & DEL) scoring against truth_variants.vcf
python3 -c '
import sys
def load(p, pass_only):
    s, i, d = set(), set(), set()
    for l in open(p):
        if l.startswith("#"): continue
        c = l.rstrip("\n").split("\t")
        if pass_only and c[6] != "PASS": continue
        chrom, pos, ref = c[0], int(c[1]), c[3].upper()
        for alt in c[4].upper().split(","):
            if len(ref) == 1 and len(alt) == 1: s.add((chrom, pos, ref, alt))
            elif len(alt) > len(ref): i.add((chrom, pos, ref, alt))
            elif len(ref) > len(alt): d.add((chrom, pos, ref, alt))
    return s, i, d
ts, ti, td = load(sys.argv[1], False)
cs, ci, cd = load(sys.argv[2], True)
for name, c, t in [("SNP", cs, ts), ("INDEL", ci|cd, ti|td), ("INS", ci, ti), ("DEL", cd, td)]:
    tp, fp = len(c & t), len(c - t)
    print(f"{name:5s} TP={tp} FP={fp} P={tp/(tp+fp):.6f}")
' /tmp/p04_ablation/grch38_sr10m/truth_variants.vcf /tmp/p04_ablation/runs_10m/<arm>/v.vcf

# 7. Run each ablation binary <arm> on matched_40k SR and score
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

# PULSAR `v0.27` — Wave 3 Consolidated Validation Report

- **Package:** Wave 3 `P3.4` (`validation`, [`docs/IDEAS_AND_NEXT_STEPS_v0.27.md`](../docs/IDEAS_AND_NEXT_STEPS_v0.27.md) §2 `I8` steps 5–6, §4.2 `P3.4`, §5.1)
- **Evaluated Branch / SHA:** `wave-3` (`3f3653765e2f84809ae6826561750ef209d13ee2`, integrating Waves 0–3 packages `P0.1`–`P3.5`)
- **Pre-Wave-3 Baseline:** `v0.26.0` (`0370efd`, `65784e3`); `v0.25.0` (`2ed7652`); Wave 2 `main` (`7e13f8c`)
- **Local Hardware:** `AMD Ryzen 9 9950X` (16C/32T, 64 GiB DDR5, Linux `x86_64`, `--threads 16`, `CARGO_BUILD_JOBS=8`)
- **Cluster Target (for `CLUSTER_PENDING` release gates):** `slurm-hpc` Intel Xeon Cascade Lake (`-C cascadelake`, `16` threads, Slurm)

> [!IMPORTANT]
> **Strict local vs. cluster separation:** Every numeric measurement below was recorded locally on the `AMD Ryzen 9 9950X` workstation (or in Wave 0 `P0.5` on `slurm-hpc` Slurm jobs `32946629`/`32946630`). All `slurm-hpc` Cascade Lake full-depth human (`HG002` `107.4M` PE, `5.00M` Kinnex, `7.01M` dRNA), held-out `HG001/NA12878` `150k` dRNA, `SG-NEx`, `$PULSAR_GATE` `sr_full10m_vcf` (`CTRL_02`), 100-sample `--gene-panel` wall/RSS, 3-BED `hap.py`, and `#403` non-CephFS NFS lock stress gates are explicitly marked **`CLUSTER_PENDING`** and MUST be executed on `slurm-hpc` before tagging `v0.27.0`.

---

## 1. Consolidated Wave 3 Gate Ledger

| Package / Gate | Scope & Commit | Local Measurement (`wave-3`) | Local Status | `slurm-hpc` Release Gate Status |
|---|---|---|---|---|
| **P3.1 (`#421`)** | SR `indel_sj_margin` clean-flank DEL restriction + interval `is_near_sj` + Tier-0.5 + Adv-1 (`de9e6bd`) | 10M GRCh38 proxy: PASS indels `5,029 TP / 1,684 FP` (`P = 0.7491`, `near_sj` P `0.7027 -> 0.7579`, `+5.52 pp`); `matched_40k` SR `jx_f1 = 0.894410`; Tier-0.5 fails `v0.26.0` / passes P3.1; Adv-1 `288` DELs + `32` INS (`4` held-out seeds) `0 FP / 100% TP`; `16T == 3T`; `0/63` golden diffs | **PASS (local)** | **`CLUSTER_PENDING`**: `$PULSAR_GATE` `sr_full10m_vcf` (`TP >= 4,926`, `FP <= 1,485`, wall `<= +1%`); `HG002` PE 3-BED `hap.py` |
| **P3.2 (`#420`)** | `ont-drna` 2-bit QUAL-weighted het GQ + MEC phasing (`073d4d6`) | `HG002` dRNA `75k`: `DP >= 4` SNP `39 TP / 6 FP`, **Prec `0.8667`** (`+9.31 pp` vs baseline `0.7736`, `+5.09 pp` vs Arm 3 `0.8158`, `+16.83 pp` vs Shuffled-QUAL `0.6984`); `DP >= 15` F1 `0.4466` (`>= 0.35`), Indel FP `0`; `15.19 MB` QUAL buf, `0 kB` `VmHWM` delta; `3T == 16T`; `0/63` golden diffs | **PASS (local)** | **`CLUSTER_PENDING`**: held-out `HG001` dRNA `150k` (`P >= 0.60`, `TP >= 226`, `indel FP <= 95`, `>= +5 pp` over both controls); full `7.01M` `HG002` dRNA (`F1 >= 0.35`, `indel FP <= 350`, `RSS <= 13.0 GiB`, wall `<= +5%`); `HG002` Kinnex non-regression; `SG-NEx` (`K562`/`Hct116`) |
| **P3.3 (`I8`)** | `splice-screen --gene-panel <bed>` out-of-sample low-coverage screen (`ed95b82`) | `N = 100` CLI test: planted `k = 12` panel outlier detected in `<out>.panel.tsv`; main `<out>` 100% byte-identical to default; `1T == 16T`; `0/63` golden diffs | **PASS (local)** | **`CLUSTER_PENDING`**: 100-sample GRCh38 `splice-screen --gene-panel` benchmark (`<= +3%` RSS/wall vs default) |
| **P3.5 (`I2`)** | Backport `!is_acgt` mask to `compute_genomic_diff_words` (`3f36537`) | `ALT2` `C->A` next to `N`/IUPAC run scored `err = 0` matching `diff_dual_chunk`; `9/9` verify/rescue tests PASS; `0/63` golden diffs (`1T == 4T`) | **PASS (local)** | **NONE** (bit-exact on Tier-0; verified on `wave-3`) |
| **3-BED `hap.py`** | [`scripts/cluster/v027_happy_3bed.sh`](../scripts/cluster/v027_happy_3bed.sh) | Script syntax verified (`bash -n`), 3 fixed denominators + SHA-256 verification implemented | **READY (script)** | **`CLUSTER_PENDING`**: execute on `HG002` PE / Kinnex / dRNA and held-out `HG001` dRNA |
| **`#403` ONT HP table** | Empirical ONT per-HP-length error table | Local `HG002` `75k` `SQK-RNA002` HP-stratified (`HP < 3`, `HP >= 3`, `HP >= 5` × 4-bin QUAL) table committed in [`v027_qual_ablation.md`](v027_qual_ablation.md) §3.2 | **PARTIAL (local)** | **`CLUSTER_PENDING`**: full exact-length (`L = 1..=8+`) table on `7.01M` `HG002` dRNA + `SG-NEx` ONT cDNA/dRNA |
| **`#403` NFS lock stress** | Non-CephFS NFSv3/v4 concurrent `PartialFile`/`RetryIo` stress | Local ext4/tmpfs unit tests PASS; no NFS mount available locally | **N/A (local)** | **`CLUSTER_PENDING`**: execute on non-CephFS NFS mount on `slurm-hpc` |

---

## 2. Package-by-Package Local Validation Details

### 2.1 P3.1 — SR Indel-Dip Fix, Interval `is_near_sj`, Tier-0.5 & Expanded Adv-1 (`#421`, `de9e6bd`)

Building on the Wave 0 `P0.4` hunk-by-hunk ablation ([`results/v027_565e887_ablation.md`](v027_565e887_ablation.md)), which isolated `100%` of the local proxy's added PASS indel FPs to `H-B1` (`indel_sj_margin 5 -> 1`) and left `H-A` (`aligner_virtual.rs`) untouched:

- **Code changes:**
  1. `crates/pulsar-core/src/short_vcf_indel.rs` (`696` LOC): restricts `indel_sj_margin = 1` strictly to non-`3n` deletions (`delta > 0`) with `>= 15 bp` GTF junction anchors and `>= 15 bp` mismatch-free, HQ, indel-free read flanks (`MIN_ADJ_INDEL_FLANK = 15`), retaining `sj_margin = 5` for all insertions and short/noisy flanks.
  2. `is_interval_near_sj`: checks the full deletion interval `[g_pos, g_pos + del_len)` against `sp.start`, `sp.end`, `donor_pos`, and `acceptor_pos` (fixing multi-base deletions whose right edge reaches a splice site).
- **Local 10M GRCh38 proxy (`/tmp/p04_ablation/grch38_sr10m`, `seed = 42`, `16T`):**

| Build | PASS Indel TP | PASS Indel FP | PASS Indel Prec | `near_sj` Prec | `dp8` Indel F1 | PASS SNP TP / FP | `matched_40k` SR `jx_f1` | 10M Wall (s) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `v0.25.0` (`2ed7652`) | `5,029` | `1,683` | `0.7493` | `0.7634` | `0.7464` | `185,033 / 15,586` | `0.8805` | `125.6` |
| `v0.26.0` (`0370efd`) | `5,034` | `1,696` | `0.7480` | `0.7027` | `0.7466` | `185,031 / 15,590` | `0.8944` | `212.6` |
| **Wave 3 P3.1 (`de9e6bd`)** | **`5,029`** | **`1,684`** | **`0.7491`** | **`0.7579`** (`+5.52 pp`) | `0.7464` | `185,031 / 15,590` | **`0.894410`** | `162.9` |

- Removes `12/13` H-B1 FPs (all `9/9` insertion FPs + both donor-edge multi-base deletion FPs) while matching `v0.25.0`'s `5,029` TP and preserving `matched_40k` SR `junction_f1_0bp = 0.894410` (`>= 0.8944`, `near_sj` indel F1 = `1.0`). Determinism verified: `16T == 3T` bit-exact on VCF and BAM records.
- **Tier-0.5 fixture (`fixtures/tier05_indel_sj/`, `49.9 KB < 150 KB`; `crates/pulsar-cli/tests/tier05_indel_sj_test.rs`):** Deterministic indel-rich splice-boundary fixture verified to **fail on `v0.26.0` (`0370efd`)** (leaks `G3` donor-edge 4D `chrT05:2896` and `G4` acceptor-adjacent 2I `chrT05:4501` as `PASS`) and **pass on P3.1** (`1T == 4T`, exact `PASS` calls on `G1`/`G2`/`G6`, `0` leaks on `G3`/`G4`/`G5`).
- **Expanded Adv-1 (`crates/pulsar-core/tests/adv1_splice_indels.rs`):** `288` stratified deletions (`144` donor / `144` acceptor; `96` `3n` / `192` non-`3n`; `48` short / `72` medium / `168` long across `Edge`/`Adjacent`/`Interior`) + `32` splice-adjacent insertions across `4` held-out `ChaCha8Rng` seeds (`101, 202, 303, 404`): **`0` FP, `100%` TP recall**.
- **Golden impact:** `0/63` diffs (`63/63` match, `1T == 4T`, subset of Allow-list A).
- **`CLUSTER_PENDING` (`slurm-hpc`):** Confirm `PASS` indel `TP >= 4,926` and `FP <= 1,485` (`P >= 0.768`), wall `<= +1%`, `16T == 3T` on `$PULSAR_GATE` `sr_full10m_vcf` (`CTRL_02`), plus `HG002` `107.4M` PE 3-BED `hap.py` non-regression.

---

### 2.2 P3.2 — `ont-drna` 2-Bit QUAL Weighting (`#420`, `073d4d6`)

Following the Wave 0 `P0.6` `GO` verdict ([`results/v027_qual_ablation.md`](v027_qual_ablation.md)), which demonstrated `17.75%` conditional error-entropy reduction from 2-bit QUAL beyond `(HP, DRACH/GUUC)` context (`167×` context alone) and froze empirical HG002 per-bin error rates `[0.1144, 0.0302, 0.0106, 0.0037]`:

- **Implementation:** Strictly scoped to `--preset ont-drna` (`LongReadPlatform::OntDrna`); `hifi`, `ont-cdna`, and `sr` take the unchanged unweighted path. Reuses the existing `id/qual` spill (`--tmp-dir`-aware), reloads QUAL into `FlatQualBins` sharing `FlatSeqStore::offsets()` after `release_search_tables()`, and drops it immediately after phasing. `probe_9mer_allele_with_pos` returns exact query offset `q` (reversed `len - 1 - q` when `is_rc`) and packs 2-bit `q_bin` into `FlatReadObs` varints to weight `compute_het_gq_weighted` (`phasing_qual.rs`) and deterministic integer log-odds MEC edges (`phasing_mec_weight.rs`).
- **Local `HG002` dRNA `75k` (`SQK-RNA002`, `data/raw/h9_large`, `seed = 42`, `16T`):**

| Configuration | `DP >= 4` SNP TP / FP | `DP >= 4` SNP Prec | Delta vs Control | `DP >= 15` SNP TP / FP | `DP >= 15` SNP Prec / F1 | `DP >= 4` / `DP >= 15` Indel FP |
|---|---:|---:|---:|---:|---:|---:|
| P0.6 Baseline (`0370efd`, unweighted) | `41 / 12` | `0.7736` | — | `25 / 4` | `0.8621` / `0.4630` | `12 / 0` |
| P0.6 Best no-QUAL Arm 3 (`anchor_gq=55`, `fallback=false`) | `31 / 7` | `0.8158` | — | `21 / 3` | `0.8750` / `0.4078` | `12 / 0` |
| Base-shuffled-QUAL negative control (`seed = 42`) | `44 / 19` | `0.6984` | — | `26 / 4` | `0.8667` / — | — |
| **Wave 3 P3.2 (`073d4d6`, 2-bit QUAL)** | **`39 / 6`** | **`0.8667`** | **`+9.31 pp` vs Base, `+5.09 pp` vs Arm 3, `+16.83 pp` vs Shuffled** | **`23 / 1`** | **`0.9583` / `0.4466`** | **`12 / 0`** |

- **Resources & determinism:** 2-bit QUAL buffer `15.19 MB`, `0 kB` `VmHWM` delta (allocated after `release_search_tables()`), `3T == 16T` byte-identical on VCF and ASJ; `52/52` phasing unit tests PASS; `0/63` golden diffs (`1T == 4T`, all `hifi*`/`ont_cdna*`/`sr*` byte-identical).
- **`CLUSTER_PENDING` (`slurm-hpc` — required before shipping `#420` in `v0.27.0`):**
  1. **Held-out `HG001/NA12878` dRNA `150k` at `DP >= 4`:** `SNP prec >= 0.60`, `SNP TP >= 226`, `indel FP <= 95`, and `>= +5 pp` precision over **both** the best no-QUAL ablation arm and the base-shuffled-QUAL control.
  2. **Full `7.01M` `HG002` dRNA (with `--out-fusions`):** `DP >= 15` SNP F1 `>= 0.35`, indel FP `<= 350`, peak RSS `<= 13.0 GiB`, wall `<= +5%`, `16T == 3T`.
  3. **`HG002` Kinnex `5.00M` non-regression:** `DP >= 15` SNP F1 `>= 0.904`, switch error `<= 0.03%`.
  4. **Second real dataset:** `SG-NEx` (`K562`/`Hct116`).

---

### 2.3 P3.3 — `splice-screen --gene-panel <bed>` (`ed95b82`)

- **Implementation:** `crates/pulsar-core/src/splicing_ae_panel.rs` (`697` LOC) + `crates/pulsar-cli/src/cmd_splice_screen.rs` (`698` LOC). Parses 3+-column BED intervals, selects BED-overlapping low-coverage junctions (`k >= 5` max split across cohort, below the genome-wide `MIN_SPLIT_ONE = 20.0` / `MIN_Q25_DENOM = 10.0` floor) with chromosome aliasing (`chr1`/`1`), scores them out-of-sample against the frozen genome-wide `bb-ae` fit, computes per-sample BH FDR in a separate panel family, and writes `<out>.panel.tsv`.
- **Local verification:** `splicing_ae_panel` (2/2) + `cli_gene_panel_detects_low_cov_and_keeps_main_byte_identical` (`N = 100`, `5` cases + `95` panel controls, planted `k = 12` outlier):
  - Outlier detected in `<out>.panel.tsv`;
  - Main `<out>` is `100%` byte-identical to default (without `--gene-panel`);
  - `1T == 16T` byte-identical;
  - `0/63` golden diffs (`1T == 4T`).
- **`CLUSTER_PENDING` (`slurm-hpc`):** Run 100-sample GRCh38 `splice-screen --gene-panel` benchmark to verify `<= +3%` RSS and wall overhead vs default `splice-screen`.

---

### 2.4 P3.5 — Verify-Path `!is_acgt` Mask Backport (`3f36537`)

- **Implementation:** Replaced legacy `cand_n` check in `compute_genomic_diff_words` (`crates/pulsar-core/src/aligner_verify.rs`, `583` LOC) with `!is_acgt(base)` matching `diff_dual_chunk`, fixing `ALT2` `C->A` misclassification at `1/2` sites overlapping an `N` run.
- **Local verification:** `compute_genomic_diff_words_scores_alt2_c_to_a_at_n_run_as_match` + updated `aligner_rescue_oracle_tests.rs` (`444` LOC); `9/9` verify/rescue tests PASS; `0/63` golden diffs (`1T == 4T`, Allow-list C = empty).

---

## 3. 3-BED `hap.py` Methodology (`scripts/cluster/v027_happy_3bed.sh`)

To eliminate callable-denominator drift across aligners and releases (see `docs/IDEAS_AND_NEXT_STEPS_v0.27.md` §2 `I8` step 5 and §5.2 safeguard 4), [`scripts/cluster/v027_happy_3bed.sh`](../scripts/cluster/v027_happy_3bed.sh) always evaluates and reports every RNA-seq VCF on **three explicit BEDs** for each depth threshold `k ∈ {4, 8, 15}`:

1. **BED 1 — Per-tool `DP >= k` ∩ GIAB high-confidence BED:** Computed directly from the evaluated tool's primary `MAPQ >= 15` alignments (`samtools depth -q 0 -Q 15` merged into intervals and intersected with GIAB `highconf.bed`). Matches historical per-tool callable denominators.
2. **BED 2 — SHA-256-frozen `v0.26.0` PULSAR `DP >= k` ∩ GIAB high-confidence BED:** Verified against an explicit `--frozen-bed-sha256` checksum before `hap.py` runs, isolating `v0.26.0 -> v0.27` calling changes from alignment-coverage shifts.
3. **BED 3 — Aligner-independent expressed-GTF-exon ∩ GIAB high-confidence BED:** Derived from GTF exons of expressed genes (independent of any single aligner's BAM) intersected with GIAB `highconf.bed`, enabling apples-to-apples cross-tool comparisons (`PULSAR` vs `STAR + bcftools` / `minimap2 + bcftools`).

**Status:** Script implemented and syntax-checked (`bash -n scripts/cluster/v027_happy_3bed.sh` PASS). Execution on `HG002` (`107.4M` PE, `5.00M` Kinnex, `7.01M` dRNA) and held-out `HG001` (`150k` dRNA) is **`CLUSTER_PENDING`** on `slurm-hpc`.

```bash
# Example slurm-hpc invocation (repeat for k=4,8,15 via --min-dp 4,8,15)
scripts/cluster/v027_happy_3bed.sh \
  --ref "$REF/GRCh38.fa" \
  --truth-vcf "$GIAB/HG002_GRCh38_v4.2.1_phased.vcf.gz" \
  --giab-bed "$GIAB/HG002_GRCh38_v4.2.1_highconf.bed" \
  --gtf "$REF/gencode.v46.gtf" \
  --query-vcf "$OUT/pulsar_v027.vcf.gz" \
  --query-bam "$OUT/pulsar_v027.bam" \
  --frozen-bed "$FROZEN/v026_pulsar_dp4.bed" \
  --frozen-bed-sha256 "<sha256-of-v026-bed>" \
  --expressed-bed "$FROZEN/expressed_gtf_exons_giab.bed" \
  --min-dp 4 \
  --out-dir "$OUT/happy_3bed_dp4" \
  --threads 16
```

---

## 4. `#403` Release Validation Items

### 4.1 Empirical ONT Per-HP-Length Error Table

- **Locally measured (`HG002` dRNA `75k` `SQK-RNA002`, `13,424,378` aligned primary `MAPQ >= 15` bases inside GIAB highconf, excluding truth SNPs and `±2 bp` around truth indels; full breakdown in [`results/v027_qual_ablation.md`](v027_qual_ablation.md) §3.2):**

| HP Context (non-mod) | `Q < 10` | `Q 10–14` | `Q 15–19` | `Q >= 20` | `Q<10 / Q>=20` Ratio |
|---|---:|---:|---:|---:|---:|
| `HP < 3` | `11.28%` (`n = 2,073,536`) | `2.92%` (`n = 1,650,368`) | `0.96%` (`n = 1,961,942`) | `0.31%` (`n = 4,618,594`) | `37.0×` |
| `HP >= 3` | `12.50%` (`n = 400,954`) | `3.77%` (`n = 315,391`) | `1.62%` (`n = 396,795`) | `0.70%` (`n = 934,169`) | `17.8×` |
| `HP >= 5` | `15.44%` | `3.94%` | `1.97%` | `0.95%` | `16.3×` |

- **`CLUSTER_PENDING` (`slurm-hpc`):** Exact per-HP-length (`L = 1, 2, 3, 4, 5, 6, 7, >= 8`) substitution and indel error rates across full-depth `7.01M` `HG002` dRNA and `SG-NEx` (`K562`/`Hct116`) ONT cDNA/dRNA runs.

### 4.2 Non-CephFS NFS Lock & Atomic-Publish Stress Test

- **Local status:** Local workstation has only `ext4`/`tmpfs` filesystems (no NFSv3/v4 mount); `PartialFile` and `RetryIo` unit tests pass locally.
- **`CLUSTER_PENDING` (`slurm-hpc`):** Concurrent writer/atomic-rename (`PartialFile`) and `RetryIo` transient-error stress test on a non-CephFS NFS mount must be executed on `slurm-hpc` and appended here before tagging `v0.27.0`.

---

## 5. Summary of Remaining `CLUSTER_PENDING` Gates Before Tagging `v0.27.0`

Per [`docs/IDEAS_AND_NEXT_STEPS_v0.27.md`](../docs/IDEAS_AND_NEXT_STEPS_v0.27.md) §5.1:

1. **Wave 1 HPC timing:** Interleaved A/B Cascade Lake runs for `P1.1` (`HG002` `107.4M` PE `<= -4.0%` user CPU) and `P1.2` (`sr_full10m_vcf` wall `<= 2:35`, `MaxThr <= 21`, `RSS <= 10.8 GiB`).
2. **Wave 2 interop:** `--out-sj` vs `STAR` Spearman `>= 0.98` + `100%` motif/strand/annotation agreement on one real SR sample; unmodified `STAR --sjdbFileChrStartEnd` and IGV load checks.
3. **Wave 3 P3.1:** `$PULSAR_GATE` `sr_full10m_vcf` (`CTRL_02`) PASS indel `TP >= 4,926` & `FP <= 1,485`, wall `<= +1%`; `HG002` PE 3-BED `hap.py`.
4. **Wave 3 P3.2 (`#420` ship/no-ship gate):** Held-out `HG001` dRNA `150k` (`SNP prec >= 0.60`, `TP >= 226`, `indel FP <= 95`, `>= +5 pp` over both best no-QUAL arm and base-shuffled-QUAL control); full `7.01M` `HG002` dRNA (`DP >= 15` F1 `>= 0.35`, `indel FP <= 350`, `RSS <= 13.0 GiB` with `--out-fusions`, wall `<= +5%`); `HG002` Kinnex non-regression; `SG-NEx` (`K562`/`Hct116`).
5. **Wave 3 P3.3:** 100-sample GRCh38 `splice-screen --gene-panel` overhead (`<= +3%` RSS/wall).
6. **Wave 3 P3.4 (`#403`):** Full 3-BED `hap.py` tables, exact ONT per-HP-length (`L = 1..=8+`) error table, and non-CephFS NFS lock stress results.

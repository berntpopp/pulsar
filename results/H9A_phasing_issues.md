# H9A — Phasing & RNA indel issues `#330`, `#331`, `#341`, `#342`, `#343` and the SNP precision bisect

> **Correction (2027-01-01):** one of the three pooled "HG002" ONT direct RNA files on this page (GM24385) holds HG004 reads, so the accuracy scores mix mother and son. See [`giab_ont_labels.md`](giab_ont_labels.md); the numbers below are unchanged.

- **Branch:** `fix/gh-phasing-330-343` off `3ac6396`. Commits: `86183f9` (#341), `90074e4` (#342), `a41c5db` (#330),
  `515c97e` + `ae3c3d2` (#331), `83a312b` (#343, see `H9A_singleton_gate_and_rna_edit.md`).
- **Data:** GIAB `HG002` ONT dRNA, 3 × 25k reads (`hg002_gm24385/gm26105/gm27730_ont_drna` in `data_manifest.toml`),
  GRCh38 no-alt + GENCODE v46, truth `HG002_GRCh38_v4.2.1_phased.vcf.gz` restricted to pulsar's `HG002_callable_dp4.bed`.
- **Oracle:** `hap.py --engine vcfeval` (PASS rows), `whatshap compare --tsv-pairwise`.
- **Seed:** `42` (`PulsarConfig` default). **Host:** `slurm-hpc` `short`, 16 CPUs, `RUSTFLAGS="-C target-cpu=x86-64-v3"`.
- **Held-out rule:** thresholds were read on odd autosomes and checked on even autosomes + X.

```sh
# per SHA: build, then run only H9A (no SG-NEx/PE files in the run's data/raw/h9_large)
cargo build --locked --release -p pulsar-cli
RAYON_NUM_THREADS=16 target/release/pulsar smoke h9 --repo-root <run> --threads 16 --output <run>/h9.json
# -> <run>/results/raw/{HG002_pulsar_phased.vcf, HG002_happy.summary.csv, HG002_happy.vcf.gz}
```

## Result: `3ac6396` (main) → `ae3c3d2` (branch)

| | SNP TP / FP | SNP precision / recall | Indel TP / FP | Phase sets / phased reads / ASJ | Align+phase (16 thr) |
|---|---:|---:|---:|---:|---:|
| main `3ac6396` | 20 / 8 | 0.714 / 0.030 | 1 / 241 | 6 / 175 / 32 | 15.86 s, 15.86 s |
| branch `ae3c3d2` | 20 / 8 | 0.714 / 0.030 | 0 / 83 | 6 / 175 / 32 | 15.93 s, 15.96 s |

The branch VCF and ASJ TSV are byte-identical at 7 and 16 threads and across repeat runs. Switch error is 0 in both.

## Per-issue verdicts

| Issue | Verified? | Decision | What the issue got wrong |
|---|---|---|---|
| `#341` | Yes: no caller outside its own test; `retain` runs after phase sets are built | Removed (−336 lines) | — |
| `#342` | Yes: no production caller; `align` rejects `--out-phased-vcf` for short reads | Removed `fusion.rs`, `pair_to_pseudo_long`, all pseudo-long branches (−863 lines) | Wiring it in would not have enabled anything (the CLI refuses the flag); the detector needs mates > 200 kb apart or on different chromosomes, but all 6 H7c `READTHROUGH_CHIMERA` junctions span ≤ 111 kb and align as normal spliced pairs, so its recall there is 0 by construction |
| `#330` | Lock-on reproduced (1 substitution in `(CA)12` → false +2 and −2 indels) | Root-cause fix in `find_shifted_next_anchor` (reject a shift the reference repeats), not the proposed STR mask | Lock-on explains ~1 of 241 FP; the issue's period-2..4 mask would remove ~15 FP and also drop real unit indels. FPs are 1–3 bp read-error indels with `ALT = 2`; tandem copy number ≤ 4 is too short for lock-on (needs a tract ≥ 9 + period). Lock-on is possible for any period ≤ 15, so "2–4" is not the right range |
| `#331` | Yes: unanchored reads counted in `DP`/`REF` (test: 9/6/3 → 6/3/3) | `DP` from 9-mer-walked intervals + indel-only `ALT >= 3` | Honest `DP` alone *raises* FP (241 → 322) and loses the one TP: the inflated `REF` was hiding `ALT = 2` errors |
| `#343` | Measured | Keep the singleton gate (≥ 38/12) and the `RNA_EDIT` relabel | Gate does not cap recall (20/6 adds 0 TP, +3 FP); discovery does (57/665 truth SNVs emitted with all filters off). `RNA_EDIT` C→U rows are 15 TP / 368 FP, not missed germline transitions |

## Indel error model (`#331` follow-up)

Instrumented run on the branch: every candidate with `ALT >= 2` and honest `DP`, labels from hap.py. Per-context error rate
(length 1/2/3+, ins/del, homopolymer run 0–3+, STR) fitted by zero/one-truncated binomial MLE on odd-chromosome FPs
(e.g. 1-bp insertion, no run: 1.1 %; 1-bp deletion in a run ≥ 3: 6.3 %). Base quality is not available to phasing.

| Setting | odd TP / FP | even TP / FP |
|---|---:|---:|
| Before `#331` (span `DP`, flat `e = 0.025`, `GQ >= 12`) | 1 / 110 | 0 / 121 |
| `#331`, flat `e` | 0 / 165 | 0 / 146 |
| **`#331` + `ALT >= 3` (shipped)** | **0 / 44** | **0 / 36** |
| `#331` + context model, score ≥ 0 (keeps the TP) | 1 / 225 | 0 / 206 |
| `#331` + context model, score ≥ 10 | 0 / 118 | 0 / 118 |
| `#331` + context model, score ≥ 20 | 0 / 33 | 0 / 24 |

The only discoverable truth indels are two 1-bp A insertions with `ALT = 2` of `DP` 19 and 10, indistinguishable from errors;
both are on odd chromosomes, so the held-out half has no TP to test. With 59 truth indels, recall cannot be measured.
`ALT >= 3` was chosen as the simplest setting that brings FP below the pre-`#331` level (hap.py: 241 → 83).

## SNP precision 83.3 % → 71.4 %: bisect

Every first-parent commit `f34e0e0..3ac6396`, then inside the `bb780c0` merge:

| Commit | SNP TP / FP | Precision |
|---|---:|---:|
| `f34e0e0` … `02e8a52`, `8302536`, `cbbf8f6`, `60ce3e9` | 20 / 4 | 0.833 |
| **`16d49f9`** fix(core): ONT cDNA long-read mapping and long-read false splices | 20 / 8 | 0.714 |
| `db52302`, `a902fb8`, `bb780c0`, `1a8df91`, `3ac6396` | 20 / 8 | 0.714 |

**Mechanism.** `16d49f9` has no bug. MAPQ ≥ 15 read counts at the affected sites barely change (16→16, 45→43, 50→52), so no
paralog reads leak in. Better alignments move four calls across hard thresholds in `phasing_mec.rs`:

- `chr4:39458298 G>A` (RPL9): depth 37 → 38 reaches the whole-genome singleton gate (`depth >= 38`), RNA_EDIT → PASS.
  Not fixable: TP `chr3:39411669 G>A` has the same profile (`DP` 38, 21/17).
- `chr11:18402904 C>T`, `18402940 A>G`, `18407533 C>T` (LDHA): reads now span the splice, so a third transition joins a
  transition-only phase set; with 2 high-confidence partners at `r² = 1.0`, `classify_rna_editing` no longer relabels it.

**Not adopted.** Relabelling every transition-only phase set (`phasing_mec.rs:398`, drop `hc_partners < 2 || r² < 0.75`)
gives 20 TP / 5 FP = 0.800 (phase sets 6 → 5, ASJ 32 → 25). It is fitted to the one locus that motivated it and clears the
gate by exactly zero; it needs a second, independent truth set before it can be judged.

**Threshold-edge caveat.** The H9A SNP gate (`precision >= 80 %`, `TP >= 20`) and the editing thresholds were tuned on this
same H9A subsample (`fb511a5`, `0c9d0af`, `2f2150c`), so H9A sits at a threshold edge: a few calls flip it
(see the dated amendment in `experiments/HYPOTHESES.md`).

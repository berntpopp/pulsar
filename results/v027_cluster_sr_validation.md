# pulsar `v0.27` — Cascade Lake Short-Read Cluster Validation Report

- **Evaluated SHA:** `de904e708649d1dbd6be3725ae9a046e9b07b4c3` (`de904e7`)
- **Baseline SHA:** `0370efd3f1bb7ca2b1f8a0fd9a39ba8b6027e54e` (`v0.26.0`, `0370efd`)
- **Hardware:** Intel Xeon Gold 6240R @ 2.40 GHz (Cascade Lake, 96 CPUs/node, `-C cascadelake`, `--exclusive` for all A/B timing and `perf` jobs, `--threads 16`, Rust `1.99.1`)
- **Seeds:** Deterministic real human (`HG002` `107.4M` PE, `1M` PE) and staged `$PULSAR_GATE` simulated `CTRL_02` (`sr_full10m_vcf`, unchanged inputs)
- **Raw Outputs (gitignored):** `results/raw/v027_cluster_sr/` (`summary.json`, `score_0370efd.json`, `score_de904e7.json`, `sj_compare.json`, `perf_stat_0370efd.txt`, `perf_stat_de904e7.txt`, `happy3bed_{0370efd,de904e7}_dp{4,8,15}.tsv`)

---

## 1. Executive Gate Summary

| # | Gate | Slurm Job(s) | Threshold | Measured (`0370efd` → `de904e7`) | Verdict |
|---|---|---|---|---|---|
| **1** | **P1.1 (`rescue-word`)** `HG002` `107.4M` PE `3×` A/B + `perf` | `32953866`, `32953867` | Median user CPU `<= -4.0%` & outside spread | `16,238.34 s` → **`14,589.89 s`** (**`-10.15%`**, `85×` spread); `perf cycles:u` **`-10.30%`** | **PASS** |
| **2** | **P1.2 (`spill-merge`)** `sr_full10m_vcf` `5×` A/B + `HG002` wall | `32953865`, `32953866` | Wall `<= 2:35`, `MaxThr <= 21`, `RSS <= 10.8 GiB`, `HG002` wall `<= +1%` | Wall `2:02.23` → **`1:39.07`** (`-18.95%`, PASS); RSS **`10.58 GiB`** (PASS); `HG002` wall **`-17.53%`** (PASS); **`MaxThr = 24`** (`> 21`, same as `0370efd`) | **FAIL** (`MaxThr`) |
| **3** | **P3.1 (`indel-fix`)** `$PULSAR_GATE` `sr_full10m_vcf` (`CTRL_02`) | `32953865` | PASS indel `TP >= 4,926`, `FP <= 1,485` (`P >= 0.768`), wall `<= +1%`, `16T == 3T` | `4,816 / 1,616` (`P=0.7488`) → **`4,809 / 1,600`** (**`P=0.7504`**); wall `-18.95%` (PASS); `16T == 3T` byte-identical (PASS) | **FAIL** (indel TP/FP/Prec) |
| **4** | **3-BED `hap.py`** on `HG002` `107.4M` PE (`k ∈ {4, 8, 15}`) | `32954584`–`32954587`, `32955170`–`32955172` | Indel TP & FP no worse on all 3 BEDs | Indel FP improved **`-38` to `-46`** & F1/Prec improved on all 3 BEDs, but Indel TP **`-1`** (`10,711→10,710` `dp4`, `10,704→10,703` `dp8`, `8,214→8,213` `dp15`, `4,551→4,550` BED 3); SNP TP `+1` / FP `0` | **FAIL** (`-1` indel TP) |
| **5** | **Interop smoke** (`samtools`, `bcftools`, `STAR` SJ ingest/compare, `1T==4T`) | `32953867`, `32954583` | `rc=0`, `100%` motif/strand/annot (`ov>=5`), Spearman `>= 0.98`, `1T == 4T` | `samtools`/`bcftools`/`STAR` ingest PASS; motif `100.0%`, annot `100.0%`, Spearman **`0.9881`** (`>= 0.98`), `1T==4T` PASS; strand **`99.9386%`** (`176/286,620` non-canonical/`AT-AC` diffs) | **FAIL** (strand `< 100%`) |

---

## 2. Build Provenance (`32953855`)

All four binaries (`pulsar-0370efd`, `pulsar-de904e7`, `pulsar-0370efd-prof`, `pulsar-de904e7-prof`) were built on a Cascade Lake node via `cargo +1.99.1 build --release --locked --bin pulsar` and `--profile profiling` from the synced git bundle (`32953855`, `00:07:39`, `rc = 0`).

---

## 3. Gate 1 — P1.1 (`rescue-word`) Cascade Lake `3×` Interleaved A/B + `perf` (`32953866`, `32953867`)

Executed `3` interleaved A/B pairs (`0370efd`, `de904e7`) on an exclusive Intel Xeon Gold 6240R node (`32953866`, `HG002` `107.4M` PE, `GRCh38` + `GENCODE v46`, `--threads 16`, identical CLI flags).

| Rep | `0370efd` User (s) | `de904e7` User (s) | User Δ | `0370efd` Wall | `de904e7` Wall | Wall Δ | `0370efd` RSS (GiB) | `de904e7` RSS (GiB) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | `16,221.87` | `14,589.89` | `-10.06%` | `21:10.13` (`1,270.13 s`) | `17:29.93` (`1,049.93 s`) | `-17.34%` | `10.92` | `10.99` |
| 2 | `16,241.13` | `14,601.74` | `-10.09%` | `21:20.95` (`1,280.95 s`) | `17:29.55` (`1,049.55 s`) | `-18.06%` | `10.98` | `10.97` |
| 3 | `16,238.34` | `14,585.68` | `-10.18%` | `21:13.05` (`1,273.05 s`) | `17:36.32` (`1,056.32 s`) | `-17.02%` | `10.91` | `10.93` |
| **Median** | **`16,238.34`** | **`14,589.89`** | **`-10.15%`** | **`21:13.05` (`1,273.05 s`)** | **`17:29.93` (`1,049.93 s`)** | **`-17.53%`** | **`10.92`** | **`10.97`** |

- **Run-to-run spread:** `19.26 s` (`0.12%`) on `0370efd`, `16.06 s` (`0.11%`) on `de904e7`; median `-1,648.45 s` (`-10.15%`) gain is **`85×`** larger than run-to-run spread.
- **Hardware PMU (`perf stat` + `perf record -e cycles:u`, `32953867`, exclusive node, `--profile profiling`):**
  - `cycles:u`: `52,221,380,850,737` → **`46,840,061,717,155`** (**`-10.30%`**)
  - `instructions:u`: `112,011,607,531,978` → **`97,091,049,914,841`** (**`-13.32%`**)
  - `branch-misses:u`: `385,556,766,864` → `380,851,639,008` (`-1.22%`)
  - `task-clock:u` / `CPUs utilized`: `16,630.39 s` (`12.939` CPUs) → `14,922.15 s` (`14.050` CPUs)
  - Top `cycles:u` hotspots on `de904e7-prof`: `scan_bitplane_pattern` (`12.06%`), `find_xdrop_core` (`8.35%`), `match_masks_k6` (`7.09%`), `best_range_indel_split` (`6.98%`), `eval_one_indel_pair` (`5.55%`), `rescue_right_overhang` (`1.86%`), `diff_dual_chunk` (`1.78%`), `rescue_left_overhang` (`1.77%`).
- **Verdict: PASS**

---

## 4. Gate 2 — P1.2 (`spill-merge`) Cascade Lake `5×` Interleaved A/B (`32953865`)

Executed `5` interleaved A/B pairs on an exclusive Intel Xeon Gold 6240R node (`32953865`, `$PULSAR_GATE` `sr_full10m_vcf`, `--threads 16`, `0.2 s` `/proc/<pid>/status` polling, `PULSAR_STAGE_TIMERS=1`).

| Rep | `0370efd` Wall (s) | `de904e7` Wall (s) | `0370efd` User (s) | `de904e7` User (s) | `0370efd` RSS (GiB) | `de904e7` RSS (GiB) | `0370efd` MaxThr | `de904e7` MaxThr | `de904e7` `bam_merge` total / stall (ms) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | `131.68` | `99.32` | `1,177.69` | `1,117.93` | `10.60` | `10.56` | `21` | `23` | `15,858.9` / `6,023.4` |
| 2 | `122.60` | `98.36` | `1,177.20` | `1,119.51` | `10.56` | `10.61` | `24` | `24` | `15,437.2` / `5,542.0` |
| 3 | `121.85` | `99.27` | `1,177.06` | `1,118.50` | `10.64` | `10.58` | `24` | `24` | `15,676.6` / `5,900.5` |
| 4 | `122.23` | `99.07` | `1,177.33` | `1,117.93` | `10.68` | `10.55` | `23` | `24` | `15,463.2` / `5,718.4` |
| 5 | `120.76` | `98.69` | `1,174.46` | `1,118.17` | `10.62` | `10.59` | `24` | `24` | `15,616.3` / `5,839.0` |
| **Median** | **`122.23` (`2:02.23`)** | **`99.07` (`1:39.07`, `-18.95%`)** | **`1,177.20`** | **`1,118.17` (`-5.01%`)** | **`10.62`** | **`10.58`** | **`24`** | **`24`** | **`15,616.3` / `5,839.0`** |

- **Sub-gates:**
  - `sr_full10m_vcf` wall `<= 2:35` (`155.0 s`): **PASS** (`99.07 s` / `1:39.07`, `-18.95%`).
  - Peak RSS `<= 10.8 GiB`: **PASS** (median `10.58 GiB`, max `10.61 GiB`).
  - `HG002` `107.4M` PE wall `<= +1%`: **PASS** (`-17.53%`, `21:13.05 → 17:29.93`).
  - `MaxThr <= 21`: **FAIL** (`MaxThr = 24` on `4/5` reps of `de904e7`, identical to `0370efd` `MaxThr = 24` under `0.2 s` polling; P1.2 added `0` extra threads, but total concurrent threads during alignment/I/O exceed `21`).
- **Verdict: FAIL (`MaxThr = 24 > 21`)**

---

## 5. Gate 3 — P3.1 (`indel-fix`) on `$PULSAR_GATE` `sr_full10m_vcf` (`CTRL_02`, `32953865`)

- **Dataset status:** `$PULSAR_GATE/b7/sim/sr/sim/CTRL_02/truth_variants.vcf` (`158,587` truth SNPs, `25,688` truth indels) and `$PULSAR_GATE/memfix/sub/R{1,2}.fq.gz` are **STAGED** and intact (no regeneration required).
- **Exact allele-level `PASS` truth scoring (`score_0370efd.json`, `score_de904e7.json`):**

| Build | PASS SNP TP / FP | SNP Prec / F1 | PASS Indel TP | PASS Indel FP | Indel Prec | Indel F1 |
|---|---:|---:|---:|---:|---:|---:|
| `v0.25.0` target gate (`results/v0.25.0_cluster_validation.md`) | — | — | `>= 4,926` | `<= 1,485` | `>= 0.768` | — |
| `0370efd` (`v0.26.0`) | `100,495 / 12,837` | `0.8867 / 0.7392` | `4,816` | `1,616` | `0.7488` | `0.2999` |
| **`de904e7` (`v0.27` P3.1)** | **`100,495 / 12,837`** | **`0.8867 / 0.7392`** | **`4,809`** (`-7`) | **`1,600`** (`-16`) | **`0.7504`** (`+0.16 pp`) | `0.2997` |

- **Root-cause note:** `0370efd` reproduces the exact `-110 TP / +131 FP` shift from `v0.25.0` (`4,926 - 110 = 4,816`, `1,485 + 131 = 1,616`). P3.1 only modified H-B1 (`indel_sj_margin` + interval `is_near_sj`), which removed `16` FPs and `7` TPs on `CTRL_02`, leaving **`-117` TP and `+115` FP** relative to the `v0.25.0` gate unrecovered.
- **Determinism (`16T == 3T` on full `sr_full10m_vcf`, `32953865`):** **PASS** — `de904e7` `3T` (`6:57.94`, `10.25 GiB`, `MaxThr=9`) produced byte-identical `v.vcf`, `f.tsv`, `c.tsv`, `cov.bedgraph`, `e.tsv`, `ir.tsv`, `dog.tsv` and identical BAM records (`sha256 = e959ed7add1775f8c6d3b19329c8c9341d8f2e5de60839586877dba56ffd6541`).
- **Wall delta:** `-18.95%` (**PASS** `<= +1%`).
- **Verdict: FAIL (`TP = 4,809 < 4,926`, `FP = 1,600 > 1,485`, `Prec = 0.7504 < 0.768`)**

---

## 6. Gate 4 — 3-BED `hap.py` on `HG002` `107.4M` PE (`scripts/cluster/v027_happy_3bed.sh`)

Evaluated `0370efd` (`32954585`–`32954587`) and `de904e7` (`32955170`–`32955172`) with `hap.py` (`--engine xcmp`, `GIAB v4.2.1` phased truth VCF & high-confidence BED) across all three explicit BED denominators prepared in `32954584`:
- **BED 1 (`per_tool_dpk`):** Per-tool primary `MAPQ >= 15` `DP >= k` ∩ GIAB (`217,921,627 bp` at `k=4`; `136,044,827 bp` at `k=8`; `85,615,711 bp` at `k=15`; identical span for `0370efd` and `de904e7`).
- **BED 2 (`frozen_v026_dpk`):** SHA-256-verified frozen `0370efd` `DP >= k` ∩ GIAB (`dp4`: `c0e9d217...`, `dp8`: `0d0d0611...`, `dp15`: `6f461707...`).
- **BED 3 (`expr_gtf_giab`):** Aligner-independent `GENCODE v46` exons of `31,765` expressed genes (genes overlapping `STAR` `DP >= 4` coverage) ∩ GIAB (`108,455,355 bp`).

| Depth / BED | BED bp | Type | `0370efd` TP / FP | `0370efd` Prec / F1 | `de904e7` TP / FP | `de904e7` Prec / F1 | Δ TP / Δ FP |
|---|---:|---|---:|---:|---:|---:|---:|
| **`dp4` BED 1 (`per_tool`)** | `217,921,627` | INDEL | `10,711 / 28,210` | `0.2777 / 0.2816` | `10,710 / 28,164` | `0.2781 / 0.2818` | **`-1 / -46`** |
| **`dp4` BED 2 (`frozen_v026`)** | `217,921,627` | INDEL | `10,711 / 28,210` | `0.2777 / 0.2816` | `10,710 / 28,164` | `0.2781 / 0.2818` | **`-1 / -46`** |
| **`dp4` BED 3 (`expr_gtf_giab`)** | `108,455,355` | INDEL | `4,551 / 8,441` | `0.3535 / 0.3340` | `4,550 / 8,398` | `0.3546 / 0.3345` | **`-1 / -43`** |
| **`dp4` BED 1 / 2** | `217,921,627` | SNP | `98,292 / 80,077` | `0.5513 / 0.4846` | `98,293 / 80,077` | `0.5513 / 0.4846` | `+1 / 0` |
| **`dp4` BED 3** | `108,455,355` | SNP | `42,634 / 19,545` | `0.6858 / 0.5059` | `42,635 / 19,545` | `0.6858 / 0.5059` | `+1 / 0` |
| **`dp8` BED 1 (`per_tool`)** | `136,044,827` | INDEL | `10,704 / 27,816` | `0.2805 / 0.3571` | `10,703 / 27,775` | `0.2808 / 0.3573` | **`-1 / -41`** |
| **`dp8` BED 2 (`frozen_v026`)** | `136,044,827` | INDEL | `10,704 / 27,816` | `0.2805 / 0.3571` | `10,703 / 27,775` | `0.2808 / 0.3573` | **`-1 / -41`** |
| **`dp8` BED 3 (`expr_gtf_giab`)** | `108,455,355` | INDEL | `4,551 / 8,441` | `0.3535 / 0.3340` | `4,550 / 8,398` | `0.3546 / 0.3345` | **`-1 / -43`** |
| **`dp8` BED 1 / 2** | `136,044,827` | SNP | `98,292 / 80,077` | `0.5513 / 0.6229` | `98,293 / 80,077` | `0.5513 / 0.6229` | `+1 / 0` |
| **`dp15` BED 1 (`per_tool`)** | `85,615,711` | INDEL | `8,214 / 17,335` | `0.3247 / 0.4341` | `8,213 / 17,297` | `0.3252 / 0.4345` | **`-1 / -38`** |
| **`dp15` BED 2 (`frozen_v026`)** | `85,615,711` | INDEL | `8,214 / 17,335` | `0.3247 / 0.4341` | `8,213 / 17,297` | `0.3252 / 0.4345` | **`-1 / -38`** |
| **`dp15` BED 3 (`expr_gtf_giab`)** | `108,455,355` | INDEL | `4,551 / 8,441` | `0.3535 / 0.3340` | `4,550 / 8,398` | `0.3546 / 0.3345` | **`-1 / -43`** |
| **`dp15` BED 1 / 2** | `85,615,711` | SNP | `72,890 / 40,304` | `0.6441 / 0.7448` | `72,891 / 40,304` | `0.6441 / 0.7448` | `+1 / 0` |

- **Verdict: FAIL (strict TP non-regression)** — Indel FP drops by `38`–`46` calls and Indel Precision/F1 + SNP TP improve across all 3 BEDs and all 3 depths, but Indel TP decreases by exactly `1` call on every BED (`-1 TP / -38..-46 FP`).

---

## 7. Gate 5 — Interop Smoke & `STAR SJ.out.tab` Comparison (`32953867`, `32954583`)

| Check | Command / Input | Measured Result | Verdict |
|---|---|---|---|
| `samtools quickcheck -v` | `de904e7` `HG002` `107.4M` PE BAM | `rc = 0` | **PASS** |
| `samtools idxstats` | `de904e7` `HG002` `107.4M` PE BAM | `207,787,833` mapped, `6,959,003` unmapped | **PASS** |
| `bcftools norm -f GRCh38.fa -c w` | `de904e7` `HG002` `107.4M` PE VCF | `rc = 0`, `367,850` total lines (`0/0/0/0/0` split/joined/realigned/removed/skipped) | **PASS** |
| `STAR --sjdbFileChrStartEnd` ingest | `STAR 2.7.11b` + `de904e7` `--out-sj` (`50k` PE slice) | `rc = 0`, `88.68%` uniquely mapped, `37,164 / 37,257` annotated splices | **PASS** |
| `SJ.out.tab` motif agreement (`ov >= 5`) | `de904e7` vs `STAR` (`286,620` shared junctions) | **`100.0%`** (`286,620 / 286,620`) | **PASS** |
| `SJ.out.tab` annotation agreement (`ov >= 5`) | `de904e7` vs `STAR` (`286,620` shared junctions) | **`100.0%`** (`286,620 / 286,620`) | **PASS** |
| `SJ.out.tab` unique-count Spearman (`ov >= 5`) | `de904e7` vs `STAR` (`286,620` shared; `282,690` `uniq>=1`) | **`0.988098`** (`0.992068` on `uniq >= 1`, gate `>= 0.98`) | **PASS** |
| `SJ.out.tab` strand agreement (`ov >= 5`) | `de904e7` vs `STAR` (`286,620` shared junctions) | **`99.9386%`** (`286,444 / 286,620`, `176` diffs) | **FAIL** (`< 100%`) |
| `--out-sj` `1T == 4T` determinism | `de904e7` `HG002` `1M` PE (`1T` vs `4T`) | Byte-identical (`81,055` junctions, `sha256 = 3a10bc4f55d05d78...`) | **PASS** |

- **Root cause of the `176` strand diffs (`0.0614%` of `286,620` shared junctions):**
  - `123` (`72` + `51`): annotated non-canonical (`motif=0`, `annot=1`) — `pulsar` emits GTF strand (`1`/`2`), whereas `STAR` emits `0` (undefined for non-canonical).
  - `47` (`39` + `8`): unannotated `AT/AC` (`motif=5/6`, `annot=0`) — `STAR` infers strand from `AT/AC`, whereas `pulsar` emits `0`.
  - `6` (`4` + `2`): annotated `AT/AC` (`motif=5/6`, `annot=1`) — opposite strand between GTF annotation (`pulsar`) and `AT/AC` motif (`STAR`).
- **Verdict: FAIL (strict `100%` strand agreement: `99.9386%`; all other interop checks PASS)**

---

## 8. Reproducible Cluster Commands

```bash
# 1. Build 0370efd & de904e7 (release + profiling) on Cascade Lake (Job 32953855)
cargo +1.99.1 build --release --locked --bin pulsar
cargo +1.99.1 build --profile profiling --locked --bin pulsar

# 2. P1.2 (5x interleaved A/B) + P3.1 (CTRL_02 scoring + 16T==3T) on exclusive Cascade Lake (Job 32953865)
PULSAR_STAGE_TIMERS=1 pulsar align --preset sr \
  --fasta "$PULSAR_GATE/b7/sim/sr/sim/cohort/reference.fa" \
  --gtf "$PULSAR_GATE/b7/sim/sr/sim/cohort/aligner.gtf" \
  --index "$SCRATCH/regress/pidx-pr402/sr.pidx" --threads 16 \
  --pair "$PULSAR_GATE/memfix/sub/R1.fq.gz" "$PULSAR_GATE/memfix/sub/R2.fq.gz" \
  --vcf "$PULSAR_GATE/b7/sim/sr/sim/CTRL_02/truth_variants.vcf" --write-bai \
  -o "$OUT/x.bam" --out-fraser "$OUT/f.tsv" --out-counts "$OUT/c.tsv" \
  --out-bedgraph "$OUT/cov.bedgraph" --out-exon-counts "$OUT/e.tsv" \
  --out-ir "$OUT/ir.tsv" --out-dog "$OUT/dog.tsv" --out-qc "$OUT/qc.json" --out-vcf "$OUT/v.vcf"

# 3. P1.1 (3x interleaved A/B) on HG002 107.4M PE on exclusive Cascade Lake (Job 32953866)
pulsar align --preset sr \
  --fasta "$REF/GRCh38.fa" --gtf "$REF/gencode.v46.gtf" --index "$IDX/grch38_gencode_v46.pidx" \
  --threads 16 --pair "$HG002/HG002_GM24385_Illumina_PE_full_R1.fastq.gz" \
  "$HG002/HG002_GM24385_Illumina_PE_full_R2.fastq.gz" \
  -o "$OUT/x.bam" --write-bai --out-vcf "$OUT/v.vcf" --out-fraser "$OUT/f.tsv" --out-counts "$OUT/c.tsv"

# 4. 3-BED hap.py (Jobs 32954584-32954587, 32955170-32955172; repeat for k in 4 8 15)
bash scripts/cluster/v027_happy_3bed.sh \
  --ref "$REF/GRCh38.fa" --truth-vcf "$REF/HG002_GRCh38_v4.2.1_phased.vcf.gz" \
  --giab-bed "$REF/HG002_GRCh38_v4.2.1_benchmark.bed" --gtf "$REF/gencode.v46.gtf" \
  --expressed-genes "$SHARED/expressed_genes_star_dp4.txt" \
  --query-vcf "$OUT/v.vcf" --query-bam "$OUT/x.bam" \
  --frozen-bed "$SHARED/frozen_v026_dp${k}.bed" --frozen-bed-sha256 "$FROZEN_SHA" \
  --min-dp "$k" --threads 16 --happy-bin "$HAPPY_BIN" --engine xcmp --out-dir "$OUT/happy_dp${k}"

# 5. Interop smoke (Jobs 32953867, 32954583)
samtools quickcheck -v "$OUT/x.bam" && samtools idxstats "$OUT/x.bam" > "$OUT/idxstats.tsv"
bcftools norm -f "$REF/GRCh38.fa" -c w "$OUT/v.vcf" -O v -o /dev/null
STAR --runThreadN 16 --genomeDir "$STAR_IDX" --readFilesIn "$SUB50K_R1" "$SUB50K_R2" \
  --sjdbFileChrStartEnd "$OUT/SJ.out.tab" --outFileNamePrefix "$OUT/star_ingest/" --outSAMtype None
```

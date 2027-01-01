# pulsar `v0.27.0` / `v0.28` — Comprehensive Simulation & Comparator Capability Benchmarks

> **Correction (2027-01-01):** the full-depth "HG002" ONT direct RNA file on this page (GM24385) holds HG004 reads, so its accuracy scores used the wrong truth. See [`giab_ont_labels.md`](giab_ont_labels.md); the numbers below are unchanged.

- **Evaluated pulsar Build:** `v0.27.0` (`d8b3366`, workspace `HEAD` `95348ee` with `0` lines changed under `crates/`)
- **Simulator & Scorer:** [`pulsar-sim`](https://github.com/berntpopp/pulsar-sim) `v0.2.9` (`0b7749a`, companion simulator and scorer by the same author)
- **Hardware:**
  - **Cluster comparator runs:** Intel Xeon Cascade Lake HPC compute nodes (`16` threads, `32–64 GiB` RAM)
  - **Local `pulsar-sim v0.2.9` multi-platform runs:** `AMD Ryzen 9 9950X` (`16` threads, `64 GiB` DDR5, Linux `x86_64`)
- **Raw JSON Outputs (gitignored):** `results/raw/v028_capability_benchmarks/`
  - `cluster/outrider_panel_summary.json`
  - `cluster/fraser_vs_pulsar_summary.json`
  - `out/matched_40k/{sr,ont-drna,ont-cdna,hifi}/score.json`
  - `out/star_fc_matched/star_score.json`
  - `out/complete_ir_low_k/jx_score.json`
  - `out/counts_eval/{sr,hifi,ont-drna,ont-cdna}/*/score_counts.json`

---

## 1. External Comparator Inventory (Cascade Lake HPC Cluster)

| Comparator | Version | Status on Cluster | Evaluated Capabilities |
|---|---|---|---|
| `STAR` | `2.7.11b` | Installed | SR alignment, `SJ.out.tab` (`--out-sj`), `--quantMode GeneCounts`, `HG002` PE baseline |
| `featureCounts` (Subread) | `2.1.1` | Installed | SR exon/gene fragment counting (`-p --countReadPairs -s 2`) |
| `R OUTRIDER` (Bioconductor) | `1.28.1` | Installed (`R 4.5.3`) | Expression outlier calling (`BY` default, `N = 100`, `--panel` proband protection) |
| `FRASER` (Bioconductor) | `2.6.1` | Installed (`R 4.5.3`) | Splicing outlier calling (Intron-Jaccard `jaccard`, `N = 100`, complete-IR `k = 0`, low-`k` panel) |
| `minimap2` | `2.31-r1302` | Installed | LR alignment (`HG002` Kinnex & ONT dRNA baselines) |
| `bcftools` | `1.21` | Installed | SR/LR variant calling (`HG002` baselines) |
| `whatshap` | containerized | Installed | LR read-backed phasing (`HG002` Kinnex & ONT dRNA switch-error baselines) |
| `Outrigger` | — | **Not installed** | Not present in any cluster environment or container; omitted without fabrication |

---

## 2. Expression Outliers (`pulsar outrider` vs `R OUTRIDER 1.28.1`)

### 2.1 `BY` Default Calibration & Speed (`N = 100`, Cascade Lake `16T`)

Summarized from the Cascade Lake `2 × 2 × 2` factorial audit ([`results/v027_outrider_bh_by.md`](v027_outrider_bh_by.md), `seed = 202705`, `padj <= 0.05`, `|log2_fc| >= 0`):

| Cohort (`N = 100`, `BY`, shared genes, matched `q`) | Tool | Calls (`TP` / `FP`) | Rel. Diff | Jaccard | Precision / Recall / F1 | Wall (s) | Speedup | Peak RSS |
|---|---|---:|---:|---:|---|---:|---:|---:|
| B7 GRCh38 (`37,692` genes, `q = 6`) | **pulsar `outrider`** | `752` | `+0.40%` | `0.9960` | *(scratch truth purged)* | **`4.23`** | **`20.9×`** | **`1.23 GiB`** |
| B7 GRCh38 (`37,692` genes, `q = 6`) | `R OUTRIDER 1.28.1` | `749` | ref | ref | *(scratch truth purged)* | `88.27` | `1.0×` | `2.38 GiB` |
| Planted-truth NB-AE (`15,000` genes, `1,491` truth, `q = 7`) | **pulsar `outrider`** | `1,239` (`1,236` / `3`) | `-1.82%` | `0.9786` | `0.9976` / `0.8290` / `0.9055` | **`1.42`** | **`42.8×`** | — |
| Planted-truth NB-AE (`15,000` genes, `1,491` truth, `q = 7`) | `R OUTRIDER 1.28.1` | `1,262` (`1,259` / `3`) | ref | ref | `0.9976` / `0.8444` / `0.9146` | `60.74` | `1.0×` | — |

On `native + auto` (`55,941` genes on B7 `N = 100`), pulsar ran **`61.0×` faster** (`7.84 s` vs `477.93 s`, `752` vs `733` calls, Jaccard `0.9261`).

### 2.2 `--panel` Proband Protection (`MANY_OUTLIERS_KEPT`, Cascade Lake `16T`)

Deterministic `N = 100` NB-latent-factor cohort (`15,000` expressed + `5,000` low-count genes, `q_true = 6`, `seed = 202801`, `BY`, `padj <= 0.05`) with **`150` planted expression outliers in `PROBAND_01`** (exceeding the aberrant-sample threshold `ceil(0.005 * 15,000) = 75`) plus `1,473` background outliers (`freq = 1e-3`) across `CTRL_01..CTRL_99`:

| Arm (`q = 6`, `BY`) | `PROBAND_01` QC Status | `PROBAND_01` Calls (`TP` / `FP`) | `PROBAND_01` P / R / F1 | Controls (`99` samples) P / R / F1 | Wall (s) |
|---|---|---:|---|---|---:|
| `pulsar outrider` (no `--panel`) | `MANY_OUTLIERS` (`removed`) | `0` (`0` / `0`) | `0.0000` / `0.0000` / `0.0000` | `0.9983` / `0.8147` / `0.8972` (`1,200` / `2`) | `3.60` |
| **`pulsar outrider --panel`** | **`MANY_OUTLIERS_KEPT` (`kept`)** | **`143` (`141` / `2`)** | **`0.9860` / `0.9400` / `0.9625`** | *(panel background only)* | **`3.55`** |
| `R OUTRIDER 1.28.1` | *(no sample drop)* | `139` (`139` / `0`) | `1.0000` / `0.9267` / `0.9619` | `0.9975` / `0.8187` / `0.8993` (`1,206` / `3`) | `28.62` |

- **Key finding:** Without `--panel`, pulsar's QC drops `PROBAND_01` as a failed sample (`MANY_OUTLIERS`, `0%` recall). With `--panel`, pulsar excludes `PROBAND_01` from the autoencoder refit and scores it out-of-sample (`MANY_OUTLIERS_KEPT`), recovering **`141 / 150` (`94.0%`)** of planted proband outliers at `0.9860` precision (`F1 = 0.9625`, matching `R OUTRIDER 1.28.1`'s `0.9619` at **`8.1×`** lower wall time).
- **Caveat on unconstrained `auto q`:** When `--latent-q` is left automatic on this cohort with `150` concentrated proband outliers, Gavish-Donoho selected `q = 7 > q_true = 6`, absorbing the proband signal into the extra latent factor (`0` proband calls). Supplying a matched `--latent-q` or ensuring the reference panel bounds latent dimensionality prevents absorption.

```bash
# Reproducible Cascade Lake invocation (seed = 202801, 16T)
Rscript results/raw/v028_capability_benchmarks/scripts/outrider_panel_bench.R \
  pulsar results/raw/v028_capability_benchmarks/out/outrider_panel 16
```

---

## 3. Splicing Outliers (`pulsar splice-screen` vs `Bioconductor FRASER 2.6.1`)

`Outrigger` is not installed on the cluster; head-to-head splicing outlier validation was run against **`Bioconductor FRASER 2.6.1`** (Intron-Jaccard `jaccard` metric).

### 3.1 Head-to-Head `N = 100` Cohort: High-Coverage, Complete-IR (`k = 0`), and `--gene-panel` (`k = 8..18`)

Deterministic `N = 100` Beta-Binomial latent-factor cohort (`2,000` junctions = `1,800` high-coverage + `200` low-coverage `panel.bed` targets with max cohort split `k ∈ [8, 18]`, `q_true = 4`, `rho = 0.005`, `seed = 202802`, `padj <= 0.05`, `|delta_jaccard| >= 0.2`, Cascade Lake `16T`):
- **Planted truth:** `100` high-coverage splicing outliers + `10` complete intron-retention (`k = 0`, `u_d/u_a >= 30`) outliers + `10` low-coverage (`k = 8..18`) panel outliers.

| Tool / Mode (`16T` Cascade Lake) | Wall (s) | Speedup vs `FRASER` | High-Cov (`n = 100`) Recall | Complete-IR `k = 0` (`n = 10`) Recall | Combined (`n = 110`) P / R / F1 | Low-Cov `k = 8..18` Panel (`n = 10`) P / R / F1 |
|---|---:|---:|---:|---:|---|---|
| **`pulsar splice-screen --null bb-ae`** | **`0.98`** | **`216.7×`** | **`1.000` (`100/100`)** | **`1.000` (`10/10`)** | **`1.000` / `1.000` / `1.000`** (`110` / `0`) | `—` / `0.000` / `0.000` (filtered `k < 20`) |
| **`pulsar splice-screen --gene-panel`** | **`1.76`** | **`120.2×`** | **`1.000` (`100/100`)** | **`1.000` (`10/10`)** | **`1.000` / `1.000` / `1.000`** (`main` byte-identical) | **`1.000` / `1.000` / `1.000`** (`10` / `0`) |
| `Bioconductor FRASER 2.6.1` (`jaccard`, `q = 4`) | `211.68` | `1.0×` | `1.000` (`100/100`) | `1.000` (`10/10`) | `1.000` / `1.000` / `1.000` (`110` / `0`) | `—` / `0.000` / `0.000` (filtered `k < 20`) |

- **Exact parity + `216.7×` speedup:** On the `110` genome-wide events (`100` high-cov + `10` complete-IR `k = 0`), `pulsar splice-screen` (auto-selected `q = 4 == q_true`) and `FRASER 2.6.1` achieved **`1.000` Jaccard call-set agreement** (`110 TP / 0 FP`), with pulsar finishing **`216.7×` faster** (`0.98 s` vs `211.68 s`).
- **`--gene-panel` low-coverage rescue:** `pulsar splice-screen --gene-panel panel.bed` recovered **`10/10` (`100%`)** of the `k = 8..18` panel outliers (`0` FP) in `<out>.panel.tsv` while keeping the main `<out>` file **`100%` byte-identical** to default.

### 3.2 End-to-End Alignment Complete-IR (`k = 0`) & Low-`k` (`k = 8..18`) (`pulsar-sim v0.2.9`)

Evaluated on `pulsar-sim v0.2.9` `presets/complete_ir_low_k.toml` (`3,600` PE reads, `seed = 42`):
- **`GENE1` intron 1 (`chr1:660-1000 +`, complete IR `psi = 1.0`):** emitted in `--out-fraser` with **`n_split = 0`**, `u_nonsplit = 872` (`u_donor = 383`, `u_acceptor = 489`), `jaccard = 0.000115`.
- **`GENE2` intron 2 (`chr1:5640-6050 -`, low-`k` IR `psi = 0.95`):** emitted with **`n_split = 14`** (within `k = 8..18`), `u_nonsplit = 558` (`u_donor = 293`, `u_acceptor = 265`), `jaccard = 0.024642`.
- **`pulsar-sim score-junction-counts`:** `17 / 17` (`100.0%`) truth junction recall, precision `0.9444` (`18` calls), split `Pearson = 0.9950` / `Spearman = 0.9859`, nonsplit **`Pearson = 1.0000` / `Spearman = 1.0000`**.

### 3.3 `SMN1`/`SMN2` Paralog Cohort & Full-Scale GRCh38 `N = 100` Cohort

- **40-sample `SMN1`/`SMN2` paralog cohort (`pulsar-sim`, `6` cases + `32` controls):** **`6/6` paralog cases ranked #1–2 (`0/32` control FPs)** on the `99.9%`-identity cohort and **`6/6` cases (`0` FPs)** on the `100%`-identity cohort ([`docs/benchmarks/current-release.md`](../docs/benchmarks/current-release.md) §4.2).
- **100-sample GRCh38 cohort (Cascade Lake `16T`):** `splice-screen` completed in **`1m12s` (`4.70 GiB` peak RSS)** (`1m22s` / `5.11 GiB` with `--gtf` gene-level aggregation, `16T == 3T` byte-identical).

---

## 4. Gene Quantification (`--out-counts`)

### 4.1 Short-Read Head-to-Head vs `STAR --quantMode GeneCounts` & `featureCounts v2.1.1`

Evaluated on `matched_40k` SR (`40,000` pairs, `seed = 42`, `pulsar-sim v0.2.9`, Cascade Lake `16T`):

| Pipeline (`16T` Cascade Lake) | Assigned Fragments (`/ 40,000`) | Recovery | `log1p` Pearson vs Truth | `log1p` Pearson vs `pulsar` | Align + Count Wall | Peak RSS |
|---|---:|---:|---:|---:|---:|---:|
| **`pulsar v0.27.0 --out-counts`** | **`39,892`** | **`99.73%`** | **`0.999999`** | `1.000000` | **`0.39 s`** | **`90.4 MiB`** |
| `STAR 2.7.11b --quantMode GeneCounts` (rev) | `38,723` | `96.81%` | `0.999994` | `0.999991` | `10.26 s` | `1.62 GiB` |
| `STAR 2.7.11b` + `featureCounts v2.1.1` (`-s 2`) | `38,723` | `96.81%` | `0.999994` | `0.999991` | `10.26 s + 0.17 s` | `1.62 GiB` |

### 4.2 Multi-Platform Cohort Accuracy & Long-Read `TPM = CPM` (`pulsar-sim v0.2.9 score-counts`)

Evaluated across `5`-sample simulated cohorts per platform (`seed = 2028`, `4` controls + `1` case):

| Platform | Samples | Mean `log1p` Pearson (`score-counts`) | Mean Spearman | Mean Fragment Recovery | `max \|TPM - CPM\|` | Normalization Behavior |
|---|---:|---:|---:|---:|---:|---|
| **`sr`** | `5` | `0.9999996` | `1.0000` | `99.72%` | `7,534.53` | Length-normalized `TPM` (fragmented SR) |
| **`hifi`** | `5` | `0.9999979` | `1.0000` | **`100.00%`** | **`0.000000`** | Exact **`TPM = CPM`** (full-length LR) |
| **`ont-drna`** | `5` | **`1.0000000`** | `1.0000` | `99.99%` | **`0.000000`** | Exact **`TPM = CPM`** (full-length LR) |
| **`ont-cdna`** | `5` | `0.9999992` | `1.0000` | `98.51%` | **`0.000000`** | Exact **`TPM = CPM`** (full-length LR) |

---

## 5. Splice Junctions (`--out-sj` vs `STAR 2.7.11b`) & Multi-Platform `matched_40k`

### 5.1 `matched_40k` (`40,000` reads/pairs per platform, `seed = 42`, `pulsar-sim v0.2.9`)

| Platform & Tool | `mapping_f1` | `junction_f1_0bp` | `read_jx_rec_0bp` | `snp_f1` | `indel_f1` | `mec_switch_err` | `asj_f1` |
|---|---:|---:|---:|---:|---:|---:|---:|
| **`sr` — pulsar `v0.27.0`** | **`0.9983`** | `0.8944` | **`0.9904`** | `0.8163` | `0.9333` | `0.0203` | `0.7024` |
| `sr` — `STAR 2.7.11b` (align only) | `0.9916` | **`0.9205`** | `0.9659` | — | *(CIGAR `0.8761`)* | `0.0032` | `0.7358` |
| **`ont-drna` — pulsar `v0.27.0`** | `0.9981` | **`0.8176`** | — | `0.5556` | `0.6667` | **`0.0025`** | **`0.9231`** |
| **`hifi` — pulsar `v0.27.0`** | `0.9977` | `0.6933` | — | `0.7727` | `0.8000` | `0.0103` | **`0.9779`** |
| **`ont-cdna` — pulsar `v0.27.0`** | `0.9721` | `0.5342` | — | `0.5500` | `0.4000` | `0.0249` | `0.8530` |

### 5.2 Real Human `GIAB HG002` `107.4M` PE `--out-sj` vs `STAR 2.7.11b` (Cascade Lake `16T`)

Verified in [`results/v027_cluster_sr_validation.md`](v027_cluster_sr_validation.md):
- **`100%` motif and annotation agreement** (`286,620 / 286,620` shared junctions)
- Unique-read count **Spearman `0.9881`** (`>= 0.98` gate PASS)
- **`99.94%` strand agreement** (`176 / 286,620` non-canonical/`AT-AC` strand diffs); `STAR --sjdbFileChrStartEnd` ingest and `1T == 4T` determinism PASS.

---

## 6. Gene Fusions, ASJ/ASE, and Variant/Phasing Summary

- **Gene fusions (`--out-fusions`, default `min_reads = 2`):**
  - Paralog-adjacent stress scenario: **`1.00` precision, `1.00` recall** (`1/1` call; shifted shadow duplicates collapsed).
  - B7 multi-platform cohort ([`results/v022_fusion_precision.md`](v022_fusion_precision.md)): SR recall **`0.944`** / precision **`0.140`** (`9.0` calls/sample vs `Arriba` recall `1.00` / precision `0.106` / `14.6` calls/sample); ONT cDNA recall `1.00` / prec `0.164`; ONT dRNA recall `1.00` / prec `0.305`; HiFi recall `1.00` / prec `0.375`.
- **Allele-specific splicing & expression (`--out-asj`, ASE):**
  - `matched_40k` ASJ F1: HiFi **`0.978`**, ONT dRNA **`0.923`**, ONT cDNA **`0.853`**.
  - `20%`-imbalanced ASE stress cohort: power **`4/4`** (`0/16` null FPs).
  - B7 `N = 100` SR cohort ([`results/v0.23_ase.md`](v0.23_ase.md)): panel ASE precision **`0.844`** (monoallelic recall `0.917`, AI `0.750`, PTC `0.583`) vs `GATK ASEReadCounter` precision `0.573` (mono `0.917`, AI `0.917`, PTC `0.583`); VCF-free `--ase-from-calls` precision **`0.800`** after APOBEC1 `WCA` filtering.
- **Variant calling & phasing (`GIAB HG002` full depth, Cascade Lake `16T`):**
  - PacBio Kinnex (`5.00M`): `DP >= 15` SNP F1 **`0.904`** (prec `96.6%`) vs `minimap2 + bcftools` `0.871` (`79.7%`); phasing switch error **`0.03%`** (`8/24,168`) vs `whatshap` `1.74%` (`657/37,676`).
  - Illumina PE (`107.4M`): `DP >= 8` SNP F1 **`0.621`** vs `STAR + bcftools` `0.607`; all-in-one wall **`17m30s`** (`11.0 GiB` RSS) vs `114m40s` (`31.8 GiB` RSS).
  - ONT dRNA (`7.01M`): `minimap2 + bcftools` leads on SNP F1 (`0.404` vs `0.268` at `DP >= 15`); pulsar cuts `DP >= 4` false indels by **`85.3%`** (`314` vs `2,136`) with `0.36%` switch error (`1/275`).

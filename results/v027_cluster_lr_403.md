# pulsar `v0.27` Cascade Lake Long-Read (`P3.2`) & `#403` Cluster Validation Report

> **Correction (2027-01-01):** the full-depth "HG002" ONT direct RNA file on this page (GM24385) holds HG004 reads, so its accuracy scores used the wrong truth. See [`giab_ont_labels.md`](giab_ont_labels.md); the numbers below are unchanged.

- **Evaluated Commit (`v0.27`):** `de904e708649d1dbd6be3725ae9a046e9b07b4c3` (`de904e7`)
- **Baseline Commit (`v0.26.0`):** `0370efd3f1bb7ca2b1f8a0fd9a39ba8b6027e54e` (`0370efd`; binary built from `65784e32ee86a82ec07c360e332262dc5dcb7c3d` which has zero `crates/` diff vs `0370efd`, plus Arm 1 built directly from `git archive 0370efd`)
- **Cluster Hardware:** Intel Xeon Cascade Lake HPC compute nodes (`-C cascadelake`, Slurm `short` partition, `16` threads unless noted)
- **Fixed Seed:** `42` (`--seed 42` for all alignments and base-shuffled-QUAL permutation)
- **Raw Artifacts (gitignored):** `results/raw/v027_cluster_lr/`
  - `hg001_gate_summary.json`
  - `hg002_drna_7m_v026_eval.json`
  - `hg002_drna_7m_v027_eval.json`
  - `hg002_kinnex_5m_v027_eval.json`
  - `sgnex_summary.json`
  - `ont_hp_error_table.json`
  - `lock_stress.json`
  - `compute_df.txt`

---

## Executive Gate Summary

| # | Gate | Slurm Job(s) | Measured Result (`de904e7`) | Gate Threshold | Verdict |
|---|---|---|---|---|---|
| **1** | **P3.2 (`#420`) Held-Out HG001 dRNA `150k` (`DP >= 4`, frozen)** | `32954110` | SNP Prec `0.6530` (`>= 0.60`), **SNP TP `207` (`< 226`, `-19`)**, Indel FP `86` (`<= 95`); **`+3.36 pp` vs best no-QUAL Arm 3 (`0.6194`, `< +5.00 pp`)**, `+16.51 pp` vs base-shuffled-QUAL (`0.4879`, `>= +5.00 pp`) | Prec `>= 0.60`, TP `>= 226`, Indel FP `<= 95`, `>= +5 pp` over **BOTH** best no-QUAL arm AND shuffled-QUAL | **FAIL (REVERT P3.2)** |
| **2A** | **P3.2 HG002 Kinnex `5.00M` non-regression** | `32954021` | `DP >= 15` SNP F1 `0.9035` (identical to `v0.26.0` `0.9035`, `100k` VCF/ASJ byte-identical, but `0.9035 < 0.904`); `whatshap` switch error **`0.0413%`** (`10 / 24,211`, `wh_switch_err = 0.0004`, vs `v0.26.0` `8 / 24,168 = 0.0331%`) | `DP >= 15` SNP F1 `>= 0.904`, switch error `<= 0.03%` | **FAIL** *(strict threshold miss: F1 `0.9035 < 0.904` [non-regression vs `v0.26.0`], switch err `0.0413% > 0.03%`)* |
| **2B** | **P3.2 HG002 dRNA `7.01M` with `--out-fusions`** | `32954020`, `32954023` | `DP >= 15` SNP F1 **`0.2826`** (`+0.0195` vs `v0.26.0` `0.2631`, `< 0.35`); Indel FP `323` at `DP >= 4` / `70` at `DP >= 15` (`<= 350`); Peak RSS `12.11 GiB` (`12,700,996 kB <= 13.0 GiB`); Wall `10:09.50` vs `9:36.60` (**`+5.71% > +5.0%`**, user CPU `+0.40%` on shared node); `16T == 3T` byte-identical on full `7.01M` (`p.vcf`, `asj.tsv`, `fusions.tsv`) and `100k` (+ BAM) | `DP >= 15` F1 `>= 0.35`, Indel FP `<= 350`, RSS `<= 13.0 GiB`, wall `<= +5%`, `16T == 3T` | **FAIL** *(F1 `0.2826 < 0.35`, wall `+5.71% > +5%`; Indel FP, RSS, and `16T == 3T` PASS)* |
| **3** | **Second Real Dataset (`SG-NEx`)** | `32954111` | `K562_directRNA_replicate6`, `K562_directcDNA_replicate4`, `MCF7_directRNA_replicate4` (`chr22` subsets) run cleanly (`v0.26.0` vs `v0.27`); `Hct116` not staged on cluster | Report metrics if staged | **PASS (REPORTED)** *(`Hct116` unavailable)* |
| **4A** | **`#403` Empirical ONT per-HP-length error table** | `32954317` | Full `HP=1..7, HP>=8` substitution, deletion, insertion, and 4-bin QUAL table across `1,841,516` primary `MAPQ >= 15` reads (`1,360,703,994` aligned bases) on `HG002` dRNA `7.01M` | Empirical ONT per-HP-length table | **PASS** |
| **4B** | **`#403` Non-CephFS NFS lock stress test** | `32954186` | Compute nodes mount only `ceph`, local `xfs`, `vfat`, and `tmpfs` (zero NFS mounts). Supplementary 16-worker × 50-iter (`800` ops) `flock` + atomic-rename stress passed (`0` errors) on CephFS (`4.642 s`) and local XFS `/tmp` (`0.231 s`) | Run on non-CephFS NFS if available, else document mount types | **N/A (NO NFS MOUNT — DOCUMENTED)** |

> [!CAUTION]
> **Explicit Ship/No-Ship Verdict for P3.2 (`#420` 2-bit QUAL):** **FAIL (REVERT P3.2)**. On the held-out `HG001/NA12878` dRNA `150k` gate (`DP >= 4`, frozen parameters), `v0.27` (`de904e7`) misses **both** `SNP TP >= 226` (`207 < 226`, `-19` TPs) and `>= +5 pp` precision over the best no-QUAL ablation arm (`0.6530` vs Arm 3 `0.6194` = `+3.36 pp < +5.00 pp`). On full `HG002` dRNA `7.01M`, `DP >= 15` SNP F1 reaches `0.2826 < 0.35`. While 2-bit QUAL clearly outperforms base-shuffled QUAL (`+16.51 pp`) and `v0.26.0` baseline (`+24.94 pp` on HG001, `+7.59 pp` on HG002 7.01M), it fails the pre-registered release gate and must be reverted before tagging `v0.27.0`.

---

## 1. Gate 1 — P3.2 (`#420`) Held-Out `HG001/NA12878` dRNA `150k` Gate (`DP >= 4`)

- **Slurm Jobs:** Build `32953852` (`de904e7`, Cascade Lake HPC node, `01:55`), Arm 1 build `32954109` (`0370efd` + `anchor_gq=55` on `OntDrna`, Cascade Lake HPC node, `01:39`), 6-arm evaluation `32954110` (Cascade Lake HPC node).
- **Dataset:** `NA12878_HG001_ONT_dRNA_150k.fastq.gz` aligned to `GRCh38.fa` + `gencode.v46.gtf` (`grch38_gencode_v46.pidx`), scored against `HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz` & `HG001_GRCh38_1_22_v4.2.1_benchmark.bed` via `hap.py`.
- **Callable Denominator Stability:** All 6 arms share identical callable high-confidence bases (`DP >= 4`: `3,903,941 bp`; `DP >= 8`: `1,594,563 bp`; `DP >= 15`: `701,882 bp`), confirming zero denominator drift.
- **Raw JSON:** `results/raw/v027_cluster_lr/hg001_gate_summary.json`

### 1.1 6-Arm Comparison at `DP >= 4` (Primary Gate) and `DP >= 8` / `DP >= 15`

| Arm | `DP>=4` SNP TP | `DP>=4` SNP FP | `DP>=4` SNP Prec | `DP>=4` SNP F1 | `DP>=4` Indel FP | `DP>=8` SNP TP / FP (Prec) | `DP>=15` SNP TP / FP (Prec / F1) | Wall (`16T`) | MaxRSS (`GiB`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `v026_baseline` (`65784e3`/`0370efd`) | `226` | `334` | `0.4036` | `0.1342` | `86` | `220 / 297` (`0.4255`) | `176 / 174` (`0.5029` / `0.3072`) | `0:38.69` | `7.92` |
| `v026_arm1` (`anchor_gq=55`) | `204` | `158` | `0.5635` | `0.1287` | `85` | `201 / 153` (`0.5678`) | `173 / 125` (`0.5805` / `0.3163`) | `0:34.93` | `7.91` |
| `v026_arm2` (`cigar_fallback=false`) | `203` | `300` | `0.4036` | `0.1226` | `86` | `197 / 286` (`0.4079`) | `172 / 162` (`0.5150` / `0.3044`) | `0:33.91` | `7.91` |
| **`v026_arm3`** (`arm1+arm2`, **best no-QUAL**) | `179` | `110` | **`0.6194`** | `0.1156` | `86` | `179 / 108` (`0.6237`) | `163 / 93` (`0.6367` / `0.3099`) | `0:34.86` | `7.89` |
| `v027_shuffled` (base-shuffled-QUAL, `seed=42`) | `201` | `211` | `0.4879` | `0.1248` | `86` | `197 / 195` (`0.5026`) | `164 / 136` (`0.5467` / `0.2993`) | `0:39.53` | `7.95` |
| **`v027_p32`** (`de904e7`, frozen 2-bit QUAL) | **`207`** | **`110`** | **`0.6530`** | **`0.1324`** | **`86`** | `202 / 105` (`0.6580`) | `171 / 88` (`0.6602` / `0.3242`) | `0:39.31` | `7.90` |

### 1.2 Sub-Gate Breakdown (`DP >= 4`)

- `SNP precision >= 0.60`: `0.6530 >= 0.60` → **PASS**
- `SNP TP >= 226`: `207 < 226` (`-19` TPs, `-8.41%`) → **FAIL**
- `indel FP <= 95`: `86 <= 95` (`indel TP = 0` across all arms) → **PASS**
- `>= +5 pp` precision over best no-QUAL arm (`v026_arm3`, `0.6194`): `0.6530 - 0.6194 = +3.36 pp` (`< +5.00 pp`) → **FAIL**
- `>= +5 pp` precision over base-shuffled-QUAL (`0.4879`): `0.6530 - 0.4879 = +16.51 pp` (`>= +5.00 pp`) → **PASS**
- **Overall Gate 1 Verdict:** **FAIL (REVERT P3.2)**

### Reproducible Command
```sh
pulsar align --preset ont-drna --seed 42 --threads 16 \
  --fasta "$REF/GRCh38.fa" --gtf "$REF/gencode.v46.gtf" --index "$IDX/grch38_gencode_v46.pidx" \
  --long "$DATA/NA12878_HG001_ONT_dRNA_150k.fastq.gz" \
  -o "$OUT/x.bam" --write-bai --out-phased-vcf "$OUT/p.vcf" --out-asj "$OUT/asj.tsv"
```

---

## 2. Gate 2 — `HG002` Non-Regression & Resource Gates

### 2.1 Gate 2A: `HG002` Kinnex `5.00M` (`--preset hifi`, Job `32954021`, Cascade Lake HPC node)

- **Raw JSON:** `results/raw/v027_cluster_lr/hg002_kinnex_5m_v027_eval.json`
- **Kinnex `100k` byte-identity (`v0.26.0` vs `v0.27`):** `p.vcf` **PASS (byte-identical)**; `asj.tsv` **PASS (byte-identical)**.
- **Full `5.00M` Kinnex (`16T`, `seed = 42`):**
  - Wall: `11:37.19` (`697.19 s`; `v0.26.0` `3accdab`: `11:13.87`); User CPU: `8,610.67 s` (`v0.26.0`: `8,628.48 s`, `-0.21%`); Peak RSS: `12,438,048 kB` (`11.86 GiB`, `v0.26.0`: `11.87 GiB`).

| Depth Stratum | Callable HC bp | SNP TP / FP / FN | SNP Prec / Rec / F1 | Indel TP / FP / FN | Indel Prec / Rec / F1 |
|---|---:|---:|---:|---:|---:|
| `DP >= 4` | `171,878,119` | `100,979 / 8,392 / 67,809` | `0.9233 / 0.5983 / 0.7261` | `8,223 / 2,884 / 21,011` | `0.7405 / 0.2813 / 0.4077` |
| `DP >= 8` | `97,425,950` | `74,513 / 4,757 / 17,111` | `0.9400 / 0.8132 / 0.8720` | `6,291 / 2,208 / 8,961` | `0.7404 / 0.4125 / 0.5298` |
| **`DP >= 15`** | `54,658,812` | `41,568 / 1,455 / 7,425` | `0.9662 / 0.8484 /` **`0.9035`** | `3,628 / 1,023 / 4,161` | `0.7801 / 0.4658 / 0.5833` |

- **Phasing (`whatshap compare`):** `24,211` phased pairs, **`10` switch errors**, **`wh_switch_err = 0.0004` (`0.0413%`)**, Hamming rate `0.0002` (vs `v0.26.0` `3accdab`: `8 / 24,168 = 0.0331%`, `wh_switch_err = 0.0003`; SNP TP/FP/FN at `DP >= 15` are `100%` identical `41,568 / 1,455 / 7,425`, while indel TP/FP changed `+7 / +4`).
- **Gate 2A Verdict:** **FAIL** on strict numeric thresholds (`DP >= 15` SNP F1 `0.9035 < 0.904` [exact non-regression vs `v0.26.0` `0.9035`]; switch error `0.0413% > 0.03%`).

### 2.2 Gate 2B: `HG002` dRNA `7.01M` with `--out-fusions` (`--preset ont-drna`, Jobs `32954020` & `32954023`, Cascade Lake HPC node)

- **Raw JSONs:** `results/raw/v027_cluster_lr/hg002_drna_7m_v026_eval.json`, `results/raw/v027_cluster_lr/hg002_drna_7m_v027_eval.json`
- Both `v0.26.0` (`65784e3`) and `v0.27` (`de904e7`) were executed back-to-back on the same Cascade Lake HPC node with identical flags (`--preset ont-drna --seed 42 --threads 16 --out-phased-vcf --out-asj --out-fusions`).

| Metric (`HG002` dRNA `7.01M` + `--out-fusions`) | `v0.26.0` (`65784e3`) | `v0.27` (`de904e7`) | Delta / Gate | Status |
|---|---:|---:|---|---|
| Primary mapped (`7,013,649` total) | `2,533,886` (`36.13%`) | `2,533,886` (`36.13%`) | `0` | — |
| `DP >= 4` SNP TP / FP (Prec / F1) | `2,046 / 4,291` (`0.3229 / 0.1670`) | `2,038 / 2,517` (`0.4474 / 0.1793`) | `+12.45 pp` Prec, `-1,774` FP | — |
| `DP >= 8` SNP TP / FP (Prec / F1) | `2,010 / 3,992` (`0.3349 / 0.2183`) | `2,006 / 2,453` (`0.4499 / 0.2378`) | `+11.50 pp` Prec, `-1,539` FP | — |
| **`DP >= 15` SNP TP / FP (Prec / F1)** | `1,726 / 2,924` (`0.3712 / 0.2631`) | **`1,750 / 2,164`** (`0.4471 /` **`0.2826`**) | **`0.2826 < 0.35`** | **FAIL** |
| **`DP >= 4` / `DP >= 15` Indel FP** | `323` / `72` | **`323` / `70`** | `<= 350` | **PASS** |
| `whatshap` switch error (`switches / pairs`) | `0.0036` (`1 / 276`) | `0.0034` (`1 / 296`) | `-0.0002` (`+20` pairs) | — |
| `fusions.tsv` lines (incl. header) | `17` | `17` | `0` | — |
| **Peak RSS (`MaxRSS`)** | `12,697,868 kB` (`12.11 GiB`) | **`12,700,996 kB` (`12.11 GiB`)** | `+3.1 MiB` (`<= 13.0 GiB`) | **PASS** |
| **Wall clock (`16T`)** | `9:36.60` (`576.60 s`) | **`10:09.50` (`609.50 s`)** | **`+5.71%` (`> +5.0%`)** *(user CPU `6,070.20` vs `6,045.84 s` = `+0.40%`; Cascade Lake HPC node shared with `32954023`)* | **FAIL** |
| **`16T == 3T` Determinism (full `7.01M`)** | — | `p.vcf` `1ca91069a121a7ae55ffe4fa1342b7cc`, `asj.tsv` `e70e81845fefbfd4f0da743ac7d28340`, `fusions.tsv` `eab681c9c35578ca7ac06b6261ba3d69` | `100%` byte-identical (`32954020` vs `32954023`, `3T` wall `31:05.22`, RSS `12.04 GiB`) | **PASS** |
| **`16T == 3T` Determinism (`100k` + BAM)** | — | `p.vcf`, `asj.tsv`, `fusions.tsv`, BAM records `89313ea6931cac5007947df76ae0e974` | `100%` byte-identical (`32954020`) | **PASS** |

- **Overall Gate 2B Verdict:** **FAIL** (`DP >= 15` SNP F1 `0.2826 < 0.35`, wall `+5.71% > +5%`; Indel FP `323 <= 350`, RSS `12.11 GiB <= 13.0 GiB`, and full-7.01M `16T == 3T` PASS).

---

## 3. Gate 3 — Second Real Dataset: `SG-NEx` (`K562` & `MCF7`)

- **Slurm Job:** `32954111` (Cascade Lake HPC node, `--seed 42 --threads 16`, aligned to `GRCh38` + `GENCODE v46` `grch38_gencode_v46.pidx`).
- **Staged Coverage:** `SG-NEx` `chr22` subsets `K562_directRNA_replicate6`, `K562_directcDNA_replicate4`, and `MCF7_directRNA_replicate4` are staged under `$PULSAR_DATA/raw/nanoseq/`. `Hct116` is **not staged** on the cluster.
- **Raw JSON:** `results/raw/v027_cluster_lr/sgnex_summary.json`

| Sample (Preset) | Build | Primary Mapped / Total | PASS SNP | PASS Indel | Phased PASS (PS) | `RNA_EDIT` | ASJ Rows | Wall (`16T`) | MaxRSS (`GiB`) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `K562_directRNA_replicate6` (`ont-drna`) | `v0.26.0` (`65784e3`) | `559 / 567` | `2` | `1` | `2` (`1`) | `27` | `8` | `0:08.12` | `7.84` |
| `K562_directRNA_replicate6` (`ont-drna`) | `v0.27` (`de904e7`) | `559 / 567` | `3` | `0` | `2` (`1`) | `10` | `8` | `0:08.01` | `7.76` |
| `K562_directcDNA_replicate4` (`ont-cdna`) | `v0.26.0` (`65784e3`) | `1,009 / 1,015` | `15` | `5` | `9` (`3`) | `23` | `27` | `0:08.23` | `7.74` |
| `K562_directcDNA_replicate4` (`ont-cdna`) | `v0.27` (`de904e7`) | `1,009 / 1,015` | `15` | `5` | `9` (`3`) | `23` | `27` | `0:08.17` | `7.80` |
| `MCF7_directRNA_replicate4` (`ont-drna`) | `v0.26.0` (`65784e3`) | `110 / 110` | `11` | `0` | `10` (`2`) | `12` | `15` | `0:08.00` | `7.74` |
| `MCF7_directRNA_replicate4` (`ont-drna`) | `v0.27` (`de904e7`) | `110 / 110` | `1` | `0` | `0` (`0`) | `7` | `0` | `0:07.93` | `7.81` |

`K562_directcDNA_replicate4` (`ont-cdna`) is 100% invariant between `v0.26.0` and `v0.27`, confirming P3.2 is strictly scoped to `ont-drna`. On the low-depth 110-read `MCF7_directRNA_replicate4` subset, P3.2 down-weights low-QUAL bases and drops `10 -> 0` phased calls.

---

## 4. Gate 4 — `#403` Release Validation

### 4.1 Empirical ONT Per-HP-Length Error Table (`L = 1..7, >= 8`)

- **Slurm Job:** `32954317` (Cascade Lake HPC node, `04:51` wall, 16-way per-chromosome multiprocessing over `chr1..chr22`).
- **Scope:** `1,841,516` primary `MAPQ >= 15` alignments (`1,360,703,994` aligned ACGT bases) from `HG002` ONT direct RNA `7.01M` (`SQK-RNA002`) inside `HG002_GRCh38_v4.2.1_benchmark.bed`, excluding all GIAB PASS truth SNPs and `±2 bp` around truth indels. Reference homopolymer length `L` is the contiguous run length at the genomic position (`max(hp[pos-1], hp[pos])` for insertions).
- **Raw JSON:** `results/raw/v027_cluster_lr/ont_hp_error_table.json`

| HP Length | Aligned Bases | Subst Rate | Del Rate | Ins Rate | Total Indel Rate | Subst `Q < 10` | Subst `Q 10–14` | Subst `Q 15–19` | Subst `Q >= 20` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `HP = 1` | `695,477,934` | `3.068%` | `2.594%` | `1.297%` | `3.892%` | `10.422%` | `3.157%` | `1.030%` | `0.284%` |
| `HP = 2` | `389,673,354` | `2.818%` | `2.204%` | `2.505%` | `4.709%` | `11.623%` | `2.635%` | `0.845%` | `0.253%` |
| `HP = 3` | `164,504,824` | `2.999%` | `3.475%` | `2.886%` | `6.361%` | `13.463%` | `2.705%` | `0.932%` | `0.328%` |
| `HP = 4` | `69,986,231` | `3.359%` | `6.955%` | `2.834%` | `9.789%` | `16.473%` | `3.324%` | `1.335%` | `0.498%` |
| `HP = 5` | `26,702,574` | `3.814%` | `9.672%` | `2.117%` | `11.789%` | `18.704%` | `3.889%` | `1.729%` | `0.650%` |
| `HP = 6` | `7,891,435` | `4.430%` | `11.526%` | `2.200%` | `13.727%` | `19.496%` | `3.991%` | `2.064%` | `0.878%` |
| `HP = 7` | `3,485,878` | `4.172%` | `11.088%` | `1.666%` | `12.754%` | `18.794%` | `3.846%` | `2.090%` | `1.028%` |
| `HP >= 8` | `2,981,764` | `3.771%` | `8.122%` | `1.201%` | `9.322%` | `15.376%` | `2.986%` | `1.857%` | `0.945%` |

Deletion rate rises monotonically from `2.20%` (`HP=2`) to **`11.53%`** (`HP=6`, `5.2×`), and total indel rate peaks at **`13.73%`** at `HP=6`. Across every HP length `1..=8+`, 4-bin QUAL remains strictly monotone (`16×–46×` ratio `Q < 10 / Q >= 20`).

### 4.2 Non-CephFS NFS Lock Stress Check

- **Slurm Job:** `32954186` (Cascade Lake HPC node)
- **Raw Artifacts:** `results/raw/v027_cluster_lr/compute_df.txt`, `results/raw/v027_cluster_lr/lock_stress.json`
- **Cluster Filesystem Inventory (`df -hT` / `/proc/mounts` on Cascade Lake HPC node):**
  - Shared storage: `ceph` only (two CephFS namespaces, `14 PiB` and `1.9 PiB`).
  - Local node storage: `xfs` (`/` `446 GiB`), `vfat` (`/boot/efi`), `tmpfs` (`/dev/shm` `189 GiB`, `/run` `76 GiB`).
  - **Non-CephFS NFS/Lustre/GPFS/BeeGFS mounts:** **None present** (`grep -E "nfs|lustre|gpfs|beegfs" /proc/mounts` returned empty).
- **Supplementary Concurrent Lock + Atomic-Rename Stress (`16` workers × `50` iterations = `800` `flock` + `fsync` + `os.replace` ops):**
  - `cephfs`: `800 / 800` ops PASS, **`0` errors**, `4.642 s` wall.
  - `local_xfs_tmp`: `800 / 800` ops PASS, **`0` errors**, `0.231 s` wall.
- **Verdict:** **N/A (no non-CephFS NFS mount available on this cluster; mount inventory documented and CephFS/XFS stress passed with 0 errors)**.

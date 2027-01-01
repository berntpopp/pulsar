# `v0.27` Wave 0 (`P0.6`) — HG002 dRNA 4-Arm No-QUAL Ablation & Offline QUAL Informativeness

> **Correction (2027-01-01):** one of the three pooled "HG002" ONT direct RNA files on this page (GM24385) holds HG004 reads, so the accuracy scores mix mother and son. See [`giab_ont_labels.md`](giab_ont_labels.md); the numbers below are unchanged.

**Gate verdict for Wave 3 `P3.2` (`#420` 2-bit QUAL): `GO`**

- **Decisive GO basis (offline QUAL signal beyond HP + DRACH/GUUC context):** Across `13,424,378` aligned primary bases (`MAPQ >= 15`) at GIAB HG002 truth-homozygous reference (`0/0`) sites, 4-bin (`2-bit`) QUAL explains **`17.75%`** of error entropy *conditioned on* `(HP, DRACH/GUUC)` ($I(\text{err}; Q \mid \text{HP}, \text{mod}) = 0.03544$ bits), which is **`167×`** the signal of `(HP, DRACH/GUUC)` context alone ($I(\text{err}; \text{HP}, \text{mod}) = 0.000213$ bits, `0.11%`). Every `(HP, mod)` stratum exhibits strictly monotone mismatch rates across `Q<10 > Q10-14 > Q15-19 > Q>=20` with a **`15.9×–37.0×`** dynamic range. Directly on baseline PASS calls, **`6/9` (`66.7%`)** of high-confidence het FPs have `mean_alt_Q <= 10.0` (`50%–100%` of ALT reads at `Q < 10`) and lie outside `DRACH`/`GUUC`.
- **No-QUAL ablation summary & small-N scope caveat:** The 5-arm VCF table below is evaluated on the local `75k`-read Mason 2023 `SQK-RNA002` HG002 dRNA subset (`41 TP / 12 FP` at `DP >= 4`, small N). On this subset, **Arm 3** (`anchor_gq=55` + `cigar_pileup_fallback=false`) has the highest raw `DP >= 4` precision (`0.8158`, `31 TP / 7 FP`, F1 `0.0892`), while **Baseline** (tied with **Arm 4**) has the highest `DP >= 4` F1 (`0.1155`, `41 TP / 12 FP`, precision `0.7736`; `DP >= 15` F1 `0.4630`). Per `docs/IDEAS_AND_NEXT_STEPS_v0.27.md` §2 I7, Wave 3 `P3.2` must beat **every** no-QUAL arm (including Arm 3 as evaluated on held-out HG001 dRNA 150k, plus the base-shuffled-QUAL control) by **`>= +5 pp`** precision while satisfying `SNP precision >= 0.60`, `SNP TP >= 226`, and `indel FP <= 95`.

---

## 1. Experimental Setup & Reproducible Commands

- **Baseline commit:** `0370efd3f1bb7ca2b1f8a0fd9a39ba8b6027e54e` (`v0.26.0` + repo URL chore).
- **Seed:** `42` (`--seed 42`, `--threads 16`, `--preset ont-drna`).
- **Dataset:** GIAB `HG002` ONT direct RNA (`SQK-RNA002`, Mason Lab 2023), `3 × 25,000 = 75,000` reads (`HG002_GM24385_ONT_dRNA.fastq.gz`, `HG002_GM26105_ONT_dRNA.fastq.gz`, `HG002_GM27730_ONT_dRNA.fastq.gz` from `data_manifest.toml`), aligned to `GRCh38` no-alt + `GENCODE v46` (`grch38.pidx`).
- **Truth & callable regions:** `HG002_GRCh38_v4.2.1_phased.vcf.gz` restricted to `HG002_GRCh38_v4.2.1_highconf.bed` intersected with baseline primary `MAPQ >= 15` exon-block coverage (`DP >= 4`: `576,346` bp; `DP >= 10`: `136,974` bp; `DP >= 15`: `82,173` bp).
- **Raw artifacts (gitignored):**
  - `results/raw/qual_ablation/eval_all5.json` (5-arm SNP/indel/phasing metrics & FP breakdowns)
  - `results/raw/qual_ablation/qual_offline.json` (per-Q-bin stratified mismatch tables, mutual information, and per-site TP/FP QUAL profiles)

### Exact branch-only code toggles (reverted before commit)
- **Arm 1 / Arm 3** (`crates/pulsar-core/src/phasing_mec.rs:115`):
  ```rust
  let anchor_gq = if effective_platform(cfg) == LongReadPlatform::OntDrna {
      55u8.max(cfg.min_gq)
  } else {
      30u8.max(cfg.min_gq)
  };
  ```
- **Arm 4** (`crates/pulsar-core/src/phasing_sites.rs:407`, inside `het_call`):
  ```rust
  let (gq_ref, gq_alt) = if effective_platform(cfg) == LongReadPlatform::OntDrna
      && is_drna_mod_context(&index.chroms[chrom_id as usize].ref_seq, pos_0b as usize)
      && depth > 4
  {
      let cap_alt = ((u64::from(alt_count) * 4 + u64::from(depth / 2)) / u64::from(depth)) as u32;
      let cap_alt = cap_alt.clamp(1, 3);
      (4 - cap_alt, cap_alt)
  } else {
      (ref_count, alt_count)
  };
  let gq = compute_het_gq(gq_ref, gq_alt);
  ```

### Exact alignment & evaluation commands
```sh
DATA=data/raw/h9_large
OUT=results/raw/qual_ablation
mkdir -p "$OUT"
cat "$DATA"/HG002_GM{24385,26105,27730}_ONT_dRNA.fastq.gz > "$OUT/hg002_drna_75k.fastq.gz"

# 1. Build unmodified 0370efd, index GRCh38+GENCODE v46 once, run Baseline + Arm 2
CARGO_BUILD_JOBS=8 cargo build --locked --release -p pulsar-cli
target/release/pulsar index --fasta "$DATA/GRCh38.fa" --gtf "$DATA/gencode.v46.gtf" --threads 16 -o "$OUT/grch38.pidx"
target/release/pulsar align --preset ont-drna --seed 42 --threads 16 \
  --fasta "$DATA/GRCh38.fa" --index "$OUT/grch38.pidx" --long "$OUT/hg002_drna_75k.fastq.gz" \
  --out-bam "$OUT/baseline.bam" --write-bai \
  --out-phased-vcf "$OUT/baseline.vcf" --out-asj "$OUT/baseline.asj.tsv"
target/release/pulsar align --preset ont-drna --seed 42 --threads 16 \
  --set phasing.cigar_pileup_fallback=false \
  --fasta "$DATA/GRCh38.fa" --index "$OUT/grch38.pidx" --long "$OUT/hg002_drna_75k.fastq.gz" \
  --out-phased-vcf "$OUT/arm2.vcf" --out-asj "$OUT/arm2.asj.tsv"

# 2. Apply Arm 1 toggle -> rebuild -> run arm1.vcf (default) and arm3.vcf (--set phasing.cigar_pileup_fallback=false) -> revert
# 3. Apply Arm 4 toggle -> rebuild -> run arm4.vcf -> revert (`git checkout -- crates/`)

# 4. Inline reproducible scoring & offline QUAL informativeness (requires Python 3 + pysam):
#    - Callable BEDs (DP>=4, DP>=10, DP>=15): sweep primary MAPQ>=15 exon blocks (`aln.get_blocks()`) from
#      `baseline.bam` intersected with `HG002_GRCh38_v4.2.1_highconf.bed`.
#    - Variant scoring: match normalized PASS records (`chrom, pos0, ref, alt`) in each arm VCF against
#      PASS alleles in `HG002_GRCh38_v4.2.1_phased.vcf.gz` inside each callable BED; compute switch errors
#      over adjacent phased het TP pairs sharing both query `PS` and truth `PS`.
#    - Offline QUAL stratification: walk CIGAR `M/=/X` operations on primary MAPQ>=15 reads in `baseline.bam`
#      at ACGT positions inside `HG002_GRCh38_v4.2.1_highconf.bed`, excluding all truth SNPs and +-2 bp
#      around truth indels. Stratify `(read_base != ref_base)` by:
#        * HP context: `homopolymer_flank_len(ref_seq, pos, 3)` matching `phasing_error.rs:39-60`
#          (`HP<3` when 0, `HP3-4`, `HP>=5`);
#        * mod context: `overlaps_drach(ref_seq, pos, 1)` (`[AGT][AG]AC[ACT]` / revcomp `[AGT]GT[CT][ACT]`
#          in `[pos-2..pos+4]`) and `is_guuc_motif(ref_seq, pos)` (`GTTC`/`GAAC` in `[pos-2..pos+3]`);
#        * Q-bins: 4-bin (`Q<10`, `Q10-14`, `Q15-19`, `Q>=20`) and 6-bin (`Q0-4`, `Q5-9`, `Q10-14`,
#          `Q15-19`, `Q20-24`, `Q>=25`).
#      Compute H(err), I(err; Q), I(err; ctx), and I(err; Q | ctx) = H(err | ctx) - H(err | ctx, Q) in bits.
#    - Per-site TP/FP QUAL: `pysam.AlignmentFile.pileup(truncate=True, min_mapping_quality=15,
#      min_base_quality=0, stepper="nofilter")` at every baseline PASS SNP, partitioning base QUALs by REF vs ALT.
```

---

## 2. 4-Arm No-QUAL Ablation Results (HG002 dRNA 75k `SQK-RNA002` Subset)

### Arm definitions
- **Baseline:** unmodified `0370efd` (`anchor_gq = 30`, `phasing.cigar_pileup_fallback = true`).
- **Arm 1:** `anchor_gq = 55` restored on `OntDrna` (`phasing_mec.rs:115`).
- **Arm 2:** `--set phasing.cigar_pileup_fallback=false` (existing TOML/CLI key).
- **Arm 3:** Arm 1 + Arm 2 combined.
- **Arm 4:** Correlation-capped effective depth (`n_eff = min(depth, 4)`, preserving AF) inside `het_call` (`phasing_sites.rs:407`) at `is_drna_mod_context` (`DRACH`/`GUUC`) sites on `OntDrna`, capping `GQ <= 25 < anchor_gq (30)` so two correlated modification errors cannot anchor a fake 2-SNP component on their own while still allowing a true het SNP in a DRACH motif to phase against a non-mod anchor.

### Metrics across `DP >= 4`, `DP >= 10`, and `DP >= 15` (GIAB high-confidence callable regions)

| Arm | `DP>=4` SNP TP | `DP>=4` SNP FP | `DP>=4` SNP FN | `DP>=4` Prec | `DP>=4` Rec | `DP>=4` F1 | `DP>=15` SNP TP / FP | `DP>=15` SNP F1 | `DP>=4` Indel TP / FP | Phase sets | Switch errors |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **Baseline** | **41** | **12** | **616** | **0.7736** | **0.0624** | **0.1155** | **25 / 4** | **0.4630** | 1 / 12 | 11 | 0 / 18 (0.00%) |
| **Arm 1** (`anchor_gq=55`) | 35 | 10 | 622 | 0.7778 | 0.0533 | 0.0997 | 23 / 4 | 0.4340 | 1 / 12 | 8 | 0 / 15 (0.00%) |
| **Arm 2** (`cigar_fallback=false`) | 37 | 20 | 620 | 0.6491 | 0.0563 | 0.1036 | 23 / 6 | 0.4259 | 1 / 12 | 14 | 0 / 14 (0.00%) |
| **Arm 3** (Arm 1 + Arm 2) | 31 | 7 | 626 | **0.8158** | 0.0472 | 0.0892 | 21 / 3 | 0.4078 | 1 / 12 | 6 | 0 / 12 (0.00%) |
| **Arm 4** (mod-ctx `n_eff<=4`) | **41** | **12** | **616** | **0.7736** | **0.0624** | **0.1155** | **25 / 4** | **0.4630** | 1 / 12 | 11 | 0 / 18 (0.00%) |

### High-confidence `DP >= 4` FP breakdown by arm

| Arm | Total FP | `1/1` hom-alt | `0/1` singleton | `PS` size 2 | `PS` size `>=3` | `DRACH`/`GUUC` mod | Transition | `GQ < 55` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **Baseline** | 12 | 3 | 1 | 4 | 4 | 1 (`1/1`) | 8 | 9 |
| **Arm 1** | 10 | 3 | 1 | 2 | 4 | 1 (`1/1`) | 7 | 7 |
| **Arm 2** | 20 | 2 | 1 | 4 | 13 | 3 | 14 | 18 |
| **Arm 3** | 7 | 2 | 1 | 1 | 3 | 1 (`1/1`) | 4 | 5 |
| **Arm 4** | 12 | 3 | 1 | 4 | 4 | 1 (`1/1`) | 8 | 9 |

### Observations on the 75k HG002 `SQK-RNA002` subset
1. **Small-N caveat:** Because the local HG002 dRNA dataset is a `75k`-read Mason 2023 `SQK-RNA002` subsample (`41 TP / 12 FP` at `DP >= 4`), individual arm differences represent small call counts (`±2` to `±10` calls) and should be re-evaluated alongside `P3.2` on full-depth HG002 and held-out HG001 dRNA 150k.
2. **Arm 1 (`anchor_gq = 55`)** removes 2 FPs (`12 -> 10`) while dropping 6 TPs (`41 -> 35`, `-14.6%`), yielding `+0.42 pp` precision at `DP >= 4` (`0.7778`) and lower `DP >= 15` F1 (`0.4630 -> 0.4340`).
3. **Arm 2 (`cigar_pileup_fallback = false`)** lowers both precision (`0.7736 -> 0.6491`, `-12.45 pp`, FP `12 -> 20`, with `PS >= 3` FPs rising `4 -> 13`) and TP (`41 -> 37`). Without CIGAR fallback, clean REF observations near flanking sequencing errors are lost, inflating apparent AF and allowing error sites to link into multi-SNP phase sets.
4. **Arm 3 (Arm 1 + Arm 2)** achieves the highest raw precision on this subset (`0.8158`, `+4.22 pp`) at the cost of `-10` TPs (`41 -> 31`, `-24.4%` recall, lowest `DP >= 4` F1 `0.0892` and `DP >= 15` F1 `0.4078`).
5. **Arm 4 (correlation-capped depth at `is_drna_mod_context`)** modifies `14` `RNA_EDIT` records (`694 -> 680`) and `0` PASS calls on this subset, because only `1/12` high-confidence FPs sits in `DRACH`/`GUUC` (a `1/1` hom-alt call, `chr1:96679578`), while all `9/9` high-confidence het FPs lie outside `DRACH`/`GUUC`.

---

## 3. Offline QUAL Informativeness at HG002 Truth-Homozygous Sites

Measured across all primary alignments (`MAPQ >= 15`) inside `HG002_GRCh38_v4.2.1_highconf.bed`, excluding all truth SNPs and `±2 bp` around all truth indels (`13,424,378` aligned ACGT bases, `416,827` mismatches, overall mismatch rate `3.105%`).

### 3.1 Marginal per-Q-bin mismatch rates

| 4-bin (`2-bit`) | Aligned bases | Mismatches | Mismatch rate | 6-bin | Aligned bases | Mismatches | Mismatch rate |
|---|---:|---:|---:|---|---:|---:|---:|
| `Q < 10` | 2,645,023 | 302,622 | **11.441%** | `Q 0–4` | 424,574 | 92,123 | **21.698%** |
| `Q 10–14` | 2,127,391 | 64,279 | **3.021%** | `Q 5–9` | 2,220,449 | 210,499 | **9.480%** |
| `Q 15–19` | 2,570,257 | 27,256 | **1.060%** | `Q 10–14` | 2,127,391 | 64,279 | **3.021%** |
| `Q >= 20` | 6,081,707 | 22,670 | **0.373%** | `Q 15–19` | 2,570,257 | 27,256 | **1.060%** |
| | | | **30.7× ratio** | `Q 20–24` | 3,166,923 | 14,564 | **0.460%** |
| | | | | `Q >= 25` | 2,914,784 | 8,106 | **0.278%** (`78.1×`) |

### 3.2 Stratified by homopolymer (`HP`) and `DRACH`/`GUUC` context

HP uses `phasing_error.rs::homopolymer_flank_len(ref_seq, pos, 3)`; `mod` uses `overlaps_drach || is_guuc_motif`.

| Stratum | `Q < 10` rate (`n`) | `Q 10–14` rate (`n`) | `Q 15–19` rate (`n`) | `Q >= 20` rate (`n`) | `Q<10 / Q>=20` ratio |
|---|---:|---:|---:|---:|---:|
| `HP < 3`, non-mod | 11.28% (2,073,536) | 2.92% (1,650,368) | 0.96% (1,961,942) | 0.31% (4,618,594) | **37.0×** |
| `HP < 3`, `DRACH`/`GUUC` | 10.93% (143,165) | 2.49% (134,087) | 0.88% (170,894) | 0.30% (426,307) | **36.1×** |
| `HP >= 3`, non-mod | 12.50% (400,954) | 3.77% (315,391) | 1.62% (396,795) | 0.70% (934,169) | **17.8×** |
| `HP >= 3`, `DRACH`/`GUUC` | 10.90% (27,368) | 3.22% (27,545) | 1.37% (40,626) | 0.69% (102,637) | **15.9×** |

Fine-grained (`HP<3`, `HP3-4`, `HP>=5` × `none`, `DRACH`, `GUUC`, `DRACH+GUUC`) strata are strictly monotone in every cell with `n >= 100` (ratios `12.5×` to `59.1×`; e.g., `HP>=5, none`: `15.44% -> 3.94% -> 1.97% -> 0.95%`, `16.3×`; `HP>=5, DRACH`: `14.15% -> 3.76% -> 2.05% -> 0.94%`, `15.0×`).

### 3.3 Mutual information decomposition

| Quantity | 4-bin (`2-bit`) | 6-bin |
|---|---:|---:|
| Total error entropy $H(\text{err})$ | `0.19963` bits | `0.19963` bits |
| $I(\text{err}; \text{HP}, \text{mod})$ | `0.000213` bits (`0.11%` of $H$) | `0.000213` bits (`0.11%` of $H$) |
| $I(\text{err}; Q)$ | `0.035275` bits (`17.67%` of $H$) | `0.037764` bits (`18.92%` of $H$) |
| **$I(\text{err}; Q \mid \text{HP}, \text{mod})$** | **`0.035443` bits (`17.75%` of $H$)** | **`0.037967` bits (`19.02%` of $H$)** |
| Ratio $I(\text{err}; Q \mid \text{ctx}) / I(\text{err}; \text{ctx})$ | **`166.7×`** | **`178.6×`** |

**2-bit QUAL captures `93.4%` (`0.03544 / 0.03797`) of the 6-bin conditional mutual information**, confirming that the 4-bin `Q<10 / Q10-14 / Q15-19 / Q>=20` quantization is near-lossless for error discrimination.

### 3.4 Per-site ALT vs REF QUAL on baseline high-confidence PASS calls

| Call group (`DP >= 4`, highconf) | `n` | Mean(`mean_ref_Q`) | Mean(`mean_alt_Q`) | Mean(`ALT Q < 10` frac) |
|---|---:|---:|---:|---:|
| **Baseline PASS TP SNPs** | 41 | **16.50** | **18.99** | **14.1%** |
| **Baseline PASS FP SNPs (all)** | 12 | **11.42** | **13.79** | **42.1%** |
| — FP `1/1` hom-alt (mapping/paralog) | 3 | — | 21.40 | 0.0% |
| — **FP het (`0/1`, `0|1`, `1|0`)** | **9** | **11.42** | **11.26** | **56.1%** |

Specifically, **`6/9` (`66.7%`)** of baseline het high-confidence FPs are **non-DRACH, non-GUUC** low-QUAL error sites (`5/6` also `HP = 0`) that form fake 2-SNP phase sets or singletons:
- `chr5:82276483:T:C` (`0/1`, `DP=40, GQ=99`, `refQ=7.6, altQ=9.2`, `56.5%` `Q<10`)
- `chr6:29943371:C:T` + `chr6:29945254:C:T` (`PS=29943372`, `altQ=8.5 / 9.8`, `100% / 60%` `Q<10`)
- `chr12:14942506:A:G` + `chr12:14942637:T:A` (`PS=14942507`, `altQ=5.8 / 10.0`, `100% / 50%` `Q<10`)
- `chr19:48617324:A:G` (`PS=48615358`, `altQ=7.7`, `77.8%` `Q<10`)

---

## 4. Gate Decision & Parameters for Wave 3 `P3.2`

1. **Verdict: `GO` for Wave 3 `P3.2` (`#420` 2-bit QUAL weighting).** Based on the `13.42M`-base truth-homozygous analysis, 2-bit QUAL carries decisive signal beyond `(HP, DRACH/GUUC)` context (`17.75%` vs `0.11%` of error entropy, `167×` higher MI, `15.9×–37.0×` within-stratum error separation) and directly isolates `6/9` of the baseline high-confidence het FPs.
2. **No-QUAL control gate for `P3.2` (§2 I7):** On the 75k HG002 `SQK-RNA002` subset, **Arm 3** reached the highest raw precision (`0.8158`, `31 TP / 7 FP`) and **Baseline / Arm 4** reached the highest F1 (`0.1155`, `41 TP / 12 FP`, precision `0.7736`). Per §2 I7, `P3.2` must beat **every** no-QUAL arm (including Arm 3, as evaluated on held-out HG001 dRNA 150k) **and** the base-shuffled-QUAL negative control by **`>= +5 pp`** precision while satisfying `SNP precision >= 0.60`, `SNP TP >= 226`, and `indel FP <= 95`.
3. **Empirical 2-bit `OntDrna` per-bin error rates (frozen on HG002 for `P3.2` `compute_het_gq` / `phasing_mec` weighting):**
   - Bin 0 (`Q < 10`): `e = 0.114`
   - Bin 1 (`Q 10–14`): `e = 0.030`
   - Bin 2 (`Q 15–19`): `e = 0.011`
   - Bin 3 (`Q >= 20`): `e = 0.004`

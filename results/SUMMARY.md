# pulsar — Generated Benchmark Results Summary

> Generated automatically by `python3 scripts/render_results.py` from `results/raw/*.json` and `.prov.json` (with historical `v0.12.0` rows backfilled from `results/ro-crate-metadata.json`). Never hand-edit.

## Current release (`v0.26.0`, `65784e3`) — Intel Xeon Cascade Lake Verification Summary

Full tables, comparator metrics (`STAR 2.7.11b`, `HISAT2 2.2.1`, `minimap2 2.31-r1302 + bcftools 1.21 + whatshap`, `R OUTRIDER 1.28.1`), methodological notes, and known limits are recorded in [`docs/benchmarks/current-release.md`](../docs/benchmarks/current-release.md).

| Gate / Benchmark | Commit | Verified Verdict & Key Numbers (`-C cascadelake`, 16T) |
|---|---|---|
| **CI, Golden Gate & `%zmm` Check** | `65784e3` | **PASS** — `869` passed, `0` failed, `3` ignored (29 suites, `PULSAR_REQUIRE_DATA=1`), `check.sh fmt lint loc selftest doctest docs meta` PASS, `NON_EVAL_ZMM = 0`, `63/63` golden gate PASS (`1T == 4T`, `manifest.tsv` SHA-256 `7aac74967b19...`; `0` SR keys changed and `12` LR keys refreshed in final pass) |
| **Full-Depth Real Human `GIAB HG002` & Held-Out `HG001`** | `65784e3` | **PASS (with documented recall & ONT dRNA limits)** — Kinnex `5.00M`: `11m14s` / `12.44 GiB` (`8.8×` faster vs `mm2+bcf+wh`), `DP >= 15` SNP F1 `0.904` (`96.6%` prec / `84.8%` rec), INDEL F1 `0.583`, `0.03%` switch error (`24,168` pairs, `8` sw); PE `107.4M`: `34m53s` / `12.53 GiB` (`3.3×` faster & `2.5×` less RAM vs `STAR+bcf`), `DP >= 8` SNP F1 `0.621`; ONT dRNA `7.01M`: `9m27s` / `12.53 GiB` (`4.7×` faster), `-98.5%` indel FPs (`20,839 -> 314`; scored against the wrong truth, see [`giab_ont_labels.md`](giab_ont_labels.md)); held-out `HG001` dRNA `150k`: `-97.5%` indel FPs (`3,389 -> 86`), SNP prec `0.404` (`DP >= 4`) / `0.503` (`DP >= 15`) vs `0.261` `mm2+bcf` |
| **Simulated Truth ([`pulsar-sim`](https://github.com/berntpopp/pulsar-sim) `v0.2.8`)** | `65784e3` | **PASS** — `matched_40k` `jx_f1_0bp`: `sr` `0.8944`, `ont-cdna` `0.5342`, `ont-drna` `0.8176` (`indel_f1 0.6667`), `hifi` `0.6933` (`snp_f1 0.7727`, `asj_f1 0.9779`, `hp_flank_snp_f1 0.4444`); all 7 adversarial stress scenarios PASS (paralog fusion `1/1` `P=1.0, R=1.0`, ONT cDNA blind SNP F1 `0.9091`); simulated 40-sample `SMN1`/`SMN2` cohort `6/6` cases Rank 1–2 (`0` control FPs) |
| **Scale, Thread Bounds & Cohort Screens** | `65784e3` | **PASS** — 10M simulated GRCh38 PE + VCF: `-9.1%` user CPU, `max_threads = 21`, `10.67 GiB` RSS, `16T == 3T` exact & 8/8 outputs byte-identical; 100-sample `splice-screen` `1:11.85` (byte-identical to `v0.25.0`), `--gtf` `1:22.36` (`1,068` gene calls, `16T == 3T` exact); 100-sample `outrider` `7.95 s` / `1.23 GiB` (`51.7×` faster than R `OUTRIDER`, call sets `1,026` vs `718`) |

## Historical (`v0.12.0`, `f34e0e08808f`)

> Archived `v0.12.0` (`f34e0e08808f`) and non-current-release suite runs; paths are kept stable for provenance links.

| Suite / Hypothesis | Gate Verdict | Git SHA | Dirty Tree | Binary SHA-256 | Config SHA-256 | Host / Node |
|---|---|---|---|---|---|---|
| `B1_short_read_truth` | **PASS** | `f34e0e08808f` | `False` | `f13b33183488` | `efda98e987f6` | `hpc-node` |
| `B2_long_read_truth_and_sgnex` | **PASS** | `f34e0e08808f` | `False` | `f13b33183488` | `efda98e987f6` | `hpc-node` |
| `B3_whole_genome_h6_and_hg002_drna` | **PASS** | `f34e0e08808f` | `False` | `f13b33183488` | `51546532d4d4` | `hpc-node` |
| `B4_variants_phasing_ase_asj` | **PASS**, later **FAIL** [2] | `f34e0e08808f` | `False` | `f13b33183488` | `51546532d4d4` | `hpc-node` |
| `B5_downstream_interop` | **PASS** | `f34e0e08808f` | `False` | `f13b33183488` | `51546532d4d4` | `hpc-node` |
| `B6_splicing_outliers_cohort` | **PASS** | `f34e0e08808f` | `False` | `f13b33183488` | `efda98e987f6` | `hpc-node` |
| `H1_ccd_skew_binning` | **PASS** | `f34e0e08808f` | `False` | `acce6a97abab` | `c50a662a1b9d` | `megalodon` |
| `H2_mlp_graph_traversal` | **PASS** | `f34e0e08808f` | `False` | `acce6a97abab` | `c50a662a1b9d` | `megalodon` |
| `H3_avx512_abridged_realign` | **PASS** | `f34e0e08808f` | `False` | `acce6a97abab` | `c50a662a1b9d` | `megalodon` |
| `H4_inline_fraser_jaccard` | **PASS** | `f34e0e08808f` | `False` | `acce6a97abab` | `c50a662a1b9d` | `megalodon` |
| `H5_real_data_e2e` | **PASS** | `f34e0e08808f` | `False` | `acce6a97abab` | `c50a662a1b9d` | `megalodon` |
| `H6_whole_genome_head_to_head` | **PASS** | `f34e0e08808f` | `False` | `f13b33183488` | `53a3e702aff2` | `hpc-node` |
| `H7_long_read_rnaseq` | **FAIL** [1] | `f34e0e08808f` | `False` | `acce6a97abab` | `c50a662a1b9d` | `megalodon` |
| `H8_native_rna_phasing` | **PASS** | `f34e0e08808f` | `False` | `acce6a97abab` | `c50a662a1b9d` | `megalodon` |
| `H9_large_scale_cohorts` | **PASS**, later **FAIL** [2] | `f34e0e08808f` | `False` | `f13b33183488` | `c50a662a1b9d` | `hpc-node` |

### Corrections & provenance notes (historical `v0.12.0` runs; raw JSONs are gitignored)

- **[1] H7:** the `v0.12.0` run's junction F1, `34.80 %` exact and `38.58 %` at ±10 bp, misses the registered `>= 70 %` /
  `>= 80 %` (`experiments/HYPOTHESES.md`). It was printed as PASS in `v0.12.0` because the code tested ±10 bp F1 `>= 30 %`.
  Latest measurement: `0.5511` / `0.6314` vs `0.70` / `0.80` ([`v0.23.2_opus_workstreams.md`](v0.23.2_opus_workstreams.md)), also a **FAIL**.
- **[2] H9 and B4 (`GIAB HG002` SNP precision, registered `>= 80 %`):** `20` TP / `4` FP = `83.33 %` at `f34e0e08808f`;
  `20 / 8` = `0.714` at `16d49f9` ([`H9A_phasing_issues.md`](H9A_phasing_issues.md)); `32 / 10` = `0.762` at `f87e8b0`
  ([`H9A_issue346.md`](H9A_issue346.md)), `gate_passed = false` in [`v0.19.1`](v0.19.1_integration.md), unchanged in
  [`v0.20`](v0.20_integration.md). `B4` scores the same calls and was not re-run on its own. One of the three pooled ONT files
  held HG004 reads, so all of these counts are off ([`giab_ont_labels.md`](giab_ont_labels.md)).
- **H4** compares pulsar's streamed counts with a brute-force recount of the same BAMs, not with FRASER output.
  **H8** checks internal consistency only; no external truth was scored.

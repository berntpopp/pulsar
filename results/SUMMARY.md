# PULSAR — Generated Benchmark Results Summary

> Generated automatically by `python3 scripts/render_results.py` from `results/raw/*.json` and `.prov.json`.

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

## Corrections (2026-12-22, by hand; the raw JSON of these runs is not in the repository)

- **[1] H7:** the run's junction F1, `34.80 %` exact and `38.58 %` at ±10 bp, misses the registered `>= 70 %` /
  `>= 80 %` (`experiments/HYPOTHESES.md`). It was printed as PASS because the code tested ±10 bp F1 `>= 30 %`.
  Latest measurement: `0.5511` / `0.6314` ([`v0.23.2_opus_workstreams.md`](v0.23.2_opus_workstreams.md)), also a FAIL.
- **[2] H9 and B4 (`GIAB HG002` SNP precision, registered `>= 80 %`):** `20` TP / `4` FP = `83.33 %` at this SHA;
  `20 / 8` = `0.714` at `16d49f9` ([`H9A_phasing_issues.md`](H9A_phasing_issues.md)); `32 / 10` = `0.762` at `f87e8b0`
  ([`H9A_issue346.md`](H9A_issue346.md)), `gate_passed = false` in [`v0.19.1`](v0.19.1_integration.md), unchanged in
  [`v0.20`](v0.20_integration.md). `B4` scores the same calls and was not re-run on its own. No later measurement is recorded.
- **H4** compares PULSAR's streamed counts with a brute-force recount of the same BAMs, not with FRASER output.
  **H8** checks internal consistency only; no external truth was scored.

## Wave 1 & Wave 2 (`v0.26.0-dev`) `slurm-hpc` Cascadelake Gate Summary

Full tables, comparator metrics (`STAR 2.7.11b`, `HISAT2 2.2.1`, `minimap2 2.31-r1302 + bcftools 1.21 + whatshap`, `R OUTRIDER 1.28.1`, `FRASER 2.6.1`), and honest trade-offs are recorded in [`docs/benchmarks/current-release.md`](../docs/benchmarks/current-release.md).

| Gate / Benchmark | Snapshot | Verified Verdict & Key Numbers (`-C cascadelake`, 16T) |
|---|---|---|
| **Wave 1 Parity, `%zmm` & Perf** | `af9cd54` | **PASS** — `63/63` golden UNCHANGED (`1T == 4T`), `NON_EVAL_ZMM = 0`; `sr.pidx` `-8.2%` wall (`0:46.51`, `digest_s 0.0004s`), `sr_full10m_vcf` `-6.7%` CPU & `-765 MiB` VmHWM (`10.64 GiB`), `lr_cdna_full` `-11..14%` wall (`7:19.46`, `-14.6%` CPU), `B7 N=100` `splice-screen` `-18.9%` wall (`1:11.89`, `-23.7%` CPU), native `--write-bai` & LR `--out-bam` `16T == 3T` exact & `50/50` `samtools view -X` parity |
| **Wave 2 CI, Golden & Simulated Accuracy (`pulsar-sim v0.2.8`)** | `63d11b9` | **PASS** — `827/827` tests PASS (`PULSAR_REQUIRE_DATA=1`), `63/63` golden PASS (`19/63` refreshed, `1T == 4T`), `NON_EVAL_ZMM = 0`; `matched_40k` `jx_f1_0bp`: `sr` `0.8944`, `ont-cdna` `0.5342` (`+0.161`), `ont-drna` `0.8176` (`+0.062`), `hifi` `0.6933` (`+0.128`, `hp_flank_snp_f1` `0.4444`); `Adv-2` (`#407`) `1/1` fusion (`P=1.0, R=1.0`); `Adv-7` `novel_jx_rec=1.0`, `map_f1=0.9621`; `ID-10` `SMN1`/`SMN2` `6/6` cases Rank 1–2 (`0` ctrl FPs) on `paralog999` & `paralog100` |
| **Wave 2 Real Human Data (`GIAB HG002`, Held-Out `HG001`)** | `63d11b9` | **PASS (with honest recall/dRNA-indel limits)** — `HG002` Kinnex `+51` SNP TP / `+0` FP (`97.87%` prec, `0.0000` swErr, `5.2x` faster align & `2.4x` less RAM vs `mm2+bcftools`); `HG002` PE `86.04%` SNP prec (`-11` FP, `8.32 GiB` vs `STAR` `29.90 GiB`); `HG002` dRNA `61.59%` SNP prec (`-79` indel FP vs `v0.25.0`, `5.6x` faster align); held-out `HG001` dRNA `66.67%` SNP prec (`+40.6pp` vs `mm2+bcftools`, `-590` indel FP vs `v0.25.0`, `3.4x` faster align) |
| **Wave 2 `--gtf` & Scale Determinism** | `c63ff95` | **PASS** — `B7 N=100` `splice-screen --gtf` `1:22.36` (`1,068` gene calls, `16T == 3T` exact), non-`--gtf` & `outrider` (`0:07.95`, `51.7x` faster than R) SHA-256 == `v0.25.0`; `lr_hifi` `--out-bam --write-bai` `16T == 3T` exact |

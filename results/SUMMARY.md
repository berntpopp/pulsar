# PULSAR — Generated Benchmark Results Summary

> Generated automatically by `python3 scripts/render_results.py` from `results/raw/*.json` and `.prov.json`.

| Suite / Hypothesis | Gate Verdict | Git SHA | Dirty Tree | Binary SHA-256 | Config SHA-256 | Host / Node |
|---|---|---|---|---|---|---|
| `B1_short_read_truth` | **PASS** | `f34e0e08808f` | `False` | `f13b33183488` | `efda98e987f6` | `hpc-cpu-3` |
| `B2_long_read_truth_and_sgnex` | **PASS** | `f34e0e08808f` | `False` | `f13b33183488` | `efda98e987f6` | `hpc-cpu-3` |
| `B3_whole_genome_h6_and_hg002_drna` | **PASS** | `f34e0e08808f` | `False` | `f13b33183488` | `51546532d4d4` | `hpc-cpu-4` |
| `B4_variants_phasing_ase_asj` | **PASS**, later **FAIL** [2] | `f34e0e08808f` | `False` | `f13b33183488` | `51546532d4d4` | `hpc-cpu-4` |
| `B5_downstream_interop` | **PASS** | `f34e0e08808f` | `False` | `f13b33183488` | `51546532d4d4` | `hpc-cpu-4` |
| `B6_splicing_outliers_cohort` | **PASS** | `f34e0e08808f` | `False` | `f13b33183488` | `efda98e987f6` | `hpc-cpu-3` |
| `H1_ccd_skew_binning` | **PASS** | `f34e0e08808f` | `False` | `acce6a97abab` | `c50a662a1b9d` | `megalodon` |
| `H2_mlp_graph_traversal` | **PASS** | `f34e0e08808f` | `False` | `acce6a97abab` | `c50a662a1b9d` | `megalodon` |
| `H3_avx512_abridged_realign` | **PASS** | `f34e0e08808f` | `False` | `acce6a97abab` | `c50a662a1b9d` | `megalodon` |
| `H4_inline_fraser_jaccard` | **PASS** | `f34e0e08808f` | `False` | `acce6a97abab` | `c50a662a1b9d` | `megalodon` |
| `H5_real_data_e2e` | **PASS** | `f34e0e08808f` | `False` | `acce6a97abab` | `c50a662a1b9d` | `megalodon` |
| `H6_whole_genome_head_to_head` | **PASS** | `f34e0e08808f` | `False` | `f13b33183488` | `53a3e702aff2` | `hpc-cpu-16` |
| `H7_long_read_rnaseq` | **FAIL** [1] | `f34e0e08808f` | `False` | `acce6a97abab` | `c50a662a1b9d` | `megalodon` |
| `H8_native_rna_phasing` | **PASS** | `f34e0e08808f` | `False` | `acce6a97abab` | `c50a662a1b9d` | `megalodon` |
| `H9_large_scale_cohorts` | **PASS**, later **FAIL** [2] | `f34e0e08808f` | `False` | `f13b33183488` | `c50a662a1b9d` | `hpc-cpu-4` |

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

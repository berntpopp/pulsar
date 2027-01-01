# H9A — Whole-genome singleton gate & `RNA_EDIT` relabel sweep (`#343`)

> **Correction (2027-01-01):** one of the three pooled "HG002" ONT direct RNA files on this page (GM24385) holds HG004 reads, so the accuracy scores mix mother and son. See [`giab_ont_labels.md`](giab_ont_labels.md); the numbers below are unchanged.

- **Verdict:** keep both as they are (no code change). Neither knob limits H9A SNP recall.
- **Data:** GIAB `HG002` ONT dRNA, 3 × 25k reads (`data_manifest.toml` `hg002_*_ont_drna`), GRCh38 + GENCODE v46,
  truth v4.2.1 phased VCF restricted to pulsar's `HG002_callable_dp4.bed`; `hap.py --engine vcfeval`.
- **Git SHA:** `3ac6396` (+ instrumentation below); seed `42`; 16 threads; `slurm-hpc` `short`.
- **Split:** thresholds read on odd autosomes, checked on even autosomes + X (held out).

## Method

Instrumented `3ac6396` (not committed) so one run keeps every candidate the gates would drop:

```diff
 // phasing_mec.rs: reclassify_unphased_singleton
-    } else if whole_genome {
-        v.gq = 0;
+    } else if whole_genome {
+        if std::env::var_os("PULSAR_EXP_KEEP").is_some() { v.linkage_r2 = -1.0 } else { v.gq = 0 }
```

```sh
PULSAR_EXP_KEEP=1 pulsar smoke h9 --repo-root <run> --threads 16 --output <run>/h9.json
python3 -I scripts/cluster/h9a_singleton_gate_sweep.py <run>/results/raw > sweep.tsv
```

The sweep joins `HG002_pulsar_phased.vcf` with hap.py's per-record `TP`/`FP` labels and re-applies each
gate offline. The `3ac6396` gate reproduced offline gives exactly the uninstrumented hap.py result
(`SNP PASS` 20 TP / 8 FP).

## Result (`SNP`, all chromosomes; held-out even set in brackets)

| Gate (`depth, alt`, `binom_p >= 0.6`, `GQ >= 99`) | `RNA_EDIT` relabel | TP | FP | Precision | Recall | F1 (held-out F1) |
|---|---|---:|---:|---:|---:|---:|
| `>= 38, >= 12` (current) | on | 20 | 8 | 0.714 | 0.0301 | 0.0577 (0.0809) |
| `>= 45, >= 14` | on | 18 | 7 | 0.720 | 0.0271 | 0.0522 (0.0769) |
| `>= 30, >= 10` | on | 20 | 8 | 0.714 | 0.0301 | 0.0577 (0.0809) |
| `>= 20, >= 6` (issue proposal) | on | 20 | 11 | 0.645 | 0.0301 | 0.0575 (0.0807) |
| `>= 4, >= 2` | on | 20 | 11 | 0.645 | 0.0301 | 0.0575 (0.0807) |
| `>= 38, >= 12` | C→U off | 21 | 9 | 0.700 | 0.0316 | 0.0604 (0.0809) |
| `>= 20, >= 6` | all off | 22 | 23 | 0.489 | 0.0331 | 0.0620 (0.0802) |
| `>= 4, >= 2`, any `GQ` | all off | 47 | 385 | 0.109 | 0.0707 | 0.0857 (—) |

- Lowering the gate to `20/6` adds **0 TP** and 3 FP. The 102 dropped singletons are 6 TP / 74 FP.
- `RNA_EDIT_CTOU` rows: 15 TP / 368 FP (4 % germline); `RNA_EDIT_ATOI`: 16 TP / 184 FP. The relabel removes
  mostly errors, not germline C>T transitions.
- The recall ceiling is discovery, not the gate: with every gate and relabel removed, only 57 / 665 truth SNVs
  are ever emitted (8.6 %).
- Separate finding: on `3ac6396` the H9A SNP precision is 0.714 (< 0.80 gate); no setting above reaches
  precision `>= 0.80` with `TP >= 20`.
- Caveat: the 80 % SNP precision gate and these editing thresholds were tuned on H9A itself, so H9A sits at a threshold
  edge (see `results/H9A_phasing_issues.md`).

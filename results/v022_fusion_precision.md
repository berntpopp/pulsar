# v0.22 fusion precision filters (#364)

B7 simulated cohorts (pulsar-sim v0.2.1, seed 42, GRCh38 + GENCODE v46 `aligner.gtf`), B7 scorer fusion
section unchanged: a match needs the gene pair and both breakpoints within ±10 bp; recall over truth
fusions with ≥ 3 truth reads; precision over the calls of the samples with a truth file (SR 27, LR 12 each).
Arms keep the original B7 flags plus `--out-fusions --fusion-min-reads 1`; the TSV is re-filtered at 1/2/3.

- Before: v0.22 dev builds `v022d` (SR) / `v022c` (LR), runs `v022srfus` / `v022fus` (numbers from #364).
- After: branch `feat/fusion-precision`; SR binary `fusp3` (commit `aca9b8a`, WIP of the final commit),
  LR binary `fusp` (`9edb1a3`; the later commits change only short-read code). Runs `fuspsr` / `fuspl`.
  Scores: `$B/scores/fusp/<cohort>_k<k>/metrics.json`, via
  `memfix/scripts/v022/b7_fusion/score_fusp.sh <cohort> <arm>`
  (= `score.sh <cohort> --pulsar-dir <arm> --secondary --sections fusion --pulsar-fusion-min-reads <k>`).

| platform | min reads | recall before | recall after | calls/sample before | after | precision before | after |
|---|---|---|---|---|---|---|---|
| SR | 1 | 0.917 | 0.972 | 1,715 | 37 | 0.001 | 0.035 |
| SR | **2** | 0.861 | **0.944** | 1,058 | **9.0** | 0.001 | **0.140** |
| SR | 3 | 0.750 | 0.861 | 845 | 5.8 | 0.001 | 0.197 |
| ONT cDNA | 1 | 1.0 | 1.0 | 1,542 | 502 | 0.005 | 0.005 |
| ONT cDNA | **2** | 0.929 | **1.0** | 70 | **15.3** | 0.082 | **0.164** |
| ONT cDNA | 3 | 0.821 | 0.929 | 39 | 6.3 | 0.130 | 0.355 |
| ONT dRNA | 1 | 1.0 | 1.0 | 17,065 | 1,139 | <0.001 | 0.002 |
| ONT dRNA | **2** | 1.0 | **1.0** | 81 | **8.8** | 0.043 | **0.305** |
| ONT dRNA | 3 | 1.0 | 1.0 | 38 | 4.9 | 0.087 | 0.508 |
| HiFi | 1 | 1.0 | 1.0 | 83,056 | 2,287 | <0.001 | 0.001 |
| HiFi | **2** | 1.0 | **1.0** | 1,229 | **6.7** | 0.003 | **0.375** |
| HiFi | 3 | 1.0 | 1.0 | 377 | 4.9 | 0.008 | 0.475 |

Arriba (SR): recall 1.0, 14.6 calls/sample, precision 0.106. Targets (SR recall ≥ 0.9 at precision ≥ 0.106;
LR precision ≥ 0.1 at recall ≥ 0.9) are met at the default of 2 reads on every platform.

## Filter effects (Python prototype on the `before` TSVs, merged rows, min reads 2)

Each line adds one filter to the previous; recall (truth ≥ 3) / precision.

| filter | SR | cDNA | dRNA | HiFi |
|---|---|---|---|---|
| none (orientation merge only) | 0.861 / 0.001 | 1.0 / 0.038 | 1.0 / 0.033 | 1.0 / 0.002 |
| + same gene, both sides genic, read-through < 1 Mb, chrM | 0.861 / 0.041 | 1.0 / 0.090 | 1.0 / 0.102 | 1.0 / 0.010 |
| + partner flank identity ≥ 0.8 (paralog) | 0.861 / 0.050 | 1.0 / 0.112 | 1.0 / 0.149 | 1.0 / 0.010 |
| + one side ≤ 10 bp from a splice site | 0.861 / 0.130 | 0.929 / 0.206 | 1.0 / 0.248 | 1.0 / 0.072 |
| + hub genes (≥ 3 calls) need ≥ 5 reads | 0.861 / 0.135 | 0.929 / 0.230 | 1.0 / 0.298 | 1.0 / 0.405 |

The orientation merge alone raised cDNA recall at 2 reads from 0.929 to 1.0 (the two strand halves of
one fusion). The SR recall gain (0.861 → 0.944) comes from two detector fixes found on the missed truth
fusions: a clipped primary with `NH = 2` (a mid-read split ties with its other half; RPS27 has a paralog)
is kept when its clip is unique, and a ≤ 8 bp spliced end block next to the clip (`45S1M2234N104M`) is
not taken as the breakpoint.

Not kept: a primary-side MAPQ ≥ 20 requirement (short-read MAPQ includes the soft-clip penalty and long-read
MAPQ the unaligned tail, so it rejects true split reads; uniqueness is already `NH`); requiring both sides at
splice sites (loses fusions whose partner exon is not annotated, e.g. chr14:75654976); a per-read exon
boundary requirement (the call-level splice-site filter covers it); an annotated-intron filter (the B7
`aligner.gtf` hides the read-through transcripts, so it cannot help here).

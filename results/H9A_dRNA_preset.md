# H9A: why SNV precision fell from 0.762 to 0.278

- **Cause:** `smoke h9` called ONT direct RNA with the ONT cDNA rules and without base qualities. Since v0.26.0 (`28421d2`)
  the calling rules differ by platform, and a run that names no platform gets the cDNA rules. The harness was not changed.
- **Verdict:** a harness error, not a regression for `--preset ont-drna`. `H9A` now runs what
  `pulsar align --preset ont-drna` runs. The old gate (precision of at least 80%) still
  **failed**; it was replaced on 2027-01-02, see [The gate](#the-gate).
- **Protocol:** seed 42, 16 threads. "Old pool": the three files registered up to v0.29.0, one of which (GM24385) holds HG004 reads.
  "New pool": that file replaced by GM24143, which holds HG002 reads; it is now the registered one. 3 x 25,000 reads each.

## Bisect (`smoke h9`, true / false SNVs, precision)

| Build | Old pool | New pool |
| --- | ---: | ---: |
| v0.20.0 to v0.22.0 | 32 / 10, 0.762 | 24 / 5, 0.828 |
| v0.23.0 to v0.24.1 | 32 / 11, 0.744 | 21 / 7, 0.750 |
| v0.25.0 | 32 / 11, 0.744 | 21 / 11, 0.656 |
| `719613a` (last before the change) | 32 / 11, 0.744 | |
| **`28421d2`** | **44 / 116, 0.275** | **38 / 118, 0.244** |
| v0.26.0 to v0.28.0 | 44 / 116, 0.275 | 38 / 118, 0.244 |
| v0.29.0 | 45 / 117, 0.278 | 38 / 118, 0.244 |
| **v0.29.0 with this fix** | **115 / 73, 0.612** | **128 / 76, 0.627** |

- **Which calls:** of the 105 false SNVs that `28421d2` adds on the old pool, 87 are unphased heterozygous calls. Before, 59
  of these were marked `RNA_EDIT` and 28 were dropped.
- **Which rule:** the limit for unphased heterozygous SNVs went from `DP >= 38`, `ALT >= 12` to `DP >= 8`, `ALT >= 3` for
  cDNA. 81 of the 87 calls have a depth of 8 to 37.
- **Check of the fix:** on the old pool, the calls of `smoke h9` are identical to those of `pulsar align --preset ont-drna
  --primary-only`. This also needed the dense seeds and full alignments that `pulsar align` uses.

## Scores that matter to users

`hap.py` (`xcmp`), SNVs without `RNA_EDIT` rows, in the high-confidence regions where pulsar's own alignment reaches the
depth: precision / recall / F1.

| Sample | Version | `DP >= 4` | `DP >= 8` | `DP >= 15` |
| --- | --- | --- | --- | --- |
| HG004 direct RNA, 7.01 million reads | v0.20.0 | 0.645 / 0.168 / 0.266 | 0.651 / 0.244 / 0.355 | 0.657 / 0.313 / 0.424 |
| | v0.25.0 | 0.653 / 0.161 / 0.258 | 0.659 / 0.235 / 0.346 | 0.667 / 0.299 / 0.413 |
| | v0.26.0 | 0.529 / 0.187 / 0.277 | 0.543 / 0.267 / 0.358 | 0.594 / 0.330 / 0.424 |
| | v0.28.0 | 0.708 / 0.436 / 0.540 | 0.705 / 0.560 / 0.624 | 0.700 / 0.624 / 0.660 |
| | v0.29.0 | 0.709 / 0.442 / **0.544** | 0.705 / 0.566 / **0.628** | 0.700 / 0.627 / **0.662** |
| HG001 direct RNA, 150,000 reads | v0.20.0 | 0.684 / 0.073 / 0.131 | 0.694 / 0.154 / 0.252 | 0.712 / 0.234 / 0.352 |
| | v0.25.0 | 0.667 / 0.070 / 0.127 | 0.671 / 0.146 / 0.239 | 0.681 / 0.215 / 0.327 |
| | v0.26.0 | 0.404 / 0.080 / 0.134 | 0.426 / 0.162 / 0.235 | 0.503 / 0.221 / 0.307 |
| | v0.29.0 | 0.533 / 0.196 / **0.286** | 0.511 / 0.307 / **0.383** | 0.482 / 0.358 / **0.411** |
| HG001 cDNA, 1.74 million reads | `719613a` | 0.879 / 0.128 / 0.224 | 0.881 / 0.230 / 0.365 | 0.882 / 0.342 / 0.493 |
| | `28421d2` | 0.640 / 0.244 / 0.353 | 0.641 / 0.435 / 0.518 | 0.662 / 0.542 / 0.596 |
| | v0.29.0 | 0.648 / 0.249 / **0.359** | 0.649 / 0.442 / **0.526** | 0.670 / 0.547 / **0.602** |

Indels at `DP >= 4`, true / false, v0.25.0 → v0.29.0: HG004 132 / 23,523 → 37 / 312, HG001 direct RNA 2 / 3,979 → 0 / 81.
HG001 cDNA, `719613a` → v0.29.0: 111 / 2,644 → 75 / 500.

- **Direct RNA:** v0.26.0 lost precision, and v0.28.0 more than made up for it in F1. On HG001 precision is still below
  v0.25.0 (0.533 against 0.667), for 2.8 times as many true SNVs.
- **cDNA:** the rule is a good trade on real cDNA: F1 +0.13 at `DP >= 4` and +0.10 at `DP >= 15`, but precision falls by
  about 0.24 and 0.22.

## The gate

The old limit asked for 80% precision at 3% recall, and was tuned on these reads. v0.20.0 passes it on the new pool with 24
true SNVs; v0.29.0 fails it with 128, although F1 went from 0.078 to 0.303. Since 2027-01-02 the SNV gate is:

| Rule | Limit | v0.30.0 | Verdict |
| --- | ---: | ---: | --- |
| HG001, 150,000 reads, not used for tuning: F1 at `DP >= 4`, at most 0.01 below the last release | 0.276 | 0.290 | PASS |
| HG001, F1 at `DP >= 15`, same rule | 0.401 | 0.420 | PASS |
| HG001, precision above `minimap2 + bcftools`, `DP >= 4` | 0.262 | 0.533 | PASS |
| HG001, precision, `DP >= 15` | 0.197 | 0.484 | PASS |
| New pool (`smoke h9`): precision above `minimap2 + bcftools`, `DP >= 4` | 0.4262 | 0.629 (129 / 76) | PASS |

- **Where:** the HG001 rules are in `scripts/cluster/h9a_hg001_gate.py` and are run before each release. The pool rule is in
  `smoke h9`.
- **Unchanged:** the limits on true SNVs, recall and phasing, and 80% precision for full data sets. The new pool has only 11
  phased pairs, just above the minimum of 10.
- **Limits of this gate:** it was chosen after seeing the v0.29.0 results, so the first PASS is not independent evidence. Each
  tool is scored in the regions its own alignment covers. The pool rule alone is loose; the HG001 rules catch regressions.
- **Not in the gate:** F1 against `bcftools` on the pool, 0.307 against 0.322 at `DP >= 4` and 0.429 against 0.517 at
  `DP >= 15` (v0.29.0). pulsar is behind there, from 33 and 30 true SNVs at `DP >= 15`.

## Not covered

`smoke h8`, `H9B` and the custom long-read benchmark still use the cDNA rules for all reads. They have no SNV truth.

## Commands

```sh
pulsar smoke h9 --repo-root <run> --threads 16 --output <run>/h9.json   # <run>/data/raw/h9_large: only the three ONT files + refs
pulsar align --preset ont-drna --seed 42 --threads 16 --fasta GRCh38.fa --gtf gencode.v46.gtf --long <reads.fq.gz> \
  -o p.sam --out-phased-vcf p.vcf    # --preset ont-cdna for cDNA
grep -v VC=RNA_EDIT p.vcf > germline.vcf
hap.py <truth.vcf.gz> germline.vcf -f region.bed -r GRCh38.fa -o out   # region: depth >= 4, 8 or 15, high confidence
```

cDNA reads: the first 1,744,000 of `NA12878-cDNA_All_Guppy_4.2.2.fastq.gz` (Nanopore WGS consortium).

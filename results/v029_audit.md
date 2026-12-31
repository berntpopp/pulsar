# v0.29 audit: speed and correctness

- **Baseline:** `5867cf2` (v0.28.0). **Speed only:** `5fda9dd`. **Speed and fixes:** `f164b17`.
- **Hardware:** Intel Cascade Lake cluster nodes, 16 threads. CPU comparisons ran alternately on one exclusive node.
- **Data:** HG002 Illumina (107.4M pairs), Kinnex (5.00M) and ONT direct RNA (7.01M); HG001 ONT direct RNA (150,000, held
  out); 10M simulated pairs. GRCh38 with GENCODE v46. Long-read seed `--seed 42`.
- **Raw logs (gitignored):** `results/raw/v029_audit/`

## Verdict

| Gate | Result | Verdict |
| --- | --- | --- |
| Speed-only build gives the same output | identical on 3 full data sets, 3 subsets and 10M simulated pairs | PASS |
| 16 and 3 threads give the same output (both builds, subsets) | identical on 3 of 3 | PASS |
| Tests | speed only 930/930, with fixes 942/942 | PASS |
| Fixes do not lower GIAB SNV or indel F1 at `DP >= 4` | Kinnex 500k and 5.00M, ONT 7.01M, HG001 | PASS |

## Speed

User CPU in seconds. Full data sets: one run per build. Subsets: median of 3 runs, 2 for Illumina with fixes; the baseline
and the fixed build were measured in separate jobs. Peak memory did not change.

| Data | Baseline | Speed only | Speed and fixes |
| --- | ---: | ---: | ---: |
| Illumina, full | 15,019 | 13,191 (-12%) | 13,285 (-12%) |
| Kinnex, full | 4,249 | 3,407 (-20%) | 3,503 (-18%) |
| ONT direct RNA, full | 3,594 | 3,405 (-5%) | 3,484 (-3%) |
| Illumina, 1M pairs | 155.7 | 138.4 (-11%) | 138.9 (-11%) |
| Kinnex, 500k | 435.7 | 352.1 (-19%) | 361.6 (-17%) |
| ONT direct RNA, 500k | 265.9 | 253.5 (-5%) | 258.0 (-3%) |
| Simulated, 10M pairs | 1,117.8 | 1,042.3 (-7%) | not measured |

## Variant calls against GIAB (`DP >= 4`)

Scored with `hap.py` for the speed-only build and `7774d35`, whose alignments, `--out-asj`, fusions and variant calls are
identical to `f164b17` on the subsets. TP: true calls. FP: false calls. Each build is scored where its own depth is at
least 4, so the known SNVs differ: 18,172 → 18,054 (ONT 7.01M) and 2,809 → 2,796 (HG001). With the baseline's number, the
fixed build's F1 would be 0.3320 and 0.2855.

| Data | SNV TP | SNV FP | SNV F1 | Indel TP | Indel FP |
| --- | --- | --- | --- | --- | --- |
| HG002 Kinnex, 5.00M | 100,979 → 104,205 | 8,392 → 6,104 | 0.7261 → 0.7468 | 8,223 → 9,825 | 2,884 → 2,930 |
| HG002 Kinnex, 500k | 11,121 → 11,172 | 387 → 342 | 0.6602 → 0.6631 | 946 → 983 | 258 → 258 |
| HG002 ONT direct RNA, 7.01M | 4,825 → 4,853 | 6,193 → 6,213 | 0.3306 → 0.3333 | 29 → 30 | 320 → 326 |
| HG001 ONT direct RNA, 150k | 545 → 548 | 492 → 482 | 0.2834 → 0.2865 | 0 → 0 | 85 → 81 |

Phasing switch errors are the same before and after: 10 (Kinnex 5.00M), 1 (Kinnex 500k) and 1 (ONT). On Kinnex 5.00M, nearly
all of the gain comes from the two phasing fixes; joining split gaps alone adds 69 true indels.

## Long-read junctions on real data

| Data | Annotated junctions | Unannotated junctions | Alignments ending in a gap |
| --- | --- | --- | --- |
| HG001 ONT direct RNA, 150k | 370,733 → 382,094 | 9,943 → 5,901 | 724 → 0 |
| HG002 Kinnex, 500k | 1,271,647 → 1,271,663 | 58,519 → 58,500 | 73 → 0 |

Real reads have no known true junctions, and one fix prefers annotated exons, so part of this shift is expected by design.
Simulated reads with 10% of transcripts hidden from the aligner show fewer false (583 → 370) and fewer missed (1,092 → 815)
ONT cDNA junctions.

## Simulated reads

150,000 reads per platform from GRCh38 chr19-22 (GENCODE v46, 10% of transcripts hidden from the aligner), baseline against
the fixes of the row. The `MAPQ` row was not repeated with a second seed.

| Measure | Fixes | Before | After |
| --- | --- | ---: | ---: |
| ONT cDNA junction F1 | poly(A) seeds, middle exons, alignment ends | 0.953 | 0.967 |
| ONT cDNA unmapped reads | poly(A) seeds, middle exons, alignment ends | 285 | 2,361 |
| ONT cDNA correct placements | poly(A) seeds, middle exons, alignment ends | 119,955 | 120,693 |
| Wrong locus with `MAPQ` 60, ONT cDNA / direct RNA | tandem copies | 318 / 287 | 62 / 69 |
| Short reads: exact alignments of 1,260 micro-exon reads | micro-exons (separate synthetic set) | 0 | 1,121 |

## Commands

```bash
pulsar align --preset hifi --seed 42 --threads 16 --fasta GRCh38.fa --gtf gencode.v46.gtf --index grch38_gencode_v46.pidx \
  --long kin500k.fq.gz -o x.bam --write-bai --out-phased-vcf p.vcf --out-asj asj.tsv   # --preset ont-drna for ONT
pulsar align --preset sr --threads 16 --fasta GRCh38.fa --gtf gencode.v46.gtf --index grch38_gencode_v46.pidx \
  --pair R1.fastq.gz R2.fastq.gz -o x.bam --write-bai --out-fraser f.tsv --out-counts c.tsv --out-vcf v.vcf
scripts/golden_gate.sh && scripts/check.sh full
```

## Not checked

- Short-read fixes against STAR.
- Real expression and splicing cohorts.
- AMD and ARM processors on the cluster.

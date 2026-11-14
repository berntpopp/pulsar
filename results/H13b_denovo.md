# H13b — short-read de novo junction discovery (`fix/sr-denovo-junctions`)

- **Branch:** `fix/sr-denovo-junctions` (worktree `../PULSAR-denovo`), 4 commits on `bd884a1`: `d6e9b0b` (overhang scan reaches `max_intron_len`, survives Alu and low-quality bases), `9c8e80f` (junction-adjacent deletion >= 6 bp priced as a site shift), `f2ec0be` (a partial annotated overhang hit no longer hides a full novel junction), `a856409` (learn a canonical novel junction from one fragment, more for long introns).
- **Merged into** `integration/v0.19` as `d0c3571` ("mrg"). Then `dfd4554` + `9bb6b4d` + `c456b31` (H7b false-junction fixes, see `results/v0.19_integration.md`) and `7778e9c` (single-fragment learning opt-in, `--learn-single-fragment`). "fx3" = `c456b31` = the final code; "fx3on" = the same binary with `--learn-single-fragment`.
- **Host:** bih-hpc, `short`, 16 threads, `--exclude=hpc-cpu-43`. Data and outputs: `$SCR/denovo` (branch runs), `$SCR/int/h13b/<sim>/` (integration runs), `SCR=/data/cephfs-1/scratch/groups/scholl/users/poppb_c`.

## Hidden-junction test (H13b)

- **Reads:** 2M 2x75 bp unstranded pairs per simulator: pulsar-sim, RSEM and Flux Simulator (`$SCR/denovo/sb/norm/sr/<sim>/{R1,R2}.fq.gz`, truth `truth.tsv`).
- **Hidden junctions:** every aligner gets only the SQANTI-SIM reduced GTF (`sb/index/reduced.gtf`), so the truth junctions missing from it must be found de novo. PULSAR: `pulsar_reduced.pidx` built from that GTF. STAR 2.7.11b: `--twopassMode Basic` on a reduced-`sjdb` index. HISAT2 2.2.1: plain index plus `--known-splicesite-infile reduced.ss`.
- **Scorer:** `$SCR/denovo/tools/score.py` on primary alignments (`samtools view -F 0x904`). "Novel read-junctions" = truth junction occurrences absent from the reduced GTF that the read's primary alignment reproduces exactly. "False novel junctions" = distinct aligned junctions in neither the GTF nor the truth.
- **Command:** `sbatch -p short -c 16 --mem=32G $SCR/int/h13b_job.sh <sim> pulsar <tag> <bin>` (a copy of `$SCR/denovo/tools/job_novel.sh` writing to `$SCR/int/h13b`); summary: `python3 -I $SCR/int/h13sum.py $SCR/int/h13b`.

### Novel read-junctions found (of truth) / false novel junctions

| build | pulsar-sim (/500) | RSEM (/466) | Flux (/717) | false novel jx (pulsar-sim / RSEM / Flux) |
|---|---|---|---|---|
| branch base `bd884a1` | 316 (0.632) | 250 (0.537) | 497 (0.693) | 42 / 52 / 322 |
| branch head `a856409` | 386 (0.772) | 355 (0.762) | 565 (0.788) | 45 / 52 / 322 |
| integration `5ff432e` (int2) | 330 (0.660) | 312 (0.670) | 524 (0.731) | 42 / 52 / 322 |
| merge `d0c3571` (mrg) | 408 (0.816) | 372 (0.798) | 591 (0.824) | 45 / 52 / 322 |
| final `c456b31`, default (fx3) | 374 (0.748) | 346 (0.743) | 560 (0.781) | 36 / 44 / 311 |
| final + `--learn-single-fragment` (fx3on) | **408 (0.816)** | **372 (0.798)** | **590 (0.823)** | 36 / 44 / 310 |
| STAR 2-pass | 433 (0.866) | 401 (0.861) | 590 (0.823) | 247 / 130 / 679 |
| HISAT2 | 436 (0.872) | 408 (0.876) | 566 (0.789) | 960 / 537 / 6,444 |

- Annotated read-junction recall and read-junction precision do not move between int2, mrg, fx3 and fx3on (0.9772 / 0.9837, 0.9690 / 0.9842, 0.9402 / 0.9805 for pulsar-sim / RSEM / Flux). Mapping F1 is unchanged (0.9705 / 0.9686 / 0.9517).
- The merge gains +78 / +60 / +67 novel read-junctions over int2. The H7b fixes (fx3on vs mrg) cost none of them (0 / 0 / -1) and remove 9 / 8 / 12 false novel junctions.
- Single-fragment learning (`a856409`, fx3on vs fx3) is worth +34 / +26 / +30 reads here. On Flux, PULSAR then matches STAR (590 vs 590) with 310 vs 679 false novel junctions.

### Per-commit numbers on the branch (from the commit messages, `$SCR/denovo/novel/<sim>/`)

| commit | effect on the branch |
|---|---|
| `d6e9b0b` far scan | hidden-junction reads with a 16-50 kb intron, pulsar-sim / RSEM / Flux: 13 → 21 / 17 → 23 / 29 → 35 (STAR 28 / 34 / 39); soft-clipped misses 46 → 33, 26 → 16, 41 → 26 |
| `9c8e80f` deletion shift | shifted-site misses 46 → 10, 91 → 5, 49 → 9 (RPS19 A3SS +10 `1M10D`) |
| `f2ec0be` partial hit | +1 / 0 / +1 read; H7b native false junctions 1,289 → 1,306 |
| `a856409` 1-fragment learning | recall 2 fragments 0.740 / 0.742 / 0.770, 1 fragment + tiers 0.772 / 0.762 / 0.788; H7b native false junctions 1,196 (2 fragments) / 1,351 (1 fragment) / 1,306 (tiers) |

## H7b cost and the single-fragment decision

H7b: 24 samples, stranded 2x150, HG002 variants, no VCF given to the aligner. Counters are the same as in `results/v0.19_integration.md`. Native false junctions: `--out-fraser`, >= 3 reads, not in the sample truth. BAM false junctions: primary alignments, sum of CTRL_01 and CASE_01..04.

| build | native false jx all / non-canonical | BAM false jx all / non-canonical | pseudoexon fragments /348 | deep-intronic |
|---|---|---|---|---|
| v0.18.1 | 1,391 / 556 | 345 / 147 | 313 | 4/4, 4 calls |
| int2 | 1,106 / 557 | 382 / 147 | 319 | 4/4, 4 calls |
| mrg (branch merged, 1-fragment learning on) | 1,305 / 561 | 444 / 149 | 319 | 4/4, 4 calls |
| fx3 (final, default) | **945 / 534** | **302 / 137** | 319 | 4/4, 4 calls |
| fx3on (final + `--learn-single-fragment`) | 1,063 / 531 | 337 / 136 | 319 | 4/4, **5 calls (precision 0.8)** |

Native annotated recall, precision, split and gene Pearson are equal across int2, mrg, fx3 and fx3on to within 0.0001 (0.9845 / 0.9961 / 0.9771 / 0.9577 medians).

**Decision: single-fragment learning stays in, behind `--learn-single-fragment`, default off.** On top of the final code it buys:

- H13b: +34 / +26 / +30 novel read-junctions (+6.8 / +5.6 / +4.2 points of recall).
- H11: +2 (SE 1x100) and +4 (PE 2x100u) created-junction fragments.
- H7c: see `results/v0.19_integration.md`.

It costs:

- H7b native false junctions: +118 (+12.5%).
- H7b BAM false junctions: +35 (+11.6%); 36 junctions gained, 1 lost. They are spread over segmental duplications (chr9:41.16 Mb, chr16:33.10 Mb, chr10q11, chrY), CFH/CFHR (`chr1:196743628-196830499`), HLA (`chr6:31029005`), and partners of the read-identical shifted donor `chr16:1067030`. In each case one unique fragment is enough to learn the junction, and later reads then use it.
- One extra deep-intronic outlier call (precision 1.0 → 0.8).

That is a trade between hidden-junction recall and false junctions, not a clear net gain. The default keeps the 3-fragment rule, which v0.18 also used. The opt-in keeps a856409 exactly: 1 fragment for canonical junctions, 3 for non-canonical, and 2/3/4 beyond 50/100/200 kb.

`9c8e80f` (deletion >= 6 bp next to a junction priced as a site shift) and the integration's insertion pricing now follow one rule (`aligner_site_pair.rs`, `price_shift`). An indel next to a junction is priced as the alternative site it reproduces, except when it adds or removes one copy of a k-mer that the reference repeats in tandem there (`tandem_unit`, `dfd4554`). Deletions additionally need >= 6 bp, because a 1-5 bp deletion ending at a site reads like a site shift on nothing more than a motif match (HG002 germline deletions, 18d9b3d).

## Commands

```bash
SCR=/data/cephfs-1/scratch/groups/scholl/users/poppb_c; I=$SCR/int
# builds: git archive <sha> | gzip > $I/<tag>.tgz; sbatch $I/build.sh <tag>  (mrg=d0c3571, fx3=c456b31)
# fx3on: $I/bin/pulsar_fx3on = target-fx3 pulsar "$@" --learn-single-fragment
for sim in pulsar rsem flux; do sbatch -p short -c 16 --mem=32G $I/h13b_job.sh $sim pulsar fx3 $I/target-fx3/release/pulsar; done
python3 -I $I/h13sum.py $I/h13b
# H7b: sbatch -a 0-23 $I/h7b_align.sh <tag> <bin>; sbatch $I/h7b_score.sh int2 mrg fx3 fx3on; python3 -I $I/h7b_table2.py $I/h7b int2 mrg fx3 fx3on
```

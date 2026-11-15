# v0.20 cluster validation scripts (bih-hpc)

Rebuilt for `results/v0.20_integration.md` after the scratch purge removed the v0.19.1 copies.
All paths assume `SCR=/data/cephfs-1/scratch/groups/scholl/users/$USER`, `V=$SCR/v020`; copy this directory to `$V/` first.

| dir | suite |
|---|---|
| `build.sh` | `git archive <sha> > $V/src/<tag>.tar; sbatch build.sh <tag> <plain\|v3>` |
| `sr/` | H7b (24 samples, learning off/on), H7c gates, ASE, OUTRIDER, splice screen |
| `lr/` | H11 (all setups), H10 long reads, middle-exon recall, record diffs |
| `perf/` | H9A phasing, exclusive-node timing, determinism hashes |
| `h13b/` | H13b hidden-junction fixtures (`setup.sh <stage>`, `submit_all.sh`) and scoring |
| `c/` | #361 per-read loss analysis (lost/gained fragments, record diffs vs truth, H7b false junctions) |
| `d/` | #362 splice-screen designs (N = 24+panel / 40 / 100, seed 362) and truth scoring |

Scorers and simulators come from pulsar-sim (`1cb14ac` for H7c/H11, `97bb1f9` for H13b sims).

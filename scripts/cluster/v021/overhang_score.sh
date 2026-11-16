#!/usr/bin/env bash
# Score one prof.sh label at full depth (B7 CTRL_02, 30M 2x150) against pulsar-sim v0.2.2 truth:
# `score` (mapping, CIGAR, junction, per-read junction, SNP/indel), `score-junction-counts` with the
# cohort's FRASER splicing outliers, and overhang_score.py (novel / hidden-isoform junctions, bootstrap CIs).
# Usage: sbatch overhang_score.sh <label>   (copy this dir to $M/scripts/v021/ first)
#SBATCH -p short -c 4 --mem=160G -t 3:00:00 --exclude=hpc-cpu-43 -o /data/cephfs-1/scratch/groups/scholl/users/poppb_c/memfix/logs/ovhscore_%j.log
set -euo pipefail
M=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/memfix
B=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/b7
S=$B/sim/sr/sim/CTRL_02 C=$B/sim/sr/sim/cohort
SIM=$B/bin/pulsar-sim-v0.2.2
PY=/data/cephfs-1/work/groups/scholl/users/poppb_c/miniforge/envs/annotation/bin/python3
export PATH=/data/cephfs-1/work/groups/scholl/users/poppb_c/miniforge/envs/b7/bin:$PATH # samtools
o=$M/out/$1-full
"$SIM" --version
"$SIM" score --truth-dir "$S" --sam "$o/x.bam" --vcf "$o/v.vcf" --out "$o/score.json"
"$SIM" score-junction-counts --truth-dir "$S" --calls "$o/f.tsv" --outliers "$C/truth_splicing_outliers.tsv" \
  --out "$o/jc.json"
"$PY" -I "$M/scripts/v021/overhang_score.py" "$S" "$C" "$o/x.bam" "$o/sj.json"

#!/usr/bin/env bash
# #367 q sweep: sbatch --array=0-9 run.sh <bin tag> <mode: real|inj1|inj2>
# Task id = cohort id (prep.py). Runs pulsar outrider --null nb-ae for every q in the grid ($QS).
#SBATCH -J qsel367 -p short -c 8 --mem=16G -t 2:00:00 --exclude=hpc-node
#SBATCH -o ${SCRATCH:-/tmp/pulsar-scratch}/b7/analysis/outrider_q/qsel/logs/run_%A_%a.log
set -euo pipefail
B=${SCRATCH:-/tmp/pulsar-scratch}/b7
P=${SCRATCH:-/tmp/pulsar-scratch}/memfix/bin/pulsar-${1:?}
mode=${2:?}; c=$SLURM_ARRAY_TASK_ID; Q=$B/analysis/outrider_q/qsel; D=$Q/c$c
if [ "$mode" = real ]; then R=$B/runs/cnt368_rdu/sr; else R=$D/$mode; fi
[ -d "$R" ] || { echo "no $R"; exit 0; }
ge=()
while read -r s; do
  if [ "$mode" = real ]; then f=$R/$s/$s.genes.tsv; else f=$R/$s.genes.tsv; fi
  ge+=("$s=$f")
done < "$D/samples.txt"
mkdir -p "$D/$mode.out"; export RAYON_NUM_THREADS=8
for q in ${QS:-2 3 4 5 6 7 8 10 12 15 20 30}; do
  o=$D/$mode.out/q$q.tsv
  /usr/bin/time -f "%e %M" -o "$o.time" "$P" outrider --null nb-ae --max-fdr 1 --min-abs-log2fc 0 --latent-q "$q" -o "$o" "${ge[@]}"
  echo "c$c $mode q$q $(cat "$o.time")"
done

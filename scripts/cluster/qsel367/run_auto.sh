#!/usr/bin/env bash
# #367 automatic q (no --latent-q): [QD=<qsel dir>] sbatch --array=0-9 run_auto.sh <bin tag>
# Task id = cohort id (prep.py); real counts. Writes c<id>/auto.tsv, .latent_q.tsv, .time, .log.
#SBATCH -J qauto367 -p short -c 8 --mem=16G -t 1:00:00 --exclude=hpc-cpu-43
#SBATCH -o /data/cephfs-1/scratch/groups/scholl/users/poppb_c/b7/analysis/outrider_q/qsel/logs/auto_%A_%a.log
set -euo pipefail
B=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/b7
P=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/memfix/bin/pulsar-${1:?}
c=$SLURM_ARRAY_TASK_ID; D=${QD:-$B/analysis/outrider_q/qsel}/c$c; R=$B/runs/cnt368_rdu/sr
ge=(); while read -r s; do ge+=("$s=$R/$s/$s.genes.tsv"); done < "$D/samples.txt"
export RAYON_NUM_THREADS=8
/usr/bin/time -f "%e %M" -o "$D/auto.tsv.time" "$P" outrider --null nb-ae --max-fdr 1 --min-abs-log2fc 0 -o "$D/auto.tsv" "${ge[@]}" 2> "$D/auto.log"
echo "c$c $(cat "$D/auto.tsv.time") $(cat "$D/auto.log")"
q=$(tail -1 "$D/auto.tsv.latent_q.tsv" | cut -f1)
# Reproducibility: the explicit q from the sidecar gives the same calls as the auto run, and the
# grid run at that q (real.out/q<q>.tsv, earlier binary) too.
"$P" outrider --null nb-ae --max-fdr 1 --min-abs-log2fc 0 --latent-q "$q" -o "$D/auto_rerun.tsv" "${ge[@]}" 2>/dev/null
cmp "$D/auto.tsv" "$D/auto_rerun.tsv" && echo "c$c RERUN_IDENTICAL q=$q"
[ -f "$D/real.out/q$q.tsv" ] && cmp "$D/auto.tsv" "$D/real.out/q$q.tsv" && echo "c$c GRID_IDENTICAL q=$q"

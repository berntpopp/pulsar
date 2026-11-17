#!/usr/bin/env bash
# #367 runtime on one node: 100 samples, 8 threads, --latent-q 7 vs automatic q, twice each.
# sbatch --array=0-1 time_auto.sh <bin tag>
#SBATCH -J qtime367 -p short -c 8 --mem=16G -t 1:00:00 --exclude=hpc-cpu-43,hpc-cpu-38
#SBATCH -o /data/cephfs-1/scratch/groups/scholl/users/poppb_c/b7/analysis/outrider_q/qsel/logs/time_%A_%a.log
set -euo pipefail
B=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/b7
P=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/memfix/bin/pulsar-${1:?}
D=$B/analysis/outrider_q/qsel/c0; R=$B/runs/cnt368_rdu/sr; T=${TMPDIR:-/tmp}/qtime$$
mkdir -p "$T"
ge=(); while read -r s; do cp "$R/$s/$s.genes.tsv" "$T/"; ge+=("$s=$T/$s.genes.tsv"); done < "$D/samples.txt"
export RAYON_NUM_THREADS=8
hostname
for rep in 1 2; do
  for mode in q7 auto; do
    if [ $mode = q7 ]; then a=(--latent-q 7); else a=(); fi
    /usr/bin/time -f "%e s %M KB" -o "$T/t" "$P" outrider --null nb-ae --max-fdr 1 --min-abs-log2fc 0 "${a[@]}" -o "$T/o_$mode.tsv" "${ge[@]}" 2>/dev/null
    echo "rep$rep $mode $(cat "$T/t")"
  done
done
cmp "$T/o_q7.tsv" "$T/o_auto.tsv" && echo AUTO_EQUALS_Q7
rm -rf "$T"

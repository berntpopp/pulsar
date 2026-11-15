#!/usr/bin/env bash
#SBATCH --job-name=sr_outrider
#SBATCH --partition=short
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=2:00:00
#SBATCH --exclude=hpc-cpu-43
#SBATCH --output=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/v020/sr/logs/%x.%j.log
# pulsar outrider (default config) on the 100 H7c genes.tsv, scored with the H7c gate-7 rules.
#   sbatch outrider_job.sh <bin_tag> <counts_tag>     (binary $V/target-<bin>-plain, counts $V/sr/h7c/align_<counts>)
set -euo pipefail
V=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/v020; SET=$V/sr/h7c
PY=/data/cephfs-1/work/groups/scholl/users/poppb_c/miniforge/envs/annotation/bin/python3
BIN=$V/target-$1-plain/release/pulsar; A=$SET/align_$2; O=$V/sr/outrider/$1x$2 && mkdir -p "$V/sr/outrider"
args=(); for s in $(tail -n +2 "$SET/sim/cohort/samples.tsv" | cut -f1); do args+=("$s=$A/$s.genes.tsv"); done
/usr/bin/time -v "$BIN" outrider -o "$O.tsv" "${args[@]}" 2>"$O.time.log"
md5sum "$BIN" "$O.tsv" >> "$O.time.log"
"$PY" -I "$V/sr/scripts/outrider_score.py" "$SET" "$O.tsv" > "$O.score.json"

#!/usr/bin/env bash
#SBATCH --job-name=sr_nz
#SBATCH --partition=short
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=1:00:00
#SBATCH --exclude=hpc-cpu-43
#SBATCH --output=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/v020/sr/logs/%x.%j.log
# "nz" scoring arm: <dst> = <src> with every *.fraser.tsv reduced to n_split > 0 rows (drops the #359
# zero-split retention rows, which the pinned pulsar-sim scorer counts as called junctions); other files symlinked.
#   sbatch make_nz.sh <src_align_dir> <dst_align_dir>
set -euo pipefail
SRC=${1:?src} DST=${2:?dst}; mkdir -p "$DST"
for f in "$SRC"/*; do
  b=$(basename "$f")
  if [[ $b == *.fraser.tsv ]]; then awk -F'\t' 'NR == 1 || $6 > 0' "$f" > "$DST/$b"; else ln -sfn "$(readlink -f "$f")" "$DST/$b"; fi
done
ls "$DST"/*.fraser.tsv | wc -l

#!/usr/bin/env bash
#SBATCH --job-name=sr_screen
#SBATCH --partition=short
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=2:00:00
#SBATCH --exclude=hpc-cpu-43
#SBATCH --output=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/v020/sr/logs/%x.%j.log
# $V/D/run_screen.sh with the binary/align dir as arguments:  sbatch run_screen.sh <bin_tag> <align_tag> <all100|n40|n24p|n24>
# designs $V/D/designs (make_designs.py, seed 362); scorer $V/D/score_screen.py.
set -uo pipefail
V=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/v020; D=$V/D
BIN=$V/target-$1-plain/release/pulsar; AL=$V/sr/h7c/align_$2; DES=$3
PY=/data/cephfs-1/work/groups/scholl/users/poppb_c/miniforge/envs/annotation/bin/python3
O=$V/sr/screen/$1.$2.$DES && mkdir -p "$V/sr/screen"
args=()
while read -r s; do args+=("$s=$AL/$s.fraser.tsv"); done < "$D/designs/$DES.reported.txt"
if [[ -s $D/designs/$DES.panel.txt ]]; then
  while read -r s; do args+=(--panel "$s=$AL/$s.fraser.tsv"); done < "$D/designs/$DES.panel.txt"
fi
export RAYON_NUM_THREADS=${SLURM_CPUS_PER_TASK:-16}
/usr/bin/time -v "$BIN" splice-screen -o "$O.tsv" "${args[@]}" 2> "$O.time.log"; echo "rc=$?" >> "$O.time.log"
[[ -s $O.tsv ]] && "$PY" -I $D/score_screen.py $V/sr/h7c "$O.tsv" "$D/designs/$DES.reported.txt" > "$O.score.json"
md5sum "$BIN" "$O.tsv" >> "$O.time.log"

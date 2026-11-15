#!/usr/bin/env bash
#SBATCH --job-name=d_screen
#SBATCH --partition=short
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=2:00:00
#SBATCH --output=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/v020/D/logs/%x.%j.log
# One splice-screen run on H7c: sbatch run_screen.sh <bin_tag> <align_tag> <design>
#   design = all100 | n40 | n24p (24 reported + 76 panel) | n24 (no panel: must fail)
# Sample lists: $D/designs/<design>.{reported,panel}.txt (make_designs.py, seed 362).
set -uo pipefail
D=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/v020/D; BIN=$D/target-$1/release/pulsar; AL=$D/h7c/align_$2; DES=$3
PY=/data/cephfs-1/work/groups/scholl/users/poppb_c/miniforge/envs/annotation/bin/python3
O=$D/out/$1.$2.$DES && mkdir -p "$D/out"
args=()
while read -r s; do args+=("$s=$AL/$s.fraser.tsv"); done < "$D/designs/$DES.reported.txt"
if [[ -s $D/designs/$DES.panel.txt ]]; then
  while read -r s; do args+=(--panel "$s=$AL/$s.fraser.tsv"); done < "$D/designs/$DES.panel.txt"
fi
export RAYON_NUM_THREADS=${SLURM_CPUS_PER_TASK:-16}
/usr/bin/time -v "$BIN" splice-screen -o "$O.tsv" "${args[@]}" 2> "$O.time.log"; echo "rc=$?" >> "$O.time.log"
[[ -s $O.tsv ]] && "$PY" -I $D/score_screen.py $D/h7c "$O.tsv" "$D/designs/$DES.reported.txt" > "$O.score.json"
md5sum "$BIN" "$O.tsv" >> "$O.time.log"

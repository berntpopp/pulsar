#!/usr/bin/env bash
#SBATCH -p medium --exclude=hpc-cpu-43 -c 4 --mem=160G -t 12:00:00
#SBATCH -o /data/cephfs-1/scratch/groups/scholl/users/poppb_c/v020/lr/logs/%x_%j.log
# score_nozero.sh <setup> <tag>: align_<tag>nz = align_<tag> minus #359 zero-split fraser rows, then h7c_score.sh as <tag>nz
set -euo pipefail
L=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/v020/lr; S=$L/h7c/$1
bash "$L/scripts/mk_nozero.sh" "$S" "$2" "${2}nz"
H7C_TAG=${2}nz H7C_SCRIPTS=$L/simscripts H7C_ENV=$L/shim bash "$L/simscripts/h7c_score.sh" "$S" sr

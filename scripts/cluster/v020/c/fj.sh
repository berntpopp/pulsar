#!/usr/bin/env bash
#SBATCH --job-name=c_fj
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=2:00:00
#SBATCH --output=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/v020/C/logs/%x.%j.log
# sbatch fj.sh <bam_dir>  -> <bam_dir>/fj.tsv
C=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/v020/C
/data/cephfs-1/work/groups/scholl/users/poppb_c/miniforge/envs/annotation/bin/python3 -I $C/fj.py "$1" \
  /data/cephfs-1/scratch/groups/scholl/users/poppb_c/h7b/sim > "$1/fj.tsv"

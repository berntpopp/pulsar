#!/usr/bin/env bash
#SBATCH --job-name=c_lost
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=1:00:00
#SBATCH --output=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/v020/C/logs/%x.%j.log
# sbatch lost.sh <old.bam> <new.bam> <sim_sample_dir> <chrom:s0-e0> <out.tsv>
PY=/data/cephfs-1/work/groups/scholl/users/poppb_c/miniforge/envs/annotation/bin/python3
exec "$PY" -I /data/cephfs-1/scratch/groups/scholl/users/poppb_c/v020/C/lost.py "$@"

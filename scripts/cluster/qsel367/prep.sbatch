#!/bin/bash
# #367: sbatch --array=0-9 prep.sbatch  (cohorts, GD rank, injected copies; see prep.py)
#SBATCH -J qprep -p short -c 1 --mem=8G -t 1:00:00 --exclude=hpc-cpu-43
#SBATCH -o /data/cephfs-1/scratch/groups/scholl/users/poppb_c/b7/analysis/outrider_q/qsel/logs/prep_%A_%a.log
Q=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/b7/analysis/outrider_q/qsel
/data/cephfs-1/work/groups/scholl/users/poppb_c/miniforge/envs/b7r/bin/python "$Q/scripts/prep.py" "$Q" "$SLURM_ARRAY_TASK_ID"

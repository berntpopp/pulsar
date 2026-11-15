#!/usr/bin/env bash
#SBATCH -p short --exclude=hpc-cpu-43 -c 2 --mem=8G -t 1:00:00
#SBATCH -o /data/cephfs-1/scratch/groups/scholl/users/poppb_c/v020/lr/logs/%x_%j.log
# rdtruth.sh <setup> <sample> <A> <B>: recdiff_truth.py on lr/recdiff/<setup>.<sample>.<A>.<B>.tsv
L=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/v020/lr; T=$L/recdiff/$1.$2.$3.$4
/data/cephfs-1/work/groups/scholl/users/poppb_c/miniforge/envs/annotation/bin/python3 -I "$L/scripts/recdiff_truth.py" \
  "$L/shim/bin/samtools" "$L/h7c/$1/sim/$2/truth.bam" "$T.tsv" >"$T.truth.tsv"

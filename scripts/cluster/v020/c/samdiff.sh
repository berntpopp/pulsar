#!/usr/bin/env bash
#SBATCH --job-name=c_sdiff
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=1:00:00
#SBATCH --output=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/v020/C/logs/%x.%j.log
# records that differ between two same-input BAMs (deterministic order): sbatch samdiff.sh <a.bam> <b.bam> <out>
SAM=/data/cephfs-1/work/groups/scholl/users/poppb_c/miniforge/envs/freebayes/bin/samtools
diff <($SAM view "$1" | cut -f1-9) <($SAM view "$2" | cut -f1-9) > "$3"; grep -c '^<' "$3"

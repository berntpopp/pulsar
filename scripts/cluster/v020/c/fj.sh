#!/usr/bin/env bash
#SBATCH --job-name=c_fj
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=2:00:00
#SBATCH --output=${SCRATCH:-/tmp/pulsar-scratch}/v020/C/logs/%x.%j.log
# sbatch fj.sh <bam_dir>  -> <bam_dir>/fj.tsv
C=${SCRATCH:-/tmp/pulsar-scratch}/v020/C
${WORK_ROOT:-$HOME}/miniforge/envs/annotation/bin/python3 -I $C/fj.py "$1" \
  ${SCRATCH:-/tmp/pulsar-scratch}/h7b/sim > "$1/fj.tsv"

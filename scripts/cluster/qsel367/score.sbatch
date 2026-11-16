#!/bin/bash
# #367: sbatch --array=0-9 score.sbatch -> qsel/scores_c<id>.tsv (score.py); then rules.py > rules.tsv
#SBATCH -J qscore -p short -c 1 --mem=12G -t 1:00:00 --exclude=hpc-node
#SBATCH -o $SCRATCH/b7/analysis/outrider_q/qsel/logs/score_%A_%a.log
set -euo pipefail
Q=$SCRATCH/b7/analysis/outrider_q/qsel
P=$WORK/miniforge/envs/b7r/bin/python
"$P" "$Q/scripts/score.py" "$Q" "$SLURM_ARRAY_TASK_ID"

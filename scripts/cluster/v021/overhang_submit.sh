#!/usr/bin/env bash
# v0.21 overhang options A / D: exclusive-node runs of the baseline and each option at 10M and full
# (B7 CTRL_02, 30M), then truth scoring (full) and exact record diffs vs the baseline.
# Usage (login node): bash overhang_submit.sh <baseline bin tag> <branch bin tag> [afterok job ids a:b]
# Bins: $M/bin/pulsar-<tag> from memfix/build.sh. Options are switched by env (sbatch exports it).
set -euo pipefail
M=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/memfix
P=$M/scripts/v021
base=$1 br=$2 dep=()
[[ -n ${3:-} ]] && dep=(--dependency="afterok:$3")
declare -A ENVS=([ovhbase]="" [ovhA]="PULSAR_OVERHANG_MATE_BOUND=1" [ovhD]="PULSAR_OVERHANG_SINGLE_SCAN=1"
  [ovhAD]="PULSAR_OVERHANG_MATE_BOUND=1 PULSAR_OVERHANG_SINGLE_SCAN=1") J=()
for label in ovhbase ovhA ovhD ovhAD; do
  bin=$M/bin/pulsar-$br
  [[ $label == ovhbase ]] && bin=$M/bin/pulsar-$base
  for depth in 10M full; do
    # shellcheck disable=SC2086
    J[$label-$depth]=$(env ${ENVS[$label]} sbatch --parsable "${dep[@]}" --exclusive --constraint=cascadelake \
      -J "$label-$depth" "$P/prof.sh" "$bin" "$label" "$depth")
    echo "$label $depth ${J[$label-$depth]}"
  done
  echo "  score $(sbatch --parsable --dependency=afterok:"${J[$label-full]}" "$P/overhang_score.sh" "$label")"
done
for label in ovhA ovhD ovhAD; do
  for depth in 10M full; do
    d=afterok:${J[ovhbase-$depth]}:${J[$label-$depth]}
    echo "diff $label $depth $(sbatch --parsable --dependency="$d" "$P/overhang_diff.sh" ovhbase "$label" "$depth")"
  done
done

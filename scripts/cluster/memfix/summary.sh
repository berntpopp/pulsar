#!/usr/bin/env bash
# Resource summary of one measure.sh label. Usage: summary.sh <label>
set -uo pipefail
M=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/memfix label=$1
for d in 10M full; do
  x=$M/out/$label-$d
  printf '%s ' "$label-$d"
  grep -E 'Model name|Exit status|Maximum resident|Elapsed \(wall|User time|System time' "$x/time.log" |
    sed 's/^[ \t]*//' | tr '\n' ';'
  awk '{if ($2 > r) {r = $2; t = $1}; if ($3 > s) s = $3; n = $1} END {
    printf " sampled_peak_rss=%.1fGiB at %ds of %ds; spill_peak=%.1fGB\n", r / 1048576, t, n, s / 1e9 }' "$x/rss.txt"
  # RSS every ~5 min, to see whether it grows with reads processed
  awk 'NR % 150 == 1 {printf "  t=%ds rss=%.1fGiB spill=%.1fGB\n", $1, $2 / 1048576, $3 / 1e9}' "$x/rss.txt"
done

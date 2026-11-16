#!/usr/bin/env bash
# v0.21 release accuracy/speed gate: <rel> (with its own v3 index) vs <base> (its native sr.pidx).
#   build both from $M/src/<tag>.tar -> v3 index with <rel> -> 3 exclusive 30M runs each (B7 CTRL_02)
#   -> truth scoring + record diff of run a -> 100-sample B7 SR cohort arm <rel> + outlier bootstrap
#   vs the primary arm runs/pulsar_novcf (v0.20.0; v0.20.3 / v0.20.4 are byte-identical to it).
# Usage (login node): bash release_gate.sh <base tag> <rel tag>   ($M/scripts/v021r: this dir +
#   prof.sh / index.sh of the release branch + cmp_exact.sh)
set -euo pipefail
M=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/memfix B=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/b7
P=$M/scripts/v021r base=$1 rel=$2 idx=$B/pulsar_idx/sr_v3_$2.pidx
PY=/data/cephfs-1/work/groups/scholl/users/poppb_c/miniforge/envs/annotation/bin/python3
X=(--exclusive --constraint=cascadelake)
jb=$(sbatch --parsable "$M/scripts/build.sh" "$base")
jr=$(sbatch --parsable "$M/scripts/build.sh" "$rel")
ji=$(sbatch --parsable -d "afterok:$jr" "${X[@]}" "$P/index.sh" "$M/bin/pulsar-$rel" "$idx")
echo "build $base $jb, $rel $jr; index $ji -> $idx"
for r in a b c; do
  J[0]=$(sbatch --parsable -d "afterok:$jb" "${X[@]}" -J "$base$r" "$P/prof.sh" "$M/bin/pulsar-$base" "$base$r" full)
  J[1]=$(PIDX=$idx sbatch --parsable -d "afterok:$ji" "${X[@]}" -J "$rel$r" "$P/prof.sh" "$M/bin/pulsar-$rel" "$rel$r" full)
  echo "30M run $r: $base ${J[0]} $rel ${J[1]}"
  if [[ $r == a ]]; then
    for l in "$base" "$rel"; do echo "  score $l $(sbatch --parsable -d "afterok:${J[0]}:${J[1]}" "$P/overhang_score.sh" "${l}a")"; done
    echo "  diff $(sbatch --parsable -d "afterok:${J[0]}:${J[1]}" "$P/overhang_diff.sh" "${base}a" "${rel}a" full)"
  fi
done
DEP=afterok:$ji bash "$P/b7_arm.sh" "$rel" "$M/bin/pulsar-$rel" "$idx" | tee "$M/logs/release_gate_$rel.arm"
c=$(grep -o 'cohort [0-9]*' "$M/logs/release_gate_$rel.arm" | cut -d' ' -f2)
echo "bootstrap $(sbatch --parsable -d "afterok:$c" -p medium -c 2 --mem=32G -t 12:00:00 --exclude=hpc-cpu-43 \
  -o "$M/logs/b7boot_%j.log" --wrap "$PY -I $P/b7_outlier_boot.py $B/scripts/score $B/sim/sr/sim \
  $B/runs/pulsar_novcf/sr $B/runs/$rel/sr $M/out/b7_outlier_boot_$rel.json 200")"

#!/usr/bin/env bash
# Submit the H13b fixture chain after `setup.sh envs|rsem_src|build_sim|fetch` finished, then the base / baseon runs.
#   bash submit_all.sh <v0.19.1 pulsar binary>
set -euo pipefail
H=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/v020/h13b B=$H/sb BIN=$1
cd "$H"
s() { sbatch --parsable --exclude=hpc-cpu-43 "$@"; }
sb() { # sb <name> <mem> <time> <dep> <simbench args...>
  local n=$1 m=$2 t=$3 d=$4; shift 4
  s -J "sb_$n" -p "$([[ $t > 04:00:00 ]] && echo medium || echo short)" -c 16 --mem "$m" -t "$t" --dependency="afterok:$d" \
    -o "$H/logs/%x.%j.log" --chdir "$B" --export=ALL,SB_OUT=$B,SB_SCRIPTS=$B/scripts "$B/scripts/simbench.sh" "$@"
}
ref=$(s -J h13_rsem_ref setup.sh rsem_ref)
sal=$(s -J h13_salmon setup.sh salmon)
sq=$(s -J h13_sqsim -p medium -t 12:00:00 setup.sh sqsim)
calc=$(s -J h13_rsem_calc --dependency=afterok:$ref:$sal setup.sh rsem_calc)
idx=$(s -J h13_index --dependency=afterok:$sq setup.sh index "$BIN")
for sim in pulsar rsem flux; do
  j=$(sb "sim_$sim" 96G 12:00:00 "$calc" sim sr "$sim")
  n=$(sb "norm_$sim" 48G 03:00:00 "$j" norm sr "$sim")
  l=$(s -J "h13_link_$sim" -p short -c 1 --mem 1G -t 0:05:00 --dependency=afterok:$n -o "$H/logs/%x.%j.log" \
    --wrap "mkdir -p $H/sim && ln -sfn $B/norm/sr/$sim $H/sim/$sim")
  for tag in base baseon; do
    extra=(); [[ $tag == baseon ]] && extra=(--learn-single-fragment)
    a=$(s -J "h13_${tag}_$sim" --dependency=afterok:$l:$idx h13b_job.sh "$sim" "$tag" "$BIN" "${extra[@]}")
    echo "$sim $tag sim $j norm $n job $a"
  done
done
echo "rsem_ref $ref salmon $sal sqsim $sq rsem_calc $calc index $idx"

#!/usr/bin/env bash
# First 10M pairs of B7 SR CTRL_02. Usage: sbatch sub.sh
#SBATCH -p short -c 4 --mem=4G -t 1:00:00 --exclude=hpc-cpu-43 -o /data/cephfs-1/scratch/groups/scholl/users/poppb_c/memfix/logs/sub_%j.log
set -euo pipefail
M=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/memfix
S=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/b7/sim/sr/sim/CTRL_02
mkdir -p "$M/sub"
take() { # take <R1|R2>: zcat dies of SIGPIPE (141) once head has its 40M lines; anything else fails
  set +o pipefail
  zcat "$S/$1.fq.gz" | head -n 40000000 | gzip -1 >"$M/sub/$1.fq.gz.tmp"
  local st=("${PIPESTATUS[@]}")
  [[ ${st[0]} == 0 || ${st[0]} == 141 ]] && [[ ${st[1]} == 0 && ${st[2]} == 0 ]] || return 1
  [[ $(zcat "$M/sub/$1.fq.gz.tmp" | wc -l) == 40000000 ]] && mv "$M/sub/$1.fq.gz.tmp" "$M/sub/$1.fq.gz"
}
take R1 & p1=$!
take R2 & p2=$!
wait "$p1" && wait "$p2"

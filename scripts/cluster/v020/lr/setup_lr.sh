#!/usr/bin/env bash
# v0.20 LR validation layout: $V/lr/{simscripts,shim,h7c/<setup>/{sim,cmp}}. Idempotent.
set -euo pipefail
SCR=/data/cephfs-1/scratch/groups/scholl/users/poppb_c; L=$SCR/v020/lr
mkdir -p "$L/shim/bin" "$L/simscripts" "$L/h7c/logs" "$L/h10" "$L/logs"
# pulsar-sim 1cb14ac scripts/cluster copy; $SCR/h7c/env lost libdeflate -> samtools shim
cp -p "$SCR"/h7c/scripts/h7c_*.{sh,py,yaml} "$L/simscripts/"
# ponytail: throttle 2 -> H7C_THROTTLE (default 2) so 16-sample arrays finish in hours
sed -i 's/^  S=\$R\/\$name kind=sr throttle=2 cmp=1/  S=$R\/$name kind=sr throttle=${H7C_THROTTLE:-2} cmp=1/' "$L/simscripts/h7c_submit.sh"
grep -q 'H7C_THROTTLE' "$L/simscripts/h7c_submit.sh"
ln -sfn /data/cephfs-1/work/groups/scholl/users/poppb_c/miniforge/envs/freebayes/bin/samtools "$L/shim/bin/samtools"
for s in h11_se100 h11_pe100u h11_pe250 h11_ont_cdna h11_ont_drna h11_ont_drna002 h11_hifi; do
  mkdir -p "$L/h7c/$s"
  for x in sim cmp design.toml; do [[ -e $SCR/h7c/$s/$x ]] && ln -sfn "$SCR/h7c/$s/$x" "$L/h7c/$s/$x"; done
done
"$L/shim/bin/samtools" --version | head -1

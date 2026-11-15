#!/usr/bin/env bash
# submit_h11.sh <tag> <pulsar bin> [setups...]: H11 align+score chain on the shared sims (no sim, no comparators).
set -euo pipefail
SCR=/data/cephfs-1/scratch/groups/scholl/users/poppb_c; L=$SCR/v020/lr
tag=$1 bin=$2; shift 2
cd "$L/simscripts"
H7C_ROOT=$L/h7c H7C_NO_SIM=1 H7C_NO_CMP=1 H7C_ENV=$L/shim H7C_PULSAR=$bin H7C_TAG=$tag H7C_THROTTLE=${H7C_THROTTLE:-6} \
  ./h7c_submit.sh "${@:-h11_se100 h11_pe100u h11_pe250 h11_ont_cdna h11_ont_drna h11_ont_drna002 h11_hifi}"

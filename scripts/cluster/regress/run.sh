#!/usr/bin/env bash
# Release regression gate: run two pulsar binaries over the whole matrix (cell.sh) and compare every
# output exactly (cmp.sh). Run on the bih-hpc login node; it only submits jobs:
#   scripts/cluster/regress/run.sh <old pulsar bin> <new pulsar bin> <label> [cell ...]
#   -> $R/out/<label>/{a,b}/<cell>/ outputs, <cell>.log/.rc; $R/out/<label>/verdict.tsv; exit status of cmp job
# Binaries: copy the tags' `git archive` tars to $R/src/ and `sbatch build.sh <tag>` -> $R/bin/pulsar-<tag>.
# Inputs: B7 pilot (chr21+22) + full-genome samples, v0.20 H13b fixture, memfix/sub 10M pairs, PE250 sim (prep.sh),
# all under $PULSAR_GATE (default cephfs-2 unmirrored, not purged; fill it once with `sbatch stage.sh`).
set -euo pipefail
R=${PULSAR_REGRESS_OUT:-/data/cephfs-1/scratch/groups/scholl/users/poppb_c/regress} # outputs, logs, bins (scratch)
export PULSAR_REGRESS_OUT=$R
export PULSAR_GATE=${PULSAR_GATE:-/data/cephfs-2/unmirrored/groups/scholl/users/poppb_c/pulsar-gate} # inputs (stage.sh); cell/prep jobs inherit it
CONSTRAINT=${SLURM_CONSTRAINT-cascadelake} # set SLURM_CONSTRAINT="" to disable CPU pinning
copt=(); [[ -n $CONSTRAINT ]] && copt=(-C "$CONSTRAINT")
excl=(--exclude=hpc-cpu-43,hpc-cpu-3)
here=$(cd "$(dirname "$0")" && pwd)
export RG_SCRIPTS=$here # cmp.sh finds cmp_lib.sh and smoke_norm.py here (sbatch exports the environment)
a=$(readlink -f "${1:?old bin}") b=$(readlink -f "${2:?new bin}") label=${3:?label}
shift 3
cells=("$@")
((${#cells[@]})) || cells=(sr_pe sr_pe_t3 sr_vcf sr_panel sr_se sr_pe250 sr_2pass sr_cram sr_sam sr_full10m_vcf h13b
  lr_drna lr_cdna lr_hifi lr_hifi_t3 lr_cdna_full idx idx_lowmem idx_vcf cohort smoke)
L=$R/out/$label
mkdir -p "$L/a" "$L/b" "$R/logs"
printf '%s\n' "${cells[@]}" >"$L/cells"
printf 'a %s %s\nb %s %s\n' "$a" "$(md5sum <"$a" | cut -c1-32)" "$b" "$(md5sum <"$b" | cut -c1-32)" >"$L/bins"
dep=""
[[ -s $PULSAR_GATE/in/pe250/R2.fq.gz && -s $PULSAR_GATE/in/q/CASE_04_q3/R2.fq.gz ]] || dep=--dependency=afterok:$(sbatch --parsable "${excl[@]}" -o "$R/logs/prep_%j.log" "$here/prep.sh")
jobs=()
for c in "${cells[@]}"; do
  res=(); [[ $c == *full* || $c == h13b ]] && res=(-p medium --mem=128G -t 12:00:00)
  for s in a b; do
    bin=$a; [[ $s == b ]] && bin=$b
    jobs+=("$(sbatch --parsable ${dep:+"$dep"} "${copt[@]}" "${excl[@]}" "${res[@]}" -J "rg-$c" -o "$R/logs/${label}_${s}_${c}_%j.log" \
      "$here/cell.sh" "$bin" "$L/$s" "$c")")
  done
done
cj=$(sbatch --parsable "${excl[@]}" --dependency=afterany:"$(IFS=:; echo "${jobs[*]}")" -o "$R/logs/${label}_cmp_%j.log" \
  "$here/cmp.sh" "$label")
echo "label=$label cells=${#cells[@]} jobs=${#jobs[@]} cmp=$cj -> $L/verdict.tsv"

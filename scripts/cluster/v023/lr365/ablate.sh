#!/usr/bin/env bash
# #365/item 6 ranking ablation on the step-2 subsets (truth = seeded-not-called reads) and a control set.
#   sbatch ablate.sh <plat> <bin tag> [arms]  -> $W/abl/<plat>.<set>.nr<0|1>.<arm>.{sam,class.tsv}, <plat>.abl.md
# arms: base (toggles off), i (rank without dense anchors), ii (rank without window anchors/votes), iii (both)
#SBATCH -J lr365abl -p medium -c 16 --mem=80G -t 12:00:00 --exclude=hpc-cpu-43
set -euo pipefail
W=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/lr365
B=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/b7
PY=/data/cephfs-1/work/groups/scholl/users/poppb_c/miniforge/envs/annotation/bin/python3
plat=$1 tag=$2 arms=${3:-base i ii iii}
bin=$W/bin/pulsar-$tag o=$W/abl/$tag; mkdir -p "$o"; cd "$o"
source "$B/cohorts/$plat.env"
[[ -s $plat.truth.fq ]] || cp "$W/p_main/$plat.fq" "$plat.truth.fq"
[[ -s $plat.truth.tsv ]] || cp "$W/p_main/$plat.truth.tsv" .
[[ -s $plat.ctrl.tsv ]] || { "$PY" -I "$W/ctrl.py" "$plat" "$o"; mv "$plat.ctrl.truth.tsv" "$plat.ctrl.tsv"; }
for nr in 1 0; do for arm in $arms; do for set in truth ctrl; do
  sam=$plat.$set.nr$nr.$arm.sam
  [[ -s $plat.$set.nr$nr.$arm.class.tsv ]] && continue
  d=0 v=0
  [[ $arm == i || $arm == iii ]] && d=1
  [[ $arm == ii || $arm == iii ]] && v=1
  PULSAR_JUNCTION_NEUTRAL_RANK=$nr PULSAR_DIAG_RANK_NO_DENSE=$d PULSAR_DIAG_RANK_NO_VWIN=$v "$bin" align \
    --preset "$PLATFORM" --fasta "$REF" --gtf "$GTF" --index "$B/pulsar_idx/sr_v3_rel21.pidx" --threads 16 \
    --long "$plat.$set.fq" -o "$sam" 2> /dev/null
  "$PY" -I "$W/place.py" classify "$plat" "$o" "$sam" "$set" > /dev/null
done; done; done
if cmp -s <(grep -v '^@PG' "$plat.truth.nr1.base.sam") <(grep -v '^@PG' "$W/p_main/$plat.v023final.sam"); then
  echo "$tag base nr1 == main"; else echo "$tag base nr1 != main"; fi
"$PY" -I "$W/abl_sum.py" "$plat" "$o" | tee "$plat.abl.md"

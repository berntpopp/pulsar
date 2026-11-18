#!/usr/bin/env bash
# #365 step 2: align the "both flanks seeded, not called" supporting reads with main (v023final = 8889a50 code) and
# rc2, check main == rc2 on them (SAM minus @PG), classify main's placements.
#   sbatch place.sh <hifi|ont_drna|ont_cdna> <diag outdir (m_rc2)> <outdir>
#SBATCH -J lr365place -p short -c 16 --mem=80G -t 3:59:00 --exclude=hpc-cpu-43
set -euo pipefail
W=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/lr365
B=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/b7
R=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/regress
PY=/data/cephfs-1/work/groups/scholl/users/poppb_c/miniforge/envs/annotation/bin/python3
plat=$1 m=$2 out=$3; mkdir -p "$out"; cd "$out"
source "$B/cohorts/$plat.env"
"$PY" -I "$W/place.py" pick "$plat" "$m" "$out"
export PULSAR_JUNCTION_NEUTRAL_RANK=1
for t in v023final v022rc2; do
  "$R/bin/pulsar-$t" align --preset "$PLATFORM" --fasta "$REF" --gtf "$GTF" --index "$B/pulsar_idx/sr_v3_rel21.pidx" \
    --threads 16 --long "$plat.fq" -o "$plat.$t.sam"
done
if cmp -s <(grep -v '^@PG' "$plat.v023final.sam") <(grep -v '^@PG' "$plat.v022rc2.sam"); then
  echo "main == rc2 on $plat subset: identical"; else echo "main != rc2 on $plat subset: DIFFER"; fi
"$PY" -I "$W/place.py" classify "$plat" "$out" "$plat.v023final.sam" | tee "$plat.place.md"

#!/usr/bin/env bash
# #363 gate-3 ceiling on existing B7 SR outputs: regenerate the two splice-screen --all tables (bb-ae default and
# --null loo-bb, the latter checked against the rc2 sha256), then ceiling.py on them + FRASER 2.0.
# sbatch run.sh <pulsar bin> <out dir>
#SBATCH -J ceiling363 -p medium -c 16 --mem=96G -t 8:00:00 --exclude=hpc-cpu-43
#SBATCH -o /data/cephfs-1/scratch/groups/scholl/users/poppb_c/b7/analysis/ceiling363/%x_%j.log
set -euo pipefail
B=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/b7
P=$1 O=$2; mkdir -p "$O"
here=$B/analysis/ceiling363 # sbatch runs a spooled copy: ceiling.py is copied here
source "$B/cohorts/sr.env"
R=$B/runs/v022rc2/sr
fr=(); for s in $(tail -n +2 "$SIM/cohort/samples.tsv" | cut -f1); do fr+=("$s=$R/$s/$s.fraser.tsv"); done
export RAYON_NUM_THREADS=16
md5sum "$P"
"$P" splice-screen --all -o "$O/bbae_all.tsv.gz" "${fr[@]}"
"$P" splice-screen --null loo-bb --all -o "$O/loo_all.tsv.gz" "${fr[@]}"
echo "rc2 $(cut -c1-64 "$R/_cohort/splice_screen_all.tsv.gz.sha256")  loo $(sha256sum < "$O/loo_all.tsv.gz" | cut -c1-64)"
PY=/data/cephfs-1/work/groups/scholl/users/poppb_c/miniforge/envs/annotation/bin/python3
/usr/bin/time -v -o "$O/ceiling.time" "$PY" -I "$here/ceiling.py" "$B/scripts/score" "$SIM" "$R" "$O/ceiling.json" \
  "bbae=$O/bbae_all.tsv.gz" "loo=$O/loo_all.tsv.gz" "fraser=fraser:$B/runs/fraser/sr/_cohort/results_gene_all.tsv"
grep -E "Elapsed|Maximum res" "$O/ceiling.time"
rm -f "$O/bbae_all.tsv.gz" "$O/loo_all.tsv.gz"
echo done

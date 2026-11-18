#!/usr/bin/env bash
# #368: DESeq2 over an arm's 100 genes.tsv, then the B7 scorer's DE section (gate 5) -> $B/scores/de368_<TOOL>/.
#   TOOL=<arm> sbatch de.sh sr
#SBATCH -J de368de -p short -c 8 --mem=32G -t 2:00:00 --exclude=hpc-cpu-43
#SBATCH -o /data/cephfs-1/scratch/groups/scholl/users/poppb_c/b7/analysis/de368/logs/%x_%j.log
set -euo pipefail
source /data/cephfs-1/scratch/groups/scholl/users/poppb_c/b7/scripts/pulsar/common.sh "$1"
C=$R/_cohort O=$B/scores/de368_$TOOL
mapfile -t S < <(samples)
ge=(); for s in "${S[@]}"; do ge+=("$s=$R/$s/$s.genes.tsv"); done
RSCRIPT=/data/cephfs-1/work/groups/scholl/users/poppb_c/miniforge/envs/b7r/bin/Rscript
timed "$TL/deseq2._cohort.time" "$RSCRIPT" "$B/scripts/pulsar/deseq2.R" "$C/deseq2.tsv" "$SIM/cohort/samples.tsv" "${ge[@]}"
mkdir -p "$O"
"$PY" -I "$B/scripts/score/score.py" run --cohort "$COH" --platform "$PLATFORM" --sim "$SIM" --aligner-gtf "$GTF" \
  --ref "$REF" --out "$O" --samtools "$SAMTOOLS" --pulsar-dir "$TOOL" --sections de >/dev/null
"$PY" -I -c 'import json,sys; m=json.load(open(sys.argv[1]))
for t,v in m["sr"]["de"].items(): d=v["dispersion_le1"]; print(t, round(v["tpr"],4), round(v["observed_fdr"],4), v["n_sig"], "| disp<=1", round(d["tpr"],4), round(d["observed_fdr"],4))' "$O/metrics.json"

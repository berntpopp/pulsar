#!/usr/bin/env bash
# Determinism hashes of the timing outputs. Usage: sbatch det.sh [runs_dir]   -> <runs_dir>/det.tsv
# BAM: md5 of record bytes + n + md5 of header w/o @PG (bamhash.py). SAM: md5 w/o @PG lines + n records.
# genes.tsv / fraser.tsv / qc.json / asj.tsv: plain md5. *.prov.json / *.config.toml hold threads/paths: skipped.
#SBATCH -p short -c 4 --mem=8G -t 2:00:00 --exclude=hpc-cpu-43
#SBATCH -o /data/cephfs-1/scratch/groups/scholl/users/poppb_c/v020/perf/logs/%x_%j.log
set -euo pipefail; shopt -s nullglob
P=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/v020/perf
PY=/data/cephfs-1/work/groups/scholl/users/poppb_c/miniforge/envs/annotation/bin/python3
R=${1:-$P/timing/runs}
{
  printf 'file\tmd5\tn\theader_md5\n'
  for b in "$R"/*/*.bam; do "$PY" -I "$P/bamhash.py" "$b"; done
  for s in "$R"/*/*.sam; do
    printf '%s\t%s\t%s\t%s\n' "$s" "$(grep -v '^@PG' "$s" | md5sum | cut -d' ' -f1)" "$(grep -vc '^@' "$s")" \
      "$(grep '^@' "$s" | grep -v '^@PG' | md5sum | cut -d' ' -f1)"
  done
  for f in "$R"/*/*.{genes.tsv,fraser.tsv,qc.json,asj.tsv}; do
    printf '%s\t%s\t%s\t-\n' "$f" "$(md5sum < "$f" | cut -d' ' -f1)" "$(wc -l < "$f")"
  done
} > "$R/det.tsv"

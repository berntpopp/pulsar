#!/usr/bin/env bash
# Compare v0.20.0 (tag base) vs the fix outputs. Usage: sbatch cmp.sh <fix tag>
#SBATCH -p short -c 8 --mem=24G -t 2:00:00 --exclude=hpc-cpu-43 -o /data/cephfs-1/scratch/groups/scholl/users/poppb_c/memfix/logs/cmp_%j.log
set -uo pipefail
M=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/memfix fix=$1
export PATH=/data/cephfs-1/work/groups/scholl/users/poppb_c/miniforge/envs/b7/bin:$PATH
for d in 10M full; do
  a=$M/out/base-$d b=$M/out/$fix-$d
  echo "== $d"
  for f in f.tsv c.tsv ir.tsv dog.tsv v.vcf qc.json; do
    if cmp -s "$a/$f" "$b/$f"; then echo "same $f"; else echo "DIFF $f"; fi
  done
  if cmp -s "$a/x.bam" "$b/x.bam"; then echo "same x.bam (bytes)"; else echo "x.bam bytes differ"; fi
  samtools view -H "$a/x.bam" | grep '^@HD'
  samtools view -H "$b/x.bam" | grep '^@HD'
  samtools index -@ 8 "$b/x.bam" "$b/x.bam.bai" && echo "fix BAM indexes (coordinate-sorted)"
  for x in "$a" "$b"; do samtools view -@ 4 "$x/x.bam" | LC_ALL=C sort -S 8G --parallel=8 | sha256sum | cut -c1-16; done
  for x in "$a" "$b"; do
    printf '%s ' "$(basename "$x")"
    grep -E 'Model name|Maximum resident|Elapsed \(wall|User time|System time' "$x/time.log" | sed 's/^[ \t]*//' | tr '\n' ';'
    awk '{if ($2 > r) {r = $2; t = $1}; if ($3 > s) s = $3; n = $1} END {
      printf " sampled_peak_rss=%.1fGiB at %ds of %ds; spill_peak=%.1fGB\n", r / 1048576, t, n, s / 1e9 }' "$x/rss.txt"
    # RSS every ~5 min, to see whether it grows with reads processed
    awk 'NR % 150 == 1 {printf "  t=%ds rss=%.1fGiB spill=%.1fGB\n", $1, $2 / 1048576, $3 / 1e9}' "$x/rss.txt"
  done
done

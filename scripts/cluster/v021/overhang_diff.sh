#!/usr/bin/env bash
# cmp_exact.sh of two labels, then the changed BAM records (all fields but SEQ/QUAL, sorted) in both
# directions and a 40-line sample of them. Usage: sbatch overhang_diff.sh <label a> <label b> <10M|full>
#SBATCH -p short -c 4 --mem=16G -t 2:00:00 --exclude=hpc-cpu-43 -o /data/cephfs-1/scratch/groups/scholl/users/poppb_c/memfix/logs/ovhdiff_%j.log
set -uo pipefail
M=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/memfix
export PATH=/data/cephfs-1/work/groups/scholl/users/poppb_c/miniforge/envs/b7/bin:$PATH LC_ALL=C
bash "$M/scripts/v021/cmp_exact.sh" "$1" "$2" "$3"
a=$M/out/$1-$3 b=$M/out/$2-$3 t=$M/out/$2-$3/diff
mkdir -p "$t"
recs() { samtools view -@ 2 "$1" | cut -f1-9,12- | sort -S 8G -T "$t" --parallel 4; }
recs "$a/x.bam" >"$t/a.txt" || { echo "record dump failed: $a"; exit 1; }
recs "$b/x.bam" >"$t/b.txt" || { echo "record dump failed: $b"; exit 1; }
comm -23 "$t/a.txt" "$t/b.txt" >"$t/only_a.txt"
comm -13 "$t/a.txt" "$t/b.txt" >"$t/only_b.txt"
rm -f "$t/a.txt" "$t/b.txt"
echo "changed records: -$(wc -l <"$t/only_a.txt") +$(wc -l <"$t/only_b.txt"), reads $(cut -f1 "$t/only_b.txt" | sort -u | wc -l)"
head -n 40 "$t/only_a.txt" | cut -f1-6 | sed 's/^/a /'
head -n 40 "$t/only_b.txt" | cut -f1-6 | sed 's/^/b /'

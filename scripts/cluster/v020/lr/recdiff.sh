#!/usr/bin/env bash
#SBATCH -p short --exclude=hpc-cpu-43 -c 4 --mem=24G -t 2:00:00
#SBATCH -o /data/cephfs-1/scratch/groups/scholl/users/poppb_c/v020/lr/logs/%x_%j.log
# recdiff.sh <setup> <sample> <tagA> <tagB>: primary records (QNAME FLAG RNAME POS CIGAR) that differ between
# align_<tagA>/<sample>.bam and align_<tagB>/<sample>.bam -> lr/recdiff/<setup>.<sample>.<A>_<B>.tsv
# (columns: qname flag A:chrom:pos:cigar B:chrom:pos:cigar) and a count of A-only CIGARs with `I` right before `N`.
set -euo pipefail
L=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/v020/lr; ST=$L/shim/bin/samtools
s=$1 x=$2 a=$3 b=$4; O=$L/recdiff && mkdir -p "$O"; T=$O/$s.$x.$a.$b
for t in "$a" "$b"; do
  "$ST" view -F 0x904 "$L/h7c/$s/align_$t/$x.bam" | awk -F'\t' '{print $1"\t"and($2,0xC0)"\t"$3":"$4":"$6}' | LC_ALL=C sort -S4G -k1,2 >"$T.$t.tmp"
done
LC_ALL=C join -t$'\t' -a1 -a2 -e NA -o 0,1.2,1.3,2.3 <(awk -F'\t' '{print $1"|"$2"\t"$2"\t"$3}' "$T.$a.tmp") \
  <(awk -F'\t' '{print $1"|"$2"\t"$2"\t"$3}' "$T.$b.tmp") | awk -F'\t' '$3 != $4' >"$T.tsv"
rm -f "$T.$a.tmp" "$T.$b.tmp"
echo "records differing: $(wc -l <"$T.tsv")"
echo "  $a has <k>I<n>N (insertion <= 9 bp before a junction): $(cut -f3 "$T.tsv" | grep -c -E '[0-9]+I[0-9]M[0-9]+N' || true)"
echo "  $b has <k>I<m<10>M<n>N: $(cut -f4 "$T.tsv" | grep -c -E '[0-9]+I[0-9]M[0-9]+N' || true)"

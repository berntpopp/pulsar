#!/usr/bin/env bash
# #369: B7 long-read align (rc2 flags) of one sample under time -v, PULSAR_MEM_REPORT=1 (stderr lines
# time-stamped) and a 2 s VmRSS / RssAnon / RssFile sampler, to attribute peak RSS to a phase.
# Usage: sbatch prof.sh <pulsar bin> <tag> <hifi|ont_drna|ont_cdna> <sample> [threads]
#   -> $W/out/<tag>/<platform>-<sample>-t<threads>/{time.log,rss.txt,mem.txt,x.sam.md5,outs.md5}
#SBATCH -p medium -c 16 --mem=96G -t 8:00:00 --exclude=hpc-cpu-43 -o /data/cephfs-1/scratch/groups/scholl/users/poppb_c/lr369/logs/prof_%j.log
set -euo pipefail
W=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/lr369
B=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/b7
bin=$1 tag=$2 plat=$3 s=$4 thr=${5:-16}
C=$B/sim/$plat/sim/cohort
out=$W/out/$tag/$plat-$s-t$thr
rm -rf "$out"
mkdir -p "$out"
cd "$out"
{
  hostname
  lscpu | grep 'Model name'
  md5sum "$bin"
} >time.log
t0=$(date +%s.%N)
stamp() { while IFS= read -r l; do awk -v a="$t0" -v b="$(date +%s.%N)" -v l="$l" 'BEGIN{printf "%.1f %s\n", b - a, l}'; done; }
exec 3> >(stamp >mem.txt) # its own fd, so the stamper can be waited for once pulsar exits
sp=$!
PULSAR_MEM_REPORT=1 RAYON_NUM_THREADS=$thr /usr/bin/time -v -a -o time.log "$bin" align --preset "${plat/_/-}" \
  --fasta "$C/reference.fa" --gtf "$C/aligner.gtf" --index "$B/pulsar_idx/sr_v3_rel21.pidx" --threads "$thr" \
  --long "$B/sim/$plat/sim/$s/R1.fq.gz" -o x.sam --out-phased-vcf p.vcf --out-asj asj.tsv \
  --out-fusions fus.tsv 2>&3 &
tpid=$!
p=
while kill -0 "$tpid" 2>/dev/null; do
  [[ -z $p ]] && p=$(pgrep -P "$tpid" -n || true)
  if [[ -n $p ]]; then
    t=$(awk -v a="$t0" -v b="$(date +%s.%N)" 'BEGIN{printf "%.1f", b - a}')
    awk -v t="$t" '/^VmRSS|^RssAnon|^RssFile/{v[$1]=$2} END{print t, v["VmRSS:"], v["RssAnon:"], v["RssFile:"]}' \
      /proc/"$p"/status 2>/dev/null >>rss.txt || true
  fi
  sleep 2
done
wait "$tpid"
exec 3>&-
wait "$sp" # flush the last time-stamped stderr lines before reading mem.txt
grep -v '^@PG' x.sam | md5sum >x.sam.md5
md5sum p.vcf asj.tsv fus.tsv >outs.md5
rm -f x.sam # 10+ GB; only its md5 is kept

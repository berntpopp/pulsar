#!/usr/bin/env bash
# For a .pidx format change: the idx* cells' index bytes differ by design, so align pilot CTRL_01 with
# each side's own index (side a: its bin + a/<cell>/x.pidx; side b likewise) and compare the outputs
# exactly (same whitelist and fail-closed rules as cmp.sh, via cmp_lib.sh).
# Usage: RG_SCRIPTS=<dir of these scripts> sbatch idx_align.sh <label>  (after run.sh <label> finished)
#SBATCH -p short -c 16 --mem=64G -t 2:00:00 --exclude=hpc-cpu-43
set -uo pipefail
R=${PULSAR_REGRESS_OUT:-/data/cephfs-1/scratch/groups/scholl/users/poppb_c/regress}
G=${PULSAR_GATE:-/data/cephfs-2/unmirrored/groups/scholl/users/poppb_c/pulsar-gate}
export PATH=${PULSAR_REGRESS_BIN:-/data/cephfs-1/work/groups/scholl/users/poppb_c/miniforge/envs/b7/bin}:$PATH
here=${RG_SCRIPTS:?directory of cmp_lib.sh} # sbatch runs a spooled copy of this script, so not dirname $0
# shellcheck source=cmp_lib.sh
source "$here/cmp_lib.sh" || exit 127
need_tools samtools python3 sha256sum || exit 127
P=$G/b7/pilot/sr/sim C=$P/cohort L=$R/out/${1:?label} rc=0
[[ -s $L/bins ]] || { echo "no binary list: $L/bins" >&2; exit 1; }
for cell in idx idx_lowmem idx_vcf; do
  vcf=() d=(); [[ $cell == idx_vcf ]] && vcf=(--vcf "$P/CTRL_01/truth_variants.vcf")
  for s in a b; do
    bin=$(awk -v s="$s" '$1 == s {print $2}' "$L/bins") o=$L/$s/$cell.align
    rm -rf "$o"; mkdir -p "$o"
    "$bin" align --preset sr --fasta "$C/reference.fa" --gtf "$C/aligner.gtf" --index "$L/$s/$cell/x.pidx" --threads 16 \
      --pair "$P/CTRL_01/R1.fq.gz" "$P/CTRL_01/R2.fq.gz" "${vcf[@]}" -o "$o/x.bam" --out-fraser "$o/f.tsv" \
      --out-counts "$o/c.tsv" --out-ir "$o/ir.tsv" --out-dog "$o/dog.tsv" --out-qc "$o/qc.json" --out-vcf "$o/v.vcf" \
      >"$o.log" 2>&1 || d+=("side-$s:exit-$?")
  done
  a=$L/a/$cell.align b=$L/b/$cell.align
  for f in f.tsv c.tsv ir.tsv dog.tsv qc.json v.vcf x.bam; do
    same "$a/$f" "$b/$f" || d+=("$f") # x.bam last: KEY then holds its record count
  done
  if ((${#d[@]})); then echo -e "$cell.align\tFAIL\t${d[*]}"; rc=1; else echo -e "$cell.align\tPASS\t7 files x.bam[$KEY]"; fi
  ls -l "$L/a/$cell/x.pidx" "$L/b/$cell/x.pidx" | awk '{print "  " $5, $NF}'
done
exit $rc

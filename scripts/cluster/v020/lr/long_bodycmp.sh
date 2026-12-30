#!/usr/bin/env bash
#SBATCH -p short --exclude=hpc-node -c 4 --mem=8G -t 2:00:00
#SBATCH -o ${SCRATCH:-/tmp/pulsar-scratch}/v020/lr/logs/%x_%j.log
# long_bodycmp.sh <tagA> <tagB> <setup>...: record-level md5 of every align_<tagA>/*.bam vs align_<tagB>/*.bam
L=${SCRATCH:-/tmp/pulsar-scratch}/v020/lr; a=$1 b=$2; shift 2
for s in "$@"; do for x in "$L/h7c/$s/align_$a"/*.bam; do bash "$L/scripts/bodycmp.sh" "$x" "${x/align_$a/align_$b}"; done; done

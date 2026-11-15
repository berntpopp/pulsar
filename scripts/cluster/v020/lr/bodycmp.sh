#!/usr/bin/env bash
# bodycmp.sh <a.bam> <b.bam>: md5 of the alignment records (no header); prints both and IDENTICAL/DIFFERENT
ST=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/v020/lr/shim/bin/samtools
a=$($ST view "$1" | md5sum | cut -c1-32); b=$($ST view "$2" | md5sum | cut -c1-32)
echo "$a $b $([[ $a == "$b" ]] && echo IDENTICAL || echo DIFFERENT) $1 $2"

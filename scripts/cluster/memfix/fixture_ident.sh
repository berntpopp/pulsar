#!/usr/bin/env bash
# Byte identity of v0.20.3 vs dense1 (bins $M/bin/pulsar-{v0203,dense1}; inputs in $M/dense/fix from data/raw/{rnasplice_chrx,nanoseq,ensembl_grch38}) on small real fixtures: chrX SR pairs (ERR188383) and chr22
# ONT dRNA long reads; dense1 is run with its own v3 index, the v0.20.3 (v2) index, and no index.
#SBATCH -p short -c 8 --mem=24G -t 1:00:00 --exclude=hpc-cpu-43 -o /data/cephfs-1/scratch/groups/scholl/users/poppb_c/memfix/logs/fixid_%j.log
set -euo pipefail
M=/data/cephfs-1/scratch/groups/scholl/users/poppb_c/memfix
F=$M/dense/fix W=$M/dense/fixout
export PATH=/data/cephfs-1/work/groups/scholl/users/poppb_c/miniforge/envs/b7/bin:$PATH
old=$M/bin/pulsar-v0203 new=$M/bin/pulsar-dense1
rm -rf "$W"; mkdir -p "$W"
sr=(--fasta "$F/X.fa.gz" --gtf "$F/genes_chrX.gtf")
lr=(--fasta "$F/chr22.fa.gz" --gtf "$F/chr22.gtf")
"$old" index "${sr[@]}" -t 8 -o "$W/sr_v2.pidx" >/dev/null 2>&1
"$new" index "${sr[@]}" -t 8 -o "$W/sr_v3.pidx" >/dev/null 2>&1
"$old" index "${lr[@]}" -t 8 -o "$W/lr_v2.pidx" >/dev/null 2>&1
"$new" index "${lr[@]}" -t 8 -o "$W/lr_v3.pidx" >/dev/null 2>&1
ls -l "$W"/*.pidx
run() { # <label> <bin> <sr|lr> [--index file]
  local o=$W/$1 bin=$2 kind=$3; shift 3; mkdir -p "$o"
  if [[ $kind == sr ]]; then
    "$bin" align --preset sr "${sr[@]}" "$@" -t 8 --pair "$F/ERR188383_chrX_1.fastq.gz" "$F/ERR188383_chrX_2.fastq.gz" \
      -o "$o/x.bam" --out-fraser "$o/f.tsv" --out-counts "$o/c.tsv" --out-ir "$o/ir.tsv" --out-dog "$o/dog.tsv" \
      --out-vcf "$o/v.vcf" --out-qc "$o/qc.json" >/dev/null 2>"$o/err.txt"
  else
    "$bin" align --preset ont-drna "${lr[@]}" "$@" -t 8 --long "$F/K562_directRNA_replicate6.fastq.gz" \
      -o "$o/x.sam" --out-asj "$o/asj.tsv" --out-phased-vcf "$o/p.vcf" >/dev/null 2>"$o/err.txt"
  fi
}
run sr_old_v2 "$old" sr --index "$W/sr_v2.pidx"
run sr_new_v3 "$new" sr --index "$W/sr_v3.pidx"
run sr_new_v2 "$new" sr --index "$W/sr_v2.pidx"
run sr_new_mem "$new" sr
run sr_old_mem "$old" sr
run lr_old_v2 "$old" lr --index "$W/lr_v2.pidx"
run lr_new_v3 "$new" lr --index "$W/lr_v3.pidx"
run lr_new_v2 "$new" lr --index "$W/lr_v2.pidx"
hdr() { samtools view --no-PG -H "$1" | sed 's/\tDS:config_sha256=[0-9a-f]*//; s/\tCL:.*//' | sha256sum | cut -c1-16; }
recs() { samtools view "$1" | sha256sum | cut -c1-16; }
sig() { # one line per output: name hash
  local d=$W/$1
  for f in "$d"/*; do
    case $f in *.bam) echo "x.bam.hdr $(hdr "$f") x.bam.recs $(recs "$f") n=$(samtools view -c "$f")" ;;
      *.sam) echo "x.sam $(grep -v '^@PG' "$f" | sha256sum | cut -c1-16) n=$(grep -vc '^@' "$f")" ;;
      *err.txt | *.prov.json) ;; # prov.json holds timings and the binary hash
      *) echo "$(basename "$f") $(sha256sum <"$f" | cut -c1-16)" ;;
    esac
  done | tr '\n' ' '
}
rc=0
for g in "sr_old_v2 sr_new_v3 sr_new_v2" "sr_old_mem sr_new_mem" "lr_old_v2 lr_new_v3 lr_new_v2"; do
  read -r ref rest <<<"$g"
  want=$(sig "$ref"); echo "$ref: $want"
  for l in $rest; do
    got=$(sig "$l")
    if [[ $got == "$want" ]]; then echo "same $l"; else echo "DIFF $l: $got"; rc=1; fi
  done
done
exit $rc

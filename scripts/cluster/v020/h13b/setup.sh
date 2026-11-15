#!/usr/bin/env bash
# H13b hidden-junction fixtures, rebuilt after the scratch purge (v0.20 comparison).
# Reuses pulsar-sim 8d3135f scripts/cluster/simbench.sh unchanged, rooted at $H/sb (SB_OUT), with
# envs from the work miniforge. Stages (sbatch setup.sh <stage>):
#   envs | rsem_src | build_sim | fetch | rsem_ref | salmon | rsem_calc | sqsim | flux_genome | index <pulsar>
#SBATCH -p short -c 16 --mem=64G -t 4:00:00 --exclude=hpc-cpu-43 -o /data/cephfs-1/scratch/groups/scholl/users/poppb_c/v020/h13b/logs/setup_%x_%j.log
set -euo pipefail
SCR=/data/cephfs-1/scratch/groups/scholl/users/poppb_c
H=$SCR/v020/h13b B=$H/sb MF=/data/cephfs-1/work/groups/scholl/users/poppb_c/miniforge
FA=$HOME/work/PULSAR/data/raw/h9_large/GRCh38.fa GTF=$SCR/competitor_bench/index/gencode.fa_contigs.gtf
T=${SLURM_CPUS_PER_TASK:-16}
export PATH=$B/env/align/bin:$PATH
case $1 in
  envs) # tool envs live in work (scratch purges conda extracts by old mtime); package cache on scratch
    export CONDA_PKGS_DIRS=$H/pkgs
    M=$MF/bin/mamba
    [[ -x $MF/envs/h13b/bin/salmon ]] || $M create -y -p $MF/envs/h13b -c conda-forge -c bioconda \
      salmon=1.10.3 bowtie2 rsem=1.3.3 samtools minimap2 python=3.11
    [[ -x $MF/envs/h13b_flux/bin/flux-simulator ]] || $M create -y -p $MF/envs/h13b_flux -c conda-forge -c bioconda \
      flux-simulator=1.2.1 openjdk=8
    [[ -x $MF/envs/h13b_sqsim/bin/python ]] || $M create -y -p $MF/envs/h13b_sqsim -c conda-forge -c bioconda \
      python=3.9 numpy pandas biopython bcbio-gff bx-python pybedtools bedtools pysam scikit-learn=1.2.2 tqdm gffread
    rm -rf "$H/pkgs"
    mkdir -p $B/env && ln -sfn $MF/envs/h13b $B/env/align && ln -sfn $MF/envs/h13b $B/env/main \
      && ln -sfn $MF/envs/h13b_flux $B/env/flux && ln -sfn $MF/envs/h13b_sqsim $B/env/sqantisim ;;
  rsem_src) # RSEM 1.3.3 from the tag: the bioconda rsem-simulate-reads ignores the model type (H13)
    mkdir -p $B/src && cd $B/src
    [[ -d RSEM-1.3.3 ]] || curl -sL https://github.com/deweylab/RSEM/archive/refs/tags/v1.3.3.tar.gz | tar -xzm
    cd RSEM-1.3.3 && make -j "$T" >make.log 2>&1 && ls -la rsem-simulate-reads ;;
  build_sim) # pulsar-sim 97bb1f9 (the H13 default model the H13b reads came from)
    export PATH=$HOME/.cargo/bin:$PATH CARGO_TARGET_DIR=$H/target-sim
    cd $H/src/pulsar-sim && cargo +1.99.1 build --release --locked 2>&1 | tail -3
    mkdir -p $B/bin && cp -f $H/target-sim/release/pulsar-sim $B/bin/pulsar-sim && md5sum $B/bin/pulsar-sim ;;
  fetch) # first 2M pairs of the Geuvadis runs (H13: test ERR188052, RSEM training ERR188383)
    set +o pipefail # head closes the pipe early
    mkdir -p $B/real && cd $B/real
    for r in ERR188052 ERR188383; do for m in 1 2; do
      [[ -s ${r}_$m.fq.gz ]] || { curl -s "https://ftp.sra.ebi.ac.uk/vol1/fastq/${r:0:6}/$r/${r}_$m.fastq.gz" | zcat 2>/dev/null \
        | head -n 8000000 | gzip -c >${r}_$m.fq.gz.tmp && mv ${r}_$m.fq.gz.tmp ${r}_$m.fq.gz; } || true
    done; done
    for f in *.fq.gz; do echo "$(sha256sum $f) $(zcat $f | wc -l)"; done | tee manifest.txt ;;
  rsem_ref) mkdir -p $B/index/rsem && cd $B/index && rsem-prepare-reference --gtf $GTF --bowtie2 -p $T $FA rsem/gencode >rsem/prep.log 2>&1 ;;
  salmon) mkdir -p $B/expr && cd $B/expr && salmon quant -i $SCR/competitor_bench/index/salmon -l A -1 $B/real/ERR188052_1.fq.gz \
      -2 $B/real/ERR188052_2.fq.gz -p $T --validateMappings -o sr >/dev/null 2>&1 && head -3 sr/quant.sf ;;
  rsem_calc) mkdir -p $B/fit/rsem && cd $B/fit/rsem && rsem-calculate-expression --paired-end --bowtie2 -p $T --seed 42 \
      $B/real/ERR188383_1.fq.gz $B/real/ERR188383_2.fq.gz $B/index/rsem/gencode ERR188383 >calc.log 2>&1
    mkdir -p $B/index && cd $B/index && { [[ -s txome.fa.fai ]] || { ln -sf $SCR/competitor_bench/index/txome.fa txome.fa && samtools faidx txome.fa; }; }
    $B/env/main/bin/python3 -I $B/scripts/simbench_expr.py $B/expr $B/index/txome.fa.fai 2000000 100000 $B/fit/rsem/ERR188383.isoforms.results ;;
  sqsim) # only classif + design: the reduced GTF is drawn (seed 42) before any expression is read
    O=$B/sim/cdna/sqsim S=$H/src/SQANTI-SIM && mkdir -p $O && cd $O
    export PATH=$B/env/sqantisim/bin:$PATH
    ln -sf $GTF gencode.gtf # classif writes <gtf>.genePred next to the GTF
    [[ -s gencode_index.tsv ]] || python $S/sqanti-sim.py classif --gtf gencode.gtf -o gencode -d $O -k $T >classif.log 2>&1
    printf 'gene_id\ttranscript_id\tcounts\n' >expr3.tsv # design writes the reduced GTF before it reads expression
    python $S/sqanti-sim.py design sample --gtf gencode.gtf -i gencode_index.tsv -o design -d $O --genome $FA \
      --expr_file expr3.tsv --ont --read_type cDNA -nt 1 --ISM 500 --NIC 1000 --NNC 1000 -k $T -s 42 >design.log 2>&1 || true
    awk -F'\t' 'NR==FNR{c[$1];next} /^#/||($1 in c)' "$FA.fai" design_modified.gtf >$B/index/reduced.gtf
    ln -sfn $B/index/reduced.gtf $H/reduced.gtf && md5sum $B/index/reduced.gtf && grep -c "	transcript	" $B/index/reduced.gtf ;;
  index) # hidden-junction PULSAR index from the reduced GTF; arg: pulsar binary [out name]
    $2 index --fasta $FA --gtf $B/index/reduced.gtf --threads $T -o $H/${3:-pulsar_reduced.pidx} >$H/logs/${3:-pulsar_reduced}.index.log 2>&1 ;;
esac

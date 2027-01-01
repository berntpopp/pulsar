# STAR reference output for `--out-star-counts` and `--out-star-log`

- `ref.fa`, `genes.gtf`, `R1.fq`, `R2.fq`: synthetic. 96 pairs of 2x100 bp on two random contigs (15 kb). They cover
  spliced genes on both strands, overlapping genes on the same and on opposite strands, a gene without a strand, a
  repeat, introns and intergenic sequence, one SNV, one deletion, one insertion, and random reads. The read name tells
  the class. The genes in the GTF are not in genome order.
- `ReadsPerGene.out.tab`, `Log.final.out`: unchanged output of STAR 2.7.11b on these files:

```bash
STAR --runMode genomeGenerate --genomeDir idx --genomeFastaFiles ref.fa --sjdbGTFfile genes.gtf \
  --sjdbOverhang 99 --genomeSAindexNbases 6
STAR --genomeDir idx --readFilesIn R1.fq R2.fq --quantMode GeneCounts
```

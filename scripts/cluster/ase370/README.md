# #370 ASE diagnostics and arms (bih-hpc, B7 SR)

Run from `$SCR/ase370/` (`SCR=/data/cephfs-1/scratch/groups/scholl/users/poppb_c`); binaries are
`$R/bin/pulsar-<tag>` from `$R/scripts_v022/regress/build.sh <tag>`. Summary: `results/v0.23_ase.md`.

| script | what |
|---|---|
| `diag_ai.py [arm]` | per truth AI event: PULSAR gene row vs GATK ASEReadCounter per-gene sums (B7 scorer rules) |
| `diag_fp.py <arm> <n>` | VCF-free ASE false positives, classified by the het site the call came from |
| `emu.py <n>` | PULSAR's phased gene test emulated on GATK site counts: exon vs gene-span site crediting |
| `lost.py <armA> <armB>` | truth ASE events called by one arm but not the other, with their het sites |
| `motif.py <n>` | same-strand C>T / A>G genotyper hets by trinucleotide context x truth class |
| `arm370f.sh` | `ARM=calls|panel BIN=<tag> sbatch -a 0-99%25` B7 SR `--out-counts` arm |
| `det370.sh` | `BIN=<tag> S=<sample>`: 16 vs 3 threads, md5 of `genes.tsv` |
| `hg002.sh` + `hg002_wca.py` | HG002 GM24385 RNA (200k pairs) VCF-free, genotyper SNVs by editing rule vs GIAB v4.2.1 |

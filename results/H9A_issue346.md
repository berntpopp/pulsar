# H9A — Issue `#346`: homozygous-ALT SNVs rejected by the RNA-modification motif guard

> **Correction (2027-01-01):** one of the three pooled "HG002" ONT direct RNA files on this page (GM24385) holds HG004 reads, so the accuracy scores mix mother and son. See [`giab_ont_labels.md`](giab_ont_labels.md); the numbers below are unchanged.

- **Branch:** `fix/gh-phasing-346` off `a56c67e` (v0.19.0). Fix commit: `f87e8b0`.
- **Data / oracle / protocol:** as in [`H9A_phasing_issues.md`](H9A_phasing_issues.md): GIAB `HG002` ONT dRNA, 3 × 25k reads,
  GRCh38 no-alt + GENCODE v46, truth `v4.2.1` restricted to `HG002_callable_dp4.bed`, `hap.py --engine vcfeval` (PASS rows),
  `whatshap compare`. Seed `42`. Host `slurm-hpc` `short`, 16 CPUs, `RUSTFLAGS="-C target-cpu=x86-64-v3"`.
- **Held-out rule:** variants were chosen on odd autosomes only; even autosomes are the reported held-out result
  (no truth SNV is on chrX/Y inside the callable BED).

```sh
# per variant: build, run only H9A (data/raw/h9_large holds only the HG002 ONT dRNA files + refs)
cargo build --locked --release -p pulsar-cli
RAYON_NUM_THREADS=16 target/release/pulsar smoke h9 --repo-root <run> --threads 16 --output <run>/h9.json
# odd/even split: PASS query rows of results/raw/HG002_happy.vcf.gz with BD in {TP,FP}, grouped by BVT (SNP/INDEL)
# and by chromosome parity; truth denominator = TRUTH rows with BD in {TP,FN}.
```

Outputs: `$SCRATCH/gh346/runs/<variant>_r<n>` (scratch, auto-purged).
`rc=1` from `smoke h9` on every run is the H9A gate verdict (`gate_passed = false`), not a crash.

## Change

`try_build_hom_alt_variant` (`phasing_mec.rs`) rejected a `1/1` candidate when `dp < 18` **or** `is_rna_mod_motif`, for every
substitution. The motif matches 800 / 1,024 5-mers, so transversions and antisense transitions (which no `ADAR` / `APOBEC`
enzyme makes) were lost at `30/30` ALT. Now the `dp >= 18 && !is_rna_mod_motif` guard applies only when
`is_editing_base_pair` says the pair is a strand-consistent `A-to-I` / `C-to-U` (`A>G`/`C>T` on `+`, `T>C`/`G>A` on `-`);
every other hom-ALT SNV needs `dp >= 8`, `REF = 0` and a known strand.
Reproducer: `phasing_mec::tests::unanimous_hom_alt_is_rejected_by_context_only_when_edit_like`
(on `a56c67e`: `panicked … 30/30 A>C must be 1/1`).

## Threshold choice (odd autosomes) and held-out result (even autosomes)

PASS SNPs, `hap.py` vcfeval. `hom TP` = TP with truth genotype `1/1`.

| Variant | odd TP / FP | odd prec | **even TP / FP** | **even prec** | even recall | even hom TP |
|---|---:|---:|---:|---:|---:|---:|
| main `a56c67e` | 2 / 5 | 0.286 | 17 / 5 | 0.773 | 0.038 | 2 |
| non-edit floor `dp >= 18` | 2 / 5 | 0.286 | 18 / 5 | 0.783 | 0.040 | 3 |
| non-edit floor `dp >= 12` | 3 / 5 | 0.375 | 23 / 5 | 0.821 | 0.052 | 8 |
| non-edit floor `dp >= 10` | 4 / 5 | 0.444 | 25 / 5 | 0.833 | 0.056 | 10 |
| **non-edit floor `dp >= 8` (shipped)** | **4 / 5** | **0.444** | **28 / 5** | **0.848** | **0.063** | **13** |
| `dp >= 8` + F2 probe `max_mm = 1` | 7 / 6 | 0.538 | 28 / 11 | 0.718 | 0.063 | 12 |
| `dp >= 8` + F2 probe + discovery `mm <= 1` | 7 / 19 | 0.269 | 32 / 33 | 0.492 | 0.072 | 14 |

`dp >= 8` and `dp >= 10` tie on odd autosomes (4 / 5); `dp >= 8` is the issue's pre-registered value and is kept.
The FP count does not move for any floor: hom-ALT PASS calls rise 3 → 31, and the 16 that `hap.py` does not count as TP
are outside the confident/callable regions (`QUERY.UNK` 5 → 20); the FP list is identical and `FP.gt` stays 3.

## Whole H9A run: `a56c67e` → `f87e8b0`

| | SNP TP / FP | SNP prec / recall | Indel TP / FP | PS / phased reads / ASJ | Switch err | A-to-I / C-to-U filtered | Align+phase (16 thr) | Wall |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| main `a56c67e` (r1, r2) | 19 / 10 | 0.655 / 0.029 | 0 / 79 | 6 / 175 / 33 | 0 / 11 | 223 / 443 | 12.73 s, 12.74 s | 3:29, 3:24 |
| **branch `f87e8b0`** (r1, r2) | **32 / 10** | **0.762 / 0.048** | 0 / 79 | 6 / 175 / 33 | 0 / 11 | 223 / 443 | 12.76 s, 12.68 s | 3:20, 3:22 |
| + F2 probe | 35 / 17 | 0.673 / 0.053 | 0 / 79 | 8 / 242 / 46 | 0 / 12 | 231 / 496 | 12.89 s | 3:28 |
| + F2 probe + discovery | 39 / 52 | 0.429 / 0.059 | 0 / 79 | 20 / 523 / 94 | 0 / 14 | 404 / 793 | 12.88 s | 3:32 |

The phased VCF is byte-identical across the two repeat runs of each SHA (`afa3537f07a4` main, `b0d8aadc0400` branch).
Hom-ALT calls take no part in phasing, so phase sets, phased reads, ASJ and switch error are unchanged. No measurable time cost.

## Verdicts

| Item | Verdict |
|---|---|
| `#346` F1 (edit-like-only motif guard, non-edit floor `dp >= 8`) | **Shipped.** Held-out even: TP 17 → 28 at FP 5 → 5, precision 0.773 → 0.848 (≥ 0.80). Whole run 19/10 → 32/10. |
| `#346` F2 (`mm <= 1` flank tolerance) | **Not shipped.** Probe-only looks better on odd (7/6 vs 4/5) but fails held-out even: 28/11 = 0.718 < 0.80 for 0 extra TP. Adding discovery tolerance is worse on both halves (odd 0.269, even 0.492). One flank error is as often a read error near a real error as a real allele. |
| H9A SNP gate (precision ≥ 80 %, TP ≥ 20), whole run | Still **fails** (0.762), but moves from 0.655 towards it; the remaining 10 FP are all `0/1` calls this change does not touch. |

The issue's replay estimate (1 → 18 hom TP) is close to the measured 2 → 15.

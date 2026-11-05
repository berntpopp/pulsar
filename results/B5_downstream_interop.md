# B5_downstream_interop — Cluster Benchmark Report

- **Gate Verdict:** `PASS`
- **Git SHA:** `0bb948eb555b`
- **Binary SHA-256:** `7216c813ac67f795bc40def5cd6c58022a42d6e778bee447ea1e7ecb04d6e65a`
- **Cluster Node:** `hpc-cpu-6` (`--exclusive`)
- **Seed:** `42`

## Raw Metrics Summary

```json
{
  "hypothesis_id": "B5_downstream_interop",
  "git_sha": "0bb948eb555b",
  "seed": 42,
  "gate_passed": true,
  "checks": {
    "samtools_quickcheck_rc": 0,
    "samtools_flagstat_rc": 0,
    "samtools_flagstat_summary": [
      "8318 + 0 in total (QC-passed reads + QC-failed reads)",
      "8318 + 0 primary",
      "0 + 0 secondary",
      "0 + 0 supplementary",
      "0 + 0 duplicates",
      "0 + 0 primary duplicates",
      "7589 + 0 mapped (91.24% : N/A)",
      "7589 + 0 primary mapped (91.24% : N/A)"
    ],
    "samtools_stats_rc": 0,
    "bcftools_stats_rc": 0,
    "whatshap_stats_rc": 0,
    "whatshap_stats_summary": [
      "Phasing statistics for sample HG002 from file /tmp/pulsar_b345_46613/HG002_pulsar_germline.vcf",
      "---------------- Chromosome chr1 ----------------",
      "      Variants in VCF:       27",
      "         Heterozygous:       27    (       0    SNVs)",
      "               Phased:        0    (       0    SNVs)",
      "  Heterozygous phased:        0.0% (       0.0% SNVs)",
      "             Unphased:       27    (not considered below)",
      "           Singletons:        0    (not considered below)",
      "               Blocks:        0",
      "",
      "Block sizes (no. of variants)",
      "         Sum of sizes:        0    variants",
      "    Median block size:         nan variants",
      "   Average block size:         nan variants",
      "        Largest block:        0    variants"
    ]
  }
}
```

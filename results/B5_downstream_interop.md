# B5_downstream_interop — Cluster Benchmark Report

> **Status:** `historical v0.12.0 (f34e0e08808f)` — see [`SUMMARY.md`](SUMMARY.md) and [`docs/benchmarks/current-release.md`](../docs/benchmarks/current-release.md) for the current release.

- **Gate Verdict:** `PASS`
- **Git SHA:** `f34e0e08808f`
- **Binary SHA-256:** `f13b33183488947fae1b5548e32b3d757adcb2a6e78b3ea38658de72bff5117b`
- **Cluster Node:** `hpc-node` (`--exclusive`)
- **Seed:** `42`

## Raw Metrics Summary

```json
{
  "hypothesis_id": "B5_downstream_interop",
  "git_sha": "f34e0e08808f",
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
      "Phasing statistics for sample HG002 from file /tmp/pulsar_b345_2022260/HG002_pulsar_germline.vcf",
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

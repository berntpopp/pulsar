# B5_downstream_interop — Cluster Benchmark Report

- **Gate Verdict:** `PASS`
- **Git SHA:** `2f2150c`
- **Binary SHA-256:** `136a2f2cce8de8e38972eb00cbfa741410a0e94d8a09c3f263be59e532ef59ac`
- **Cluster Node:** `hpc-cpu-5` (`--exclusive`)
- **Seed:** `42`

## Raw Metrics Summary

```json
{
  "hypothesis_id": "B5_downstream_interop",
  "git_sha": "2f2150c",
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
      "7543 + 0 mapped (90.68% : N/A)",
      "7543 + 0 primary mapped (90.68% : N/A)"
    ],
    "samtools_stats_rc": 0,
    "bcftools_stats_rc": 0,
    "whatshap_stats_rc": 0,
    "whatshap_stats_summary": [
      "Phasing statistics for sample HG002 from file /tmp/pulsar_b345_2565925/HG002_pulsar_germline.vcf",
      "---------------- Chromosome chr1 ----------------",
      "      Variants in VCF:        5",
      "         Heterozygous:        5    (       5    SNVs)",
      "               Phased:        2    (       2    SNVs)",
      "  Heterozygous phased:       40.0% (      40.0% SNVs)",
      "             Unphased:        3    (not considered below)",
      "           Singletons:        0    (not considered below)",
      "               Blocks:        1",
      "",
      "Block sizes (no. of variants)",
      "         Sum of sizes:        2    variants",
      "    Median block size:        2.00 variants",
      "   Average block size:        2.00 variants",
      "        Largest block:        2    variants"
    ]
  }
}
```

# B5_downstream_interop — Cluster Benchmark Report

- **Gate Verdict:** `PASS`
- **Git SHA:** `82bedbc`
- **Binary SHA-256:** `d64ed0fc5613a66ff7834a2f02881a97a62e6e4a339219f56fcc95dd6021a146`
- **Cluster Node:** `hpc-cpu-5` (`--exclusive`)
- **Seed:** `42`

## Raw Metrics Summary

```json
{
  "hypothesis_id": "B5_downstream_interop",
  "git_sha": "82bedbc",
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
      "Phasing statistics for sample HG002 from file /tmp/pulsar_b345_2530370/HG002_pulsar_germline.vcf",
      "---------------- Chromosome chr1 ----------------",
      "      Variants in VCF:       63",
      "         Heterozygous:       60    (      60    SNVs)",
      "               Phased:       18    (      18    SNVs)",
      "  Heterozygous phased:       30.0% (      30.0% SNVs)",
      "             Unphased:       42    (not considered below)",
      "           Singletons:        0    (not considered below)",
      "               Blocks:        8",
      "",
      "Block sizes (no. of variants)",
      "         Sum of sizes:       18    variants",
      "    Median block size:        2.00 variants",
      "   Average block size:        2.25 variants",
      "        Largest block:        3    variants"
    ]
  }
}
```

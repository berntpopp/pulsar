//! `pulsar-io`: Streaming parsers (FASTA, paired-end FASTQ.gz, GTF, VCF) and Linux
//! `mmap` / `HugePage` (`MADV_HUGEPAGE` / `MAP_HUGETLB`) memory backing for PULSAR.

pub mod hugepage;

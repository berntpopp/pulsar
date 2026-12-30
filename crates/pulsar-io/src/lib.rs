//! `pulsar-io`: Streaming parsers (FASTA, paired-end FASTQ.gz, GTF, VCF, binary BAM v1)
//! and Linux `mmap` / `HugePage` (`MADV_HUGEPAGE` / `MAP_HUGETLB`) memory backing for pulsar.

pub mod bai;
mod bam_merge;
pub mod bam_min;
pub mod bam_sort;
pub mod bam_sort_long;
mod bam_write;
pub mod cram;
mod cram_check;
pub mod cram_sort;
pub mod error;
pub mod fasta;
pub mod fastq;
pub mod ga4gh;
pub mod gtf;
pub mod hugepage;
pub mod partial_file;
pub mod path_guard;
pub mod pidx_meta;
pub mod retry_io;
pub mod sha_writer;
mod signal_cleanup;
mod spill;
pub mod vcf;

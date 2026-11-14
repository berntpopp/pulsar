//! Native long-read RNA indel discovery regressions (`#330`, `#331`).
use pulsar_core::aligner::{IndexContig, VariantSplicedIndex};
use pulsar_core::aligner_long::LongReadAlignment;
use pulsar_core::phasing::PhasingConfig;
use pulsar_core::phasing_indel::{DiscoveredRnaIndel, discover_and_phase_rna_indels};
use pulsar_core::splicing::AlignedSpan;

const LEFT: &[u8] = b"GATTCGAGCTTAGGCTAACGTTGACCATGCAGTTCGGATACTTGCAGGTAAC";
const RIGHT: &[u8] = b"TCGGATTGCAAGCTGTACCAGTTAGGACTCGTATGCCGTAAGTCCTAGGATTGCAGT";

fn call(ref_seq: &[u8], reads: &[Vec<u8>]) -> Vec<DiscoveredRnaIndel> {
    let idx = VariantSplicedIndex::build(
        &[IndexContig {
            name: "chr1".into(),
            seq: ref_seq.to_vec(),
        }],
        &[],
        &[],
    );
    let end = u32::try_from(ref_seq.len()).unwrap_or(0);
    let alns: Vec<_> = reads
        .iter()
        .map(|r| {
            let q_end = u32::try_from(r.len()).unwrap_or(0);
            Some(LongReadAlignment {
                end,
                q_end,
                mapq: 60,
                spans: vec![AlignedSpan::new(0, end, u16::try_from(q_end).unwrap_or(0))],
                ..LongReadAlignment::default()
            })
        })
        .collect();
    let tags = vec![None; reads.len()];
    discover_and_phase_rna_indels(&idx, reads, &alns, &tags, &PhasingConfig::default())
}

/// Three ALT and three REF reads: a heterozygous site at `AF = 0.5`.
fn het(ref_seq: &[u8], alt: &[u8]) -> Vec<Vec<u8>> {
    [alt, alt, alt, ref_seq, ref_seq, ref_seq]
        .map(<[u8]>::to_vec)
        .to_vec()
}

/// A substitution inside a `(CA)n` tract must not let the shifted 9-mer probe lock onto the
/// neighbouring repeat unit and report a false `±2 bp` indel (`#330`).
#[test]
fn str_read_error_does_not_lock_onto_next_repeat_unit() {
    let ref_seq = [LEFT, &b"CA".repeat(12), RIGHT].concat();
    let str_range = LEFT.len()..LEFT.len() + 24;
    for err in str_range {
        let mut read = ref_seq.clone();
        read[err] = if read[err] == b'C' { b'G' } else { b'T' };
        let called = call(&ref_seq, &het(&ref_seq, &read));
        assert!(called.is_empty(), "substitution at {err}: {called:?}");
    }
}

/// A real 2-bp deletion of one `CA` unit is still called when the read carries it (`#330`).
#[test]
fn true_str_unit_deletion_is_still_called() {
    let ref_seq = [LEFT, &b"CA".repeat(6), RIGHT].concat();
    let read = [LEFT, &b"CA".repeat(5), RIGHT].concat();
    let called = call(&ref_seq, &het(&ref_seq, &read));
    assert_eq!(called.len(), 1, "{called:?}");
    assert_eq!(called[0].delta_len, -2);
    let two_alt = [&read, &read, &ref_seq, &ref_seq, &ref_seq].map(Clone::clone);
    assert!(
        call(&ref_seq, &two_alt).is_empty(),
        "ALT = 2 indels are not called (#331)"
    );
}

/// Reads that overlap the site but never pass the exact 9-mer anchor walk (here: unanchorable
/// complement-base garbage) must not count toward `DP`/`REF` (`#331`).
#[test]
fn unanchored_reads_do_not_inflate_indel_depth() {
    let ref_seq = [LEFT, &b"CA".repeat(6), RIGHT].concat();
    let alt = [LEFT, &b"CA".repeat(5), RIGHT].concat();
    let junk: Vec<u8> = ref_seq
        .iter()
        .map(|&b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            _ => b'A',
        })
        .collect();
    let mut reads = het(&ref_seq, &alt);
    reads.extend([junk.clone(), junk.clone(), junk]);
    let called = call(&ref_seq, &reads);
    assert_eq!(called.len(), 1, "{called:?}");
    assert_eq!(
        (called[0].depth, called[0].ref_count, called[0].alt_count),
        (6, 3, 3)
    );
}

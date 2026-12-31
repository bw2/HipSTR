//! Removes adapter sequences from reads.

use crate::bam_io::BamAlignment;
use crate::number_format::General;

/// The minimum overlap between a read and an adapter
const MIN_OVERLAP: usize = 5;
/// One mismatch is allowed if it is at most this fraction of the overlap
const MAX_ERROR_RATE: f64 = 0.15;

/// The starts of the TruSeq and Nextera adapters, which cover most whole-genome and exome experiments. Longer sequences
/// would hardly be more specific, but less sensitive, as only one mismatch is allowed.
const READ_1_ADAPTERS: [&[u8]; 2] = [b"AGATCGGAAGAGCAC", b"CTGTCTCTTATACAC"];
const READ_2_ADAPTERS: [&[u8]; 2] = [b"AGATCGGAAGAGCGT", b"CTGTCTCTTATACAC"];

/// Numbers of trimmed bases, trimmed reads and all reads.
#[derive(Default)]
struct Counts {
    trimmed_bases: usize,
    trimmed_reads: usize,
    reads: usize,
}

/// Trims reads and counts what it trimmed at the current locus, for first and second mates.
#[derive(Default)]
pub struct AdapterTrimmer {
    counts: [Counts; 2],
}

impl AdapterTrimmer {
    pub fn trim(&mut self, alignment: &mut BamAlignment) {
        if alignment.bases.is_empty() {
            return;
        }
        let second_mate = alignment.is_paired() && !alignment.is_first_mate();
        assert!(!second_mate || alignment.is_second_mate());
        let adapters = if second_mate { READ_2_ADAPTERS } else { READ_1_ADAPTERS };
        let trimmed = if alignment.is_reverse_strand() {
            let trimmed =
                adapters.iter().map(|adapter| five_prime_overlap(&alignment.bases, &reverse_complement(adapter))).max();
            let trimmed = trimmed.unwrap_or(0);
            if trimmed > 0 {
                alignment.trim_bases(trimmed, 0);
            }
            trimmed
        } else {
            let trimmed =
                adapters.iter().map(|adapter| three_prime_overlap(&alignment.bases, adapter)).max().unwrap_or(0);
            if trimmed > 0 {
                alignment.trim_bases(0, trimmed);
            }
            trimmed
        };
        let counts = &mut self.counts[second_mate as usize];
        counts.trimmed_bases += trimmed;
        counts.trimmed_reads += (trimmed > 0) as usize;
        counts.reads += 1;
    }

    /// Describes what was trimmed since the last call.
    pub fn take_summary(&mut self) -> String {
        let mut summary = "Adapter trimming removed".to_string();
        for (counts, mate) in std::mem::take(&mut self.counts).iter().zip(["R1", "R2"]) {
            let percent =
                if counts.reads == 0 { 0.0 } else { 100.0 * counts.trimmed_reads as f64 / counts.reads as f64 };
            summary += &format!(
                "\n\t{} likely adapter bases from {}/{} {mate} reads ({}%)",
                counts.trimmed_bases,
                counts.trimmed_reads,
                counts.reads,
                General(percent, 2)
            );
        }
        summary
    }
}

fn reverse_complement(bases: &[u8]) -> Vec<u8> {
    let complement = |base: &u8| match base {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        _ => b'A',
    };
    bases.iter().rev().map(complement).collect()
}

/// Whether two sequences of the same length match, with one mismatch allowed if they are long enough.
fn matches_adapter(bases: &[u8], adapter: &[u8]) -> bool {
    let max_mismatches = (1.0 / (bases.len() as f64) < MAX_ERROR_RATE) as usize;
    let mismatches = bases.iter().zip(adapter).filter(|(a, b)| !a.eq_ignore_ascii_case(b));
    mismatches.take(max_mismatches + 1).count() <= max_mismatches
}

/// The number of bases at the start of a read up to the end of an adapter in it. The adapter can start before the read.
fn five_prime_overlap(bases: &[u8], adapter: &[u8]) -> usize {
    (MIN_OVERLAP..=bases.len())
        .rev()
        .find(|&end| {
            let overlap = adapter.len().min(end);
            matches_adapter(&bases[end - overlap..end], &adapter[adapter.len() - overlap..])
        })
        .unwrap_or(0)
}

/// The number of bases at the end of a read from the start of an adapter in it. The adapter can end after the read.
fn three_prime_overlap(bases: &[u8], adapter: &[u8]) -> usize {
    (MIN_OVERLAP..=bases.len())
        .rev()
        .find(|&length| {
            let start = bases.len() - length;
            let overlap = adapter.len().min(length);
            matches_adapter(&bases[start..start + overlap], &adapter[..overlap])
        })
        .unwrap_or(0)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn finds_adapters_that_overlap_the_end_of_a_read() {
        let adapter = READ_1_ADAPTERS[0];
        assert_eq!(three_prime_overlap(b"CCCCCCCCCCAGATC", adapter), 5);
        assert_eq!(three_prime_overlap(b"CCCCCCCCCCAGAT", adapter), 0);
        // One mismatch needs an overlap of at least 7 bases
        assert_eq!(three_prime_overlap(b"CCCCCCCCCCAGTTCGG", adapter), 7);
        assert_eq!(three_prime_overlap(b"CCCCCCCCCCAGTTCG", adapter), 0);
        // The adapter is completely inside of the read
        assert_eq!(three_prime_overlap(b"TTTTAGATCGGAAGAGCACCCCC", adapter), 19);
    }

    #[test]
    fn finds_reversed_adapters_at_the_start_of_a_read() {
        let adapter = reverse_complement(READ_1_ADAPTERS[0]);
        assert_eq!(adapter, b"GTGCTCTTCCGATCT");
        assert_eq!(five_prime_overlap(b"GATCTCCCCCCCC", &adapter), 5);
        assert_eq!(five_prime_overlap(b"CCGTTCTCCCCCCCC", &adapter), 7);
        assert_eq!(five_prime_overlap(b"AAGTGCTCTTCCGATCTCCCC", &adapter), 17);
    }
}

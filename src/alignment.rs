//! Alignments of reads relative to the reference genome.

use crate::bam_io::{BamAlignment, CigarOp};
use crate::needleman_wunsch;

/// How far the reference window for a realignment extends past both ends of the original alignment
const ALIGN_WINDOW_WIDTH: i32 = 75;

/// The alignment of a read. The CIGAR operations of alignments to the reference tell matches ('=') from mismatches ('X').
/// Those of alignments to a haplotype, which are converted to the reference, have 'M' for both.
#[derive(Clone, Default)]
pub struct Alignment {
    pub name: String,
    pub start: i32,
    /// The last aligned position
    pub stop: i32,
    pub is_reverse_strand: bool,
    pub cigar: Vec<CigarOp>,
    pub sequence: Vec<u8>,
    /// Phred+33 characters
    pub qualities: Vec<u8>,
    /// The aligned bases, with '-' for each deleted base
    pub aligned_bases: Vec<u8>,
    /// Whether the read is good enough to find alleles in it
    pub use_for_haplotypes: bool,
}

impl Alignment {
    /// Checks that the CIGAR operations cover the whole sequence.
    pub fn check_cigar(&self) {
        let num_bases: i32 = self.cigar.iter().filter(|op| !matches!(op.kind, b'D' | b'H')).map(|op| op.length).sum();
        assert!(num_bases as usize == self.sequence.len(), "CIGAR check failed for read {}", self.name);
    }
}

/// Aligns a read again with Needleman-Wunsch, to the part of the reference around its original alignment.
pub fn realign(read: &BamAlignment, reference: &[u8]) -> Alignment {
    let window_start = (read.position - ALIGN_WINDOW_WIDTH - 1).max(0);
    let window_stop = (read.end_position + ALIGN_WINDOW_WIDTH - 1).min(reference.len() as i32 - 1);
    let pair = needleman_wunsch::align(&reference[window_start as usize..=window_stop as usize], &read.bases, false);

    let count_gaps = |aligned: &[u8]| aligned.iter().take_while(|&&base| base == b'-').count();
    let count_end_gaps = |aligned: &[u8]| aligned.iter().rev().take_while(|&&base| base == b'-').count();
    let start = window_start + count_gaps(&pair.read) as i32;
    let ref_length: i32 = pair.cigar.iter().filter(|op| op.kind != b'I').map(|op| op.length).sum();

    // Bases past the ends of the window are removed from the read
    let (head_clip, tail_clip) = (count_gaps(&pair.reference), count_end_gaps(&pair.reference));
    assert_eq!(read.bases.len(), read.qualities.len(), "Lengths of sequence and quality strings don't match");
    let kept = head_clip..read.bases.len() - tail_clip;
    let first_column = head_clip + count_gaps(&pair.read);
    let last_column = pair.read.len() - count_end_gaps(&pair.read) - tail_clip;
    Alignment {
        name: read.name(),
        start,
        stop: start + ref_length - 1,
        is_reverse_strand: read.is_reverse_strand(),
        cigar: clip_cigar(&pair.cigar, head_clip as i32, tail_clip as i32),
        sequence: read.bases[kept.clone()].to_ascii_uppercase(),
        qualities: read.qualities[kept].to_vec(),
        aligned_bases: pair.read[first_column..last_column].to_ascii_uppercase(),
        use_for_haplotypes: false,
    }
}

fn clip_cigar(cigar: &[CigarOp], mut head: i32, mut tail: i32) -> Vec<CigarOp> {
    let mut last = cigar.len() - 1;
    while last > 0 && tail > cigar[last].length {
        tail -= cigar[last].length;
        last -= 1;
    }
    let mut clipped = Vec::with_capacity(last + 1);
    for op in &cigar[..last] {
        let removed = head.min(op.length);
        head -= removed;
        if op.length > removed {
            clipped.push(CigarOp::new(op.kind, op.length - removed));
        }
    }
    let op = cigar[last];
    assert!(head + tail <= op.length, "Can't trim CIGAR character as the trim amount exceeds the CIGAR's length");
    if head + tail < op.length {
        clipped.push(CigarOp::new(op.kind, op.length - head - tail));
    }
    clipped
}

/// Converts an alignment that only has matches and mismatches, without aligning the read again.
pub fn convert_ungapped(read: &BamAlignment, reference: &[u8]) -> Alignment {
    let sequence = read.bases.to_ascii_uppercase();
    let ref_bases = &reference[read.position as usize..read.end_position as usize];
    assert_eq!(sequence.len(), ref_bases.len());
    let mut cigar = Vec::new();
    let mut offset = 0;
    for op in &read.cigar {
        let columns = offset..offset + op.length as usize;
        let matches: Vec<bool> = sequence[columns.clone()]
            .iter()
            .zip(&ref_bases[columns])
            .map(|(a, b)| *a == b.to_ascii_uppercase())
            .collect();
        cigar.extend(
            matches.chunk_by(|a, b| a == b).map(|run| CigarOp::new(if run[0] { b'=' } else { b'X' }, run.len() as i32)),
        );
        offset += op.length as usize;
    }
    Alignment {
        name: read.name(),
        start: read.position,
        stop: read.end_position - 1,
        is_reverse_strand: read.is_reverse_strand(),
        cigar,
        aligned_bases: sequence.clone(),
        sequence,
        qualities: read.qualities.clone(),
        use_for_haplotypes: false,
    }
}

fn is_match(kind: u8) -> bool {
    matches!(kind, b'M' | b'=' | b'X')
}

/// The number of inserted minus deleted bases of an alignment within a region, or None if the alignment doesn't cover the
/// region or has clipped or inserted bases at the end of the alignment directly next to it.
pub fn length_difference(cigar: &[CigarOp], start: i32, region_start: i32, region_end: i32) -> Option<i32> {
    assert!(start >= 0 && region_end >= region_start);
    let ref_length = |op: &CigarOp| if is_match(op.kind) || op.kind == b'D' { op.length } else { 0 };
    let end = start + cigar.iter().map(ref_length).sum::<i32>();
    if region_start < start || region_end >= end {
        return None;
    }

    // The last match that starts before the region
    let (mut position, mut index, mut first) = (start, 0, 0);
    while position < region_start && index < cigar.len() {
        position += ref_length(&cigar[index]);
        if is_match(cigar[index].kind) {
            first = index;
        }
        index += 1;
    }
    if first == 0 && !is_match(cigar[0].kind) {
        return None;
    }

    // The first match that ends after the region
    let (mut position, mut index, mut last) = (end, cigar.len(), cigar.len() - 1);
    while position > region_end && index > 0 {
        index -= 1;
        position -= ref_length(&cigar[index]);
        if is_match(cigar[index].kind) {
            last = index;
        }
    }
    if last == cigar.len() - 1 && !is_match(cigar[last].kind) {
        return None;
    }

    Some(
        cigar
            .get(first..=last)
            .unwrap_or(&[])
            .iter()
            .map(|op| match op.kind {
                b'I' => op.length,
                b'D' => -op.length,
                _ => 0,
            })
            .sum(),
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bam_io::cigar_string;

    fn cigar(text: &str) -> Vec<CigarOp> {
        let mut length = 0;
        let mut ops = Vec::new();
        for byte in text.bytes() {
            if byte.is_ascii_digit() {
                length = 10 * length + (byte - b'0') as i32;
            } else {
                ops.push(CigarOp::new(byte, std::mem::take(&mut length)));
            }
        }
        ops
    }

    #[test]
    fn length_differences_only_count_indels_in_the_region() {
        let ops = cigar("5S20M4I20M2D30M");
        assert_eq!(length_difference(&ops, 100, 110, 130), Some(4));
        assert_eq!(length_difference(&ops, 100, 110, 150), Some(2));
        assert_eq!(length_difference(&ops, 100, 125, 135), Some(0));
        assert_eq!(length_difference(&ops, 100, 90, 130), None);
        assert_eq!(length_difference(&ops, 100, 110, 172), None);
        // The region starts at the first aligned base, with and without clipped bases before it
        assert_eq!(length_difference(&ops, 100, 100, 110), None);
        assert_eq!(length_difference(&ops[1..], 100, 100, 110), Some(0));
    }

    #[test]
    fn clipping_removes_whole_and_partial_operations() {
        assert_eq!(cigar_string(&clip_cigar(&cigar("3I10=2X8=4I"), 3, 4)), "10=2X8=");
        assert_eq!(cigar_string(&clip_cigar(&cigar("3I10=2X8=4I"), 5, 6)), "8=2X6=");
        assert_eq!(cigar_string(&clip_cigar(&cigar("20="), 5, 6)), "9=");
    }
}

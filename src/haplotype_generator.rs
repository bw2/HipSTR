//! Finds the candidate alleles of a repeat in the alignments of the reads.

use std::collections::{BTreeMap, BTreeSet};
use std::rc::Rc;

use crate::alignment::Alignment;
use crate::haplotype::{HapBlock, RepeatInfo, NUM_BLOCKS};
use crate::region::Region;
use crate::stutter_model::StutterModel;

/// The region in which alleles are extracted from reads extends this far past the repeat on both sides, to include nearby
/// indels
const PADDING: i32 = 5;
/// The smallest and largest numbers of bases of the reference next to the repeat block that haplotypes include
const MIN_FLANK_LENGTH: i32 = 10;
pub const MAX_FLANK_LENGTH: i32 = 35;

/// An allele is a candidate if it has more than these fractions of the reads or of the samples
const MIN_FRACTION_READS: f64 = 0.05;
const MIN_FRACTION_SAMPLES: f64 = 0.05;
/// An allele is also a candidate if it has at least this many reads and this fraction of the reads of one sample
const MIN_READS_STRONG_SAMPLE: i32 = 2;
const MIN_FRACTION_STRONG_SAMPLE: f64 = 0.2;

const NEAR_CHROMOSOME_END: &str = "Haplotype blocks are too near to the chromosome ends";

/// The first and the last position covered by any of the alignments.
fn alignment_bounds<'a>(alignments: impl Iterator<Item = &'a Alignment>) -> (i32, i32) {
    alignments.fold((i32::MAX, i32::MIN), |(start, stop), read| (start.min(read.start), stop.max(read.stop)))
}

/// Finds candidate alleles in the alignments, or returns the reason why there are none. The alignments are sorted by sample.
pub fn blocks_from_alignments(
    region: &Region,
    chrom_seq: &[u8],
    alignments: &[Alignment],
    sample_of_read: &[usize],
    stutter_model: StutterModel,
) -> Result<[HapBlock; NUM_BLOCKS], &'static str> {
    let margin = MAX_FLANK_LENGTH + PADDING;
    if region.start < margin || (region.stop + margin) as usize > chrom_seq.len() {
        return Err(NEAR_CHROMOSOME_END);
    }
    let usable = || alignments.iter().zip(sample_of_read).filter(|(read, _)| read.use_for_haplotypes);
    let (first, last) = alignment_bounds(usable().map(|(read, _)| read));
    let (start, end) = (region.start - PADDING, region.stop + PADDING);
    // Without any usable read, HipSTR's sums overflow and it continues with the reference allele
    if first.wrapping_add(5) >= start || last.wrapping_sub(5) <= end {
        return Err("No spanning alignments");
    }

    let mut reads_by_sample: BTreeMap<usize, Vec<Vec<u8>>> = BTreeMap::new();
    for (read, &sample) in usable() {
        if let Some(sequence) = extract_sequence(read, start, end) {
            reads_by_sample.entry(sample).or_default().push(sequence);
        }
    }
    let reference = chrom_seq[start as usize..end as usize].to_ascii_uppercase();
    let sequences = candidate_sequences(reference, reads_by_sample.values());
    let (left_trim, right_trim) = shared_ends(&sequences, 3 * region.period as usize);
    let trimmed = sequences.into_iter().map(|sequence| sequence[left_trim..sequence.len() - right_trim].to_vec());
    let (start, end) = (start + left_trim as i32, end - right_trim as i32);
    Ok(add_flanks(start, end, trimmed, chrom_seq, alignments, stutter_model))
}

/// Uses given alleles that start at a certain position. The first one is the reference allele.
pub fn blocks_from_alleles(
    start: i32,
    alleles: &[Vec<u8>],
    chrom_seq: &[u8],
    alignments: &[Alignment],
    stutter_model: StutterModel,
) -> Result<[HapBlock; NUM_BLOCKS], &'static str> {
    let end = start + alleles[0].len() as i32;
    assert!(alleles[0].eq_ignore_ascii_case(&chrom_seq[start as usize..end as usize]));
    if start < MAX_FLANK_LENGTH || (end + MAX_FLANK_LENGTH) as usize >= chrom_seq.len() {
        return Err(NEAR_CHROMOSOME_END);
    }
    let sequences = alleles.iter().map(|allele| allele.to_ascii_uppercase());
    Ok(add_flanks(start, end, sequences, chrom_seq, alignments, stutter_model))
}

/// Adds blocks for the sequences to the left and right, as far as the alignments reach within certain limits.
fn add_flanks(
    start: i32,
    end: i32,
    sequences: impl Iterator<Item = Vec<u8>>,
    chrom_seq: &[u8],
    alignments: &[Alignment],
    stutter_model: StutterModel,
) -> [HapBlock; NUM_BLOCKS] {
    let (first, last) = alignment_bounds(alignments.iter());
    let left_start = first.max(start - MAX_FLANK_LENGTH).min(start - MIN_FLANK_LENGTH);
    let right_end = last.min(end + MAX_FLANK_LENGTH).max(end + MIN_FLANK_LENGTH);
    let flank = |start: i32, end: i32| {
        HapBlock::new(start, end, [chrom_seq[start as usize..end as usize].to_ascii_uppercase()], None)
    };
    let repeat = RepeatInfo { stutter_model: Rc::new(stutter_model), left_align: true };
    [flank(left_start, start), HapBlock::new(start, end, sequences, Some(repeat)), flank(end, right_end)]
}

/// The bases of a read in a region, including insertions at both ends of the region. None if the alignment doesn't extend past
/// both ends.
fn extract_sequence(read: &Alignment, start: i32, end: i32) -> Option<Vec<u8>> {
    if read.start >= start || read.stop <= end {
        return None;
    }
    let mut sequence = Vec::new();
    let (mut position, mut column) = (read.start, 0);
    for op in &read.cigar {
        if position > end {
            break;
        }
        let (first, last) = if op.kind == b'I' {
            if position < start {
                (0, 0)
            } else {
                (0, op.length)
            }
        } else {
            ((start - position).clamp(0, op.length), (end - position).clamp(0, op.length))
        };
        if op.kind != b'D' {
            sequence.extend(&read.aligned_bases[column + first as usize..column + last as usize]);
        }
        column += op.length as usize;
        position += if op.kind == b'I' { 0 } else { op.length };
    }
    Some(sequence)
}

/// Selects the alleles with enough reads. The reference allele is the first one, and the others are sorted by length and
/// sequence.
fn candidate_sequences<'a>(reference: Vec<u8>, samples: impl Iterator<Item = &'a Vec<Vec<u8>>>) -> Vec<Vec<u8>> {
    let mut read_counts: BTreeMap<&[u8], i32> = BTreeMap::new();
    let mut sample_counts: BTreeMap<&[u8], f64> = BTreeMap::new();
    let mut candidates: BTreeSet<(usize, &[u8])> = BTreeSet::new();
    let (mut num_reads, mut num_samples) = (0, 0);
    for reads in samples {
        num_reads += reads.len();
        num_samples += 1;
        let mut counts: BTreeMap<&[u8], i32> = BTreeMap::new();
        reads.iter().for_each(|sequence| *counts.entry(sequence).or_default() += 1);
        for (sequence, count) in counts {
            if count >= MIN_READS_STRONG_SAMPLE && count as f64 >= MIN_FRACTION_STRONG_SAMPLE * reads.len() as f64 {
                candidates.insert((sequence.len(), sequence));
            }
            *read_counts.entry(sequence).or_default() += count;
            *sample_counts.entry(sequence).or_default() += count as f64 / reads.len() as f64;
        }
    }
    for (sequence, sample_count) in sample_counts {
        if sample_count > MIN_FRACTION_SAMPLES * num_samples as f64
            || read_counts[sequence] as f64 > MIN_FRACTION_READS * num_reads as f64
        {
            candidates.insert((sequence.len(), sequence));
        }
    }
    candidates.remove(&(reference.len(), &reference[..]));
    let others: Vec<Vec<u8>> = candidates.into_iter().map(|(_, sequence)| sequence.to_vec()).collect();
    std::iter::once(reference).chain(others).collect()
}

/// The numbers of bases to remove from the start and from the end of all sequences. They have to be the same in all sequences,
/// and the shortest sequence keeps `ideal_min_length` bases if it is that long.
fn shared_ends(sequences: &[Vec<u8>], ideal_min_length: usize) -> (usize, usize) {
    let min_length = sequences.iter().map(Vec::len).min().unwrap_or(0);
    let Some(max_trim) = min_length.checked_sub(ideal_min_length).filter(|&max_trim| max_trim > 0) else {
        return (0, 0);
    };
    let reference = &sequences[0];
    let count_shared = |base_of: fn(&[u8], usize) -> u8| {
        // Not past the padding
        let limit = max_trim.min(PADDING as usize).min(min_length.saturating_sub(PADDING as usize));
        (0..limit).take_while(|&i| sequences.iter().all(|other| base_of(other, i) == base_of(reference, i))).count()
    };
    let max_left = count_shared(|sequence, i| sequence[i]);
    let max_right = count_shared(|sequence, i| sequence[sequence.len() - 1 - i]);

    // Remove as much as possible, and similar amounts from both ends
    let both = max_left.min(max_right);
    if min_length - 2 * both <= ideal_min_length {
        let excess = ideal_min_length - (min_length - 2 * both);
        // The right end gives up the first base
        (both - excess / 2, both - excess.div_ceil(2))
    } else if max_left > max_right {
        (max_left.min(max_trim - max_right), max_right)
    } else {
        (max_left, max_right.min(max_trim - max_left))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bam_io::CigarOp;

    #[test]
    fn insertions_at_both_ends_of_the_region_are_included() {
        let read = Alignment {
            start: 100,
            stop: 111,
            cigar: [(b'=', 4), (b'I', 2), (b'=', 2), (b'D', 1), (b'=', 1), (b'I', 1), (b'=', 4)]
                .map(|(kind, length)| CigarOp::new(kind, length))
                .to_vec(),
            aligned_bases: b"AAAACCGG-TCAAAA".to_vec(),
            ..Alignment::default()
        };
        assert_eq!(extract_sequence(&read, 104, 108).unwrap(), b"CCGGTC");
        assert_eq!(extract_sequence(&read, 105, 107).unwrap(), b"G");
        assert_eq!(extract_sequence(&read, 102, 110).unwrap(), b"AACCGGTCAA");
        assert_eq!(extract_sequence(&read, 100, 108), None);
        assert_eq!(extract_sequence(&read, 104, 111), None);
    }

    #[test]
    fn trimming_keeps_the_ideal_length() {
        let sequences = |texts: &[&str]| texts.iter().map(|text| text.as_bytes().to_vec()).collect::<Vec<_>>();
        assert_eq!(shared_ends(&sequences(&["AAAAACGCGCGTTTTT"]), 6), (5, 5));
        assert_eq!(shared_ends(&sequences(&["AAAAACGCGTTTTT"]), 6), (4, 4));
        assert_eq!(shared_ends(&sequences(&["AAAAACGCGTTTTT"]), 7), (4, 3));
        assert_eq!(shared_ends(&sequences(&["AAAAACGCGTTTTT", "AATAACGCGTTTTT"]), 6), (2, 5));
        assert_eq!(shared_ends(&sequences(&["AAAAACGTTTTT"]), 12), (0, 0));
    }
}

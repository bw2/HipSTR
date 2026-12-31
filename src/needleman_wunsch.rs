//! Needleman-Wunsch alignment of a read to a stretch of the reference, or of one haplotype to another.

use crate::bam_io::CigarOp;

const MATCH: f32 = 2.0;
const MISMATCH: f32 = -2.0;
const GAP_OPEN: f32 = 5.0;
const GAP_EXTEND: f32 = 0.125;
/// Large value used to penalize impossible configurations
const LARGE: f32 = 1000000.0;

/// Scores for pairs of bases in the order A, C, G, T, N. N matches every base.
const SCORES: [[f32; 5]; 5] = [
    [MATCH, MISMATCH, MISMATCH, MISMATCH, MATCH],
    [MISMATCH, MATCH, MISMATCH, MISMATCH, MATCH],
    [MISMATCH, MISMATCH, MATCH, MISMATCH, MATCH],
    [MISMATCH, MISMATCH, MISMATCH, MATCH, MATCH],
    [MATCH, MATCH, MATCH, MATCH, MATCH],
];

/// What the last column of an alignment contains: a base of both sequences, or a base of one of them and a gap in the other.
type State = u8;
const BOTH: State = 0;
const REF_ONLY: State = 1;
const READ_ONLY: State = 2;

fn base_index(base: u8) -> usize {
    match base.to_ascii_uppercase() {
        b'A' => 0,
        b'C' => 1,
        b'G' => 2,
        b'T' => 3,
        b'N' => 4,
        other => {
            eprintln!("WARNING: Invalid character '{}' in read", other as char);
            4
        }
    }
}

/// The highest of three scores and its state. The order of the comparisons decides which of several equal scores wins.
/// Has no branches, so that the compiler can vectorize loops with it.
#[inline(always)]
fn best_state(both: f32, ref_only: f32, read_only: f32) -> (f32, State) {
    let (gap, gap_state) = if ref_only > read_only { (ref_only, REF_ONLY) } else { (read_only, READ_ONLY) };
    if both >= gap {
        (both, BOTH)
    } else {
        (gap, gap_state)
    }
}

/// An alignment of two sequences, with '-' in place of missing bases.
pub struct AlignedPair {
    pub reference: Vec<u8>,
    pub read: Vec<u8>,
    /// Operations of the types '=', 'X', 'I' and 'D' between the first and the last base of the read
    pub cigar: Vec<CigarOp>,
}

/// The scores of alignments that end in each cell of a row, by the state of the last column.
#[derive(Clone)]
struct Row {
    both: Vec<f32>,
    ref_only: Vec<f32>,
    read_only: Vec<f32>,
}

/// Aligns a complete read. The parts of the reference before and after the read cost nothing, unless
/// `penalize_reference_ends` is set.
///
/// All scores are multiples of 1/8 below 2^21, so there are no rounding errors, and the order of the operations doesn't matter.
pub fn align(reference: &[u8], read: &[u8], penalize_reference_ends: bool) -> AlignedPair {
    let ref_bases: Vec<usize> = reference.iter().map(|&base| base_index(base)).collect();
    // The scores of all bases of the reference for each possible base of the read
    let scores = SCORES.map(|scores| ref_bases.iter().map(|&base| scores[base]).collect::<Vec<f32>>());
    let extensions: Vec<f32> = (0..reference.len()).map(|length| length as f32 * GAP_EXTEND).collect();
    let (num_columns, width) = (reference.len(), reference.len() + 1);

    // Rows are positions in the read, columns are positions in the reference
    let mut previous = Row { both: vec![-LARGE; width], ref_only: vec![-LARGE; width], read_only: vec![-LARGE; width] };
    previous.both[0] = 0.0;
    for (score, extension) in previous.ref_only[1..].iter_mut().zip(&extensions) {
        *score = if penalize_reference_ends { -GAP_OPEN - extension } else { 0.0 };
    }
    let mut current = previous.clone();
    // For each cell, the state before the last column for alignments that end in each of the three states, with 2 bits each
    let mut origins = vec![0_u8; width * (read.len() + 1)];
    for (row, &read_base) in read.iter().enumerate().map(|(i, base)| (i + 1, base)) {
        let row_origins = &mut origins[row * width..][..width];
        current.both[0] = -LARGE;
        current.ref_only[0] = -LARGE;
        current.read_only[0] = -GAP_OPEN - (row - 1) as f32 * GAP_EXTEND;
        row_origins[0] = READ_ONLY << (2 * READ_ONLY);
        fill_from_previous_row(&previous, &mut current, &scores[base_index(read_base)], &mut row_origins[1..]);
        fill_from_same_row(&mut current, &extensions, &mut row_origins[1..], num_columns);
        std::mem::swap(&mut previous, &mut current);
    }

    let (end_column, end_state) = best_end(&previous, penalize_reference_ends);
    trace_back(reference, read, &origins, end_column, end_state)
}

/// Calculates the scores of the two states that only depend on the previous row.
fn fill_from_previous_row(previous: &Row, current: &mut Row, scores: &[f32], origins: &mut [u8]) {
    let length = scores.len();
    let origins = &mut origins[..length];
    let (both, ref_only, read_only) =
        (&previous.both[..length], &previous.ref_only[..length], &previous.read_only[..length]);
    let output = &mut current.both[1..=length];
    for i in 0..length {
        let (score, origin) = best_state(both[i], ref_only[i], read_only[i]);
        output[i] = score + scores[i];
        origins[i] = origin;
    }
    let (both, ref_only, read_only) =
        (&previous.both[1..=length], &previous.ref_only[1..=length], &previous.read_only[1..=length]);
    let output = &mut current.read_only[1..=length];
    for i in 0..length {
        let (score, origin) = best_state(both[i] - GAP_OPEN, ref_only[i] - GAP_OPEN, read_only[i] - GAP_EXTEND);
        output[i] = score;
        origins[i] |= origin << (2 * READ_ONLY);
    }
}

/// Calculates the scores of the state that depends on the cell to the left, given those of the other states.
fn fill_from_same_row(current: &mut Row, extensions: &[f32], origins: &mut [u8], length: usize) {
    let (both, read_only) = (&current.both[..length], &current.read_only[..length]);
    // The best gap that ends in a column could start at any earlier one. Adding what a gap costs up to each start makes all of
    // them comparable, so that a running maximum is enough.
    let mut best = -2.0 * LARGE;
    for i in 0..length {
        let opened = both[i].max(read_only[i]) - GAP_OPEN + extensions[i];
        best = if opened > best { opened } else { best };
        current.ref_only[i + 1] = best - extensions[i];
    }
    let ref_only = &current.ref_only[..length];
    let origins = &mut origins[..length];
    for i in 0..length {
        let (_, origin) = best_state(both[i] - GAP_OPEN, ref_only[i] - GAP_EXTEND, read_only[i] - GAP_OPEN);
        origins[i] |= origin << (2 * REF_ONLY);
    }
}

/// The column and the state in which the best alignment ends, given the scores of the last row.
fn best_end(last_row: &Row, penalize_reference_ends: bool) -> (usize, State) {
    let last_column = last_row.both.len() - 1;
    let mut best = (-LARGE, 0, BOTH);
    for column in if penalize_reference_ends { last_column } else { 0 }..=last_column {
        // Of several equal scores, the last aligned pair of bases wins, but only the first gap
        if last_row.both[column] >= best.0 {
            best = (last_row.both[column], column, BOTH);
        }
        if last_row.ref_only[column] > best.0 {
            best = (last_row.ref_only[column], column, REF_ONLY);
        }
        if last_row.read_only[column] > best.0 {
            best = (last_row.read_only[column], column, READ_ONLY);
        }
    }
    (best.1, best.2)
}

fn trace_back(reference: &[u8], read: &[u8], origins: &[u8], end_column: usize, end_state: State) -> AlignedPair {
    let width = reference.len() + 1;
    let (mut row, mut column, mut state) = (read.len(), end_column, end_state);
    let mut aligned_ref: Vec<u8> = reference[end_column..].iter().rev().copied().collect();
    let mut aligned_read = vec![b'-'; aligned_ref.len()];
    let mut operations: Vec<u8> = Vec::with_capacity(read.len() + 16);
    while row > 0 {
        let origin = origins[row * width + column] >> (2 * state) & 3;
        match state {
            BOTH => {
                let (ref_base, read_base) = (reference[column - 1], read[row - 1]);
                aligned_ref.push(ref_base);
                aligned_read.push(read_base);
                operations.push(if base_index(ref_base) == base_index(read_base) { b'=' } else { b'X' });
                row -= 1;
                column -= 1;
            }
            REF_ONLY => {
                aligned_ref.push(reference[column - 1]);
                aligned_read.push(b'-');
                operations.push(b'D');
                column -= 1;
            }
            _ => {
                aligned_ref.push(b'-');
                aligned_read.push(read[row - 1]);
                operations.push(b'I');
                row -= 1;
            }
        }
        state = origin;
    }
    aligned_ref.extend(reference[..column].iter().rev());
    aligned_read.resize(aligned_ref.len(), b'-');

    aligned_ref.reverse();
    aligned_read.reverse();
    operations.reverse();
    let cigar = operations.chunk_by(|a, b| a == b).map(|run| CigarOp::new(run[0], run.len() as i32)).collect();
    AlignedPair { reference: aligned_ref, read: aligned_read, cigar }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bam_io::cigar_string;

    fn aligned(reference: &[u8], read: &[u8], penalize_reference_ends: bool) -> (String, String, String) {
        let pair = align(reference, read, penalize_reference_ends);
        (String::from_utf8(pair.reference).unwrap(), String::from_utf8(pair.read).unwrap(), cigar_string(&pair.cigar))
    }

    #[test]
    fn reference_ends_are_free_unless_penalized() {
        let (reference, read, cigar) = aligned(b"TTTACGTACCGGTTT", b"ACGTACCGG", false);
        assert_eq!((&*reference, &*read, &*cigar), ("TTTACGTACCGGTTT", "---ACGTACCGG---", "9="));
        let (reference, read, cigar) = aligned(b"ACGTACGG", b"ACGTACG", true);
        assert_eq!((&*reference, &*read, &*cigar), ("ACGTACGG", "ACGTAC-G", "6=1D1="));
    }

    #[test]
    fn equal_scores_are_resolved_in_a_fixed_order() {
        // The read fits at two positions, and the last one wins
        assert_eq!(aligned(b"ACGTTTACGT", b"ACGT", false).1, "------ACGT");
        // The gap could be at several positions of the repeat
        assert_eq!(aligned(b"GGCATATATATCCGG", b"GGCATATATCCGG", true).1, "GGC--ATATATCCGG");
    }

    #[test]
    fn mismatches_and_insertions() {
        assert_eq!(aligned(b"AAGGCCTTGACA", b"AAGGACTTGACA", false).2, "4=1X7=");
        assert_eq!(aligned(b"ACGGTCATGCAA", b"ACGGTCGGGATGCAA", false).2, "6=3I6=");
    }
}

//! Alignment of reads to haplotypes with a hidden Markov model that allows for PCR stutter in the repeat.

use std::cmp::Ordering;
use std::sync::LazyLock;

use crate::alignment::Alignment;
use crate::bam_io::CigarOp;
use crate::base_quality::BaseQuality;
use crate::error::die;
use crate::haplotype::{Combination, Haplotypes, MAX_STUTTER_UNITS, NUM_BLOCKS, REPEAT_BLOCK};
use crate::math::{cxx_max, exp, fast_log_sum_exp, int_log, ln, LOG_THRESH, TOLERANCE};
use crate::stutter_aligner::{ReadFlank, RepeatAllele, StutterAligner, MAX_SUM_ERROR};

/// Minimum distance of the seed base from an indel, a mismatch and the repeat
const MIN_SEED_DISTANCE: i32 = 5;
/// Large negative value that prevents impossible or undesirable configurations
const IMPOSSIBLE: f64 = -1000000000.0;
/// Two paths whose log-likelihoods differ by less than this are equally good
const TRACE_TOLERANCE: f64 = 0.001;

const MAX_HOMOPOLYMER_LENGTH: usize = 15;
const LOG_INS_TO_INS: f64 = -1.0;
const LOG_INS_TO_MATCH: f64 = -0.4586751453870819;
const LOG_DEL_TO_DEL: f64 = -1.0;
const LOG_DEL_TO_MATCH: f64 = -0.4586751453870819;

/// Log-probabilities of the transitions from a match, by the length of the homopolymer.
struct MatchTransitions {
    to_match: [f64; MAX_HOMOPOLYMER_LENGTH + 1],
    /// Insertions and deletions are equally likely
    to_indel: [f64; MAX_HOMOPOLYMER_LENGTH + 1],
}

static MATCH_TRANSITIONS: LazyLock<MatchTransitions> = LazyLock::new(|| {
    // From the source code of Dindel 1.01
    const INDEL_PROBS: [f64; 10] = [2.9e-5, 2.9e-5, 2.9e-5, 2.9e-5, 4.3e-5, 1.1e-4, 2.4e-4, 5.7e-4, 1.0e-3, 1.4e-3];
    let mut transitions = MatchTransitions { to_match: [0.0; 16], to_indel: [0.0; 16] };
    for length in 1..=MAX_HOMOPOLYMER_LENGTH {
        let indel_prob =
            if length <= 10 { INDEL_PROBS[length - 1] } else { INDEL_PROBS[9] + 4.3e-4 * (length - 10) as f64 };
        let log_indel_prob = ln(indel_prob);
        transitions.to_indel[length] = log_indel_prob;
        transitions.to_match[length] = ln(1.0 - exp(log_indel_prob) - exp(log_indel_prob));
    }
    transitions
});

/// The best alignment of a read to a haplotype.
pub struct AlignmentTrace {
    /// The alignment relative to the reference genome
    pub aligned: Alignment,
    pub has_flank_indel: bool,
    /// For reads that reach the repeat, the number of bases that PCR added to it and the read's sequence there
    pub repeat: Option<(i32, Vec<u8>)>,
    /// The read's bases in each block except for the repeat
    pub flank_sequences: [Vec<u8>; NUM_BLOCKS],
}

impl AlignmentTrace {
    pub fn stutter_size(&self) -> i32 {
        self.repeat.as_ref().map_or(0, |(size, _)| *size)
    }

    /// Whether the alignment extends past both ends of the repeat block.
    pub fn spans(&self, haplotypes: &Haplotypes) -> bool {
        let block = &haplotypes.blocks[REPEAT_BLOCK];
        self.aligned.start < block.start && self.aligned.stop > block.end
    }
}

/// Log-likelihoods of alignments of one side of a read, with a row for each base of the haplotype and a column for each base
/// of the read. Each value is for the read's bases up to its column, aligned so that they end at its row.
#[derive(Default)]
struct Matrices {
    matches: Vec<f64>,
    insertions: Vec<f64>,
    deletions: Vec<f64>,
    /// For each base of the read, the best artifact if the repeat ends there: its size and position
    artifacts: Vec<(i32, i32)>,
}

/// One side of a read and its alignment to a haplotype.
struct Side {
    bases: Vec<u8>,
    read: ReadFlank,
    matrices: Matrices,
    /// The log-likelihood of the bases if all of them are beyond the end of the haplotype
    log_prob_outside: f64,
    /// For each row that isn't part of the repeat, the length of the homopolymer that was used for it
    homopolymer_lengths: Vec<usize>,
    /// Whether an empty repeat allele has overwritten the row before the repeat
    has_overwritten_row: bool,
    /// Whether the matrices are the same as if no row had been reused. Reused rows can have the homopolymer lengths of a
    /// previous repeat allele.
    is_exact: bool,
}

impl Side {
    /// Takes the matrices of another read, so that their memory can be reused.
    fn new(bases: Vec<u8>, read: ReadFlank, max_haplotype_length: usize, mut matrices: Matrices) -> Self {
        let (length, size) = (read.length, read.length * max_haplotype_length);
        for matrix in [&mut matrices.matches, &mut matrices.insertions, &mut matrices.deletions] {
            matrix.resize(size.max(matrix.len()), 0.0);
        }
        matrices.artifacts.resize(length, (0, 0));
        Side {
            bases,
            read,
            matrices,
            log_prob_outside: 0.0,
            homopolymer_lengths: vec![0; max_haplotype_length],
            has_overwritten_row: false,
            is_exact: false,
        }
    }

    /// Aligns the bases to a haplotype. If the matrices still contain the previous combination, only the rows from the changed
    /// block on are calculated.
    fn align(
        &mut self,
        haplotypes: &Haplotypes,
        combination: &Combination,
        can_reuse: bool,
        stutter: &mut StutterAligner,
    ) {
        let read = &self.read;
        let length = read.length;
        let Matrices { matches, insertions, deletions, artifacts } = &mut self.matrices;

        // In the first row, all bases before the last one are outside of the haplotype
        let emissions = read.emissions(haplotypes.allele(combination, 0).codes[0]);
        let mut log_prob_outside = 0.0;
        for j in 0..length {
            matches[j] = emissions[j] + log_prob_outside;
            insertions[j] = read.log_correct[j] + log_prob_outside;
            deletions[j] = IMPOSSIBLE;
            log_prob_outside += read.log_correct[j];
        }
        self.log_prob_outside = log_prob_outside;

        let first_block = combination.changed_block.filter(|_| can_reuse).unwrap_or(0);
        self.has_overwritten_row &= first_block > 0;
        self.is_exact = !self.has_overwritten_row;
        let mut row = 0;
        for block in 0..NUM_BLOCKS {
            let allele = haplotypes.allele(combination, block);
            let bases = &allele.codes;
            if block < first_block {
                if haplotypes.blocks[block].repeat.is_none() {
                    self.is_exact &= ((block == 0) as usize..bases.len()).all(|position| {
                        let length = indel_homopolymer_length(haplotypes, combination, block, position);
                        self.homopolymer_lengths[row + position] == length
                    });
                }
                row += bases.len();
                continue;
            }
            if let Some(repeat) = &haplotypes.blocks[block].repeat {
                // Only the last row of the repeat is needed
                let period = repeat.stutter_model.period as usize;
                let repeat_allele = RepeatAllele { allele, period, left_align: repeat.left_align };
                stutter.load(read, &repeat_allele);
                self.has_overwritten_row |= bases.is_empty();
                // From the most likely artifacts to the least likely ones, for most stutter models
                let max_units = MAX_STUTTER_UNITS as i32;
                let max_deleted = (bases.len() / period).min(MAX_STUTTER_UNITS) as i32;
                let mut artifact_probs: Vec<(i32, f64)> = (-max_deleted..=max_units)
                    .map(|units| (units, repeat.stutter_model.log_stutter_pmf(units * period as i32)))
                    .collect();
                artifact_probs.sort_by_key(|(units, _)| units.abs());
                let (previous_row, last_row) = ((row - 1) * length, (row + bases.len() - 1) * length);
                let mut log_probs = Vec::with_capacity(artifact_probs.len());
                for j in 0..length {
                    let mut best = (IMPOSSIBLE, 0, 0);
                    log_probs.clear();
                    for &(units, log_artifact_prob) in &artifact_probs {
                        let size = units * period as i32;
                        let num_bases = ((bases.len() as i32 + size) as usize).min(j + 1);
                        let log_prob_before = if num_bases > j { 0.0 } else { matches[previous_row + j - num_bases] };
                        // Leave out artifacts that are too unlikely to count in the sum below
                        let min_log_prob = best.0 + LOG_THRESH - log_artifact_prob - log_prob_before;
                        if read.max_log_prob(j + 1 - num_bases, j + 1) + MAX_SUM_ERROR < min_log_prob {
                            continue;
                        }
                        let num_units = units.unsigned_abs() as usize;
                        let result = match units.cmp(&0) {
                            Ordering::Less => {
                                stutter.align_deletion(read, &repeat_allele, j + 1, num_bases, num_units, min_log_prob)
                            }
                            Ordering::Equal => Some(stutter.align_without_artifact(j + 1)),
                            Ordering::Greater => {
                                stutter.align_insertion(read, &repeat_allele, j + 1, num_bases, num_units, min_log_prob)
                            }
                        };
                        let Some((log_repeat_prob, position)) = result else { continue };
                        let log_prob = log_artifact_prob + log_repeat_prob + log_prob_before;
                        log_probs.push(log_prob);
                        // Of several equally likely artifacts, the one with the smallest size counts
                        if log_prob > best.0 || (log_prob == best.0 && size < best.1) {
                            best = (log_prob, size, position);
                        }
                    }
                    artifacts[j] = (best.1, best.2);
                    matches[last_row + j] = fast_log_sum_exp(&log_probs);
                    insertions[last_row + j] = IMPOSSIBLE;
                    deletions[last_row + j] = IMPOSSIBLE;
                }
                row += bases.len();
                continue;
            }

            for (position, &code) in bases.iter().enumerate().skip((block == 0) as usize) {
                let emissions = read.emissions(code);
                let homopolymer_length = indel_homopolymer_length(haplotypes, combination, block, position);
                self.homopolymer_lengths[row + position] = homopolymer_length;
                let current = (row + position) * length;
                let (matches_above, matches) = matches[current - length..current + length].split_at_mut(length);
                let (deletions_above, deletions) = deletions[current - length..current + length].split_at_mut(length);
                let insertions = &mut insertions[current..current + length];
                matches[0] = emissions[0];
                if block == REPEAT_BLOCK + 1 && position == 0 {
                    // The repeat has to be followed by a match, so that no indel of the flank extends into it
                    insertions.fill(IMPOSSIBLE);
                    deletions.fill(IMPOSSIBLE);
                    for ((value, above), emission) in matches[1..].iter_mut().zip(&*matches_above).zip(&emissions[1..])
                    {
                        *value = emission + above;
                    }
                    continue;
                }
                fill_flank_row(
                    FlankRow { matches_above, deletions_above, matches, insertions, deletions },
                    emissions,
                    &read.log_correct,
                    homopolymer_length,
                );
            }
            row += bases.len();
        }
    }

    /// The log-likelihood that all bases are aligned and the last one matches the given row.
    fn log_prob_at(&self, row: usize) -> f64 {
        self.matrices.matches[(row + 1) * self.read.length - 1]
    }
}

/// The previous row and the current one, which is to be filled.
struct FlankRow<'a> {
    matches_above: &'a [f64],
    deletions_above: &'a [f64],
    matches: &'a mut [f64],
    insertions: &'a mut [f64],
    deletions: &'a mut [f64],
}

/// Calculates a row for a base that isn't part of the repeat. The likelihood of the first base being a match is already there.
/// Only insertions depend on their own row, so the other two states are in loops that the compiler can vectorize.
#[inline]
fn fill_flank_row(row: FlankRow, emissions: &[f64], log_correct: &[f64], homopolymer_length: usize) {
    let FlankRow { matches_above, deletions_above, matches, insertions, deletions } = row;
    let length = matches.len();
    let mut insertion = log_correct[0];
    insertions[0] = insertion;
    for ((value, above), correct) in insertions[1..].iter_mut().zip(matches_above).zip(&log_correct[1..]) {
        insertion = correct + cxx_max(above + LOG_INS_TO_MATCH, insertion + LOG_INS_TO_INS);
        *value = insertion;
    }
    for ((value, match_above), deletion_above) in deletions.iter_mut().zip(matches_above).zip(deletions_above) {
        *value = cxx_max(match_above + LOG_DEL_TO_MATCH, deletion_above + LOG_DEL_TO_DEL);
    }
    let log_match_to_match = MATCH_TRANSITIONS.to_match[homopolymer_length];
    let log_match_to_indel = MATCH_TRANSITIONS.to_indel[homopolymer_length];
    let (matches, emissions) = (&mut matches[1..length], &emissions[1..length]);
    let (matches_above, deletions_above) = (&matches_above[..length - 1], &deletions_above[..length - 1]);
    let insertions = &insertions[..length - 1];
    for j in 0..length - 1 {
        let after_insertion = insertions[j] + log_match_to_indel;
        let after_match = matches_above[j] + log_match_to_match;
        let after_deletion = deletions_above[j] + log_match_to_indel;
        matches[j] = emissions[j] + cxx_max(after_insertion, cxx_max(after_match, after_deletion));
    }
}

/// The length of the homopolymer that sets the probability of an indel at a position.
fn indel_homopolymer_length(
    haplotypes: &Haplotypes,
    combination: &Combination,
    block: usize,
    position: usize,
) -> usize {
    haplotypes
        .homopolymer_length(combination, block, position)
        .max(haplotypes.homopolymer_length(combination, block, position.saturating_sub(1)))
        .min(MAX_HOMOPOLYMER_LENGTH)
}

/// A read that is split at a seed base, which has to match the haplotype. The bases on both sides are aligned from the ends of
/// the read towards the seed.
struct SeededRead {
    seed_base: u8,
    log_seed_wrong: f64,
    log_seed_correct: f64,
    left: Side,
    /// In reverse order
    right: Side,
}

impl SeededRead {
    fn new(
        read: &Alignment,
        seed: usize,
        base_quality: &BaseQuality,
        haplotypes: &Haplotypes,
        [left, right]: [Matrices; 2],
    ) -> Self {
        assert_eq!(read.sequence.len(), read.qualities.len());
        let max_haplotype_length = haplotypes.max_length();
        let side = |bases: Vec<u8>, qualities: Vec<u8>, matrices: Matrices| {
            let log_wrong: Vec<f64> = qualities.iter().map(|&quality| base_quality.log_prob_error(quality)).collect();
            let log_correct = qualities.iter().map(|&quality| base_quality.log_prob_correct(quality)).collect();
            let flank = ReadFlank::new(&bases, &log_wrong, log_correct, &haplotypes.alphabet);
            Side::new(bases, flank, max_haplotype_length, matrices)
        };
        let reversed = |values: &[u8]| values[seed + 1..].iter().rev().copied().collect();
        SeededRead {
            seed_base: read.sequence[seed],
            log_seed_wrong: base_quality.log_prob_error(read.qualities[seed]),
            log_seed_correct: base_quality.log_prob_correct(read.qualities[seed]),
            left: side(read.sequence[..seed].to_vec(), read.qualities[..seed].to_vec(), left),
            right: side(reversed(&read.sequence), reversed(&read.qualities), right),
        }
    }

    /// The log-likelihood of the read given the haplotype, and the position in the haplotype where the seed most likely is.
    fn log_likelihood(&self, haplotypes: &Haplotypes, combination: &Combination) -> (f64, usize) {
        let haplotype_length = haplotypes.length(combination);
        let flanks = [0, REPEAT_BLOCK + 1].map(|block| &haplotypes.allele(combination, block).sequence);
        // The seed can be anywhere except in the repeat
        let log_prior = -int_log((flanks[0].len() + flanks[1].len()) as i32);
        let log_seed_prob =
            |base: u8| log_prior + if self.seed_base == base { self.log_seed_correct } else { self.log_seed_wrong };

        // The two ends come first
        let mut log_probs = Vec::with_capacity(flanks[0].len() + flanks[1].len());
        log_probs.push(
            log_seed_prob(flanks[0][0]) + self.left.log_prob_outside + self.right.log_prob_at(haplotype_length - 2),
        );
        log_probs.push(
            log_seed_prob(flanks[1][flanks[1].len() - 1])
                + self.right.log_prob_outside
                + self.left.log_prob_at(haplotype_length - 2),
        );
        let mut best = (log_probs[0], 0);
        if log_probs[1] > best.0 {
            best = (log_probs[1], haplotype_length - 1);
        }
        let first_right = haplotype_length - flanks[1].len();
        for (first, bases) in [(0, flanks[0]), (first_right, flanks[1])] {
            for (position, &base) in bases.iter().enumerate().map(|(i, base)| (first + i, base)) {
                if position == 0 || position == haplotype_length - 1 {
                    continue;
                }
                let log_prob = log_seed_prob(base)
                    + self.left.log_prob_at(position - 1)
                    + self.right.log_prob_at(haplotype_length - 2 - position);
                log_probs.push(log_prob);
                if log_prob > best.0 {
                    best = (log_prob, position);
                }
            }
        }
        let total = fast_log_sum_exp(&log_probs);
        assert!(total < TOLERANCE);
        (total, best.1)
    }
}

/// Aligns reads to all haplotypes of a locus.
pub struct HapAligner<'a> {
    haplotypes: &'a Haplotypes,
    reversed: Haplotypes,
    base_quality: &'a BaseQuality,
    stutter: StutterAligner,
    /// The memory for the two sides of the next read
    matrices: [Matrices; 2],
}

impl<'a> HapAligner<'a> {
    pub fn new(haplotypes: &'a Haplotypes, base_quality: &'a BaseQuality) -> Self {
        HapAligner {
            haplotypes,
            reversed: haplotypes.reversed(),
            base_quality,
            stutter: StutterAligner::default(),
            matrices: Default::default(),
        }
    }

    /// Calculates the log-likelihoods of a read given each of the haplotypes with a set flag. Returns the seed base. Without a
    /// seed base, all haplotypes are equally likely. The alignments to the most likely haplotypes are passed to `keep_trace`,
    /// because it's much cheaper to trace them now than to align the read again.
    pub fn score(
        &mut self,
        read: &Alignment,
        is_requested: &[bool],
        log_probs: &mut [f64],
        mut keep_trace: impl FnMut(usize, AlignmentTrace),
    ) -> Option<usize> {
        let Some(seed) = find_seed_base(read, self.haplotypes) else {
            log_probs.fill(0.0);
            return None;
        };
        let mut seeded =
            SeededRead::new(read, seed, self.base_quality, self.haplotypes, std::mem::take(&mut self.matrices));
        let mut can_reuse = false;
        let mut best_log_prob = f64::NEG_INFINITY;
        for (combination, reversed) in self.haplotypes.combinations().zip(self.reversed.combinations()) {
            if is_requested[combination.index] {
                seeded.left.align(self.haplotypes, &combination, can_reuse, &mut self.stutter);
                seeded.right.align(&self.reversed, &reversed, can_reuse, &mut self.stutter);
                let (log_prob, seed_position) = seeded.log_likelihood(self.haplotypes, &combination);
                log_probs[combination.index] = log_prob;
                if log_prob >= best_log_prob {
                    best_log_prob = log_prob;
                    if seeded.left.is_exact && seeded.right.is_exact {
                        let trace = self.trace_seeded(read, &seeded, seed, &combination, &reversed, seed_position);
                        keep_trace(combination.index, trace);
                    }
                }
            }
            can_reuse = is_requested[combination.index];
        }
        self.matrices = [seeded.left.matrices, seeded.right.matrices];
        Some(seed)
    }

    /// Finds the best alignment of a read to one of the haplotypes.
    pub fn trace(&mut self, read: &Alignment, seed: usize, haplotype: usize) -> AlignmentTrace {
        let combination = self.haplotypes.combination(haplotype);
        let reversed = self.reversed.combination(haplotype);
        let mut seeded =
            SeededRead::new(read, seed, self.base_quality, self.haplotypes, std::mem::take(&mut self.matrices));
        seeded.left.align(self.haplotypes, &combination, false, &mut self.stutter);
        seeded.right.align(&self.reversed, &reversed, false, &mut self.stutter);
        let (_, seed_position) = seeded.log_likelihood(self.haplotypes, &combination);
        let trace = self.trace_seeded(read, &seeded, seed, &combination, &reversed, seed_position);
        self.matrices = [seeded.left.matrices, seeded.right.matrices];
        trace
    }

    /// Follows the best alignment of a read in both directions from its seed.
    fn trace_seeded(
        &self,
        read: &Alignment,
        seeded: &SeededRead,
        seed: usize,
        combination: &Combination,
        reversed: &Combination,
        seed_position: usize,
    ) -> AlignmentTrace {
        let haplotypes = self.haplotypes;
        let mut trace = AlignmentTrace {
            aligned: Alignment::default(),
            has_flank_indel: false,
            repeat: None,
            flank_sequences: Default::default(),
        };
        let mut operations = trace_side(&seeded.left, haplotypes, combination, seed_position, &mut trace);
        operations.reverse();
        operations.push(b'M');
        // The seed is never in the repeat
        let (seed_block, _) = haplotypes.locate(combination, seed_position);
        trace.flank_sequences[seed_block].push(seeded.seed_base);
        let reversed_position = haplotypes.length(combination) - 1 - seed_position;
        operations.extend(trace_side(&seeded.right, &self.reversed, reversed, reversed_position, &mut trace));

        trace.aligned = align_to_reference(
            read,
            &operations,
            seed,
            haplotypes.alignment_to_reference(combination),
            seed_position,
            haplotypes.blocks[0].start,
        );
        trace
    }
}

/// Finds the position in a range that is farthest from both its ends and from the repeat. Returns the distance and the
/// position.
fn farthest_position(first: i32, last: i32, repeat_start: i32, repeat_end: i32) -> Option<(i32, i32)> {
    let middle = |first: i32, last: i32| {
        let distance = 1 + (last - first) / 2;
        (first <= last).then_some((distance, first + distance - 1))
    };
    let before = middle(first, last.min(repeat_start - 1));
    let after = middle(first.max(repeat_end), last);
    // Of two equal distances, the second one wins
    before.into_iter().chain(after).max_by_key(|&(distance, _)| distance)
}

/// The base that is farthest from the indels and mismatches of the read's alignment to the reference and from the repeat.
fn find_seed_base(read: &Alignment, haplotypes: &Haplotypes) -> Option<usize> {
    let [left, repeat, right] = &haplotypes.blocks;
    let (mut position, mut base) = (read.start, 0);
    let mut max_distance = MIN_SEED_DISTANCE;
    let mut seed = None;
    for op in &read.cigar {
        if op.kind == b'=' {
            // The seed has to be within the haplotypes
            let (first, last) = (position.max(left.start), (position + op.length - 1).min(right.end - 1));
            if first <= last {
                if let Some((distance, seed_position)) = farthest_position(first, last, repeat.start, repeat.end) {
                    if distance >= max_distance {
                        max_distance = distance;
                        seed = Some(base + seed_position - position);
                    }
                }
            }
        }
        match op.kind {
            b'=' | b'X' => {
                position += op.length;
                base += op.length;
            }
            b'I' => base += op.length,
            b'D' => position += op.length,
            _ => die("Unrecognized CIGAR char in calc_seed_base()"),
        }
    }
    let seed = seed? as usize;
    if seed == 0 || seed + 1 >= read.sequence.len() {
        die("Invalid alignment seed");
    }
    Some(seed)
}

#[derive(Clone, Copy, PartialEq)]
enum State {
    Match,
    Deletion,
    Insertion,
}

/// Follows the best path from the seed at the given position of the haplotype to the start of a side of the read. Adds what it
/// finds to the trace, and returns the operations (M, I, D and S) in the order from the seed to the start.
fn trace_side(
    side: &Side,
    haplotypes: &Haplotypes,
    combination: &Combination,
    seed_position: usize,
    trace: &mut AlignmentTrace,
) -> Vec<u8> {
    let read = &side.bases;
    let width = read.len();
    let Matrices { matches, insertions, deletions, artifacts } = &side.matrices;
    if seed_position == 0 {
        // The other bases are outside of the haplotype
        return vec![b'S'; width];
    }
    // Of several paths with nearly the same likelihood, both directions have to choose the same one
    let is_reversed = haplotypes.is_reversed;
    let is_first = |a: f64, b: f64| if is_reversed { b <= a + TRACE_TOLERANCE } else { a > b + TRACE_TOLERANCE };
    let best_state = |insertion: f64, deletion: f64, matching: f64| {
        let (insertion, matching) = ((insertion, State::Insertion), (matching, State::Match));
        let (first, last) = if is_reversed { (matching, insertion) } else { (insertion, matching) };
        let best = if first.0 > deletion + TRACE_TOLERANCE { first } else { (deletion, State::Deletion) };
        if best.0 > last.0 + TRACE_TOLERANCE {
            best.1
        } else {
            last.1
        }
    };

    let mut operations = Vec::with_capacity(width + 16);
    let mut remaining = width; // The number of bases that aren't aligned yet
    let mut state = State::Match;
    let mut row = seed_position - 1;
    let (mut block, mut position) = haplotypes.locate(combination, seed_position);
    // The number of positions of the current block that aren't aligned yet
    if position == 0 {
        block -= 1;
        position = haplotypes.allele(combination, block).sequence.len();
    }
    loop {
        let bases = &haplotypes.allele(combination, block).sequence;
        let original_block = if is_reversed { NUM_BLOCKS - 1 - block } else { block };
        let mut sequence = Vec::new();
        if haplotypes.blocks[block].repeat.is_some() {
            assert!(state == State::Match && position == bases.len());
            let (artifact_size, artifact_position) = artifacts[remaining - 1];
            let num_bases = ((bases.len() as i32 + artifact_size) as usize).min(remaining);
            let before_artifact = (artifact_position.max(0) as usize).min(remaining);
            let mut num_done = before_artifact;
            operations.resize(operations.len() + before_artifact, b'M');
            if artifact_size < 0 {
                operations.resize(operations.len() + -artifact_size as usize, b'D');
            } else {
                let artifact_end = ((artifact_position + artifact_size).max(0) as usize).min(remaining);
                let num_inserted = artifact_end.saturating_sub(num_done);
                operations.resize(operations.len() + num_inserted, b'I');
                num_done += num_inserted;
            }
            operations.resize(operations.len() + num_bases.saturating_sub(num_done), b'M');
            num_done = num_done.max(num_bases);
            sequence.extend(read[remaining - num_done..remaining].iter().rev());
            remaining -= num_done;
            row -= bases.len();
            if !is_reversed {
                sequence.reverse();
            }
            trace.repeat = Some((artifact_size, sequence));
            if remaining == 0 {
                return operations;
            }
        } else {
            while position > 0 {
                let homopolymer_length = indel_homopolymer_length(haplotypes, combination, block, position - 1);
                let index = row * width + remaining - 1;
                match state {
                    State::Match => {
                        operations.push(b'M');
                        sequence.push(read[remaining - 1]);
                        remaining -= 1;
                        position -= 1;
                    }
                    State::Deletion => {
                        operations.push(b'D');
                        trace.has_flank_indel = true;
                        position -= 1;
                    }
                    State::Insertion => {
                        operations.push(b'I');
                        trace.has_flank_indel = true;
                        sequence.push(read[remaining - 1]);
                        remaining -= 1;
                    }
                }
                if remaining == 0 || (block == 0 && position == 0) {
                    break;
                }
                let diagonal = index.wrapping_sub(width + 1);
                let next_state = match state {
                    State::Match => best_state(
                        insertions[index - 1] + MATCH_TRANSITIONS.to_indel[homopolymer_length],
                        deletions[diagonal] + MATCH_TRANSITIONS.to_indel[homopolymer_length],
                        matches[diagonal] + MATCH_TRANSITIONS.to_match[homopolymer_length],
                    ),
                    State::Deletion => {
                        let (deletion, matching) =
                            (deletions[index - width] + LOG_DEL_TO_DEL, matches[index - width] + LOG_DEL_TO_MATCH);
                        if is_first(deletion, matching) {
                            State::Deletion
                        } else {
                            State::Match
                        }
                    }
                    State::Insertion => {
                        let (insertion, matching) =
                            (insertions[index - 1] + LOG_INS_TO_INS, matches[diagonal] + LOG_INS_TO_MATCH);
                        if is_first(insertion, matching) {
                            State::Insertion
                        } else {
                            State::Match
                        }
                    }
                };
                // An insertion that follows a match or another insertion stays in the row
                row -= (next_state != State::Insertion) as usize;
                state = next_state;
            }
            if is_reversed {
                trace.flank_sequences[original_block].append(&mut sequence);
            } else {
                sequence.reverse();
                trace.flank_sequences[original_block].append(&mut sequence);
            }
            if remaining == 0 || (block == 0 && position == 0) {
                operations.resize(operations.len() + remaining, b'S');
                return operations;
            }
        }
        block -= 1;
        position = haplotypes.allele(combination, block).sequence.len();
    }
}

/// Combines the alignment of a read to a haplotype with that of the haplotype to the reference. The read has to match the
/// haplotype at the seed. Leaves out the aligned bases, which nothing needs.
fn align_to_reference(
    read: &Alignment,
    read_operations: &[u8],
    seed: usize,
    haplotype_operations: &[u8],
    seed_position: usize,
    haplotype_start: i32,
) -> Alignment {
    // The column of a base in each of the alignments
    let column_of = |operations: &[u8], gap: u8, index: usize| {
        operations.iter().enumerate().filter(|(_, &operation)| operation != gap).nth(index).unwrap().0
    };
    let haplotype_seed = column_of(haplotype_operations, b'D', seed_position);
    let read_seed = column_of(read_operations, b'D', seed);
    let ref_length =
        |operations: &[u8]| operations.iter().filter(|operation| matches!(operation, b'M' | b'D')).count() as i32;
    // HipSTR doesn't count deletions directly before the seed
    let last_base = haplotype_operations[..haplotype_seed].iter().rposition(|&operation| operation != b'D');
    let seed_ref_position =
        haplotype_start + ref_length(&haplotype_operations[..last_base.map_or(0, |column| column + 1)]);

    let mut left: Vec<u8> = combine_operations(
        haplotype_operations[..haplotype_seed].iter().rev(),
        read_operations[..read_seed].iter().rev(),
    );
    left.reverse();
    let right =
        combine_operations(haplotype_operations[haplotype_seed + 1..].iter(), read_operations[read_seed + 1..].iter());
    let mut operations = left;
    let start = seed_ref_position - ref_length(&operations);
    // The haplotype can have an insertion at the seed
    operations.push(haplotype_operations[haplotype_seed]);
    operations.extend(right);
    let stop = start + ref_length(&operations) - 1;
    // An alignment can't start with an insertion
    operations.iter_mut().take_while(|operation| **operation == b'I').for_each(|operation| *operation = b'S');

    let cigar = operations.chunk_by(|a, b| a == b).map(|run| CigarOp::new(run[0], run.len() as i32)).collect();
    Alignment { start, stop, cigar, sequence: read.sequence.clone(), ..Alignment::default() }
}

/// Combines the operations of a haplotype relative to the reference with those of a read relative to the haplotype, starting
/// at the seed.
fn combine_operations<'a>(haplotype: impl Iterator<Item = &'a u8>, read: impl Iterator<Item = &'a u8>) -> Vec<u8> {
    let (mut haplotype, mut read) = (haplotype.peekable(), read.peekable());
    let mut combined = Vec::new();
    while let Some(&&read_operation) = read.peek() {
        if read_operation == b'S' {
            combined.push(b'S');
            read.next();
            continue;
        }
        let haplotype_operation = **haplotype.peek().expect("the read extends past the end of the haplotype");
        match (haplotype_operation, read_operation) {
            // A base that both the haplotype lacks and the read has in addition to the haplotype
            (b'D', b'I') => {
                combined.push(b'M');
                read.next();
                haplotype.next();
            }
            (b'D', _) => {
                combined.push(b'D');
                haplotype.next();
            }
            (_, b'I') => {
                combined.push(b'I');
                read.next();
            }
            (b'M', b'D') => {
                combined.push(b'D');
                read.next();
                haplotype.next();
            }
            // The read lacks a base that the haplotype has in addition to the reference
            (_, b'D') => {
                read.next();
                haplotype.next();
            }
            (operation, _) => {
                combined.push(operation);
                read.next();
                haplotype.next();
            }
        }
    }
    combined
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn seeds_can_be_inserted_bases() {
        let read = Alignment { sequence: b"ACGTAC".to_vec(), ..Alignment::default() };
        let align = |haplotype: &[u8]| {
            let aligned = align_to_reference(&read, b"MMMMMM", 2, haplotype, 2, 100);
            (aligned.start, aligned.stop, crate::bam_io::cigar_string(&aligned.cigar))
        };
        assert_eq!(align(b"MMMMMM"), (100, 105, "6M".to_string()));
        assert_eq!(align(b"MMIMMM"), (100, 104, "2M1I3M".to_string()));
        assert_eq!(align(b"MMMMDDMM"), (100, 107, "4M2D2M".to_string()));
    }
}

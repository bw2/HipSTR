//! Alignment of the end of a read to an allele of a repeat that PCR may have made longer or shorter.

use crate::haplotype::{Allele, MAX_STUTTER_UNITS};
use crate::math::{fast_log_sum_exp, int_log};

/// How much the approximate sum of likelihoods can exceed the exact one. The actual error is below 0.2.
pub const MAX_SUM_ERROR: f64 = 0.5;

/// One side of a read.
pub struct ReadFlank {
    pub length: usize,
    /// The log-likelihood that each base was sequenced without error
    pub log_correct: Vec<f64>,
    /// For each base that occurs in the haplotypes, the log-likelihoods of all bases of the read if it is the true base
    emissions: Vec<f64>,
    /// The sum of the highest log-likelihoods that the bases before each position can have
    max_log_probs: Vec<f64>,
}

impl ReadFlank {
    /// Prepares the bases of a read with the log-likelihoods of a sequencing error and of no error. `alphabet` has the bases
    /// of the haplotypes.
    pub fn new(bases: &[u8], log_wrong: &[f64], log_correct: Vec<f64>, alphabet: &[u8]) -> Self {
        let emission = |(base, (&correct, &wrong)): (&u8, (&f64, &f64)), true_base: u8| {
            if *base == true_base {
                correct
            } else {
                wrong
            }
        };
        let emissions = alphabet
            .iter()
            .flat_map(|&true_base| {
                bases.iter().zip(log_correct.iter().zip(log_wrong)).map(move |read| emission(read, true_base))
            })
            .collect();
        let mut max_log_probs = vec![0.0];
        for (correct, wrong) in log_correct.iter().zip(log_wrong) {
            max_log_probs.push(max_log_probs[max_log_probs.len() - 1] + correct.max(*wrong));
        }
        ReadFlank { length: bases.len(), log_correct, emissions, max_log_probs }
    }

    /// The log-likelihoods of all bases if the true base has the given index in the alphabet.
    #[inline]
    pub fn emissions(&self, code: u8) -> &[f64] {
        &self.emissions[code as usize * self.length..][..self.length]
    }

    /// An upper limit for the log-likelihood of the bases from `start` to `end`.
    #[inline]
    pub fn max_log_prob(&self, start: usize, end: usize) -> f64 {
        self.max_log_probs[end] - self.max_log_probs[start]
    }
}

/// An allele of a repeat.
pub struct RepeatAllele<'a> {
    pub allele: &'a Allele,
    pub period: usize,
    /// Which of several equally good positions of an artifact is chosen
    pub left_align: bool,
}

/// The log-likelihood of an alignment and the position of the PCR artifact in it, as a distance from the end of the repeat.
pub type ArtifactAlignment = (f64, i32);

/// Aligns the part of a read that ends at any of its bases to the end of one allele.
///
/// All sums start at the last base, so indices count from the end of the allele and of the read. The values for all ends of
/// the read are calculated together, but the terms of each sum are always added in the same order.
#[derive(Default)]
pub struct StutterAligner {
    /// The log-likelihood of the read's bases before each position, if they match the allele without an artifact
    match_probs: Vec<f64>,
    /// For 1, 2, ... units: the log-likelihood of that many inserted units before each position of the read
    insertion_probs: [Vec<f64>; MAX_STUTTER_UNITS],
    num_insertions: usize,
    /// For 1, 2, ... units: the log-likelihood of the last units of the allele before each position of the read
    deletion_probs: [Vec<f64>; MAX_STUTTER_UNITS],
    /// Buffer for the terms of a sum
    log_probs: Vec<f64>,
}

/// Adds a term to the sum for each position of the read, from the base that is `distance` bases before the position. Positions
/// without such a base keep their sum.
#[inline]
fn add_terms(sums: &mut [f64], distance: usize, terms: &[f64]) {
    for (sum, term) in sums.iter_mut().skip(distance).zip(terms) {
        *sum += term;
    }
}

impl StutterAligner {
    /// Prepares the alignment of a read to an allele.
    pub fn load(&mut self, read: &ReadFlank, repeat: &RepeatAllele) {
        let codes = &repeat.allele.codes;
        self.num_insertions = 0;
        self.match_probs.clear();
        self.match_probs.resize(read.length, 0.0);
        for (i, &code) in codes.iter().rev().enumerate() {
            add_terms(&mut self.match_probs, i, read.emissions(code));
            if (i + 1) % repeat.period == 0 && i < MAX_STUTTER_UNITS * repeat.period {
                self.deletion_probs[i / repeat.period].clone_from(&self.match_probs);
            }
        }
    }

    /// Prepares insertions of up to the given number of units.
    fn load_insertions(&mut self, read: &ReadFlank, repeat: &RepeatAllele, units: usize) {
        let codes = &repeat.allele.codes;
        while self.num_insertions < units {
            let (previous, next) = self.insertion_probs.split_at_mut(self.num_insertions);
            let sums = &mut next[0];
            sums.clear();
            match previous.last() {
                Some(previous) => sums.extend(previous),
                None => sums.resize(read.length, 0.0),
            }
            for i in 0..repeat.period {
                // Bases without a counterpart in the allele count as correct
                let terms = match codes.len().checked_sub(1 + i) {
                    Some(index) => read.emissions(codes[index]),
                    None => &read.log_correct,
                };
                add_terms(sums, self.num_insertions * repeat.period + i, terms);
            }
            self.num_insertions += 1;
        }
    }

    /// The log-likelihood of the bases before `end`, without an artifact.
    #[inline]
    pub fn align_without_artifact(&self, end: usize) -> ArtifactAlignment {
        (self.match_probs[end - 1], -1)
    }

    /// Aligns the `length` bases before `end` to the allele with `units` inserted repeat units, which are equally likely at
    /// each position. Returns None if the log-likelihood is certainly below `min_log_prob`.
    pub fn align_insertion(
        &mut self,
        read: &ReadFlank,
        repeat: &RepeatAllele,
        end: usize,
        length: usize,
        units: usize,
        min_log_prob: f64,
    ) -> Option<ArtifactAlignment> {
        self.load_insertions(read, repeat, units);
        let RepeatAllele { period, left_align, .. } = *repeat;
        let codes = &repeat.allele.codes;
        let upstream_matches = &repeat.allele.upstream_matches[0];
        let inserted = units * period;
        assert!(length <= codes.len() + inserted);
        let log_prior = -int_log(codes.len() as i32 + 1);
        let mut log_prob = log_prior
            + self.insertion_probs[units - 1][end - 1]
            + if length > inserted { self.match_probs[end - inserted - 1] } else { 0.0 };
        let mut best = (log_prob, 0);
        self.log_probs.clear();
        self.log_probs.push(log_prob);

        // Moves the insertion one position at a time and updates the likelihood of the bases that changed
        let mut i = 0;
        while i < length.saturating_sub(inserted).min(codes.len()) {
            if i + period < codes.len() {
                let allele_index = codes.len() - 1 - i;
                let num_equal = upstream_matches[allele_index];
                if num_equal == 0 {
                    let old_emissions = read.emissions(codes[allele_index]);
                    let new_emissions = read.emissions(codes[allele_index - period]);
                    for unit in 1..=units {
                        let read_index = end - 1 - i - unit * period;
                        log_prob -= old_emissions[read_index];
                        log_prob += new_emissions[read_index];
                    }
                    self.log_probs.push(log_prob);
                } else {
                    // The next positions have the same likelihood
                    self.log_probs.push(int_log(num_equal as i32) + log_prob);
                    i += num_equal - 1;
                }
            } else {
                self.log_probs.push(log_prob);
            }
            if log_prob > best.0 || (left_align && log_prob == best.0) {
                best = (log_prob, i as i32 + 1);
            }
            i += 1;
        }
        self.sum(best, codes.len(), i, log_prob, min_log_prob)
    }

    /// Aligns the `length` bases before `end` to the allele without `units` of its repeat units, whose deletion is equally
    /// likely at each position. Returns None if the log-likelihood is certainly below `min_log_prob`.
    pub fn align_deletion(
        &mut self,
        read: &ReadFlank,
        repeat: &RepeatAllele,
        end: usize,
        length: usize,
        units: usize,
        min_log_prob: f64,
    ) -> Option<ArtifactAlignment> {
        let RepeatAllele { period, left_align, .. } = *repeat;
        let codes = &repeat.allele.codes;
        let upstream_matches = &repeat.allele.upstream_matches[units - 1];
        let deleted = units * period;
        let remaining = codes.len() - deleted;
        assert!(length <= remaining);
        let mut log_prob = -int_log(remaining as i32 + 1);
        if end + deleted <= read.length {
            log_prob += self.match_probs[end + deleted - 1] - self.deletion_probs[units - 1][end + deleted - 1];
        } else {
            for i in 0..length {
                log_prob += read.emissions(codes[remaining - 1 - i])[end - 1 - i];
            }
        }
        let mut best = (log_prob, 0);
        self.log_probs.clear();
        self.log_probs.push(log_prob);

        // Moves the deletion one position at a time and updates the likelihood of the base that changed
        let mut i = 0;
        while i < length {
            let allele_index = codes.len() - 1 - i;
            let num_equal = upstream_matches[allele_index];
            if num_equal == 0 {
                log_prob -= read.emissions(codes[allele_index - deleted])[end - 1 - i];
                log_prob += read.emissions(codes[allele_index])[end - 1 - i];
                self.log_probs.push(log_prob);
            } else {
                // The next positions have the same likelihood
                self.log_probs.push(int_log(num_equal as i32) + log_prob);
                i += num_equal - 1;
            }
            if log_prob > best.0 || (left_align && log_prob == best.0) {
                best = (log_prob, i as i32 + 1);
            }
            i += 1;
        }
        self.sum(best, remaining, i, log_prob, min_log_prob)
    }

    /// Adds up the likelihoods of all positions, given the most likely one. The positions that weren't visited have the
    /// likelihood of the last one.
    #[inline]
    fn sum(
        &mut self,
        best: (f64, i32),
        num_positions: usize,
        num_visited: usize,
        last_log_prob: f64,
        min_log_prob: f64,
    ) -> Option<ArtifactAlignment> {
        if best.0 + int_log(num_positions as i32 + 1) + MAX_SUM_ERROR < min_log_prob {
            return None;
        }
        if num_visited < num_positions {
            self.log_probs.push(int_log((num_positions - num_visited) as i32) + last_log_prob);
        }
        Some((fast_log_sum_exp(&self.log_probs), best.1))
    }
}

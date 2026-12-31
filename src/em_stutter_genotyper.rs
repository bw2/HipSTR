//! Training of the stutter model of a locus with an EM algorithm, based on the length of the repeat in each read.

use crate::genotyper::{Genotyper, ReadPhase};
use crate::math::{
    cxx_min, exp, fast_log_sum_exp, fast_log_sum_exp2, int_log, ln, log_sum_exp, log_sum_exp2, log_sum_exp3, sum,
    StreamingLogSumExp, LOG_ONE_HALF, TOLERANCE,
};
use crate::stutter_model::{StutterChanges, StutterModel};

const MAX_ITERATIONS: usize = 100;
/// The training ends if the log-likelihood increases by less than this, absolutely and relative to its value
const MIN_ABSOLUTE_INCREASE: f64 = 0.01;
const MIN_RELATIVE_INCREASE: f64 = 0.001;
/// The training also ends if no parameter changes by more than this
const MAX_PARAMETER_CHANGE: f64 = 0.0001;

struct StutterTrainer {
    genotyper: Genotyper,
    period: i32,
    /// The lengths of the alleles relative to the reference, which is the first one
    allele_lengths: Vec<i32>,
    /// For each read, the allele with the same length
    allele_of_read: Vec<usize>,
    log_allele_frequencies: Vec<f64>,
}

/// Trains a stutter model on the lengths of the repeat in the reads of each sample, relative to the reference. Returns None if
/// the parameters don't converge.
pub fn train_stutter_model(
    is_haploid: bool,
    period: i32,
    lengths: &[Vec<i32>],
    phases: &[Vec<ReadPhase>],
) -> Option<StutterModel> {
    let mut trainer = StutterTrainer::new(is_haploid, period, lengths, phases);
    let mut model = StutterModel::new(
        StutterChanges { geom: 0.9, up: 0.1, down: 0.1 },
        StutterChanges { geom: 0.8, up: 0.01, down: 0.01 },
        period,
    );
    let mut log_likelihood = -f64::MAX;
    for _ in 0..MAX_ITERATIONS {
        let new_log_likelihood = trainer.update_posteriors(&model);
        assert!(new_log_likelihood <= TOLERANCE);
        // The pseudocounts can keep the likelihood from increasing
        if new_log_likelihood < log_likelihood + TOLERANCE {
            return Some(model);
        }
        trainer.update_allele_frequencies();
        let new_model = trainer.fit_model(&model);
        let absolute_increase = new_log_likelihood - log_likelihood;
        let relative_increase = -(new_log_likelihood - log_likelihood) / log_likelihood;
        if absolute_increase < MIN_ABSOLUTE_INCREASE && relative_increase < MIN_RELATIVE_INCREASE
            || new_model.is_close_to(&model, MAX_PARAMETER_CHANGE)
        {
            return Some(new_model);
        }
        model = new_model;
        log_likelihood = new_log_likelihood;
    }
    None
}

impl StutterTrainer {
    fn new(is_haploid: bool, period: i32, lengths: &[Vec<i32>], phases: &[Vec<ReadPhase>]) -> Self {
        let mut allele_lengths: Vec<i32> = lengths.iter().flatten().copied().filter(|&length| length != 0).collect();
        allele_lengths.sort_unstable();
        allele_lengths.dedup();
        allele_lengths.insert(0, 0);
        let allele_of = |length: &i32| allele_lengths.iter().position(|other| other == length).unwrap();
        let allele_of_read: Vec<usize> = lengths.iter().flatten().map(allele_of).collect();

        // Each sample counts as one read, and each allele has a pseudocount of 1
        let mut counts = vec![1.0; allele_lengths.len()];
        let sample_sizes = lengths.iter().flat_map(|reads| std::iter::repeat_n(reads.len(), reads.len()));
        for (&allele, sample_size) in allele_of_read.iter().zip(sample_sizes) {
            counts[allele] += 1.0 / sample_size as f64;
        }
        let log_total = ln(sum(&counts));
        StutterTrainer {
            genotyper: Genotyper::new(is_haploid, phases, allele_lengths.len()),
            period,
            log_allele_frequencies: counts.iter().map(|&count| ln(count) - log_total).collect(),
            allele_lengths,
            allele_of_read,
        }
    }

    /// Updates the genotype probabilities. Returns the log-likelihood of all reads.
    fn update_posteriors(&mut self, model: &StutterModel) -> f64 {
        self.genotyper.log_read_probs = self
            .allele_of_read
            .iter()
            .flat_map(|&read| self.allele_lengths.iter().map(move |length| (read, length)))
            .map(|(read, length)| model.log_stutter_pmf(self.allele_lengths[read] - length))
            .collect();
        let frequencies = &self.log_allele_frequencies;
        let is_haploid = self.genotyper.is_haploid;
        let log_prior = |a: usize, b: usize| match (is_haploid, a == b) {
            (false, _) => frequencies[a] + frequencies[b],
            (true, true) => frequencies[a],
            (true, false) => -f64::MAX / 2.0,
        };
        self.genotyper.update_posteriors_with_priors(log_prior, &vec![true; self.allele_of_read.len()])
    }

    fn update_allele_frequencies(&mut self) {
        let num_alleles = self.allele_lengths.len();
        let mut counts = vec![StreamingLogSumExp::new(); num_alleles];
        // The first and then the second alleles of all genotypes
        for (i, posteriors) in self.genotyper.log_posteriors.chunks_exact(num_alleles).enumerate() {
            counts[i % num_alleles].add(log_sum_exp(posteriors));
        }
        for (i, &posterior) in self.genotyper.log_posteriors.iter().enumerate() {
            counts[i % num_alleles].add(posterior);
        }
        let log_counts: Vec<f64> = counts.iter().map(StreamingLogSumExp::finish).collect();
        let log_total = log_sum_exp(&log_counts);
        self.log_allele_frequencies = log_counts.iter().map(|log_count| log_count - log_total).collect();
    }

    /// Estimates new parameters from the genotype probabilities and the previous model.
    fn fit_model(&self, model: &StutterModel) -> StutterModel {
        // Pseudocounts keep the parameters of the geometric distributions below 1
        let new_changes = || LogChanges { up: vec![0.0], down: vec![0.0], sizes: vec![0.0, ln(1.1)] };
        let (mut in_frame, mut out_of_frame, mut unchanged) = (new_changes(), new_changes(), vec![0.0]);
        let num_alleles = self.allele_lengths.len();
        let genotyper = &self.genotyper;
        for (read, &allele) in self.allele_of_read.iter().enumerate() {
            let log_probs = genotyper.read_probs(read);
            let phase = genotyper.phases[read];
            let first_genotype = genotyper.sample_of_read[read] * num_alleles * num_alleles;
            for i in 0..num_alleles * num_alleles {
                let genotype = [i / num_alleles, i % num_alleles];
                let log_phases =
                    [LOG_ONE_HALF + phase.0 + log_probs[genotype[0]], LOG_ONE_HALF + phase.1 + log_probs[genotype[1]]];
                let log_total = fast_log_sum_exp2(log_phases[0], log_phases[1]);
                for (true_allele, log_phase) in genotype.into_iter().zip(log_phases) {
                    let log_weight = genotyper.log_posteriors[first_genotype + i] + (log_phase - log_total);
                    let change = self.allele_lengths[allele] - self.allele_lengths[true_allele];
                    if change == 0 {
                        unchanged.push(log_weight);
                    } else if change % self.period != 0 {
                        out_of_frame.add(change - change / self.period, log_weight);
                    } else {
                        in_frame.add(change / self.period, log_weight);
                    }
                }
            }
        }

        let [log_in_up, log_in_down, log_in_sizes] = in_frame.totals();
        let [log_out_up, log_out_down, log_out_sizes] = out_of_frame.totals();
        let log_out = fast_log_sum_exp2(log_out_up, log_out_down);
        let log_total = log_sum_exp2(log_sum_exp3(log_in_up, log_in_down, fast_log_sum_exp(&unchanged)), log_out);
        StutterModel::new(
            StutterChanges {
                geom: cxx_min(0.999, exp(log_sum_exp2(log_in_up, log_in_down) - log_in_sizes)),
                up: exp(log_in_up - log_total),
                down: exp(log_in_down - log_total),
            },
            StutterChanges {
                geom: cxx_min(0.999, exp(log_out - log_out_sizes)),
                up: exp(log_out_up - log_total),
                down: exp(log_out_down - log_total),
            },
            model.period,
        )
    }
}

/// The logs of the weights of all changes and of their weighted sizes.
struct LogChanges {
    up: Vec<f64>,
    down: Vec<f64>,
    sizes: Vec<f64>,
}

impl LogChanges {
    fn add(&mut self, size: i32, log_weight: f64) {
        self.sizes.push(log_weight + int_log(size.abs()));
        if size > 0 { &mut self.up } else { &mut self.down }.push(log_weight);
    }

    fn totals(&self) -> [f64; 3] {
        [&self.up, &self.down, &self.sizes].map(|terms| fast_log_sum_exp(terms))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn learns_the_direction_of_stutter() {
        // Two homozygous samples whose reads mostly lack a unit if they have stutter
        let lengths = [vec![0; 90], vec![4; 90]].map(|mut reads: Vec<i32>| {
            let allele = reads[0];
            reads.extend([allele - 2; 15]);
            reads.push(allele + 2);
            reads
        });
        let phases = lengths.clone().map(|reads| vec![(0.0, 0.0); reads.len()]);
        let model = train_stutter_model(false, 2, &lengths, &phases).unwrap();
        assert!(model.in_frame.down > 3.0 * model.in_frame.up, "{model}");
        assert!(model.in_frame.down > 0.08 && model.in_frame.down < 0.2, "{model}");
        assert!(model.out_of_frame.up < 0.02 && model.out_of_frame.down < 0.02, "{model}");
    }
}

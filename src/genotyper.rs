//! Genotype probabilities of each sample, given the likelihoods of its reads for each allele.

use crate::math::{
    cxx_max, f64_to_int, fast_log_sum_exp2, int_log, log_sum_exp, log_sum_exp2, max_element, StreamingLogSumExp,
    LOG_E_BASE_10, LOG_ONE_HALF, TOLERANCE,
};

/// The log of a probability of 0, which still allows additions
const LOG_ZERO: f64 = -f64::MAX / 2.0;

/// The phase of a read: the log-likelihoods that it comes from the first and from the second chromosome copy.
pub type ReadPhase = (f64, f64);

/// The genotype probabilities of a locus. Genotypes are phased pairs of alleles.
pub struct Genotyper {
    pub is_haploid: bool,
    pub num_samples: usize,
    pub num_alleles: usize,
    /// The sample of each read. Reads are sorted by sample.
    pub sample_of_read: Vec<usize>,
    pub phases: Vec<ReadPhase>,
    /// The log-likelihood of each read given each allele, by read and then by allele
    pub log_read_probs: Vec<f64>,
    /// The log-probability of each genotype given the reads, by sample, first allele and second allele
    pub log_posteriors: Vec<f64>,
    /// The log-likelihood of all reads of each sample
    log_sample_probs: Vec<f64>,
}

impl Genotyper {
    /// Prepares the genotyping of samples, given the phases of the reads of each sample.
    pub fn new(is_haploid: bool, phases: &[Vec<ReadPhase>], num_alleles: usize) -> Self {
        assert!(phases.iter().flatten().all(|phase| phase.0 <= 0.0 && phase.1 <= 0.0));
        let num_reads: usize = phases.iter().map(Vec::len).sum();
        Genotyper {
            is_haploid,
            num_samples: phases.len(),
            num_alleles,
            sample_of_read: phases
                .iter()
                .enumerate()
                .flat_map(|(i, reads)| std::iter::repeat_n(i, reads.len()))
                .collect(),
            phases: phases.concat(),
            log_read_probs: vec![0.0; num_reads * num_alleles],
            log_posteriors: Vec::new(),
            log_sample_probs: Vec::new(),
        }
    }

    pub fn num_reads(&self) -> usize {
        self.phases.len()
    }

    /// The log-likelihoods of a read given each allele.
    pub fn read_probs(&self, read: usize) -> &[f64] {
        &self.log_read_probs[read * self.num_alleles..][..self.num_alleles]
    }

    // All genotypes have the same total probability before the reads are considered. As heterozygous genotypes have two
    // possible phases, each of the two gets half of it.

    fn log_homozygous_prior(&self) -> f64 {
        let num_alleles = self.num_alleles as i32;
        if self.is_haploid {
            -int_log(num_alleles)
        } else {
            int_log(2) - int_log(num_alleles) - int_log(num_alleles + 1)
        }
    }

    fn log_heterozygous_prior(&self) -> f64 {
        let num_alleles = self.num_alleles as i32;
        if self.is_haploid {
            LOG_ZERO
        } else {
            -int_log(num_alleles) - int_log(num_alleles + 1)
        }
    }

    /// Calculates the genotype probabilities with equal priors. Reads for which `is_counted` is false have no effect.
    pub fn update_posteriors(&mut self, is_counted: &[bool]) -> f64 {
        let (homozygous, heterozygous) = (self.log_homozygous_prior(), self.log_heterozygous_prior());
        self.update_posteriors_with_priors(|a, b| if a == b { homozygous } else { heterozygous }, is_counted)
    }

    /// Calculates the genotype probabilities from the log-priors of the genotypes and the likelihoods of the reads. Returns the
    /// log-likelihood of all reads.
    pub fn update_posteriors_with_priors(
        &mut self,
        log_prior: impl Fn(usize, usize) -> f64,
        is_counted: &[bool],
    ) -> f64 {
        let num_alleles = self.num_alleles;
        let num_genotypes = num_alleles * num_alleles;
        let priors: Vec<f64> = (0..num_genotypes).map(|i| log_prior(i / num_alleles, i % num_alleles)).collect();
        self.log_posteriors = priors.repeat(self.num_samples);
        for (read, log_probs) in self.log_read_probs.chunks_exact(num_alleles).enumerate() {
            if !is_counted[read] {
                continue;
            }
            let phase = self.phases[read];
            let posteriors = &mut self.log_posteriors[self.sample_of_read[read] * num_genotypes..][..num_genotypes];
            for (row, log_prob_1) in posteriors.chunks_exact_mut(num_alleles).zip(log_probs) {
                for (posterior, log_prob_2) in row.iter_mut().zip(log_probs) {
                    *posterior +=
                        fast_log_sum_exp2(LOG_ONE_HALF + phase.0 + log_prob_1, LOG_ONE_HALF + phase.1 + log_prob_2);
                }
            }
        }
        assert!(self.log_posteriors.iter().all(|&posterior| posterior <= TOLERANCE));

        self.log_sample_probs.clear();
        for posteriors in self.log_posteriors.chunks_exact_mut(num_genotypes) {
            let total = log_sum_exp(posteriors);
            assert!(total <= TOLERANCE);
            self.log_sample_probs.push(total);
            posteriors.iter_mut().for_each(|posterior| *posterior -= total);
        }
        self.log_sample_probs.iter().fold(0.0, |sum, total| sum + total)
    }

    fn sample_posteriors(&self, sample: usize) -> &[f64] {
        let num_genotypes = self.num_alleles * self.num_alleles;
        &self.log_posteriors[sample * num_genotypes..][..num_genotypes]
    }

    /// The most likely genotype of each sample. Of several equally likely genotypes, it is the first one.
    pub fn best_genotypes(&self) -> Vec<(usize, usize)> {
        (0..self.num_samples)
            .map(|sample| {
                let posteriors = self.sample_posteriors(sample);
                let best =
                    (0..posteriors.len()).fold(0, |best, i| if posteriors[i] > posteriors[best] { i } else { best });
                (best / self.num_alleles, best % self.num_alleles)
            })
            .collect()
    }

    /// Adds up the genotype probabilities of haplotypes that have the same repeat allele, given the most likely haplotypes of
    /// the sample and the repeat allele of each haplotype.
    pub fn summarize(
        &self,
        sample: usize,
        haplotypes: (usize, usize),
        num_variants: usize,
        variant_of: &[usize],
    ) -> GenotypeSummary {
        let num_alleles = self.num_alleles;
        let posteriors = self.sample_posteriors(sample);
        let genotype = (variant_of[haplotypes.0], variant_of[haplotypes.1]);

        let mut sums = vec![StreamingLogSumExp::new(); num_variants * num_variants];
        for (i, &posterior) in posteriors.iter().enumerate() {
            sums[num_variants * variant_of[i / num_alleles] + variant_of[i % num_alleles]].add(posterior);
        }
        let totals: Vec<f64> = sums.iter().map(StreamingLogSumExp::finish).collect();

        let phased = posteriors[haplotypes.0 * num_alleles + haplotypes.1];
        let other_phase = posteriors[haplotypes.1 * num_alleles + haplotypes.0];
        let log_unphased_haplotypes =
            if haplotypes.0 == haplotypes.1 { phased } else { fast_log_sum_exp2(phased, other_phase) };
        let log_phased = totals[num_variants * genotype.0 + genotype.1];
        let log_unphased = if genotype.0 == genotype.1 {
            log_phased
        } else {
            log_sum_exp2(log_phased, totals[num_variants * genotype.1 + genotype.0])
        };

        // Likelihoods don't include the priors, and they are averages over all haplotypes with the same alleles. If a
        // homozygous genotype has several haplotypes, pairs of different ones have half the weight, like in HipSTR
        let log_haplotypes_per_variant = int_log(num_alleles as i32) - int_log(num_variants as i32);
        let homozygous_correction = self.log_homozygous_prior();
        let (heterozygous_correction, unphased_correction, phased_correction) = if self.is_haploid {
            let unphased = int_log(2) + int_log(num_alleles as i32) - int_log(num_variants as i32);
            (0.0, unphased, log_haplotypes_per_variant)
        } else {
            let phased = 2.0 * log_haplotypes_per_variant;
            (self.log_heterozygous_prior(), int_log(2) + phased, phased)
        };
        let log_sample_prob = self.log_sample_probs[sample];
        let (mut likelihoods, mut phased_likelihoods) = (Vec::new(), Vec::new());
        for a in 0..num_variants {
            for b in 0..num_variants {
                if self.is_haploid && a != b {
                    continue;
                }
                let correction = if a == b { homozygous_correction } else { heterozygous_correction };
                let total = totals[a * num_variants + b];
                if b <= a {
                    let both_phases = fast_log_sum_exp2(total, totals[b * num_variants + a]);
                    likelihoods
                        .push((log_sample_prob - (correction + unphased_correction) + both_phases) * LOG_E_BASE_10);
                }
                phased_likelihoods.push((log_sample_prob - (correction + phased_correction) + total) * LOG_E_BASE_10);
            }
        }
        let likelihood_difference = self.likelihood_difference(&likelihoods, genotype);
        GenotypeSummary {
            genotype,
            log_phased,
            log_unphased,
            log_phased_haplotypes: phased,
            log_unphased_haplotypes,
            likelihoods,
            phased_likelihoods,
            likelihood_difference,
        }
    }

    /// The difference between the likelihoods of the genotype and of the next best one, or of the best one if that isn't the
    /// genotype.
    fn likelihood_difference(&self, likelihoods: &[f64], genotype: (usize, usize)) -> f64 {
        let best = max_element(likelihoods);
        let mut second_best =
            likelihoods.iter().filter(|&&other| other < best).fold(-f64::MAX, |max, &other| cxx_max(max, other));
        if second_best == -f64::MAX {
            second_best = best;
        }
        let own =
            if self.is_haploid { likelihoods[genotype.0] } else { likelihoods[genotype_index(genotype.0, genotype.1)] };
        if (best - own).abs() < TOLERANCE {
            best - second_best
        } else {
            own - best
        }
    }
}

/// The position of an unphased genotype in VCF fields with a value for each genotype.
pub fn genotype_index(a: usize, b: usize) -> usize {
    a.max(b) * (a.max(b) + 1) / 2 + a.min(b)
}

/// Phred-scaled likelihoods relative to the most likely genotype.
pub fn phred_scaled(likelihoods: &[f64]) -> Vec<i32> {
    let best = max_element(likelihoods);
    likelihoods.iter().map(|likelihood| f64_to_int(-10.0 * (likelihood - best)).min(999)).collect()
}

/// The genotype of a sample at a repeat, and its probability.
pub struct GenotypeSummary {
    pub genotype: (usize, usize),
    pub log_phased: f64,
    pub log_unphased: f64,
    pub log_phased_haplotypes: f64,
    pub log_unphased_haplotypes: f64,
    /// Base 10 log-likelihoods of all unphased genotypes, or of all alleles for haploid chromosomes
    pub likelihoods: Vec<f64>,
    /// Base 10 log-likelihoods of all phased genotypes
    pub phased_likelihoods: Vec<f64>,
    pub likelihood_difference: f64,
}

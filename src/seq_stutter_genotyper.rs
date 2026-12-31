//! Genotypes a repeat by aligning its reads to candidate haplotypes.

use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::ops::{Range, RangeInclusive};
use std::rc::Rc;

use crate::alignment::Alignment;
use crate::bam_io::pair_name;
use crate::base_quality::{median_base_qualities, BaseQuality};
use crate::debruijn_graph::{smallest_unique_k, DebruijnGraph};
use crate::genotyper::{Genotyper, ReadPhase};
use crate::hap_aligner::{AlignmentTrace, HapAligner};
use crate::haplotype::{HapBlock, Haplotypes, NUM_BLOCKS, REPEAT_BLOCK};
use crate::haplotype_generator::MAX_FLANK_LENGTH;
use crate::log::Log;
use crate::math::{LOG_ONE_HALF, TOLERANCE};
use crate::timer::Timer;

/// The shortest k-mers for the assembly of the sequences next to the repeat
const MIN_KMER: usize = 10;
/// A sequence next to the repeat is repetitive if a part of this length occurs twice in it
const REPETITIVE_KMER: usize = 15;
/// The longest k-mers for the assembly of repetitive sequences
const MAX_KMER: usize = 25;
/// The assembly ignores paths with fewer reads than this
const MIN_EDGE_WEIGHT: i32 = 2;
const MAX_PATHS: usize = 10;

/// The log-likelihood of haplotypes to which a read wasn't aligned
const NOT_ALIGNED: f64 = -100000.0;

/// Limits for the number of candidate haplotypes.
#[derive(Clone, Copy)]
pub struct HaplotypeLimits {
    pub max_haplotypes: usize,
    /// The largest number of alternate sequences on each side of the repeat
    pub max_flanks: usize,
    /// The smallest fraction of samples that have to support an alternate sequence next to the repeat
    pub min_flank_frequency: f64,
    /// Whether to skip loci with a repetitive sequence next to the repeat, and samples with an indel in that sequence.
    /// Otherwise, their genotypes are flagged.
    pub skip_unusual_flanks: bool,
}

/// Which adjacent reads are mates, besides those of the same sample with the same name.
#[derive(Clone, Copy)]
pub struct MateRules {
    /// Reads of different samples with the same name, like in HipSTR v0.7
    pub across_samples: bool,
    /// Reads of the same sample whose names only differ in a suffix like `/1`
    pub numbered: bool,
}

/// CPU seconds spent on parts of the genotyping of a locus.
#[derive(Default)]
pub struct GenotypingTimes {
    pub haplotype_alignment: f64,
    pub flank_assembly: f64,
    pub posteriors: f64,
    pub traceback: f64,
}

/// The alleles to add to and to remove from each haplotype block.
#[derive(Default)]
struct BlockChanges {
    removed: [Vec<usize>; NUM_BLOCKS],
    added: [Vec<Vec<u8>>; NUM_BLOCKS],
}

pub struct SeqStutterGenotyper<'a> {
    pub genotyper: Genotyper,
    pub haplotypes: Haplotypes,
    pub alignments: Vec<Alignment>,
    /// The base of each read that has to match the haplotypes, and from which the read is aligned in both directions. None if
    /// the read has no suitable base
    pub seeds: Vec<Option<usize>>,
    /// For each sample, the reason why it can't be genotyped
    pub filters: Vec<Option<&'static str>>,
    /// For each sample, whether a sequence next to the repeat is repetitive, in the reference or in the reads
    pub has_repetitive_flank: Vec<bool>,
    /// For each sample, whether its reads or its haplotypes have a sequence next to the repeat with an indel, according to
    /// the assembly
    pub has_assembled_indel: Vec<bool>,
    /// Whether the reads reach only a few bases past one of the two ends of the repeat
    pub has_short_flank: bool,
    pub times: GenotypingTimes,
    /// Reads with the same sequence are aligned once, with the median of their base qualities
    pools: Vec<Alignment>,
    pool_of_read: Vec<usize>,
    /// Whether the previous read is the mate of this one, and the genotype probabilities include both already
    is_second_mate: Vec<bool>,
    /// Alignments by pool and haplotype
    traces: HashMap<(usize, usize), Rc<AlignmentTrace>>,
    /// More alignments of pools, which move to `traces` when they are needed. HipSTR doesn't have them yet at that point, so
    /// that some reads are aligned with their own base qualities.
    unused_traces: HashMap<(usize, usize), AlignmentTrace>,
    base_quality: &'a BaseQuality,
    /// Whether the alleles come from a reference panel. If so, no allele is added or removed, except for sequences next to the
    /// repeat.
    has_reference_panel: bool,
}

impl<'a> SeqStutterGenotyper<'a> {
    pub fn new(
        is_haploid: bool,
        phases: &[Vec<ReadPhase>],
        alignments: Vec<Alignment>,
        blocks: [HapBlock; NUM_BLOCKS],
        has_reference_panel: bool,
        mate_rules: MateRules,
        base_quality: &'a BaseQuality,
    ) -> Self {
        let haplotypes = Haplotypes::new(blocks);
        let genotyper = Genotyper::new(is_haploid, phases, haplotypes.num_combinations);
        assert_eq!(genotyper.num_reads(), alignments.len());
        let (pools, pool_of_read) = pool_reads(&alignments);
        let are_mates = |i: usize, j: usize| {
            let (a, b) = (alignments[i].name.as_bytes(), alignments[j].name.as_bytes());
            if genotyper.sample_of_read[i] != genotyper.sample_of_read[j] {
                return mate_rules.across_samples && a == b;
            }
            a == b || mate_rules.numbered && pair_name(a) == pair_name(b)
        };
        let is_second_mate = (0..alignments.len()).map(|i| i > 0 && are_mates(i - 1, i)).collect();
        SeqStutterGenotyper {
            filters: vec![None; genotyper.num_samples],
            has_repetitive_flank: vec![false; genotyper.num_samples],
            has_assembled_indel: vec![false; genotyper.num_samples],
            has_short_flank: false,
            genotyper,
            haplotypes,
            seeds: vec![None; alignments.len()],
            alignments,
            times: GenotypingTimes::default(),
            pools,
            pool_of_read,
            is_second_mate,
            traces: HashMap::new(),
            unused_traces: HashMap::new(),
            base_quality,
            has_reference_panel,
        }
    }

    /// Calculates the genotype probabilities. Returns false if the locus can't be genotyped.
    pub fn genotype(&mut self, limits: &HaplotypeLimits, chrom_seq: &[u8], log: &mut Log) -> bool {
        if self.haplotypes.num_combinations > limits.max_haplotypes {
            log_too_many_haplotypes(self.haplotypes.num_combinations, limits, log);
            return false;
        }

        // Repetitive sequences next to the repeat can cause genotyping errors
        for (block, side) in [(0, "upstream"), (NUM_BLOCKS - 1, "downstream")] {
            let HapBlock { start, end, .. } = self.haplotypes.blocks[block];
            let flank = self.haplotypes.blocks[block].reference();
            if !limits.skip_unusual_flanks {
                // The haplotypes can be shorter than this if the reads don't reach as far
                let (first, last) =
                    if block == 0 { (end - MAX_FLANK_LENGTH, end) } else { (start, start + MAX_FLANK_LENGTH) };
                let complete_flank = chrom_seq[first as usize..last as usize].to_ascii_uppercase();
                if smallest_unique_k(&complete_flank, REPETITIVE_KMER, REPETITIVE_KMER).is_none() {
                    self.has_repetitive_flank.fill(true);
                }
                self.has_short_flank |= flank.len() <= MIN_KMER;
                continue;
            }
            if smallest_unique_k(flank, MIN_KMER, REPETITIVE_KMER).is_none() {
                log.selective(format_args!(
                    "Aborting genotyping of the locus as the sequence {side} of the repeat is too repetitive for accurate \
                     genotyping\n\tFlanking sequence = {}\n",
                    String::from_utf8_lossy(flank)
                ));
                return false;
            }
        }

        log.selective(format_args!("Aligning reads to each candidate haplotype\n"));
        let (all_pools, all_reads) = (vec![true; self.pools.len()], vec![true; self.alignments.len()]);
        self.align_reads(&vec![true; self.haplotypes.num_combinations], &all_pools, &all_reads);
        self.update_posteriors();

        if !self.has_reference_panel {
            if !self.add_stutter_alleles(limits, log) {
                return false;
            }
            self.remove_uncalled_alleles(log);
            let unspanned = self.unspanned_alleles();
            if !unspanned.is_empty() {
                log.selective(format_args!(
                    "Recomputing sample posteriors after removing {} alleles with no spanning reads across 1 blocks\n",
                    unspanned.len()
                ));
                let mut changes = BlockChanges::default();
                changes.removed[REPEAT_BLOCK] = unspanned;
                self.change_alleles(&changes, &all_pools, &all_reads);
            }
        }
        self.assemble_flanks(limits, log)
    }

    fn update_posteriors(&mut self) {
        let timer = Timer::start();
        let is_counted: Vec<bool> = self.is_second_mate.iter().map(|is_second_mate| !is_second_mate).collect();
        self.genotyper.update_posteriors(&is_counted);
        self.times.posteriors += timer.seconds();
    }

    /// The reads of a sample.
    fn reads_of(&self, sample: usize) -> Range<usize> {
        let samples = &self.genotyper.sample_of_read;
        samples.partition_point(|&other| other < sample)..samples.partition_point(|&other| other <= sample)
    }

    /// Aligns the requested pools to the requested haplotypes and updates the likelihoods of the requested reads.
    fn align_reads(&mut self, is_requested: &[bool], pools: &[bool], reads: &[bool]) {
        let timer = Timer::start();
        let num_alleles = self.genotyper.num_alleles;
        let mut aligner = HapAligner::new(&self.haplotypes, self.base_quality);
        let mut pool_probs = vec![0.0; self.pools.len() * num_alleles];
        let mut pool_seeds = vec![None; self.pools.len()];
        for (pool, log_probs) in pool_probs.chunks_exact_mut(num_alleles).enumerate() {
            if pools[pool] {
                let keep_trace = |haplotype, trace| drop(self.unused_traces.insert((pool, haplotype), trace));
                pool_seeds[pool] = aligner.score(&self.pools[pool], is_requested, log_probs, keep_trace);
            }
        }

        let log_read_probs = &mut self.genotyper.log_read_probs;
        for read in (0..reads.len()).filter(|&read| reads[read]) {
            let pool = self.pool_of_read[read];
            self.seeds[read] = pool_seeds[pool];
            for allele in (0..num_alleles).filter(|&allele| is_requested[allele]) {
                log_read_probs[read * num_alleles + allele] = pool_probs[pool * num_alleles + allele];
            }
        }
        // Mates come from the same chromosome copy, so they count as one read with the product of their likelihoods
        for read in (0..reads.len()).filter(|&read| reads[read] && self.is_second_mate[read]) {
            for allele in (0..num_alleles).filter(|&allele| is_requested[allele]) {
                let (first, second) = ((read - 1) * num_alleles + allele, read * num_alleles + allele);
                let total = log_read_probs[first] + log_read_probs[second];
                log_read_probs[first] = total;
                log_read_probs[second] = total;
            }
        }
        self.times.haplotype_alignment += timer.seconds();
    }

    /// Finds the best alignment of each read to the more likely one of its sample's haplotypes. None for reads without a seed.
    fn trace_reads(&mut self) -> Vec<Option<Rc<AlignmentTrace>>> {
        let timer = Timer::start();
        let genotypes = self.genotyper.best_genotypes();
        let mut aligner = None;
        let traces = (0..self.alignments.len())
            .map(|read| {
                let seed = self.seeds[read]?;
                let (a, b) = genotypes[self.genotyper.sample_of_read[read]];
                let (phase, log_probs) = (self.genotyper.phases[read], self.genotyper.read_probs(read));
                let is_from_a = LOG_ONE_HALF + phase.0 + log_probs[a] > LOG_ONE_HALF + phase.1 + log_probs[b];
                let key = (self.pool_of_read[read], if is_from_a { a } else { b });
                let trace = self.traces.entry(key).or_insert_with(|| {
                    Rc::new(self.unused_traces.remove(&key).unwrap_or_else(|| {
                        let aligner =
                            aligner.get_or_insert_with(|| HapAligner::new(&self.haplotypes, self.base_quality));
                        aligner.trace(&self.pools[key.0], seed, key.1)
                    }))
                });
                Some(trace.clone())
            })
            .collect();
        self.times.traceback += timer.seconds();
        traces
    }

    /// The best alignment of a read to one of the haplotypes. If no read with the same sequence was aligned to this haplotype
    /// before, the alignment uses the read's own base qualities instead of the median ones.
    pub fn trace_read(&mut self, read: usize, seed: usize, haplotype: usize) -> Rc<AlignmentTrace> {
        let timer = Timer::start();
        let trace = self.traces.entry((self.pool_of_read[read], haplotype)).or_insert_with(|| {
            Rc::new(HapAligner::new(&self.haplotypes, self.base_quality).trace(&self.alignments[read], seed, haplotype))
        });
        self.times.traceback += timer.seconds();
        trace.clone()
    }

    /// Replaces the alleles, aligns the requested pools to new haplotypes, and updates the genotype probabilities. For the
    /// other reads, new haplotypes are very unlikely.
    fn change_alleles(&mut self, changes: &BlockChanges, pools: &[bool], reads: &[bool]) {
        // With indels next to the repeat, different alleles can add up to the same sequence. These are different haplotypes.
        let old_haplotypes: HashMap<[Vec<u8>; NUM_BLOCKS], usize> = self
            .haplotypes
            .combinations()
            .map(|combination| (self.haplotypes.allele_sequences(&combination), combination.index))
            .collect();
        let blocks =
            std::array::from_fn(|i| self.haplotypes.blocks[i].with_changes(&changes.removed[i], &changes.added[i]));
        let haplotypes = Haplotypes::new(blocks);
        let mut new_index = vec![None; self.haplotypes.num_combinations];
        let mut is_new = vec![true; haplotypes.num_combinations];
        for combination in haplotypes.combinations() {
            if let Some(&old) = old_haplotypes.get(&haplotypes.allele_sequences(&combination)) {
                new_index[old] = Some(combination.index);
                is_new[combination.index] = false;
            }
        }

        let (num_old, num_new) = (self.haplotypes.num_combinations, haplotypes.num_combinations);
        let mut log_read_probs = vec![NOT_ALIGNED; self.alignments.len() * num_new];
        for (old, new) in
            self.genotyper.log_read_probs.chunks_exact(num_old).zip(log_read_probs.chunks_exact_mut(num_new))
        {
            for (log_prob, index) in old.iter().zip(&new_index) {
                if let Some(index) = *index {
                    new[index] = *log_prob;
                }
            }
        }
        self.genotyper.log_read_probs = log_read_probs;
        self.genotyper.num_alleles = num_new;
        self.haplotypes = haplotypes;
        self.traces = std::mem::take(&mut self.traces)
            .into_iter()
            .filter_map(|((pool, haplotype), trace)| Some(((pool, new_index[haplotype]?), trace)))
            .collect();
        self.unused_traces = std::mem::take(&mut self.unused_traces)
            .into_iter()
            .filter_map(|((pool, haplotype), trace)| Some(((pool, new_index[haplotype]?), trace)))
            .collect();
        if changes.added.iter().any(|added| !added.is_empty()) {
            self.align_reads(&is_new, pools, reads);
        }
        self.update_posteriors();
    }

    /// Repeatedly adds alleles that look like stutter artifacts but are common. Returns false if there are too many haplotypes.
    fn add_stutter_alleles(&mut self, limits: &HaplotypeLimits, log: &mut Log) -> bool {
        loop {
            let added = self.stutter_alleles(log);
            if added.is_empty() {
                return true;
            }
            let num_alleles = self.haplotypes.blocks[REPEAT_BLOCK].alleles.len();
            let num_haplotypes = self.haplotypes.num_combinations / num_alleles * (num_alleles + added.len());
            if num_haplotypes > limits.max_haplotypes {
                log_too_many_haplotypes(num_haplotypes, limits, log);
                return false;
            }
            let mut changes = BlockChanges::default();
            changes.added[REPEAT_BLOCK] = added;
            self.change_alleles(&changes, &vec![true; self.pools.len()], &vec![true; self.alignments.len()]);
        }
    }

    /// Sequences of the repeat in reads with stutter that are too common in a sample to be artifacts, sorted by length.
    fn stutter_alleles(&mut self, log: &mut Log) -> Vec<Vec<u8>> {
        let traces = self.trace_reads();
        let mut candidates: BTreeSet<&[u8]> = BTreeSet::new();
        for sample in 0..self.genotyper.num_samples {
            let mut num_spanning = 0;
            let mut stutter_counts: BTreeMap<&[u8], i32> = BTreeMap::new();
            for trace in traces[self.reads_of(sample)].iter().flatten().filter(|trace| trace.spans(&self.haplotypes)) {
                num_spanning += 1;
                match &trace.repeat {
                    Some((0, _)) => {}
                    Some((_, sequence)) => *stutter_counts.entry(sequence).or_default() += 1,
                    None => panic!("an alignment that spans the repeat has no sequence for it"),
                }
            }
            let is_common = |count: i32| count >= 2 && count as f64 / num_spanning as f64 >= 0.15;
            candidates
                .extend(stutter_counts.iter().filter(|(_, &count)| is_common(count)).map(|(sequence, _)| *sequence));
        }
        candidates.retain(|sequence| !self.haplotypes.blocks[REPEAT_BLOCK].contains(sequence));
        if !candidates.is_empty() {
            log.selective(format_args!(
                "Identified {} additional candidate alleles from stutter artifacts\n",
                candidates.len()
            ));
            for sequence in &candidates {
                log.selective(format_args!("\t{}\n", String::from_utf8_lossy(sequence)));
            }
        }
        let mut alleles: Vec<Vec<u8>> = candidates.into_iter().map(<[u8]>::to_vec).collect();
        alleles.sort_by_key(Vec::len);
        alleles
    }

    /// Removes alleles that aren't part of any sample's most likely genotype.
    fn remove_uncalled_alleles(&mut self, log: &mut Log) {
        // Keeps the cache of alignments in the same state as in HipSTR, which also traces the reads here
        self.trace_reads();
        let genotypes = self.genotyper.best_genotypes();
        let mut is_called = self.haplotypes.blocks.each_ref().map(|block| vec![false; block.alleles.len()]);
        for (sample, genotype) in genotypes.into_iter().enumerate() {
            if self.filters[sample].is_none() && self.reads_of(sample).any(|read| self.seeds[read].is_some()) {
                for haplotype in [genotype.0, genotype.1] {
                    for (block, allele) in self.haplotypes.combination(haplotype).alleles.into_iter().enumerate() {
                        is_called[block][allele] = true;
                    }
                }
            }
        }
        let removed =
            is_called.map(|is_called| (1..is_called.len()).filter(|&allele| !is_called[allele]).collect::<Vec<_>>());
        let num_alleles: usize = removed.iter().map(Vec::len).sum();
        if num_alleles > 0 {
            let num_blocks = removed.iter().filter(|alleles| !alleles.is_empty()).count();
            log.selective(format_args!(
                "Recomputing sample posteriors after removing {num_alleles} uncalled alleles across {num_blocks} blocks\n"
            ));
            let changes = BlockChanges { removed, ..BlockChanges::default() };
            self.change_alleles(&changes, &vec![true; self.pools.len()], &vec![true; self.alignments.len()]);
        }
    }

    /// Alleles of the repeat that no read spans without stutter.
    fn unspanned_alleles(&mut self) -> Vec<usize> {
        let genotypes = self.genotyper.best_genotypes();
        let traces = self.trace_reads();
        let mut is_spanned = vec![false; self.haplotypes.blocks[REPEAT_BLOCK].alleles.len()];
        for (read, trace) in traces.iter().enumerate() {
            let Some(trace) = trace else { continue };
            if !trace.spans(&self.haplotypes) || trace.stutter_size() != 0 {
                continue;
            }
            let (a, b) = genotypes[self.genotyper.sample_of_read[read]];
            let (phase, log_probs) = (self.genotyper.phases[read], self.genotyper.read_probs(read));
            let (log_prob_a, log_prob_b) = (phase.0 + log_probs[a], phase.1 + log_probs[b]);
            let is_from_b = !self.genotyper.is_haploid
                && a != b
                && (log_prob_a - log_prob_b).abs() > TOLERANCE
                && log_prob_a <= log_prob_b;
            let haplotype = self.haplotypes.combination(if is_from_b { b } else { a });
            is_spanned[haplotype.alleles[REPEAT_BLOCK]] = true;
        }
        (1..is_spanned.len()).filter(|&allele| !is_spanned[allele]).collect()
    }

    /// Whether a haplotype has an indel next to the repeat.
    fn has_flank_indel(&self, haplotype: usize) -> bool {
        let combination = self.haplotypes.combination(haplotype);
        [0, NUM_BLOCKS - 1].into_iter().any(|block| {
            self.haplotypes.allele(&combination, block).sequence.len()
                != self.haplotypes.blocks[block].reference().len()
        })
    }

    /// Assembles the sequences next to the repeat from the reads of each sample. Returns the alternate sequences, and which samples
    /// have them. None if there are too many.
    fn find_flanks(
        &mut self,
        traces: &[Option<Rc<AlignmentTrace>>],
        limits: &HaplotypeLimits,
        log: &mut Log,
    ) -> Option<(BlockChanges, Vec<bool>)> {
        let num_samples = self.genotyper.num_samples;
        let mut changes = BlockChanges::default();
        let mut realign_sample = vec![false; num_samples];
        let mut num_haplotypes = self.haplotypes.num_combinations;
        let max_kmer = if limits.skip_unusual_flanks { REPETITIVE_KMER } else { MAX_KMER };
        for (block, side) in [(0, "left"), (NUM_BLOCKS - 1, "right")] {
            let reference = self.haplotypes.blocks[block].reference();
            // Without unique k-mers, only the reference sequence is used
            let Some(min_k) = smallest_unique_k(reference, MIN_KMER, max_kmer) else { continue };

            // The samples that support each alternate sequence
            let mut flanks: BTreeMap<Vec<u8>, Vec<usize>> = BTreeMap::new();
            for sample in 0..num_samples {
                if self.filters[sample].is_some() {
                    continue;
                }
                let sequences: Vec<&[u8]> = traces[self.reads_of(sample)]
                    .iter()
                    .flatten()
                    .map(|trace| &trace.flank_sequences[block][..])
                    .collect();
                let Some((k, paths)) = assemble(reference, &sequences, min_k..=max_kmer.min(reference.len() - 1))
                else {
                    self.filters[sample] = Some("FLANK_ASSEMBLY_CYCLIC");
                    continue;
                };
                self.has_repetitive_flank[sample] |= k > REPETITIVE_KMER;
                if paths.len() == 1 {
                    continue;
                }
                let total_weight: i32 = paths.iter().map(|(_, weight)| weight).sum();
                for (sequence, weight) in paths {
                    if sequence == reference || weight as f64 / total_weight as f64 <= 0.25 {
                        continue;
                    }
                    if sequence.len() != reference.len() {
                        // Indels next to the repeat could be confused with different lengths of the repeat
                        if limits.skip_unusual_flanks {
                            self.filters[sample] = Some("FLANK_ASSEMBLY_INDEL");
                            realign_sample[sample] = false;
                            continue;
                        }
                        self.has_assembled_indel[sample] = true;
                    }
                    flanks.entry(sequence).or_default().push(sample);
                    realign_sample[sample] = true;
                }
            }

            flanks.retain(|sequence, samples| {
                if samples.len() as f64 >= limits.min_flank_frequency * num_samples as f64 {
                    return true;
                }
                for &sample in samples.iter() {
                    if self.filters[sample].is_none() {
                        self.filters[sample] = Some("LOW_FREQUENCY_ALT_FLANK");
                        realign_sample[sample] = false;
                    }
                }
                let sequence = String::from_utf8_lossy(sequence);
                log.selective(format_args!("\tPruning low frequency {side} flank\t{sequence}\t{}\n", samples.len()));
                false
            });
            if flanks.is_empty() {
                continue;
            }
            if flanks.len() > limits.max_flanks {
                log.selective(format_args!(
                    "Skipping locus with too many {side} alternate flanking sequences. Found = {}, MAX = {}\n",
                    flanks.len(),
                    limits.max_flanks
                ));
                return None;
            }
            log.selective(format_args!("Identified {} new {side} flank haplotype(s)\n", flanks.len()));
            for (sequence, samples) in &flanks {
                log.selective(format_args!("\t{}\t{}\n", String::from_utf8_lossy(sequence), samples.len()));
            }
            log.selective(format_args!("\t{}\tREF_SEQ\n\n", String::from_utf8_lossy(reference)));
            num_haplotypes *= 1 + flanks.len();
            changes.added[block] = flanks.into_keys().collect();
        }
        if num_haplotypes > limits.max_haplotypes {
            log_too_many_haplotypes(num_haplotypes, limits, log);
            return None;
        }
        Some((changes, realign_sample))
    }

    /// Adds alternate sequences next to the repeat to the haplotypes. Returns false if the locus can't be genotyped.
    fn assemble_flanks(&mut self, limits: &HaplotypeLimits, log: &mut Log) -> bool {
        let traces = self.trace_reads();
        let timer = Timer::start();
        log.selective(format_args!("Reassembling flanking sequences\n"));
        let (filters, has_repetitive_flank) = (self.filters.clone(), self.has_repetitive_flank.clone());
        let mut flanks = self.find_flanks(&traces, limits, log);
        if flanks.is_none() && !limits.skip_unusual_flanks {
            // Without the samples that have an unusual sequence, the others may still be genotyped
            log.selective(format_args!("Trying again without unusual flanking sequences\n"));
            (self.filters, self.has_repetitive_flank) = (filters, has_repetitive_flank);
            self.has_assembled_indel.fill(false);
            flanks = self.find_flanks(&traces, &HaplotypeLimits { skip_unusual_flanks: true, ..*limits }, log);
        }
        self.times.flank_assembly += timer.seconds();
        let Some((changes, realign_sample)) = flanks else { return false };

        // Only samples with new sequences need new alignments
        let reads: Vec<bool> = self.genotyper.sample_of_read.iter().map(|&sample| realign_sample[sample]).collect();
        let mut pools = vec![false; self.pools.len()];
        for (&pool, &realign) in self.pool_of_read.iter().zip(&reads) {
            pools[pool] |= realign;
        }
        let num_realigned = pools.iter().filter(|&&realign| realign).count();
        if num_realigned > 0 {
            log.selective(format_args!(
                "Realigning {num_realigned} out of {} read pools to polish flanking sequences\n",
                pools.len()
            ));
            self.change_alleles(&changes, &pools, &reads);
            if !self.has_reference_panel {
                self.remove_uncalled_alleles(log);
            }
            // A sample can also have an indel that was only found in the reads of another one
            for (sample, (a, b)) in self.genotyper.best_genotypes().into_iter().enumerate() {
                self.has_assembled_indel[sample] |= self.has_flank_indel(a) || self.has_flank_indel(b);
            }
        }
        true
    }
}

fn log_too_many_haplotypes(num_haplotypes: usize, limits: &HaplotypeLimits, log: &mut Log) {
    log.selective(format_args!(
        "Aborting genotyping of the locus as too many candidate haplotypes were found (# Found = {num_haplotypes}, MAX = {})\n \
         See the --max-haps option \n",
        limits.max_haplotypes
    ));
}

/// Finds the sequences that connect the ends of the reference sequence, and the smallest weight of the edges of each one, which
/// is the number of reads with the edge, plus 2 if the reference has it. Uses the shortest k-mers that work, and also returns
/// their length. None if the reads are too repetitive.
fn assemble(
    reference: &[u8],
    sequences: &[&[u8]],
    mut kmers: RangeInclusive<usize>,
) -> Option<(usize, Vec<(Vec<u8>, i32)>)> {
    kmers.find_map(|k| {
        let mut graph = DebruijnGraph::new(k, reference);
        sequences.iter().for_each(|sequence| graph.add_sequence(sequence, 1));
        graph.prune(0.02, MIN_EDGE_WEIGHT);
        (!graph.has_cycles() && graph.has_valid_ends()).then(|| (k, graph.best_paths(MAX_PATHS)))
    })
}

/// Groups reads with the same sequence. Returns one alignment for each group, with the median base qualities, and the group of
/// each read.
fn pool_reads(alignments: &[Alignment]) -> (Vec<Alignment>, Vec<usize>) {
    let mut pool_of_sequence: HashMap<&[u8], usize> = HashMap::new();
    let mut members: Vec<Vec<usize>> = Vec::new();
    let mut pool_of_read = Vec::with_capacity(alignments.len());
    for (read, alignment) in alignments.iter().enumerate() {
        let pool = *pool_of_sequence.entry(&alignment.sequence).or_insert_with(|| {
            members.push(Vec::new());
            members.len() - 1
        });
        members[pool].push(read);
        pool_of_read.push(pool);
    }
    let pools = members
        .iter()
        .map(|reads| {
            let qualities: Vec<&[u8]> = reads.iter().map(|&read| &alignments[read].qualities[..]).collect();
            Alignment { qualities: median_base_qualities(&qualities), ..alignments[reads[0]].clone() }
        })
        .collect();
    (pools, pool_of_read)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bam_io::CigarOp;
    use crate::haplotype_generator::blocks_from_alleles;
    use crate::log::Verbosity;
    use crate::stutter_model::StutterModel;

    const LEFT: &[u8] = b"GTTCAGCATTGGACCTAAGTCGATACCTGAGGATTCAAGCTTGCCATGAATCGTCCTAGAGTTCGCATACTGGTCAATCG";
    const REPEAT: &[u8] = b"ACACACACACACACACACAC";
    const RIGHT: &[u8] = b"TTGACCGATAAGCTGCTTAGGACATCTCGAATGTTCCGCAAGTACTTGGCGATCAAGACCTGTTAGCGTAATGCCTCGAT";

    /// Ten reads of one sample that match the reference between two positions, except for a deletion.
    fn reads(reference: &[u8], start: usize, end: usize, deleted: Range<usize>) -> Vec<Alignment> {
        let mut cigar = vec![CigarOp::new(b'=', (end - start) as i32)];
        if !deleted.is_empty() {
            cigar = vec![
                CigarOp::new(b'=', (deleted.start - start) as i32),
                CigarOp::new(b'D', deleted.len() as i32),
                CigarOp::new(b'=', (end - deleted.end) as i32),
            ];
        }
        let sequence = [&reference[start..deleted.start], &reference[deleted.end..end]].concat();
        let gap = vec![b'-'; deleted.len()];
        let aligned_bases = [&reference[start..deleted.start], &gap, &reference[deleted.end..end]].concat();
        (0..10)
            .map(|i| Alignment {
                name: format!("read{i}"),
                start: start as i32,
                stop: end as i32 - 1,
                is_reverse_strand: false,
                cigar: cigar.clone(),
                qualities: vec![b'I'; sequence.len()],
                sequence: sequence.clone(),
                aligned_bases: aligned_bases.clone(),
                use_for_haplotypes: true,
            })
            .collect()
    }

    /// Genotypes a sample, and passes the genotyper to a function that checks the result.
    fn check(left: &[u8], reads: &[Alignment], skip_unusual_flanks: bool, check: impl Fn(bool, &SeqStutterGenotyper)) {
        let limits =
            HaplotypeLimits { max_haplotypes: 1000, max_flanks: 4, min_flank_frequency: 0.01, skip_unusual_flanks };
        check_with_limits(left, reads, &limits, check);
    }

    fn check_with_limits(
        left: &[u8],
        reads: &[Alignment],
        limits: &HaplotypeLimits,
        check: impl Fn(bool, &SeqStutterGenotyper),
    ) {
        let reference = [left, REPEAT, RIGHT].concat();
        let base_quality = BaseQuality::new();
        let model = StutterModel::default_for_period(2);
        let Ok(blocks) = blocks_from_alleles(left.len() as i32, &[REPEAT.to_vec()], &reference, reads, model) else {
            panic!("no haplotypes")
        };
        let phases = [vec![(0.0, 0.0); reads.len()]];
        let mate_rules = MateRules { across_samples: false, numbered: true };
        let mut genotyper =
            SeqStutterGenotyper::new(false, &phases, reads.to_vec(), blocks, false, mate_rules, &base_quality);
        let is_genotyped = genotyper.genotype(limits, &reference, &mut Log::new(Verbosity::Silent));
        check(is_genotyped, &genotyper);
    }

    #[test]
    fn mates_are_recognized_by_their_names() {
        let reference = [LEFT, REPEAT, RIGHT].concat();
        let mut reads = reads(&reference, 42, 138, 117..119);
        for (read, name) in reads.iter_mut().zip(["a", "a", "b/1", "b/2", "c/1", "d/2", "e", "e", "f/1", "f/2"]) {
            read.name = name.to_string();
        }
        // The second sample starts at the second read with the name e
        let phases = [vec![(0.0, 0.0); 7], vec![(0.0, 0.0); 3]];
        let is_second_mate = |across_samples: bool, numbered: bool| {
            let base_quality = BaseQuality::new();
            let model = StutterModel::default_for_period(2);
            let blocks = blocks_from_alleles(LEFT.len() as i32, &[REPEAT.to_vec()], &reference, &reads, model);
            let Ok(blocks) = blocks else { panic!("no haplotypes") };
            let rules = MateRules { across_samples, numbered };
            let genotyper =
                SeqStutterGenotyper::new(false, &phases, reads.clone(), blocks, false, rules, &base_quality);
            (0..reads.len()).filter(|&i| genotyper.is_second_mate[i]).collect::<Vec<_>>()
        };
        assert_eq!(is_second_mate(false, true), [1, 3, 9]);
        assert_eq!(is_second_mate(true, false), [1, 7]);
    }

    #[test]
    fn indels_next_to_the_repeat_become_part_of_the_haplotypes() {
        let reference = [LEFT, REPEAT, RIGHT].concat();
        let deleted = 117..119;
        let reads = reads(&reference, 42, 138, deleted);
        check(LEFT, &reads, false, |is_genotyped, genotyper| {
            assert!(is_genotyped && genotyper.filters == [None] && genotyper.has_assembled_indel == [true]);
            let (a, b) = genotyper.genotyper.best_genotypes()[0];
            for haplotype in [a, b] {
                let combination = genotyper.haplotypes.combination(haplotype);
                let lengths = [0, 1, 2].map(|block| genotyper.haplotypes.allele(&combination, block).sequence.len());
                assert_eq!(lengths, [35, 20, 33]);
            }
        });
        check(LEFT, &reads, true, |is_genotyped, genotyper| {
            assert!(is_genotyped && genotyper.filters == [Some("FLANK_ASSEMBLY_INDEL")]);
        });
        // If there are too many haplotypes with the indel, only samples without it are genotyped
        for (max_haplotypes, max_flanks) in [(1, 4), (1000, 0)] {
            let limits =
                HaplotypeLimits { max_haplotypes, max_flanks, min_flank_frequency: 0.01, skip_unusual_flanks: false };
            check_with_limits(LEFT, &reads, &limits, |is_genotyped, genotyper| {
                assert!(is_genotyped && genotyper.filters == [Some("FLANK_ASSEMBLY_INDEL")]);
                assert_eq!(genotyper.has_assembled_indel, [false]);
            });
        }
    }

    #[test]
    fn repetitive_sequences_are_found_even_if_no_read_reaches_them() {
        // The reads only cover 10 bases before the repeat, which are too few for the haplotypes to contain any 15-mer
        let short_reads = |left: &[u8]| reads(&[left, REPEAT, RIGHT].concat(), 70, 138, 100..100);
        check(LEFT, &short_reads(LEFT), false, |is_genotyped, genotyper| {
            assert!(is_genotyped && genotyper.has_repetitive_flank == [false] && genotyper.has_short_flank);
        });
        let repetitive = [&LEFT[..46], &LEFT[63..], &LEFT[63..]].concat();
        check(&repetitive, &short_reads(&repetitive), false, |is_genotyped, genotyper| {
            assert!(is_genotyped && genotyper.has_repetitive_flank == [true] && genotyper.has_short_flank);
        });
        check(&repetitive, &short_reads(&repetitive), true, |is_genotyped, _| assert!(!is_genotyped));
    }
}

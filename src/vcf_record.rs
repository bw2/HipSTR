//! The VCF output: the header and the record of a locus.

use std::collections::{BTreeMap, HashMap};
use std::fmt::{Display, Write};
use std::rc::Rc;

use crate::alignment::{length_difference, Alignment};
use crate::binomial::binomial_cdf;
use crate::genotyper::{genotype_index, phred_scaled, GenotypeSummary};
use crate::hap_aligner::AlignmentTrace;
use crate::haplotype::{HapBlock, NUM_BLOCKS, REPEAT_BLOCK};
use crate::hts::FastaReader;
use crate::log::Log;
use crate::math::{exp, log10, log_sum_exp, log_sum_exp2, LOG_ONE_HALF, TOLERANCE};
use crate::region::Region;
use crate::seq_stutter_genotyper::SeqStutterGenotyper;

/// Reads whose log-likelihoods for the two alleles differ by less than this aren't assigned to one of them
const ASSIGNMENT_TOLERANCE: f64 = 0.1;

/// Genotypes of samples with fewer reads are flagged
const MIN_DEPTH: i32 = 10;
/// Genotypes of samples with a larger fraction of reads with an indel next to the repeat are flagged
const MAX_FLANK_INDEL_FRACTION: f32 = 0.15;

/// The optional parts of the output for each locus.
#[derive(Clone)]
pub struct OutputOptions {
    pub likelihoods: bool,
    pub phred_scaled_likelihoods: bool,
    pub phased_likelihoods: bool,
    pub all_reads: bool,
    pub most_likely_all_reads: bool,
    pub filters: bool,
    /// Whether less reliable genotypes get flags instead of PASS
    pub flag_weak_calls: bool,
    pub haplotypes: bool,
    /// Genotypes of samples with a larger fraction of reads with an indel next to the repeat are left out
    pub max_flank_indel_fraction: f32,
    pub visualization: bool,
    /// Whether the visualization includes the alignments to the reference genome
    pub visualize_original_alignments: bool,
}

/// Alignments of a sample's reads for the visualization, for each of the two alleles.
#[derive(Default, Clone)]
pub struct SampleAlignments {
    pub to_reference: [Vec<Alignment>; 2],
    pub to_haplotypes: [Vec<Rc<AlignmentTrace>>; 2],
}

/// The VCF record of a locus and the data for its visualization.
pub struct LocusRecord {
    pub position: i32,
    pub text: String,
    pub alignments: Vec<SampleAlignments>,
    /// The genotype of each sample that has one, as length differences from the reference
    pub genotypes: BTreeMap<String, String>,
}

/// What is known about the reads of a sample.
#[derive(Default, Clone)]
struct ReadSummary {
    num_reads: i32,
    num_with_snps: i32,
    /// Reads with SNPs, by the more likely chromosome copy
    num_phased: [i32; 2],
    num_with_stutter: i32,
    num_with_flank_indel: i32,
    /// Reads that clearly support one allele, by allele, and how many of them are from the reverse strand
    num_assigned: [i32; 2],
    num_assigned_reverse: [i32; 2],
    /// The log-probability of each read to come from the first chromosome copy
    log_first_phases: Vec<f64>,
    /// Length differences from the reference in the original alignments and in the alignments to the haplotypes
    length_differences: Vec<i32>,
    most_likely_length_differences: Vec<i32>,
}

impl ReadSummary {
    fn exceeds_flank_indel_fraction(&self, max_fraction: f32) -> bool {
        self.num_with_flank_indel as f32 > max_fraction * self.num_reads as f32
    }

    /// The reasons why a genotype is less reliable than others, or PASS if there are none.
    fn flags(&self, locus: &SeqStutterGenotyper, sample: usize) -> String {
        let flags = [
            ("LOW_DEPTH", self.num_reads < MIN_DEPTH || locus.has_short_flank),
            ("FLANK_INDEL_FRAC", self.exceeds_flank_indel_fraction(MAX_FLANK_INDEL_FRACTION)),
            ("FLANK_ASSEMBLY_INDEL", locus.has_assembled_indel[sample]),
            ("REPETITIVE_FLANK", locus.has_repetitive_flank[sample]),
        ];
        let flags = join(flags.iter().filter(|(_, is_set)| *is_set).map(|(name, _)| name), ";");
        if flags.is_empty() {
            "PASS".to_string()
        } else {
            flags
        }
    }
}

/// The alleles of a repeat as they are written to the VCF.
struct VcfAlleles {
    position: i32,
    /// In the order of the haplotype block
    sequences: Vec<Vec<u8>>,
    /// How many bases were removed from both ends of the haplotype block's sequences. Negative if bases were added.
    trimmed: [i32; 2],
}

impl VcfAlleles {
    /// Shortens the sequences of the haplotype block to the repeat, if all alleles have the same bases next to it, or extends
    /// them to the complete repeat.
    fn new(region: &Region, block: &HapBlock, chrom_seq: &[u8]) -> Self {
        let mut sequences: Vec<Vec<u8>> = block.alleles.iter().map(|allele| allele.sequence.clone()).collect();
        let count_shared = |sequences: &[Vec<u8>], limit: i32, base_of: fn(&[u8], usize) -> u8| {
            let is_shared = |i: &usize| {
                sequences.iter().all(|other| i + 1 < other.len() && base_of(other, *i) == base_of(&sequences[0], *i))
            };
            (0..limit.max(0) as usize).take_while(is_shared).count()
        };
        let left_trim = count_shared(&sequences, region.start - block.start, |sequence, i| sequence[i]);
        sequences.iter_mut().for_each(|sequence| drop(sequence.drain(..left_trim)));
        let right_trim =
            count_shared(&sequences, block.end - region.stop, |sequence, i| sequence[sequence.len() - 1 - i]);
        sequences.iter_mut().for_each(|sequence| sequence.truncate(sequence.len() - right_trim));

        let (start, end) = (block.start + left_trim as i32, block.end - right_trim as i32);
        let reference = |start: i32, end: i32| {
            if start < end {
                chrom_seq[start as usize..end as usize].to_ascii_uppercase()
            } else {
                Vec::new()
            }
        };
        let (mut left, right) = (reference(region.start, start), reference(end, region.stop));
        let mut position = start.min(region.start);
        // The first base has to be the same in all alleles if one of them would be empty otherwise
        if left.is_empty()
            && sequences[1..].iter().any(|other| other.first().is_none_or(|&base| base != sequences[0][0]))
        {
            position -= 1;
            left = reference(position, position + 1);
        }
        for sequence in &mut sequences {
            *sequence = [&left[..], &sequence[..], &right[..]].concat();
        }
        let trimmed = [left_trim as i32 - left.len() as i32, right_trim as i32 - right.len() as i32];
        VcfAlleles { position: position + 1, sequences, trimmed }
    }

    /// The indices of the alleles in the order of the VCF: the reference allele, then the others by length and sequence.
    fn order(&self) -> Vec<usize> {
        // Of identical alleles, all get the index of the last one
        let indices: BTreeMap<(usize, &[u8]), usize> =
            self.sequences.iter().enumerate().map(|(i, sequence)| ((sequence.len(), &sequence[..]), i)).collect();
        let mut others: Vec<(usize, &[u8])> =
            self.sequences[1..].iter().map(|other| (other.len(), &other[..])).collect();
        others.sort_unstable();
        let reference = (self.sequences[0].len(), &self.sequences[0][..]);
        std::iter::once(reference).chain(others).map(|allele| indices[&allele]).collect()
    }
}

/// Writes the record of a locus after its genotypes were calculated. `sample_names` are the samples with reads at the locus,
/// and `output_samples` are those with a column in the VCF.
pub fn write_record(
    locus: &mut SeqStutterGenotyper,
    region: &Region,
    chrom_seq: &[u8],
    sample_names: &[&str],
    output_samples: &[String],
    options: &OutputOptions,
    log: &mut Log,
) -> LocusRecord {
    let alleles = VcfAlleles::new(region, &locus.haplotypes.blocks[REPEAT_BLOCK], chrom_seq);
    let length_differences: Vec<i32> =
        alleles.sequences.iter().map(|sequence| sequence.len() as i32 - alleles.sequences[0].len() as i32).collect();
    let combinations: Vec<[usize; NUM_BLOCKS]> =
        locus.haplotypes.combinations().map(|combination| combination.alleles).collect();
    let allele_of: Vec<usize> = combinations.iter().map(|alleles| alleles[REPEAT_BLOCK]).collect();
    let is_haploid = locus.genotyper.is_haploid;

    let haplotypes = locus.genotyper.best_genotypes();
    let genotypes: Vec<GenotypeSummary> = haplotypes
        .iter()
        .enumerate()
        .map(|(sample, &haplotypes)| locus.genotyper.summarize(sample, haplotypes, alleles.sequences.len(), &allele_of))
        .collect();
    let (reads, alignments) = summarize_reads(locus, region, &haplotypes, &allele_of, &length_differences, options);
    let sample_indices: HashMap<&str, usize> = sample_names.iter().enumerate().map(|(i, name)| (*name, i)).collect();

    // Count the alleles of the samples in the output
    let mut allele_counts = vec![0; alleles.sequences.len()];
    let (mut num_skipped, mut num_filtered, mut num_chromosomes) = (0, 0, 0);
    for &sample in output_samples.iter().filter_map(|name| sample_indices.get(&name[..])) {
        if reads[sample].num_reads == 0 {
            continue;
        }
        if reads[sample].exceeds_flank_indel_fraction(options.max_flank_indel_fraction) {
            num_filtered += 1;
        } else if locus.filters[sample].is_some() {
            num_skipped += 1;
        } else {
            let (a, b) = genotypes[sample].genotype;
            allele_counts[a] += 1;
            num_chromosomes += 1;
            if !is_haploid {
                allele_counts[b] += 1;
                num_chromosomes += 1;
            }
        }
    }
    let order = alleles.order();
    let mut vcf_index = vec![0; order.len()];
    order.iter().enumerate().for_each(|(new, &old)| vcf_index[old] = new);
    let sequence_of = |allele: usize| String::from_utf8_lossy(&alleles.sequences[allele]);
    log.selective(format_args!("Allele counts\n"));
    for &allele in &order {
        log.selective(format_args!("\t{} {}\n", sequence_of(allele), allele_counts[allele]));
    }

    let mut text = String::new();
    let name = if region.name.is_empty() { "." } else { &region.name };
    let alternates =
        if order.len() == 1 { ".".to_string() } else { join(order[1..].iter().map(|&i| sequence_of(i)), ",") };
    let _ =
        write!(text, "{}\t{}\t{name}\t{}\t{alternates}\t.\t.\t", region.chrom, alleles.position, sequence_of(order[0]));

    let model = &locus.haplotypes.blocks[REPEAT_BLOCK].repeat.as_ref().unwrap().stutter_model;
    for (prefix, changes) in [("INFRAME", model.in_frame), ("OUTFRAME", model.out_of_frame)] {
        let _ = write!(
            text,
            "{prefix}_PGEOM={:.2};{prefix}_UP={:.2};{prefix}_DOWN={:.2};",
            changes.geom, changes.up, changes.down
        );
    }
    let _ = write!(
        text,
        "START={};END={};PERIOD={};NSKIP={num_skipped};NFILT={num_filtered};",
        region.start + 1,
        region.stop,
        region.period
    );
    if order.len() > 1 {
        let _ = write!(text, "BPDIFFS={};", join(order[1..].iter().map(|&i| length_differences[i]), ","));
    }
    let counted: Vec<&ReadSummary> = output_samples
        .iter()
        .filter_map(|name| sample_indices.get(&name[..]).copied())
        .filter(|&sample| {
            locus.filters[sample].is_none()
                && !reads[sample].exceeds_flank_indel_fraction(options.max_flank_indel_fraction)
        })
        .map(|sample| &reads[sample])
        .collect();
    let total = |count: fn(&ReadSummary) -> i32| counted.iter().map(|reads| count(reads)).sum::<i32>();
    let _ = write!(
        text,
        "DP={};DSNP={};DSTUTTER={};DFLANKINDEL={};AN={num_chromosomes};REFAC={}",
        total(|reads| reads.num_reads),
        total(|reads| reads.num_with_snps),
        total(|reads| reads.num_with_stutter),
        total(|reads| reads.num_with_flank_indel),
        allele_counts[0]
    );
    if order.len() > 1 {
        let _ = write!(text, ";AC={}", join(order[1..].iter().map(|&i| allele_counts[i]), ","));
    }

    // Alternate sequences next to the repeat
    let flanks = if options.haplotypes { alternate_flanks(locus, &alleles) } else { [None, None] };
    for (flank, field) in flanks.iter().zip(["LFLANKS", "RFLANKS"]) {
        if let Some(sequences) = flank {
            let _ = write!(
                text,
                ";{field}={}",
                join(sequences.iter().map(|sequence| String::from_utf8_lossy(sequence)), ",")
            );
        }
    }
    let has_alternate_flanks = flanks.iter().any(Option::is_some);

    let format: Vec<&str> = [
        ("GT:GB:Q", true),
        ("PQ", !is_haploid),
        ("DP", true),
        ("DSNP", !is_haploid),
        ("DSTUTTER:DFLANKINDEL", true),
        ("PDP:PSNP", !is_haploid),
        ("GLDIFF", true),
        ("AB:DAB:FS", !is_haploid),
        ("ALLREADS", options.all_reads),
        ("MALLREADS", options.most_likely_all_reads),
        ("GL", options.likelihoods),
        ("PL", options.phred_scaled_likelihoods),
        ("PHASEDGL", options.phased_likelihoods && !is_haploid),
        ("HQ:PHQ", has_alternate_flanks),
        ("LFGT", flanks[0].is_some()),
        ("RFGT", flanks[1].is_some()),
        ("FILTER", options.filters),
    ]
    .into_iter()
    .filter_map(|(fields, is_included)| is_included.then_some(fields))
    .collect();
    let format = format.join(":");
    let _ = write!(text, "\t{format}");

    let mut genotype_labels = BTreeMap::new();
    let mut filter_counts: BTreeMap<&str, i32> = BTreeMap::new();
    for name in output_samples {
        text.push('\t');
        let sample = sample_indices.get(&name[..]).copied();
        let filter = match sample {
            None => Some("NO_READS"),
            Some(sample) if reads[sample].num_reads == 0 => Some("NO_READS"),
            Some(sample) if locus.filters[sample].is_some() => locus.filters[sample],
            Some(sample) if reads[sample].exceeds_flank_indel_fraction(options.max_flank_indel_fraction) => {
                Some("FLANK_INDEL_FRAC")
            }
            _ => None,
        };
        if let Some(filter) = filter {
            if options.filters {
                let num_fields = format.matches(':').count();
                let _ = write!(text, "{}{filter}", ".:".repeat(num_fields));
            } else {
                text.push('.');
            }
            // Samples without any read at the locus aren't counted
            if sample.is_some() {
                *filter_counts.entry(filter).or_default() += 1;
            }
            continue;
        }

        let sample = sample.unwrap();
        let (genotype, reads) = (&genotypes[sample], &reads[sample]);
        let (a, b) = genotype.genotype;
        let label = format!("{}|{}", length_differences[a], length_differences[b]);
        if is_haploid {
            let _ = write!(text, "{}:{}:{:.2}", vcf_index[a], length_differences[a], exp(genotype.log_unphased));
            let _ = write!(text, ":{}:{}:{}", reads.num_reads, reads.num_with_stutter, reads.num_with_flank_indel);
        } else {
            let first_phase_reads = exp(log_sum_exp(&reads.log_first_phases));
            let _ = write!(
                text,
                "{}|{}:{label}:{:.2}:{:.2}:{}:{}:{}:{}:{:.2}|{:.2}:{}|{}",
                vcf_index[a],
                vcf_index[b],
                exp(genotype.log_unphased),
                exp(genotype.log_phased),
                reads.num_reads,
                reads.num_with_snps,
                reads.num_with_stutter,
                reads.num_with_flank_indel,
                first_phase_reads,
                reads.num_reads as f64 - first_phase_reads,
                reads.num_phased[0],
                reads.num_phased[1],
            );
        }
        if order.len() == 1 {
            text.push_str(":.");
        } else {
            let _ = write!(text, ":{:.2}", genotype.likelihood_difference);
        }
        if !is_haploid {
            if haplotypes[sample].0 == haplotypes[sample].1 {
                text.push_str(":0:.:0");
            } else {
                let num_assigned = reads.num_assigned[0] + reads.num_assigned[1];
                let _ = write!(
                    text,
                    ":{:.2}:{num_assigned}:{:.2}",
                    log_allele_bias(reads.num_assigned),
                    log_strand_bias(reads)
                );
            }
        }
        if options.all_reads {
            let _ = write!(text, ":{}", histogram(&reads.length_differences));
        }
        if options.most_likely_all_reads {
            let _ = write!(text, ":{}", histogram(&reads.most_likely_length_differences));
        }
        // The positions of the genotypes' likelihoods in the order of the VCF
        let unphased_order: Vec<usize> = if is_haploid {
            order.clone()
        } else {
            (0..order.len())
                .flat_map(|i| (0..=i).map(move |j| (i, j)))
                .map(|(i, j)| genotype_index(order[i], order[j]))
                .collect()
        };
        if options.likelihoods {
            let _ =
                write!(text, ":{}", join(unphased_order.iter().map(|&i| two_decimals(genotype.likelihoods[i])), ","));
        }
        if options.phred_scaled_likelihoods {
            let values = phred_scaled(&genotype.likelihoods);
            let _ = write!(text, ":{}", join(unphased_order.iter().map(|&i| values[i]), ","));
        }
        if options.phased_likelihoods && !is_haploid {
            let num_alleles = order.len();
            let phased_order = order.iter().flat_map(|a| order.iter().map(move |b| a * num_alleles + b));
            let _ = write!(text, ":{}", join(phased_order.map(|i| two_decimals(genotype.phased_likelihoods[i])), ","));
        }
        if has_alternate_flanks {
            let (a, b) = haplotypes[sample];
            let _ = write!(
                text,
                ":{:.2}:{:.2}",
                exp(genotype.log_unphased_haplotypes),
                exp(genotype.log_phased_haplotypes)
            );
            for (flank, block) in flanks.iter().zip([0, NUM_BLOCKS - 1]) {
                if flank.is_some() {
                    let _ = write!(text, ":{}", combinations[a][block]);
                    if !is_haploid {
                        let _ = write!(text, "|{}", combinations[b][block]);
                    }
                }
            }
        }
        if options.filters {
            let flags = if options.flag_weak_calls { reads.flags(locus, sample) } else { "PASS".to_string() };
            let _ = write!(text, ":{flags}");
        }
        genotype_labels.insert(name.clone(), label);
    }

    if !filter_counts.is_empty() {
        let num_filtered: i32 = filter_counts.values().sum();
        log.selective(format_args!("Filtered {num_filtered} sample genotypes for the following reasons:\t"));
        for (filter, count) in filter_counts {
            log.selective(format_args!("{count}={filter}\t"));
        }
        log.selective(format_args!("\n"));
    }
    LocusRecord { position: alleles.position, text, alignments, genotypes: genotype_labels }
}

/// Finds the most likely alignment of each read to the haplotypes of its sample, and summarizes the reads of each sample.
fn summarize_reads(
    locus: &mut SeqStutterGenotyper,
    region: &Region,
    haplotypes: &[(usize, usize)],
    allele_of: &[usize],
    allele_lengths: &[i32],
    options: &OutputOptions,
) -> (Vec<ReadSummary>, Vec<SampleAlignments>) {
    let mut summaries = vec![ReadSummary::default(); haplotypes.len()];
    let mut alignments = vec![SampleAlignments::default(); haplotypes.len()];
    for read in 0..locus.alignments.len() {
        let Some(seed) = locus.seeds[read] else { continue };
        let sample = locus.genotyper.sample_of_read[read];
        let summary = &mut summaries[sample];
        let (a, b) = haplotypes[sample];
        let phase = locus.genotyper.phases[read];
        let has_snps = (phase.0 - phase.1).abs() > TOLERANCE;
        let log_probs = locus.genotyper.read_probs(read);
        let log_first = LOG_ONE_HALF + phase.0 + log_probs[a];
        summary.log_first_phases.push(log_first - log_sum_exp2(log_first, LOG_ONE_HALF + phase.1 + log_probs[b]));

        // Assign the read to one of the two alleles
        let mut allele = 0;
        let (log_prob_a, log_prob_b) = (phase.0 + log_probs[a], phase.1 + log_probs[b]);
        let is_reverse = locus.alignments[read].is_reverse_strand;
        if !locus.genotyper.is_haploid && (a != b || has_snps) && (log_prob_a - log_prob_b).abs() > ASSIGNMENT_TOLERANCE
        {
            allele = if log_prob_a > log_prob_b { 0 } else { 1 };
            summary.num_assigned[allele] += 1;
            summary.num_assigned_reverse[allele] += is_reverse as i32;
        }
        let haplotype = [a, b][allele];
        let trace = locus.trace_read(read, seed, haplotype);
        summary.num_reads += 1;
        summary.num_with_stutter += (trace.stutter_size() != 0) as i32;
        summary.num_with_flank_indel += trace.has_flank_indel as i32;
        if has_snps {
            summary.num_with_snps += 1;
            summary.num_phased[(phase.0 <= phase.1) as usize] += 1;
        }

        let read = &locus.alignments[read];
        summary.length_differences.extend(length_difference(
            &read.cigar,
            read.start,
            region.start - region.period,
            region.stop + region.period,
        ));
        if trace.aligned.start < (region.start - 4).max(0) && trace.aligned.stop > region.stop + 4 {
            summary.most_likely_length_differences.push(allele_lengths[allele_of[haplotype]] + trace.stutter_size());
        }
        if options.visualization {
            if options.visualize_original_alignments {
                alignments[sample].to_reference[allele].push(read.clone());
            }
            alignments[sample].to_haplotypes[allele].push(trace);
        }
    }
    (summaries, alignments)
}

/// The sequences to the left and to the right of the VCF's alleles, if there is more than one.
fn alternate_flanks(locus: &SeqStutterGenotyper, alleles: &VcfAlleles) -> [Option<Vec<Vec<u8>>>; 2] {
    let blocks = &locus.haplotypes.blocks;
    let repeat = blocks[REPEAT_BLOCK].reference();
    let [left_trim, right_trim] = alleles.trimmed;
    let add_left = |sequence: &[u8]| match usize::try_from(left_trim) {
        Ok(trimmed) => [sequence, &repeat[..trimmed]].concat(),
        Err(_) => sequence[..sequence.len() - left_trim.unsigned_abs() as usize].to_vec(),
    };
    let add_right = |sequence: &[u8]| match usize::try_from(right_trim) {
        Ok(trimmed) => [&repeat[repeat.len() - trimmed..], sequence].concat(),
        Err(_) => sequence[right_trim.unsigned_abs() as usize..].to_vec(),
    };
    let sequences = |block: &HapBlock, add: &dyn Fn(&[u8]) -> Vec<u8>| {
        (block.alleles.len() > 1).then(|| block.alleles.iter().map(|allele| add(&allele.sequence)).collect())
    };
    [sequences(&blocks[0], &add_left), sequences(&blocks[NUM_BLOCKS - 1], &add_right)]
}

/// The log10 of the p-value of a binomial test for equal numbers of reads from both alleles.
fn log_allele_bias(num_reads: [i32; 2]) -> f64 {
    let total = num_reads[0] + num_reads[1];
    if total == 0 {
        1.0
    } else if num_reads[0] == num_reads[1] {
        0.0
    } else {
        log10((2.0 * binomial_cdf(num_reads[0].min(num_reads[1]), total, 0.5)).min(1.0))
    }
}

/// The log10 of the p-value of Fisher's exact test for equal fractions of reverse-strand reads for both alleles.
fn log_strand_bias(reads: &ReadSummary) -> f64 {
    extern "C" {
        fn kt_fisher_exact(
            n11: i32,
            n12: i32,
            n21: i32,
            n22: i32,
            left: *mut f64,
            right: *mut f64,
            two: *mut f64,
        ) -> f64;
    }
    let (all, reverse) = (reads.num_assigned, reads.num_assigned_reverse);
    let (mut left, mut right, mut two_sided) = (0.0, 0.0, 0.0);
    // SAFETY: the pointers are valid for writes
    unsafe {
        kt_fisher_exact(
            all[0] - reverse[0],
            reverse[0],
            all[1] - reverse[1],
            reverse[1],
            &mut left,
            &mut right,
            &mut two_sided,
        );
    }
    log10(two_sided.min(1.0))
}

/// Lists how often each value occurs, like `-1|2;0|3`.
fn histogram(values: &[i32]) -> String {
    let mut counts: BTreeMap<i32, i32> = BTreeMap::new();
    values.iter().for_each(|&value| *counts.entry(value).or_default() += 1);
    if counts.is_empty() {
        return ".".to_string();
    }
    join(counts.iter().map(|(value, count)| format!("{value}|{count}")), ";")
}

fn two_decimals(value: f64) -> String {
    format!("{value:.2}")
}

fn join<T: Display>(values: impl Iterator<Item = T>, separator: &str) -> String {
    let mut joined = String::new();
    for (i, value) in values.enumerate() {
        let _ = write!(joined, "{}{value}", if i > 0 { separator } else { "" });
    }
    joined
}

pub fn vcf_header(
    fasta: &FastaReader,
    fasta_path: &str,
    command: &str,
    sample_names: &[String],
    options: &OutputOptions,
) -> String {
    let mut header = format!("##fileformat=VCFv4.1\n##command={command}\n##reference={fasta_path}\n");
    for (name, length) in fasta.contigs() {
        let _ = writeln!(header, "##contig=<ID={name},length={length}>");
    }
    let mut add_fields = |kind: &str, fields: &[(&str, &str, &str, &str)]| {
        for (id, number, value_type, description) in fields {
            let _ =
                writeln!(header, "##{kind}=<ID={id},Number={number},Type={value_type},Description=\"{description}\">");
        }
    };
    add_fields(
        "INFO",
        &[
            ("INFRAME_PGEOM", "1", "Float", "Parameter for in-frame geometric step size distribution"),
            ("INFRAME_UP", "1", "Float", "Probability that stutter causes an in-frame increase in obs. STR size"),
            ("INFRAME_DOWN", "1", "Float", "Probability that stutter causes an in-frame decrease in obs. STR size"),
            ("OUTFRAME_PGEOM", "1", "Float", "Parameter for out-of-frame geometric step size distribution"),
            (
                "OUTFRAME_UP",
                "1",
                "Float",
                "Probability that stutter causes an out-of-frame increase in read's STR size",
            ),
            (
                "OUTFRAME_DOWN",
                "1",
                "Float",
                "Probability that stutter causes an out-of-frame decrease in read's STR size",
            ),
            ("BPDIFFS", "A", "Integer", "Base pair difference of each alternate allele from the reference allele"),
            ("START", "1", "Integer", "Inclusive start coodinate for the repetitive portion of the reference allele"),
            ("END", "1", "Integer", "Inclusive end coordinate for the repetitive portion of the reference allele"),
            ("PERIOD", "1", "Integer", "Length of STR motif"),
            ("AN", "1", "Integer", "Total number of alleles in called genotypes"),
            ("REFAC", "1", "Integer", "Reference allele count"),
            ("AC", "A", "Integer", "Alternate allele counts"),
            ("NSKIP", "1", "Integer", "Number of samples not genotyped due to various issues"),
            ("NFILT", "1", "Integer", "Number of samples whose genotypes were filtered due to various issues"),
            ("DP", "1", "Integer", "Total number of valid reads used to genotype all samples"),
            ("DSNP", "1", "Integer", "Total number of reads with SNP phasing information"),
            ("DSTUTTER", "1", "Integer", "Total number of reads with a stutter indel in the STR region"),
            ("DFLANKINDEL", "1", "Integer", "Total number of reads with an indel in the regions flanking the STR"),
        ],
    );
    if options.haplotypes {
        add_fields(
            "INFO",
            &[
                ("LFLANKS", ".", "String", "Comma-separated sequence(s) of flank to the  left of the repeat. Only output if 1 or more non-ref  left flanks were detected"),
                ("RFLANKS", ".", "String", "Comma-separated sequence(s) of flank to the right of the repeat. Only output if 1 or more non-ref right flanks were detected"),
            ],
        );
    }
    add_fields(
        "FORMAT",
        &[
            ("GT", "1", "String", "Genotype"),
            ("GB", "1", "String", "Base pair differences of genotype from reference"),
            ("Q", "1", "Float", "Posterior probability of unphased genotype"),
            ("PQ", "1", "Float", "Posterior probability of phased genotype"),
            ("DP", "1", "Integer", "Number of valid reads used for sample's genotype"),
            ("DSNP", "1", "Integer", "Number of reads with SNP phasing information"),
            ("PSNP", "1", "String", "Number of reads with SNPs supporting each haploid genotype"),
            ("PDP", "1", "String", "Fractional reads supporting each haploid genotype"),
            ("GLDIFF", "1", "Float", "Difference in likelihood between the reported and next best genotypes"),
            ("DSTUTTER", "1", "Integer", "Number of reads with a stutter indel in the STR region"),
            ("DFLANKINDEL", "1", "Integer", "Number of reads with an indel in the regions flanking the STR"),
            ("AB", "1", "Float", "log10 of the allele bias pvalue, where 0 is no bias and more negative values are increasingly biased. For homozygous genotypes, this can be negative if the haplotypes are heterozygous"),
            ("FS", "1", "Float", "log10 of the strand bias pvalue from Fisher's exact test, where 0 is no bias and more negative values are increasingly biased. For homozygous genotypes, this can be negative if the haplotypes are heterozygous"),
            ("DAB", "1", "Integer", "Number of reads used in the AB and FS calculations"),
        ],
    );
    if options.haplotypes {
        add_fields(
            "FORMAT",
            &[
                ("HQ", "1", "Float", "Posterior probability of unphased haplotypes. Only output if 1 or more non-ref flanks were detected"),
                ("PHQ", "1", "Float", "Posterior probability of   phased haplotypes. Only output if 1 or more non-ref flanks were detected"),
                ("LFGT", "1", "String", "Genotype of  left flank with corresponding sequences reported in LFLANKS. Only output if 1 or more non-ref  left flanks were detected"),
                ("RFGT", "1", "String", "Genotype of right flank with corresponding sequences reported in RFLANKS. Only output if 1 or more non-ref right flanks were detected"),
            ],
        );
    }
    let filter_description = if options.flag_weak_calls {
        format!(
            "PASS, or the reasons why the genotype is missing or less reliable. A genotype is less reliable if it is based on \
             fewer than {MIN_DEPTH} reads or the reads hardly reach past one end of the STR (LOW_DEPTH), if more than {:.0}% of \
             the reads have an indel next to the STR (FLANK_INDEL_FRAC), if the sequence assembled from the reads next to the STR \
             has an indel (FLANK_ASSEMBLY_INDEL), or if a sequence of 15 bases occurs twice there (REPETITIVE_FLANK)",
            100.0 * MAX_FLANK_INDEL_FRACTION
        )
    } else {
        "Reason for filtering the current call, or PASS if the call was not filtered".to_string()
    };
    for (is_included, field) in [
        (options.all_reads, ("ALLREADS", "1", "String", "Base pair difference observed in each read's Needleman-Wunsch alignment")),
        (options.most_likely_all_reads, ("MALLREADS", "1", "String", "Maximum likelihood bp diff in each read based on haplotype alignments for reads that span the repeat region by at least 5 base pairs")),
        (options.likelihoods, ("GL", "G", "Float", "log10 genotype likelihoods")),
        (options.phred_scaled_likelihoods, ("PL", "G", "Integer", "Phred-scaled genotype likelihoods")),
        (options.phased_likelihoods, ("PHASEDGL", ".", "Float", "log10 genotype likelihood for each phased genotype. Value for phased genotype X|Y is stored at a 0-based index of X*A + Y, where A is the number of alleles. Not applicable to haploid genotypes")),
        (options.filters, ("FILTER", "1", "String", &filter_description)),
    ] {
        if is_included {
            add_fields("FORMAT", &[field]);
        }
    }
    header.push_str("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT");
    sample_names.iter().for_each(|name| header.extend(["\t", name]));
    header.push('\n');
    header
}

//! Processes one repeat, from its reads to its genotypes.

use std::collections::{BTreeSet, HashMap};
use std::rc::Rc;

use crate::alignment::{convert_ungapped, length_difference, realign, Alignment};
use crate::bam_io::{BamAlignment, MultiReader};
use crate::base_quality::BaseQuality;
use crate::em_stutter_genotyper::train_stutter_model;
use crate::error::die;
use crate::genotyper::ReadPhase;
use crate::haplotype_generator::{blocks_from_alignments, blocks_from_alleles};
use crate::haplotype_tracker::HaplotypeTracker;
use crate::log::{Log, Verbosity};
use crate::number_format::general;
use crate::pcr_duplicates::{remove_pcr_duplicates, SampleReads};
use crate::pedigree::NuclearFamily;
use crate::read_filter::{collect_reads, FilteredRecords, ReadFilterOptions};
use crate::region::Region;
use crate::seq_stutter_genotyper::{HaplotypeLimits, MateRules, SeqStutterGenotyper};
use crate::snp_phasing::{phase_by_snps, phase_by_tag, read_snps, SampleSnps, SnpMatches};
use crate::stutter_model::{StutterModel, StutterModels};
use crate::timer::Timer;
use crate::vcf_reader::VcfReader;
use crate::vcf_record::{write_record, OutputOptions};
use crate::visualization::draw_alignments;

/// Repeats closer than this to the ends of a chromosome are skipped
const MIN_DISTANCE_TO_CHROMOSOME_END: i32 = 50;
/// The bases of a read that are farther than this from the repeat aren't used
const MAX_READ_FLANK: i32 = 40;
/// Training of a stutter model stops reading samples after this many reads
const MAX_TRAINING_READS: usize = 10000;

/// Where the sample and the library of a read come from.
pub enum ReadGroups {
    /// The sample and the library of each file
    ByFile(HashMap<String, (String, String)>),
    /// The sample and the library of each read group of each file
    ByTag(HashMap<(String, String), (String, String)>),
}

impl ReadGroups {
    fn sample_and_library(&self, read: &BamAlignment) -> &(String, String) {
        match self {
            ReadGroups::ByFile(files) => &files[&*read.file],
            ReadGroups::ByTag(groups) => {
                let id =
                    read.record.string_tag(b"RG").unwrap_or_else(|| die("Failed to retrieve BAM alignment's RG tag"));
                groups
                    .get(&(read.file.to_string(), id.clone()))
                    .unwrap_or_else(|| die(&format!("No sample found for read group {id} in BAM file headers")))
            }
        }
    }
}

/// Where stutter models come from.
pub enum StutterSource {
    /// Models are trained at loci with at least `min_reads` informative reads. Other loci are skipped if a trained model is
    /// required. Otherwise, they get the default model.
    Training {
        min_reads: usize,
        is_required: bool,
    },
    Default,
    File(StutterModels),
}

/// The options for the processing of a locus.
pub struct LocusOptions {
    pub verbosity: Verbosity,
    pub max_repeat_length: i32,
    /// Wider loci are skipped, except if it's 0
    pub max_locus_width_in_read_lengths: f64,
    pub read_length: i32,
    pub min_reads: usize,
    pub remove_duplicates: bool,
    pub mate_rules: MateRules,
    pub read_filter: ReadFilterOptions,
    pub haplotype_limits: HaplotypeLimits,
    pub stutter_source: StutterSource,
    pub haploid_chroms: BTreeSet<String>,
    /// Samples to analyze. If it's empty, all samples are.
    pub samples: BTreeSet<String>,
    /// Whether reads of other samples are ignored from the start. Otherwise, they are left out after the reads were filtered.
    pub ignores_other_samples: bool,
    /// Whether phases come from the HP tags of the reads instead of SNPs
    pub use_haplotype_tags: bool,
    /// The samples with a column in the VCF, or None if no VCF is written
    pub output_samples: Option<Vec<String>>,
    pub output: OutputOptions,
    pub write_passing_reads: bool,
    pub write_failing_reads: bool,
}

/// The numbers of loci with different outcomes.
#[derive(Default, Clone, Copy)]
pub struct LocusCounts {
    pub too_long: i32,
    /// Loci that are too wide for the read length
    pub too_wide: i32,
    pub too_many_reads: i32,
    pub too_few_reads: i32,
    pub missing_model: i32,
    pub trained: i32,
    pub not_trained: i32,
    /// Loci without enough reads to train a model that got the default one
    pub default_model: i32,
    pub genotyped: i32,
    pub not_genotyped: i32,
}

/// CPU seconds spent on each step.
#[derive(Default, Clone, Copy)]
pub struct LocusTimes {
    pub bam_seek: f64,
    pub read_filter: f64,
    pub snp_phasing: f64,
    pub stutter_model: f64,
    pub genotyping: f64,
    pub left_alignment: f64,
    pub haplotype_generation: f64,
    pub haplotype_alignment: f64,
    pub flank_assembly: f64,
    pub posteriors: f64,
    pub traceback: f64,
}

/// Everything that is written for a locus.
pub struct LocusOutput {
    pub log: Log,
    pub records: FilteredRecords,
    /// The line for the file with stutter models
    pub stutter_model: Option<String>,
    /// The position and the text of the VCF record
    pub vcf_record: Option<(i32, String)>,
    pub visualization: Option<String>,
    pub counts: LocusCounts,
    pub times: LocusTimes,
    pub snp_matches: SnpMatches,
}

impl LocusTimes {
    pub fn add(&mut self, other: &LocusTimes) {
        self.bam_seek += other.bam_seek;
        self.read_filter += other.read_filter;
        self.snp_phasing += other.snp_phasing;
        self.stutter_model += other.stutter_model;
        self.genotyping += other.genotyping;
        self.left_alignment += other.left_alignment;
        self.haplotype_generation += other.haplotype_generation;
        self.haplotype_alignment += other.haplotype_alignment;
        self.flank_assembly += other.flank_assembly;
        self.posteriors += other.posteriors;
        self.traceback += other.traceback;
    }

    /// The times of the steps before genotyping.
    pub fn first_steps(&self) -> String {
        format!(
            " BAM seek time       = {} seconds\n Read filtering      = {} seconds\n SNP info extraction = {} seconds\n \
             Stutter estimation  = {} seconds\n",
            general(self.bam_seek),
            general(self.read_filter),
            general(self.snp_phasing),
            general(self.stutter_model)
        )
    }

    pub fn genotyping_steps(&self) -> String {
        format!(
            " Genotyping          = {} seconds\n\t Left alignment        = {} seconds\n\t Haplotype generation  = {} \
             seconds\n\t Haplotype alignment   = {} seconds\n\t Flank assembly        = {} seconds\n\t Posterior computation \
             = {} seconds\n\t Alignment traceback   = {} seconds\n",
            general(self.genotyping),
            general(self.left_alignment),
            general(self.haplotype_generation),
            general(self.haplotype_alignment),
            general(self.flank_assembly),
            general(self.posteriors),
            general(self.traceback)
        )
    }
}

impl LocusCounts {
    pub fn add(&mut self, other: &LocusCounts) {
        self.too_long += other.too_long;
        self.too_wide += other.too_wide;
        self.too_many_reads += other.too_many_reads;
        self.too_few_reads += other.too_few_reads;
        self.missing_model += other.missing_model;
        self.trained += other.trained;
        self.not_trained += other.not_trained;
        self.default_model += other.default_model;
        self.genotyped += other.genotyped;
        self.not_genotyped += other.not_genotyped;
    }
}

/// The input files, which stay open between loci.
pub struct LocusProcessor<'a> {
    options: &'a LocusOptions,
    read_groups: &'a ReadGroups,
    reader: MultiReader,
    snp_vcf: Option<VcfReader>,
    haplotype_tracker: Option<HaplotypeTracker>,
    reference_panel: Option<VcfReader>,
    base_quality: BaseQuality,
}

/// The reads of all samples at a locus.
struct PhasedReads<'a> {
    sample_names: Vec<&'a str>,
    reads: Vec<Vec<BamAlignment>>,
    phases: Vec<Vec<ReadPhase>>,
}

impl<'a> LocusProcessor<'a> {
    pub fn new(
        options: &'a LocusOptions,
        read_groups: &'a ReadGroups,
        reader: MultiReader,
        snp_vcf_path: Option<&str>,
        families: &[NuclearFamily],
        reference_panel_path: Option<&str>,
    ) -> Self {
        LocusProcessor {
            options,
            read_groups,
            reader,
            snp_vcf: snp_vcf_path.map(VcfReader::new),
            haplotype_tracker: snp_vcf_path
                .filter(|_| !families.is_empty())
                .map(|path| HaplotypeTracker::new(families, path)),
            reference_panel: reference_panel_path.map(VcfReader::new),
            base_quality: BaseQuality::new(),
        }
    }

    pub fn process(&mut self, region: &Region, chrom_seq: &[u8]) -> LocusOutput {
        let options = self.options;
        let mut output = LocusOutput {
            log: Log::new(options.verbosity),
            records: FilteredRecords {
                passing: options.write_passing_reads.then(Vec::new),
                failing: options.write_failing_reads.then(Vec::new),
            },
            stutter_model: None,
            vcf_record: None,
            visualization: None,
            counts: LocusCounts::default(),
            times: LocusTimes::default(),
            snp_matches: SnpMatches::default(),
        };
        let log = &mut output.log;
        log.full(format_args!("Processing region {} {} {}\n", region.chrom, region.start, region.stop));
        let length = region.stop - region.start;
        if length > options.max_repeat_length {
            output.counts.too_long = 1;
            log.full(format_args!(
                "Skipping region as the reference allele length exceeds the threshold ({length} vs {})\nYou can increase this \
                 threshold using the --max-str-len option\n",
                options.max_repeat_length
            ));
            return output;
        }
        let max_width = options.max_locus_width_in_read_lengths;
        if max_width > 0.0 && length as f64 > max_width * options.read_length as f64 {
            output.counts.too_wide = 1;
            log.full(format_args!(
                "Skipping region as its width ({length} bp) is more than {max_width} times the read length ({} bp)\nYou can \
                 change this threshold using the --max-locus-width-in-read-lengths option\n",
                options.read_length
            ));
            return output;
        }
        if region.start < MIN_DISTANCE_TO_CHROMOSOME_END
            || (region.stop + MIN_DISTANCE_TO_CHROMOSOME_END) as usize >= chrom_seq.len()
        {
            log.full(format_args!("Skipping region within 50bp of the end of the contig\n"));
            return output;
        }
        let (reads, has_too_many) = self.read_samples(region, chrom_seq, &mut output);
        self.genotype(region, chrom_seq, reads, has_too_many, &mut output);
        output
    }

    /// Collects the reads of each sample. The second value tells whether there are more reads than allowed.
    fn read_samples(&mut self, region: &Region, chrom_seq: &[u8], output: &mut LocusOutput) -> (PhasedReads<'a>, bool) {
        let options = self.options;
        let max_distance = options.read_filter.max_mate_distance;
        let log = &mut output.log;
        let timer = Timer::start();
        self.reader.set_region(&region.chrom, (region.start - max_distance).max(0), region.stop + max_distance);
        output.times.bam_seek = timer.seconds();

        let timer = Timer::start();
        let read_groups = self.read_groups;
        let is_selected = |read: &BamAlignment| {
            !options.ignores_other_samples || options.samples.contains(&read_groups.sample_and_library(read).0)
        };
        let reads = collect_reads(
            &mut self.reader,
            region,
            chrom_seq,
            &options.read_filter,
            is_selected,
            &self.base_quality,
            &mut output.records,
        );
        log.selective(format_args!("{}", reads.summary));
        let has_too_many = reads.has_too_many;
        // Samples are in the order of their last reads, and so are the reads of each sample
        let mut sample_names: Vec<&str> = Vec::new();
        let mut samples: Vec<SampleReads> = Vec::new();
        let mut sample_indices: HashMap<&str, usize> = HashMap::new();
        let mut sample_of = |read: &BamAlignment, samples: &mut Vec<SampleReads>| {
            let (name, _) = read_groups.sample_and_library(read);
            *sample_indices.entry(name).or_insert_with(|| {
                sample_names.push(name);
                samples.push(SampleReads::default());
                samples.len() - 1
            })
        };
        for (read, mate) in reads.paired.into_iter().zip(reads.mates).rev() {
            let sample = sample_of(&read, &mut samples);
            samples[sample].paired.push(read);
            samples[sample].mates.push(mate);
        }
        for read in reads.unpaired.into_iter().rev() {
            let sample = sample_of(&read, &mut samples);
            samples[sample].unpaired.push(read);
        }
        output.times.read_filter = timer.seconds();

        if !options.samples.is_empty() {
            log.selective(format_args!(
                "Restricting reads to the {} samples in the specified sample list\n",
                options.samples.len()
            ));
            (sample_names, samples) =
                sample_names.into_iter().zip(samples).filter(|(name, _)| options.samples.contains(*name)).unzip();
        }
        if options.remove_duplicates {
            let library_of = |read: &BamAlignment| &read_groups.sample_and_library(read).1[..];
            let num_duplicates = remove_pcr_duplicates(&self.base_quality, &mut samples, library_of);
            log.selective(format_args!("Removed {num_duplicates} sets of PCR duplicate reads\n"));
        }

        let timer = Timer::start();
        let phases = self.phase_reads(region, &sample_names, &samples, log, &mut output.snp_matches);
        output.times.snp_phasing = timer.seconds();
        let reads = samples
            .into_iter()
            .map(|sample| {
                drop(sample.mates);
                sample.paired.into_iter().chain(sample.unpaired).map(Rc::unwrap_or_clone).collect()
            })
            .collect();
        (PhasedReads { sample_names, reads, phases }, has_too_many)
    }

    /// Finds out which chromosome copy each read is from, as far as SNPs or tags tell.
    fn phase_reads(
        &mut self,
        region: &Region,
        sample_names: &[&str],
        samples: &[SampleReads],
        log: &mut Log,
        snp_matches: &mut SnpMatches,
    ) -> Vec<Vec<ReadPhase>> {
        let use_haplotype_tags = self.options.use_haplotype_tags;
        let mut all_snps: Option<HashMap<String, SampleSnps>> = None;
        if let Some(vcf) = self.snp_vcf.as_mut().filter(|_| !use_haplotype_tags) {
            if let Some(tracker) = &mut self.haplotype_tracker {
                tracker.advance(&region.chrom, region.start);
            }
            let max_distance = self.options.read_filter.max_mate_distance;
            all_snps = read_snps(vcf, region, max_distance, self.haplotype_tracker.as_ref(), log);
            if let Some(all_snps) = &all_snps {
                log.selective(format_args!(
                    "Found VCF info for {} out of {} samples with STR reads\n",
                    sample_names.iter().filter(|name| all_snps.contains_key(**name)).count(),
                    sample_names.len()
                ));
            } else {
                let Region { chrom, start, stop, .. } = region;
                log.selective(format_args!("Warning: Failed to construct SNP trees for {chrom}:{start}-{stop}\n"));
            }
        }

        let mut phases: Vec<Vec<ReadPhase>> = Vec::with_capacity(samples.len());
        for (name, sample) in sample_names.iter().zip(samples) {
            let snps = all_snps.as_ref().and_then(|all_snps| all_snps.get(*name));
            let paired = sample.paired.iter().zip(&sample.mates).map(|(read, mate)| (read, Some(&**mate)));
            let reads = paired.chain(sample.unpaired.iter().map(|read| (read, None)));
            let phase = |(read, mate): (&Rc<BamAlignment>, Option<&BamAlignment>)| {
                if use_haplotype_tags {
                    phase_by_tag(read, mate).unwrap_or((0.0, 0.0))
                } else if let Some(snps) = snps {
                    phase_by_snps(read, mate, snps, &self.base_quality, snp_matches)
                } else {
                    (0.0, 0.0)
                }
            };
            phases.push(reads.map(phase).collect());
        }
        let count_phased = |phases: &Vec<ReadPhase>| phases.iter().filter(|phase| phase.0 != phase.1).count();
        log.selective(format_args!(
            "Phased SNPs add info for {} out of {} reads",
            phases.iter().map(count_phased).sum::<usize>(),
            phases.iter().map(Vec::len).sum::<usize>()
        ));
        if !use_haplotype_tags {
            let num_phased = phases.iter().filter(|phases| count_phased(phases) > 0).count();
            log.selective(format_args!(" and {num_phased} out of {} samples", phases.len()));
        }
        log.selective(format_args!("\n"));
        phases
    }

    fn genotype(
        &mut self,
        region: &Region,
        chrom_seq: &[u8],
        reads: PhasedReads,
        has_too_many_reads: bool,
        output: &mut LocusOutput,
    ) {
        let options = self.options;
        let num_reads: usize = reads.reads.iter().map(Vec::len).sum();
        if num_reads < options.min_reads {
            output.counts.too_few_reads = 1;
            output.log.full(format_args!(
                "Skipping locus with too few reads: TOTAL={num_reads}, MIN={}\n",
                options.min_reads
            ));
            return;
        }
        if has_too_many_reads {
            output.counts.too_many_reads = 1;
            output.log.full(format_args!(
                "Skipping locus with too many reads: TOTAL={num_reads}, MAX={}\n",
                options.read_filter.max_reads
            ));
            return;
        }
        let is_haploid = options.haploid_chroms.contains(&region.chrom);
        let timer = Timer::start();
        let stutter_model = self.stutter_model(region, &reads, is_haploid, output);
        output.times.stutter_model = timer.seconds();

        let mut is_genotyped = false;
        if let Some((stutter_model, output_samples)) = stutter_model.zip(options.output_samples.as_ref()) {
            let timer = Timer::start();
            self.genotype_samples(region, chrom_seq, reads, is_haploid, stutter_model, output_samples, output);
            output.times.genotyping = timer.seconds();
            is_genotyped = true;
        }
        output.log.selective(format_args!("Locus timing:\n{}", output.times.first_steps()));
        if is_genotyped {
            output.log.selective(format_args!("{}", output.times.genotyping_steps()));
        }
        output.log.full(format_args!("\n"));
    }

    fn stutter_model(
        &self,
        region: &Region,
        reads: &PhasedReads,
        is_haploid: bool,
        output: &mut LocusOutput,
    ) -> Option<StutterModel> {
        let Region { chrom, start, stop, period, .. } = region;
        let log = &mut output.log;
        let (min_reads, is_required) = match &self.options.stutter_source {
            StutterSource::Default => {
                log.selective(format_args!("Using default stutter model\n"));
                return Some(StutterModel::default_for_period(*period));
            }
            StutterSource::File(models) => {
                let model = models.get(&(chrom.clone(), *start, *stop));
                if model.is_none() {
                    output.counts.missing_model = 1;
                    log.full(format_args!("WARNING: No stutter model found for {chrom}:{start}-{stop}\n"));
                }
                return model.cloned();
            }
            StutterSource::Training { min_reads, is_required } => (*min_reads, *is_required),
        };

        // The length of the repeat in each read that spans it
        let mut lengths = vec![Vec::new(); reads.reads.len()];
        let mut phases = vec![Vec::new(); reads.reads.len()];
        let mut num_informative = 0;
        for (sample, sample_reads) in reads.reads.iter().enumerate() {
            for (read, phase) in sample_reads.iter().zip(&reads.phases[sample]) {
                let difference = length_difference(&read.cigar, read.position, start - period, stop + period);
                if let Some(difference) = difference.filter(|&difference| difference >= -(stop - start + 1)) {
                    lengths[sample].push(difference);
                    phases[sample].push(*phase);
                    num_informative += 1;
                }
            }
            if num_informative > MAX_TRAINING_READS {
                break;
            }
        }
        if num_informative < min_reads && !is_required {
            output.counts.default_model = 1;
            log.selective(format_args!(
                "Using default stutter model as there are too few informative reads for training: TOTAL={num_informative}, \
                 MIN={min_reads}\n"
            ));
            return Some(StutterModel::default_for_period(*period));
        }
        if num_informative < min_reads {
            output.counts.too_few_reads = 1;
            log.full(format_args!(
                "Skipping locus with too few informative reads for stutter training: TOTAL={num_informative}, MIN={min_reads}\n"
            ));
            return None;
        }
        log.selective(format_args!("Building EM stutter model\nTraining EM stutter model\n"));
        let model = train_stutter_model(is_haploid, *period, &lengths, &phases);
        if let Some(model) = &model {
            output.counts.trained = 1;
            output.stutter_model = Some(format!("{chrom}\t{start}\t{stop}\t{}\n", model.to_file_columns()));
            log.selective(format_args!("Learned stutter model {model}"));
        } else {
            output.counts.not_trained = 1;
            log.full(format_args!(
                "Stutter model training failed for locus {chrom}:{start}-{stop} with {num_informative} informative reads\n"
            ));
        }
        model
    }

    #[allow(clippy::too_many_arguments)]
    fn genotype_samples(
        &mut self,
        region: &Region,
        chrom_seq: &[u8],
        mut reads: PhasedReads,
        is_haploid: bool,
        stutter_model: StutterModel,
        output_samples: &[String],
        output: &mut LocusOutput,
    ) {
        let log = &mut output.log;
        let timer = Timer::start();
        log.selective(format_args!("Left aligning reads\n"));
        let alignments = left_align(region, chrom_seq, &mut reads);
        output.times.left_alignment = timer.seconds();

        let timer = Timer::start();
        log.selective(format_args!("Generating candidate haplotypes\n"));
        let blocks = if let Some(vcf) = &mut self.reference_panel {
            vcf.find_repeat(region).ok_or("The alleles could not be extracted from the reference VCF").and_then(
                |(start, alleles)| blocks_from_alleles(start, &alleles, chrom_seq, &alignments, stutter_model),
            )
        } else {
            let samples = reads.phases.iter().enumerate();
            let sample_of_read: Vec<usize> =
                samples.flat_map(|(i, phases)| std::iter::repeat_n(i, phases.len())).collect();
            blocks_from_alignments(region, chrom_seq, &alignments, &sample_of_read, stutter_model)
        };
        output.times.haplotype_generation = timer.seconds();
        let blocks = match blocks {
            Ok(blocks) => blocks,
            Err(reason) => {
                log.selective(format_args!("Haplotype construction failed: {reason}\n"));
                output.counts.not_genotyped = 1;
                return;
            }
        };
        let has_reference_panel = self.reference_panel.is_some();
        let mut genotyper = SeqStutterGenotyper::new(
            is_haploid,
            &reads.phases,
            alignments,
            blocks,
            has_reference_panel,
            self.options.mate_rules,
            &self.base_quality,
        );
        log.selective(format_args!("{}", genotyper.haplotypes.table()));

        if genotyper.genotype(&self.options.haplotype_limits, chrom_seq, log) {
            output.counts.genotyped = 1;
            let options = &self.options.output;
            let record =
                write_record(&mut genotyper, region, chrom_seq, &reads.sample_names, output_samples, options, log);
            output.vcf_record = Some((record.position, record.text.clone()));
            output.visualization =
                options.visualization.then(|| draw_alignments(&record, &reads.sample_names, region, chrom_seq));
        } else {
            output.counts.not_genotyped = 1;
        }
        output.times.haplotype_alignment = genotyper.times.haplotype_alignment;
        output.times.flank_assembly = genotyper.times.flank_assembly;
        output.times.posteriors = genotyper.times.posteriors;
        output.times.traceback = genotyper.times.traceback;
    }
}

/// Aligns the part of each read around the repeat again. Removes the phases of reads without any bases there.
fn left_align(region: &Region, chrom_seq: &[u8], reads: &mut PhasedReads) -> Vec<Alignment> {
    let min_start = if region.start > MAX_READ_FLANK { region.start - MAX_READ_FLANK } else { 1 };
    let mut alignments: Vec<Alignment> = Vec::new();
    // Reads with the same bases have the same alignment
    let mut known_sequences: HashMap<Vec<u8>, usize> = HashMap::new();
    for (sample_reads, phases) in reads.reads.iter_mut().zip(&mut reads.phases) {
        let mut kept_phases = Vec::with_capacity(phases.len());
        for (read, &phase) in sample_reads.iter_mut().zip(phases.iter()) {
            read.trim_alignment(min_start, region.stop + MAX_READ_FLANK, b'~');
            if read.bases.is_empty() {
                continue;
            }
            let known = known_sequences.get(&read.bases).map(|&i| &alignments[i]);
            let mut alignment = match known.filter(|known| known.sequence.len() == read.bases.len()) {
                Some(known) => Alignment {
                    name: read.name(),
                    is_reverse_strand: read.is_reverse_strand(),
                    qualities: read.qualities.clone(),
                    ..known.clone()
                },
                None => {
                    known_sequences.insert(read.bases.clone(), alignments.len());
                    if read.has_only_matches() {
                        convert_ungapped(read, chrom_seq)
                    } else {
                        realign(read, chrom_seq)
                    }
                }
            };
            alignment.check_cigar();
            alignment.use_for_haplotypes = read.use_for_haplotypes;
            alignments.push(alignment);
            kept_phases.push(phase);
        }
        *phases = kept_phases;
    }
    alignments
}

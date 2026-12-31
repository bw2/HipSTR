//! Genotypes short tandem repeats from Illumina sequencing data.

mod adapter_trimmer;
mod alignment;
mod alignment_filters;
mod bam_io;
mod base_quality;
mod binomial;
mod debruijn_graph;
mod em_stutter_genotyper;
mod error;
mod gcc_algorithms;
mod genotyper;
mod hap_aligner;
mod haplotype;
mod haplotype_generator;
mod haplotype_tracker;
mod hts;
mod locus;
mod log;
mod math;
mod needleman_wunsch;
mod number_format;
mod options;
mod pcr_duplicates;
mod pedigree;
mod read_filter;
mod region;
mod seq_stutter_genotyper;
mod snp_phasing;
mod stutter_aligner;
mod stutter_model;
mod text_scanner;
mod timer;
mod vcf_reader;
mod vcf_record;
mod vcf_writer;
mod visualization;

use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::fs::File;
use std::io::Write;
use std::path::Path;
use std::sync::mpsc::{channel, sync_channel};
use std::sync::{Arc, Mutex};

use bam_io::{parse_read_groups, MultiReader};
use error::die;
use hts::{BamWriter, BgzfWriter, FastaReader};
use locus::{LocusCounts, LocusOptions, LocusOutput, LocusProcessor, LocusTimes, ReadGroups, StutterSource};
use log::{Log, Verbosity};
use number_format::general;
use options::{parse_options, Options, VERSION};
use pedigree::read_nuclear_families;
use read_filter::ReadFilterOptions;
use region::{read_regions, Region};
use seq_stutter_genotyper::{HaplotypeLimits, MateRules};
use snp_phasing::SnpMatches;
use stutter_model::read_stutter_models;
use timer::total_cpu_seconds;
use vcf_reader::VcfReader;
use vcf_record::{vcf_header, OutputOptions};
use vcf_writer::VcfWriter;

/// Regions after this many are ignored
const MAX_REGIONS: usize = 10000000;

/// Loci with fewer reads that span the repeat get the default stutter model instead of their own
const MIN_TRAINING_READS: usize = 100;

/// The number of neighboring loci that a thread processes at once. Neighboring loci share most of their reads.
const LOCI_PER_BATCH: usize = 64;
/// The number of batches per thread that can be waiting to be processed or to be written
const MAX_BATCHES_PER_THREAD: usize = 4;

/// The number of files that can be open besides those that each thread opens: the output files, the reference genome, and
/// a few that are only open for a short time
const NUM_OTHER_FILES: u64 = 32;

/// The file with the log messages, or None for standard error.
struct LogFile(Option<File>);

impl LogFile {
    /// Writes and removes all messages of a log.
    fn write(&mut self, log: &mut Log) {
        let text = log.text.as_bytes();
        match &mut self.0 {
            Some(file) => file.write_all(text).unwrap_or_else(|_| die("Failed to write to the log file")),
            // There is no other place to report an error
            None => drop(std::io::stderr().write_all(text)),
        }
        log.text.clear();
    }
}

/// The output files.
struct Outputs {
    log: LogFile,
    vcf: Option<VcfWriter>,
    stutter_models: Option<File>,
    visualization: Option<BgzfWriter>,
    passing_reads: Option<BamWriter>,
    failing_reads: Option<BamWriter>,
    counts: LocusCounts,
    times: LocusTimes,
    snp_matches: SnpMatches,
}

impl Outputs {
    fn write(&mut self, region: &Region, mut output: LocusOutput) {
        self.log.write(&mut output.log);
        if let (Some(file), Some(text)) = (&mut self.vcf, output.vcf_record) {
            file.add(&region.chrom, text.0, text.1);
        }
        if let (Some(file), Some(line)) = (&mut self.stutter_models, output.stutter_model) {
            file.write_all(line.as_bytes())
                .unwrap_or_else(|_| die("Failed to write to the output file for stutter models"));
        }
        if let (Some(file), Some(html)) = (&mut self.visualization, output.visualization) {
            file.write(html.as_bytes());
        }
        for (file, records) in
            [(&mut self.passing_reads, output.records.passing), (&mut self.failing_reads, output.records.failing)]
        {
            if let Some(file) = file {
                records.iter().flatten().for_each(|record| file.write(record));
            }
        }
        self.counts.add(&output.counts);
        self.times.add(&output.times);
        self.snp_matches.matches += output.snp_matches.matches;
        self.snp_matches.mismatches += output.snp_matches.mismatches;
    }

    fn close(self) -> LogFile {
        if let Some(vcf) = self.vcf {
            vcf.close();
        }
        if let Some(visualization) = self.visualization {
            visualization.close();
        }
        [self.passing_reads, self.failing_reads].into_iter().flatten().for_each(BamWriter::close);
        self.log
    }
}

fn exists(path: &str) -> bool {
    Path::new(path).exists()
}

/// The non-empty lines of a text file. HipSTR v0.7 doesn't know Windows line endings and keeps the carriage returns.
fn read_lines(path: &str, description: &str, keeps_carriage_returns: bool) -> Vec<String> {
    if !exists(path) {
        die(&format!("File containing {description} names does not exist: {path}"));
    }
    let bytes = std::fs::read(path)
        .unwrap_or_else(|_| die(&format!("Failed to open file containing {description} names: {path}")));
    let text = String::from_utf8_lossy(&bytes);
    text.split_terminator('\n')
        .map(|line| if keeps_carriage_returns { line } else { line.strip_suffix('\r').unwrap_or(line) })
        .filter(|line| !line.is_empty())
        .map(str::to_string)
        .collect()
}

/// Splits a list at commas. An empty item at the end is ignored.
fn split_list(list: &str) -> Vec<String> {
    list.split_terminator(',').map(str::to_string).collect()
}

fn check_vcf_input(path: &str, kind: &str, option: &str) {
    if !path.ends_with(".gz") {
        die(&format!("{kind} VCF file must be bgzipped (and end in .gz)"));
    }
    if !exists(path) {
        die(&format!(
            "{kind} VCF file {path} does not exist. Please ensure that the path provided to {option} is valid"
        ));
    }
    if !exists(&format!("{path}.tbi")) {
        let the_kind = if kind == "Ref" { "ref" } else { kind };
        die(&format!("No .tbi index found for the {the_kind} VCF file. Please index using tabix and rerun HipSTR"));
    }
}

/// Finds the sample and the library of each file or read group. Also returns the names of all samples.
fn find_read_groups(
    options: &Options,
    reader: &MultiReader,
    bam_paths: &[String],
    log: &mut Log,
) -> (ReadGroups, BTreeSet<String>) {
    if !options.bam_samples.is_empty() {
        if options.bam_libraries.is_empty() {
            die("--bam-libs option required when --bam-samps option specified");
        }
        let (samples, libraries) = (split_list(&options.bam_samples), split_list(&options.bam_libraries));
        if bam_paths.len() != samples.len() {
            die("Number of BAM/CRAM files in --bams and samples in --bam-samps must match");
        }
        if bam_paths.len() != libraries.len() {
            die("Number of BAM/CRAM files in --bams and libraries in --bam-libs must match");
        }
        let groups = bam_paths.iter().cloned().zip(samples.iter().cloned().zip(libraries));
        let groups = ReadGroups::ByFile(groups.collect());
        let samples: BTreeSet<String> = samples.into_iter().collect();
        log.full(format_args!("User-specified read groups for {} unique samples\n", samples.len()));
        return (groups, samples);
    }

    let mut groups = HashMap::new();
    let (mut samples, mut libraries) = (BTreeSet::new(), BTreeSet::new());
    for (path, file) in bam_paths.iter().zip(reader.files()) {
        let read_groups = parse_read_groups(&file.header);
        if read_groups.is_empty() {
            die("Provided BAM/CRAM files don't contain read groups in the header and the --bam-samps flag was not specified");
        }
        for tags in read_groups {
            let id = tags.get("ID").unwrap_or_else(|| die("RG in BAM/CRAM header is lacking the ID tag"));
            let sample = tags.get("SM").unwrap_or_else(|| die("RG in BAM/CRAM header is lacking the SM tag"));
            let library = tags.get(&options.library_field).unwrap_or_else(|| {
                die(&format!(
                    "RG in BAM/CRAM header is missing the {} tag. See the --lib-field option for more details",
                    options.library_field
                ))
            });
            // The same ID can stand for different samples in different files
            let id = file.new_read_group_ids.get(id).unwrap_or(id);
            groups.insert((path.clone(), id.clone()), (sample.clone(), library.clone()));
            samples.insert(sample.clone());
            libraries.insert(library.clone());
        }
    }
    log.full(format_args!(
        "BAMs/CRAMs contain unique read group IDs for {} unique libraries and {} unique samples\n",
        libraries.len(),
        samples.len()
    ));
    (ReadGroups::ByTag(groups), samples)
}

/// Checks that an input file has all chromosomes of the loci. Otherwise, explains the problem and exits.
fn check_chromosomes(
    chroms: &[&str],
    has_chrom: impl Fn(&str) -> bool,
    descriptions: [&str; 4],
    log: &mut Log,
    log_file: &mut LogFile,
) {
    let [entry, file, advice, note] = descriptions;
    let Some(chrom) = chroms.iter().find(|chrom| !has_chrom(chrom)) else { return };
    log.full(format_args!(
        "\nERROR: No {entry} for chromosome {chrom} found in the {file}\n\tPlease ensure that the chromosome names in your {advice}\n"
    ));
    let without_prefix = chrom.strip_prefix("chr").filter(|name| !name.is_empty()).map(str::to_string);
    for other in std::iter::once(format!("chr{chrom}")).chain(without_prefix).filter(|other| has_chrom(other)) {
        log.full(format_args!("\tNOTE: Found chromosome {other} in the {note}, but not chromosome {chrom}\n"));
    }
    log_file.write(log);
    die(&format!(
        "Terminating HipSTR as chromosomes in the region file are missing from the {file}. Please see the log for details"
    ));
}

/// Raises the limit for the number of open files if the threads need more, as each of them opens all input files.
fn allow_open_files(options: &Options, bam_paths: &[String]) {
    // CRAM files also need the reference genome
    let num_bam_files: u64 = bam_paths.iter().map(|path| if path.ends_with(".cram") { 2 } else { 1 }).sum();
    // With pedigrees, the SNPs are read twice
    let snp_vcf_for_pedigrees = if options.fam.is_empty() { &options.fam } else { &options.snp_vcf };
    let vcf_files = [&options.reference_vcf, &options.snp_vcf, snp_vcf_for_pedigrees];
    let num_vcf_files = vcf_files.iter().filter(|path| !path.is_empty()).count() as u64;
    let needed = options.num_threads as u64 * (num_bam_files + num_vcf_files) + NUM_OTHER_FILES;
    let mut limit = libc::rlimit { rlim_cur: 0, rlim_max: 0 };
    // SAFETY: the pointer is valid
    if unsafe { libc::getrlimit(libc::RLIMIT_NOFILE, &mut limit) } != 0 || limit.rlim_cur >= needed {
        return;
    }
    let previous = limit.rlim_cur;
    limit.rlim_cur = needed.min(limit.rlim_max);
    // SAFETY: the pointer is valid
    let is_raised = unsafe { libc::setrlimit(libc::RLIMIT_NOFILE, &limit) } == 0;
    if options.num_threads > 1 && !(is_raised && limit.rlim_cur == needed) {
        die(&format!(
            "{} threads need up to {needed} open files, but the limit is {}. Please use fewer --threads or raise the limit with \
             ulimit -n",
            options.num_threads,
            if is_raised { limit.rlim_cur } else { previous }
        ));
    }
}

fn create_file(path: &str, error: &str) -> File {
    File::create(path).unwrap_or_else(|_| die(error))
}

fn main() {
    let mut arguments: Vec<String> = std::env::args().collect();
    // The parser's messages contain the name of the program
    let options = parse_options(&arguments);
    arguments[0] =
        if options.original_defaults { format!("HipSTR-{VERSION}") } else { format!("HipSTR-bw2-{VERSION}") };
    let command = arguments.join(" ");
    let min_reads = options.min_reads.unwrap_or(if options.original_defaults { 100 } else { 1 }) as usize;

    let verbosity = match (options.silent, options.quiet) {
        (true, _) => Verbosity::Silent,
        (_, true) => Verbosity::Quiet,
        _ => Verbosity::Full,
    };
    let given = |text: &String| Some(text.clone()).filter(|text| !text.is_empty());
    // An invalid file is an error even if its models aren't used
    let given_models = given(&options.stutter_in).map(|path| read_stutter_models(&path));
    let stutter_source = if options.default_stutter_model {
        StutterSource::Default
    } else if let Some(models) = given_models {
        StutterSource::File(models)
    } else if options.original_defaults {
        StutterSource::Training { min_reads, is_required: true }
    } else {
        StutterSource::Training { min_reads: MIN_TRAINING_READS, is_required: false }
    };
    let stutter_models =
        given(&options.stutter_out).map(|path| create_file(&path, "Failed to open output file for stutter models"));
    let visualization = given(&options.visualization).map(|path| BgzfWriter::new(&path));
    let mut log = Log::new(verbosity);
    if options.use_10x_tags {
        log.full(format_args!(
            "Using 10X BAM tags to genotype and phase STRs (WARNING: Any arguments provided to --snp-vcf will be ignored)\n"
        ));
        LogFile(None).write(&mut log);
    }
    let log_path = given(&options.log);
    let mut log_file =
        LogFile(log_path.map(|path| create_file(&path, &format!("Failed to open the log file: {path}"))));

    if options.bams.is_empty() && options.bam_files.is_empty() {
        die("You must specify either the --bams or --bam-files option");
    } else if !options.bams.is_empty() && !options.bam_files.is_empty() {
        die("You can only specify one of the --bams or --bam-files options");
    } else if options.regions.is_empty() {
        die("--regions option required\n\tVisit https://github.com/HipSTR-Tool/HipSTR-references to view premade region files \
             available for various model organisms");
    } else if options.fasta.is_empty() {
        die("--fasta option required");
    } else if !options.skip_genotyping && options.str_vcf.is_empty() {
        die("--str-vcf option required");
    }
    if !Path::new(&options.fasta).is_file() {
        die(&format!(
            "FASTA file {} does not exist. Please ensure that the path provided to --fasta is a valid FASTA file",
            options.fasta
        ));
    }

    let bam_paths = if options.bams.is_empty() {
        read_lines(&options.bam_files, "BAM/CRAM file", options.original_defaults)
    } else {
        split_list(&options.bams)
    };
    log.full(format_args!("Detected {} BAM/CRAM files\n", bam_paths.len()));
    log_file.write(&mut log);
    allow_open_files(&options, &bam_paths);
    // HipSTR v0.7 copies the header of the first file
    let adapts_header = !options.original_defaults && (!options.pass_bam.is_empty() || !options.filt_bam.is_empty());
    let mut reader = MultiReader::new(&bam_paths, &options.fasta, adapts_header);
    let (read_groups, all_samples) = find_read_groups(&options, &reader, &bam_paths, &mut log);
    log_file.write(&mut log);

    let passing_reads = given(&options.pass_bam).map(|path| BamWriter::new(&path, reader.output_header()));
    let failing_reads = given(&options.filt_bam).map(|path| BamWriter::new(&path, reader.output_header()));
    if !options.reference_vcf.is_empty() {
        check_vcf_input(&options.reference_vcf, "Ref", "--ref-vcf");
    }
    if !options.snp_vcf.is_empty() {
        check_vcf_input(&options.snp_vcf, "SNP", "--snp-vcf");
    }
    if !options.skip_genotyping && !options.str_vcf.ends_with(".gz") {
        die("Path for STR VCF output file must end in .gz as it will be bgzipped");
    }
    let samples: BTreeSet<String> = split_list(&options.sample_list).into_iter().collect();
    let output_samples: Vec<String> =
        all_samples.into_iter().filter(|name| samples.is_empty() || samples.contains(name)).collect();
    // HipSTR v0.7 writes a VCF without samples, which other programs can't read
    if output_samples.is_empty() && !options.original_defaults {
        die("None of the samples in --sample-list are in the BAM/CRAM files");
    }
    let vcf_file = (!options.skip_genotyping).then(|| BgzfWriter::new(&options.str_vcf));

    let mut haploid_chroms: BTreeSet<String> = split_list(&options.haploid_chroms).into_iter().collect();
    if !options.haploid_chrom_file.is_empty() {
        haploid_chroms.extend(read_lines(&options.haploid_chrom_file, "haploid chromosome", options.original_defaults));
    }

    let mut families = Vec::new();
    if !options.fam.is_empty() {
        if options.snp_vcf.is_empty() {
            die("--fam option only applies if --snp-vcf option has been specified as well");
        }
        let samples_with_snps = VcfReader::new(&options.snp_vcf).samples.iter().cloned().collect();
        families = read_nuclear_families(&options.fam, &samples_with_snps, &mut log);
    }

    let regions = read_regions(&options.regions, MAX_REGIONS, &options.chrom, &mut log);
    log_file.write(&mut log);
    let regions = regions.unwrap_or_else(|problem| die(&problem));
    let fasta = FastaReader::new(&options.fasta);
    let chroms: Vec<&str> = regions.chunk_by(|a, b| a.chrom == b.chrom).map(|regions| &regions[0].chrom[..]).collect();
    check_chromosomes(
        &chroms,
        |chrom| fasta.has_sequence(chrom),
        ["sequence", "FASTA file", "region BED file match those in you FASTA file", "FASTA"],
        &mut log,
        &mut log_file,
    );
    check_chromosomes(
        &chroms,
        |chrom| reader.header().sequence_id(chrom).is_some(),
        ["entries", "BAM/CRAM(s)", "region BED file match those in your BAM/CRAM(s)", "BAM/CRAM(s)"],
        &mut log,
        &mut log_file,
    );
    if !options.snp_vcf.is_empty() {
        let snp_vcf = VcfReader::new(&options.snp_vcf);
        check_chromosomes(
            &chroms,
            |chrom| snp_vcf.has_chromosome(chrom),
            ["entries", "SNP VCF file", "BED file match those in your SNP VCF file", "VCF"],
            &mut log,
            &mut log_file,
        );
    }

    let output_options = OutputOptions {
        likelihoods: options.output_likelihoods,
        phred_scaled_likelihoods: options.output_phred_scaled_likelihoods,
        phased_likelihoods: options.output_phased_likelihoods,
        all_reads: !options.hide_all_reads,
        most_likely_all_reads: !options.hide_most_likely_all_reads,
        filters: options.output_filters || !options.original_defaults,
        flag_weak_calls: !options.original_defaults,
        haplotypes: options.output_haplotypes,
        max_flank_indel_fraction: options.max_flank_indel_fraction.unwrap_or(if options.original_defaults {
            0.15
        } else {
            1.0
        }),
        visualization: visualization.is_some(),
        visualize_original_alignments: options.visualize_original_alignments,
    };
    let vcf = vcf_file.map(|file| {
        VcfWriter::new(file, &vcf_header(&fasta, &options.fasta, &command, &output_samples, &output_options))
    });
    let max_locus_width_in_read_lengths =
        options.max_locus_width_in_read_lengths.unwrap_or(if options.original_defaults { 0.0 } else { 1.0 });
    let locus_options = LocusOptions {
        verbosity,
        max_repeat_length: options.max_repeat_length,
        max_locus_width_in_read_lengths,
        read_length: if max_locus_width_in_read_lengths > 0.0 { reader.read_length() } else { 0 },
        min_reads,
        remove_duplicates: !options.keep_duplicates,
        mate_rules: MateRules {
            across_samples: options.original_defaults,
            // HipSTR v0.7 counts them as independent reads with --no-rmdup, and crashes without it
            numbered: !(options.original_defaults && options.keep_duplicates),
        },
        read_filter: ReadFilterOptions {
            max_mate_distance: options.max_mate_distance,
            require_mate: !options.use_unpaired,
            // A negative number counts as unlimited
            max_reads: options.max_reads as usize,
            quality_trim: options.quality_trim,
            compare_read_groups: !options.original_defaults,
        },
        haplotype_limits: HaplotypeLimits {
            max_haplotypes: options.max_haplotypes as usize,
            max_flanks: options.max_flanks as usize,
            min_flank_frequency: options.min_flank_frequency,
            skip_unusual_flanks: options.original_defaults,
        },
        stutter_source,
        haploid_chroms,
        ignores_other_samples: !samples.is_empty() && !options.original_defaults,
        samples,
        use_haplotype_tags: options.use_10x_tags,
        output_samples: vcf.is_some().then_some(output_samples),
        output: output_options,
        write_passing_reads: passing_reads.is_some(),
        write_failing_reads: failing_reads.is_some(),
    };
    let mut outputs = Outputs {
        log: log_file,
        vcf,
        stutter_models,
        visualization,
        passing_reads,
        failing_reads,
        counts: LocusCounts::default(),
        times: LocusTimes::default(),
        snp_matches: SnpMatches::default(),
    };

    let (snp_vcf, reference_vcf) = (given(&options.snp_vcf), given(&options.reference_vcf));
    let new_processor = |reader| {
        LocusProcessor::new(
            &locus_options,
            &read_groups,
            reader,
            snp_vcf.as_deref(),
            &families,
            reference_vcf.as_deref(),
        )
    };
    if options.num_threads == 1 {
        let mut processor = new_processor(reader);
        for regions in regions.chunk_by(|a, b| a.chrom == b.chrom) {
            let chrom_seq = fasta.sequence(&regions[0].chrom);
            for region in regions {
                outputs.write(region, processor.process(region, &chrom_seq));
            }
        }
    } else {
        drop(reader);
        let new_processor = || new_processor(MultiReader::new(&bam_paths, &options.fasta, adapts_header));
        process_in_parallel(&regions, &fasta, options.num_threads as usize, new_processor, &mut outputs);
    }

    write_summary(&outputs, &mut log);
    let mut log_file = outputs.close();
    log.full(format_args!(
        "HipSTR execution finished: Total runtime = {} sec\n-----------------\n\n\n",
        general(total_cpu_seconds())
    ));
    log_file.write(&mut log);
}

/// Processes loci in several threads. Writes their results in the order of the loci.
fn process_in_parallel<'a>(
    regions: &[Region],
    fasta: &FastaReader,
    num_threads: usize,
    new_processor: impl Fn() -> LocusProcessor<'a> + Sync,
    outputs: &mut Outputs,
) {
    let mut chrom_seq = Arc::new(Vec::new());
    let mut batches = regions
        .chunk_by(|a, b| a.chrom == b.chrom)
        .flat_map(|regions| regions.chunks(LOCI_PER_BATCH).enumerate())
        .map(|(i, batch)| {
            if i == 0 {
                chrom_seq = Arc::new(fasta.sequence(&batch[0].chrom));
            }
            (batch, chrom_seq.clone())
        })
        .enumerate();
    let max_batches = MAX_BATCHES_PER_THREAD * num_threads;
    let (job_sender, job_receiver) = sync_channel::<(usize, (&[Region], Arc<Vec<u8>>))>(max_batches);
    let job_receiver = Mutex::new(job_receiver);
    let (result_sender, result_receiver) = channel();
    std::thread::scope(|scope| {
        for _ in 0..num_threads {
            let result_sender = result_sender.clone();
            let (job_receiver, new_processor) = (&job_receiver, &new_processor);
            scope.spawn(move || {
                let mut processor = new_processor();
                loop {
                    let job = job_receiver.lock().unwrap().recv();
                    let Ok((i, (batch, chrom_seq))) = job else { break };
                    let results: Vec<LocusOutput> =
                        batch.iter().map(|region| processor.process(region, &chrom_seq)).collect();
                    result_sender.send((i, (batch, results))).unwrap();
                }
            });
        }

        // Batches that are finished but have to wait for others before them
        let mut finished = BTreeMap::new();
        let (mut num_started, mut num_written) = (0, 0);
        loop {
            while num_started - num_written < max_batches {
                let Some(job) = batches.next() else { break };
                job_sender.send(job).unwrap();
                num_started += 1;
            }
            if num_started == num_written {
                break;
            }
            let (i, results) = result_receiver.recv().unwrap();
            finished.insert(i, results);
            while let Some((batch, results)) = finished.remove(&num_written) {
                batch.iter().zip(results).for_each(|(region, output)| outputs.write(region, output));
                num_written += 1;
            }
        }
        drop(job_sender);
    });
}

/// Logs how many loci were genotyped and how long each step took.
fn write_summary(outputs: &Outputs, log: &mut Log) {
    let (counts, times) = (&outputs.counts, &outputs.times);
    let SnpMatches { matches, mismatches } = outputs.snp_matches;
    if matches + mismatches > 0 {
        log.selective(format_args!("\nSNP matching statistics: {matches}\t{mismatches}\n"));
    }
    log.full(format_args!("\n\n\n------HipSTR Execution Summary------\n"));
    if counts.too_long != 0 {
        log.full(format_args!(
            "Skipped {} loci whose lengths were above the maximum threshold.\n\t If this is a sizeable portion of your loci, see \
             the --max-str-len command line option\n",
            counts.too_long
        ));
    }
    if counts.too_wide != 0 {
        log.full(format_args!(
            "Skipped {} loci that are too wide for the read length.\n\t If this is a sizeable portion of your loci, see the \
             --max-locus-width-in-read-lengths command line option\n",
            counts.too_wide
        ));
    }
    if counts.too_many_reads != 0 {
        log.full(format_args!(
            "Skipped {} loci with too many reads.\n\t If this comprises a sizeable portion of your loci, see the --max-reads \
             command line option\n",
            counts.too_many_reads
        ));
    }
    if counts.too_few_reads != 0 {
        log.full(format_args!(
            "Skipped {} loci with too few reads for stutter model model training or genotyping.\n\t If this is a sizeable \
             portion of your loci, see the --min-reads command line option\n",
            counts.too_few_reads
        ));
    }
    if counts.missing_model != 0 {
        log.full(format_args!(
            "Skipped {} loci that did not have a stutter model in the file provided to --stutter-in\n",
            counts.missing_model
        ));
    }
    if counts.trained + counts.not_trained != 0 {
        log.full(format_args!(
            "Stutter model training succeeded for {}/{} loci\n",
            counts.trained,
            counts.trained + counts.not_trained
        ));
    }
    if counts.default_model != 0 {
        log.full(format_args!(
            "Used the default stutter model for {} loci with fewer than {MIN_TRAINING_READS} reads that span the repeat\n",
            counts.default_model
        ));
    }
    log.full(format_args!(
        "Genotyping succeeded for {}/{} loci\n\nApproximate timing breakdown\n{}{}",
        counts.genotyped,
        counts.genotyped + counts.not_genotyped,
        times.first_steps(),
        times.genotyping_steps()
    ));
}

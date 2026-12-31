//! Runs the program on simulated reads of two samples (see `data/simulate_reads.py`).
//!
//! The files in `data/v0.7` are the output of the C++ program, version 0.7, for the arguments of `run_with_original_defaults`.

use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::process::Command;

const DATA: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data");

/// Runs the program with a new output directory, and returns the directory.
fn run(name: &str, arguments: &[&str]) -> PathBuf {
    let output = Path::new(env!("CARGO_TARGET_TMPDIR")).join(name);
    std::fs::create_dir_all(&output).unwrap();
    let status = Command::new(env!("CARGO_BIN_EXE_HipSTR"))
        .current_dir(&output)
        .args(["--bams", &format!("{DATA}/reads.bam"), "--regions", &format!("{DATA}/regions.bed")])
        .args(["--fasta", &format!("{DATA}/reference.fa"), "--str-vcf", "calls.vcf.gz", "--log", "log.txt"])
        .args(["--viz-out", "alignments.html.gz", "--stutter-out", "stutter_models.txt"])
        .args(arguments)
        .status()
        .unwrap();
    assert!(status.success());
    output
}

fn run_with_original_defaults(name: &str, more_arguments: &[&str]) -> PathBuf {
    let arguments = ["--original-defaults", "--min-reads", "10", "--output-filters", "--output-gls", "--output-pls"];
    run(name, &[&arguments, more_arguments].concat())
}

/// Reads a compressed file. Leaves out the header lines that contain paths.
fn read_compressed(path: PathBuf) -> String {
    let output = Command::new("gzip").arg("-dc").arg(path).output().unwrap();
    assert!(output.status.success());
    let text = String::from_utf8(output.stdout).unwrap();
    text.split_inclusive('\n')
        .filter(|line| !line.starts_with("##command=") && !line.starts_with("##reference="))
        .collect()
}

fn read(path: PathBuf) -> String {
    std::fs::read_to_string(path).unwrap()
}

/// The sample fields of each locus, by locus and FORMAT key.
fn sample_fields(output: &Path) -> HashMap<String, Vec<HashMap<String, String>>> {
    let vcf = read_compressed(output.join("calls.vcf.gz"));
    let records = vcf.lines().filter(|line| !line.starts_with('#')).map(|line| line.split('\t').collect::<Vec<_>>());
    records
        .map(|fields| {
            let keys = || fields[8].split(':').map(str::to_string);
            let samples = fields[9..].iter().map(|sample| keys().zip(sample.split(':').map(str::to_string)).collect());
            (fields[2].to_string(), samples.collect())
        })
        .collect()
}

#[test]
fn output_is_the_same_as_from_the_cpp_program() {
    let expected = Path::new(DATA).join("v0.7");
    for (name, arguments) in [("one_thread", [].as_slice()), ("three_threads", ["--threads", "3"].as_slice())] {
        let output = run_with_original_defaults(name, arguments);
        assert_eq!(read_compressed(output.join("calls.vcf.gz")), read(expected.join("calls.vcf")));
        assert_eq!(read_compressed(output.join("alignments.html.gz")), read(expected.join("alignments.html")));
        assert_eq!(read(output.join("stutter_models.txt")), read(expected.join("stutter_models.txt")));
    }
}

#[test]
fn output_is_the_same_for_any_number_of_threads() {
    // Threads process 64 loci at a time, so the loci are repeated to have work for all threads
    let regions = Path::new(env!("CARGO_TARGET_TMPDIR")).join("repeated_regions.bed");
    std::fs::write(&regions, read(Path::new(DATA).join("regions.bed")).repeat(15)).unwrap();
    let outputs = ["1", "3"].map(|num_threads| {
        let output = run(
            &format!("repeated_loci_{num_threads}"),
            &["--regions", regions.to_str().unwrap(), "--threads", num_threads, "--pass-bam", "pass.bam"],
        );
        let log = read(output.join("log.txt"));
        let log = log.lines().filter(|line| !line.ends_with(" seconds") && !line.contains("Total runtime"));
        (
            read_compressed(output.join("calls.vcf.gz")),
            read_compressed(output.join("alignments.html.gz")),
            read(output.join("stutter_models.txt")),
            log.map(str::to_string).collect::<Vec<_>>(),
            std::fs::read(output.join("pass.bam")).unwrap(),
        )
    });
    assert!(outputs[0].0.lines().filter(|line| !line.starts_with('#')).count() > 2 * 64);
    assert!(outputs[0] == outputs[1]);
}

#[test]
fn weak_genotypes_are_flagged() {
    let calls = sample_fields(&run("flags", &[]));
    let filters =
        |locus: &str| calls[locus].iter().map(|sample| (&sample["GT"][..], &sample["FILTER"][..])).collect::<Vec<_>>();
    assert_eq!(filters("heterozygous"), [("0|2", "PASS"), ("0|1", "PASS")]);
    assert_eq!(filters("few_reads"), [("0|0", "LOW_DEPTH"), ("0|0", "LOW_DEPTH")]);
    // The second sample has exactly 10 reads
    assert_eq!(filters("homopolymer"), [("0|1", "PASS"), ("0|0", "PASS")]);
    assert_eq!(filters("flank_deletion"), [("0|0", "FLANK_INDEL_FRAC"), ("0|1", "FLANK_INDEL_FRAC")]);
    assert_eq!(filters("repetitive_flank"), [("2|3", "REPETITIVE_FLANK"), ("0|1", "REPETITIVE_FLANK")]);

    // An explicit limit still removes genotypes
    let calls = sample_fields(&run("flank_indel_limit", &["--max-flank-indel", "0.15"]));
    assert!(calls["flank_deletion"].iter().all(|sample| sample["GT"] == "." && sample["FILTER"] == "FLANK_INDEL_FRAC"));
}

#[test]
fn loci_wider_than_the_reads_are_skipped() {
    // The reads are 150 bp long
    let regions = Path::new(env!("CARGO_TARGET_TMPDIR")).join("wide_regions.bed");
    std::fs::write(&regions, "chr1\t23346\t23495\t2\t75\t150_bp\nchr1\t23346\t23496\t2\t75.5\t151_bp\n").unwrap();
    let num_skipped = |name: &str, arguments: &[&str]| {
        let arguments = [&["--regions", regions.to_str().unwrap(), "--max-str-len", "1000"], arguments].concat();
        let log = read(run(name, &arguments).join("log.txt"));
        log.lines().filter(|line| line.starts_with("Skipping region as its width")).count()
    };
    assert_eq!(num_skipped("default_width", &[]), 1);
    assert_eq!(num_skipped("default_width_3_threads", &["--threads", "3"]), 1);
    assert_eq!(num_skipped("narrow", &["--max-locus-width-in-read-lengths", "0.9"]), 2);
    assert_eq!(num_skipped("wide", &["--max-locus-width-in-read-lengths", "1.1"]), 0);
    assert_eq!(num_skipped("any_width", &["--max-locus-width-in-read-lengths", "0"]), 0);
    assert_eq!(num_skipped("original_width", &["--original-defaults"]), 0);
}

#[test]
fn loci_with_repetitive_flanks_are_genotyped() {
    assert!(
        !sample_fields(&run_with_original_defaults("repetitive_flank_skipped", &[])).contains_key("repetitive_flank")
    );
    let calls = sample_fields(&run("repetitive_flank", &[]));
    assert_eq!(calls["repetitive_flank"][0]["GB"], "4|12");
}

#[test]
fn snp_files_can_have_haploid_genotypes() {
    let vcf = Path::new(env!("CARGO_TARGET_TMPDIR")).join("snps.vcf.gz");
    for extension in ["", ".tbi"] {
        // New files, because the index must not be older than the VCF
        let bytes = std::fs::read(format!("{DATA}/snps.vcf.gz{extension}")).unwrap();
        std::fs::write(format!("{}{extension}", vcf.display()), bytes).unwrap();
    }
    let bam = format!("{DATA}/snp_reads.bam");
    let calls = sample_fields(&run("haploid_snps", &["--bams", &bam, "--snp-vcf", vcf.to_str().unwrap()]));
    let values = |key: &str| calls["heterozygous"].iter().map(|sample| sample[key].clone()).collect::<Vec<_>>();
    // In the first sample, the longer allele and the SNP are on the second chromosome copy
    assert_eq!(values("GB"), ["0|9", "0|6"]);
    assert_eq!(values("DSNP"), ["14", "0"]);
}

#[test]
fn chromosome_lists_can_have_windows_line_endings() {
    let path = Path::new(env!("CARGO_TARGET_TMPDIR")).join("haploid_chroms.txt");
    std::fs::write(&path, "chr1\r\n").unwrap();
    let genotypes = |name: &str, arguments: &[&str]| {
        let calls = sample_fields(&run(name, &[&["--hap-chr-file", path.to_str().unwrap()], arguments].concat()));
        calls["heterozygous"].iter().map(|sample| sample["GB"].clone()).collect::<Vec<_>>()
    };
    assert!(genotypes("haploid", &[]).iter().all(|genotype| !genotype.contains('|')));
    // HipSTR v0.7 looks for a chromosome whose name ends with a carriage return
    let original = genotypes("haploid_v0.7", &["--original-defaults", "--min-reads", "10"]);
    assert!(original.iter().all(|genotype| genotype.contains('|')));
}

#[test]
fn reads_of_other_samples_do_not_count_for_the_limit() {
    let is_genotyped = |name: &str, arguments: &[&str]| {
        let limits = ["--sample-list", "A", "--max-reads", "25"];
        sample_fields(&run(name, &[&limits, arguments].concat())).contains_key("homozygous")
    };
    assert!(is_genotyped("selected_sample", &[]));
    assert!(!is_genotyped("selected_sample_v0.7", &["--original-defaults", "--min-reads", "10"]));
}

#[test]
fn sample_lists_need_a_sample_of_the_input_files() {
    let output = Command::new(env!("CARGO_BIN_EXE_HipSTR"))
        .current_dir(env!("CARGO_TARGET_TMPDIR"))
        .args(["--bams", &format!("{DATA}/reads.bam"), "--regions", &format!("{DATA}/regions.bed")])
        .args(["--fasta", &format!("{DATA}/reference.fa"), "--str-vcf", "no_samples.vcf.gz", "--sample-list", "C"])
        .output()
        .unwrap();
    assert!(!output.status.success());
    assert!(String::from_utf8(output.stderr).unwrap().contains("None of the samples in --sample-list"));
}

#[test]
fn stutter_models_are_only_trained_with_enough_reads() {
    let output = run("training", &[]);
    let models = read(output.join("stutter_models.txt"));
    assert_eq!(models.lines().map(|line| line.split('\t').nth(1).unwrap()).collect::<Vec<_>>(), ["5054"]);
    let log = read(output.join("log.txt"));
    assert!(log.contains("Used the default stutter model for 10 loci with fewer than 100 reads that span the repeat\n"));
}

#[test]
fn stutter_models_can_be_trained_without_genotyping() {
    let output = run_with_original_defaults("skip_genotyping", &["--skip-genotyping"]);
    assert_eq!(read(output.join("stutter_models.txt")), read(Path::new(DATA).join("v0.7/stutter_models.txt")));
}

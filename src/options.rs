//! Command line options.

use std::ffi::{c_char, c_int, CStr, CString};
use std::ptr;

use crate::error::die;
use crate::hts::c_string;

/// The version of HipSTR-bw2, which is also the version of HipSTR that it was ported from and that `--original-defaults`
/// reproduces
pub const VERSION: &str = "v0.7";

const USAGE: &str = include_str!("usage.txt");

/// The values of the command line options.
pub struct Options {
    pub bams: String,
    pub bam_files: String,
    pub chrom: String,
    pub max_mate_distance: i32,
    pub fam: String,
    pub fasta: String,
    pub bam_samples: String,
    pub bam_libraries: String,
    pub library_field: String,
    pub max_flanks: i32,
    pub max_haplotypes: i32,
    /// None if the option wasn't given
    pub min_reads: Option<i32>,
    pub min_flank_frequency: f64,
    pub quality_trim: u8,
    pub log: String,
    pub max_reads: i32,
    /// None if the option wasn't given
    pub max_flank_indel_fraction: Option<f32>,
    pub str_vcf: String,
    pub reference_vcf: String,
    pub regions: String,
    pub snp_vcf: String,
    pub stutter_in: String,
    pub stutter_out: String,
    pub sample_list: String,
    pub haploid_chroms: String,
    pub haploid_chrom_file: String,
    pub pass_bam: String,
    pub filt_bam: String,
    pub visualization: String,
    pub max_repeat_length: i32,
    pub max_locus_width_in_read_lengths: Option<f64>,
    pub use_10x_tags: bool,
    pub hide_all_reads: bool,
    pub hide_most_likely_all_reads: bool,
    pub output_likelihoods: bool,
    pub output_phred_scaled_likelihoods: bool,
    pub output_phased_likelihoods: bool,
    pub output_haplotypes: bool,
    pub output_filters: bool,
    pub keep_duplicates: bool,
    pub use_unpaired: bool,
    pub visualize_original_alignments: bool,
    pub default_stutter_model: bool,
    pub quiet: bool,
    pub silent: bool,
    pub skip_genotyping: bool,
    pub num_threads: i32,
    pub original_defaults: bool,
}

impl Default for Options {
    fn default() -> Self {
        let empty = String::new;
        Options {
            bams: empty(),
            bam_files: empty(),
            chrom: empty(),
            max_mate_distance: 1000,
            fam: empty(),
            fasta: empty(),
            bam_samples: empty(),
            bam_libraries: empty(),
            library_field: "LB".to_string(),
            max_flanks: 4,
            max_haplotypes: 1000,
            min_reads: None,
            min_flank_frequency: 0.01,
            quality_trim: b'5',
            log: empty(),
            max_reads: 1000000,
            max_flank_indel_fraction: None,
            str_vcf: empty(),
            reference_vcf: empty(),
            regions: empty(),
            snp_vcf: empty(),
            stutter_in: empty(),
            stutter_out: empty(),
            sample_list: empty(),
            haploid_chroms: empty(),
            haploid_chrom_file: empty(),
            pass_bam: empty(),
            filt_bam: empty(),
            visualization: empty(),
            max_repeat_length: 100,
            max_locus_width_in_read_lengths: None,
            use_10x_tags: false,
            hide_all_reads: false,
            hide_most_likely_all_reads: false,
            output_likelihoods: false,
            output_phred_scaled_likelihoods: false,
            output_phased_likelihoods: false,
            output_haplotypes: false,
            output_filters: false,
            keep_duplicates: false,
            use_unpaired: false,
            visualize_original_alignments: false,
            default_stutter_model: false,
            quiet: false,
            silent: false,
            skip_genotyping: false,
            num_threads: 1,
            original_defaults: false,
        }
    }
}

/// The C library's option parser, which also accepts abbreviated names.
mod getopt {
    use super::{c_char, c_int};

    #[repr(C)]
    pub struct LongOption {
        pub name: *const c_char,
        pub has_arg: c_int,
        pub flag: *mut c_int,
        pub val: c_int,
    }

    extern "C" {
        pub static mut optarg: *mut c_char;
        pub static mut optind: c_int;
        pub fn getopt_long(
            argc: c_int,
            argv: *mut *const c_char,
            short_options: *const c_char,
            long_options: *const LongOption,
            index: *mut c_int,
        ) -> c_int;
    }
}

// These stand for options without a short name
const THREADS: u8 = 1;
const MAX_LOCUS_WIDTH: u8 = 2;

/// The short and long names of the options that have a value.
const VALUE_OPTIONS: [(u8, &str); 32] = [
    (b'b', "bams"),
    (b'B', "bam-files"),
    (b'c', "chrom"),
    (b'd', "max-mate-dist"),
    (b'D', "fam"),
    (b'f', "fasta"),
    (b'g', "bam-samps"),
    (b'G', "max-hap-flanks"),
    (b'J', "max-haps"),
    (b'q', "bam-libs"),
    (b'i', "min-reads"),
    (b'I', "min-flank-freq"),
    (b'j', "read-qual-trim"),
    (b'l', "log"),
    (b'L', "lib-field"),
    (b'n', "max-reads"),
    (b'F', "max-flank-indel"),
    (b'o', "str-vcf"),
    (b'p', "ref-vcf"),
    (b'r', "regions"),
    (b'v', "snp-vcf"),
    (b'm', "stutter-in"),
    (b's', "stutter-out"),
    (b'S', "sample-list"),
    (b't', "haploid-chrs"),
    (b'u', "hap-chr-file"),
    (b'w', "pass-bam"),
    (b'x', "max-str-len"),
    (b'y', "filt-bam"),
    (b'z', "viz-out"),
    (THREADS, "threads"),
    (MAX_LOCUS_WIDTH, "max-locus-width-in-read-lengths"),
];

const FLAG_OPTIONS: [&str; 19] = [
    "10x-bams",
    "h",
    "help",
    "hide-allreads",
    "hide-mallreads",
    "output-gls",
    "output-pls",
    "output-phased-gls",
    "output-hap-fields",
    "output-filters",
    "no-rmdup",
    "use-unpaired",
    "viz-left-alns",
    "def-stutter-model",
    "version",
    "quiet",
    "silent",
    "skip-genotyping",
    "original-defaults",
];

/// The value that `getopt_long` returns for the first of the flags
const FIRST_FLAG: c_int = 256;

/// Parses the arguments of the program. Exits if they are invalid or if they ask for help or for the version.
pub fn parse_options(arguments: &[String]) -> Options {
    if arguments.len() == 1 || (arguments.len() == 2 && arguments[1] == "-h") {
        show_usage();
    }
    let arguments: Vec<CString> = arguments.iter().map(|argument| c_string(argument)).collect();
    let mut argv: Vec<*const c_char> = arguments.iter().map(|argument| argument.as_ptr()).collect();
    argv.push(ptr::null());
    let names: Vec<CString> = VALUE_OPTIONS
        .iter()
        .map(|(_, name)| *name)
        .chain(FLAG_OPTIONS)
        .map(|name| CString::new(name).unwrap())
        .collect();
    let mut long_options: Vec<getopt::LongOption> = names
        .iter()
        .enumerate()
        .map(|(i, name)| match VALUE_OPTIONS.get(i) {
            Some((short_name, _)) => (name, 1, *short_name as c_int),
            None => (name, 0, FIRST_FLAG + (i - VALUE_OPTIONS.len()) as c_int),
        })
        .map(|(name, has_arg, val)| getopt::LongOption { name: name.as_ptr(), has_arg, flag: ptr::null_mut(), val })
        .collect();
    long_options.push(getopt::LongOption { name: ptr::null(), has_arg: 0, flag: ptr::null_mut(), val: 0 });
    let short_options = c"b:B:c:d:D:e:f:F:g:G:i:I:j:k:l:L:m:n:o:p:q:r:s:S:t:u:v:w:x:y:z:";

    let mut options = Options::default();
    let (mut show_help, mut show_version) = (false, false);
    loop {
        let mut index = 0;
        // SAFETY: all arrays end with a null entry and live until the end of this function
        let (option, value) = unsafe {
            let argc = arguments.len() as c_int;
            let option =
                getopt::getopt_long(argc, argv.as_mut_ptr(), short_options.as_ptr(), long_options.as_ptr(), &mut index);
            let value = getopt::optarg;
            (option, if value.is_null() { "".into() } else { CStr::from_ptr(value).to_string_lossy() })
        };
        if option == -1 {
            break;
        }
        if value.starts_with("--") {
            let name = names[index as usize].to_string_lossy();
            die(&format!("Argument to option --{name} cannot begin with \"--\"\n\tBad argument: {value}"));
        }
        if option >= FIRST_FLAG {
            match FLAG_OPTIONS[(option - FIRST_FLAG) as usize] {
                "h" | "help" => show_help = true,
                "version" => show_version = true,
                name => options.set_flag(name),
            }
        } else {
            options.set_value(option as u8, &value);
        }
    }

    // SAFETY: getopt_long isn't running
    let first_other = unsafe { getopt::optind } as usize;
    if first_other < arguments.len() {
        // The parser moved arguments that don't belong to an option to the end
        let others: String = argv[first_other..arguments.len()]
            .iter()
            // SAFETY: the pointers are those of the arguments
            .map(|&argument| format!("\t{}\n", unsafe { CStr::from_ptr(argument) }.to_string_lossy()))
            .collect();
        die(&format!(
            "Did not recognize the following command line arguments:\n{others}Please check your command line syntax or type \
             ./HipSTR --help for additional information\n"
        ));
    }
    if show_version {
        eprintln!("HipSTR-bw2 version {VERSION}");
        std::process::exit(0);
    }
    if show_help {
        show_usage();
    }
    options
}

fn show_usage() -> ! {
    eprint!("{USAGE}");
    std::process::exit(0);
}

/// The number at the start of a text, or 0 if there is none.
fn atoi(text: &str) -> i32 {
    // SAFETY: the text is a valid C string
    unsafe { libc::atoi(c_string(text).as_ptr()) }
}

fn atof(text: &str) -> f64 {
    // SAFETY: the text is a valid C string
    unsafe { libc::atof(c_string(text).as_ptr()) }
}

impl Options {
    fn set_value(&mut self, option: u8, value: &str) {
        let text = value.to_string();
        match option {
            b'b' => self.bams = text,
            b'B' => self.bam_files = text,
            b'c' => self.chrom = text,
            b'd' => self.max_mate_distance = atoi(value),
            b'D' => self.fam = text,
            b'f' => self.fasta = text,
            b'g' => self.bam_samples = text,
            b'G' => {
                self.max_flanks = atoi(value);
                if self.max_flanks < 1 {
                    die("--max-hap-flanks must be greater than 0");
                }
            }
            b'i' => {
                self.min_reads = Some(atoi(value));
                if self.min_reads < Some(0) {
                    die("--min-total-reads must be >= 0");
                }
            }
            b'I' => {
                self.min_flank_frequency = atof(value);
                if self.min_flank_frequency < 0.0 || self.min_flank_frequency > 1.0 {
                    die("--min-flank-freq must be between 0 and 1");
                }
            }
            b'j' => match value.as_bytes() {
                &[quality] => self.quality_trim = quality,
                _ => die("--read-qual-trim requires a single character argument"),
            },
            b'J' => {
                self.max_haplotypes = atoi(value);
                if self.max_haplotypes <= 1 {
                    die("--max-haps must be greater than 1");
                }
            }
            b'l' => self.log = text,
            b'L' => self.library_field = text,
            b'm' => self.stutter_in = text,
            b'n' => self.max_reads = atoi(value),
            b'o' => self.str_vcf = text,
            b'p' => self.reference_vcf = text,
            b'q' => self.bam_libraries = text,
            b'r' => self.regions = text,
            b's' => self.stutter_out = text,
            b'S' => self.sample_list = text,
            b't' => self.haploid_chroms = text,
            b'u' => self.haploid_chrom_file = text,
            b'v' => self.snp_vcf = text,
            b'w' => self.pass_bam = text,
            b'x' => self.max_repeat_length = atoi(value),
            b'y' => self.filt_bam = text,
            b'z' => {
                if !value.ends_with(".gz") {
                    die("Path for alignment visualization file must end in .gz as it will be bgzipped");
                }
                self.visualization = text;
            }
            b'F' => self.max_flank_indel_fraction = Some(atof(value) as f32),
            THREADS => {
                self.num_threads = atoi(value);
                if self.num_threads < 1 {
                    die("--threads must be greater than 0");
                }
            }
            MAX_LOCUS_WIDTH => {
                let max_width = atof(value);
                if max_width.is_nan() || max_width < 0.0 {
                    die("--max-locus-width-in-read-lengths must be a positive number, or 0 for no limit");
                }
                self.max_locus_width_in_read_lengths = Some(max_width);
            }
            b'?' => die("Unrecognized command line option"),
            // -e and -k are accepted by the parser, but have no meaning
            _ => std::process::abort(),
        }
    }

    fn set_flag(&mut self, name: &str) {
        let flag = match name {
            "10x-bams" => &mut self.use_10x_tags,
            "hide-allreads" => &mut self.hide_all_reads,
            "hide-mallreads" => &mut self.hide_most_likely_all_reads,
            "output-gls" => &mut self.output_likelihoods,
            "output-pls" => &mut self.output_phred_scaled_likelihoods,
            "output-phased-gls" => &mut self.output_phased_likelihoods,
            "output-hap-fields" => &mut self.output_haplotypes,
            "output-filters" => &mut self.output_filters,
            "no-rmdup" => &mut self.keep_duplicates,
            "use-unpaired" => &mut self.use_unpaired,
            "viz-left-alns" => &mut self.visualize_original_alignments,
            "def-stutter-model" => &mut self.default_stutter_model,
            "quiet" => &mut self.quiet,
            "silent" => &mut self.silent,
            "skip-genotyping" => &mut self.skip_genotyping,
            "original-defaults" => &mut self.original_defaults,
            _ => unreachable!("flag without a field"),
        };
        *flag = true;
    }
}

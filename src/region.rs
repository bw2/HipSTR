//! The loci to genotype.

use std::cmp::Ordering;

use crate::gcc_algorithms;
use crate::log::Log;
use crate::text_scanner::Scanner;

/// A short tandem repeat locus, with 0-based start and exclusive stop.
#[derive(Clone, Debug)]
pub struct Region {
    pub chrom: String,
    pub start: i32,
    pub stop: i32,
    pub period: i32,
    pub name: String,
}

impl Region {
    /// The order of loci. It ignores the period and the name, so different loci can be equal.
    pub fn position_cmp(&self, other: &Region) -> Ordering {
        (&self.chrom, self.start, self.stop).cmp(&(&other.chrom, other.start, other.stop))
    }
}

/// Reads up to `max_regions` loci from a BED-like file and sorts them. Returns a description of the problem if that fails.
pub fn read_regions(path: &str, max_regions: usize, chrom_limit: &str, log: &mut Log) -> Result<Vec<Region>, String> {
    log.full(format_args!("Reading region file {path}\n"));
    let bytes = std::fs::read(path).map_err(|_| "Failed to open region file")?;
    let text = String::from_utf8_lossy(&bytes);
    let mut regions = Vec::new();
    let mut num_regions = 0;
    for line in text.split_terminator('\n') {
        if regions.len() >= max_regions {
            break;
        }
        num_regions += 1;
        let mut scanner = Scanner(line);
        let fields = (|| Some((scanner.word()?, scanner.int()?, scanner.int()?, scanner.int()?, scanner.float()?)))();
        let Some((chrom, start, stop, period, _)) = fields else {
            return Err(format!(
                "Improperly formatted region file. \nRequired format is tab-delimited columns CHROM START STOP PERIOD \
                 NCOPIES\n Bad line: {line}"
            ));
        };
        let problem = if start < 1 {
            Some(" Region has a START < 1, but START must be >= 1\n")
        } else if stop <= start {
            Some(" Region has a STOP <= START.")
        } else if period < 1 {
            Some(" Region has a PERIOD < 1.")
        } else if period > 9 {
            Some(" Region has a PERIOD > 9.")
        } else {
            None
        };
        if let Some(problem) = problem {
            return Err(format!("Improperly formatted region file. \n{problem} Bad line: {line}"));
        }
        if chrom_limit.is_empty() || chrom == chrom_limit {
            let name = scanner.word().unwrap_or("").to_string();
            regions.push(Region { chrom: chrom.to_string(), start: start - 1, stop, period, name });
        }
    }
    log.full(format_args!("Region file contains {num_regions} regions"));
    if !chrom_limit.is_empty() {
        log.full(format_args!(", of which {} were located on the requested chromosome", regions.len()));
    }
    log.full(format_args!("\n\n"));
    if !chrom_limit.is_empty() && regions.is_empty() {
        return Err(format!(
            "Region file {path} did not contain any regions on the requested chromosome: {chrom_limit}"
        ));
    }
    gcc_algorithms::sort(&mut regions, |a, b| a.position_cmp(b).is_lt());
    Ok(regions)
}

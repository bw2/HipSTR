//! Collects the reads of a repeat and leaves out those that would cause genotyping errors.

use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, HashMap};
use std::fmt::Write;
use std::rc::Rc;

use crate::adapter_trimmer::AdapterTrimmer;
use crate::alignment_filters::{has_largest_end_matches, num_end_matches};
use crate::bam_io::{cigar_string, pair_name, BamAlignment, MultiReader};
use crate::base_quality::BaseQuality;
use crate::hts::Record;
use crate::region::Region;

/// Reads with a lower log-probability of having no sequencing error are left out
const MIN_LOG_PROB_CORRECT: f64 = -10.0;

// Reads can only contribute alleles if they extend this many bases past the repeat on both sides, and match the reference with
// this many bases at both ends, which has to be the best match within a window around the position of the end.
const MIN_FLANK: i32 = 5;
const MIN_END_MATCHES: i32 = 10;
const END_MATCH_WINDOW: i32 = 15;

/// The smallest difference between the scores of the best and the second best alignment
const MIN_SCORE_DIFFERENCE: i64 = 10;
/// Other alignments that are closer than this to the main one don't count as separate locations
const SAME_LOCATION_DISTANCE: i64 = 200;

#[derive(Clone)]
pub struct ReadFilterOptions {
    /// The largest distance between the positions of a read and its mate
    pub max_mate_distance: i32,
    /// Whether reads without a mate are left out
    pub require_mate: bool,
    /// Collecting stops if there are more reads than this
    pub max_reads: usize,
    /// Both ends of a read are trimmed up to the first base with a higher quality
    pub quality_trim: u8,
    /// Whether mates have to be in the same read group. In HipSTR v0.7, they only need to have the same name.
    pub compare_read_groups: bool,
}

/// The BAM records of the reads that passed or failed the filters.
#[derive(Default)]
pub struct FilteredRecords {
    pub passing: Option<Vec<Record>>,
    pub failing: Option<Vec<Record>>,
}

impl FilteredRecords {
    fn add_passing(&mut self, read: &BamAlignment) {
        if let Some(passing) = &mut self.passing {
            passing.push(Record::clone(&read.record));
        }
    }

    /// Adds a read with the reason in its FT tag.
    fn add_failing(&mut self, read: &mut Rc<BamAlignment>, reason: &str) {
        if let Some(failing) = &mut self.failing {
            let record = Rc::make_mut(&mut Rc::make_mut(read).record);
            record.set_string_tag(b"FT", reason);
            failing.push(record.clone());
        }
    }
}

/// The reads of a locus. The mate of `paired[i]` is `mates[i]`.
#[derive(Default)]
pub struct LocusReads {
    pub paired: Vec<Rc<BamAlignment>>,
    pub mates: Vec<Rc<BamAlignment>>,
    pub unpaired: Vec<Rc<BamAlignment>>,
    pub has_too_many: bool,
    /// Describes how many reads were left out
    pub summary: String,
}

impl LocusReads {
    /// Adds a read that overlaps the repeat and its mate, or counts them as ambiguous if they could also come from another place.
    /// If both overlap the repeat, each of them is a read with the other one as its mate.
    fn add_pair(
        &mut self,
        mut read: Rc<BamAlignment>,
        mut mate: Rc<BamAlignment>,
        both_overlap: bool,
        options: &ReadFilterOptions,
        counts: &mut Counts,
        records: &mut FilteredRecords,
    ) {
        if has_unique_mapping(&read, &mate, options.max_mate_distance) {
            records.add_passing(&read);
            records.add_passing(&mate);
            self.paired.push(read.clone());
            self.mates.push(mate.clone());
            if both_overlap {
                self.paired.push(mate);
                self.mates.push(read);
            }
        } else {
            counts.ambiguous += 1 + both_overlap as i32;
            records.add_failing(&mut read, "NO_UNIQUE_MAPPING");
            if both_overlap {
                records.add_failing(&mut mate, "NO_UNIQUE_MAPPING");
            }
        }
    }
}

#[derive(Default)]
struct Counts {
    reads: i32,
    hard_clipped: i32,
    with_n: i32,
    low_quality: i32,
    ambiguous: i32,
    without_mate: i32,
}

/// Reads the alignments from the reader's current region and filters those that overlap the repeat.
pub fn collect_reads(
    reader: &mut MultiReader,
    region: &Region,
    chrom_seq: &[u8],
    options: &ReadFilterOptions,
    is_selected: impl Fn(&BamAlignment) -> bool,
    base_quality: &BaseQuality,
    records: &mut FilteredRecords,
) -> LocusReads {
    let keep_records = records.passing.is_some() || records.failing.is_some();
    let mut trimmer = AdapterTrimmer::default();
    let mut counts = Counts::default();
    let mut reads = LocusReads::default();
    // Reads that overlap the repeat, in the order of their keys, and other reads, all of them without a mate so far
    let mut repeat_reads: BTreeMap<Vec<u8>, Rc<BamAlignment>> = BTreeMap::new();
    let mut other_reads: HashMap<Vec<u8>, Rc<BamAlignment>> = HashMap::new();
    let (mut previous_file, mut file_number) = (None, 0);
    let overlaps = |read: &BamAlignment| read.position < region.stop && read.end_position >= region.start;

    while let Some((file, record)) = reader.read() {
        if record.is_paired() && !record.is_first_mate() && !record.is_second_mate() {
            continue;
        }
        if record.position() > region.stop || record.end_position() < region.start {
            // The mate can't overlap the repeat
            let mate_position = record.mate_position();
            if !record.is_paired()
                || mate_position == record.position()
                || mate_position > region.stop
                || mate_position + record.length() + 100 < region.start
            {
                continue;
            }
        }
        if reads.paired.len() > options.max_reads {
            reads.has_too_many = true;
            break;
        }
        if !record.is_mapped() || record.position() == 0 || record.length() == 0 || record.cigar().next().is_none() {
            continue;
        }
        let file = &reader.files()[file];
        let reference = file.header.sequences[record.tid() as usize].0.clone();
        let mut read = BamAlignment::new(record, file.path.clone(), reference);
        if !is_selected(&read) {
            continue;
        }

        if overlaps(&read) {
            if options.quality_trim > b' ' {
                if read.is_hard_clipped() {
                    counts.reads += 1;
                    counts.hard_clipped += 1;
                    records.add_failing(&mut Rc::new(read), "HARD_CLIPPED");
                    continue;
                }
                let length = read.length();
                read.trim_low_quality_ends(options.quality_trim);
                if overlaps(&read) && (read.length() == 0 || read.length() < length / 2) {
                    continue;
                }
            }
            trimmer.trim(&mut read);
            if read.cigar.is_empty() || read.length() == 0 {
                continue;
            }
        }
        // Mates are always in the same file
        if previous_file.as_ref() != Some(&read.file) {
            previous_file = Some(read.file.clone());
            file_number += 1;
            other_reads.clear();
        }
        let mut key = [format!("{file_number}_").as_bytes(), pair_name(read.record.name())].concat();
        if options.compare_read_groups {
            // After the name, so that the reads are still in the order of their names
            key.push(0);
            key.extend(read.record.string_tag(b"RG").unwrap_or_default().bytes());
        }

        if !overlaps(&read) {
            if let Entry::Occupied(entry) = repeat_reads.entry(key.clone()) {
                if read.is_first_mate() == entry.get().is_first_mate() {
                    continue;
                }
                reads.add_pair(entry.remove(), Rc::new(read), false, options, &mut counts, records);
            } else if let Some(other) = other_reads.get(&key) {
                if read.is_first_mate() != other.is_first_mate() {
                    other_reads.remove(&key);
                }
            } else {
                other_reads.insert(key, Rc::new(read));
            }
            continue;
        }

        counts.reads += 1;
        let failure = if read.bases.contains(&b'N') {
            counts.with_n += 1;
            Some("HAS_N_BASES")
        } else if base_quality.sum_log_prob_correct(&read.qualities) < MIN_LOG_PROB_CORRECT {
            // Misalignments could be more likely than the correct alignment
            counts.low_quality += 1;
            Some("LOW_BASE_QUALS")
        } else {
            None
        };
        if let Some(failure) = failure {
            let mut read = Rc::new(read);
            records.add_failing(&mut read, failure);
            other_reads.entry(key).or_insert(read);
            continue;
        }
        read.use_for_haplotypes = is_reliable_for_alleles(&read, region, chrom_seq);
        if keep_records {
            Rc::make_mut(&mut read.record).set_string_tag(b"PF", if read.use_for_haplotypes { "1" } else { "0" });
        }
        let read = Rc::new(read);
        if let Some(mate) = other_reads.remove(&key) {
            if read.is_first_mate() == mate.is_first_mate() {
                repeat_reads.entry(key).or_insert(read);
            } else {
                reads.add_pair(read, mate, false, options, &mut counts, records);
            }
            continue;
        }
        match repeat_reads.entry(key) {
            Entry::Vacant(entry) => {
                entry.insert(read);
            }
            Entry::Occupied(entry) if read.is_first_mate() == entry.get().is_first_mate() => counts.reads -= 1,
            Entry::Occupied(entry) => reads.add_pair(read, entry.remove(), true, options, &mut counts, records),
        }
    }

    for mut read in repeat_reads.into_values() {
        if read.record.has_tag(b"XA") {
            counts.ambiguous += 1;
            records.add_failing(&mut read, "NO_UNIQUE_MAPPING");
        } else if options.require_mate {
            counts.without_mate += 1;
            records.add_failing(&mut read, "NO_MATE_PAIR");
        } else {
            records.add_passing(&read);
            reads.unpaired.push(read);
        }
    }
    reads.summary = summarize(&mut trimmer, &counts, &reads, options);
    reads
}

fn summarize(trimmer: &mut AdapterTrimmer, counts: &Counts, reads: &LocusReads, options: &ReadFilterOptions) -> String {
    let mut summary = format!(
        "{}\n{} reads overlapped region, of which \n\t{} were hard clipped\n\t{} had an 'N' base call\n\t{} had low base \
         quality scores\n\t{} did not have a unique mapping",
        trimmer.take_summary(),
        counts.reads,
        counts.hard_clipped,
        counts.with_n,
        counts.low_quality,
        counts.ambiguous
    );
    if options.require_mate {
        let _ = write!(summary, "\n\t{} did not have a mate pair", counts.without_mate);
    }
    let (num_paired, num_unpaired) = (reads.paired.len(), reads.unpaired.len());
    let _ = write!(
        summary,
        "\n\t{} PASSED ALL FILTERS\nFound {num_paired} fully paired reads and {num_unpaired} unpaired reads for downstream \
         analyses\n",
        num_paired + num_unpaired
    );
    summary
}

/// Whether alleles can be derived from the alignment of a read.
fn is_reliable_for_alleles(read: &BamAlignment, region: &Region, chrom_seq: &[u8]) -> bool {
    if read.position > region.start - MIN_FLANK || read.end_position < region.stop + MIN_FLANK {
        return false;
    }
    if !has_largest_end_matches(read, chrom_seq, END_MATCH_WINDOW) {
        return false;
    }
    let (head_matches, tail_matches) = num_end_matches(read, chrom_seq);
    head_matches >= MIN_END_MATCHES && tail_matches >= MIN_END_MATCHES
}

/// Whether the two mates have only one pair of locations close to each other, and it is the one of their main alignments.
fn has_unique_mapping(read: &BamAlignment, mate: &BamAlignment, max_distance: i32) -> bool {
    // BWA-MEM leaves out the XA tag if there are too many other alignments. In that case, the scores tell whether another
    // alignment is about as good.
    let is_ambiguous = |read: &BamAlignment| {
        let scores = read.record.int_tag(b"AS").zip(read.record.int_tag(b"XS"));
        scores.is_some_and(|(best, second_best)| best - second_best < MIN_SCORE_DIFFERENCE)
    };
    if !mate.record.has_tag(b"XA") {
        if is_ambiguous(mate) {
            return false;
        }
    } else if !read.record.has_tag(b"XA") && is_ambiguous(read) {
        return false;
    }

    let mate_locations = locations(mate);
    let mut close_locations = locations(read).into_iter().flat_map(|(chrom, position)| {
        mate_locations
            .iter()
            .filter(move |(mate_chrom, mate_position)| {
                *mate_chrom == chrom && (position - mate_position).abs() < max_distance as i64
            })
            .map(move |_| position)
    });
    close_locations.next() == Some(read.position as i64) && close_locations.next().is_none()
}

/// The locations of the main and of the other alignments of a read.
fn locations(read: &BamAlignment) -> Vec<(String, i64)> {
    if read.cigar.is_empty() {
        return Vec::new();
    }
    let main = (read.reference.to_string(), read.position as i64);
    let mut locations = vec![main.clone()];
    for tag in [b"XA", b"SA"] {
        let Some(others) = read.record.string_tag(tag) else { continue };
        for other in others.split_terminator(';') {
            let fields: Vec<&str> = other.split(',').collect();
            let position = fields[1].parse::<i64>().expect("invalid position in an XA or SA tag").abs();
            if fields[0] == main.0 && (position - main.1).abs() <= SAME_LOCATION_DISTANCE {
                continue;
            }
            // Identical alignments to alternate contigs of the same chromosome aren't separate locations
            let is_alt_contig = fields[0].ends_with("_alt") && fields[0].starts_with(&format!("{}_", main.0));
            if tag == b"XA" && is_alt_contig && fields[2] == cigar_string(&read.cigar) {
                continue;
            }
            locations.push((fields[0].to_string(), position));
        }
    }
    locations
}

//! Alignments from BAM and CRAM files, and the files they come from.

use std::collections::{BTreeMap, HashMap, HashSet};
use std::rc::Rc;

use crate::error::die;
use crate::hts::{AlignmentFile, Header, Record};

const FLAG_PAIRED: u32 = 0x1;
const FLAG_UNMAPPED: u32 = 0x4;
const FLAG_REVERSE: u32 = 0x10;
const FLAG_FIRST_MATE: u32 = 0x40;
const FLAG_SECOND_MATE: u32 = 0x80;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CigarOp {
    pub kind: u8,
    pub length: i32,
}

impl CigarOp {
    pub fn new(kind: u8, length: i32) -> Self {
        CigarOp { kind, length }
    }
}

pub fn cigar_string(cigar: &[CigarOp]) -> String {
    cigar.iter().map(|op| format!("{}{}", op.length, op.kind as char)).collect()
}

/// Replaces matches ('=') and mismatches ('X') by 'M', like in the alignments of most programs.
fn without_extended_operations(operations: impl Iterator<Item = (u8, i32)>) -> Vec<CigarOp> {
    let mut cigar: Vec<CigarOp> = Vec::new();
    for (kind, length) in operations {
        let is_extended = matches!(kind, b'=' | b'X');
        match cigar.last_mut() {
            Some(last) if is_extended && last.kind == b'M' => last.length += length,
            _ => cigar.push(CigarOp::new(if is_extended { b'M' } else { kind }, length)),
        }
    }
    cigar
}

/// An alignment whose ends can be trimmed. The trimming doesn't change the underlying record.
#[derive(Clone)]
pub struct BamAlignment {
    /// The record can be shared with other loci
    pub record: Rc<Record>,
    pub file: Rc<str>,
    pub reference: Rc<str>,
    pub bases: Vec<u8>,
    /// Phred+33 characters
    pub qualities: Vec<u8>,
    pub cigar: Vec<CigarOp>,
    pub position: i32,
    /// The first position after the alignment
    pub end_position: i32,
    /// Whether the read is good enough to find alleles in it
    pub use_for_haplotypes: bool,
}

impl BamAlignment {
    pub fn new(record: Rc<Record>, file: Rc<str>, reference: Rc<str>) -> Self {
        // An alignment without bases also counts as having no CIGAR operations
        let (mut bases, mut qualities, mut cigar) = (Vec::new(), Vec::new(), Vec::new());
        let length = record.length() as usize;
        if length > 0 {
            // Ambiguous bases other than N become spaces
            const BASES: [u8; 16] = *b" AC G   T      N";
            let packed = record.packed_bases();
            bases.extend((0..length).map(|i| BASES[(packed[i / 2] >> (4 * (1 - i % 2)) & 15) as usize]));
            qualities.extend(record.raw_qualities().iter().map(|quality| quality.wrapping_add(33)));
            cigar = without_extended_operations(record.cigar());
        }
        let (position, end_position) = (record.position(), record.end_position());
        BamAlignment {
            record,
            file,
            reference,
            bases,
            qualities,
            cigar,
            position,
            end_position,
            use_for_haplotypes: false,
        }
    }

    pub fn length(&self) -> i32 {
        self.bases.len() as i32
    }

    pub fn name(&self) -> String {
        String::from_utf8_lossy(self.record.name()).into_owned()
    }

    pub fn is_reverse_strand(&self) -> bool {
        self.record.has_flag(FLAG_REVERSE)
    }

    pub fn is_paired(&self) -> bool {
        self.record.is_paired()
    }

    pub fn is_first_mate(&self) -> bool {
        self.record.is_first_mate()
    }

    pub fn is_second_mate(&self) -> bool {
        self.record.is_second_mate()
    }

    pub fn is_hard_clipped(&self) -> bool {
        [self.cigar.first(), self.cigar.last()].into_iter().flatten().any(|op| op.kind == b'H')
    }

    pub fn has_only_matches(&self) -> bool {
        self.cigar.iter().all(|op| op.kind == b'M')
    }

    /// Trims each end until the alignment is within the bounds or the base has a quality above the threshold.
    pub fn trim_alignment(&mut self, min_start: i32, max_stop: i32, min_quality: u8) {
        let above_threshold = |quality: u8| quality as i8 > min_quality as i8;
        let (mut left, mut start) = (0, self.position);
        let (mut first_op, mut num_ops) = (0, self.cigar.len());
        while start < min_start && first_op < num_ops {
            let op = &mut self.cigar[first_op];
            let (uses_read, uses_reference) = consumes(op.kind);
            if uses_read && above_threshold(self.qualities[left]) {
                break;
            }
            left += uses_read as usize;
            start += uses_reference as i32;
            op.length -= 1;
            first_op += (op.length == 0) as usize;
        }

        let (mut right, mut end) = (0, self.end_position);
        while end > max_stop && first_op < num_ops {
            let op = &mut self.cigar[num_ops - 1];
            let (uses_read, uses_reference) = consumes(op.kind);
            if uses_read && above_threshold(self.qualities[self.qualities.len() - 1 - right]) {
                break;
            }
            right += uses_read as usize;
            end -= uses_reference as i32;
            op.length -= 1;
            num_ops -= (op.length == 0) as usize;
        }
        self.finish_trimming(left, right, start, end, first_op, num_ops);
    }

    pub fn trim_low_quality_ends(&mut self, min_quality: u8) {
        self.trim_alignment(self.end_position + 1, self.position - 1, min_quality);
    }

    /// Trims a given number of bases from each end, and any deletions next to them.
    pub fn trim_bases(&mut self, left: usize, right: usize) {
        assert!(left + right <= self.bases.len());
        let (mut remaining, mut start) = (left, self.position);
        let (mut first_op, mut num_ops) = (0, self.cigar.len());
        while first_op < num_ops && (remaining > 0 || self.cigar[first_op].kind == b'D') {
            let op = &mut self.cigar[first_op];
            let (uses_read, uses_reference) = consumes(op.kind);
            remaining -= uses_read as usize;
            start += uses_reference as i32;
            op.length -= 1;
            first_op += (op.length == 0) as usize;
        }
        assert_eq!(remaining, 0);

        let (mut remaining, mut end) = (right, self.end_position);
        while first_op < num_ops && (remaining > 0 || self.cigar[num_ops - 1].kind == b'D') {
            let op = &mut self.cigar[num_ops - 1];
            let (uses_read, uses_reference) = consumes(op.kind);
            remaining -= uses_read as usize;
            end -= uses_reference as i32;
            op.length -= 1;
            num_ops -= (op.length == 0) as usize;
        }
        assert_eq!(remaining, 0);
        self.finish_trimming(left, right, start, end, first_op, num_ops);
    }

    fn finish_trimming(&mut self, left: usize, right: usize, start: i32, end: i32, first_op: usize, num_ops: usize) {
        assert!(left + right <= self.bases.len());
        for bases in [&mut self.bases, &mut self.qualities] {
            bases.truncate(bases.len() - right);
            bases.drain(..left);
        }
        self.cigar.truncate(num_ops);
        self.cigar.drain(..first_op);
        self.position = start;
        self.end_position = end;
    }
}

/// Whether a CIGAR operation uses bases of the read and of the reference.
fn consumes(kind: u8) -> (bool, bool) {
    match kind {
        b'M' => (true, true),
        b'I' | b'S' => (true, false),
        b'D' => (false, true),
        b'H' => (false, false),
        _ => die("Invalid CIGAR option encountered in TrimAlignment"),
    }
}

impl Record {
    pub fn is_paired(&self) -> bool {
        self.has_flag(FLAG_PAIRED)
    }

    pub fn is_mapped(&self) -> bool {
        !self.has_flag(FLAG_UNMAPPED)
    }

    pub fn is_first_mate(&self) -> bool {
        self.has_flag(FLAG_FIRST_MATE)
    }

    pub fn is_second_mate(&self) -> bool {
        self.has_flag(FLAG_SECOND_MATE)
    }
}

/// The tags of a read group in a BAM header.
pub type ReadGroup = BTreeMap<String, String>;

pub fn parse_read_groups(header: &Header) -> Vec<ReadGroup> {
    let parse_tag = |field: &str| field.split_once(':').map(|(tag, value)| (tag.to_string(), value.to_string()));
    header
        .text
        .split('\n')
        .filter(|line| line.starts_with("@RG"))
        .map(|line| line.split('\t').skip(1).filter_map(parse_tag).collect())
        .collect()
}

/// Combines the read groups of the headers of several files. Returns the header lines that the first file lacks, and for each
/// file, the new IDs of the read groups whose ID stands for another read group in an earlier file.
fn merge_read_groups(headers: &[&str]) -> (String, Vec<HashMap<String, String>>) {
    let id_of = |line: &str| line.split('\t').find_map(|field| field.strip_prefix("ID:")).unwrap_or("").to_string();
    let read_groups = |header: &'_ str| {
        header.lines().filter(|line| line.starts_with("@RG\t")).map(str::to_string).collect::<Vec<String>>()
    };
    let original_ids: HashSet<String> =
        headers.iter().flat_map(|header| read_groups(header)).map(|line| id_of(&line)).collect();
    let mut new_lines = String::new();
    let mut merged_ids: HashSet<String> = HashSet::new();
    let mut id_of_line: HashMap<String, String> = HashMap::new();
    let mut renamed = Vec::new();
    for (file, header) in headers.iter().enumerate() {
        let mut new_ids = HashMap::new();
        for line in read_groups(header) {
            let id = id_of(&line);
            let new_id = id_of_line.entry(line).or_insert_with_key(|line| {
                let mut new_id = id.clone();
                if merged_ids.contains(&id) {
                    let is_unused = |new_id: &String| !original_ids.contains(new_id) && !merged_ids.contains(new_id);
                    new_id = (2..).map(|number| format!("{id}-{number}")).find(is_unused).unwrap();
                }
                if file > 0 {
                    new_lines += &line.replacen(&format!("\tID:{id}"), &format!("\tID:{new_id}"), 1);
                    new_lines.push('\n');
                }
                merged_ids.insert(new_id.clone());
                new_id
            });
            if *new_id != id {
                new_ids.insert(id, new_id.clone());
            }
        }
        renamed.push(new_ids);
    }
    (new_lines, renamed)
}

/// Reads the alignments of a region from several files, one file after the other.
pub struct MultiReader {
    files: Vec<AlignmentFile>,
    /// The header of the first file with the read groups of all files, and without a sort order
    merged_header: Option<Header>,
    region: (String, i32, i32),
    /// The file that's being read
    current: usize,
    started: bool,
}

impl MultiReader {
    /// `adapts_header` is about the header for output files. If it's true, the read groups of all files are merged, and those
    /// with the same ID as another one in an earlier file get a new ID.
    pub fn new(paths: &[String], fasta_path: &str, adapts_header: bool) -> Self {
        if paths.is_empty() {
            die("Must provide at least one file to BamCramMultiReader constructor");
        }
        let mut files: Vec<AlignmentFile> = paths.iter().map(|path| AlignmentFile::new(path, fasta_path)).collect();
        for file in &files[1..] {
            check_same_sequences(&files[0], file);
        }
        let merged_header = adapts_header.then(|| {
            let headers: Vec<&str> = files.iter().map(|file| &file.header.text[..]).collect();
            let (new_lines, renamed) = merge_read_groups(&headers);
            files.iter_mut().zip(renamed).for_each(|(file, new_ids)| file.new_read_group_ids = new_ids);
            files[0].header.for_unsorted_reads(&new_lines)
        });
        MultiReader { files, merged_header, region: (String::new(), 0, 0), current: 0, started: false }
    }

    pub fn files(&self) -> &[AlignmentFile] {
        &self.files
    }

    /// The header of the first file. All files have the same reference sequences.
    pub fn header(&self) -> &Header {
        &self.files[0].header
    }

    /// The header for files with alignments from all input files.
    pub fn output_header(&self) -> &Header {
        self.merged_header.as_ref().unwrap_or(self.header())
    }

    /// The length of the longest of the first 1,000 reads of each file. This has to be called before the first region is set.
    pub fn read_length(&mut self) -> i32 {
        self.files.iter_mut().map(AlignmentFile::read_length).max().unwrap()
    }

    pub fn set_region(&mut self, chrom: &str, start: i32, end: i32) {
        self.region = (chrom.to_string(), start, end);
        self.current = 0;
        self.started = false;
    }

    /// Reads the next alignment. Also returns the index of its file.
    pub fn read(&mut self) -> Option<(usize, Rc<Record>)> {
        while self.current < self.files.len() {
            let file = &mut self.files[self.current];
            if !self.started {
                let (chrom, start, end) = &self.region;
                file.set_region(file.header.sequence_id(chrom)?, *start, *end);
                self.started = true;
            }
            if let Some(record) = file.read() {
                return Some((self.current, record));
            }
            self.current += 1;
            self.started = false;
        }
        None
    }
}

fn check_same_sequences(a: &AlignmentFile, b: &AlignmentFile) {
    let (path_a, path_b) = (&a.path, &b.path);
    let (a, b) = (&a.header.sequences, &b.header.sequences);
    let problem = if a.len() != b.len() {
        Some(format!("BAM headers for files {path_a} and {path_b} must have the same number of reference sequences"))
    } else {
        a.iter().zip(b).find_map(|(a, b)| {
            if a.0 != b.0 {
                Some(format!("Order of reference sequences in BAM headers for files {path_a} and {path_b} must match"))
            } else if a.1 != b.1 {
                Some(format!("Length of reference sequences in BAM headers for files {path_a} and {path_b} must match"))
            } else {
                None
            }
        })
    };
    if let Some(problem) = problem {
        die(&format!("BAM header mismatch issue. {problem}"));
    }
}

/// The name of a read without a suffix like `/1`, which is the same for both mates.
pub fn pair_name(name: &[u8]) -> &[u8] {
    if name.len() > 2 && name[name.len() - 2] == b'/' {
        &name[..name.len() - 2]
    } else {
        name
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn extended_operations_become_matches() {
        let cigar = |operations: &[(u8, i32)]| cigar_string(&without_extended_operations(operations.iter().copied()));
        assert_eq!(
            cigar(&[(b'S', 5), (b'=', 20), (b'X', 1), (b'=', 9), (b'D', 2), (b'X', 1), (b'=', 40)]),
            "5S30M2D41M"
        );
        assert_eq!(cigar(&[(b'M', 20), (b'I', 1), (b'M', 30), (b'S', 4)]), "20M1I30M4S");
    }

    #[test]
    fn read_groups_get_unique_ids() {
        let headers = [
            "@HD\tVN:1.6\n@RG\tID:1\tSM:A\n@RG\tID:2\tSM:A\n",
            // The first one is the same as in the other file, the second one isn't
            "@RG\tID:1\tSM:A\n@RG\tID:2\tSM:B\n@RG\tID:3\tSM:B\n",
            "@RG\tID:2\tSM:B\n@RG\tSM:C\tID:2-2\n",
        ];
        let (new_lines, renamed) = merge_read_groups(&headers);
        assert_eq!(new_lines, "@RG\tID:2-3\tSM:B\n@RG\tID:3\tSM:B\n@RG\tSM:C\tID:2-2\n");
        let new_id = |file: usize, id: &str| renamed[file].get(id).map(String::as_str);
        assert_eq!(
            [new_id(0, "2"), new_id(1, "1"), new_id(1, "2"), new_id(2, "2")],
            [None, None, Some("2-3"), Some("2-3")]
        );
        assert_eq!(new_id(2, "2-2"), None);
    }
}

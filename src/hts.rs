//! Safe wrappers around the parts of htslib that the program uses: FASTA files, BGZF output, and BAM/CRAM input and output.
//! Tabix-indexed VCF files are in the `vcf_reader` module.

use std::collections::{HashMap, VecDeque};
use std::ffi::{CStr, CString};
use std::ptr::{self, NonNull};
use std::rc::Rc;

use hts_sys as sys;

use crate::error::die;

pub fn c_string(text: &str) -> CString {
    CString::new(text).unwrap_or_else(|_| die(&format!("Unexpected null character in {text:?}")))
}

/// Reads sequences from an indexed FASTA file.
pub struct FastaReader {
    index: NonNull<sys::faidx_t>,
}

impl FastaReader {
    pub fn new(path: &str) -> Self {
        if !std::path::Path::new(&format!("{path}.fai")).exists() {
            die(&format!(
                "No FASTA index file exists for {path}\nPlease rerun the analysis after generating the index using the \
                 command:\n\tsamtools faidx {path}\n"
            ));
        }
        // SAFETY: the path is a valid C string
        let index = NonNull::new(unsafe { sys::fai_load(c_string(path).as_ptr()) })
            .unwrap_or_else(|| die(&format!("Failed to load FASTA index file for {path}")));
        FastaReader { index }
    }

    /// The names and lengths of all sequences, in the order of the index.
    pub fn contigs(&self) -> Vec<(String, i64)> {
        // SAFETY: the index is valid, and faidx_iseq returns valid C strings for these positions
        unsafe {
            (0..sys::faidx_nseq(self.index.as_ptr()))
                .map(|i| {
                    let name = sys::faidx_iseq(self.index.as_ptr(), i);
                    (
                        CStr::from_ptr(name).to_string_lossy().into_owned(),
                        sys::faidx_seq_len(self.index.as_ptr(), name) as i64,
                    )
                })
                .collect()
        }
    }

    pub fn has_sequence(&self, name: &str) -> bool {
        // SAFETY: the index is valid and the name is a valid C string
        unsafe { sys::faidx_seq_len(self.index.as_ptr(), c_string(name).as_ptr()) != -1 }
    }

    /// The whole sequence with the given name, in the case of the file.
    pub fn sequence(&self, name: &str) -> Vec<u8> {
        let mut length: sys::hts_pos_t = 0;
        // SAFETY: htslib returns a buffer of the given length, which the caller has to free
        unsafe {
            let bases =
                sys::faidx_fetch_seq64(self.index.as_ptr(), c_string(name).as_ptr(), 0, i64::MAX - 1, &mut length);
            assert!(!bases.is_null() && length >= 0, "failed to read {name} from the FASTA file");
            let sequence = std::slice::from_raw_parts(bases as *const u8, length as usize).to_vec();
            libc::free(bases as *mut libc::c_void);
            sequence
        }
    }
}

impl Drop for FastaReader {
    fn drop(&mut self) {
        // SAFETY: the index is valid and not used again
        unsafe { sys::fai_destroy(self.index.as_ptr()) }
    }
}

/// Writes a BGZF-compressed file.
pub struct BgzfWriter {
    file: NonNull<sys::BGZF>,
    path: String,
}

/// Prints a message and the reason for the last failed system call, and exits.
fn die_with_reason(message: &str) -> ! {
    extern "C" {
        fn err(status: libc::c_int, format: *const libc::c_char, ...) -> !;
    }
    // SAFETY: the format has one placeholder, for a C string
    unsafe { err(1, c"%s".as_ptr(), c_string(message).as_ptr()) }
}

impl BgzfWriter {
    pub fn new(path: &str) -> Self {
        Self::open(path).unwrap_or_else(|| die_with_reason(&format!("bgzf_open({path},w) failed")))
    }

    fn open(path: &str) -> Option<Self> {
        // SAFETY: both arguments are valid C strings
        let file = NonNull::new(unsafe { sys::bgzf_open(c_string(path).as_ptr(), c"w".as_ptr()) })?;
        Some(BgzfWriter { file, path: path.to_string() })
    }

    pub fn write(&mut self, data: &[u8]) {
        // SAFETY: the file is open and the pointer and length describe a valid buffer
        let written = unsafe { sys::bgzf_write(self.file.as_ptr(), data.as_ptr() as *const libc::c_void, data.len()) };
        if written != data.len() as isize {
            die_with_reason(&format!("bgzf_write({}) failed", self.path));
        }
    }

    pub fn close(self) {
        let writer = std::mem::ManuallyDrop::new(self);
        // SAFETY: the file is open and, because of ManuallyDrop, not closed a second time
        if unsafe { sys::bgzf_close(writer.file.as_ptr()) } != 0 {
            die_with_reason(&format!("bgzf_close({}) failed", writer.path));
        }
    }
}

impl Drop for BgzfWriter {
    fn drop(&mut self) {
        // SAFETY: the file is open and not used again
        unsafe { sys::bgzf_close(self.file.as_ptr()) };
    }
}

/// An alignment record of htslib.
pub struct Record(NonNull<sys::bam1_t>);

// SAFETY: a record owns its memory and has no ties to the thread that made it
unsafe impl Send for Record {}

impl Record {
    pub fn new() -> Self {
        // SAFETY: bam_init1 returns a new record, or null if it's out of memory
        Record(NonNull::new(unsafe { sys::bam_init1() }).expect("out of memory"))
    }

    fn get(&self) -> &sys::bam1_t {
        // SAFETY: the pointer is valid for as long as self is
        unsafe { self.0.as_ref() }
    }

    pub fn tid(&self) -> i32 {
        self.get().core.tid
    }

    pub fn position(&self) -> i32 {
        self.get().core.pos as i32
    }

    pub fn mate_position(&self) -> i32 {
        self.get().core.mpos as i32
    }

    /// The first position after the alignment.
    pub fn end_position(&self) -> i32 {
        // SAFETY: the record is valid
        unsafe { sys::bam_endpos(self.0.as_ptr()) as i32 }
    }

    pub fn has_flag(&self, flag: u32) -> bool {
        self.get().core.flag as u32 & flag != 0
    }

    /// The number of bases.
    pub fn length(&self) -> i32 {
        self.get().core.l_qseq
    }

    fn data(&self) -> &[u8] {
        let record = self.get();
        if record.l_data == 0 {
            return &[];
        }
        // SAFETY: htslib keeps l_data initialized bytes at data
        unsafe { std::slice::from_raw_parts(record.data, record.l_data as usize) }
    }

    pub fn name(&self) -> &[u8] {
        let name = &self.data()[..self.get().core.l_qname as usize];
        &name[..name.iter().position(|&byte| byte == 0).unwrap_or(name.len())]
    }

    /// The type and the length of each CIGAR operation.
    pub fn cigar(&self) -> impl Iterator<Item = (u8, i32)> + '_ {
        let core = &self.get().core;
        self.data()[core.l_qname as usize..][..4 * core.n_cigar as usize].chunks_exact(4).map(|bytes| {
            let operation = u32::from_ne_bytes(bytes.try_into().unwrap());
            (b"MIDNSHP=XB??????"[operation as usize & 15], (operation >> 4) as i32)
        })
    }

    /// The bases, two per byte.
    pub fn packed_bases(&self) -> &[u8] {
        let core = &self.get().core;
        &self.data()[core.l_qname as usize + 4 * core.n_cigar as usize..][..(core.l_qseq as usize).div_ceil(2)]
    }

    pub fn raw_qualities(&self) -> &[u8] {
        let core = &self.get().core;
        let bases = core.l_qseq as usize;
        &self.data()[core.l_qname as usize + 4 * core.n_cigar as usize + bases.div_ceil(2)..][..bases]
    }

    fn tag(&self, tag: &[u8; 2]) -> Option<NonNull<u8>> {
        // SAFETY: the record is valid, and bam_aux_get reads two bytes of the tag
        NonNull::new(unsafe { sys::bam_aux_get(self.0.as_ptr(), tag.as_ptr() as *const libc::c_char) })
    }

    pub fn has_tag(&self, tag: &[u8; 2]) -> bool {
        self.tag(tag).is_some()
    }

    pub fn string_tag(&self, tag: &[u8; 2]) -> Option<String> {
        // SAFETY: the tag is part of the record, and bam_aux2Z returns a C string inside the record or null
        self.tag(tag).map(|data| unsafe {
            let text = sys::bam_aux2Z(data.as_ptr());
            assert!(!text.is_null(), "a BAM tag that should hold a string has another type");
            CStr::from_ptr(text).to_string_lossy().into_owned()
        })
    }

    pub fn int_tag(&self, tag: &[u8; 2]) -> Option<i64> {
        // SAFETY: the tag is part of the record
        self.tag(tag).map(|data| unsafe { sys::bam_aux2i(data.as_ptr()) })
    }

    /// Adds a tag, or replaces it if the record already has it.
    pub fn set_string_tag(&mut self, tag: &[u8; 2], value: &str) {
        let value = c_string(value);
        // SAFETY: the record is valid, and the length covers the string with its terminating null character
        unsafe {
            if let Some(data) = self.tag(tag) {
                assert_eq!(
                    sys::bam_aux_del(self.0.as_ptr(), data.as_ptr()),
                    0,
                    "failed to remove a tag from a BAM alignment"
                );
            }
            let bytes = value.as_bytes_with_nul();
            let status = sys::bam_aux_append(
                self.0.as_ptr(),
                tag.as_ptr() as *const libc::c_char,
                b'Z' as libc::c_char,
                bytes.len() as i32,
                bytes.as_ptr(),
            );
            assert_eq!(status, 0, "failed to add a tag to a BAM alignment");
        }
    }
}

impl Clone for Record {
    fn clone(&self) -> Self {
        let copy = Record::new();
        // SAFETY: both records are valid
        assert!(!unsafe { sys::bam_copy1(copy.0.as_ptr(), self.0.as_ptr()) }.is_null(), "out of memory");
        copy
    }
}

impl Drop for Record {
    fn drop(&mut self) {
        // SAFETY: the record is valid and not used again
        unsafe { sys::bam_destroy1(self.0.as_ptr()) }
    }
}

/// The header of a BAM or CRAM file.
pub struct Header {
    header: NonNull<sys::sam_hdr_t>,
    pub sequences: Vec<(Rc<str>, u32)>,
    pub text: String,
}

impl Header {
    /// The ID of a reference sequence. If several have the same name, the first one.
    pub fn sequence_id(&self, name: &str) -> Option<i32> {
        self.sequences.iter().position(|(other, _)| &**other == name).map(|id| id as i32)
    }

    /// A copy with additional lines that doesn't claim that the reads are sorted or grouped.
    pub fn for_unsorted_reads(&self, lines: &str) -> Header {
        // SAFETY: the header is valid, the pointer and the length describe the text, and the other pointers are null or valid C
        // strings
        unsafe {
            let header = NonNull::new(sys::sam_hdr_dup(self.header.as_ptr())).expect("out of memory");
            if !lines.is_empty()
                && sys::sam_hdr_add_lines(header.as_ptr(), lines.as_ptr() as *const _, lines.len()) != 0
            {
                die("Failed to combine the read groups of the BAM/CRAM files");
            }
            if self.text.lines().any(|line| line.starts_with("@HD\t")) {
                let (h, hd, none) = (header.as_ptr(), c"HD".as_ptr(), ptr::null());
                let end = ptr::null::<libc::c_char>();
                let mut status = sys::sam_hdr_update_line(h, hd, none, none, c"SO".as_ptr(), c"unsorted".as_ptr(), end);
                for tag in [c"GO", c"SS"] {
                    status = status.min(sys::sam_hdr_remove_tag_id(h, hd, none, none, tag.as_ptr()));
                }
                if status < 0 {
                    die("Failed to change the sort order in the header of a BAM/CRAM file");
                }
            }
            let text = CStr::from_ptr(sys::sam_hdr_str(header.as_ptr())).to_string_lossy().into_owned();
            Header { header, sequences: self.sequences.clone(), text }
        }
    }
}

impl Drop for Header {
    fn drop(&mut self) {
        // SAFETY: the header is valid and not used again
        unsafe { sys::sam_hdr_destroy(self.header.as_ptr()) }
    }
}

/// Reads alignments that overlap given regions of an indexed BAM or CRAM file.
///
/// Regions are usually close to each other, so the file is read in long stretches, and the alignments of a region are kept
/// for the next ones.
pub struct AlignmentFile {
    file: NonNull<sys::samFile>,
    index: NonNull<sys::hts_idx_t>,
    /// The alignments from the start of the current stretch to the end of the chromosome
    iterator: Option<NonNull<sys::hts_itr_t>>,
    /// The alignments that were read and can still overlap a region, and the position after each of them
    records: VecDeque<(Rc<Record>, i32)>,
    /// The position of the last alignment that was read
    last_position: i32,
    sequence_id: i32,
    /// The current region, and the number of records that were already tested for an overlap with it
    region: (i32, i32),
    num_tested: usize,
    pub header: Header,
    /// New IDs of read groups, which replace those in the alignments
    pub new_read_group_ids: HashMap<String, String>,
    pub path: Rc<str>,
    is_cram: bool,
}

impl AlignmentFile {
    pub fn new(path: &str, fasta_path: &str) -> Self {
        if !std::path::Path::new(path).exists() {
            die(&format!("File {path} doest not exist"));
        }
        let c_path = c_string(path);
        // SAFETY: all pointers passed to htslib are valid C strings or were returned by it and checked
        unsafe {
            let file = NonNull::new(sys::hts_open(c_path.as_ptr(), c"r".as_ptr()))
                .unwrap_or_else(|| die(&format!("Failed to open file {path}")));
            let is_cram = file.as_ref().is_cram() != 0;
            if is_cram && sys::hts_set_fai_filename(file.as_ptr(), c_string(fasta_path).as_ptr()) < 0 {
                die("Failed to open FASTA reference file for CRAM file");
            }
            let header = NonNull::new(sys::sam_hdr_read(file.as_ptr()))
                .unwrap_or_else(|| die(&format!("Failed to read the header for file {path}")));
            let index = NonNull::new(sys::sam_index_load(file.as_ptr(), c_path.as_ptr()))
                .unwrap_or_else(|| die(&format!("Failed to load the index for file {path}")));
            let sequences = (0..sys::sam_hdr_nref(header.as_ptr()))
                .map(|id| {
                    let name = CStr::from_ptr(sys::sam_hdr_tid2name(header.as_ptr(), id)).to_string_lossy();
                    (Rc::from(&*name), sys::sam_hdr_tid2len(header.as_ptr(), id) as u32)
                })
                .collect();
            let text = CStr::from_ptr(sys::sam_hdr_str(header.as_ptr())).to_string_lossy().into_owned();
            AlignmentFile {
                file,
                index,
                iterator: None,
                records: VecDeque::new(),
                last_position: 0,
                sequence_id: -1,
                region: (0, 0),
                num_tested: 0,
                header: Header { header, sequences, text },
                new_read_group_ids: HashMap::new(),
                path: Rc::from(path),
                is_cram,
            }
        }
    }

    /// The length of the longest of the first 1,000 reads, or 0 if there are no reads. Secondary and supplementary alignments
    /// don't count. This has to be called before the first region is set.
    pub fn read_length(&mut self) -> i32 {
        const NUM_READS: usize = 1000;
        let record = Record::new();
        let (mut num_reads, mut longest) = (0, 0);
        while num_reads < NUM_READS {
            // SAFETY: the file, the header and the record are valid
            let status = unsafe { sys::sam_read1(self.file.as_ptr(), self.header.header.as_ptr(), record.0.as_ptr()) };
            self.check_status(status);
            if status < 0 {
                break;
            }
            if !record.has_flag(sys::BAM_FSECONDARY | sys::BAM_FSUPPLEMENTARY) {
                num_reads += 1;
                longest = longest.max(record.length());
            }
        }
        longest
    }

    /// Exits if htslib couldn't read an alignment. At the end of the file or region, the status is -1.
    fn check_status(&self, status: libc::c_int) {
        if status < -1 {
            die(&format!(
                "Invalid record encountered in {}. Please ensure the BAM/CRAM is not truncated and is properly formatted",
                self.path
            ));
        }
    }

    /// Starts reading the alignments that overlap a 0-based region without its end position.
    pub fn set_region(&mut self, sequence_id: i32, start: i32, end: i32) {
        // Starting a new stretch means decompressing data from up to this many bp before the region
        let max_gap = if self.is_cram { 1 << 16 } else { 1 << 14 };
        if sequence_id == self.sequence_id && start >= self.region.0 && start <= self.last_position + max_gap {
            self.records.retain(|&(_, record_end)| record_end > start);
        } else {
            self.records.clear();
            self.free_iterator();
            // SAFETY: the index is valid
            let iterator =
                unsafe { sys::sam_itr_queryi(self.index.as_ptr(), sequence_id, start as i64, i32::MAX as i64) };
            self.iterator = NonNull::new(iterator);
            self.sequence_id = sequence_id;
            self.last_position = start;
        }
        // For CRAM files, HipSTR also returns alignments that start up to 1 bp after the region
        self.region = (start, if self.is_cram { end + 2 } else { end });
        self.num_tested = 0;
    }

    /// The next alignment that overlaps the region, or None after the last one.
    pub fn read(&mut self) -> Option<Rc<Record>> {
        loop {
            while let Some((record, record_end)) = self.records.get(self.num_tested) {
                if record.position() >= self.region.1 {
                    return None;
                }
                self.num_tested += 1;
                if *record_end > self.region.0 {
                    return Some(record.clone());
                }
            }
            let record = self.read_from_file()?;
            self.last_position = record.position();
            let record_end = record.end_position();
            self.records.push_back((Rc::new(record), record_end));
        }
    }

    fn read_from_file(&mut self) -> Option<Record> {
        let iterator = self.iterator?;
        let mut record = Record::new();
        // SAFETY: the file, the iterator and the record are valid
        let status = unsafe {
            let bgzf = if self.is_cram { ptr::null_mut() } else { self.file.as_ref().fp.bgzf };
            sys::hts_itr_next(
                bgzf,
                iterator.as_ptr(),
                record.0.as_ptr() as *mut libc::c_void,
                self.file.as_ptr() as *mut libc::c_void,
            )
        };
        self.check_status(status);
        if status < 0 {
            self.free_iterator();
            return None;
        }
        if !self.new_read_group_ids.is_empty() {
            if let Some(new_id) = record.string_tag(b"RG").and_then(|id| self.new_read_group_ids.get(&id)) {
                record.set_string_tag(b"RG", new_id);
            }
        }
        Some(record)
    }

    fn free_iterator(&mut self) {
        if let Some(iterator) = self.iterator.take() {
            // SAFETY: the iterator is valid and not used again
            unsafe { sys::hts_itr_destroy(iterator.as_ptr()) }
        }
    }
}

impl Drop for AlignmentFile {
    fn drop(&mut self) {
        self.free_iterator();
        // SAFETY: both are valid and not used again
        unsafe {
            sys::hts_idx_destroy(self.index.as_ptr());
            sys::hts_close(self.file.as_ptr());
        }
    }
}

/// Writes alignments to a BAM file.
pub struct BamWriter(BgzfWriter);

impl BamWriter {
    pub fn new(path: &str, header: &Header) -> Self {
        let writer = BgzfWriter::open(path).unwrap_or_else(|| die("Failed to open BAM output file"));
        // SAFETY: the file is open and the header is valid
        if unsafe { sys::bam_hdr_write(writer.file.as_ptr(), header.header.as_ptr()) } == -1 {
            die("Failed to write the BAM header to the output file");
        }
        BamWriter(writer)
    }

    pub fn write(&mut self, record: &Record) {
        // SAFETY: the file is open and the record is valid
        if unsafe { sys::bam_write1(self.0.file.as_ptr(), record.0.as_ptr()) } == -1 {
            die("Failed to save alignment");
        }
    }

    pub fn close(self) {
        self.0.close();
    }
}

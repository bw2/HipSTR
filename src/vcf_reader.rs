//! Reads VCF files that have a tabix index.

use std::collections::HashMap;
use std::ffi::{c_int, c_void, CStr};
use std::os::unix::fs::MetadataExt;
use std::ptr::{self, NonNull};
use std::sync::Mutex;

use hts_sys as sys;

use crate::error::die;
use crate::hts::c_string;
use crate::region::Region;

/// The genotype of a sample as indices of the alleles.
#[derive(Clone, Copy)]
pub struct Genotype {
    pub alleles: [i32; 2],
    pub is_phased: bool,
}

pub struct Variant {
    /// 1-based
    pub position: i32,
    pub alleles: Vec<Vec<u8>>,
    /// The genotype of each sample. None if it's missing.
    pub genotypes: Vec<Option<Genotype>>,
}

impl Variant {
    pub fn is_biallelic_snp(&self) -> bool {
        let is_base = |allele: &Vec<u8>| allele.len() == 1 || allele.starts_with(b"<X>") || allele.starts_with(b"<*>");
        self.alleles.len() == 2 && self.alleles.iter().all(is_base)
    }
}

pub struct VcfReader {
    file: NonNull<sys::htsFile>,
    index: NonNull<sys::tbx_t>,
    header: NonNull<sys::bcf_hdr_t>,
    record: NonNull<sys::bcf1_t>,
    iterator: Option<NonNull<sys::hts_itr_t>>,
    line: sys::kstring_t,
    pub samples: Vec<String>,
}

impl VcfReader {
    pub fn new(path: &str) -> Self {
        // In whole seconds, because files that are copied together can be finished in any order
        let modification_time = |path: &str| std::fs::metadata(path).map(|metadata| metadata.mtime()).ok();
        if modification_time(path) > modification_time(&format!("{path}.tbi")) {
            die("The tabix index for the VCF file is older than the VCF itself. Please reindex the VCF with tabix");
        }
        let c_path = c_string(path);
        // SAFETY: all pointers passed to htslib are valid C strings or were returned by it and checked
        unsafe {
            let file = NonNull::new(sys::hts_open(c_path.as_ptr(), c"r".as_ptr()))
                .unwrap_or_else(|| die("Failed to open the VCF file"));
            let format = file.as_ref().format;
            if format.format != sys::htsExactFormat_vcf {
                die("Provided VCF file is improperly formatted");
            }
            if format.compression != sys::htsCompression_bgzf {
                die("VCF file is not bgzipped. Please ensure bgzip was used to compress it");
            }
            let index = NonNull::new(sys::tbx_index_load(c_path.as_ptr()))
                .unwrap_or_else(|| die("Failed to open the VCF file's tabix index"));
            let mut num_chroms = 0;
            libc::free(sys::tbx_seqnames(index.as_ptr(), &mut num_chroms) as *mut c_void);
            if num_chroms == 0 {
                die("VCF does not contain any chromosomes");
            }
            // Without its warnings, because it doesn't like the type of the PQ field in HipSTR's own files
            static LOG_LEVEL_LOCK: Mutex<()> = Mutex::new(());
            let lock = LOG_LEVEL_LOCK.lock();
            let log_level = sys::hts_get_log_level();
            sys::hts_set_log_level(sys::htsLogLevel_HTS_LOG_ERROR);
            let header =
                NonNull::new(sys::bcf_hdr_read(file.as_ptr())).unwrap_or_else(|| die("Failed to read the VCF header"));
            sys::hts_set_log_level(log_level);
            drop(lock);
            let num_samples = header.as_ref().n[sys::BCF_DT_SAMPLE as usize] as usize;
            let samples = (0..num_samples)
                .map(|i| CStr::from_ptr(*header.as_ref().samples.add(i)).to_string_lossy().into_owned())
                .collect();
            let record = NonNull::new(sys::bcf_init()).expect("out of memory");
            let line = sys::kstring_t { l: 0, m: 0, s: ptr::null_mut() };
            VcfReader { file, index, header, record, iterator: None, line, samples }
        }
    }

    /// The index of each sample.
    pub fn sample_indices(&self) -> HashMap<&str, usize> {
        self.samples.iter().enumerate().map(|(i, name)| (&name[..], i)).collect()
    }

    fn chromosome_id(&self, chrom: &str) -> Option<c_int> {
        // SAFETY: the index is valid and the name is a valid C string
        Some(unsafe { sys::tbx_name2id(self.index.as_ptr(), c_string(chrom).as_ptr()) }).filter(|&id| id >= 0)
    }

    pub fn has_chromosome(&self, chrom: &str) -> bool {
        self.chromosome_id(chrom).is_some()
    }

    /// Starts reading the variants that overlap a region with 1-based, inclusive ends. Without an end, the region extends to
    /// the end of the chromosome. Returns false if the file has no such chromosome.
    pub fn set_region(&mut self, chrom: &str, start: i32, end: Option<i32>) -> bool {
        self.free_iterator();
        let Some(id) = self.chromosome_id(chrom) else { return false };
        let (start, end) = ((start as i64 - 1).max(0), end.map_or(i64::MAX, i64::from));
        // SAFETY: the index is valid and tbx_readrec is the function that belongs to it
        self.iterator = NonNull::new(unsafe {
            sys::hts_itr_query(self.index.as_ref().idx, id, start, end, Some(sys::tbx_readrec))
        });
        self.iterator.is_some()
    }

    /// Reads the next line into the record.
    fn next_record(&mut self) -> bool {
        let Some(iterator) = self.iterator else { return false };
        let line = &mut self.line as *mut sys::kstring_t;
        // SAFETY: all pointers are valid, and the line belongs to this reader
        unsafe {
            let status =
                sys::tbx_itr_next1(self.file.as_ptr(), self.index.as_ptr(), iterator.as_ptr(), line as *mut c_void);
            if status < -1 {
                die("Failed to read the VCF file. Please ensure that it is not truncated");
            }
            if status < 0 {
                return false;
            }
            if sys::vcf_parse(line, self.header.as_ptr(), self.record.as_ptr()) < 0 {
                die("Failed to parse VCF record");
            }
            sys::bcf_unpack(self.record.as_ptr(), sys::BCF_UN_ALL as c_int);
        }
        true
    }

    /// The 1-based position and the alleles of the current record.
    fn position_and_alleles(&self) -> (i32, Vec<Vec<u8>>) {
        // SAFETY: the record is valid and unpacked
        unsafe {
            let record = self.record.as_ref();
            let alleles = (0..record.n_allele() as usize)
                .map(|i| CStr::from_ptr(*record.d.allele.add(i)).to_bytes().to_vec())
                .collect();
            (record.pos as i32 + 1, alleles)
        }
    }

    pub fn next_variant(&mut self) -> Option<Variant> {
        if !self.next_record() {
            return None;
        }
        let (position, alleles) = self.position_and_alleles();
        Some(Variant { position, alleles, genotypes: self.genotypes() })
    }

    fn genotypes(&self) -> Vec<Option<Genotype>> {
        let values = self.int_values(c"GT", sys::bcf_get_format_values);
        if values.is_empty() {
            die("Failed to extract the genotypes from the VCF record");
        }
        let num_samples = self.samples.len();
        if values.len() == num_samples {
            // htslib returns one value per sample if all genotypes are missing
            return vec![None; num_samples];
        }
        if values.len() != 2 * num_samples {
            die("Incorrect number of genotypes extracted from the VCF record");
        }
        // Each value has the phase in its lowest bit and the allele plus 1 in the others
        let genotype = |pair: &[i32]| {
            let alleles = [(pair[0] >> 1) - 1, (pair[1] >> 1) - 1];
            (alleles[0] != -1 && alleles[1] != -1).then_some(Genotype { alleles, is_phased: pair[1] & 1 == 1 })
        };
        values.chunks_exact(2).map(genotype).collect()
    }

    /// The integers in a FORMAT or INFO field of the current record. Empty if the field is missing.
    fn int_values(&self, field: &CStr, read_values: ReadValues) -> Vec<i32> {
        let mut buffer: *mut c_void = ptr::null_mut();
        let mut capacity = 0;
        // SAFETY: htslib allocates a buffer for the values, which the caller has to free
        unsafe {
            let (header, record) = (self.header.as_ptr(), self.record.as_ptr());
            let num_values =
                read_values(header, record, field.as_ptr(), &mut buffer, &mut capacity, sys::BCF_HT_INT as c_int);
            let values = if num_values > 0 {
                std::slice::from_raw_parts(buffer as *const i32, num_values as usize).to_vec()
            } else {
                Vec::new()
            };
            libc::free(buffer);
            values
        }
    }

    /// The INFO field with the given name, which has to have one integer if it exists.
    fn info_int(&self, field: &CStr) -> Option<i32> {
        // SAFETY: the header and the record are valid
        if unsafe { sys::bcf_get_info(self.header.as_ptr(), self.record.as_ptr(), field.as_ptr()) }.is_null() {
            return None;
        }
        match self.int_values(field, sys::bcf_get_info_values)[..] {
            [value] => Some(value),
            _ => die("Failed to extract single INFO value from the VCF record"),
        }
    }

    /// Finds the record of a repeat in a VCF file made by HipSTR. Returns its 0-based position and its alleles.
    pub fn find_repeat(&mut self, region: &Region) -> Option<(i32, Vec<Vec<u8>>)> {
        // The record can start before the repeat
        const PADDING: i32 = 50;
        if !self.set_region(&region.chrom, (region.start - PADDING).max(0), Some(region.stop + PADDING)) {
            return None;
        }
        while self.next_record() {
            let (Some(start), Some(end)) = (self.info_int(c"START"), self.info_int(c"END")) else { continue };
            let (position, alleles) = self.position_and_alleles();
            if start == region.start + 1 && end == region.stop {
                return Some((position - 1, alleles));
            }
            if position > region.start + PADDING {
                break;
            }
        }
        None
    }

    fn free_iterator(&mut self) {
        if let Some(iterator) = self.iterator.take() {
            // SAFETY: the iterator is valid and not used again
            unsafe { sys::hts_itr_destroy(iterator.as_ptr()) }
        }
    }
}

/// The type of htslib's functions that read a FORMAT or INFO field.
type ReadValues = unsafe extern "C" fn(
    *const sys::bcf_hdr_t,
    *mut sys::bcf1_t,
    *const libc::c_char,
    *mut *mut c_void,
    *mut c_int,
    c_int,
) -> c_int;

impl Drop for VcfReader {
    fn drop(&mut self) {
        self.free_iterator();
        // SAFETY: all of them are valid and not used again
        unsafe {
            libc::free(self.line.s as *mut c_void);
            sys::bcf_destroy(self.record.as_ptr());
            sys::bcf_hdr_destroy(self.header.as_ptr());
            sys::tbx_destroy(self.index.as_ptr());
            sys::hts_close(self.file.as_ptr());
        }
    }
}

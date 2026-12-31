//! Writes VCF records in the order of their positions.

use crate::gcc_algorithms::{pop_heap, push_heap};
use crate::hts::BgzfWriter;

/// Loci arrive in sorted order, but the position of a record can be up to this many bases before the start of its locus.
const MAX_RECORD_PADDING: i32 = 50;

type Record = (i32, String);

pub struct VcfWriter {
    output: BgzfWriter,
    chrom: String,
    /// Records that could still be preceded by others
    pending: Vec<Record>,
}

/// Puts the record with the lowest position first. Of several records at a position, the order depends on the heap.
fn is_later(a: &Record, b: &Record) -> bool {
    a.0 > b.0
}

impl VcfWriter {
    pub fn new(mut output: BgzfWriter, header: &str) -> Self {
        output.write(header.as_bytes());
        VcfWriter { output, chrom: String::new(), pending: Vec::new() }
    }

    pub fn add(&mut self, chrom: &str, position: i32, text: String) {
        if chrom != self.chrom {
            self.write_pending();
            self.chrom = chrom.to_string();
        }
        // Like HipSTR, takes a record out and puts it back, which can change the order of records at the same position
        while let Some(record) = pop_heap(&mut self.pending, is_later) {
            if record.0 >= position - MAX_RECORD_PADDING {
                push_heap(&mut self.pending, record, is_later);
                break;
            }
            self.write(&record);
        }
        push_heap(&mut self.pending, (position, text), is_later);
    }

    fn write_pending(&mut self) {
        while let Some(record) = pop_heap(&mut self.pending, is_later) {
            self.write(&record);
        }
    }

    fn write(&mut self, record: &Record) {
        self.output.write(record.1.as_bytes());
        self.output.write(b"\n");
    }

    pub fn close(mut self) {
        self.write_pending();
        self.output.close();
    }
}

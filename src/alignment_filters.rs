//! Tests of how well the ends of a read are aligned.

use crate::bam_io::BamAlignment;
use crate::error::die;

fn invalid_cigar(kind: u8) -> ! {
    die(&format!("Invalid CIGAR char{}", kind as char))
}

/// The numbers of bases at the start and at the end of the aligned part that match the reference, or -1 for both if the
/// alignment extends past the end of the reference.
pub fn num_end_matches(alignment: &BamAlignment, reference: &[u8]) -> (i32, i32) {
    let bases = &alignment.bases;
    let mut read_index = 0;
    let mut ref_index = alignment.position as usize;
    let mut cigar = alignment.cigar.iter().copied().peekable();
    cigar.next_if(|op| op.kind == b'H');
    if let Some(op) = cigar.next_if(|op| op.kind == b'S') {
        read_index += op.length as usize;
    }

    let mut head_matches = None;
    let mut run = 0;
    while ref_index < reference.len() && read_index < bases.len() {
        let Some(op) = cigar.next_if(|op| !matches!(op.kind, b'S' | b'H')) else { break };
        let length = op.length as usize;
        if op.kind == b'M' {
            if ref_index + length > reference.len() {
                return (-1, -1);
            }
            if read_index + length > bases.len() {
                die("Nucleotides for aligned read don't correspond to the CIGAR string");
            }
            for (a, b) in reference[ref_index..][..length].iter().zip(&bases[read_index..]) {
                if a.eq_ignore_ascii_case(b) {
                    run += 1;
                } else {
                    head_matches.get_or_insert(run);
                    run = 0;
                }
            }
            read_index += length;
            ref_index += length;
        } else {
            head_matches.get_or_insert(run);
            run = 0;
            match op.kind {
                b'I' => read_index += length,
                b'D' => ref_index += length,
                _ => invalid_cigar(op.kind),
            }
        }
    }

    if let Some(op) = cigar.next_if(|op| op.kind == b'S') {
        read_index += op.length as usize;
    }
    cigar.next_if(|op| op.kind == b'H');
    if cigar.next().is_some() || read_index != bases.len() {
        if ref_index >= reference.len() {
            return (-1, -1);
        }
        die("Improperly formatted CIGAR string");
    }
    (head_matches.unwrap_or(run), run)
}

/// The number of equal bases before the first difference, or `max` if there are more.
fn count_matches<'a>(a: impl Iterator<Item = &'a u8>, b: impl Iterator<Item = &'a u8>, max: usize) -> usize {
    a.zip(b).take(max).take_while(|(a, b)| a.eq_ignore_ascii_case(b)).count()
}

/// Whether both ends of the aligned part match the reference over more bases than they would at any other position within
/// `window` bp.
pub fn has_largest_end_matches(alignment: &BamAlignment, reference: &[u8], window: i32) -> bool {
    // The aligned bases without the clipped ones
    let (mut first_base, mut num_bases, mut num_ref_bases) = (0, 0, 0);
    let mut in_head = true;
    for op in &alignment.cigar {
        match op.kind {
            b'H' => {}
            b'S' => first_base += if in_head { op.length } else { 0 },
            b'M' | b'I' | b'D' => {
                in_head = false;
                num_bases += if op.kind == b'D' { 0 } else { op.length };
                num_ref_bases += if op.kind == b'I' { 0 } else { op.length };
            }
            _ => invalid_cigar(op.kind),
        }
    }
    let bases = &alignment.bases[first_base as usize..][..num_bases as usize];
    let first = alignment.position;
    let last = first + num_ref_bases - 1;

    let head_matches = |position: usize, max: usize| count_matches(bases.iter(), reference[position..].iter(), max);
    let tail_matches =
        |position: usize, max: usize| count_matches(bases.iter().rev(), reference[..=position].iter().rev(), max);
    let is_largest = |position: i32, num_matches: &dyn Fn(usize, usize) -> usize| {
        if position < 0 || position >= reference.len() as i32 {
            return true;
        }
        let start = (position - window).max(0);
        let stop = (position + window).min(reference.len() as i32 - 1);
        let own_matches = num_matches(position as usize, bases.len());
        (start..=stop).all(|other| other == position || num_matches(other as usize, own_matches) < own_matches)
    };
    is_largest(first, &head_matches) && is_largest(last, &tail_matches)
}

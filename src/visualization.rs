//! HTML rows that show the alignments of a locus.

use std::cmp::Ordering;
use std::collections::BTreeMap;
use std::fmt::Write;

use crate::alignment::Alignment;
use crate::error::die;
use crate::gcc_algorithms;
use crate::region::Region;
use crate::vcf_record::LocusRecord;

/// A column in which another read has an insertion
const NOT_APPLICABLE: u8 = b'*';

/// Draws the alignments of all samples, with the inserted bases of all reads in separate columns.
pub fn draw_alignments(record: &LocusRecord, sample_names: &[&str], region: &Region, chrom_seq: &[u8]) -> String {
    // Samples are sorted by name, and their reads by allele and position
    let mut samples: Vec<(&str, usize)> = sample_names.iter().enumerate().map(|(i, name)| (*name, i)).collect();
    samples.sort_unstable();
    let by_position = |a: &&Alignment, b: &&Alignment| (a.start, a.stop).cmp(&(b.start, b.stop)) == Ordering::Less;
    let mut rows: Vec<(&str, &Alignment)> = Vec::new();
    for (name, sample) in samples {
        let alignments = &record.alignments[sample];
        let to_reference = alignments.to_reference.iter().map(|reads| reads.iter().collect::<Vec<_>>());
        let to_haplotypes =
            alignments.to_haplotypes.iter().map(|traces| traces.iter().map(|trace| &trace.aligned).collect::<Vec<_>>());
        for mut reads in to_reference.chain(to_haplotypes) {
            gcc_algorithms::sort(&mut reads, by_position);
            rows.extend(reads.into_iter().map(|read| (name, read)));
        }
    }

    // The largest insertion before each position. The last entry is behind all reads.
    let mut insertions: BTreeMap<i32, i32> = BTreeMap::from([(i32::MAX, -1)]);
    for (_, read) in &rows {
        let mut position = read.start;
        for op in &read.cigar {
            match op.kind {
                b'I' => {
                    let length = insertions.entry(position).or_insert(0);
                    *length = op.length.max(*length);
                }
                b'S' => {}
                _ => position += op.length,
            }
        }
    }
    let insertions: Vec<(i32, i32)> = insertions.into_iter().collect();
    let first = rows.iter().map(|(_, read)| read.start).min().unwrap_or(i32::MAX);
    let last = rows.iter().map(|(_, read)| last_position(read)).max().unwrap_or(i32::MIN);

    let locus = format!("{}\t{}\t{}", region.chrom, region.start + 1, region.stop);
    let mut html = String::new();
    let reference = reference_row(first, last, &insertions, chrom_seq);
    let _ = writeln!(html, "{locus}\tALL\t<div>\t<table class=\"reftable\"> <caption>{locus}</caption> ");
    let reference_text = String::from_utf8_lossy(&reference);
    let _ = writeln!(html, "{locus}\tALL\t<tr style='font-weight: bold' class=\"reference\">0 {reference_text}</tr>");
    let mut previous_name = None;
    for (name, read) in rows {
        if previous_name != Some(name) {
            let label = format!("{name}: {}", record.genotypes.get(name).map_or("", String::as_str));
            let _ = writeln!(
                html,
                "{locus}\t{name}\t<tr> <td class=\"samplename\" style=\"text-align:left;\" colspan=\"{}\"> \
                 <font color=\"red\">{label}</font> </td> </tr>",
                label.len()
            );
            previous_name = Some(name);
        }
        let row = read_row(read, first, &insertions);
        let _ = writeln!(html, "{locus}\t{name}\t<tr>{}</tr>", highlight(&row, &reference));
    }
    let _ = writeln!(html, "{locus}\tALL\t\t</table> <br> </div>");
    html
}

/// The last position of an alignment, which is before its start if it only has insertions.
fn last_position(read: &Alignment) -> i32 {
    read.start + read.cigar.iter().filter(|op| !matches!(op.kind, b'I' | b'S')).map(|op| op.length).sum::<i32>() - 1
}

fn reference_row(first: i32, last: i32, insertions: &[(i32, i32)], chrom_seq: &[u8]) -> Vec<u8> {
    let mut row = Vec::new();
    let mut insertions = insertions.iter().peekable();
    for position in first..=last {
        if let Some(&(_, length)) = insertions.next_if(|insertion| insertion.0 == position) {
            row.resize(row.len() + length as usize, NOT_APPLICABLE);
        }
        row.push(chrom_seq[position as usize]);
    }
    row
}

/// The bases of a read, after spaces for the columns before its start.
fn read_row(read: &Alignment, first: i32, insertions: &[(i32, i32)]) -> Vec<u8> {
    // Insertions at the start of the read count as spaces as well
    let mut next_insertion = insertions.partition_point(|insertion| insertion.0 <= read.start);
    let num_inserted: i32 = insertions[..next_insertion].iter().map(|insertion| insertion.1).sum();
    let mut row = vec![b' '; (read.start - first + num_inserted) as usize];
    let mut position = read.start;
    let mut bases = read.sequence.iter().copied();
    for (i, op) in read.cigar.iter().enumerate() {
        let mut length = op.length;
        while length > 0 {
            let mut num_missing = 0;
            if position == insertions[next_insertion].0 {
                num_missing = insertions[next_insertion].1 - if op.kind == b'I' { length } else { 0 };
                next_insertion += 1;
                if op.kind != b'I' {
                    row.resize(row.len() + num_missing as usize, NOT_APPLICABLE);
                }
            }
            if op.kind == b'S' {
                bases.nth(length as usize - 1);
                break;
            }
            if op.kind == b'I' {
                row.extend(bases.by_ref().take(length as usize));
                if i + 1 < read.cigar.len() {
                    row.resize(row.len() + num_missing as usize, NOT_APPLICABLE);
                }
                break;
            }
            let num_columns = length.min(insertions[next_insertion].0 - position);
            if op.kind == b'D' {
                row.resize(row.len() + num_columns as usize, b'-');
            } else {
                row.extend(bases.by_ref().take(num_columns as usize));
            }
            position += num_columns;
            length -= num_columns;
        }
    }
    row
}

/// Encodes a row as the number of leading spaces and the columns after them. Other characters stand for mismatches and
/// inserted bases.
fn highlight(row: &[u8], reference: &[u8]) -> String {
    let num_spaces = row.iter().take_while(|&&base| base == b' ').count();
    let mut text = format!("{num_spaces} ");
    for (i, &base) in row.iter().enumerate().skip(num_spaces) {
        // An insertion at the end of a read can be behind the last base of the reference
        let ref_base = reference.get(i).copied().unwrap_or(0);
        let replacement = |characters: &[u8; 5]| {
            let index = b"ACGTN".iter().position(|&other| other == base);
            let index = index.unwrap_or_else(|| die(&format!("Invalid base for HTML creation: {}", base as char)));
            characters[index]
        };
        text.push(match (base, ref_base) {
            (NOT_APPLICABLE, _) => NOT_APPLICABLE,
            (b' ', _) => b'x',
            (_, NOT_APPLICABLE) => replacement(b"acgtn"),
            (b'-', _) => b'-',
            _ if !base.eq_ignore_ascii_case(&ref_base) => replacement(b"HIJKL"),
            _ => base,
        } as char);
    }
    text
}

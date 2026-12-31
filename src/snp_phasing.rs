//! Assigns reads to chromosome copies based on phased heterozygous SNPs near the repeat.

use std::collections::{BTreeSet, HashMap};

use crate::bam_io::BamAlignment;
use crate::base_quality::BaseQuality;
use crate::error::die;
use crate::gcc_algorithms;
use crate::genotyper::ReadPhase;
use crate::haplotype_tracker::HaplotypeTracker;
use crate::log::Log;
use crate::region::Region;
use crate::vcf_reader::VcfReader;

/// SNPs that are at most this far from the repeat are ignored
const REPEAT_PADDING: i32 = 15;

/// Log-likelihoods of a read's chromosome copy if it matches the HP tag and if it doesn't
const LOG_SAME_HAPLOTYPE: f64 = -0.01;
const LOG_OTHER_HAPLOTYPE: f64 = -1000.0;

/// A heterozygous SNP of a sample.
#[derive(Clone, Copy)]
struct Snp {
    position: i32,
    /// The bases on the first and on the second chromosome copy
    bases: [u8; 2],
}

/// The heterozygous SNPs of a sample, sorted by position.
#[derive(Default, Clone)]
pub struct SampleSnps(Vec<Snp>);

impl SampleSnps {
    fn between(&self, first: i32, last: i32) -> &[Snp] {
        let start = self.0.partition_point(|snp| snp.position < first);
        let end = self.0.partition_point(|snp| snp.position <= last);
        &self.0[start..end.max(start)]
    }
}

/// Numbers of bases at SNPs that match one of the two alleles, and that don't.
#[derive(Default, Clone, Copy)]
pub struct SnpMatches {
    pub matches: i32,
    pub mismatches: i32,
}

/// Reads the heterozygous SNPs within `margin` bp of a repeat, for each sample in the VCF. None if the VCF has no entries for
/// the chromosome.
pub fn read_snps(
    vcf: &mut VcfReader,
    region: &Region,
    margin: i32,
    tracker: Option<&HaplotypeTracker>,
    log: &mut Log,
) -> Option<HashMap<String, SampleSnps>> {
    let start = if region.start > margin { region.start - margin } else { 1 };
    let end = region.stop + margin;
    log.selective(format_args!("Building SNP tree for region {}:{start}-{end}\n", region.chrom));
    if !vcf.set_region(&region.chrom, start, Some(end)) {
        return None;
    }
    // Positions at which the genotypes of a family are incomplete or don't fit together
    let mut bad_sites = vec![BTreeSet::new(); tracker.map_or(0, |tracker| tracker.families().len())];
    let mut snps = vec![SampleSnps::default(); vcf.samples.len()];
    let mut num_snps = 0;
    while let Some(variant) = vcf.next_variant() {
        let near_repeat = region.start - REPEAT_PADDING..=region.stop + REPEAT_PADDING;
        if !variant.is_biallelic_snp() || near_repeat.contains(&variant.position) {
            continue;
        }
        if let Some(tracker) = tracker {
            for (family, bad_sites) in tracker.families().iter().zip(&mut bad_sites) {
                if !family.is_consistent(&variant) {
                    bad_sites.insert(variant.position);
                }
            }
        }
        num_snps += 1;
        for (genotype, snps) in variant.genotypes.iter().zip(&mut snps) {
            let Some(genotype) = genotype.filter(|genotype| genotype.is_phased) else { continue };
            let [a, b] = genotype.alleles;
            // Haploid genotypes have a negative number in place of the second allele
            if a != b && b >= 0 {
                let bases = [a, b].map(|allele| variant.alleles[allele as usize][0]);
                snps.0.push(Snp { position: variant.position - 1, bases });
            }
        }
    }
    log.selective(format_args!("Region contained a total of {num_snps} valid SNPs\n"));

    if let Some(tracker) = tracker {
        let (mut num_removed, mut num_kept) = (0, 0);
        for (family, mut bad_sites) in tracker.families().iter().zip(bad_sites) {
            let mismatches = tracker.inheritance_mismatches(family);
            bad_sites.extend(mismatches.iter().flatten());
            for &index in &family.vcf_indices {
                let snps = &mut snps[index].0;
                let num_before = snps.len();
                snps.retain(|snp| mismatches.is_some() && !bad_sites.contains(&(snp.position + 1)));
                num_removed += num_before - snps.len();
                num_kept += snps.len();
            }
        }
        log.selective(format_args!(
            "Removed {num_removed} out of {} individual heterozygous SNP calls due to pedigree uncertainties or \
             inconsistencies\n",
            num_removed + num_kept
        ));
    }
    for snps in &mut snps {
        gcc_algorithms::sort(&mut snps.0, |a, b| a.position < b.position);
    }
    Some(vcf.samples.iter().cloned().zip(snps).collect())
}

/// The log-likelihoods of a read and its mate for each chromosome copy, based on their bases at SNPs.
pub fn phase_by_snps(
    read: &BamAlignment,
    mate: Option<&BamAlignment>,
    snps: &SampleSnps,
    base_quality: &BaseQuality,
    counts: &mut SnpMatches,
) -> ReadPhase {
    let mut phase = (0.0, 0.0);
    for read in std::iter::once(read).chain(mate) {
        let snps = snps.between(read.position, read.end_position - 1);
        for (snp, observed) in snps.iter().zip(bases_at_snps(read, snps)) {
            let Some((base, quality)) = observed else { continue };
            let log_prob = |snp_base: u8| {
                if base == snp_base {
                    base_quality.log_prob_correct(quality)
                } else {
                    base_quality.log_prob_error(quality)
                }
            };
            phase.0 += log_prob(snp.bases[0]);
            phase.1 += log_prob(snp.bases[1]);
            if snp.bases.contains(&base) {
                counts.matches += 1;
            } else {
                counts.mismatches += 1;
            }
        }
    }
    phase
}

/// The base and the quality of a read at each of the given SNPs, which its alignment has to cover. None for deleted bases.
fn bases_at_snps(read: &BamAlignment, snps: &[Snp]) -> Vec<Option<(u8, u8)>> {
    let mut observed = Vec::with_capacity(snps.len());
    let (mut position, mut index) = (read.position, 0);
    for op in &read.cigar {
        match op.kind {
            b'M' | b'D' => {
                while let Some(snp) = snps.get(observed.len()).filter(|snp| snp.position < position + op.length) {
                    let base = index + (snp.position - position) as usize;
                    observed.push((op.kind != b'D').then(|| (read.bases[base], read.qualities[base])));
                }
                position += op.length;
                index += if op.kind == b'D' { 0 } else { op.length as usize };
            }
            b'I' | b'S' => index += op.length as usize,
            b'H' => {}
            _ => die("Invalid CIGAR option encountered"),
        }
    }
    assert_eq!(observed.len(), snps.len());
    observed
}

/// The chromosome copy (1 or 2) in the HP tag of a read.
fn haplotype_tag(read: &BamAlignment) -> Option<i64> {
    let haplotype = read.record.int_tag(b"HP")?;
    assert!(haplotype == 1 || haplotype == 2);
    Some(haplotype)
}

/// The log-likelihoods of a read for each chromosome copy, based on the HP tags of the read and its mate. None if they don't
/// have the same tag.
pub fn phase_by_tag(read: &BamAlignment, mate: Option<&BamAlignment>) -> Option<ReadPhase> {
    let haplotype = haplotype_tag(read)?;
    if mate.is_some_and(|mate| haplotype_tag(mate) != Some(haplotype)) {
        return None;
    }
    let is_first = haplotype == 1;
    Some(if is_first { (LOG_SAME_HAPLOTYPE, LOG_OTHER_HAPLOTYPE) } else { (LOG_OTHER_HAPLOTYPE, LOG_SAME_HAPLOTYPE) })
}

//! Checks which chromosome copies children inherited, based on the phased SNPs around a repeat.

use std::collections::{BTreeSet, VecDeque};

use crate::error::die;
use crate::pedigree::NuclearFamily;
use crate::vcf_reader::{Variant, VcfReader};

/// SNPs up to this far from the repeat are used
const WINDOW_SIZE: i32 = 500000;
/// A child inherited a chromosome copy if at most this many SNPs differ from it, and all other pairs of copies of the child and
/// this parent differ at at least `MIN_OTHER_DISTANCE` SNPs
const MAX_BEST_DISTANCE: usize = 10;
const MIN_OTHER_DISTANCE: usize = 100;

/// A family whose members are all in the VCF.
pub struct TrackedFamily {
    /// The members' indices in the VCF: mother, father and children
    pub vcf_indices: Vec<usize>,
    /// For each member and each SNP in the window, whether each of the two chromosome copies has the first alternate allele.
    /// If the family's genotypes at a SNP are incomplete or impossible, all values are false.
    alleles: Vec<VecDeque<[bool; 2]>>,
}

impl TrackedFamily {
    /// Whether all genotypes are known and each child has one allele of each parent.
    pub fn is_consistent(&self, variant: &Variant) -> bool {
        let genotypes = self.vcf_indices.iter().map(|&index| variant.genotypes[index].map(|genotype| genotype.alleles));
        let Some(genotypes) = genotypes.collect::<Option<Vec<[i32; 2]>>>() else { return false };
        let (mother, father) = (genotypes[0], genotypes[1]);
        genotypes[2..]
            .iter()
            .all(|[a, b]| mother.contains(a) && father.contains(b) || father.contains(a) && mother.contains(b))
    }
}

pub struct HaplotypeTracker {
    vcf: VcfReader,
    families: Vec<TrackedFamily>,
    chrom: String,
    /// The start and the end of the current window
    window: (i32, i32),
    /// The positions of the SNPs that were read and are not before the window
    positions: VecDeque<i32>,
}

impl HaplotypeTracker {
    pub fn new(families: &[NuclearFamily], vcf_path: &str) -> Self {
        let vcf = VcfReader::new(vcf_path);
        let sample_indices = vcf.sample_indices();
        let families = families
            .iter()
            .filter_map(|family| {
                let vcf_indices: Option<Vec<usize>> =
                    family.members().map(|name| sample_indices.get(&name[..]).copied()).collect();
                let vcf_indices = vcf_indices?;
                let alleles = vec![VecDeque::new(); vcf_indices.len()];
                Some(TrackedFamily { vcf_indices, alleles })
            })
            .collect();
        HaplotypeTracker { vcf, families, chrom: String::new(), window: (0, 0), positions: VecDeque::new() }
    }

    pub fn families(&self) -> &[TrackedFamily] {
        &self.families
    }

    /// Moves the window to a repeat. The repeats of a chromosome have to be in the order of their positions.
    pub fn advance(&mut self, chrom: &str, position: i32) {
        let (start, end) = ((position - WINDOW_SIZE).max(0), position + WINDOW_SIZE);
        let is_new_chrom = chrom != self.chrom;
        if !is_new_chrom && start < self.window.0 {
            die("Haplotype tracker's advance() function can only consecutively process regions sorted by position");
        }
        if is_new_chrom || start > self.window.1 {
            self.chrom = chrom.to_string();
            self.positions.clear();
            self.families.iter_mut().flat_map(|family| &mut family.alleles).for_each(VecDeque::clear);
            if !self.vcf.set_region(chrom, start, None) {
                die(&format!(
                    "Failed to set the region to chromosome {chrom} in the SNP VCF. Please check the SNP VCF and rerun the \
                     analysis"
                ));
            }
        }
        self.window = (start, end);

        while self.positions.back().is_none_or(|&last| last < end) {
            let Some(variant) = self.vcf.next_variant() else { break };
            self.positions.push_back(variant.position);
            for family in &mut self.families {
                let is_consistent = family.is_consistent(&variant);
                for (&index, alleles) in family.vcf_indices.iter().zip(&mut family.alleles) {
                    let genotype = variant.genotypes[index].filter(|_| is_consistent);
                    alleles
                        .push_back(genotype.map_or([false; 2], |genotype| genotype.alleles.map(|allele| allele == 1)));
                }
            }
        }
        while self.positions.front().is_some_and(|&first| first < start) {
            self.positions.pop_front();
            for alleles in self.families.iter_mut().flat_map(|family| &mut family.alleles) {
                alleles.pop_front();
            }
        }
    }

    /// The positions of SNPs at which a child differs from the chromosome copies that it inherited. None if it's unclear which
    /// ones a child inherited.
    pub fn inheritance_mismatches(&self, family: &TrackedFamily) -> Option<BTreeSet<i32>> {
        let mut mismatches = BTreeSet::new();
        let (mother, father) = (&family.alleles[0], &family.alleles[1]);
        for child in &family.alleles[2..] {
            let from_mother = inherited_copy(child, mother)?;
            let from_father = inherited_copy(child, father)?;
            if from_mother.0 == from_father.0 {
                return None;
            }
            for (parent, copies) in [(mother, from_mother), (father, from_father)] {
                let alleles = child.iter().zip(parent).zip(&self.positions);
                mismatches
                    .extend(alleles.filter(|((a, b), _)| a[copies.0] != b[copies.1]).map(|(_, position)| position));
            }
        }
        Some(mismatches)
    }
}

/// The chromosome copy of a child that comes from a parent, and the parent's copy that it is identical to.
fn inherited_copy(child: &VecDeque<[bool; 2]>, parent: &VecDeque<[bool; 2]>) -> Option<(usize, usize)> {
    let mut distances = [(0, 0), (0, 1), (1, 0), (1, 1)].map(|copies: (usize, usize)| {
        let distance = child.iter().zip(parent).filter(|(a, b)| a[copies.0] != b[copies.1]).count();
        (distance, copies)
    });
    distances.sort_by_key(|&(distance, _)| distance);
    (distances[0].0 <= MAX_BEST_DISTANCE && distances[1].0 >= MIN_OTHER_DISTANCE).then_some(distances[0].1)
}

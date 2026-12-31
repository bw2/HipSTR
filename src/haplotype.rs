//! Candidate haplotypes of a locus: combinations of alleles of the repeat and of the sequences next to it.

use std::cell::OnceCell;
use std::fmt::Write;
use std::rc::Rc;

use crate::needleman_wunsch;
use crate::stutter_model::StutterModel;

/// The largest number of repeat units that PCR can add or remove
pub const MAX_STUTTER_UNITS: usize = 6;

/// One of the sequences of a haplotype block.
pub struct Allele {
    pub sequence: Vec<u8>,
    /// The index of each base in the alphabet of the haplotypes
    pub codes: Vec<u8>,
    /// For each base, how many equal bases precede it directly
    left_runs: Vec<usize>,
    /// For each base, how many equal bases follow it directly
    right_runs: Vec<usize>,
    /// For 1, 2, ... repeat units: the length of the longest stretch that ends at each base and equals the sequence that
    /// many units before it. Empty if the block isn't a repeat.
    pub upstream_matches: Vec<Vec<usize>>,
}

impl Allele {
    fn new(sequence: Vec<u8>, repeat: Option<&RepeatInfo>) -> Self {
        let length = sequence.len();
        let (mut left_runs, mut right_runs) = (vec![0; length], vec![0; length]);
        let mut run = 0;
        for i in 1..length {
            run = if sequence[i - 1] == sequence[i] { run + 1 } else { 0 };
            left_runs[i] = run;
        }
        // HipSTR doesn't reset the counter here. If the sequence ends with equal bases, the counts for them are too high.
        for i in (0..length.saturating_sub(1)).rev() {
            run = if sequence[i + 1] == sequence[i] { run + 1 } else { 0 };
            right_runs[i] = run;
        }
        let upstream_matches = repeat.map_or_else(Vec::new, |repeat| {
            let period = repeat.stutter_model.period as usize;
            // Insertions need the matches for one unit even if the allele is too short to lose one
            let max_units = (length / period).clamp(1, MAX_STUTTER_UNITS);
            (1..=max_units).map(|units| count_upstream_matches(&sequence, units * period)).collect()
        });
        Allele { sequence, codes: Vec::new(), left_runs, right_runs, upstream_matches }
    }
}

fn count_upstream_matches(sequence: &[u8], distance: usize) -> Vec<usize> {
    let mut matches = vec![0; sequence.len()];
    for i in distance..sequence.len() {
        matches[i] = if sequence[i - distance] == sequence[i] { 1 + matches[i - 1] } else { 0 };
    }
    matches
}

#[derive(Clone)]
pub struct RepeatInfo {
    pub stutter_model: Rc<StutterModel>,
    /// Which of several equally good positions of a stutter artifact is chosen. Reversed blocks have the opposite value, so
    /// that both choose the same one.
    pub left_align: bool,
}

/// A part of the haplotypes with its possible sequences. The first one is from the reference genome.
pub struct HapBlock {
    pub start: i32,
    /// The first position after the block
    pub end: i32,
    pub alleles: Vec<Allele>,
    /// Only for the block with the repeat
    pub repeat: Option<RepeatInfo>,
}

impl HapBlock {
    pub fn new(start: i32, end: i32, sequences: impl IntoIterator<Item = Vec<u8>>, repeat: Option<RepeatInfo>) -> Self {
        let alleles = sequences.into_iter().map(|sequence| Allele::new(sequence, repeat.as_ref())).collect();
        HapBlock { start, end, alleles, repeat }
    }

    pub fn reference(&self) -> &[u8] {
        &self.alleles[0].sequence
    }

    pub fn contains(&self, sequence: &[u8]) -> bool {
        self.alleles.iter().any(|allele| allele.sequence == sequence)
    }

    /// The block without some of its alleles and with additional ones.
    pub fn with_changes(&self, removed: &[usize], added: &[Vec<u8>]) -> Self {
        assert!(!removed.contains(&0));
        let kept = (0..self.alleles.len()).filter(|i| !removed.contains(i)).map(|i| self.alleles[i].sequence.clone());
        HapBlock::new(self.start, self.end, kept.chain(added.iter().cloned()), self.repeat.clone())
    }

    fn reversed(&self) -> Self {
        let sequences = self.alleles.iter().map(|allele| allele.sequence.iter().rev().copied().collect());
        let repeat = self.repeat.clone().map(|repeat| RepeatInfo { left_align: !repeat.left_align, ..repeat });
        HapBlock::new(self.start, self.end, sequences, repeat)
    }

    fn max_length(&self) -> usize {
        self.alleles.iter().map(|allele| allele.sequence.len()).max().unwrap_or(0)
    }
}

/// The index of the block with the repeat. The other two blocks are the sequences to its left and right.
pub const REPEAT_BLOCK: usize = 1;
pub const NUM_BLOCKS: usize = 3;

/// All combinations of the alleles of three blocks. Consecutive combinations differ in one block.
pub struct Haplotypes {
    pub blocks: [HapBlock; NUM_BLOCKS],
    /// Whether the sequences are reversed. Combinations with the same index have the same alleles in both directions.
    pub is_reversed: bool,
    pub num_combinations: usize,
    /// All bases that occur in the alleles
    pub alphabet: Vec<u8>,
    /// For each combination, the alignment to the reference haplotype as a string of M, I and D
    alignments: Vec<OnceCell<Vec<u8>>>,
}

impl Haplotypes {
    pub fn new(mut blocks: [HapBlock; NUM_BLOCKS]) -> Self {
        let num_combinations = blocks.iter().map(|block| block.alleles.len()).product();
        let mut is_used = [false; 256];
        blocks
            .iter()
            .flat_map(|block| &block.alleles)
            .flat_map(|allele| &allele.sequence)
            .for_each(|&base| is_used[base as usize] = true);
        let alphabet: Vec<u8> = (0..=255).filter(|&base| is_used[base as usize]).collect();
        for allele in blocks.iter_mut().flat_map(|block| &mut block.alleles) {
            let code_of = |base: &u8| alphabet.iter().position(|other| other == base).unwrap() as u8;
            allele.codes = allele.sequence.iter().map(code_of).collect();
        }
        let alignments = vec![OnceCell::new(); num_combinations];
        Haplotypes { blocks, is_reversed: false, num_combinations, alphabet, alignments }
    }

    pub fn reversed(&self) -> Self {
        let [left, repeat, right] = &self.blocks;
        let blocks = [right.reversed(), repeat.reversed(), left.reversed()];
        Haplotypes { is_reversed: true, ..Haplotypes::new(blocks) }
    }

    pub fn max_length(&self) -> usize {
        self.blocks.iter().map(HapBlock::max_length).sum()
    }

    pub fn first(&self) -> Combination {
        Combination { index: 0, alleles: [0; NUM_BLOCKS], is_ascending: [true; NUM_BLOCKS], changed_block: None }
    }

    pub fn combination(&self, index: usize) -> Combination {
        self.combinations().nth(index).expect("invalid haplotype index")
    }

    /// Iterates over all combinations.
    pub fn combinations(&self) -> impl Iterator<Item = Combination> + '_ {
        std::iter::successors(Some(self.first()), |combination| self.next(combination))
    }

    fn next(&self, combination: &Combination) -> Option<Combination> {
        let mut next = combination.clone();
        next.index += 1;
        if next.index == self.num_combinations {
            return None;
        }
        // Counts like an odometer in which the leftmost block of the genome turns fastest
        let mut remaining = next.index;
        let mut block = if self.is_reversed { NUM_BLOCKS - 1 } else { 0 };
        while remaining % self.blocks[block].alleles.len() == 0 {
            remaining /= self.blocks[block].alleles.len();
            block = if self.is_reversed { block - 1 } else { block + 1 };
        }
        // Each block goes back and forth through its alleles, so that only one block changes
        let allele = &mut next.alleles[block];
        *allele = if next.is_ascending[block] { *allele + 1 } else { *allele - 1 };
        if *allele == 0 || *allele + 1 == self.blocks[block].alleles.len() {
            next.is_ascending[block] = !next.is_ascending[block];
        }
        next.changed_block = Some(block);
        Some(next)
    }

    pub fn allele(&self, combination: &Combination, block: usize) -> &Allele {
        &self.blocks[block].alleles[combination.alleles[block]]
    }

    pub fn length(&self, combination: &Combination) -> usize {
        (0..NUM_BLOCKS).map(|block| self.allele(combination, block).sequence.len()).sum()
    }

    /// The sequence of the allele in each block.
    pub fn allele_sequences(&self, combination: &Combination) -> [Vec<u8>; NUM_BLOCKS] {
        std::array::from_fn(|block| self.allele(combination, block).sequence.clone())
    }

    pub fn sequence(&self, combination: &Combination) -> Vec<u8> {
        (0..NUM_BLOCKS).flat_map(|block| self.allele(combination, block).sequence.iter().copied()).collect()
    }

    /// The block and the position within it of a position in a haplotype.
    pub fn locate(&self, combination: &Combination, mut position: usize) -> (usize, usize) {
        for block in 0..NUM_BLOCKS {
            let length = self.allele(combination, block).sequence.len();
            if position < length {
                return (block, position);
            }
            position -= length;
        }
        panic!("position outside of the haplotype");
    }

    /// The length of the run of equal bases around a position.
    pub fn homopolymer_length(&self, combination: &Combination, block: usize, position: usize) -> usize {
        let allele = self.allele(combination, block);
        let base = allele.sequence[position];
        let (mut left, mut right) = (allele.left_runs[position], allele.right_runs[position]);
        if position == left {
            let previous =
                (0..block).rev().map(|i| self.allele(combination, i)).find(|allele| !allele.sequence.is_empty());
            if let Some(previous) = previous.filter(|allele| allele.sequence.last() == Some(&base)) {
                left += 1 + previous.left_runs[previous.sequence.len() - 1];
            }
        }
        if position + right + 1 == allele.sequence.len() {
            for next in (block + 1..NUM_BLOCKS).map(|i| self.allele(combination, i)) {
                if next.sequence.is_empty() {
                    continue;
                }
                if next.sequence[0] != base {
                    break;
                }
                right += 1 + next.right_runs[0];
                if next.right_runs[0] != next.sequence.len() {
                    break;
                }
            }
        }
        left + right + 1
    }

    /// The alignment of a combination to the reference haplotype as a string of M, I and D.
    pub fn alignment_to_reference(&self, combination: &Combination) -> &[u8] {
        assert!(!self.is_reversed);
        self.alignments[combination.index].get_or_init(|| {
            // The first combination is the reference haplotype itself
            if combination.index == 0 {
                return vec![b'M'; self.length(combination)];
            }
            let mut pair = needleman_wunsch::align(&self.sequence(&self.first()), &self.sequence(combination), true);
            self.move_indels_to_repeat(&mut pair.reference, &mut pair.read);
            let operation = |(reference, alternate): (&u8, &u8)| match (reference, alternate) {
                (b'-', _) => b'I',
                (_, b'-') => b'D',
                _ => b'M',
            };
            pair.reference.iter().zip(&pair.read).map(operation).collect()
        })
    }

    /// Moves indels that start to the left of the repeat to the right, as far as that doesn't change the alignment, until they
    /// are in the repeat or directly before it.
    fn move_indels_to_repeat(&self, reference: &mut [u8], alternate: &mut [u8]) {
        let repeat_start = self.blocks[REPEAT_BLOCK].start;
        let mut position = self.blocks[0].start;
        let mut column = 0;
        while column < alternate.len() {
            let is_deletion = alternate[column] == b'-';
            if position < repeat_start && (is_deletion || reference[column] == b'-') {
                let (gapped, other) =
                    if is_deletion { (&mut *alternate, &*reference) } else { (&mut *reference, &*alternate) };
                let gap_length = gapped[column..].iter().take_while(|&&base| base == b'-').count();
                let mut gap_end = column + gap_length;
                while gap_end < gapped.len() && position < repeat_start && other[gap_end - gap_length] == other[gap_end]
                {
                    gapped[gap_end - gap_length] = gapped[gap_end];
                    gapped[gap_end] = b'-';
                    gap_end += 1;
                    position += 1;
                }
                column = gap_end;
                position += if is_deletion { gap_length as i32 } else { 0 };
            } else {
                position += (reference[column] != b'-') as i32;
                column += 1;
            }
        }
    }

    /// Lists the alleles of each block in a column. Long sequences are abbreviated.
    pub fn table(&self) -> String {
        let mut table = String::new();
        for row in 0..self.blocks.iter().map(|block| block.alleles.len()).max().unwrap_or(0) {
            table.push('\t');
            for block in &self.blocks {
                let limit = if block.alleles.len() == 1 { 30 } else { 100 };
                let mut num_chars = 0;
                if let Some(allele) = block.alleles.get(row) {
                    let sequence = String::from_utf8_lossy(&allele.sequence);
                    num_chars = sequence.len().min(limit);
                    if sequence.len() > limit {
                        let head = limit / 2;
                        let tail = limit - head - 3;
                        let _ = write!(table, "{}...{}", &sequence[..head], &sequence[sequence.len() - tail..]);
                    } else {
                        table.push_str(&sequence);
                    }
                }
                let width = block.max_length().min(limit) + 1;
                table.extend(std::iter::repeat_n(' ', width - num_chars));
            }
            table.push('\n');
        }
        table
    }
}

/// A haplotype: one allele for each block.
#[derive(Clone)]
pub struct Combination {
    pub index: usize,
    pub alleles: [usize; NUM_BLOCKS],
    is_ascending: [bool; NUM_BLOCKS],
    /// The only block that differs from the previous combination
    pub changed_block: Option<usize>,
}

#[cfg(test)]
mod tests {
    use super::*;

    fn block(sequences: &[&str]) -> HapBlock {
        HapBlock::new(0, sequences[0].len() as i32, sequences.iter().map(|sequence| sequence.as_bytes().to_vec()), None)
    }

    #[test]
    fn consecutive_combinations_differ_in_one_block() {
        let haplotypes = Haplotypes::new([block(&["A", "C"]), block(&["G", "GG", "GGG"]), block(&["T", "A"])]);
        let forward: Vec<Combination> = haplotypes.combinations().collect();
        let reversed: Vec<Combination> = haplotypes.reversed().combinations().collect();
        assert_eq!((forward.len(), reversed.len()), (12, 12));
        let order: Vec<[usize; 3]> = forward.iter().take(7).map(|combination| combination.alleles).collect();
        assert_eq!(order, [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 2, 0], [1, 2, 0], [1, 2, 1]]);
        for (a, b) in forward.iter().zip(&reversed) {
            assert_eq!(a.alleles, [b.alleles[2], b.alleles[1], b.alleles[0]]);
            assert_eq!(a.changed_block, b.changed_block.map(|block| 2 - block));
            assert_eq!(haplotypes.combination(a.index).alleles, a.alleles);
        }
    }

    #[test]
    fn homopolymers_can_cross_block_boundaries() {
        let haplotypes = Haplotypes::new([block(&["GATTC"]), block(&["CGT", ""]), block(&["TACC"])]);
        let first = haplotypes.first();
        assert_eq!(haplotypes.homopolymer_length(&first, 0, 0), 1);
        assert_eq!(haplotypes.homopolymer_length(&first, 0, 2), 2);
        assert_eq!(haplotypes.homopolymer_length(&first, 0, 4), 2);
        assert_eq!(haplotypes.homopolymer_length(&first, 1, 0), 2);
        assert_eq!(haplotypes.homopolymer_length(&first, 2, 0), 2);
        assert_eq!(haplotypes.homopolymer_length(&haplotypes.combination(1), 2, 0), 1);
        // The last two bases are equal, which makes HipSTR count one more
        assert_eq!(haplotypes.homopolymer_length(&first, 2, 2), 3);
    }

    #[test]
    fn long_sequences_are_abbreviated_in_the_table() {
        let flank = "ACGT".repeat(10);
        let haplotypes = Haplotypes::new([block(&[&flank]), block(&["GG", "GGGG"]), block(&["T"])]);
        assert_eq!(
            haplotypes.table(),
            "\tACGTACGTACGTACG...ACGTACGTACGT GG   T \n\t                               GGGG   \n"
        );
    }
}

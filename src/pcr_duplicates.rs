//! Removal of PCR duplicates.

use std::rc::Rc;

use crate::bam_io::{pair_name, BamAlignment};
use crate::base_quality::BaseQuality;
use crate::gcc_algorithms;

/// The reads of a sample. The mate of `paired[i]` is `mates[i]`.
#[derive(Default)]
pub struct SampleReads {
    pub paired: Vec<Rc<BamAlignment>>,
    pub mates: Vec<Rc<BamAlignment>>,
    pub unpaired: Vec<Rc<BamAlignment>>,
}

struct ReadPair<'a> {
    library: &'a str,
    /// The start positions of both mates in ascending order. The first is -1 if there is no mate.
    starts: (i32, i32),
    name: Vec<u8>,
    read: Rc<BamAlignment>,
    mate: Option<Rc<BamAlignment>>,
}

impl<'a> ReadPair<'a> {
    fn new(read: Rc<BamAlignment>, mate: Option<Rc<BamAlignment>>, library: &'a str) -> Self {
        let name = read.record.name().to_vec();
        let starts = match &mate {
            Some(mate) => (read.position.min(mate.position), read.position.max(mate.position)),
            None => (-1, read.position),
        };
        ReadPair { library, starts, name, read, mate }
    }

    fn is_duplicate_of(&self, other: &ReadPair) -> bool {
        self.library == other.library && self.starts == other.starts
    }

    fn sort_key(&self) -> (&str, (i32, i32), &[u8]) {
        (self.library, self.starts, &self.name)
    }
}

/// Keeps the read with the best qualities from each set of duplicates. Returns the number of removed reads.
pub fn remove_pcr_duplicates<'a>(
    base_quality: &BaseQuality,
    samples: &mut [SampleReads],
    library_of: impl Fn(&BamAlignment) -> &'a str,
) -> i32 {
    let mut num_duplicates = 0;
    for sample in samples {
        let SampleReads { paired, mates, unpaired } = std::mem::take(sample);
        let mut pairs: Vec<ReadPair> = Vec::with_capacity(paired.len() + unpaired.len());
        for (read, mate) in paired.into_iter().zip(mates) {
            let library = library_of(&read);
            pairs.push(ReadPair::new(read, Some(mate), library));
        }
        for read in unpaired {
            let library = library_of(&read);
            pairs.push(ReadPair::new(read, None, library));
        }
        gcc_algorithms::sort(&mut pairs, |a, b| a.sort_key() < b.sort_key());
        let total_quality = |pair: &ReadPair| base_quality.sum_log_prob_correct(&pair.read.qualities);

        // If both mates overlap the repeat, the pair is included twice, in both orders. The two look like duplicates of each
        // other. This flag tells that both should be kept.
        let mut include_reversed = false;
        let mut best = 0;
        for i in 1..=pairs.len() {
            if i < pairs.len() && pairs[i].is_duplicate_of(&pairs[best]) {
                num_duplicates += 1;
                if total_quality(&pairs[i]) > total_quality(&pairs[best]) {
                    best = i;
                    include_reversed = pair_name(&pairs[i].name) == pair_name(&pairs[i - 1].name);
                } else if i == best + 1 {
                    include_reversed |= pair_name(&pairs[best].name) == pair_name(&pairs[i].name);
                }
                continue;
            }
            let Some(pair) = pairs.get(best) else { break };
            if let Some(mate) = &pair.mate {
                sample.paired.push(pair.read.clone());
                sample.mates.push(mate.clone());
                if include_reversed {
                    num_duplicates -= 1;
                    sample.paired.push(mate.clone());
                    sample.mates.push(pair.read.clone());
                }
            } else {
                sample.unpaired.push(pair.read.clone());
            }
            best = i;
            include_reversed = false;
        }
    }
    num_duplicates
}

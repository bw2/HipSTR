//! Log-likelihoods of base quality scores.

use crate::math::{ln, pow};

/// Quality characters range from '!' to 'J' (Illumina 1.8, Phred+33). Others are treated as the nearest of the two.
const MIN_BASE_QUALITY: i8 = b'!' as i8;
const MAX_BASE_QUALITY: i8 = b'J' as i8;

/// Log-likelihoods for each quality character.
pub struct BaseQuality {
    log_correct: [f64; 256],
    log_error: [f64; 256],
}

impl BaseQuality {
    pub fn new() -> Self {
        let mut table = BaseQuality { log_correct: [0.0; 256], log_error: [0.0; 256] };
        for byte in 0..=255_u8 {
            // Characters are signed, so those above 127 count as lower than '!'
            let score = (byte as i8).clamp(MIN_BASE_QUALITY, MAX_BASE_QUALITY) - MIN_BASE_QUALITY;
            let (log_correct, log_error) = if score == 0 {
                (-100000.0, -ln(3.0))
            } else {
                let error = pow(10.0, score as f64 / -10.0);
                (ln(1.0 - error), ln(error / 3.0))
            };
            table.log_correct[byte as usize] = log_correct;
            table.log_error[byte as usize] = log_error;
        }
        table
    }

    /// The log-likelihood that a base with this quality should match one particular other base.
    #[inline]
    pub fn log_prob_error(&self, quality: u8) -> f64 {
        self.log_error[quality as usize]
    }

    /// The log-likelihood that a base with this quality was observed without error.
    #[inline]
    pub fn log_prob_correct(&self, quality: u8) -> f64 {
        self.log_correct[quality as usize]
    }

    pub fn sum_log_prob_correct(&self, qualities: &[u8]) -> f64 {
        qualities.iter().fold(0.0, |sum, &quality| sum + self.log_prob_correct(quality))
    }
}

/// The median quality at each position of sequences with the same length.
pub fn median_base_qualities(qualities: &[&[u8]]) -> Vec<u8> {
    assert!(qualities.iter().all(|other| other.len() == qualities[0].len()));
    let mut column = Vec::with_capacity(qualities.len());
    (0..qualities[0].len())
        .map(|i| {
            column.clear();
            column.extend(qualities.iter().map(|read| read[i] as i8));
            column.sort_unstable();
            column[column.len() / 2] as u8
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn qualities_out_of_range_count_as_the_nearest_valid_one() {
        let table = BaseQuality::new();
        assert_eq!(table.log_prob_correct(b' '), -100000.0);
        assert_eq!(table.log_prob_correct(200), -100000.0);
        assert_eq!(table.log_prob_correct(b'~'), table.log_prob_correct(b'J'));
        assert!((table.log_prob_correct(b'5') - (1.0_f64 - 0.01).ln()).abs() < 1e-15);
        assert!((table.log_prob_error(b'5') - (0.01_f64 / 3.0).ln()).abs() < 1e-15);
    }

    #[test]
    fn median_takes_the_upper_of_two_middle_values() {
        assert_eq!(median_base_qualities(&[b"AF", b"CE"]), b"CF");
        assert_eq!(median_base_qualities(&[b"A", b"C", b"B"]), b"B");
    }
}

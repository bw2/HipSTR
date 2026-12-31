//! Log-space arithmetic, including the fast single-precision approximations of exp and log by Paul Mineiro.
//!
//! The results have to have the same bits as those of the C++ program. The order and the precision of every operation
//! therefore matter, and log, exp, pow and log10 come from the system's C library, like in the C++ program.

// All constants have the same digits as in the C++ program
#![allow(clippy::approx_constant, clippy::excessive_precision)]

use std::sync::LazyLock;

mod libm {
    extern "C" {
        pub fn log(x: f64) -> f64;
        pub fn exp(x: f64) -> f64;
        pub fn pow(x: f64, y: f64) -> f64;
        pub fn log10(x: f64) -> f64;
    }
}

/// The C library's natural logarithm.
#[inline]
pub fn ln(x: f64) -> f64 {
    // SAFETY: log has no preconditions and no side effects besides errno
    unsafe { libm::log(x) }
}

/// The C library's exponential function.
#[inline]
pub fn exp(x: f64) -> f64 {
    // SAFETY: exp has no preconditions and no side effects besides errno
    unsafe { libm::exp(x) }
}

/// The C library's power function.
#[inline]
pub fn pow(x: f64, y: f64) -> f64 {
    // SAFETY: pow has no preconditions and no side effects besides errno
    unsafe { libm::pow(x, y) }
}

/// The C library's base 10 logarithm.
#[inline]
pub fn log10(x: f64) -> f64 {
    // SAFETY: log10 has no preconditions and no side effects besides errno
    unsafe { libm::log10(x) }
}

/// log(0.5), correctly rounded, as a C++ compiler computes it.
pub const LOG_ONE_HALF: f64 = -std::f64::consts::LN_2;
pub const TOLERANCE: f64 = 1e-10;
pub const LOG_E_BASE_10: f64 = 0.4342944819;
/// log(0.001), correctly rounded. Sums of exponentials ignore terms below 1/1000 of the largest one.
pub const LOG_THRESH: f64 = -6.907755278982137;

/// `std::max`, which returns the first argument if neither is larger.
#[inline]
pub fn cxx_max<T: PartialOrd>(a: T, b: T) -> T {
    if a < b {
        b
    } else {
        a
    }
}

/// `std::min`, which returns the first argument if neither is smaller.
#[inline]
pub fn cxx_min<T: PartialOrd>(a: T, b: T) -> T {
    if b < a {
        b
    } else {
        a
    }
}

/// `*std::max_element` of a non-empty slice.
#[inline]
pub fn max_element(values: &[f64]) -> f64 {
    values[1..].iter().fold(values[0], |max, &value| cxx_max(max, value))
}

/// Converts a double to an int like x86-64 does: values that don't fit become the smallest int.
#[inline]
pub fn f64_to_int(x: f64) -> i32 {
    if x > -2147483649.0 && x < 2147483648.0 {
        x as i32
    } else {
        i32::MIN
    }
}

static INT_LOGS: LazyLock<[f64; 10000]> = LazyLock::new(|| {
    let mut logs = [-1000.0; 10000];
    for (i, log) in logs.iter_mut().enumerate().skip(1) {
        *log = ln(i as f64);
    }
    logs
});

/// The logarithm of a positive integer, or -1000 for 0. HipSTR only has the table, and reads unrelated memory for the length of
/// a repeat of 10 kb or more.
#[inline]
pub fn int_log(value: i32) -> f64 {
    INT_LOGS.get(value as usize).copied().unwrap_or_else(|| ln(value as f64))
}

pub fn sum(values: &[f64]) -> f64 {
    values.iter().fold(0.0, |total, value| total + value)
}

pub fn log_sum_exp(log_values: &[f64]) -> f64 {
    let max = max_element(log_values);
    max + ln(log_values.iter().fold(0.0, |total, value| total + exp(value - max)))
}

pub fn log_sum_exp2(log_v1: f64, log_v2: f64) -> f64 {
    if log_v1 > log_v2 {
        log_v1 + ln(1.0 + exp(log_v2 - log_v1))
    } else {
        log_v2 + ln(1.0 + exp(log_v1 - log_v2))
    }
}

pub fn log_sum_exp3(log_v1: f64, log_v2: f64, log_v3: f64) -> f64 {
    let max = cxx_max(cxx_max(log_v1, log_v2), log_v3);
    max + ln(exp(log_v1 - max) + exp(log_v2 - max) + exp(log_v3 - max))
}

/// A log-sum-exp whose terms arrive one at a time.
#[derive(Clone, Copy)]
pub struct StreamingLogSumExp {
    max: f64,
    total: f64,
}

impl StreamingLogSumExp {
    pub fn new() -> Self {
        StreamingLogSumExp { max: -f64::MAX / 2.0, total: 0.0 }
    }

    pub fn add(&mut self, log_value: f64) {
        if log_value <= self.max {
            self.total += exp(log_value - self.max);
        } else {
            self.total *= exp(self.max - log_value);
            self.total += 1.0;
            self.max = log_value;
        }
    }

    pub fn finish(&self) -> f64 {
        self.max + ln(self.total)
    }
}

#[inline]
fn fastexp(x: f32) -> f32 {
    let p = 1.442695040_f32 * x;
    let offset = if p < 0.0 { 1.0_f32 } else { 0.0 };
    let clipped = if p < -126.0 { -126.0_f32 } else { p };
    let z = clipped - (clipped as i32) as f32 + offset;
    f32::from_bits(
        ((1 << 23) as f32 * (clipped + 121.2740575_f32 + 27.7280233_f32 / (4.84252568_f32 - z) - 1.49012907_f32 * z))
            as u32,
    )
}

#[inline]
fn fastlog(x: f32) -> f32 {
    let bits = x.to_bits();
    let mantissa = f32::from_bits((bits & 0x007F_FFFF) | 0x3f00_0000);
    let y = bits as f32 * 1.1920928955078125e-7_f32;
    0.69314718_f32
        * (y - 124.22551499_f32 - 1.498030302_f32 * mantissa - 1.72587999_f32 / (0.3520887068_f32 + mantissa))
}

#[inline]
fn fasterexp(x: f32) -> f32 {
    let p = 1.442695040_f32 * x;
    let clipped = if p < -126.0 { -126.0_f32 } else { p };
    f32::from_bits(((1 << 23) as f32 * (clipped + 126.94269504_f32)) as u32)
}

#[inline]
fn fasterlog(x: f32) -> f32 {
    x.to_bits() as f32 * 8.2629582881927490e-8_f32 - 87.989971088_f32
}

#[inline]
pub fn fast_log_sum_exp2(log_v1: f64, log_v2: f64) -> f64 {
    let (max, diff) = if log_v1 > log_v2 { (log_v1, log_v2 - log_v1) } else { (log_v2, log_v1 - log_v2) };
    if diff < LOG_THRESH {
        max
    } else {
        max + fastlog(1.0 + fastexp(diff as f32)) as f64
    }
}

pub fn fast_log_sum_exp(log_values: &[f64]) -> f64 {
    let max = max_element(log_values);
    // The terms are multiples of 2^-34 between 0 and 1, so sums of up to 2^19 terms are exact in any order
    let mut total = 0.0;
    if log_values.len() <= 1 << 19 {
        let term = |value: f64| {
            let diff = value - max;
            if diff > LOG_THRESH {
                fasterexp(diff.max(LOG_THRESH) as f32) as f64
            } else {
                0.0
            }
        };
        let chunks = log_values.chunks_exact(4);
        let rest = chunks.remainder();
        let mut totals = [0.0; 4];
        for chunk in chunks {
            for (total, &value) in totals.iter_mut().zip(chunk) {
                *total += term(value);
            }
        }
        total = totals.iter().sum::<f64>() + rest.iter().map(|&value| term(value)).sum::<f64>();
    } else {
        for value in log_values {
            let diff = value - max;
            if diff > LOG_THRESH {
                total += fasterexp(diff as f32) as f64;
            }
        }
    }
    max + fasterlog(total as f32) as f64
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn constants_are_the_logs_that_the_c_library_computes() {
        assert_eq!(LOG_ONE_HALF.to_bits(), ln(0.5).to_bits());
        assert_eq!(LOG_THRESH.to_bits(), ln(0.001).to_bits());
    }

    #[test]
    fn conversion_to_int_truncates_and_marks_values_out_of_range() {
        assert_eq!(f64_to_int(2.9), 2);
        assert_eq!(f64_to_int(-2.9), -2);
        assert_eq!(f64_to_int(2147483647.5), i32::MAX);
        assert_eq!(f64_to_int(2147483648.0), i32::MIN);
        assert_eq!(f64_to_int(-1e300), i32::MIN);
        assert_eq!(f64_to_int(f64::NAN), i32::MIN);
    }

    #[test]
    fn max_and_min_keep_the_first_of_equal_values() {
        assert!(cxx_max(-0.0_f64, 0.0).is_sign_negative());
        assert!(cxx_max(0.0_f64, -0.0).is_sign_positive());
        assert!(cxx_min(0.0_f64, -0.0).is_sign_positive());
    }

    #[test]
    fn integers_beyond_the_table_have_logarithms() {
        assert_eq!(int_log(0), -1000.0);
        assert_eq!(int_log(9999), ln(9999.0));
        assert_eq!(int_log(13066), ln(13066.0));
    }

    #[test]
    fn approximate_sums_are_never_much_too_high() {
        let mut state = 1_u64;
        for length in 1..3000 {
            for scale in [0.0, 0.01, 1.0, 5.0, 50.0] {
                let values: Vec<f64> = (0..length)
                    .map(|_| {
                        state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                        -scale * (state >> 40) as f64 / (1_u64 << 24) as f64
                    })
                    .collect();
                let error = fast_log_sum_exp(&values) - log_sum_exp(&values);
                assert!(error < 0.2, "{error} for {length} values up to {scale} below 0");
            }
        }
    }

    #[test]
    fn streaming_sum_agrees_with_the_direct_one() {
        let values = [-3.0, -1.5, -20.0, -0.25];
        let mut stream = StreamingLogSumExp::new();
        values.iter().for_each(|&value| stream.add(value));
        assert!((stream.finish() - log_sum_exp(&values)).abs() < 1e-12);
    }
}

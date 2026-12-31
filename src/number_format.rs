//! Number formatting like that of C++ output streams.

use std::fmt;

/// Displays a number like C++ streams do by default, with a given number of significant digits (`printf`'s `%g`).
/// Numbers with a fixed number of decimals need no such type, as Rust's `{:.2}` prints the same digits as C++.
pub struct General(pub f64, pub usize);

impl fmt::Display for General {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        let General(value, digits) = *self;
        if !value.is_finite() {
            let sign = if value.is_sign_negative() { "-" } else { "" };
            return write!(f, "{sign}{}", if value.is_nan() { "nan" } else { "inf" });
        }

        // The exponent after rounding to the requested digits decides between the two notations
        let scientific = format!("{:.*e}", digits - 1, value);
        let (mantissa, exponent) = scientific.split_once('e').unwrap();
        let exponent: i32 = exponent.parse().unwrap();
        if exponent < -4 || exponent >= digits as i32 {
            let sign = if exponent < 0 { '-' } else { '+' };
            write!(f, "{}e{sign}{:02}", without_trailing_zeros(mantissa), exponent.abs())
        } else {
            f.write_str(without_trailing_zeros(&format!("{:.*}", (digits as i32 - 1 - exponent) as usize, value)))
        }
    }
}

fn without_trailing_zeros(number: &str) -> &str {
    if number.contains('.') {
        number.trim_end_matches('0').trim_end_matches('.')
    } else {
        number
    }
}

/// Displays a number like C++ streams do by default, with 6 significant digits.
pub fn general(value: f64) -> General {
    General(value, 6)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::ffi::{c_char, c_int, CStr};

    extern "C" {
        fn snprintf(buffer: *mut c_char, size: usize, format: *const c_char, ...) -> c_int;
    }

    fn printf_general(value: f64, digits: usize) -> String {
        let mut buffer = [0 as c_char; 64];
        // SAFETY: the format matches the types of the arguments, and the buffer is longer than any %.17g output
        unsafe {
            snprintf(buffer.as_mut_ptr(), buffer.len(), c"%.*g".as_ptr(), digits as c_int, value);
            CStr::from_ptr(buffer.as_ptr()).to_str().unwrap().to_string()
        }
    }

    #[test]
    fn general_format_matches_printf() {
        let mut state = 88172645463325252_u64;
        let mut values = vec![0.0, -0.0, 1.0, 100.0, 999999.5, 1e6, 0.0001, 0.00009999995, 0.95, 1e-300, f64::INFINITY];
        for _ in 0..200_000 {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            let fraction = (state >> 11) as f64 / (1_u64 << 53) as f64;
            values.push((fraction - 0.5) * 10_f64.powi((state % 17) as i32 - 8));
        }
        for value in values {
            for digits in [2, 3, 6] {
                assert_eq!(
                    General(value, digits).to_string(),
                    printf_general(value, digits),
                    "{value:e} with {digits} digits"
                );
            }
        }
    }
}

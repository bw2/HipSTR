//! The binomial distribution function of the Cephes Mathematical Library, Release 2.8 (June, 2000),
//! Copyright 1984, 1987, 1995, 2000 by Stephen L. Moshier. Translated from C, with the same operations in the same order.

// All constants have the same digits as in the C code
#![allow(clippy::excessive_precision)]

use crate::math::{exp, ln, pow};

const MACHEP: f64 = 1.11022302462515654042E-16;
const MAXLOG: f64 = 7.09782712893383996732E2;
const MINLOG: f64 = -7.451332191019412076235E2;
const MAXGAM: f64 = 171.624376956302725;
const BIG: f64 = 4.503599627370496e15;
const BIG_INVERSE: f64 = 2.22044604925031308085e-16;

/// The probability of at most `k` successes in `n` trials that each succeed with probability `p`.
/// Requires `0 <= k <= n` and `0 < p < 1`.
pub fn binomial_cdf(k: i32, n: i32, p: f64) -> f64 {
    assert!(0 <= k && k <= n && 0.0 < p && p < 1.0);
    if k == n {
        1.0
    } else if k == 0 {
        pow(1.0 - p, (n - k) as f64)
    } else {
        incomplete_beta((n - k) as f64, (k + 1) as f64, 1.0 - p)
    }
}

/// The incomplete beta integral, for positive `aa` and `bb` and `xx` between 0 and 1.
fn incomplete_beta(aa: f64, bb: f64, xx: f64) -> f64 {
    if bb * xx <= 1.0 && xx <= 0.95 {
        return power_series(aa, bb, xx);
    }

    // Reverse a and b if x is greater than the mean
    let reversed = xx > aa / (aa + bb);
    let (a, b, x, xc) = if reversed { (bb, aa, 1.0 - xx, xx) } else { (aa, bb, xx, 1.0 - xx) };
    let result = if reversed && b * x <= 1.0 && x <= 0.95 {
        power_series(a, b, x)
    } else {
        // Choose the expansion that converges better
        let w = if x * (a + b - 2.0) - (a - 1.0) < 0.0 {
            continued_fraction(a, b, x, false)
        } else {
            continued_fraction(a, b, x, true) / xc
        };

        // Multiply by x^a * (1-x)^b * gamma(a+b) / (a * gamma(a) * gamma(b))
        let mut y = a * ln(x);
        let mut t = b * ln(xc);
        if a + b < MAXGAM && y.abs() < MAXLOG && t.abs() < MAXLOG {
            t = pow(xc, b);
            t *= pow(x, a);
            t /= a;
            t *= w;
            t * (gamma(a + b) / (gamma(a) * gamma(b)))
        } else {
            y += t + ln_gamma(a + b) - ln_gamma(a) - ln_gamma(b);
            y += ln(w / a);
            if y < MINLOG {
                0.0
            } else {
                exp(y)
            }
        }
    };
    if !reversed {
        result
    } else if result <= MACHEP {
        1.0 - MACHEP
    } else {
        1.0 - result
    }
}

/// Either of the two continued fraction expansions for the incomplete beta integral.
fn continued_fraction(a: f64, b: f64, x: f64, second: bool) -> f64 {
    let (mut k1, mut k2, mut k3, mut k4, mut k5, mut k6, mut k7, mut k8);
    k1 = a;
    k3 = a;
    k4 = a + 1.0;
    k5 = 1.0;
    k7 = k4;
    k8 = a + 2.0;
    let (z, step);
    if second {
        k2 = b - 1.0;
        k6 = a + b;
        z = x / (1.0 - x);
        step = 1.0;
    } else {
        k2 = a + b;
        k6 = b - 1.0;
        z = x;
        step = -1.0;
    }

    let (mut pkm2, mut qkm2, mut pkm1, mut qkm1) = (0.0, 1.0, 1.0, 1.0);
    let (mut answer, mut r) = (1.0_f64, 1.0_f64);
    for _ in 0..300 {
        let (mut pk, mut qk) = (0.0, 0.0);
        for xk in [-(z * k1 * k2) / (k3 * k4), (z * k5 * k6) / (k7 * k8)] {
            pk = pkm1 + pkm2 * xk;
            qk = qkm1 + qkm2 * xk;
            pkm2 = pkm1;
            pkm1 = pk;
            qkm2 = qkm1;
            qkm1 = qk;
        }

        if qk != 0.0 {
            r = pk / qk;
        }
        let t = if r != 0.0 {
            let change = ((answer - r) / r).abs();
            answer = r;
            change
        } else {
            1.0
        };
        if t < 3.0 * MACHEP {
            break;
        }

        k1 += 1.0;
        k2 -= step;
        k3 += 2.0;
        k4 += 2.0;
        k5 += 1.0;
        k6 += step;
        k7 += 2.0;
        k8 += 2.0;

        if qk.abs() + pk.abs() > BIG {
            pkm2 *= BIG_INVERSE;
            pkm1 *= BIG_INVERSE;
            qkm2 *= BIG_INVERSE;
            qkm1 *= BIG_INVERSE;
        }
        if qk.abs() < BIG_INVERSE || pk.abs() < BIG_INVERSE {
            pkm2 *= BIG;
            pkm1 *= BIG;
            qkm2 *= BIG;
            qkm1 *= BIG;
        }
    }
    answer
}

/// Power series for the incomplete beta integral, for small `b*x` and `x` not too close to 1.
fn power_series(a: f64, b: f64, x: f64) -> f64 {
    let ai = 1.0 / a;
    let mut u = (1.0 - b) * x;
    let mut v = u / (a + 1.0);
    let t1 = v;
    let mut t = u;
    let mut n = 2.0;
    let mut s = 0.0;
    let z = MACHEP * ai;
    while v.abs() > z {
        u = (n - b) * x / n;
        t *= u;
        v = t / (a + n);
        s += v;
        n += 1.0;
    }
    s += t1;
    s += ai;

    u = a * ln(x);
    if a + b < MAXGAM && u.abs() < MAXLOG {
        s * (gamma(a + b) / (gamma(a) * gamma(b))) * pow(x, a)
    } else {
        t = ln_gamma(a + b) - ln_gamma(a) - ln_gamma(b) + u + ln(s);
        if t < MINLOG {
            0.0
        } else {
            exp(t)
        }
    }
}

fn polynomial(x: f64, coefficients: &[f64]) -> f64 {
    coefficients[1..].iter().fold(coefficients[0], |answer, coefficient| answer * x + coefficient)
}

/// The gamma function, for positive integers.
fn gamma(mut x: f64) -> f64 {
    if x > 33.0 {
        return stirling(x);
    }
    let mut z = 1.0;
    while x >= 3.0 {
        x -= 1.0;
        z *= x;
    }
    while x < 2.0 {
        z /= x;
        x += 1.0;
    }
    z
}

/// Stirling's formula for the gamma function, for `x` between 33 and 172.
fn stirling(x: f64) -> f64 {
    const STIRLING: [f64; 5] = [
        7.87311395793093628397E-4,
        -2.29549961613378126380E-4,
        -2.68132617805781232825E-3,
        3.47222221605458667310E-3,
        8.33333333333482257126E-2,
    ];
    let mut w = 1.0 / x;
    w = 1.0 + w * polynomial(w, &STIRLING);
    let mut y = exp(x);
    if x > 143.01608 {
        // Avoid overflow in pow()
        let v = pow(x, 0.5 * x - 0.25);
        y = v * (v / y);
    } else {
        y = pow(x, x - 0.5) / y;
    }
    2.50662827463100050242E0 * y * w
}

/// The logarithm of the gamma function, for positive integers.
fn ln_gamma(x: f64) -> f64 {
    const A: [f64; 5] = [
        8.11614167470508450300E-4,
        -5.95061904284301438324E-4,
        7.93650340457716943945E-4,
        -2.77777777730099687205E-3,
        8.33333333333331927722E-2,
    ];
    if x < 13.0 {
        return ln(gamma(x));
    }
    let q = (x - 0.5) * ln(x) - x + 0.91893853320467274178;
    if x > 1.0e8 {
        return q;
    }
    let p = 1.0 / (x * x);
    if x >= 1000.0 {
        q + ((7.9365079365079365079365e-4 * p - 2.7777777777777777777778e-3) * p + 0.0833333333333333333333) / x
    } else {
        q + polynomial(p, &A) / x
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn matches_direct_sums() {
        for n in [1, 2, 5, 13, 40, 100, 171, 172, 400] {
            let mut term = pow(0.5, n as f64);
            let mut total = 0.0;
            for k in 0..=n {
                total += term;
                term *= (n - k) as f64 / (k + 1) as f64;
                let cdf = binomial_cdf(k, n, 0.5);
                assert!((cdf - total).abs() < 1e-12, "k={k} n={n}: {cdf} instead of {total}");
            }
        }
    }
}

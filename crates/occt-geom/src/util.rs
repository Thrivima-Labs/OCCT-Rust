//! Small numeric helpers OCCT takes from libm or Standard.

/// IEEE `remainder(x, y)` (C99), ported from fdlibm's e_remainder.c (which glibc's x86-64 result matches: the
/// result is exact, so any correct implementation gives the same bits).
pub fn remainder(x: f64, p: f64) -> f64 {
    if p == 0.0 || x.is_nan() || p.is_nan() || x.is_infinite() {
        // fdlibm computes (x*p)/(x*p): NaN for every argument that reaches here.
        return f64::NAN;
    }
    let sx = x.is_sign_negative();
    let p = p.abs();
    let mut x = x;
    if p <= f64::MAX / 2.0 {
        x %= p + p; // now |x| < 2p
    }
    if x == 0.0 {
        return 0.0 * x;
    }
    x = x.abs();
    if p < 2.0 * f64::MIN_POSITIVE {
        if x + x > p {
            x -= p;
            if x + x >= p {
                x -= p;
            }
        }
    } else {
        let p_half = 0.5 * p;
        if x > p_half {
            x -= p;
            if x >= p_half {
                x -= p;
            }
        }
    }
    if sx { -x } else { x }
}

#[allow(dead_code)]
/// Standard `Epsilon(x)`: the distance from `x` to the next double away from zero.
#[inline]
pub fn epsilon(x: f64) -> f64 {
    occt_bspl::epsilon(x)
}

#[cfg(test)]
mod tests {
    use super::remainder;
    #[test]
    fn remainder_rounds_half_to_even() {
        assert_eq!(remainder(5.0, 2.0), 1.0);
        assert_eq!(remainder(7.0, 2.0), -1.0);
        assert_eq!(remainder(3.0, 2.0), -1.0);
        assert_eq!(remainder(-3.0, 2.0), 1.0);
        assert_eq!(remainder(6.5, 3.0), 0.5);
        assert_eq!(remainder(4.5, 3.0), -1.5);
        assert_eq!(remainder(1.5, 3.0), 1.5);
    }
}

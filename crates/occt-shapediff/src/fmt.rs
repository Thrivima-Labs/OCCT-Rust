//! C++ `std::ostream << double` with a given precision and the default float field, i.e. C's `%.<p>g` as glibc
//! prints it (correctly rounded, trailing zeros removed, two-digit minimum exponent, `inf`/`nan`/`-nan`).
//! The `.brep` writer needs it to produce the same bytes as `BRepTools::Write`.

/// `%.<prec>g` of `x`.
pub fn g(x: f64, prec: usize) -> String {
    if x.is_nan() {
        return if x.is_sign_negative() { "-nan".into() } else { "nan".into() };
    }
    if x.is_infinite() {
        return if x < 0.0 { "-inf".into() } else { "inf".into() };
    }
    let p = prec.max(1);
    if x == 0.0 {
        return if x.is_sign_negative() { "-0".into() } else { "0".into() };
    }
    // The exponent after rounding to p significant digits decides between the fixed and scientific forms.
    let e = format!("{:.*e}", p - 1, x);
    let (mant, exp) = e.split_once('e').expect("exponent");
    let exp: i32 = exp.parse().expect("exponent value");
    if exp < -4 || exp >= p as i32 {
        let mant = strip_zeros(mant);
        let sign = if exp < 0 { '-' } else { '+' };
        let a = exp.unsigned_abs();
        if a < 10 {
            format!("{mant}e{sign}0{a}")
        } else {
            format!("{mant}e{sign}{a}")
        }
    } else {
        let decimals = (p as i32 - 1 - exp).max(0) as usize;
        strip_zeros(&format!("{x:.decimals$}")).to_string()
    }
}

fn strip_zeros(s: &str) -> &str {
    if s.contains('.') {
        s.trim_end_matches('0').trim_end_matches('.')
    } else {
        s
    }
}

/// `std::setw(w) << s`: right-aligned in a field of `w` characters.
pub fn setw(s: &str, w: usize) -> String {
    format!("{s:>w$}")
}

#[cfg(test)]
mod tests {
    use super::g;
    #[test]
    fn like_printf() {
        assert_eq!(g(1e-7, 15), "1e-07");
        assert_eq!(g(0.8818478669589, 15), "0.8818478669589");
        assert_eq!(g(11.238759199538832, 15), "11.2387591995388");
        assert_eq!(g("769.99831771606409".parse().unwrap(), 17), "769.99831771606409");
        assert_eq!(g("9.9999999999999995e-07".parse().unwrap(), 17), "9.9999999999999995e-07");
        assert_eq!(g("6.2831853071795862".parse().unwrap(), 17), "6.2831853071795862");
        assert_eq!(g(-0.0, 17), "-0");
        assert_eq!(g(1.0, 17), "1");
        assert_eq!(g(1e300, 15), "1e+300");
        assert_eq!(g(123456789012345678.0, 17), "1.2345678901234568e+17");
        assert_eq!(g(0.0001, 17), "0.0001");
        assert_eq!(g(100000.0, 6), "100000");
        assert_eq!(g(1000000.0, 6), "1e+06");
    }
}

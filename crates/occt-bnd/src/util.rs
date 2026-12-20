//! C++ `std::min` / `std::max` semantics (they differ from `f64::min`/`max` on NaN and on signed zeros: `std::min`
//! returns its first argument unless the second is strictly smaller).

/// `std::min(a, b)`: `b < a ? b : a`.
#[inline(always)]
pub fn mn(a: f64, b: f64) -> f64 {
    if b < a { b } else { a }
}

/// `std::max(a, b)`: `a < b ? b : a`.
#[inline(always)]
pub fn mx(a: f64, b: f64) -> f64 {
    if a < b { b } else { a }
}

/// OCCT `Square(x)`.
#[inline(always)]
pub fn sq(x: f64) -> f64 {
    x * x
}

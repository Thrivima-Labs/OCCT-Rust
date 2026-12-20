//! libm calls the way OCCT's binary makes them (see the crate doc).

/// glibc `sincos`, where GCC merged `sin(x)` and `cos(x)` into one call.
#[inline]
pub(crate) fn sin_cos(x: f64) -> (f64, f64) {
    occt_gp::sin_cos(x)
}

/// A lone libm `cos` call (`black_box` keeps LLVM from merging it with a `sin` of the same value).
#[inline]
pub(crate) fn cos1(x: f64) -> f64 {
    std::hint::black_box(x).cos()
}

/// A lone libm `sin` call.
#[allow(dead_code)]
#[inline]
pub(crate) fn sin1(x: f64) -> f64 {
    std::hint::black_box(x).sin()
}

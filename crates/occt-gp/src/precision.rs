//! Port of OCCT 8.0.2 `Precision` (FoundationClasses/TKernel/Precision/Precision.hxx) and the `Standard_Real`
//! constants gp relies on (`RealSmall`, `RealEpsilon`, `RealLast`, `RealFirst`).

/// DBL_MIN (`RealSmall()`), which is also `gp::Resolution()`.
pub const REAL_SMALL: f64 = f64::MIN_POSITIVE;
/// DBL_EPSILON (`RealEpsilon()`).
pub const REAL_EPSILON: f64 = f64::EPSILON;
/// DBL_MAX (`RealLast()`).
pub const REAL_LAST: f64 = f64::MAX;
/// -DBL_MAX (`RealFirst()`).
pub const REAL_FIRST: f64 = -f64::MAX;

/// Precision::Angular
#[inline]
pub const fn angular() -> f64 {
    1.0e-12
}
/// Precision::Confusion
#[inline]
pub const fn confusion() -> f64 {
    1.0e-7
}
/// Precision::SquareConfusion
#[inline]
pub const fn square_confusion() -> f64 {
    confusion() * confusion()
}
/// Precision::Computational
#[inline]
pub const fn computational() -> f64 {
    REAL_EPSILON
}
/// Precision::SquareComputational
#[inline]
pub const fn square_computational() -> f64 {
    computational() * computational()
}
/// Precision::Intersection
#[inline]
pub const fn intersection() -> f64 {
    confusion() * 0.01
}
/// Precision::Approximation
#[inline]
pub const fn approximation() -> f64 {
    confusion() * 10.0
}
/// Precision::Parametric(P, T)
#[inline]
pub const fn parametric_t(p: f64, t: f64) -> f64 {
    p / t
}
/// Precision::Parametric(P)
#[inline]
pub const fn parametric(p: f64) -> f64 {
    p * 0.01
}
/// Precision::PConfusion(T)
#[inline]
pub const fn p_confusion_t(t: f64) -> f64 {
    parametric_t(confusion(), t)
}
/// Precision::PConfusion()
#[inline]
pub const fn p_confusion() -> f64 {
    confusion() * 0.01
}
/// Precision::SquarePConfusion
#[inline]
pub const fn square_p_confusion() -> f64 {
    p_confusion() * p_confusion()
}
/// Precision::PIntersection(T)
#[inline]
pub const fn p_intersection_t(t: f64) -> f64 {
    parametric_t(intersection(), t)
}
/// Precision::PIntersection()
#[inline]
pub const fn p_intersection() -> f64 {
    intersection() * 0.01
}
/// Precision::PApproximation(T)
#[inline]
pub const fn p_approximation_t(t: f64) -> f64 {
    parametric_t(approximation(), t)
}
/// Precision::PApproximation()
#[inline]
pub const fn p_approximation() -> f64 {
    approximation() * 0.01
}
/// Precision::Infinite
#[inline]
pub const fn infinite() -> f64 {
    2.0e+100
}
/// Precision::IsInfinite
#[inline]
pub fn is_infinite(r: f64) -> bool {
    r.abs() >= (0.5 * infinite())
}
/// Precision::IsPositiveInfinite
#[inline]
pub fn is_positive_infinite(r: f64) -> bool {
    r >= (0.5 * infinite())
}
/// Precision::IsNegativeInfinite
#[inline]
pub fn is_negative_infinite(r: f64) -> bool {
    r <= -(0.5 * infinite())
}

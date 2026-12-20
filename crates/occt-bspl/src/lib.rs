//! Port of OCCT 8.0.2 `PLib`, `BSplCLib` and `BSplSLib` (FoundationClasses/TKMath): polynomial evaluation,
//! B-spline (and Bezier) curve and surface evaluation, caches and knot/degree manipulation.
//!
//! Conventions
//! - OCCT's `NCollection_Array1` arrays are 1-based. Here they are plain slices, and every *index* that crosses the
//!   API (knot indices, pole indices, span indices) keeps OCCT's 1-based value, so results compare 1:1 with OCCT.
//!   Element `i` of an OCCT array is `slice[i - 1]`.
//! - The arithmetic follows OCCT's operation order so results are bit-identical (the oracle is compiled without FMA).
//! - Hot evaluation paths allocate nothing: they use fixed stack buffers sized for the degree.
//! - OCCT exceptions are `Err(Error)` raised under the same conditions.

// The port keeps OCCT's index arithmetic and argument lists (so each line can be checked against the C++):
// these style lints would ask to restructure exactly that.
#![allow(
    clippy::needless_range_loop,
    clippy::explicit_counter_loop,
    clippy::too_many_arguments,
    clippy::type_complexity,
    clippy::large_enum_variant
)]

pub mod bsplclib;
pub mod bsplslib;
pub mod cache;
pub mod plib;
pub mod scache;

/// gp_XYZ & co. re-exported for convenience.
pub use occt_gp::{Pnt, Vec3, XYZ};

/// BSplCLib::MaxDegree(): the highest supported degree.
pub const MAX_DEGREE: usize = 25;

/// OCCT exceptions raised by this crate.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Error {
    /// Standard_OutOfRange (e.g. degree above MaxDegree, invalid trimming range).
    OutOfRange(&'static str),
    /// Standard_ConstructionError.
    ConstructionError(&'static str),
    /// Standard_Failure (generic).
    Failure(&'static str),
    /// Standard_DimensionError (array sizes do not agree).
    DimensionError(&'static str),
}

impl std::fmt::Display for Error {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Error::OutOfRange(m) => write!(f, "Standard_OutOfRange: {m}"),
            Error::ConstructionError(m) => write!(f, "Standard_ConstructionError: {m}"),
            Error::Failure(m) => write!(f, "Standard_Failure: {m}"),
            Error::DimensionError(m) => write!(f, "Standard_DimensionError: {m}"),
        }
    }
}

impl std::error::Error for Error {}

/// Standard_Real `Epsilon(x)`: the distance from `x` to the next double away from zero
/// (`nextafter(x, ±DBL_MAX) - x`). Private helper (occt-gp owns Standard/Precision; used here until it exports it).
#[inline]
pub fn epsilon(x: f64) -> f64 {
    if x >= 0.0 {
        nextafter_up(x) - x
    } else {
        x - nextafter_down(x)
    }
}

/// `std::nextafter(x, DBL_MAX)`.
#[inline]
pub(crate) fn nextafter_up(x: f64) -> f64 {
    if x == f64::MAX {
        x
    } else if x == f64::INFINITY {
        f64::MAX
    } else {
        x.next_up()
    }
}

/// `std::nextafter(x, -DBL_MAX)`.
#[inline]
pub(crate) fn nextafter_down(x: f64) -> f64 {
    if x == -f64::MAX {
        x
    } else if x == f64::NEG_INFINITY {
        -f64::MAX
    } else {
        x.next_down()
    }
}

/// Precision::IsInfinite.
#[inline]
pub(crate) fn precision_is_infinite(r: f64) -> bool {
    r.abs() >= 0.5 * 2.0e100
}

/// ElCLib::InPeriod (private copy; occt-gp owns ElCLib).
#[inline]
pub fn in_period(u: f64, ufirst: f64, ulast: f64) -> f64 {
    if precision_is_infinite(u) || precision_is_infinite(ufirst) || precision_is_infinite(ulast) {
        return u;
    }
    let period = ulast - ufirst;
    if period < epsilon(ulast) {
        return u;
    }
    // std::max(theUFirst, ...): returns the first argument when they compare equal or the second is NaN.
    let v = u + period * ((ufirst - u) / period).ceil();
    if ufirst < v { v } else { ufirst }
}

/// A point type with `D` coordinates that B-spline routines can read and build (gp_Pnt, gp_Pnt2d, a double...).
pub trait Coords<const D: usize>: Copy {
    fn coords(&self) -> [f64; D];
    fn from_coords(c: [f64; D]) -> Self;
}

impl Coords<1> for f64 {
    #[inline(always)]
    fn coords(&self) -> [f64; 1] {
        [*self]
    }
    #[inline(always)]
    fn from_coords(c: [f64; 1]) -> Self {
        c[0]
    }
}
impl<const D: usize> Coords<D> for [f64; D] {
    #[inline(always)]
    fn coords(&self) -> [f64; D] {
        *self
    }
    #[inline(always)]
    fn from_coords(c: [f64; D]) -> Self {
        c
    }
}
impl Coords<3> for Pnt {
    #[inline(always)]
    fn coords(&self) -> [f64; 3] {
        [self.0.x, self.0.y, self.0.z]
    }
    #[inline(always)]
    fn from_coords(c: [f64; 3]) -> Self {
        Pnt::new(c[0], c[1], c[2])
    }
}
impl Coords<3> for Vec3 {
    #[inline(always)]
    fn coords(&self) -> [f64; 3] {
        [self.0.x, self.0.y, self.0.z]
    }
    #[inline(always)]
    fn from_coords(c: [f64; 3]) -> Self {
        Vec3::new(c[0], c[1], c[2])
    }
}
impl Coords<3> for XYZ {
    #[inline(always)]
    fn coords(&self) -> [f64; 3] {
        [self.x, self.y, self.z]
    }
    #[inline(always)]
    fn from_coords(c: [f64; 3]) -> Self {
        XYZ::new(c[0], c[1], c[2])
    }
}

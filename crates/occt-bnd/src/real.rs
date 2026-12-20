//! The `RealType` of the Bnd_B2 / Bnd_B3 templates: `double` (B2d/B3d) or `float` (B2f/B3f). Expressions that mix
//! the box's `RealType` with `double` are promoted to `double` in C++; the port casts at the same places.

use std::ops::{Add, AddAssign, Div, Mul, Neg, Sub, SubAssign};

pub trait Real:
    Copy
    + PartialOrd
    + std::fmt::Debug
    + Add<Output = Self>
    + Sub<Output = Self>
    + Mul<Output = Self>
    + Div<Output = Self>
    + Neg<Output = Self>
    + AddAssign
    + SubAssign
{
    const ZERO: Self;
    const TWO: Self;
    /// RealType(1e30), the void marker magnitude.
    const LAST: Self;
    fn from_f64(x: f64) -> Self;
    fn to_f64(self) -> f64;
    fn abs(self) -> Self;
}

impl Real for f64 {
    const ZERO: f64 = 0.0;
    const TWO: f64 = 2.0;
    const LAST: f64 = 1e30;
    #[inline(always)]
    fn from_f64(x: f64) -> f64 {
        x
    }
    #[inline(always)]
    fn to_f64(self) -> f64 {
        self
    }
    #[inline(always)]
    fn abs(self) -> f64 {
        f64::abs(self)
    }
}

impl Real for f32 {
    const ZERO: f32 = 0.0;
    const TWO: f32 = 2.0;
    const LAST: f32 = 1e30;
    #[inline(always)]
    fn from_f64(x: f64) -> f32 {
        x as f32
    }
    #[inline(always)]
    fn to_f64(self) -> f64 {
        self as f64
    }
    #[inline(always)]
    fn abs(self) -> f32 {
        f32::abs(self)
    }
}

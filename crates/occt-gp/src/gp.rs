//! The `gp` package constants (ported from gp.hxx, gp.cxx). The 2D ones are in the 2D modules.

use crate::ax1::Ax1;
use crate::ax2::Ax2;
use crate::dir::D;
use crate::xyz::{Dir, Pnt};

/// gp::Resolution() = RealSmall() = DBL_MIN.
#[inline]
pub const fn resolution() -> f64 {
    f64::MIN_POSITIVE
}
/// gp::Origin()
pub const ORIGIN: Pnt = Pnt::new(0., 0., 0.);
/// gp::DX()
pub const DX: Dir = Dir::from_d(D::X);
/// gp::DY()
pub const DY: Dir = Dir::from_d(D::Y);
/// gp::DZ()
pub const DZ: Dir = Dir::from_d(D::Z);
/// gp::OX()
pub const OX: Ax1 = Ax1::from_d(D::X);
/// gp::OY()
pub const OY: Ax1 = Ax1::from_d(D::Y);
/// gp::OZ()
pub const OZ: Ax1 = Ax1::from_d(D::Z);
/// gp::XOY()
pub const XOY: Ax2 = Ax2::from_d(D::Z);
/// gp::ZOX()
pub const ZOX: Ax2 = Ax2::from_d(D::Y);
/// gp::YOZ()
pub const YOZ: Ax2 = Ax2::from_d(D::X);

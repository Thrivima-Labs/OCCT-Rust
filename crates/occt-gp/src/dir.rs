//! gp_Dir methods (ported from gp_Dir.hxx, gp_Dir.cxx). The type is defined in xyz.rs.

use crate::ax1::Ax1;
use crate::ax2::Ax2;
use crate::error::{Error, Result};
use crate::precision::REAL_SMALL as RESOLUTION;
use crate::trsf::{Trsf, TrsfForm};
use crate::xyz::{Dir, Vec3, XYZ};
use std::f64::consts::PI;

/// gp_Dir::D: the six standard directions.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum D {
    X,
    Y,
    Z,
    NX,
    NY,
    NZ,
}

impl Default for Dir {
    /// gp_Dir(): +X.
    fn default() -> Self {
        Dir(XYZ::new(1.0, 0.0, 0.0))
    }
}

#[inline]
fn normalized_coords(x: f64, y: f64, z: f64, msg: &'static str) -> Result<XYZ> {
    let sq = x * x + y * y + z * z;
    if sq >= (1.0 - RESOLUTION) && sq <= (1.0 + RESOLUTION) {
        return Ok(XYZ::new(x, y, z));
    }
    if sq <= RESOLUTION * RESOLUTION {
        return Err(Error::Construction(msg));
    }
    let d = sq.sqrt();
    Ok(XYZ::new(x / d, y / d, z / d))
}

/// gp_Dir::Angle switches from acos to asin at this literal (OCCT's, not exactly 1/sqrt(2)).
#[allow(clippy::approx_constant)]
const ANGLE_SWITCH: f64 = 0.70710678118655;

impl Dir {
    pub const DX: Dir = Dir(XYZ::new(1.0, 0.0, 0.0));
    pub const DY: Dir = Dir(XYZ::new(0.0, 1.0, 0.0));
    pub const DZ: Dir = Dir(XYZ::new(0.0, 0.0, 1.0));

    /// gp_Dir(D)
    #[inline]
    pub const fn from_d(d: D) -> Dir {
        Dir(XYZ::new(
            match d {
                D::X => 1.0,
                D::NX => -1.0,
                _ => 0.0,
            },
            match d {
                D::Y => 1.0,
                D::NY => -1.0,
                _ => 0.0,
            },
            match d {
                D::Z => 1.0,
                D::NZ => -1.0,
                _ => 0.0,
            },
        ))
    }
    /// gp_Dir(X, Y, Z): normalises unless the square modulus is already within gp::Resolution() of 1; Err when the
    /// square modulus is <= gp::Resolution()^2.
    #[inline]
    pub fn new(x: f64, y: f64, z: f64) -> Result<Dir> {
        normalized_coords(x, y, z, "gp_Dir() - input vector has zero norm").map(Dir)
    }
    /// gp_Dir(gp_XYZ)
    #[inline]
    pub fn from_xyz(v: XYZ) -> Result<Dir> {
        Dir::new(v.x, v.y, v.z)
    }
    /// gp_Dir(gp_Vec)
    #[inline]
    pub fn from_vec(v: Vec3) -> Result<Dir> {
        Dir::new(v.0.x, v.0.y, v.0.z)
    }
    /// Wraps coordinates that are already a unit vector (no check, no normalisation): restores an exact state.
    #[inline]
    pub const fn from_xyz_unchecked(v: XYZ) -> Dir {
        Dir(v)
    }
    /// gp_Dir::SetCoord(X, Y, Z)
    #[inline]
    pub fn set_coord(&mut self, x: f64, y: f64, z: f64) -> Result<()> {
        self.0 = normalized_coords(x, y, z, "gp_Dir::SetCoord() - input vector has zero norm")?;
        Ok(())
    }
    /// gp_Dir::SetCoord(Index, Xi), 1-based.
    pub fn set_coord_index(&mut self, index: i32, xi: f64) -> Result<()> {
        match index {
            1 => self.set_x(xi),
            2 => self.set_y(xi),
            3 => self.set_z(xi),
            _ => Err(Error::OutOfRange("gp_Dir::SetCoord() - index is out of range [1, 3]")),
        }
    }
    /// gp_Dir::SetX
    #[inline]
    pub fn set_x(&mut self, x: f64) -> Result<()> {
        self.set_coord(x, self.0.y, self.0.z)
    }
    /// gp_Dir::SetY
    #[inline]
    pub fn set_y(&mut self, y: f64) -> Result<()> {
        self.set_coord(self.0.x, y, self.0.z)
    }
    /// gp_Dir::SetZ
    #[inline]
    pub fn set_z(&mut self, z: f64) -> Result<()> {
        self.set_coord(self.0.x, self.0.y, z)
    }
    /// gp_Dir::SetXYZ
    #[inline]
    pub fn set_xyz(&mut self, v: XYZ) -> Result<()> {
        self.set_coord(v.x, v.y, v.z)
    }
    /// gp_Dir::Coord(Index), 1-based.
    #[inline]
    pub fn coord_index(&self, index: i32) -> Result<f64> {
        self.0.coord_index(index)
    }
    #[inline]
    pub fn coord(&self) -> (f64, f64, f64) {
        self.0.coord()
    }
    #[inline]
    pub fn x(&self) -> f64 {
        self.0.x
    }
    #[inline]
    pub fn y(&self) -> f64 {
        self.0.y
    }
    #[inline]
    pub fn z(&self) -> f64 {
        self.0.z
    }
    /// gp_Dir::IsEqual
    #[inline]
    pub fn is_equal(&self, o: &Dir, ang_tol: f64) -> bool {
        self.angle(o) <= ang_tol
    }
    /// gp_Dir::IsNormal
    #[inline]
    pub fn is_normal(&self, o: &Dir, ang_tol: f64) -> bool {
        let mut a = PI / 2.0 - self.angle(o);
        if a < 0.0 {
            a = -a;
        }
        a <= ang_tol
    }
    /// gp_Dir::IsOpposite
    #[inline]
    pub fn is_opposite(&self, o: &Dir, ang_tol: f64) -> bool {
        PI - self.angle(o) <= ang_tol
    }
    /// gp_Dir::IsParallel
    #[inline]
    pub fn is_parallel(&self, o: &Dir, ang_tol: f64) -> bool {
        let a = self.angle(o);
        a <= ang_tol || PI - a <= ang_tol
    }
    /// gp_Dir::Angle, in [0, PI].
    pub fn angle(&self, o: &Dir) -> f64 {
        let cos = self.0.dot(o.0);
        if cos > -ANGLE_SWITCH && cos < ANGLE_SWITCH {
            cos.acos()
        } else {
            let sin = self.0.crossed(o.0).modulus();
            if cos < 0.0 {
                PI - sin.asin()
            } else {
                sin.asin()
            }
        }
    }
    /// gp_Dir::AngleWithRef, in [-PI, PI].
    pub fn angle_with_ref(&self, o: &Dir, vref: &Dir) -> f64 {
        let xyz = self.0.crossed(o.0);
        let cos = self.0.dot(o.0);
        let sin = xyz.modulus();
        let ang = if cos > -ANGLE_SWITCH && cos < ANGLE_SWITCH {
            cos.acos()
        } else if cos < 0.0 {
            PI - sin.asin()
        } else {
            sin.asin()
        };
        if xyz.dot(vref.0) >= 0.0 {
            ang
        } else {
            -ang
        }
    }
    #[inline]
    fn renormalize(&mut self, msg: &'static str) -> Result<()> {
        let sq = self.0.square_modulus();
        if sq >= (1.0 - RESOLUTION) && sq <= (1.0 + RESOLUTION) {
            return Ok(());
        }
        if sq <= RESOLUTION * RESOLUTION {
            return Err(Error::Construction(msg));
        }
        self.0.divide(sq.sqrt());
        Ok(())
    }
    /// gp_Dir::Cross; Err when the result is null (parallel directions).
    #[inline]
    pub fn cross(&mut self, r: &Dir) -> Result<()> {
        self.0.cross(r.0);
        self.renormalize("gp_Dir::Cross() - result vector has zero norm")
    }
    /// gp_Dir::Crossed
    #[inline]
    pub fn crossed(&self, r: &Dir) -> Result<Dir> {
        let mut v = *self;
        v.cross(r)?;
        Ok(v)
    }
    /// gp_Dir::CrossCross: self ^ (v1 ^ v2), normalised.
    #[inline]
    pub fn cross_cross(&mut self, v1: &Dir, v2: &Dir) -> Result<()> {
        self.0.cross_cross(v1.0, v2.0);
        self.renormalize("gp_Dir::CrossCross() - result vector has zero norm")
    }
    /// gp_Dir::CrossCrossed
    #[inline]
    pub fn cross_crossed(&self, v1: &Dir, v2: &Dir) -> Result<Dir> {
        let mut v = *self;
        v.cross_cross(v1, v2)?;
        Ok(v)
    }
    /// gp_Dir::Dot
    #[inline]
    pub fn dot(&self, o: &Dir) -> f64 {
        self.0.dot(o.0)
    }
    /// gp_Dir::DotCross
    #[inline]
    pub fn dot_cross(&self, v1: &Dir, v2: &Dir) -> f64 {
        self.0.dot(v1.0.crossed(v2.0))
    }
    /// gp_Dir::Reverse
    #[inline]
    pub fn reverse(&mut self) {
        self.0.reverse();
    }
    /// gp_Dir::Reversed
    #[inline]
    pub fn reversed(&self) -> Dir {
        Dir(self.0.reversed())
    }
    /// gp_Dir::Mirror(gp_Dir)
    pub fn mirror(&mut self, v: &Dir) {
        let (a, b, c) = (v.0.x, v.0.y, v.0.z);
        self.mirror_abc(a, b, c);
    }
    #[inline]
    fn mirror_abc(&mut self, a: f64, b: f64, c: f64) {
        let (x, y, z) = (self.0.x, self.0.y, self.0.z);
        let m1 = 2.0 * a * b;
        let m2 = 2.0 * a * c;
        let m3 = 2.0 * b * c;
        let xx = ((2.0 * a * a) - 1.0) * x + m1 * y + m2 * z;
        let yy = m1 * x + ((2.0 * b * b) - 1.0) * y + m3 * z;
        let zz = m2 * x + m3 * y + ((2.0 * c * c) - 1.0) * z;
        self.0 = XYZ::new(xx, yy, zz);
    }
    /// gp_Dir::Mirrored(gp_Dir)
    #[inline]
    pub fn mirrored(&self, v: &Dir) -> Dir {
        let mut r = *self;
        r.mirror(v);
        r
    }
    /// gp_Dir::Mirror(gp_Ax1). Faithful to OCCT 8.0.2, which reads `C = XYZ.Y()` (not `Z()`) here, so the result
    /// is only a true mirror when the axis has no Z component or Y == Z.
    pub fn mirror_ax1(&mut self, a1: &Ax1) {
        let d = a1.direction().0;
        self.mirror_abc(d.x, d.y, d.y);
    }
    /// gp_Dir::Mirrored(gp_Ax1)
    #[inline]
    pub fn mirrored_ax1(&self, a1: &Ax1) -> Dir {
        let mut r = *self;
        r.mirror_ax1(a1);
        r
    }
    /// gp_Dir::Mirror(gp_Ax2)
    #[inline]
    pub fn mirror_ax2(&mut self, a2: &Ax2) {
        let vz = *a2.direction();
        self.mirror(&vz);
        self.reverse();
    }
    /// gp_Dir::Mirrored(gp_Ax2)
    #[inline]
    pub fn mirrored_ax2(&self, a2: &Ax2) -> Dir {
        let mut r = *self;
        r.mirror_ax2(a2);
        r
    }
    /// gp_Dir::Rotate
    #[inline]
    pub fn rotate(&mut self, a1: &Ax1, ang: f64) {
        let t = Trsf::rotation(a1, ang);
        self.0.multiply_mat(t.h_vectorial_part());
    }
    /// gp_Dir::Rotated
    #[inline]
    pub fn rotated(&self, a1: &Ax1, ang: f64) -> Dir {
        let mut r = *self;
        r.rotate(a1, ang);
        r
    }
    /// gp_Dir::Transform
    pub fn transform(&mut self, t: &Trsf) {
        match t.form() {
            TrsfForm::Identity | TrsfForm::Translation => {}
            TrsfForm::PntMirror => self.0.reverse(),
            TrsfForm::Scale => {
                if t.scale_factor() < 0.0 {
                    self.0.reverse();
                }
            }
            _ => {
                self.0.multiply_mat(t.h_vectorial_part());
                let d = self.0.modulus();
                self.0.divide(d);
                if t.scale_factor() < 0.0 {
                    self.0.reverse();
                }
            }
        }
    }
    /// gp_Dir::Transformed
    #[inline]
    pub fn transformed(&self, t: &Trsf) -> Dir {
        let mut r = *self;
        r.transform(t);
        r
    }
}

impl std::ops::Neg for Dir {
    type Output = Dir;
    #[inline]
    fn neg(self) -> Dir {
        self.reversed()
    }
}

impl Dir {
    /// OCCT's arithmetic without the zero-norm check (what a `No_Exception` build computes). For internal callers
    /// whose inputs cannot be null.
    #[inline]
    pub(crate) fn new_nc(x: f64, y: f64, z: f64) -> Dir {
        let sq = x * x + y * y + z * z;
        if sq >= (1.0 - RESOLUTION) && sq <= (1.0 + RESOLUTION) {
            return Dir(XYZ::new(x, y, z));
        }
        let d = sq.sqrt();
        Dir(XYZ::new(x / d, y / d, z / d))
    }
    #[inline]
    fn renormalize_nc(&mut self) {
        let sq = self.0.square_modulus();
        if sq >= (1.0 - RESOLUTION) && sq <= (1.0 + RESOLUTION) {
            return;
        }
        self.0.divide(sq.sqrt());
    }
    /// gp_Dir::Crossed without the check.
    #[inline]
    pub(crate) fn crossed_nc(&self, r: &Dir) -> Dir {
        let mut v = *self;
        v.0.cross(r.0);
        v.renormalize_nc();
        v
    }
    /// gp_Dir::CrossCrossed without the check.
    #[inline]
    pub(crate) fn cross_crossed_nc(&self, v1: &Dir, v2: &Dir) -> Dir {
        let mut v = *self;
        v.0.cross_cross(v1.0, v2.0);
        v.renormalize_nc();
        v
    }
}

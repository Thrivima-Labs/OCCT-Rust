//! gp_Dir2d (ported from gp_Dir2d.hxx, gp_Dir2d.cxx).

use super::ax2d::Ax2d;
use super::pnt2d::Pnt2d;
use super::trsf2d::Trsf2d;
use super::vec2d::Vec2d;
use super::xy::XY;
use crate::error::{Error, Result};
use crate::precision::REAL_SMALL as RESOLUTION;
use crate::trsf::TrsfForm;
use std::f64::consts::PI;

/// gp_Dir2d::D: the four standard directions.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum D2d {
    X,
    Y,
    NX,
    NY,
}

/// gp_Dir2d: a unit vector.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Dir2d(pub(crate) XY);

impl Default for Dir2d {
    /// gp_Dir2d(): +X.
    fn default() -> Self {
        Dir2d(XY::new(1.0, 0.0))
    }
}

#[inline]
fn normalized(x: f64, y: f64, msg: &'static str) -> Result<XY> {
    let sq = x * x + y * y;
    if sq >= (1.0 - RESOLUTION) && sq <= (1.0 + RESOLUTION) {
        return Ok(XY::new(x, y));
    }
    if sq <= RESOLUTION * RESOLUTION {
        return Err(Error::Construction(msg));
    }
    let d = sq.sqrt();
    Ok(XY::new(x / d, y / d))
}

#[inline]
fn normalized_nc(x: f64, y: f64) -> XY {
    let sq = x * x + y * y;
    if sq >= (1.0 - RESOLUTION) && sq <= (1.0 + RESOLUTION) {
        return XY::new(x, y);
    }
    let d = sq.sqrt();
    XY::new(x / d, y / d)
}

impl Dir2d {
    pub const DX: Dir2d = Dir2d(XY::new(1.0, 0.0));
    pub const DY: Dir2d = Dir2d(XY::new(0.0, 1.0));

    /// gp_Dir2d(D)
    #[inline]
    pub const fn from_d(d: D2d) -> Dir2d {
        Dir2d(XY::new(
            match d {
                D2d::X => 1.0,
                D2d::NX => -1.0,
                _ => 0.0,
            },
            match d {
                D2d::Y => 1.0,
                D2d::NY => -1.0,
                _ => 0.0,
            },
        ))
    }
    /// gp_Dir2d(X, Y): Err when the square modulus is <= gp::Resolution()^2.
    #[inline]
    pub fn new(x: f64, y: f64) -> Result<Dir2d> {
        normalized(x, y, "gp_Dir2d() - input vector has zero norm").map(Dir2d)
    }
    #[inline]
    pub fn from_xy(v: XY) -> Result<Dir2d> {
        Dir2d::new(v.x, v.y)
    }
    #[inline]
    pub fn from_vec(v: &Vec2d) -> Result<Dir2d> {
        Dir2d::new(v.0.x, v.0.y)
    }
    /// Wraps coordinates that are already unit (no check): restores an exact state.
    #[inline]
    pub const fn from_xy_unchecked(v: XY) -> Dir2d {
        Dir2d(v)
    }
    /// gp_Dir2d(X, Y) without the zero check (what library code compiled with `No_Exception` does).
    #[inline]
    pub(crate) fn new_nc(x: f64, y: f64) -> Dir2d {
        Dir2d(normalized_nc(x, y))
    }
    /// gp_Dir2d::SetCoord(X, Y)
    #[inline]
    pub fn set_coord(&mut self, x: f64, y: f64) -> Result<()> {
        self.0 = normalized(x, y, "gp_Dir2d::SetCoord() - result vector has zero norm")?;
        Ok(())
    }
    #[inline]
    pub(crate) fn set_coord_nc(&mut self, x: f64, y: f64) {
        self.0 = normalized_nc(x, y);
    }
    /// gp_Dir2d::SetCoord(Index, Xi), 1-based.
    pub fn set_coord_index(&mut self, index: i32, xi: f64) -> Result<()> {
        match index {
            1 => self.set_x(xi),
            2 => self.set_y(xi),
            _ => Err(Error::OutOfRange(
                "gp_Dir2d::SetCoord() - index is out of range [1, 2]",
            )),
        }
    }
    #[inline]
    pub fn set_x(&mut self, x: f64) -> Result<()> {
        self.set_coord(x, self.0.y)
    }
    #[inline]
    pub fn set_y(&mut self, y: f64) -> Result<()> {
        self.set_coord(self.0.x, y)
    }
    #[inline]
    pub fn set_xy(&mut self, v: XY) -> Result<()> {
        self.set_coord(v.x, v.y)
    }
    #[inline]
    pub fn coord_index(&self, index: i32) -> Result<f64> {
        self.0.coord_index(index)
    }
    #[inline]
    pub fn coord(&self) -> (f64, f64) {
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
    pub fn xy(&self) -> XY {
        self.0
    }
    /// gp_Dir2d::IsEqual
    #[inline]
    pub fn is_equal(&self, o: &Dir2d, ang_tol: f64) -> bool {
        let mut a = self.angle(o);
        if a < 0.0 {
            a = -a;
        }
        a <= ang_tol
    }
    /// gp_Dir2d::IsNormal
    #[inline]
    pub fn is_normal(&self, o: &Dir2d, ang_tol: f64) -> bool {
        let mut a = self.angle(o);
        if a < 0.0 {
            a = -a;
        }
        a = PI / 2.0 - a;
        if a < 0.0 {
            a = -a;
        }
        a <= ang_tol
    }
    /// gp_Dir2d::IsOpposite
    #[inline]
    pub fn is_opposite(&self, o: &Dir2d, ang_tol: f64) -> bool {
        let mut a = self.angle(o);
        if a < 0.0 {
            a = -a;
        }
        PI - a <= ang_tol
    }
    /// gp_Dir2d::IsParallel
    #[inline]
    pub fn is_parallel(&self, o: &Dir2d, ang_tol: f64) -> bool {
        let mut a = self.angle(o);
        if a < 0.0 {
            a = -a;
        }
        a <= ang_tol || PI - a <= ang_tol
    }
    /// gp_Dir2d::Angle, in ]-PI, PI].
    // OCCT's literal 0.70710678118655 is not FRAC_1_SQRT_2 (gp_Vec2d::Angle uses M_SQRT1_2); kept bit for bit.
    #[allow(clippy::approx_constant)]
    pub fn angle(&self, o: &Dir2d) -> f64 {
        let cos = self.0.dot(o.0);
        let sin = self.0.crossed(o.0);
        if cos > -0.70710678118655 && cos < 0.70710678118655 {
            if sin > 0.0 {
                cos.acos()
            } else {
                -cos.acos()
            }
        } else if cos > 0.0 {
            sin.asin()
        } else if sin > 0.0 {
            PI - sin.asin()
        } else {
            -PI - sin.asin()
        }
    }
    /// gp_Dir2d::Crossed
    #[inline]
    pub fn crossed(&self, r: &Dir2d) -> f64 {
        self.0.crossed(r.0)
    }
    /// gp_Dir2d::Dot
    #[inline]
    pub fn dot(&self, o: &Dir2d) -> f64 {
        self.0.dot(o.0)
    }
    #[inline]
    pub fn reverse(&mut self) {
        self.0.reverse();
    }
    #[inline]
    pub fn reversed(&self) -> Dir2d {
        Dir2d(self.0.reversed())
    }
    #[inline]
    fn mirror_ab(&mut self, a: f64, b: f64) {
        let (x, y) = (self.0.x, self.0.y);
        let m1 = 2.0 * a * b;
        let xx = ((2.0 * a * a) - 1.0) * x + m1 * y;
        let yy = m1 * x + ((2.0 * b * b) - 1.0) * y;
        self.0 = XY::new(xx, yy);
    }
    /// gp_Dir2d::Mirror(gp_Dir2d)
    #[inline]
    pub fn mirror(&mut self, v: &Dir2d) {
        self.mirror_ab(v.0.x, v.0.y);
    }
    #[inline]
    pub fn mirrored(&self, v: &Dir2d) -> Dir2d {
        let mut r = *self;
        r.mirror(v);
        r
    }
    /// gp_Dir2d::Mirror(gp_Ax2d)
    #[inline]
    pub fn mirror_ax2d(&mut self, a: &Ax2d) {
        let d = a.direction().0;
        self.mirror_ab(d.x, d.y);
    }
    #[inline]
    pub fn mirrored_ax2d(&self, a: &Ax2d) -> Dir2d {
        let mut r = *self;
        r.mirror_ax2d(a);
        r
    }
    /// gp_Dir2d::Rotate
    #[inline]
    pub fn rotate(&mut self, ang: f64) {
        let mut t = Trsf2d::new();
        t.set_rotation(&Pnt2d::new(0.0, 0.0), ang);
        self.0.multiply_mat(t.h_vectorial_part());
    }
    #[inline]
    pub fn rotated(&self, ang: f64) -> Dir2d {
        let mut r = *self;
        r.rotate(ang);
        r
    }
    /// gp_Dir2d::Transform
    pub fn transform(&mut self, t: &Trsf2d) {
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
    #[inline]
    pub fn transformed(&self, t: &Trsf2d) -> Dir2d {
        let mut r = *self;
        r.transform(t);
        r
    }
}

impl std::ops::Neg for Dir2d {
    type Output = Dir2d;
    #[inline]
    fn neg(self) -> Dir2d {
        self.reversed()
    }
}

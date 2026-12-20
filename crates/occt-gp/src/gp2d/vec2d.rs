//! gp_Vec2d (ported from gp_Vec2d.hxx, gp_Vec2d.cxx).

use super::ax2d::Ax2d;
use super::dir2d::Dir2d;
use super::pnt2d::Pnt2d;
use super::trsf2d::Trsf2d;
use super::xy::XY;
use crate::error::{Error, Result};
use crate::precision::REAL_SMALL as RESOLUTION;
use crate::trsf::TrsfForm;
use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, PI};

/// gp_Vec2d
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Vec2d(pub XY);

impl Vec2d {
    #[inline]
    pub const fn new(x: f64, y: f64) -> Vec2d {
        Vec2d(XY::new(x, y))
    }
    #[inline]
    pub const fn from_xy(c: XY) -> Vec2d {
        Vec2d(c)
    }
    /// gp_Vec2d(gp_Dir2d)
    #[inline]
    pub const fn from_dir(d: &Dir2d) -> Vec2d {
        Vec2d(d.0)
    }
    /// gp_Vec2d(P1, P2) = P2 - P1
    #[inline]
    pub fn from_points(p1: &Pnt2d, p2: &Pnt2d) -> Vec2d {
        Vec2d(p2.0.subtracted(p1.0))
    }
    #[inline]
    pub fn set_coord_index(&mut self, index: i32, xi: f64) -> Result<()> {
        self.0.set_coord_index(index, xi)
    }
    #[inline]
    pub fn set_coord(&mut self, x: f64, y: f64) {
        self.0.set_coord(x, y);
    }
    #[inline]
    pub fn set_x(&mut self, x: f64) {
        self.0.x = x;
    }
    #[inline]
    pub fn set_y(&mut self, y: f64) {
        self.0.y = y;
    }
    #[inline]
    pub fn set_xy(&mut self, c: XY) {
        self.0 = c;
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
    /// gp_Vec2d::IsEqual
    pub fn is_equal(&self, o: &Vec2d, lin_tol: f64, ang_tol: f64) -> Result<bool> {
        let n = self.magnitude();
        let on = o.magnitude();
        let equal_length = (n - on).abs() <= lin_tol;
        if n > lin_tol && on > lin_tol {
            let a = self.angle(o)?.abs();
            return Ok(equal_length && a <= ang_tol);
        }
        Ok(equal_length)
    }
    /// gp_Vec2d::IsNormal (written `!(a > tol)` like OCCT, so a NaN angle counts as normal).
    #[allow(clippy::neg_cmp_op_on_partial_ord)]
    #[inline]
    pub fn is_normal(&self, o: &Vec2d, ang_tol: f64) -> Result<bool> {
        let a = (FRAC_PI_2 - self.angle(o)?.abs()).abs();
        Ok(!(a > ang_tol))
    }
    /// gp_Vec2d::IsOpposite
    #[inline]
    pub fn is_opposite(&self, o: &Vec2d, ang_tol: f64) -> Result<bool> {
        let a = self.angle(o)?.abs();
        Ok(PI - a <= ang_tol)
    }
    /// gp_Vec2d::IsParallel
    #[inline]
    pub fn is_parallel(&self, o: &Vec2d, ang_tol: f64) -> Result<bool> {
        let a = self.angle(o)?.abs();
        Ok(a <= ang_tol || PI - a <= ang_tol)
    }
    /// gp_Vec2d::Angle, in ]-PI, PI]. Err (gp_VectorWithNullMagnitude, thrown unconditionally by OCCT) when either
    /// magnitude is <= gp::Resolution().
    pub fn angle(&self, o: &Vec2d) -> Result<f64> {
        let n = self.magnitude();
        let on = o.magnitude();
        if n <= RESOLUTION || on <= RESOLUTION {
            return Err(Error::VectorWithNullMagnitude("gp_Vec2d::Angle"));
        }
        let d = n * on;
        let cos = self.0.dot(o.0) / d;
        let sin = self.0.crossed(o.0) / d;
        Ok(if cos > -FRAC_1_SQRT_2 && cos < FRAC_1_SQRT_2 {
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
        })
    }
    #[inline]
    pub fn magnitude(&self) -> f64 {
        self.0.modulus()
    }
    #[inline]
    pub fn square_magnitude(&self) -> f64 {
        self.0.square_modulus()
    }
    #[inline]
    pub fn added(&self, o: &Vec2d) -> Vec2d {
        Vec2d(self.0.added(o.0))
    }
    /// gp_Vec2d::Crossed (scalar)
    #[inline]
    pub fn crossed(&self, r: &Vec2d) -> f64 {
        self.0.crossed(r.0)
    }
    #[inline]
    pub fn cross_magnitude(&self, r: &Vec2d) -> f64 {
        self.0.cross_magnitude(r.0)
    }
    #[inline]
    pub fn cross_square_magnitude(&self, r: &Vec2d) -> f64 {
        self.0.cross_square_magnitude(r.0)
    }
    #[inline]
    pub fn divide(&mut self, s: f64) {
        self.0.divide(s);
    }
    #[inline]
    pub fn divided(&self, s: f64) -> Vec2d {
        Vec2d(self.0.divided(s))
    }
    #[inline]
    pub fn dot(&self, o: &Vec2d) -> f64 {
        self.0.dot(o.0)
    }
    /// gp_Vec2d::GetNormal: (Y, -X).
    #[inline]
    pub fn get_normal(&self) -> Vec2d {
        Vec2d::new(self.0.y, -self.0.x)
    }
    #[inline]
    pub fn multiply(&mut self, s: f64) {
        self.0.multiply(s);
    }
    #[inline]
    pub fn multiplied(&self, s: f64) -> Vec2d {
        Vec2d(self.0.multiplied(s))
    }
    /// gp_Vec2d::Normalize; Err when the magnitude is <= gp::Resolution().
    #[inline]
    pub fn normalize(&mut self) -> Result<()> {
        let d = self.0.modulus();
        if d <= RESOLUTION {
            return Err(Error::Construction(
                "gp_Vec2d::Normalize() - vector has zero norm",
            ));
        }
        self.0.divide(d);
        Ok(())
    }
    #[inline]
    pub fn normalized(&self) -> Result<Vec2d> {
        let mut v = *self;
        v.normalize()
            .map_err(|_| Error::Construction("gp_Vec2d::Normalized() - vector has zero norm"))?;
        Ok(v)
    }
    #[inline]
    pub fn reverse(&mut self) {
        self.0.reverse();
    }
    #[inline]
    pub fn reversed(&self) -> Vec2d {
        Vec2d(self.0.reversed())
    }
    #[inline]
    pub fn subtract(&mut self, o: &Vec2d) {
        self.0.subtract(o.0);
    }
    #[inline]
    pub fn subtracted(&self, o: &Vec2d) -> Vec2d {
        Vec2d(self.0.subtracted(o.0))
    }
    #[inline]
    pub fn set_linear_form_a2_v3(&mut self, a1: f64, v1: &Vec2d, a2: f64, v2: &Vec2d, v3: &Vec2d) {
        self.0.set_linear_form_a2_xy3(a1, v1.0, a2, v2.0, v3.0);
    }
    #[inline]
    pub fn set_linear_form_a2(&mut self, a1: f64, v1: &Vec2d, a2: f64, v2: &Vec2d) {
        self.0.set_linear_form_a2(a1, v1.0, a2, v2.0);
    }
    #[inline]
    pub fn set_linear_form_a1_v2(&mut self, a1: f64, v1: &Vec2d, v2: &Vec2d) {
        self.0.set_linear_form_a1_xy2(a1, v1.0, v2.0);
    }
    #[inline]
    pub fn set_linear_form(&mut self, v1: &Vec2d, v2: &Vec2d) {
        self.0.set_linear_form(v1.0, v2.0);
    }
    #[inline]
    fn mirror_unit(&mut self, dx: f64, dy: f64) {
        let (x, y) = (self.0.x, self.0.y);
        let c = 2.0 * dx * dy;
        let xx = 2.0 * dx * dx - 1.0;
        let yy = 2.0 * dy * dy - 1.0;
        self.0.x = xx * x + c * y;
        self.0.y = c * x + yy * y;
    }
    /// gp_Vec2d::Mirror(gp_Vec2d); no-op when `v` is null.
    pub fn mirror(&mut self, v: &Vec2d) {
        let m = v.0.modulus();
        if m > RESOLUTION {
            self.mirror_unit(v.0.x / m, v.0.y / m);
        }
    }
    #[inline]
    pub fn mirrored(&self, v: &Vec2d) -> Vec2d {
        let mut r = *self;
        r.mirror(v);
        r
    }
    /// gp_Vec2d::Mirror(gp_Ax2d)
    #[inline]
    pub fn mirror_ax2d(&mut self, a: &Ax2d) {
        let d = a.direction().0;
        self.mirror_unit(d.x, d.y);
    }
    #[inline]
    pub fn mirrored_ax2d(&self, a: &Ax2d) -> Vec2d {
        let mut r = *self;
        r.mirror_ax2d(a);
        r
    }
    /// gp_Vec2d::Rotate
    #[inline]
    pub fn rotate(&mut self, ang: f64) {
        let mut t = Trsf2d::new();
        t.set_rotation(&Pnt2d::new(0.0, 0.0), ang);
        self.0.multiply_mat(&t.vectorial_part());
    }
    #[inline]
    pub fn rotated(&self, ang: f64) -> Vec2d {
        let mut r = *self;
        r.rotate(ang);
        r
    }
    #[inline]
    pub fn scale(&mut self, s: f64) {
        self.0.multiply(s);
    }
    #[inline]
    pub fn scaled(&self, s: f64) -> Vec2d {
        Vec2d(self.0.multiplied(s))
    }
    /// gp_Vec2d::Transform
    pub fn transform(&mut self, t: &Trsf2d) {
        match t.form() {
            TrsfForm::Identity | TrsfForm::Translation => {}
            TrsfForm::PntMirror => self.0.reverse(),
            TrsfForm::Scale => self.0.multiply(t.scale_factor()),
            _ => self.0.multiply_mat(&t.vectorial_part()),
        }
    }
    #[inline]
    pub fn transformed(&self, t: &Trsf2d) -> Vec2d {
        let mut r = *self;
        r.transform(t);
        r
    }
}

/// gp_Vec2d::Add (`+=`).
impl std::ops::AddAssign for Vec2d {
    #[inline]
    fn add_assign(&mut self, o: Vec2d) {
        self.0 += o.0;
    }
}
impl std::ops::SubAssign for Vec2d {
    #[inline]
    fn sub_assign(&mut self, o: Vec2d) {
        self.0.subtract(o.0);
    }
}
impl std::ops::Add for Vec2d {
    type Output = Vec2d;
    #[inline]
    fn add(self, o: Vec2d) -> Vec2d {
        Vec2d(self.0.added(o.0))
    }
}
impl std::ops::Sub for Vec2d {
    type Output = Vec2d;
    #[inline]
    fn sub(self, o: Vec2d) -> Vec2d {
        Vec2d(self.0.subtracted(o.0))
    }
}
impl std::ops::Mul<f64> for Vec2d {
    type Output = Vec2d;
    #[inline]
    fn mul(self, s: f64) -> Vec2d {
        Vec2d(self.0.multiplied(s))
    }
}
impl std::ops::Mul<Vec2d> for f64 {
    type Output = Vec2d;
    #[inline]
    fn mul(self, v: Vec2d) -> Vec2d {
        Vec2d(v.0.multiplied(self))
    }
}
impl std::ops::Neg for Vec2d {
    type Output = Vec2d;
    #[inline]
    fn neg(self) -> Vec2d {
        self.reversed()
    }
}

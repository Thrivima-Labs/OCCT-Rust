//! gp_XY: two coordinates (ported from gp_XY.hxx).

use super::mat2d::Mat2d;
use crate::error::{Error, Result};
use crate::precision::REAL_SMALL as RESOLUTION;

/// gp_XY
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct XY {
    pub x: f64,
    pub y: f64,
}

impl XY {
    #[inline]
    pub const fn new(x: f64, y: f64) -> XY {
        XY { x, y }
    }
    /// gp_XY::SetCoord(Index, Xi), 1-based.
    #[inline]
    pub fn set_coord_index(&mut self, index: i32, xi: f64) -> Result<()> {
        match index {
            1 => self.x = xi,
            2 => self.y = xi,
            _ => return Err(Error::OutOfRange("gp_XY::SetCoord")),
        }
        Ok(())
    }
    #[inline]
    pub fn set_coord(&mut self, x: f64, y: f64) {
        self.x = x;
        self.y = y;
    }
    #[inline]
    pub fn set_x(&mut self, x: f64) {
        self.x = x;
    }
    #[inline]
    pub fn set_y(&mut self, y: f64) {
        self.y = y;
    }
    /// gp_XY::Coord(Index), 1-based.
    #[inline]
    pub fn coord_index(&self, index: i32) -> Result<f64> {
        match index {
            1 => Ok(self.x),
            2 => Ok(self.y),
            _ => Err(Error::OutOfRange("gp_XY::Coord")),
        }
    }
    #[inline]
    pub fn coord(&self) -> (f64, f64) {
        (self.x, self.y)
    }
    #[inline]
    pub fn x(&self) -> f64 {
        self.x
    }
    #[inline]
    pub fn y(&self) -> f64 {
        self.y
    }
    /// gp_XY::Modulus
    #[inline]
    pub fn modulus(self) -> f64 {
        self.square_modulus().sqrt()
    }
    /// gp_XY::SquareModulus
    #[inline]
    pub fn square_modulus(self) -> f64 {
        self.x * self.x + self.y * self.y
    }
    /// gp_XY::IsEqual
    #[inline]
    pub fn is_equal(&self, o: &XY, tol: f64) -> bool {
        (self.x - o.x).abs() < tol && (self.y - o.y).abs() < tol
    }
    /// gp_XY::Added
    #[inline]
    pub fn added(self, o: XY) -> XY {
        XY::new(self.x + o.x, self.y + o.y)
    }
    /// gp_XY::Crossed (the scalar z of the cross product)
    #[inline]
    pub fn crossed(self, o: XY) -> f64 {
        self.x * o.y - self.y * o.x
    }
    /// gp_XY::CrossMagnitude
    #[inline]
    pub fn cross_magnitude(self, r: XY) -> f64 {
        (self.x * r.y - self.y * r.x).abs()
    }
    /// gp_XY::CrossSquareMagnitude
    #[inline]
    pub fn cross_square_magnitude(self, r: XY) -> f64 {
        let z = self.x * r.y - self.y * r.x;
        z * z
    }
    /// gp_XY::Divide
    #[inline]
    pub fn divide(&mut self, s: f64) {
        self.x /= s;
        self.y /= s;
    }
    /// gp_XY::Divided
    #[inline]
    pub fn divided(self, s: f64) -> XY {
        XY::new(self.x / s, self.y / s)
    }
    /// gp_XY::Dot
    #[inline]
    pub fn dot(self, o: XY) -> f64 {
        self.x * o.x + self.y * o.y
    }
    /// gp_XY::Multiply(Scalar)
    #[inline]
    pub fn multiply(&mut self, s: f64) {
        self.x *= s;
        self.y *= s;
    }
    /// gp_XY::Multiply(gp_XY)
    #[inline]
    pub fn multiply_xy(&mut self, o: XY) {
        self.x *= o.x;
        self.y *= o.y;
    }
    /// gp_XY::Multiply(gp_Mat2d): self = M * self.
    #[inline]
    pub fn multiply_mat(&mut self, m: &Mat2d) {
        let a = &m.m;
        let xr = a[0][0] * self.x + a[0][1] * self.y;
        self.y = a[1][0] * self.x + a[1][1] * self.y;
        self.x = xr;
    }
    /// gp_XY::Multiplied(Scalar)
    #[inline]
    pub fn multiplied(self, s: f64) -> XY {
        XY::new(self.x * s, self.y * s)
    }
    /// gp_XY::Multiplied(gp_XY)
    #[inline]
    pub fn multiplied_xy(self, o: XY) -> XY {
        XY::new(self.x * o.x, self.y * o.y)
    }
    /// gp_XY::Multiplied(gp_Mat2d)
    #[inline]
    pub fn multiplied_mat(self, m: &Mat2d) -> XY {
        let a = &m.m;
        XY::new(
            a[0][0] * self.x + a[0][1] * self.y,
            a[1][0] * self.x + a[1][1] * self.y,
        )
    }
    /// gp_XY::Normalize; Err when the modulus is <= gp::Resolution().
    #[inline]
    pub fn normalize(&mut self) -> Result<()> {
        let d = self.modulus();
        if d <= RESOLUTION {
            return Err(Error::Construction(
                "gp_XY::Normalize() - vector has zero norm",
            ));
        }
        self.x /= d;
        self.y /= d;
        Ok(())
    }
    /// gp_XY::Normalize without the check (what a `No_Exception` build computes).
    #[inline]
    pub(crate) fn normalize_nc(&mut self) {
        let d = self.modulus();
        self.x /= d;
        self.y /= d;
    }
    /// gp_XY::Normalized
    #[inline]
    pub fn normalized(self) -> Result<XY> {
        let d = self.modulus();
        if d <= RESOLUTION {
            return Err(Error::Construction(
                "gp_XY::Normalized() - vector has zero norm",
            ));
        }
        Ok(XY::new(self.x / d, self.y / d))
    }
    /// gp_XY::Reverse
    #[inline]
    pub fn reverse(&mut self) {
        self.x = -self.x;
        self.y = -self.y;
    }
    /// gp_XY::Reversed
    #[inline]
    pub fn reversed(self) -> XY {
        XY::new(-self.x, -self.y)
    }
    /// gp_XY::SetLinearForm(A1, XY1, A2, XY2)
    #[inline]
    pub fn set_linear_form_a2(&mut self, a1: f64, v1: XY, a2: f64, v2: XY) {
        self.x = a1 * v1.x + a2 * v2.x;
        self.y = a1 * v1.y + a2 * v2.y;
    }
    /// gp_XY::SetLinearForm(A1, XY1, A2, XY2, XY3)
    #[inline]
    pub fn set_linear_form_a2_xy3(&mut self, a1: f64, v1: XY, a2: f64, v2: XY, v3: XY) {
        self.x = a1 * v1.x + a2 * v2.x + v3.x;
        self.y = a1 * v1.y + a2 * v2.y + v3.y;
    }
    /// gp_XY::SetLinearForm(A1, XY1, XY2)
    #[inline]
    pub fn set_linear_form_a1_xy2(&mut self, a1: f64, v1: XY, v2: XY) {
        self.x = a1 * v1.x + v2.x;
        self.y = a1 * v1.y + v2.y;
    }
    /// gp_XY::SetLinearForm(XY1, XY2)
    #[inline]
    pub fn set_linear_form(&mut self, v1: XY, v2: XY) {
        self.x = v1.x + v2.x;
        self.y = v1.y + v2.y;
    }
    /// gp_XY::Subtract
    #[inline]
    pub fn subtract(&mut self, o: XY) {
        self.x -= o.x;
        self.y -= o.y;
    }
    /// gp_XY::Subtracted
    #[inline]
    pub fn subtracted(self, o: XY) -> XY {
        XY::new(self.x - o.x, self.y - o.y)
    }
    #[inline]
    pub fn to_array(self) -> [f64; 2] {
        [self.x, self.y]
    }
}

/// gp_XY::Add (`+=`).
impl std::ops::AddAssign for XY {
    #[inline]
    fn add_assign(&mut self, o: XY) {
        self.x += o.x;
        self.y += o.y;
    }
}
impl std::ops::SubAssign for XY {
    #[inline]
    fn sub_assign(&mut self, o: XY) {
        self.subtract(o);
    }
}
impl std::ops::Add for XY {
    type Output = XY;
    #[inline]
    fn add(self, o: XY) -> XY {
        self.added(o)
    }
}
impl std::ops::Sub for XY {
    type Output = XY;
    #[inline]
    fn sub(self, o: XY) -> XY {
        self.subtracted(o)
    }
}
impl std::ops::Mul<f64> for XY {
    type Output = XY;
    #[inline]
    fn mul(self, s: f64) -> XY {
        self.multiplied(s)
    }
}
impl std::ops::Mul<XY> for f64 {
    type Output = XY;
    #[inline]
    fn mul(self, v: XY) -> XY {
        v.multiplied(self)
    }
}
impl std::ops::Neg for XY {
    type Output = XY;
    #[inline]
    fn neg(self) -> XY {
        self.reversed()
    }
}

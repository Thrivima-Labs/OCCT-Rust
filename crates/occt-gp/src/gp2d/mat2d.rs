//! gp_Mat2d: 2x2 matrix (ported from gp_Mat2d.hxx, gp_Mat2d.cxx).

use super::xy::XY;
use crate::error::{Error, Result};
use crate::precision::REAL_SMALL as RESOLUTION;

/// gp_Mat2d, row-major `m[row][col]`.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Mat2d {
    pub m: [[f64; 2]; 2],
}

impl Mat2d {
    pub const IDENTITY: Mat2d = Mat2d {
        m: [[1.0, 0.0], [0.0, 1.0]],
    };

    /// From the four coefficients, row by row.
    #[inline]
    pub const fn new(a11: f64, a12: f64, a21: f64, a22: f64) -> Mat2d {
        Mat2d {
            m: [[a11, a12], [a21, a22]],
        }
    }
    /// gp_Mat2d(Col1, Col2)
    #[inline]
    pub fn from_cols(c1: XY, c2: XY) -> Mat2d {
        Mat2d {
            m: [[c1.x, c2.x], [c1.y, c2.y]],
        }
    }
    /// gp_Mat2d::SetCol (1-based)
    pub fn set_col(&mut self, col: i32, v: XY) -> Result<()> {
        match col {
            1 => {
                self.m[0][0] = v.x;
                self.m[1][0] = v.y;
            }
            2 => {
                self.m[0][1] = v.x;
                self.m[1][1] = v.y;
            }
            _ => return Err(Error::OutOfRange("gp_Mat2d::SetCol() - invalid index")),
        }
        Ok(())
    }
    #[inline]
    pub fn set_cols(&mut self, c1: XY, c2: XY) {
        *self = Mat2d::from_cols(c1, c2);
    }
    #[inline]
    pub fn set_diagonal(&mut self, x1: f64, x2: f64) {
        self.m[0][0] = x1;
        self.m[1][1] = x2;
    }
    #[inline]
    pub fn set_identity(&mut self) {
        *self = Mat2d::IDENTITY;
    }
    /// gp_Mat2d::SetRotation
    #[inline]
    pub fn set_rotation(&mut self, ang: f64) {
        // GCC compiles this inline OCCT code to one glibc sincos call (see elclib::sin_cos).
        let (sin, cos) = crate::elclib::sin_cos(ang);
        self.m = [[cos, -sin], [sin, cos]];
    }
    /// gp_Mat2d::SetRow (1-based)
    pub fn set_row(&mut self, row: i32, v: XY) -> Result<()> {
        if !(1..=2).contains(&row) {
            return Err(Error::OutOfRange("gp_Mat2d::SetRow() - invalid index"));
        }
        self.m[(row - 1) as usize] = [v.x, v.y];
        Ok(())
    }
    #[inline]
    pub fn set_rows(&mut self, r1: XY, r2: XY) {
        self.m = [[r1.x, r1.y], [r2.x, r2.y]];
    }
    #[inline]
    pub fn set_scale(&mut self, s: f64) {
        self.m = [[s, 0.0], [0.0, s]];
    }
    /// gp_Mat2d::SetValue (1-based)
    pub fn set_value(&mut self, row: i32, col: i32, v: f64) -> Result<()> {
        *self.change_value(row, col)? = v;
        Ok(())
    }
    /// gp_Mat2d::Column (1-based)
    pub fn column(&self, col: i32) -> Result<XY> {
        match col {
            1 => Ok(XY::new(self.m[0][0], self.m[1][0])),
            2 => Ok(XY::new(self.m[0][1], self.m[1][1])),
            _ => Err(Error::OutOfRange("gp_Mat2d::Column() - invalid index")),
        }
    }
    /// gp_Mat2d::Determinant
    #[inline]
    pub fn determinant(&self) -> f64 {
        self.m[0][0] * self.m[1][1] - self.m[1][0] * self.m[0][1]
    }
    #[inline]
    pub fn diagonal(&self) -> XY {
        XY::new(self.m[0][0], self.m[1][1])
    }
    /// gp_Mat2d::Row (1-based)
    pub fn row(&self, row: i32) -> Result<XY> {
        if !(1..=2).contains(&row) {
            return Err(Error::OutOfRange("gp_Mat2d::Row() - invalid index"));
        }
        let r = self.m[(row - 1) as usize];
        Ok(XY::new(r[0], r[1]))
    }
    /// gp_Mat2d::Value (1-based)
    pub fn value(&self, row: i32, col: i32) -> Result<f64> {
        if !(1..=2).contains(&row) || !(1..=2).contains(&col) {
            return Err(Error::OutOfRange("gp_Mat2d::Value"));
        }
        Ok(self.m[(row - 1) as usize][(col - 1) as usize])
    }
    pub fn change_value(&mut self, row: i32, col: i32) -> Result<&mut f64> {
        if !(1..=2).contains(&row) || !(1..=2).contains(&col) {
            return Err(Error::OutOfRange("gp_Mat2d::ChangeValue"));
        }
        Ok(&mut self.m[(row - 1) as usize][(col - 1) as usize])
    }
    /// gp_Mat2d::IsSingular
    #[inline]
    pub fn is_singular(&self) -> bool {
        let mut d = self.determinant();
        if d < 0.0 {
            d = -d;
        }
        d <= RESOLUTION
    }
    /// gp_Mat2d::Add (`+=`)
    #[inline]
    pub fn add_mat(&mut self, o: &Mat2d) {
        for i in 0..2 {
            for j in 0..2 {
                self.m[i][j] += o.m[i][j];
            }
        }
    }
    #[inline]
    pub fn added(&self, o: &Mat2d) -> Mat2d {
        let mut r = *self;
        r.add_mat(o);
        r
    }
    /// gp_Mat2d::Divide (no check in OCCT 8.0.2)
    #[inline]
    pub fn divide(&mut self, s: f64) {
        for row in &mut self.m {
            for v in row {
                *v /= s;
            }
        }
    }
    #[inline]
    pub fn divided(&self, s: f64) -> Mat2d {
        let mut r = *self;
        r.divide(s);
        r
    }
    /// gp_Mat2d::Invert. gp_Mat2d.cxx defines `No_Standard_ConstructionError`: a singular matrix gives inf/NaN, no
    /// error (like OCCT). See [`Mat2d::try_inverted`].
    pub fn invert(&mut self) {
        let n00 = self.m[1][1];
        let n01 = -self.m[0][1];
        let n10 = -self.m[1][0];
        let n11 = self.m[0][0];
        let mut det = n00 * n11 - n01 * n10;
        det = 1.0 / det;
        self.m = [[n00 * det, n01 * det], [n10 * det, n11 * det]];
    }
    #[inline]
    pub fn inverted(&self) -> Mat2d {
        let mut r = *self;
        r.invert();
        r
    }
    /// Checked inverse: Err when |det| <= gp::Resolution() (the check gp_Mat2d.cxx compiles out).
    pub fn try_inverted(&self) -> Result<Mat2d> {
        let det = self.m[1][1] * self.m[0][0] - (-self.m[0][1]) * (-self.m[1][0]);
        if det.abs() <= RESOLUTION {
            return Err(Error::Construction(
                "gp_Mat2d::Invert() - matrix has zero determinant",
            ));
        }
        Ok(self.inverted())
    }
    /// gp_Mat2d::Multiply(gp_Mat2d): self = self * o.
    #[inline]
    pub fn multiply(&mut self, o: &Mat2d) {
        let a = self.m;
        let b = &o.m;
        let t00 = a[0][0] * b[0][0] + a[0][1] * b[1][0];
        let t10 = a[1][0] * b[0][0] + a[1][1] * b[1][0];
        self.m[0][1] = a[0][0] * b[0][1] + a[0][1] * b[1][1];
        self.m[1][1] = a[1][0] * b[0][1] + a[1][1] * b[1][1];
        self.m[0][0] = t00;
        self.m[1][0] = t10;
    }
    /// `M.Multiply(M)` as OCCT computes it when the argument aliases `this` (gp_Mat2d::Power, gp_Trsf2d::Power,
    /// gp_GTrsf2d::Power): OCCT writes `myMat[0][1]` before computing `myMat[1][1]`, which then reads the new
    /// `[0][1]` through the alias. Kept so powers match bit for bit.
    #[inline]
    pub(crate) fn square_aliased(&mut self) {
        let t00 = self.m[0][0] * self.m[0][0] + self.m[0][1] * self.m[1][0];
        let t10 = self.m[1][0] * self.m[0][0] + self.m[1][1] * self.m[1][0];
        self.m[0][1] = self.m[0][0] * self.m[0][1] + self.m[0][1] * self.m[1][1];
        self.m[1][1] = self.m[1][0] * self.m[0][1] + self.m[1][1] * self.m[1][1];
        self.m[0][0] = t00;
        self.m[1][0] = t10;
    }
    #[inline]
    pub fn multiplied(&self, o: &Mat2d) -> Mat2d {
        let mut r = *self;
        r.multiply(o);
        r
    }
    /// gp_Mat2d::PreMultiply: self = o * self.
    #[inline]
    pub fn pre_multiply(&mut self, o: &Mat2d) {
        let a = &o.m;
        let b = self.m;
        let t00 = a[0][0] * b[0][0] + a[0][1] * b[1][0];
        self.m[1][0] = a[1][0] * b[0][0] + a[1][1] * b[1][0];
        let t01 = a[0][0] * b[0][1] + a[0][1] * b[1][1];
        self.m[1][1] = a[1][0] * b[0][1] + a[1][1] * b[1][1];
        self.m[0][0] = t00;
        self.m[0][1] = t01;
    }
    #[inline]
    pub fn multiply_scalar(&mut self, s: f64) {
        for row in &mut self.m {
            for v in row {
                *v *= s;
            }
        }
    }
    #[inline]
    pub fn multiplied_scalar(&self, s: f64) -> Mat2d {
        let mut r = *self;
        r.multiply_scalar(s);
        r
    }
    /// gp_Mat2d::Power (negative powers invert, unchecked).
    pub fn power(&mut self, n: i32) {
        if n == 1 {
        } else if n == 0 {
            self.set_identity();
        } else if n == -1 {
            self.invert();
        } else {
            if n < 0 {
                self.invert();
            }
            let mut npower = n.abs() - 1;
            let mut temp = *self;
            loop {
                if npower % 2 != 0 {
                    self.multiply(&temp);
                }
                if npower == 1 {
                    break;
                }
                temp.square_aliased();
                npower /= 2;
            }
        }
    }
    #[inline]
    pub fn powered(&self, n: i32) -> Mat2d {
        let mut r = *self;
        r.power(n);
        r
    }
    #[inline]
    pub fn subtract(&mut self, o: &Mat2d) {
        for i in 0..2 {
            for j in 0..2 {
                self.m[i][j] -= o.m[i][j];
            }
        }
    }
    #[inline]
    pub fn subtracted(&self, o: &Mat2d) -> Mat2d {
        let mut r = *self;
        r.subtract(o);
        r
    }
    #[inline]
    pub fn transpose(&mut self) {
        let t = self.m[0][1];
        self.m[0][1] = self.m[1][0];
        self.m[1][0] = t;
    }
    #[inline]
    pub fn transposed(&self) -> Mat2d {
        let mut r = *self;
        r.transpose();
        r
    }
    /// The four coefficients row by row.
    #[inline]
    pub fn to_array(&self) -> [f64; 4] {
        [self.m[0][0], self.m[0][1], self.m[1][0], self.m[1][1]]
    }
}

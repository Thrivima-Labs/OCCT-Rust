//! gp_Mat: 3x3 matrix (ported from gp_Mat.hxx, gp_Mat.cxx).

use crate::error::{Error, Result};
use crate::precision::REAL_SMALL as RESOLUTION;
use crate::xyz::XYZ;

/// gp_Mat, row-major: `m[row][col]` (OCCT's `myMat`). OCCT's 1-based `Value(row, col)` is [`Mat::value`].
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Mat {
    pub m: [[f64; 3]; 3],
}

impl Mat {
    /// The identity (not OCCT's default constructor, which gives zeros: that is [`Mat::default`]).
    pub const IDENTITY: Mat = Mat { m: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]] };

    /// gp_Mat(a11..a33), row by row.
    #[allow(clippy::too_many_arguments)]
    #[inline]
    pub const fn new(a11: f64, a12: f64, a13: f64, a21: f64, a22: f64, a23: f64, a31: f64, a32: f64, a33: f64) -> Mat {
        Mat { m: [[a11, a12, a13], [a21, a22, a23], [a31, a32, a33]] }
    }
    /// gp_Mat(Col1, Col2, Col3)
    #[inline]
    pub fn from_cols(c1: XYZ, c2: XYZ, c3: XYZ) -> Mat {
        Mat { m: [[c1.x, c2.x, c3.x], [c1.y, c2.y, c3.y], [c1.z, c2.z, c3.z]] }
    }
    /// gp_Mat::SetCol (1-based)
    pub fn set_col(&mut self, col: i32, v: XYZ) -> Result<()> {
        if !(1..=3).contains(&col) {
            return Err(Error::OutOfRange("gp_Mat::SetCol"));
        }
        let c = (col - 1) as usize;
        self.m[0][c] = v.x;
        self.m[1][c] = v.y;
        self.m[2][c] = v.z;
        Ok(())
    }
    /// gp_Mat::SetCols
    #[inline]
    pub fn set_cols(&mut self, c1: XYZ, c2: XYZ, c3: XYZ) {
        *self = Mat::from_cols(c1, c2, c3);
    }
    /// gp_Mat::SetCross: the matrix of `v -> r ^ v`.
    pub fn set_cross(&mut self, r: XYZ) {
        let (x, y, z) = (r.x, r.y, r.z);
        let a = &mut self.m;
        a[0][0] = 0.0;
        a[1][1] = 0.0;
        a[2][2] = 0.0;
        a[0][1] = -z;
        a[0][2] = y;
        a[1][2] = -x;
        a[1][0] = z;
        a[2][0] = -y;
        a[2][1] = x;
    }
    /// gp_Mat::SetDiagonal
    #[inline]
    pub fn set_diagonal(&mut self, x1: f64, x2: f64, x3: f64) {
        self.m[0][0] = x1;
        self.m[1][1] = x2;
        self.m[2][2] = x3;
    }
    /// gp_Mat::SetDot: the matrix of `v -> r (r . v)`.
    pub fn set_dot(&mut self, r: XYZ) {
        let (x, y, z) = (r.x, r.y, r.z);
        let a = &mut self.m;
        a[0][0] = x * x;
        a[1][1] = y * y;
        a[2][2] = z * z;
        a[0][1] = x * y;
        a[0][2] = x * z;
        a[1][2] = y * z;
        a[1][0] = a[0][1];
        a[2][0] = a[0][2];
        a[2][1] = a[1][2];
    }
    /// gp_Mat::SetIdentity
    #[inline]
    pub fn set_identity(&mut self) {
        *self = Mat::IDENTITY;
    }
    /// gp_Mat::SetRotation; Err when the axis is null.
    pub fn set_rotation(&mut self, axis: XYZ, ang: f64) -> Result<()> {
        let v = axis.normalized()?;
        crate::trsf::set_rotation_normalized(self, v, ang);
        Ok(())
    }
    /// gp_Mat::SetRow (1-based)
    pub fn set_row(&mut self, row: i32, v: XYZ) -> Result<()> {
        if !(1..=3).contains(&row) {
            return Err(Error::OutOfRange("gp_Mat::SetRow"));
        }
        self.m[(row - 1) as usize] = [v.x, v.y, v.z];
        Ok(())
    }
    /// gp_Mat::SetRows
    #[inline]
    pub fn set_rows(&mut self, r1: XYZ, r2: XYZ, r3: XYZ) {
        self.m = [[r1.x, r1.y, r1.z], [r2.x, r2.y, r2.z], [r3.x, r3.y, r3.z]];
    }
    /// gp_Mat::SetScale
    #[inline]
    pub fn set_scale(&mut self, s: f64) {
        self.m = [[s, 0.0, 0.0], [0.0, s, 0.0], [0.0, 0.0, s]];
    }
    /// gp_Mat::SetValue (1-based)
    pub fn set_value(&mut self, row: i32, col: i32, v: f64) -> Result<()> {
        *self.change_value(row, col)? = v;
        Ok(())
    }
    /// gp_Mat::Column (1-based)
    pub fn column(&self, col: i32) -> Result<XYZ> {
        if !(1..=3).contains(&col) {
            return Err(Error::OutOfRange("gp_Mat::Column() - wrong index"));
        }
        let c = (col - 1) as usize;
        Ok(XYZ::new(self.m[0][c], self.m[1][c], self.m[2][c]))
    }
    /// Column without the range check (0-based).
    #[inline]
    pub(crate) fn col0(&self, c: usize) -> XYZ {
        XYZ::new(self.m[0][c], self.m[1][c], self.m[2][c])
    }
    /// gp_Mat::Determinant
    #[inline]
    pub fn determinant(&self) -> f64 {
        let [[a00, a01, a02], [a10, a11, a12], [a20, a21, a22]] = self.m;
        a00 * (a11 * a22 - a21 * a12) - a01 * (a10 * a22 - a20 * a12) + a02 * (a10 * a21 - a20 * a11)
    }
    /// gp_Mat::Diagonal
    #[inline]
    pub fn diagonal(&self) -> XYZ {
        XYZ::new(self.m[0][0], self.m[1][1], self.m[2][2])
    }
    /// gp_Mat::Row (1-based)
    pub fn row(&self, row: i32) -> Result<XYZ> {
        if !(1..=3).contains(&row) {
            return Err(Error::OutOfRange("gp_Mat::Row() - wrong index"));
        }
        let r = self.m[(row - 1) as usize];
        Ok(XYZ::new(r[0], r[1], r[2]))
    }
    /// gp_Mat::Value (1-based)
    pub fn value(&self, row: i32, col: i32) -> Result<f64> {
        if !(1..=3).contains(&row) || !(1..=3).contains(&col) {
            return Err(Error::OutOfRange("gp_Mat::Value"));
        }
        Ok(self.m[(row - 1) as usize][(col - 1) as usize])
    }
    /// gp_Mat::ChangeValue (1-based)
    pub fn change_value(&mut self, row: i32, col: i32) -> Result<&mut f64> {
        if !(1..=3).contains(&row) || !(1..=3).contains(&col) {
            return Err(Error::OutOfRange("gp_Mat::ChangeValue"));
        }
        Ok(&mut self.m[(row - 1) as usize][(col - 1) as usize])
    }
    /// gp_Mat::IsSingular
    #[inline]
    pub fn is_singular(&self) -> bool {
        let d = self.determinant();
        (if d < 0.0 { -d } else { d }) <= RESOLUTION
    }
    /// gp_Mat::Add (`+=`)
    #[inline]
    pub fn add_mat(&mut self, o: &Mat) {
        for i in 0..3 {
            for j in 0..3 {
                self.m[i][j] += o.m[i][j];
            }
        }
    }
    /// gp_Mat::Added
    #[inline]
    pub fn added(&self, o: &Mat) -> Mat {
        let mut r = *self;
        r.add_mat(o);
        r
    }
    /// gp_Mat::Divide; Err when |s| <= gp::Resolution().
    pub fn divide(&mut self, s: f64) -> Result<()> {
        if (if s < 0.0 { -s } else { s }) <= RESOLUTION {
            return Err(Error::Construction("gp_Mat : Divide by 0"));
        }
        let u = 1.0 / s;
        self.multiply_scalar(u);
        Ok(())
    }
    /// gp_Mat::Divided
    pub fn divided(&self, s: f64) -> Result<Mat> {
        let mut r = *self;
        r.divide(s)?;
        Ok(r)
    }
    /// gp_Mat::Invert. gp_Mat.cxx defines `No_Standard_ConstructionError`, so OCCT never raises here: a singular
    /// matrix gives infinities/NaN. The port does the same; use [`Mat::try_inverted`] for a checked inverse.
    pub fn invert(&mut self) {
        let [[a00, a01, a02], [a10, a11, a12], [a20, a21, a22]] = self.m;
        let adj00 = a11 * a22 - a12 * a21;
        let adj10 = a12 * a20 - a10 * a22;
        let adj20 = a10 * a21 - a11 * a20;
        let adj01 = a02 * a21 - a01 * a22;
        let adj11 = a00 * a22 - a02 * a20;
        let adj21 = a01 * a20 - a00 * a21;
        let adj02 = a01 * a12 - a02 * a11;
        let adj12 = a02 * a10 - a00 * a12;
        let adj22 = a00 * a11 - a01 * a10;
        let det = a00 * adj00 + a01 * adj10 + a02 * adj20;
        let inv = 1.0 / det;
        self.m = [
            [adj00 * inv, adj01 * inv, adj02 * inv],
            [adj10 * inv, adj11 * inv, adj12 * inv],
            [adj20 * inv, adj21 * inv, adj22 * inv],
        ];
    }
    /// gp_Mat::Inverted (unchecked, like OCCT; see [`Mat::invert`]).
    #[inline]
    pub fn inverted(&self) -> Mat {
        let mut r = *self;
        r.invert();
        r
    }
    /// Inverse with the check gp_Mat.cxx has but compiles out: Err when |det| <= gp::Resolution().
    pub fn try_inverted(&self) -> Result<Mat> {
        let [[a00, a01, a02], [a10, a11, a12], [a20, a21, a22]] = self.m;
        let det = a00 * (a11 * a22 - a12 * a21) + a01 * (a12 * a20 - a10 * a22) + a02 * (a10 * a21 - a11 * a20);
        if det.abs() <= RESOLUTION {
            return Err(Error::Construction("gp_Mat::Invert() - matrix has zero determinant"));
        }
        Ok(self.inverted())
    }
    /// gp_Mat::Multiply(gp_Mat): self = self * o.
    #[inline]
    pub fn multiply(&mut self, o: &Mat) {
        let a = &self.m;
        let b = &o.m;
        let mut t = [[0.0; 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                t[i][j] = a[i][0] * b[0][j] + a[i][1] * b[1][j] + a[i][2] * b[2][j];
            }
        }
        self.m = t;
    }
    /// gp_Mat::Multiplied(gp_Mat)
    #[inline]
    pub fn multiplied(&self, o: &Mat) -> Mat {
        let mut r = *self;
        r.multiply(o);
        r
    }
    /// gp_Mat::PreMultiply: self = o * self.
    #[inline]
    pub fn pre_multiply(&mut self, o: &Mat) {
        let a = &o.m;
        let b = &self.m;
        let mut t = [[0.0; 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                t[i][j] = a[i][0] * b[0][j] + a[i][1] * b[1][j] + a[i][2] * b[2][j];
            }
        }
        self.m = t;
    }
    /// gp_Mat::Multiply(Scalar)
    #[inline]
    pub fn multiply_scalar(&mut self, s: f64) {
        for row in &mut self.m {
            for v in row {
                *v *= s;
            }
        }
    }
    /// gp_Mat::Multiplied(Scalar)
    #[inline]
    pub fn multiplied_scalar(&self, s: f64) -> Mat {
        let mut r = *self;
        r.multiply_scalar(s);
        r
    }
    /// gp_Mat::Power (negative powers invert, unchecked like [`Mat::invert`]).
    pub fn power(&mut self, n: i32) {
        if n == 0 {
            self.set_identity();
            return;
        }
        if n == 1 {
            return;
        }
        if n == -1 {
            self.invert();
            return;
        }
        let negative = n < 0;
        if negative {
            self.invert();
        }
        let mut power = n.unsigned_abs();
        let mut base = *self;
        self.set_identity();
        while power > 0 {
            if power & 1 != 0 {
                self.multiply(&base);
            }
            let b = base;
            base.multiply(&b);
            power >>= 1;
        }
    }
    /// gp_Mat::Powered
    #[inline]
    pub fn powered(&self, n: i32) -> Mat {
        let mut r = *self;
        r.power(n);
        r
    }
    /// gp_Mat::Subtract
    #[inline]
    pub fn subtract(&mut self, o: &Mat) {
        for i in 0..3 {
            for j in 0..3 {
                self.m[i][j] -= o.m[i][j];
            }
        }
    }
    /// gp_Mat::Subtracted
    #[inline]
    pub fn subtracted(&self, o: &Mat) -> Mat {
        let mut r = *self;
        r.subtract(o);
        r
    }
    /// gp_Mat::Transpose
    #[inline]
    pub fn transpose(&mut self) {
        let m = &mut self.m;
        let t = m[0][1];
        m[0][1] = m[1][0];
        m[1][0] = t;
        let t = m[0][2];
        m[0][2] = m[2][0];
        m[2][0] = t;
        let t = m[1][2];
        m[1][2] = m[2][1];
        m[2][1] = t;
    }
    /// gp_Mat::Transposed
    #[inline]
    pub fn transposed(&self) -> Mat {
        let mut r = *self;
        r.transpose();
        r
    }
    /// The nine coefficients row by row.
    #[inline]
    pub fn to_array(&self) -> [f64; 9] {
        let m = &self.m;
        [m[0][0], m[0][1], m[0][2], m[1][0], m[1][1], m[1][2], m[2][0], m[2][1], m[2][2]]
    }
}

impl std::ops::Mul for Mat {
    type Output = Mat;
    #[inline]
    fn mul(self, o: Mat) -> Mat {
        self.multiplied(&o)
    }
}
impl std::ops::Mul<XYZ> for Mat {
    type Output = XYZ;
    #[inline]
    fn mul(self, v: XYZ) -> XYZ {
        v.multiplied_mat(&self)
    }
}

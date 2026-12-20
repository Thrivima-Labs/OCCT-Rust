//! gp_GTrsf2d: a general (affine) 2D transformation (ported from gp_GTrsf2d.hxx, gp_GTrsf2d.cxx).

use super::ax2d::Ax2d;
use super::mat2d::Mat2d;
use super::trsf2d::Trsf2d;
use super::xy::XY;
use crate::error::{Error, Result};
use crate::precision;
use crate::trsf::TrsfForm;

/// gp_GTrsf2d: `P' = M * P + loc` (with `M` scaled by `scale` unless the form is Other).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct GTrsf2d {
    pub(crate) matrix: Mat2d,
    pub(crate) loc: XY,
    pub(crate) shape: TrsfForm,
    pub(crate) scale: f64,
}

impl Default for GTrsf2d {
    fn default() -> Self {
        GTrsf2d::IDENTITY
    }
}

impl GTrsf2d {
    pub const IDENTITY: GTrsf2d = GTrsf2d {
        matrix: Mat2d::IDENTITY,
        loc: XY::new(0.0, 0.0),
        shape: TrsfForm::Identity,
        scale: 1.0,
    };

    #[inline]
    pub const fn new() -> GTrsf2d {
        GTrsf2d::IDENTITY
    }
    /// gp_GTrsf2d(gp_Trsf2d)
    #[inline]
    pub const fn from_trsf2d(t: &Trsf2d) -> GTrsf2d {
        GTrsf2d {
            matrix: t.matrix,
            loc: t.loc,
            shape: t.shape,
            scale: t.scale,
        }
    }
    /// gp_GTrsf2d(M, V): form Other, scale 0.
    #[inline]
    pub const fn from_mat_xy(m: Mat2d, v: XY) -> GTrsf2d {
        GTrsf2d {
            matrix: m,
            loc: v,
            shape: TrsfForm::Other,
            scale: 0.0,
        }
    }
    /// Restores an exact state.
    #[inline]
    pub const fn from_parts_unchecked(
        matrix: Mat2d,
        loc: XY,
        shape: TrsfForm,
        scale: f64,
    ) -> GTrsf2d {
        GTrsf2d {
            matrix,
            loc,
            shape,
            scale,
        }
    }
    /// gp_GTrsf2d::SetAffinity
    pub fn set_affinity(&mut self, a: &Ax2d, ratio: f64) {
        self.shape = TrsfForm::Other;
        self.scale = 0.0;
        let da = a.vdir.0.x;
        let db = a.vdir.0.y;
        self.matrix.m[0][0] = (1.0 - ratio) * da * da + ratio;
        self.matrix.m[1][1] = (1.0 - ratio) * db * db + ratio;
        self.matrix.m[0][1] = (1.0 - ratio) * da * db;
        self.matrix.m[1][0] = self.matrix.m[0][1];
        self.loc = a.loc.0;
        self.loc.reverse();
        self.loc.multiply_mat(&self.matrix);
        self.loc += a.loc.0;
    }
    /// gp_GTrsf2d::SetValue (1-based, column 3 = translation); sets the form to Other.
    pub fn set_value(&mut self, row: i32, col: i32, v: f64) -> Result<()> {
        if !(1..=2).contains(&row) || !(1..=3).contains(&col) {
            return Err(Error::OutOfRange("gp_GTrsf2d::SetValue"));
        }
        if col == 3 {
            self.loc.set_coord_index(row, v)?;
        } else {
            self.matrix.set_value(row, col, v)?;
        }
        self.shape = TrsfForm::Other;
        Ok(())
    }
    /// gp_GTrsf2d::SetTranslationPart
    pub fn set_translation_part(&mut self, c: XY) {
        use TrsfForm::*;
        self.loc = c;
        match self.shape {
            CompoundTrsf | Other | Translation => {}
            Identity => self.shape = Translation,
            _ => self.shape = CompoundTrsf,
        }
    }
    /// gp_GTrsf2d::SetTrsf2d
    #[inline]
    pub fn set_trsf2d(&mut self, t: &Trsf2d) {
        *self = GTrsf2d::from_trsf2d(t);
    }
    /// gp_GTrsf2d::SetVectorialPart
    #[inline]
    pub fn set_vectorial_part(&mut self, m: &Mat2d) {
        self.matrix = *m;
        self.shape = TrsfForm::Other;
        self.scale = 0.0;
    }
    #[inline]
    pub fn is_negative(&self) -> bool {
        self.matrix.determinant() < 0.0
    }
    #[inline]
    pub fn is_singular(&self) -> bool {
        self.matrix.is_singular()
    }
    #[inline]
    pub fn form(&self) -> TrsfForm {
        self.shape
    }
    #[inline]
    pub fn translation_part(&self) -> &XY {
        &self.loc
    }
    /// gp_GTrsf2d::VectorialPart (the stored matrix, without the scale).
    #[inline]
    pub fn vectorial_part(&self) -> &Mat2d {
        &self.matrix
    }
    /// gp_GTrsf2d::Value (1-based, column 3 = translation).
    pub fn value(&self, row: i32, col: i32) -> Result<f64> {
        if !(1..=2).contains(&row) || !(1..=3).contains(&col) {
            return Err(Error::OutOfRange("gp_GTrsf2d::Value"));
        }
        if col == 3 {
            return self.loc.coord_index(row);
        }
        let v = self.matrix.m[(row - 1) as usize][(col - 1) as usize];
        if self.shape == TrsfForm::Other {
            Ok(v)
        } else {
            Ok(self.scale * v)
        }
    }
    /// gp_GTrsf2d::Invert. Err where OCCT throws (a non-Other form whose matrix is not orthogonal, or a zero
    /// scale); a singular Other matrix gives inf/NaN like OCCT.
    pub fn invert(&mut self) -> Result<()> {
        if self.shape == TrsfForm::Other {
            self.matrix.invert();
            self.loc.multiply_mat(&self.matrix);
            self.loc.reverse();
        } else {
            let mut t = self.trsf2d()?;
            t.invert()?;
            self.set_trsf2d(&t);
        }
        Ok(())
    }
    #[inline]
    pub fn inverted(&self) -> Result<GTrsf2d> {
        let mut t = *self;
        t.invert()?;
        Ok(t)
    }
    /// gp_GTrsf2d::Multiply: self = self * t.
    pub fn multiply(&mut self, t: &GTrsf2d) -> Result<()> {
        if self.shape == TrsfForm::Other || t.shape == TrsfForm::Other {
            self.shape = TrsfForm::Other;
            self.loc += t.loc.multiplied_mat(&self.matrix);
            self.matrix.multiply(&t.matrix);
        } else {
            let mut t1 = self.trsf2d()?;
            let t2 = t.trsf2d()?;
            t1.multiply(&t2);
            *self = GTrsf2d::from_trsf2d(&t1);
        }
        Ok(())
    }
    #[inline]
    pub fn multiplied(&self, t: &GTrsf2d) -> Result<GTrsf2d> {
        let mut r = *self;
        r.multiply(t)?;
        Ok(r)
    }
    /// gp_GTrsf2d::PreMultiply: self = t * self.
    pub fn pre_multiply(&mut self, t: &GTrsf2d) -> Result<()> {
        if self.shape == TrsfForm::Other || t.shape == TrsfForm::Other {
            self.shape = TrsfForm::Other;
            self.loc.multiply_mat(&t.matrix);
            self.loc += t.loc;
            self.matrix.pre_multiply(&t.matrix);
        } else {
            let mut t1 = self.trsf2d()?;
            let t2 = t.trsf2d()?;
            t1.pre_multiply(&t2);
            *self = GTrsf2d::from_trsf2d(&t1);
        }
        Ok(())
    }
    /// gp_GTrsf2d::Power
    pub fn power(&mut self, n: i32) -> Result<()> {
        if n == 0 {
            self.scale = 1.0;
            self.shape = TrsfForm::Identity;
            self.matrix.set_identity();
            self.loc = XY::new(0.0, 0.0);
        } else if n == 1 {
        } else if n == -1 {
            self.invert()?;
        } else {
            if n < 0 {
                self.invert()?;
            }
            if self.shape == TrsfForm::Other {
                let mut np = n.abs() - 1;
                let mut temploc = self.loc;
                let mut tempmatrix = self.matrix;
                loop {
                    if np % 2 != 0 {
                        self.loc += temploc.multiplied_mat(&self.matrix);
                        self.matrix.multiply(&tempmatrix);
                    }
                    if np == 1 {
                        break;
                    }
                    temploc += temploc.multiplied_mat(&tempmatrix);
                    tempmatrix.square_aliased();
                    np /= 2;
                }
            } else {
                let mut t = self.trsf2d()?;
                t.power(n)?;
                self.set_trsf2d(&t);
            }
        }
        Ok(())
    }
    #[inline]
    pub fn powered(&self, n: i32) -> Result<GTrsf2d> {
        let mut t = *self;
        t.power(n)?;
        Ok(t)
    }
    /// gp_GTrsf2d::Transforms(gp_XY)
    #[inline]
    pub fn transforms(&self, c: &mut XY) {
        c.multiply_mat(&self.matrix);
        if self.shape != TrsfForm::Other && self.scale != 1.0 {
            c.multiply(self.scale);
        }
        *c += self.loc;
    }
    #[inline]
    pub fn transformed(&self, c: XY) -> XY {
        let mut r = c;
        self.transforms(&mut r);
        r
    }
    #[inline]
    pub fn transforms_coords(&self, x: &mut f64, y: &mut f64) {
        let mut c = XY::new(*x, *y);
        self.transforms(&mut c);
        *x = c.x;
        *y = c.y;
    }
    /// gp_GTrsf2d::Trsf2d: Err (thrown unconditionally by OCCT) for the Other form or a non-orthogonal matrix.
    pub fn trsf2d(&self) -> Result<Trsf2d> {
        let tol = precision::angular();
        let tol2 = 2.0 * tol;
        if self.shape == TrsfForm::Other {
            return Err(Error::Construction(
                "gp_GTrsf2d::Trsf2d() - non-orthogonal GTrsf2d(0)",
            ));
        }
        let m = &self.matrix.m;
        let v = m[0][0] * m[0][0] + m[1][0] * m[1][0];
        if (v - 1.0).abs() > tol2 {
            return Err(Error::Construction(
                "gp_GTrsf2d::Trsf2d() - non-orthogonal GTrsf2d(1)",
            ));
        }
        let v = m[0][1] * m[0][1] + m[1][1] * m[1][1];
        if (v - 1.0).abs() > tol2 {
            return Err(Error::Construction(
                "gp_GTrsf2d::Trsf2d() - non-orthogonal GTrsf2d(2)",
            ));
        }
        let v = m[0][0] * m[0][1] + m[1][0] * m[1][1];
        if v.abs() > tol {
            return Err(Error::Construction(
                "gp_GTrsf2d::Trsf2d() - non-orthogonal GTrsf2d(3)",
            ));
        }
        Ok(Trsf2d::from_parts_unchecked(
            self.scale,
            self.shape,
            self.matrix,
            self.loc,
        ))
    }
}

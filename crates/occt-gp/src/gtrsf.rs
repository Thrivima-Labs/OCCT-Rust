//! gp_GTrsf: a general (affine) 3D transformation (ported from gp_GTrsf.hxx, gp_GTrsf.cxx).

use crate::error::{Error, Result};
use crate::mat::Mat;
use crate::precision::REAL_SMALL as RESOLUTION;
use crate::trsf::{Trsf, TrsfForm};
use crate::{Ax1, Ax2, XYZ};

/// gp_GTrsf: `P' = M * P + loc`; for forms other than `Other`, M is stored without the scale like gp_Trsf.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct GTrsf {
    pub(crate) matrix: Mat,
    pub(crate) loc: XYZ,
    pub(crate) shape: TrsfForm,
    pub(crate) scale: f64,
}

impl Default for GTrsf {
    fn default() -> Self {
        GTrsf { matrix: Mat::IDENTITY, loc: XYZ::new(0., 0., 0.), shape: TrsfForm::Identity, scale: 1.0 }
    }
}

impl From<&Trsf> for GTrsf {
    /// gp_GTrsf(gp_Trsf)
    fn from(t: &Trsf) -> GTrsf {
        GTrsf { matrix: t.matrix, loc: t.loc, shape: t.shape, scale: t.scale }
    }
}

impl GTrsf {
    /// gp_GTrsf(): identity.
    #[inline]
    pub fn new() -> GTrsf {
        GTrsf::default()
    }
    /// gp_GTrsf(M, V): form Other.
    #[inline]
    pub const fn from_mat(m: Mat, v: XYZ) -> GTrsf {
        GTrsf { matrix: m, loc: v, shape: TrsfForm::Other, scale: 0.0 }
    }
    /// Restores an exact state.
    #[inline]
    pub const fn from_parts_unchecked(matrix: Mat, loc: XYZ, shape: TrsfForm, scale: f64) -> GTrsf {
        GTrsf { matrix, loc, shape, scale }
    }
    /// gp_GTrsf::SetAffinity(gp_Ax1): affinity of ratio `ratio` towards the axis.
    pub fn set_affinity_ax1(&mut self, a1: &Ax1, ratio: f64) {
        self.shape = TrsfForm::Other;
        self.scale = 0.0;
        self.matrix.set_dot(a1.vdir.0);
        self.matrix.multiply_scalar(1.0 - ratio);
        let m = self.matrix.m;
        self.matrix.set_diagonal(m[0][0] + ratio, m[1][1] + ratio, m[2][2] + ratio);
        self.loc = a1.loc.0;
        self.loc.reverse();
        self.loc.multiply_mat(&self.matrix);
        self.loc += a1.loc.0;
    }
    /// gp_GTrsf::SetAffinity(gp_Ax2): affinity of ratio `ratio` towards the plane. (OCCT computes the translation
    /// before adding the identity to the matrix.)
    pub fn set_affinity_ax2(&mut self, a2: &Ax2, ratio: f64) {
        self.shape = TrsfForm::Other;
        self.scale = 0.0;
        self.matrix.set_dot(a2.axis.vdir.0);
        self.matrix.multiply_scalar(ratio - 1.);
        self.loc = a2.axis.loc.0;
        self.loc.reverse();
        self.loc.multiply_mat(&self.matrix);
        let m = self.matrix.m;
        self.matrix.set_diagonal(m[0][0] + 1., m[1][1] + 1., m[2][2] + 1.);
    }
    /// gp_GTrsf::SetValue (1-based, column 4 = translation).
    pub fn set_value(&mut self, row: i32, col: i32, v: f64) -> Result<()> {
        if !(1..=3).contains(&row) || !(1..=4).contains(&col) {
            return Err(Error::OutOfRange("gp_GTrsf::SetValue"));
        }
        if col == 4 {
            self.loc.set_coord_index(row, v)?;
            if self.shape == TrsfForm::Identity {
                self.shape = TrsfForm::Translation;
            }
        } else {
            if self.shape != TrsfForm::Other && self.scale != 1.0 {
                self.matrix.multiply_scalar(self.scale);
            }
            self.matrix.set_value(row, col, v)?;
            self.shape = TrsfForm::Other;
            self.scale = 0.0;
        }
        Ok(())
    }
    /// gp_GTrsf::SetVectorialPart
    #[inline]
    pub fn set_vectorial_part(&mut self, m: &Mat) {
        self.matrix = *m;
        self.shape = TrsfForm::Other;
        self.scale = 0.0;
    }
    /// gp_GTrsf::SetTranslationPart
    pub fn set_translation_part(&mut self, c: &XYZ) {
        self.loc = *c;
        match self.shape {
            TrsfForm::CompoundTrsf | TrsfForm::Other | TrsfForm::Translation => {}
            TrsfForm::Identity => self.shape = TrsfForm::Translation,
            _ => self.shape = TrsfForm::CompoundTrsf,
        }
    }
    /// gp_GTrsf::SetTrsf
    #[inline]
    pub fn set_trsf(&mut self, t: &Trsf) {
        *self = GTrsf::from(t);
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
    /// gp_GTrsf::SetForm: CompoundTrsf when the (normalised) matrix is orthogonal within 1e-12, else Other; Err for a
    /// null determinant.
    pub fn set_form(&mut self) -> Result<()> {
        let tol = 1.0e-12;
        let mut m = self.matrix;
        let mut s = m.determinant();
        if s.abs() < RESOLUTION {
            return Err(Error::Construction("gp_GTrsf::SetForm, null determinant"));
        }
        if s > 0. {
            s = s.powf(1. / 3.);
        } else {
            s = -(-s).powf(1. / 3.);
        }
        m.divide(s)?;
        let mut tm = m;
        tm.transpose();
        tm.multiply(&m);
        tm.subtract(&Mat::IDENTITY);
        if self.shape == TrsfForm::Other {
            self.shape = TrsfForm::CompoundTrsf;
        }
        for row in &tm.m {
            for v in row {
                if v.abs() > tol {
                    self.shape = TrsfForm::Other;
                    return Ok(());
                }
            }
        }
        Ok(())
    }
    #[inline]
    pub fn translation_part(&self) -> &XYZ {
        &self.loc
    }
    #[inline]
    pub fn vectorial_part(&self) -> &Mat {
        &self.matrix
    }
    /// gp_GTrsf::Value (1-based, column 4 = translation).
    pub fn value(&self, row: i32, col: i32) -> Result<f64> {
        if !(1..=3).contains(&row) || !(1..=4).contains(&col) {
            return Err(Error::OutOfRange("gp_GTrsf::Value"));
        }
        if col == 4 {
            return self.loc.coord_index(row);
        }
        let v = self.matrix.m[(row - 1) as usize][(col - 1) as usize];
        Ok(if self.shape == TrsfForm::Other { v } else { self.scale * v })
    }
    /// gp_GTrsf::Invert (unchecked for a singular Other matrix, like gp_Mat::Invert).
    pub fn invert(&mut self) -> Result<()> {
        if self.shape == TrsfForm::Other {
            self.matrix.invert();
            self.loc.multiply_mat(&self.matrix);
            self.loc.reverse();
        } else {
            let mut t = self.trsf()?;
            t.invert()?;
            self.set_trsf(&t);
        }
        Ok(())
    }
    #[inline]
    pub fn inverted(&self) -> Result<GTrsf> {
        let mut t = *self;
        t.invert()?;
        Ok(t)
    }
    /// gp_GTrsf::Multiply: self = self * t.
    pub fn multiply(&mut self, t: &GTrsf) {
        if self.shape == TrsfForm::Other || t.shape == TrsfForm::Other {
            self.shape = TrsfForm::Other;
            self.loc += t.loc.multiplied_mat(&self.matrix);
            self.matrix.multiply(&t.matrix);
        } else {
            let mut t1 = self.as_trsf();
            t1.multiply(&t.as_trsf());
            *self = GTrsf::from(&t1);
        }
    }
    #[inline]
    pub fn multiplied(&self, t: &GTrsf) -> GTrsf {
        let mut r = *self;
        r.multiply(t);
        r
    }
    /// gp_GTrsf::PreMultiply: self = t * self.
    pub fn pre_multiply(&mut self, t: &GTrsf) {
        if self.shape == TrsfForm::Other || t.shape == TrsfForm::Other {
            self.shape = TrsfForm::Other;
            self.loc.multiply_mat(&t.matrix);
            self.loc += t.loc;
            self.matrix.pre_multiply(&t.matrix);
        } else {
            let mut t1 = self.as_trsf();
            t1.pre_multiply(&t.as_trsf());
            *self = GTrsf::from(&t1);
        }
    }
    /// gp_GTrsf::Power
    pub fn power(&mut self, n: i32) -> Result<()> {
        if n == 0 {
            self.scale = 1.;
            self.shape = TrsfForm::Identity;
            self.matrix.set_identity();
            self.loc = XYZ::new(0., 0., 0.);
        } else if n == 1 {
        } else if n == -1 {
            self.invert()?;
        } else if self.shape == TrsfForm::Other {
            // OCCT does not invert here for negative N: it computes the |N|-th power.
            let mut npower = n.abs() - 1;
            let mut temploc = self.loc;
            let mut tempmatrix = self.matrix;
            loop {
                if npower % 2 != 0 {
                    self.loc += temploc.multiplied_mat(&self.matrix);
                    self.matrix.multiply(&tempmatrix);
                }
                if npower == 1 {
                    break;
                }
                temploc += temploc.multiplied_mat(&tempmatrix);
                let tm = tempmatrix;
                tempmatrix.multiply(&tm);
                npower /= 2;
            }
        } else {
            let mut t = self.as_trsf();
            t.power(n)?;
            self.set_trsf(&t);
        }
        Ok(())
    }
    #[inline]
    pub fn powered(&self, n: i32) -> Result<GTrsf> {
        let mut t = *self;
        t.power(n)?;
        Ok(t)
    }
    /// gp_GTrsf::Transforms(gp_XYZ)
    #[inline]
    pub fn transforms(&self, c: &mut XYZ) {
        c.multiply_mat(&self.matrix);
        if self.shape != TrsfForm::Other && self.scale != 1.0 {
            c.multiply(self.scale);
        }
        *c += self.loc;
    }
    /// gp_GTrsf::Transforms(X, Y, Z)
    #[inline]
    pub fn transforms_coords(&self, x: &mut f64, y: &mut f64, z: &mut f64) {
        let mut c = XYZ::new(*x, *y, *z);
        self.transforms(&mut c);
        (*x, *y, *z) = (c.x, c.y, c.z);
    }
    #[inline]
    fn as_trsf(&self) -> Trsf {
        Trsf { shape: self.shape, scale: self.scale, matrix: self.matrix, loc: self.loc }
    }
    /// gp_GTrsf::Trsf: Err for the form Other (OCCT always throws here, even in release builds).
    pub fn trsf(&self) -> Result<Trsf> {
        if self.shape == TrsfForm::Other {
            return Err(Error::Construction("gp_GTrsf::Trsf() - non-orthogonal GTrsf"));
        }
        Ok(self.as_trsf())
    }
}

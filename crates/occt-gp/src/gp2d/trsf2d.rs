//! gp_Trsf2d: a non-degenerate 2D transformation (ported from gp_Trsf2d.hxx, gp_Trsf2d.cxx), plus
//! gp_Trsf(gp_Trsf2d) from gp_Trsf.cxx.

use super::ax2d::Ax2d;
use super::mat2d::Mat2d;
use super::pnt2d::Pnt2d;
use super::vec2d::Vec2d;
use super::xy::XY;
use crate::error::{Error, Result};
use crate::mat::Mat;
use crate::precision::REAL_SMALL as RESOLUTION;
use crate::trsf::{Trsf, TrsfForm};
use crate::xyz::XYZ;

/// gp_Trsf2d: `P' = scale * matrix * P + loc`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Trsf2d {
    pub(crate) scale: f64,
    pub(crate) shape: TrsfForm,
    pub(crate) matrix: Mat2d,
    pub(crate) loc: XY,
}

impl Default for Trsf2d {
    fn default() -> Self {
        Trsf2d::IDENTITY
    }
}

impl Trsf2d {
    pub const IDENTITY: Trsf2d = Trsf2d {
        scale: 1.0,
        shape: TrsfForm::Identity,
        matrix: Mat2d::IDENTITY,
        loc: XY::new(0.0, 0.0),
    };

    #[inline]
    pub const fn new() -> Trsf2d {
        Trsf2d::IDENTITY
    }
    /// Restores an exact state: scale, form, matrix (without the scale), translation.
    #[inline]
    pub const fn from_parts_unchecked(
        scale: f64,
        shape: TrsfForm,
        matrix: Mat2d,
        loc: XY,
    ) -> Trsf2d {
        Trsf2d {
            scale,
            shape,
            matrix,
            loc,
        }
    }
    /// gp_Trsf2d(gp_Trsf): keeps the XY part.
    pub fn from_trsf(t: &Trsf) -> Trsf2d {
        let m = &t.matrix.m;
        Trsf2d {
            scale: t.scale,
            shape: t.shape,
            matrix: Mat2d::new(m[0][0], m[0][1], m[1][0], m[1][1]),
            loc: XY::new(t.loc.x, t.loc.y),
        }
    }
    /// gp_Trsf2d::SetMirror(gp_Pnt2d)
    #[inline]
    pub fn set_mirror(&mut self, p: &Pnt2d) {
        self.shape = TrsfForm::PntMirror;
        self.scale = -1.0;
        self.matrix.set_identity();
        self.loc = p.0;
        self.loc.multiply(2.0);
    }
    /// gp_Trsf2d::SetMirror(gp_Ax2d). Note OCCT stores scale -1 with a reflection matrix for this form.
    pub fn set_mirror_ax2d(&mut self, a: &Ax2d) {
        self.shape = TrsfForm::Ax1Mirror;
        self.scale = -1.0;
        let vx = a.vdir.0.x;
        let vy = a.vdir.0.y;
        let x0 = a.loc.0.x;
        let y0 = a.loc.0.y;
        self.matrix.set_cols(
            XY::new(1.0 - 2.0 * vx * vx, -2.0 * vx * vy),
            XY::new(-2.0 * vx * vy, 1.0 - 2.0 * vy * vy),
        );
        self.loc.set_coord(
            -2.0 * ((vx * vx - 1.0) * x0 + (vx * vy * y0)),
            -2.0 * ((vx * vy * x0) + (vy * vy - 1.0) * y0),
        );
    }
    /// gp_Trsf2d::SetRotation
    #[inline]
    pub fn set_rotation(&mut self, p: &Pnt2d, ang: f64) {
        self.shape = TrsfForm::Rotation;
        self.scale = 1.0;
        self.loc = p.0;
        self.loc.reverse();
        self.matrix.set_rotation(ang);
        self.loc.multiply_mat(&self.matrix);
        self.loc += p.0;
    }
    /// gp_Trsf2d::SetScale (no check in OCCT 8.0.2).
    #[inline]
    pub fn set_scale(&mut self, p: &Pnt2d, s: f64) {
        self.shape = TrsfForm::Scale;
        self.scale = s;
        self.matrix.set_identity();
        self.loc = p.0;
        self.loc.multiply(1.0 - s);
    }
    /// gp_Trsf2d::SetTransformation(FromA1, ToA2)
    pub fn set_transformation(&mut self, from: &Ax2d, to: &Ax2d) {
        self.shape = TrsfForm::CompoundTrsf;
        self.scale = 1.0;
        let v1 = to.vdir.0;
        let v2 = XY::new(-v1.y, v1.x);
        self.matrix.set_cols(v1, v2);
        self.loc = to.loc.0;
        self.matrix.transpose();
        self.loc.multiply_mat(&self.matrix);
        self.loc.reverse();
        let v3 = from.vdir.0;
        let v4 = XY::new(-v3.y, v3.x);
        let ma1 = Mat2d::from_cols(v3, v4);
        let mut ma1loc = from.loc.0;
        ma1loc.multiply_mat(&self.matrix);
        self.loc += ma1loc;
        self.matrix.multiply(&ma1);
    }
    /// gp_Trsf2d::SetTransformation(ToA2)
    pub fn set_transformation_to(&mut self, a: &Ax2d) {
        self.shape = TrsfForm::CompoundTrsf;
        self.scale = 1.0;
        let v1 = a.vdir.0;
        let v2 = XY::new(-v1.y, v1.x);
        self.matrix.set_cols(v1, v2);
        self.loc = a.loc.0;
        self.matrix.transpose();
        self.loc.multiply_mat(&self.matrix);
        self.loc.reverse();
    }
    #[inline]
    pub fn set_translation(&mut self, v: &Vec2d) {
        self.shape = TrsfForm::Translation;
        self.scale = 1.0;
        self.matrix.set_identity();
        self.loc = v.0;
    }
    #[inline]
    pub fn set_translation_2p(&mut self, p1: &Pnt2d, p2: &Pnt2d) {
        self.shape = TrsfForm::Translation;
        self.scale = 1.0;
        self.matrix.set_identity();
        self.loc = p2.0.subtracted(p1.0);
    }
    /// gp_Trsf2d::SetTranslationPart
    pub fn set_translation_part(&mut self, v: &Vec2d) {
        use TrsfForm::*;
        self.loc = v.0;
        if self.loc.x.abs() <= RESOLUTION && self.loc.y.abs() <= RESOLUTION {
            match self.shape {
                Identity | PntMirror | Scale | Rotation | Ax1Mirror => {}
                Translation => self.shape = Identity,
                _ => self.shape = CompoundTrsf,
            }
        } else {
            match self.shape {
                Translation | Scale | PntMirror => {}
                Identity => self.shape = Translation,
                _ => self.shape = CompoundTrsf,
            }
        }
    }
    /// gp_Trsf2d::SetScaleFactor (no check in OCCT 8.0.2).
    pub fn set_scale_factor(&mut self, s: f64) {
        use TrsfForm::*;
        if s == 1.0 {
            let x = self.loc.x.abs();
            let y = self.loc.y.abs();
            if x <= RESOLUTION && y <= RESOLUTION {
                match self.shape {
                    Identity | Rotation => {}
                    Scale => self.shape = Identity,
                    PntMirror => self.shape = Translation,
                    _ => self.shape = CompoundTrsf,
                }
            } else {
                match self.shape {
                    Identity | Rotation | Scale => {}
                    PntMirror => self.shape = Translation,
                    _ => self.shape = CompoundTrsf,
                }
            }
        } else if s == -1.0 {
            match self.shape {
                PntMirror | Ax1Mirror => {}
                Identity | Scale => self.shape = PntMirror,
                _ => self.shape = CompoundTrsf,
            }
        } else {
            match self.shape {
                Scale => {}
                Identity | Translation | PntMirror => self.shape = Scale,
                _ => self.shape = CompoundTrsf,
            }
        }
        self.scale = s;
    }
    /// gp_Trsf2d::IsNegative (determinant of the matrix part, not the scale)
    #[inline]
    pub fn is_negative(&self) -> bool {
        self.matrix.determinant() < 0.0
    }
    #[inline]
    pub fn form(&self) -> TrsfForm {
        self.shape
    }
    #[inline]
    pub fn scale_factor(&self) -> f64 {
        self.scale
    }
    #[inline]
    pub fn translation_part(&self) -> &XY {
        &self.loc
    }
    /// gp_Trsf2d::VectorialPart
    pub fn vectorial_part(&self) -> Mat2d {
        if self.scale == 1.0 {
            return self.matrix;
        }
        let mut m = self.matrix;
        if self.shape == TrsfForm::Scale || self.shape == TrsfForm::PntMirror {
            m.set_diagonal(
                self.matrix.m[0][0] * self.scale,
                self.matrix.m[1][1] * self.scale,
            );
        } else {
            m.multiply_scalar(self.scale);
        }
        m
    }
    #[inline]
    pub fn h_vectorial_part(&self) -> &Mat2d {
        &self.matrix
    }
    /// gp_Trsf2d::RotationPart: atan2(m21, m11).
    #[inline]
    pub fn rotation_part(&self) -> f64 {
        self.matrix.m[1][0].atan2(self.matrix.m[0][0])
    }
    /// gp_Trsf2d::Value(Row, Col), 1-based, Col 3 = translation.
    pub fn value(&self, row: i32, col: i32) -> Result<f64> {
        if !(1..=2).contains(&row) || !(1..=3).contains(&col) {
            return Err(Error::OutOfRange("gp_Trsf2d::Value"));
        }
        if col < 3 {
            Ok(self.scale * self.matrix.m[(row - 1) as usize][(col - 1) as usize])
        } else {
            self.loc.coord_index(row)
        }
    }
    /// gp_Trsf2d::Invert. Err when the scale is null.
    pub fn invert(&mut self) -> Result<()> {
        use TrsfForm::*;
        match self.shape {
            Identity => {}
            Translation | PntMirror => self.loc.reverse(),
            Scale => {
                if self.scale.abs() <= RESOLUTION {
                    return Err(Error::Construction(
                        "gp_Trsf2d::Invert() - transformation has zero scale",
                    ));
                }
                self.scale = 1.0 / self.scale;
                self.loc.multiply(-self.scale);
            }
            _ => {
                if self.scale.abs() <= RESOLUTION {
                    return Err(Error::Construction(
                        "gp_Trsf2d::Invert() - transformation has zero scale",
                    ));
                }
                self.scale = 1.0 / self.scale;
                self.matrix.transpose();
                self.loc.multiply_mat(&self.matrix);
                self.loc.multiply(-self.scale);
            }
        }
        Ok(())
    }
    #[inline]
    pub fn inverted(&self) -> Result<Trsf2d> {
        let mut t = *self;
        t.invert()?;
        Ok(t)
    }
    #[inline]
    pub fn multiplied(&self, t: &Trsf2d) -> Trsf2d {
        let mut r = *self;
        r.multiply(t);
        r
    }
    /// gp_Trsf2d::Multiply: self = self * t. (Rotation x Rotation tests *this* translation for zero, as OCCT does.)
    pub fn multiply(&mut self, t: &Trsf2d) {
        use TrsfForm::*;
        let s = self.shape;
        let ts = t.shape;
        let rot_like = |f: TrsfForm| matches!(f, CompoundTrsf | Rotation | Ax1Mirror);
        let scale_like = |f: TrsfForm| matches!(f, Scale | PntMirror);
        if ts == Identity {
        } else if s == Identity {
            *self = *t;
        } else if s == Rotation && ts == Rotation {
            if self.loc.x != 0.0 || self.loc.y != 0.0 {
                self.loc += t.loc.multiplied_mat(&self.matrix);
            }
            self.matrix.multiply(&t.matrix);
        } else if s == Translation && ts == Translation {
            self.loc += t.loc;
        } else if s == Scale && ts == Scale {
            self.loc += t.loc.multiplied(self.scale);
            self.scale *= t.scale;
        } else if s == PntMirror && ts == PntMirror {
            self.scale = 1.0;
            self.shape = Translation;
            self.loc += t.loc.reversed();
        } else if s == Ax1Mirror && ts == Ax1Mirror {
            self.shape = Rotation;
            let mut tloc = t.loc;
            tloc.multiply_mat(&self.matrix);
            tloc.multiply(self.scale);
            self.scale *= t.scale;
            self.loc += tloc;
            self.matrix.multiply(&t.matrix);
        } else if rot_like(s) && ts == Translation {
            let mut tloc = t.loc;
            tloc.multiply_mat(&self.matrix);
            if self.scale != 1.0 {
                tloc.multiply(self.scale);
            }
            self.loc += tloc;
        } else if scale_like(s) && ts == Translation {
            let mut tloc = t.loc;
            tloc.multiply(self.scale);
            self.loc += tloc;
        } else if s == Translation && rot_like(ts) {
            self.shape = CompoundTrsf;
            self.scale = t.scale;
            self.loc += t.loc;
            self.matrix = t.matrix;
        } else if s == Translation && scale_like(ts) {
            self.shape = ts;
            self.loc += t.loc;
            self.scale = t.scale;
        } else if scale_like(s) && scale_like(ts) {
            self.shape = CompoundTrsf;
            let mut tloc = t.loc;
            tloc.multiply(self.scale);
            self.loc += tloc;
            self.scale *= t.scale;
        } else if rot_like(s) && scale_like(ts) {
            self.shape = CompoundTrsf;
            let mut tloc = t.loc;
            tloc.multiply_mat(&self.matrix);
            if self.scale == 1.0 {
                self.scale = t.scale;
            } else {
                tloc.multiply(self.scale);
                self.scale *= t.scale;
            }
            self.loc += tloc;
        } else if rot_like(ts) && scale_like(s) {
            self.shape = CompoundTrsf;
            let mut tloc = t.loc;
            tloc.multiply(self.scale);
            self.scale *= t.scale;
            self.loc += tloc;
            self.matrix = t.matrix;
        } else {
            self.shape = CompoundTrsf;
            let mut tloc = t.loc;
            tloc.multiply_mat(&self.matrix);
            if self.scale != 1.0 {
                tloc.multiply(self.scale);
                self.scale *= t.scale;
            } else {
                self.scale = t.scale;
            }
            self.loc += tloc;
            self.matrix.multiply(&t.matrix);
        }
    }
    /// gp_Trsf2d::PreMultiply: self = t * self.
    // OCCT's branch table is kept as written, including branches with the same body.
    #[allow(clippy::if_same_then_else)]
    pub fn pre_multiply(&mut self, t: &Trsf2d) {
        use TrsfForm::*;
        let s = self.shape;
        let ts = t.shape;
        let rot_like = |f: TrsfForm| matches!(f, CompoundTrsf | Rotation | Ax1Mirror);
        let scale_like = |f: TrsfForm| matches!(f, Scale | PntMirror);
        if ts == Identity {
        } else if s == Identity {
            *self = *t;
        } else if s == Rotation && ts == Rotation {
            self.loc.multiply_mat(&t.matrix);
            self.loc += t.loc;
            self.matrix.pre_multiply(&t.matrix);
        } else if s == Translation && ts == Translation {
            self.loc += t.loc;
        } else if s == Scale && ts == Scale {
            self.loc.multiply(t.scale);
            self.loc += t.loc;
            self.scale *= t.scale;
        } else if s == PntMirror && ts == PntMirror {
            self.scale = 1.0;
            self.shape = Translation;
            self.loc.reverse();
            self.loc += t.loc;
        } else if s == Ax1Mirror && ts == Ax1Mirror {
            self.shape = Rotation;
            self.loc.multiply_mat(&t.matrix);
            self.loc.multiply(t.scale);
            self.scale *= t.scale;
            self.loc += t.loc;
            self.matrix.pre_multiply(&t.matrix);
        } else if (rot_like(s) || scale_like(s)) && ts == Translation {
            self.loc += t.loc;
        } else if s == Translation && rot_like(ts) {
            self.shape = CompoundTrsf;
            self.matrix = t.matrix;
            if t.scale == 1.0 {
                self.loc.multiply_mat(&t.matrix);
            } else {
                self.scale = t.scale;
                self.loc.multiply_mat(&self.matrix);
                self.loc.multiply(self.scale);
            }
            self.loc += t.loc;
        } else if scale_like(ts) && s == Translation {
            self.loc.multiply(t.scale);
            self.loc += t.loc;
            self.scale = t.scale;
            self.shape = ts;
        } else if scale_like(s) && scale_like(ts) {
            self.shape = CompoundTrsf;
            self.loc.multiply(t.scale);
            self.loc += t.loc;
            self.scale *= t.scale;
        } else if rot_like(s) && scale_like(ts) {
            self.shape = CompoundTrsf;
            self.loc.multiply(t.scale);
            self.loc += t.loc;
            self.scale *= t.scale;
        } else if rot_like(ts) && scale_like(s) {
            self.shape = CompoundTrsf;
            self.matrix = t.matrix;
            if t.scale == 1.0 {
                self.loc.multiply_mat(&t.matrix);
            } else {
                self.loc.multiply_mat(&self.matrix);
                self.loc.multiply(t.scale);
                self.scale *= t.scale;
            }
            self.loc += t.loc;
        } else {
            self.shape = CompoundTrsf;
            self.loc.multiply_mat(&t.matrix);
            if t.scale != 1.0 {
                self.loc.multiply(t.scale);
                self.scale *= t.scale;
            }
            self.loc += t.loc;
            self.matrix.pre_multiply(&t.matrix);
        }
    }
    /// gp_Trsf2d::Power. Err only where Invert would.
    pub fn power(&mut self, n: i32) -> Result<()> {
        use TrsfForm::*;
        if self.shape == Identity {
            return Ok(());
        }
        if n == 0 {
            self.scale = 1.0;
            self.shape = Identity;
            self.matrix.set_identity();
            self.loc = XY::new(0.0, 0.0);
        } else if n == 1 {
        } else if n == -1 {
            self.invert()?;
        } else {
            if n < 0 {
                self.invert()?;
            }
            let odd = |k: i32| k % 2 != 0;
            match self.shape {
                Translation => {
                    let mut np = n.abs() - 1;
                    let mut temploc = self.loc;
                    loop {
                        if odd(np) {
                            self.loc += temploc;
                        }
                        if np == 1 {
                            break;
                        }
                        temploc += temploc;
                        np /= 2;
                    }
                }
                Scale => {
                    let mut np = n.abs() - 1;
                    let mut temploc = self.loc;
                    let mut tempscale = self.scale;
                    loop {
                        if odd(np) {
                            self.loc += temploc.multiplied(self.scale);
                            self.scale *= tempscale;
                        }
                        if np == 1 {
                            break;
                        }
                        temploc += temploc.multiplied(tempscale);
                        tempscale *= tempscale;
                        np /= 2;
                    }
                }
                Rotation => {
                    let mut np = n.abs() - 1;
                    let mut tempmatrix = self.matrix;
                    if self.loc.x == 0.0 && self.loc.y == 0.0 {
                        loop {
                            if odd(np) {
                                self.matrix.multiply(&tempmatrix);
                            }
                            if np == 1 {
                                break;
                            }
                            tempmatrix.square_aliased();
                            np /= 2;
                        }
                    } else {
                        let mut temploc = self.loc;
                        loop {
                            if odd(np) {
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
                    }
                }
                PntMirror | Ax1Mirror => {
                    if n % 2 == 0 {
                        self.shape = Identity;
                        self.scale = 1.0;
                        self.matrix.set_identity();
                        self.loc.set_coord(0.0, 0.0);
                    }
                }
                _ => {
                    self.shape = CompoundTrsf;
                    let mut np = n.abs() - 1;
                    let (d1, d2) = (
                        self.scale * self.matrix.m[0][0],
                        self.scale * self.matrix.m[1][1],
                    );
                    self.matrix.set_diagonal(d1, d2);
                    let mut temploc = self.loc;
                    let mut tempscale = self.scale;
                    let mut tempmatrix = self.matrix;
                    loop {
                        if odd(np) {
                            self.loc += temploc.multiplied_mat(&self.matrix).multiplied(self.scale);
                            self.scale *= tempscale;
                            self.matrix.multiply(&tempmatrix);
                        }
                        if np == 1 {
                            break;
                        }
                        tempscale *= tempscale;
                        temploc += temploc.multiplied_mat(&tempmatrix).multiplied(tempscale);
                        tempmatrix.square_aliased();
                        np /= 2;
                    }
                }
            }
        }
        Ok(())
    }
    #[inline]
    pub fn powered(&self, n: i32) -> Result<Trsf2d> {
        let mut t = *self;
        t.power(n)?;
        Ok(t)
    }
    /// gp_Trsf2d::Transforms(X, Y)
    #[inline]
    pub fn transforms_coords(&self, x: &mut f64, y: &mut f64) {
        let mut c = XY::new(*x, *y);
        self.transforms(&mut c);
        *x = c.x;
        *y = c.y;
    }
    /// gp_Trsf2d::Transforms(gp_XY)
    #[inline]
    pub fn transforms(&self, c: &mut XY) {
        c.multiply_mat(&self.matrix);
        if self.scale != 1.0 {
            c.multiply(self.scale);
        }
        *c += self.loc;
    }
    /// gp_Trsf2d::SetValues: Err when |det| < gp::Resolution().
    pub fn set_values(
        &mut self,
        a11: f64,
        a12: f64,
        a13: f64,
        a21: f64,
        a22: f64,
        a23: f64,
    ) -> Result<()> {
        let col1 = XY::new(a11, a21);
        let col2 = XY::new(a12, a22);
        let col3 = XY::new(a13, a23);
        let mut m = Mat2d::from_cols(col1, col2);
        let mut s = m.determinant();
        if s.abs() < RESOLUTION {
            return Err(Error::Construction(
                "gp_Trsf2d::SetValues, null determinant",
            ));
        }
        if s > 0.0 {
            s = s.sqrt();
        } else {
            s = (-s).sqrt();
        }
        m.divide(s);
        self.scale = s;
        self.shape = TrsfForm::CompoundTrsf;
        self.matrix = m;
        self.orthogonalize();
        self.loc = col3;
        Ok(())
    }
    /// gp_Trsf2d::Orthogonalize (protected in OCCT).
    pub(crate) fn orthogonalize(&mut self) {
        let mut tm = self.matrix;
        let mut v1 = XY::new(tm.m[0][0], tm.m[1][0]);
        let mut v2 = XY::new(tm.m[0][1], tm.m[1][1]);
        v1.normalize_nc();
        v2 -= v1 * v2.dot(v1);
        v2.normalize_nc();
        tm.set_cols(v1, v2);
        let mut v1 = XY::new(tm.m[0][0], tm.m[0][1]);
        let mut v2 = XY::new(tm.m[1][0], tm.m[1][1]);
        v1.normalize_nc();
        v2 -= v1 * v2.dot(v1);
        v2.normalize_nc();
        tm.set_rows(v1, v2);
        self.matrix = tm;
    }
}

impl std::ops::Mul for Trsf2d {
    type Output = Trsf2d;
    #[inline]
    fn mul(self, t: Trsf2d) -> Trsf2d {
        self.multiplied(&t)
    }
}

impl Trsf {
    /// gp_Trsf(gp_Trsf2d): the 2D transformation in the XY plane (an Ax1Mirror becomes a rotation-like matrix
    /// `-M` with scale 1, as OCCT does).
    pub fn from_trsf2d(t: &Trsf2d) -> Trsf {
        let m2 = &t.matrix.m;
        let mut matrix = Mat::default();
        matrix.m[0][0] = m2[0][0];
        matrix.m[0][1] = m2[0][1];
        matrix.m[1][0] = m2[1][0];
        matrix.m[1][1] = m2[1][1];
        matrix.m[2][2] = 1.0;
        let mut scale = t.scale;
        if t.shape == TrsfForm::Ax1Mirror {
            scale = 1.0;
            matrix.multiply_scalar(-1.0);
        }
        Trsf::from_parts_unchecked(scale, t.shape, matrix, XYZ::new(t.loc.x, t.loc.y, 0.0))
    }
}

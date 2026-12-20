//! gp_Trsf: a non-degenerate 3D transformation (rotation, translation, mirror, scale and their compositions),
//! ported from gp_Trsf.hxx, gp_Trsf.cxx and gp_TrsfForm.hxx. The quaternion forms (SetRotation(gp_Quaternion),
//! GetRotation, ...) are in quaternion.rs, the conversion from gp_Trsf2d in trsf2d.rs.

use crate::ax1::Ax1;
use crate::ax2::Ax2;
use crate::ax3::Ax3;
use crate::error::{Error, Result};
use crate::mat::Mat;
use crate::precision::REAL_SMALL as RESOLUTION;
use crate::xyz::{Pnt, Vec3, XYZ};

/// gp_TrsfForm
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
#[repr(i32)]
pub enum TrsfForm {
    #[default]
    Identity = 0,
    Rotation = 1,
    Translation = 2,
    PntMirror = 3,
    Ax1Mirror = 4,
    Ax2Mirror = 5,
    Scale = 6,
    CompoundTrsf = 7,
    Other = 8,
}

impl TrsfForm {
    /// From OCCT's enum value.
    pub fn from_i32(v: i32) -> Option<TrsfForm> {
        use TrsfForm::*;
        Some(match v {
            0 => Identity,
            1 => Rotation,
            2 => Translation,
            3 => PntMirror,
            4 => Ax1Mirror,
            5 => Ax2Mirror,
            6 => Scale,
            7 => CompoundTrsf,
            8 => Other,
            _ => return None,
        })
    }
}

/// gp_Trsf: `P' = scale * matrix * P + loc`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Trsf {
    pub(crate) scale: f64,
    pub(crate) shape: TrsfForm,
    pub(crate) matrix: Mat,
    pub(crate) loc: XYZ,
}

impl Default for Trsf {
    fn default() -> Self {
        Trsf::IDENTITY
    }
}

#[inline]
fn is_odd(n: i32) -> bool {
    n % 2 != 0
}

impl Trsf {
    pub const IDENTITY: Trsf = Trsf { scale: 1.0, shape: TrsfForm::Identity, matrix: Mat::IDENTITY, loc: XYZ::new(0., 0., 0.) };

    /// gp_Trsf(): identity.
    #[inline]
    pub const fn new() -> Trsf {
        Trsf::IDENTITY
    }
    /// Restores an exact state: scale, form, matrix (without the scale) and translation.
    #[inline]
    pub const fn from_parts_unchecked(scale: f64, shape: TrsfForm, matrix: Mat, loc: XYZ) -> Trsf {
        Trsf { scale, shape, matrix, loc }
    }
    /// A rotation (gp_Trsf + SetRotation(A1, Ang)).
    #[inline]
    pub fn rotation(a1: &Ax1, ang: f64) -> Trsf {
        let mut t = Trsf::IDENTITY;
        t.set_rotation(a1, ang);
        t
    }
    /// A point mirror (gp_Trsf + SetMirror(P)).
    #[inline]
    pub fn mirror_pnt(p: &Pnt) -> Trsf {
        let mut t = Trsf::IDENTITY;
        t.set_mirror(p);
        t
    }
    /// An axial mirror (gp_Trsf + SetMirror(A1)).
    #[inline]
    pub fn mirror_ax1(a1: &Ax1) -> Trsf {
        let mut t = Trsf::IDENTITY;
        t.set_mirror_ax1(a1);
        t
    }
    /// A planar mirror (gp_Trsf + SetMirror(A2)).
    #[inline]
    pub fn mirror_ax2(a2: &Ax2) -> Trsf {
        let mut t = Trsf::IDENTITY;
        t.set_mirror_ax2(a2);
        t
    }
    /// A translation (gp_Trsf + SetTranslation(V)).
    #[inline]
    pub fn translation(v: &Vec3) -> Trsf {
        let mut t = Trsf::IDENTITY;
        t.set_translation(v);
        t
    }

    /// gp_Trsf::SetMirror(gp_Pnt)
    #[inline]
    pub fn set_mirror(&mut self, p: &Pnt) {
        self.shape = TrsfForm::PntMirror;
        self.scale = -1.0;
        self.loc = p.0;
        self.matrix.set_identity();
        self.loc.multiply(2.0);
    }
    /// gp_Trsf::SetMirror(gp_Ax1)
    pub fn set_mirror_ax1(&mut self, a1: &Ax1) {
        self.shape = TrsfForm::Ax1Mirror;
        self.scale = 1.;
        self.loc = a1.loc.0;
        self.matrix.set_dot(a1.vdir.0);
        self.matrix.multiply_scalar(-2.);
        let m = &self.matrix.m;
        let (d1, d2, d3) = (m[0][0] + 1., m[1][1] + 1., m[2][2] + 1.);
        self.matrix.set_diagonal(d1, d2, d3);
        self.loc.multiply_mat(&self.matrix);
        self.loc += a1.loc.0;
        self.matrix.multiply_scalar(-1.);
    }
    /// gp_Trsf::SetMirror(gp_Ax2)
    pub fn set_mirror_ax2(&mut self, a2: &Ax2) {
        self.shape = TrsfForm::Ax2Mirror;
        self.scale = -1.;
        self.loc = a2.axis.loc.0;
        self.matrix.set_dot(a2.axis.vdir.0);
        self.matrix.multiply_scalar(2.);
        let m = &self.matrix.m;
        let (d1, d2, d3) = (m[0][0] - 1., m[1][1] - 1., m[2][2] - 1.);
        self.matrix.set_diagonal(d1, d2, d3);
        self.loc.multiply_mat(&self.matrix);
        self.loc += a2.axis.loc.0;
    }
    /// gp_Trsf::SetRotation(gp_Ax1, Ang)
    pub fn set_rotation(&mut self, a1: &Ax1, ang: f64) {
        self.shape = TrsfForm::Rotation;
        self.scale = 1.;
        self.loc = a1.loc.0;
        // gp_Mat::SetRotation normalises the axis; a gp_Dir is never null so this cannot fail.
        let d = a1.vdir.0;
        let m = d.modulus();
        set_rotation_normalized(&mut self.matrix, XYZ::new(d.x / m, d.y / m, d.z / m), ang);
        self.loc.reverse();
        self.loc.multiply_mat(&self.matrix);
        self.loc += a1.loc.0;
    }
    /// gp_Trsf::SetScale: Err when |S| <= gp::Resolution().
    pub fn set_scale(&mut self, p: &Pnt, s: f64) -> Result<()> {
        if s.abs() <= RESOLUTION {
            return Err(Error::Construction("gp_Trsf::SetScaleFactor"));
        }
        self.shape = TrsfForm::Scale;
        self.scale = s;
        self.loc = p.0;
        self.matrix.set_identity();
        self.loc.multiply(1. - s);
        Ok(())
    }
    /// gp_Trsf::SetTransformation(FromA1, ToA2): coordinates in ToA2 of a point given in FromA1.
    pub fn set_transformation(&mut self, from: &Ax3, to: &Ax3) {
        self.shape = TrsfForm::CompoundTrsf;
        self.scale = 1.0;
        self.matrix.set_rows(to.vxdir.0, to.vydir.0, to.axis.vdir.0);
        self.loc = to.axis.loc.0;
        self.loc.multiply_mat(&self.matrix);
        self.loc.reverse();
        let ma1 = Mat::from_cols(from.vxdir.0, from.vydir.0, from.axis.vdir.0);
        let mut ma1loc = from.axis.loc.0;
        ma1loc.multiply_mat(&self.matrix);
        self.loc += ma1loc;
        self.matrix.multiply(&ma1);
    }
    /// gp_Trsf::SetTransformation(ToA3): from the absolute system to `to`.
    pub fn set_transformation_to(&mut self, to: &Ax3) {
        self.shape = TrsfForm::CompoundTrsf;
        self.scale = 1.0;
        self.matrix.set_rows(to.vxdir.0, to.vydir.0, to.axis.vdir.0);
        self.loc = to.axis.loc.0;
        self.loc.multiply_mat(&self.matrix);
        self.loc.reverse();
    }
    /// gp_Trsf::SetDisplacement(FromA1, ToA2): moves FromA1 onto ToA2.
    pub fn set_displacement(&mut self, from: &Ax3, to: &Ax3) {
        self.shape = TrsfForm::CompoundTrsf;
        self.scale = 1.0;
        self.matrix = Mat::from_cols(to.vxdir.0, to.vydir.0, to.axis.vdir.0);
        self.loc = to.axis.loc.0;
        let mut ma1 = Mat::from_cols(from.vxdir.0, from.vydir.0, from.axis.vdir.0);
        ma1.transpose();
        let mut ma1loc = from.axis.loc.0;
        ma1loc.multiply_mat(&ma1);
        ma1loc.reverse();
        ma1loc.multiply_mat(&self.matrix);
        self.loc += ma1loc;
        self.matrix.multiply(&ma1);
    }
    /// gp_Trsf::SetTranslation(gp_Vec)
    #[inline]
    pub fn set_translation(&mut self, v: &Vec3) {
        self.shape = TrsfForm::Translation;
        self.scale = 1.;
        self.matrix.set_identity();
        self.loc = v.0;
    }
    /// gp_Trsf::SetTranslation(P1, P2)
    #[inline]
    pub fn set_translation_2p(&mut self, p1: &Pnt, p2: &Pnt) {
        self.shape = TrsfForm::Translation;
        self.scale = 1.0;
        self.matrix.set_identity();
        self.loc = p2.0.subtracted(p1.0);
    }
    /// gp_Trsf::SetTranslationPart
    pub fn set_translation_part(&mut self, v: &Vec3) {
        self.loc = v.0;
        let locnull = self.loc.square_modulus() < RESOLUTION;
        use TrsfForm::*;
        match self.shape {
            Identity => {
                if !locnull {
                    self.shape = Translation;
                }
            }
            Translation => {
                if locnull {
                    self.shape = Identity;
                }
            }
            _ => {
                if !locnull {
                    self.shape = CompoundTrsf;
                }
            }
        }
    }
    /// gp_Trsf::SetScaleFactor: Err when |S| <= gp::Resolution().
    pub fn set_scale_factor(&mut self, s: f64) -> Result<()> {
        if s.abs() <= RESOLUTION {
            return Err(Error::Construction("gp_Trsf::SetScaleFactor"));
        }
        self.scale = s;
        let unit = (self.scale - 1.).abs() <= RESOLUTION;
        let munit = (self.scale + 1.).abs() <= RESOLUTION;
        use TrsfForm::*;
        match self.shape {
            Identity | Translation => {
                if !unit {
                    self.shape = Scale;
                }
                if munit {
                    self.shape = PntMirror;
                }
            }
            Rotation => {
                if !unit {
                    self.shape = CompoundTrsf;
                }
            }
            PntMirror | Ax1Mirror | Ax2Mirror => {
                if !munit {
                    self.shape = Scale;
                }
                if unit {
                    self.shape = Identity;
                }
            }
            Scale => {
                if unit {
                    self.shape = Identity;
                }
                if munit {
                    self.shape = PntMirror;
                }
            }
            CompoundTrsf | Other => {}
        }
        Ok(())
    }
    /// gp_Trsf::SetForm
    #[inline]
    pub fn set_form(&mut self, f: TrsfForm) {
        self.shape = f;
    }
    /// gp_Trsf::SetValues: Err when the determinant of the 3x3 part is < gp::Resolution() in absolute value.
    #[allow(clippy::too_many_arguments)]
    pub fn set_values(
        &mut self,
        a11: f64,
        a12: f64,
        a13: f64,
        a14: f64,
        a21: f64,
        a22: f64,
        a23: f64,
        a24: f64,
        a31: f64,
        a32: f64,
        a33: f64,
        a34: f64,
    ) -> Result<()> {
        let col1 = XYZ::new(a11, a21, a31);
        let col2 = XYZ::new(a12, a22, a32);
        let col3 = XYZ::new(a13, a23, a33);
        let col4 = XYZ::new(a14, a24, a34);
        let mut m = Mat::from_cols(col1, col2, col3);
        let mut s = m.determinant();
        if s.abs() < RESOLUTION {
            return Err(Error::Construction("gp_Trsf::SetValues, null determinant"));
        }
        if s > 0. {
            s = s.powf(1. / 3.);
        } else {
            s = -(-s).powf(1. / 3.);
        }
        // gp_Mat::Divide raises only for |s| <= gp::Resolution(), impossible here.
        m.multiply_scalar(1.0 / s);
        self.scale = s;
        self.shape = TrsfForm::CompoundTrsf;
        self.matrix = m;
        self.orthogonalize();
        self.loc = col4;
        Ok(())
    }
    /// gp_Trsf::IsNegative
    #[inline]
    pub fn is_negative(&self) -> bool {
        self.scale < 0.0
    }
    /// gp_Trsf::Form
    #[inline]
    pub fn form(&self) -> TrsfForm {
        self.shape
    }
    /// gp_Trsf::ScaleFactor
    #[inline]
    pub fn scale_factor(&self) -> f64 {
        self.scale
    }
    /// gp_Trsf::TranslationPart
    #[inline]
    pub fn translation_part(&self) -> &XYZ {
        &self.loc
    }
    /// gp_Trsf::VectorialPart: the 3x3 part including the scale.
    #[inline]
    pub fn vectorial_part(&self) -> Mat {
        if self.scale == 1.0 {
            return self.matrix;
        }
        let mut m = self.matrix;
        if self.shape == TrsfForm::Scale || self.shape == TrsfForm::PntMirror {
            let s = self.scale;
            let (d1, d2, d3) = (s * m.m[0][0], s * m.m[1][1], s * m.m[2][2]);
            m.set_diagonal(d1, d2, d3);
        } else {
            m.multiply_scalar(self.scale);
        }
        m
    }
    /// gp_Trsf::HVectorialPart: the 3x3 part without the scale.
    #[inline]
    pub fn h_vectorial_part(&self) -> &Mat {
        &self.matrix
    }
    /// gp_Trsf::Value(Row, Col), 1-based, Col 4 = translation.
    pub fn value(&self, row: i32, col: i32) -> Result<f64> {
        if !(1..=3).contains(&row) || !(1..=4).contains(&col) {
            return Err(Error::OutOfRange("gp_Trsf::Value"));
        }
        if col < 4 {
            Ok(self.scale * self.matrix.m[(row - 1) as usize][(col - 1) as usize])
        } else {
            self.loc.coord_index(row)
        }
    }
    /// gp_Trsf::Invert. Err when the scale is null (cannot happen for a gp_Trsf built through its API).
    pub fn invert(&mut self) -> Result<()> {
        use TrsfForm::*;
        match self.shape {
            Identity => {}
            Translation | PntMirror => self.loc.reverse(),
            Scale => {
                if self.scale.abs() <= RESOLUTION {
                    return Err(Error::Construction("gp_Trsf::Invert() - transformation has zero scale"));
                }
                self.scale = 1.0 / self.scale;
                self.loc.multiply(-self.scale);
            }
            _ => {
                if self.scale.abs() <= RESOLUTION {
                    return Err(Error::Construction("gp_Trsf::Invert() - transformation has zero scale"));
                }
                self.scale = 1.0 / self.scale;
                self.matrix.transpose();
                self.loc.multiply_mat(&self.matrix);
                self.loc.multiply(-self.scale);
            }
        }
        Ok(())
    }
    /// gp_Trsf::Inverted
    #[inline]
    pub fn inverted(&self) -> Result<Trsf> {
        let mut t = *self;
        t.invert()?;
        Ok(t)
    }
    /// gp_Trsf::Multiplied: self * t (t applied first).
    #[inline]
    pub fn multiplied(&self, t: &Trsf) -> Trsf {
        let mut r = *self;
        r.multiply(t);
        r
    }
    /// gp_Trsf::Multiply: self = self * t.
    pub fn multiply(&mut self, t: &Trsf) {
        use TrsfForm::*;
        let s = self.shape;
        let ts = t.shape;
        let is_rot_like = |f: TrsfForm| matches!(f, CompoundTrsf | Rotation | Ax1Mirror | Ax2Mirror);
        let is_scale_like = |f: TrsfForm| matches!(f, Scale | PntMirror);
        if ts == Identity {
        } else if s == Identity {
            *self = *t;
        } else if s == Rotation && ts == Rotation {
            if t.loc.x != 0.0 || t.loc.y != 0.0 || t.loc.z != 0.0 {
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
            self.loc += t.loc.multiplied_mat(&self.matrix);
            self.matrix.multiply(&t.matrix);
        } else if is_rot_like(s) && ts == Translation {
            let mut tloc = t.loc;
            tloc.multiply_mat(&self.matrix);
            if self.scale != 1.0 {
                tloc.multiply(self.scale);
            }
            self.loc += tloc;
        } else if is_scale_like(s) && ts == Translation {
            let mut tloc = t.loc;
            tloc.multiply(self.scale);
            self.loc += tloc;
        } else if s == Translation && is_rot_like(ts) {
            self.shape = CompoundTrsf;
            self.scale = t.scale;
            self.loc += t.loc;
            self.matrix = t.matrix;
        } else if s == Translation && is_scale_like(ts) {
            self.shape = ts;
            self.loc += t.loc;
            self.scale = t.scale;
        } else if is_scale_like(s) && is_scale_like(ts) {
            self.shape = CompoundTrsf;
            let mut tloc = t.loc;
            tloc.multiply(self.scale);
            self.loc += tloc;
            self.scale *= t.scale;
        } else if is_rot_like(s) && is_scale_like(ts) {
            self.shape = CompoundTrsf;
            let mut tloc = t.loc;
            if self.scale == 1.0 {
                self.scale = t.scale;
                tloc.multiply_mat(&self.matrix);
            } else {
                tloc.multiply_mat(&self.matrix);
                tloc.multiply(self.scale);
                self.scale *= t.scale;
            }
            self.loc += tloc;
        } else if is_rot_like(ts) && is_scale_like(s) {
            self.shape = CompoundTrsf;
            let mut tloc = t.loc;
            tloc.multiply(self.scale);
            self.loc += tloc;
            self.scale *= t.scale;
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
    /// gp_Trsf::PreMultiply: self = t * self.
    // Branches kept one for one with gp_Trsf::PreMultiply, including two identical ones and its operand order.
    #[allow(clippy::if_same_then_else, clippy::assign_op_pattern)]
    pub fn pre_multiply(&mut self, t: &Trsf) {
        use TrsfForm::*;
        let s = self.shape;
        let ts = t.shape;
        let is_rot_like = |f: TrsfForm| matches!(f, CompoundTrsf | Rotation | Ax1Mirror | Ax2Mirror);
        let is_scale_like = |f: TrsfForm| matches!(f, Scale | PntMirror);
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
            self.loc += t.loc;
            self.matrix.pre_multiply(&t.matrix);
        } else if (is_rot_like(s) || is_scale_like(s)) && ts == Translation {
            self.loc += t.loc;
        } else if s == Translation && is_rot_like(ts) {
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
        } else if is_scale_like(ts) && s == Translation {
            self.loc.multiply(t.scale);
            self.loc += t.loc;
            self.scale = t.scale;
            self.shape = ts;
        } else if is_scale_like(s) && is_scale_like(ts) {
            self.shape = CompoundTrsf;
            self.loc.multiply(t.scale);
            self.loc += t.loc;
            self.scale *= t.scale;
        } else if is_rot_like(s) && is_scale_like(ts) {
            self.shape = CompoundTrsf;
            self.loc.multiply(t.scale);
            self.loc += t.loc;
            self.scale *= t.scale;
        } else if is_rot_like(ts) && is_scale_like(s) {
            self.shape = CompoundTrsf;
            self.matrix = t.matrix;
            if t.scale == 1.0 {
                self.loc.multiply_mat(&t.matrix);
            } else {
                self.loc.multiply_mat(&self.matrix);
                self.loc.multiply(t.scale);
                self.scale = t.scale * self.scale;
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
    /// gp_Trsf::Power. Err only where Invert would (negative powers of a null-scale transformation).
    pub fn power(&mut self, n: i32) -> Result<()> {
        use TrsfForm::*;
        if self.shape == Identity {
            return Ok(());
        }
        if n == 0 {
            self.scale = 1.0;
            self.shape = Identity;
            self.matrix.set_identity();
            self.loc = XYZ::new(0.0, 0.0, 0.0);
        } else if n == 1 {
        } else if n == -1 {
            self.invert()?;
        } else {
            if n < 0 {
                self.invert()?;
            }
            match self.shape {
                Translation => {
                    let mut npower = n.abs() - 1;
                    let mut temploc = self.loc;
                    loop {
                        if is_odd(npower) {
                            self.loc += temploc;
                        }
                        if npower == 1 {
                            break;
                        }
                        temploc += temploc;
                        npower /= 2;
                    }
                }
                Scale => {
                    let mut npower = n.abs() - 1;
                    let mut temploc = self.loc;
                    let mut tempscale = self.scale;
                    loop {
                        if is_odd(npower) {
                            self.loc += temploc.multiplied(self.scale);
                            self.scale *= tempscale;
                        }
                        if npower == 1 {
                            break;
                        }
                        temploc += temploc.multiplied(tempscale);
                        tempscale *= tempscale;
                        npower /= 2;
                    }
                }
                Rotation => {
                    let mut npower = n.abs() - 1;
                    let mut tempmatrix = self.matrix;
                    if self.loc.x == 0.0 && self.loc.y == 0.0 && self.loc.z == 0.0 {
                        loop {
                            if is_odd(npower) {
                                self.matrix.multiply(&tempmatrix);
                            }
                            if npower == 1 {
                                break;
                            }
                            let tm = tempmatrix;
                            tempmatrix.multiply(&tm);
                            npower /= 2;
                        }
                    } else {
                        let mut temploc = self.loc;
                        loop {
                            if is_odd(npower) {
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
                    }
                }
                PntMirror | Ax1Mirror | Ax2Mirror => {
                    if n % 2 == 0 {
                        self.shape = Identity;
                        self.scale = 1.0;
                        self.matrix.set_identity();
                        self.loc = XYZ::new(0., 0., 0.);
                    }
                }
                _ => {
                    self.shape = CompoundTrsf;
                    let mut npower = n.abs() - 1;
                    let mut temploc = self.loc;
                    let mut tempscale = self.scale;
                    let mut tempmatrix = self.matrix;
                    loop {
                        if is_odd(npower) {
                            self.loc += temploc.multiplied_mat(&self.matrix).multiplied(self.scale);
                            self.scale *= tempscale;
                            self.matrix.multiply(&tempmatrix);
                        }
                        if npower == 1 {
                            break;
                        }
                        tempscale *= tempscale;
                        temploc += temploc.multiplied_mat(&tempmatrix).multiplied(tempscale);
                        let tm = tempmatrix;
                        tempmatrix.multiply(&tm);
                        npower /= 2;
                    }
                }
            }
        }
        Ok(())
    }
    /// gp_Trsf::Powered
    #[inline]
    pub fn powered(&self, n: i32) -> Result<Trsf> {
        let mut t = *self;
        t.power(n)?;
        Ok(t)
    }
    /// gp_Trsf::Transforms(X, Y, Z)
    #[inline]
    pub fn transforms_coords(&self, x: &mut f64, y: &mut f64, z: &mut f64) {
        let mut c = XYZ::new(*x, *y, *z);
        self.transforms(&mut c);
        *x = c.x;
        *y = c.y;
        *z = c.z;
    }
    /// gp_Trsf::Transforms(gp_XYZ)
    #[inline]
    pub fn transforms(&self, c: &mut XYZ) {
        c.multiply_mat(&self.matrix);
        if self.scale != 1.0 {
            c.multiply(self.scale);
        }
        *c += self.loc;
    }
    /// gp_Trsf::Orthogonalize (protected in OCCT).
    pub(crate) fn orthogonalize(&mut self) {
        let mut tm = self.matrix;
        let (v1, v2, v3) = gram_schmidt(tm.col0(0), tm.col0(1), tm.col0(2));
        tm.set_cols(v1, v2, v3);
        let r = |i: usize| XYZ::new(tm.m[i][0], tm.m[i][1], tm.m[i][2]);
        let (v1, v2, v3) = gram_schmidt(r(0), r(1), r(2));
        tm.set_rows(v1, v2, v3);
        self.matrix = tm;
    }
}

/// The normalise steps of gp_Trsf::Orthogonalize (OCCT's XYZ::Normalize would raise only on a null vector, which
/// its release build does not check either).
fn gram_schmidt(mut v1: XYZ, mut v2: XYZ, mut v3: XYZ) -> (XYZ, XYZ, XYZ) {
    let norm = |v: &mut XYZ| {
        let d = v.modulus();
        v.x /= d;
        v.y /= d;
        v.z /= d;
    };
    norm(&mut v1);
    v2 -= v1 * v2.dot(v1);
    norm(&mut v2);
    v3 -= v1 * v3.dot(v1) + v2 * v3.dot(v2);
    norm(&mut v3);
    (v1, v2, v3)
}

/// The body of gp_Mat::SetRotation after the axis is normalised.
#[inline]
pub(crate) fn set_rotation_normalized(mat: &mut Mat, v: XYZ, ang: f64) {
    let (a, b, c) = (v.x, v.y, v.z);
    // OCCT's binary calls glibc sincos here (see elclib::sin_cos).
    let (sin, cos) = crate::elclib::sin_cos(ang);
    let om_cos = 1.0 - cos;
    let a2 = a * a;
    let b2 = b * b;
    let c2 = c * c;
    let ab = a * b;
    let ac = a * c;
    let bc = b * c;
    let m = &mut mat.m;
    m[0][0] = 1.0 + om_cos * (-(b2 + c2));
    m[0][1] = om_cos * ab - sin * c;
    m[0][2] = om_cos * ac + sin * b;
    m[1][0] = om_cos * ab + sin * c;
    m[1][1] = 1.0 + om_cos * (-(a2 + c2));
    m[1][2] = om_cos * bc - sin * a;
    m[2][0] = om_cos * ac - sin * b;
    m[2][1] = om_cos * bc + sin * a;
    m[2][2] = 1.0 + om_cos * (-(a2 + b2));
}

impl std::ops::Mul for Trsf {
    type Output = Trsf;
    #[inline]
    fn mul(self, t: Trsf) -> Trsf {
        self.multiplied(&t)
    }
}

impl Trsf {
    /// gp_Trsf::Value without the range check (1-based, Col 4 = translation).
    #[inline]
    pub(crate) fn value_nc(&self, row: usize, col: usize) -> f64 {
        if col < 4 {
            self.scale * self.matrix.m[row - 1][col - 1]
        } else {
            [self.loc.x, self.loc.y, self.loc.z][row - 1]
        }
    }
}

//! gp_Vec methods (ported from gp_Vec.hxx, gp_Vec.cxx). The type is defined in xyz.rs (`Vec3`).

use crate::ax1::Ax1;
use crate::ax2::Ax2;
use crate::error::{Error, Result};
use crate::precision::REAL_SMALL as RESOLUTION;
use crate::trsf::{Trsf, TrsfForm};
use crate::xyz::{Dir, Pnt, Vec3, XYZ};
use std::f64::consts::{FRAC_PI_2, PI};

impl Vec3 {
    /// gp_Vec(gp_Dir)
    #[inline]
    pub const fn from_dir(d: &Dir) -> Vec3 {
        Vec3(d.0)
    }
    /// gp_Vec(gp_XYZ)
    #[inline]
    pub const fn from_xyz(c: XYZ) -> Vec3 {
        Vec3(c)
    }
    /// gp_Vec(P1, P2) = P2 - P1
    #[inline]
    pub fn from_points(p1: &Pnt, p2: &Pnt) -> Vec3 {
        Vec3(p2.0.subtracted(p1.0))
    }
    /// gp_Vec::SetCoord(Index, Xi), 1-based.
    #[inline]
    pub fn set_coord_index(&mut self, index: i32, xi: f64) -> Result<()> {
        self.0.set_coord_index(index, xi)
    }
    #[inline]
    pub fn set_coord(&mut self, x: f64, y: f64, z: f64) {
        self.0.set_coord(x, y, z);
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
    pub fn set_z(&mut self, z: f64) {
        self.0.z = z;
    }
    #[inline]
    pub fn set_xyz(&mut self, c: XYZ) {
        self.0 = c;
    }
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
    /// gp_Vec::IsEqual. Can fail like Angle when one vector is null and the other is not, above tolerance.
    pub fn is_equal(&self, o: &Vec3, lin_tol: f64, ang_tol: f64) -> Result<bool> {
        let m = self.magnitude();
        let om = o.magnitude();
        if m <= lin_tol || om <= lin_tol {
            Ok((m - om).abs() <= lin_tol)
        } else {
            Ok((m - om).abs() <= lin_tol && self.angle(o)? <= ang_tol)
        }
    }
    /// gp_Vec::IsNormal
    #[inline]
    pub fn is_normal(&self, o: &Vec3, ang_tol: f64) -> Result<bool> {
        Ok((FRAC_PI_2 - self.angle(o)?).abs() <= ang_tol)
    }
    /// gp_Vec::IsOpposite
    #[inline]
    pub fn is_opposite(&self, o: &Vec3, ang_tol: f64) -> Result<bool> {
        Ok(PI - self.angle(o)? <= ang_tol)
    }
    /// gp_Vec::IsParallel
    #[inline]
    pub fn is_parallel(&self, o: &Vec3, ang_tol: f64) -> Result<bool> {
        let a = self.angle(o)?;
        Ok(a <= ang_tol || PI - a <= ang_tol)
    }
    /// gp_Vec::Angle; Err (gp_VectorWithNullMagnitude) when either magnitude is <= gp::Resolution().
    #[inline]
    pub fn angle(&self, o: &Vec3) -> Result<f64> {
        if self.0.modulus() <= RESOLUTION || o.0.modulus() <= RESOLUTION {
            return Err(Error::VectorWithNullMagnitude("gp_Vec::Angle"));
        }
        // OCCT converts the other gp_Vec to gp_Dir implicitly (normalising it).
        Ok(Dir::from_xyz(self.0)?.angle(&Dir::from_xyz(o.0)?))
    }
    /// gp_Vec::AngleWithRef; Err when any of the three magnitudes is <= gp::Resolution().
    #[inline]
    pub fn angle_with_ref(&self, o: &Vec3, vref: &Vec3) -> Result<f64> {
        if self.0.modulus() <= RESOLUTION || vref.0.modulus() <= RESOLUTION || o.0.modulus() <= RESOLUTION {
            return Err(Error::VectorWithNullMagnitude("gp_Vec::AngleWithRef"));
        }
        // OCCT converts the gp_Vec arguments to gp_Dir implicitly (normalising them).
        Ok(Dir::from_xyz(self.0)?.angle_with_ref(&Dir::from_xyz(o.0)?, &Dir::from_xyz(vref.0)?))
    }
    /// gp_Vec::Magnitude
    #[inline]
    pub fn magnitude(&self) -> f64 {
        self.0.modulus()
    }
    /// gp_Vec::SquareMagnitude
    #[inline]
    pub fn square_magnitude(&self) -> f64 {
        self.0.square_modulus()
    }
    /// gp_Vec::Added
    #[inline]
    pub fn added(&self, o: &Vec3) -> Vec3 {
        Vec3(self.0.added(o.0))
    }
    /// gp_Vec::Subtract
    #[inline]
    pub fn subtract(&mut self, o: &Vec3) {
        self.0.subtract(o.0);
    }
    /// gp_Vec::Subtracted
    #[inline]
    pub fn subtracted(&self, o: &Vec3) -> Vec3 {
        Vec3(self.0.subtracted(o.0))
    }
    /// gp_Vec::Multiply
    #[inline]
    pub fn multiply(&mut self, s: f64) {
        self.0.multiply(s);
    }
    /// gp_Vec::Multiplied
    #[inline]
    pub fn multiplied(&self, s: f64) -> Vec3 {
        Vec3(self.0.multiplied(s))
    }
    /// gp_Vec::Divide
    #[inline]
    pub fn divide(&mut self, s: f64) {
        self.0.divide(s);
    }
    /// gp_Vec::Divided
    #[inline]
    pub fn divided(&self, s: f64) -> Vec3 {
        Vec3(self.0.divided(s))
    }
    /// gp_Vec::Cross
    #[inline]
    pub fn cross(&mut self, r: &Vec3) {
        self.0.cross(r.0);
    }
    /// gp_Vec::Crossed
    #[inline]
    pub fn crossed(&self, r: &Vec3) -> Vec3 {
        let mut v = *self;
        v.0.cross(r.0);
        v
    }
    /// gp_Vec::CrossMagnitude
    #[inline]
    pub fn cross_magnitude(&self, r: &Vec3) -> f64 {
        self.0.cross_magnitude(r.0)
    }
    /// gp_Vec::CrossSquareMagnitude
    #[inline]
    pub fn cross_square_magnitude(&self, r: &Vec3) -> f64 {
        self.0.cross_square_magnitude(r.0)
    }
    /// gp_Vec::CrossCross
    #[inline]
    pub fn cross_cross(&mut self, v1: &Vec3, v2: &Vec3) {
        self.0.cross_cross(v1.0, v2.0);
    }
    /// gp_Vec::CrossCrossed
    #[inline]
    pub fn cross_crossed(&self, v1: &Vec3, v2: &Vec3) -> Vec3 {
        Vec3(self.0.cross_crossed(v1.0, v2.0))
    }
    /// gp_Vec::Dot
    #[inline]
    pub fn dot(&self, o: &Vec3) -> f64 {
        self.0.dot(o.0)
    }
    /// gp_Vec::DotCross
    #[inline]
    pub fn dot_cross(&self, v1: &Vec3, v2: &Vec3) -> f64 {
        self.0.dot_cross(v1.0, v2.0)
    }
    /// gp_Vec::Normalize; Err when the magnitude is <= gp::Resolution().
    #[inline]
    pub fn normalize(&mut self) -> Result<()> {
        let d = self.0.modulus();
        if d <= RESOLUTION {
            return Err(Error::Construction("gp_Vec::Normalize() - vector has zero norm"));
        }
        self.0.divide(d);
        Ok(())
    }
    /// gp_Vec::Normalized
    #[inline]
    pub fn normalized(&self) -> Result<Vec3> {
        let d = self.0.modulus();
        if d <= RESOLUTION {
            return Err(Error::Construction("gp_Vec::Normalized() - vector has zero norm"));
        }
        Ok(Vec3(self.0.divided(d)))
    }
    /// gp_Vec::Reverse
    #[inline]
    pub fn reverse(&mut self) {
        self.0.reverse();
    }
    /// gp_Vec::Reversed
    #[inline]
    pub fn reversed(&self) -> Vec3 {
        Vec3(self.0.reversed())
    }
    /// gp_Vec::SetLinearForm(A1, V1, A2, V2, A3, V3, V4)
    #[allow(clippy::too_many_arguments)]
    #[inline]
    pub fn set_linear_form_a3_v4(&mut self, a1: f64, v1: &Vec3, a2: f64, v2: &Vec3, a3: f64, v3: &Vec3, v4: &Vec3) {
        self.0.set_linear_form_a3_xyz4(a1, v1.0, a2, v2.0, a3, v3.0, v4.0);
    }
    /// gp_Vec::SetLinearForm(A1, V1, A2, V2, A3, V3)
    #[inline]
    pub fn set_linear_form_a3(&mut self, a1: f64, v1: &Vec3, a2: f64, v2: &Vec3, a3: f64, v3: &Vec3) {
        self.0.set_linear_form_a3(a1, v1.0, a2, v2.0, a3, v3.0);
    }
    /// gp_Vec::SetLinearForm(A1, V1, A2, V2, V3)
    #[inline]
    pub fn set_linear_form_a2_v3(&mut self, a1: f64, v1: &Vec3, a2: f64, v2: &Vec3, v3: &Vec3) {
        self.0.set_linear_form_a2_xyz3(a1, v1.0, a2, v2.0, v3.0);
    }
    /// gp_Vec::SetLinearForm(A1, V1, A2, V2)
    #[inline]
    pub fn set_linear_form_a2(&mut self, a1: f64, v1: &Vec3, a2: f64, v2: &Vec3) {
        self.0.set_linear_form_a2(a1, v1.0, a2, v2.0);
    }
    /// gp_Vec::SetLinearForm(A1, V1, V2)
    #[inline]
    pub fn set_linear_form_a1_v2(&mut self, a1: f64, v1: &Vec3, v2: &Vec3) {
        self.0.set_linear_form_a1_xyz2(a1, v1.0, v2.0);
    }
    /// gp_Vec::SetLinearForm(V1, V2)
    #[inline]
    pub fn set_linear_form(&mut self, v1: &Vec3, v2: &Vec3) {
        self.0.set_linear_form(v1.0, v2.0);
    }
    #[inline]
    fn mirror_unit(&mut self, dx: f64, dy: f64, dz: f64) {
        let (x, y, z) = (self.0.x, self.0.y, self.0.z);
        let cxy = 2.0 * dx * dy;
        let cxz = 2.0 * dx * dz;
        let cyz = 2.0 * dy * dz;
        let xx = 2.0 * dx * dx - 1.0;
        let yy = 2.0 * dy * dy - 1.0;
        let zz = 2.0 * dz * dz - 1.0;
        self.0.x = xx * x + cxy * y + cxz * z;
        self.0.y = cxy * x + yy * y + cyz * z;
        self.0.z = cxz * x + cyz * y + zz * z;
    }
    /// gp_Vec::Mirror(gp_Vec): symmetric about the direction of `v`; no-op when `v` is null.
    pub fn mirror(&mut self, v: &Vec3) {
        let m = v.0.modulus();
        if m > RESOLUTION {
            self.mirror_unit(v.0.x / m, v.0.y / m, v.0.z / m);
        }
    }
    /// gp_Vec::Mirrored(gp_Vec)
    #[inline]
    pub fn mirrored(&self, v: &Vec3) -> Vec3 {
        let mut r = *self;
        r.mirror(v);
        r
    }
    /// gp_Vec::Mirror(gp_Ax1)
    #[inline]
    pub fn mirror_ax1(&mut self, a1: &Ax1) {
        let d = a1.direction().0;
        self.mirror_unit(d.x, d.y, d.z);
    }
    /// gp_Vec::Mirrored(gp_Ax1)
    #[inline]
    pub fn mirrored_ax1(&self, a1: &Ax1) -> Vec3 {
        let mut r = *self;
        r.mirror_ax1(a1);
        r
    }
    /// gp_Vec::Mirror(gp_Ax2)
    pub fn mirror_ax2(&mut self, a2: &Ax2) {
        let z = a2.direction().0;
        let mir = z.crossed(self.0);
        if mir.modulus() <= RESOLUTION {
            self.0.reverse();
        } else {
            let mut new_z = z;
            new_z.cross(mir);
            self.mirror(&Vec3(new_z));
        }
    }
    /// gp_Vec::Mirrored(gp_Ax2)
    #[inline]
    pub fn mirrored_ax2(&self, a2: &Ax2) -> Vec3 {
        let mut r = *self;
        r.mirror_ax2(a2);
        r
    }
    /// gp_Vec::Rotate
    #[inline]
    pub fn rotate(&mut self, a1: &Ax1, ang: f64) {
        let t = Trsf::rotation(a1, ang);
        self.0.multiply_mat(&t.vectorial_part());
    }
    /// gp_Vec::Rotated
    #[inline]
    pub fn rotated(&self, a1: &Ax1, ang: f64) -> Vec3 {
        let mut r = *self;
        r.rotate(a1, ang);
        r
    }
    /// gp_Vec::Scale
    #[inline]
    pub fn scale(&mut self, s: f64) {
        self.0.multiply(s);
    }
    /// gp_Vec::Scaled
    #[inline]
    pub fn scaled(&self, s: f64) -> Vec3 {
        Vec3(self.0.multiplied(s))
    }
    /// gp_Vec::Transform
    pub fn transform(&mut self, t: &Trsf) {
        match t.form() {
            TrsfForm::Identity | TrsfForm::Translation => {}
            TrsfForm::PntMirror => self.0.reverse(),
            TrsfForm::Scale => self.0.multiply(t.scale_factor()),
            _ => self.0.multiply_mat(&t.vectorial_part()),
        }
    }
    /// gp_Vec::Transformed
    #[inline]
    pub fn transformed(&self, t: &Trsf) -> Vec3 {
        let mut r = *self;
        r.transform(t);
        r
    }
}

/// gp_Vec::Add (`+=`).
impl std::ops::AddAssign for Vec3 {
    #[inline]
    fn add_assign(&mut self, o: Vec3) {
        self.0 += o.0;
    }
}
impl std::ops::SubAssign for Vec3 {
    #[inline]
    fn sub_assign(&mut self, o: Vec3) {
        self.0.subtract(o.0);
    }
}
impl std::ops::Add for Vec3 {
    type Output = Vec3;
    #[inline]
    fn add(self, o: Vec3) -> Vec3 {
        Vec3(self.0.added(o.0))
    }
}
impl std::ops::Sub for Vec3 {
    type Output = Vec3;
    #[inline]
    fn sub(self, o: Vec3) -> Vec3 {
        Vec3(self.0.subtracted(o.0))
    }
}
impl std::ops::Mul<f64> for Vec3 {
    type Output = Vec3;
    #[inline]
    fn mul(self, s: f64) -> Vec3 {
        Vec3(self.0.multiplied(s))
    }
}
impl std::ops::Mul<Vec3> for f64 {
    type Output = Vec3;
    #[inline]
    fn mul(self, v: Vec3) -> Vec3 {
        Vec3(v.0.multiplied(self))
    }
}
impl std::ops::Neg for Vec3 {
    type Output = Vec3;
    #[inline]
    fn neg(self) -> Vec3 {
        self.reversed()
    }
}

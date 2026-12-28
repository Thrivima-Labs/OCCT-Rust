//! gp_Quaternion, gp_EulerSequence, gp_QuaternionSLerp, gp_QuaternionNLerp, gp_TrsfNLerp, and the quaternion forms
//! of gp_Trsf (SetRotation(gp_Quaternion), SetRotationPart, SetTransformation(gp_Quaternion, gp_Vec), GetRotation).
//! Ported from gp_Quaternion.hxx/.cxx, gp_EulerSequence.hxx, gp_QuaternionSLerp.hxx, gp_QuaternionNLerp.hxx,
//! gp_TrsfNLerp.hxx, gp_Trsf.cxx.

use crate::error::Result;
use crate::mat::Mat;
use crate::precision::{self, REAL_SMALL as RESOLUTION};
use crate::trsf::{Trsf, TrsfForm};
use crate::{Vec3, XYZ};

/// gp_Quaternion: `w + x.i + y.j + z.k`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Quaternion {
    pub x: f64,
    pub y: f64,
    pub z: f64,
    pub w: f64,
}

impl Default for Quaternion {
    /// gp_Quaternion(): identity.
    fn default() -> Self {
        Quaternion { x: 0., y: 0., z: 0., w: 1. }
    }
}

/// gp_EulerSequence, with OCCT's enum values.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[repr(i32)]
pub enum EulerSequence {
    EulerAngles = 0,
    YawPitchRoll,
    ExtrinsicXYZ,
    ExtrinsicXZY,
    ExtrinsicYZX,
    ExtrinsicYXZ,
    ExtrinsicZXY,
    ExtrinsicZYX,
    IntrinsicXYZ,
    IntrinsicXZY,
    IntrinsicYZX,
    IntrinsicYXZ,
    IntrinsicZXY,
    IntrinsicZYX,
    ExtrinsicXYX,
    ExtrinsicXZX,
    ExtrinsicYZY,
    ExtrinsicYXY,
    ExtrinsicZYZ,
    ExtrinsicZXZ,
    IntrinsicXYX,
    IntrinsicXZX,
    IntrinsicYZY,
    IntrinsicYXY,
    IntrinsicZXZ,
    IntrinsicZYZ,
}

impl EulerSequence {
    pub const ALL: [EulerSequence; 26] = {
        use EulerSequence::*;
        [
            EulerAngles, YawPitchRoll, ExtrinsicXYZ, ExtrinsicXZY, ExtrinsicYZX, ExtrinsicYXZ, ExtrinsicZXY, ExtrinsicZYX,
            IntrinsicXYZ, IntrinsicXZY, IntrinsicYZX, IntrinsicYXZ, IntrinsicZXY, IntrinsicZYX, ExtrinsicXYX, ExtrinsicXZX,
            ExtrinsicYZY, ExtrinsicYXY, ExtrinsicZYZ, ExtrinsicZXZ, IntrinsicXYX, IntrinsicXZX, IntrinsicYZY, IntrinsicYXY,
            IntrinsicZXZ, IntrinsicZYZ,
        ]
    };
    /// From OCCT's enum value.
    pub fn from_i32(v: i32) -> Option<EulerSequence> {
        EulerSequence::ALL.get(usize::try_from(v).ok()?).copied()
    }
}

/// gp_EulerSequence_Parameters
struct EulerParams {
    i: usize,
    j: usize,
    k: usize,
    is_odd: bool,
    is_two_axes: bool,
    is_extrinsic: bool,
}

fn euler_params(seq: EulerSequence) -> EulerParams {
    use EulerSequence::*;
    let (ax, odd, two, ext) = match seq {
        ExtrinsicXYZ => (1, false, false, true),
        ExtrinsicXZY => (1, true, false, true),
        ExtrinsicYZX => (2, false, false, true),
        ExtrinsicYXZ => (2, true, false, true),
        ExtrinsicZXY => (3, false, false, true),
        ExtrinsicZYX => (3, true, false, true),
        IntrinsicXYZ => (3, true, false, false),
        IntrinsicXZY => (2, false, false, false),
        IntrinsicYZX => (1, true, false, false),
        IntrinsicYXZ => (3, false, false, false),
        IntrinsicZXY => (2, true, false, false),
        IntrinsicZYX => (1, false, false, false),
        ExtrinsicXYX => (1, false, true, true),
        ExtrinsicXZX => (1, true, true, true),
        ExtrinsicYZY => (2, false, true, true),
        ExtrinsicYXY => (2, true, true, true),
        ExtrinsicZXZ => (3, false, true, true),
        ExtrinsicZYZ => (3, true, true, true),
        IntrinsicXYX => (1, false, true, false),
        IntrinsicXZX => (1, true, true, false),
        IntrinsicYZY => (2, false, true, false),
        IntrinsicYXY => (2, true, true, false),
        IntrinsicZXZ => (3, false, true, false),
        IntrinsicZYZ => (3, true, true, false),
        EulerAngles => (3, false, true, false),
        YawPitchRoll => (1, false, false, false),
    };
    EulerParams {
        i: ax,
        j: 1 + (ax + usize::from(odd)) % 3,
        k: 1 + (ax + usize::from(!odd)) % 3,
        is_odd: odd,
        is_two_axes: two,
        is_extrinsic: ext,
    }
}

impl Quaternion {
    /// gp_Quaternion(X, Y, Z, W)
    #[inline]
    pub const fn new(x: f64, y: f64, z: f64, w: f64) -> Quaternion {
        Quaternion { x, y, z, w }
    }
    /// gp_Quaternion(VecFrom, VecTo): the shortest rotation from one vector to the other.
    pub fn from_vectors(from: &Vec3, to: &Vec3) -> Quaternion {
        let mut q = Quaternion::default();
        q.set_rotation(from, to);
        q
    }
    /// gp_Quaternion(VecFrom, VecTo, HelpCrossVec)
    pub fn from_vectors_help(from: &Vec3, to: &Vec3, help: &Vec3) -> Quaternion {
        let mut q = Quaternion::default();
        q.set_rotation_help(from, to, help);
        q
    }
    /// gp_Quaternion(Axis, Angle): Err for a null axis (a release OCCT build gives NaNs).
    pub fn from_axis_angle(axis: &Vec3, angle: f64) -> Result<Quaternion> {
        let mut q = Quaternion::default();
        q.set_vector_and_angle(axis, angle)?;
        Ok(q)
    }
    /// gp_Quaternion(gp_Mat)
    pub fn from_mat(m: &Mat) -> Quaternion {
        let mut q = Quaternion::default();
        q.set_matrix(m);
        q
    }
    /// gp_Quaternion::IsEqual: every component within gp::Resolution().
    pub fn is_equal(&self, o: &Quaternion) -> bool {
        (self.x - o.x).abs() <= RESOLUTION
            && (self.y - o.y).abs() <= RESOLUTION
            && (self.z - o.z).abs() <= RESOLUTION
            && (self.w - o.w).abs() <= RESOLUTION
    }
    /// gp_Quaternion::SetRotation(VecFrom, VecTo)
    pub fn set_rotation(&mut self, from: &Vec3, to: &Vec3) {
        let c = from.crossed(to);
        self.set(c.x(), c.y(), c.z(), from.dot(to));
        self.normalize();
        self.w += 1.0;
        if self.w <= RESOLUTION {
            if (from.z() * from.z()) > (from.x() * from.x()) {
                self.set(0.0, from.z(), -from.y(), self.w);
            } else {
                self.set(from.y(), -from.x(), 0.0, self.w);
            }
        }
        self.normalize();
    }
    /// gp_Quaternion::SetRotation(VecFrom, VecTo, HelpCrossVec)
    pub fn set_rotation_help(&mut self, from: &Vec3, to: &Vec3, help: &Vec3) {
        let c = from.crossed(to);
        self.set(c.x(), c.y(), c.z(), from.dot(to));
        self.normalize();
        self.w += 1.0;
        if self.w <= RESOLUTION {
            let a = from.crossed(help);
            self.set(a.x(), a.y(), a.z(), self.w);
        }
        self.normalize();
    }
    /// gp_Quaternion::SetVectorAndAngle: Err for a null axis.
    pub fn set_vector_and_angle(&mut self, axis: &Vec3, angle: f64) -> Result<()> {
        let a = axis.normalized()?;
        let half = 0.5 * angle;
        // OCCT's binary calls glibc sincos here (see elclib::sin_cos).
        let (s, c) = crate::elclib::sin_cos(half);
        self.set(a.x() * s, a.y() * s, a.z() * s, c);
        Ok(())
    }
    /// gp_Quaternion::GetVectorAndAngle: (axis, angle in [0, 2PI]); (0, 0, 1) and 0 for the identity.
    pub fn get_vector_and_angle(&self) -> (Vec3, f64) {
        let (x, y, z, w) = (self.x, self.y, self.z, self.w);
        let vl = (x * x + y * y + z * z).sqrt();
        if vl > RESOLUTION {
            let ivl = 1.0 / vl;
            let axis = Vec3::new(x * ivl, y * ivl, z * ivl);
            let angle = if w < 0.0 { 2.0 * (-vl).atan2(-w) } else { 2.0 * vl.atan2(w) };
            (axis, angle)
        } else {
            (Vec3::new(0.0, 0.0, 1.0), 0.0)
        }
    }
    /// gp_Quaternion::SetMatrix (the matrix must be a rotation).
    pub fn set_matrix(&mut self, m: &Mat) {
        let a = |r: usize, c: usize| m.m[r - 1][c - 1];
        let tr = a(1, 1) + a(2, 2) + a(3, 3);
        if tr > 0.0 {
            self.set(a(3, 2) - a(2, 3), a(1, 3) - a(3, 1), a(2, 1) - a(1, 2), tr + 1.0);
            self.scale(0.5 / self.w.sqrt());
        } else if a(1, 1) > a(2, 2) && a(1, 1) > a(3, 3) {
            self.set(1.0 + a(1, 1) - a(2, 2) - a(3, 3), a(1, 2) + a(2, 1), a(1, 3) + a(3, 1), a(3, 2) - a(2, 3));
            self.scale(0.5 / self.x.sqrt());
        } else if a(2, 2) > a(3, 3) {
            self.set(a(1, 2) + a(2, 1), 1.0 + a(2, 2) - a(1, 1) - a(3, 3), a(2, 3) + a(3, 2), a(1, 3) - a(3, 1));
            self.scale(0.5 / self.y.sqrt());
        } else {
            self.set(a(1, 3) + a(3, 1), a(2, 3) + a(3, 2), 1.0 + a(3, 3) - a(1, 1) - a(2, 2), a(2, 1) - a(1, 2));
            self.scale(0.5 / self.z.sqrt());
        }
    }
    /// gp_Quaternion::GetMatrix
    pub fn get_matrix(&self) -> Mat {
        let (x, y, z, w) = (self.x, self.y, self.z, self.w);
        let s = 2.0 / self.square_norm();
        let x2 = x * s;
        let y2 = y * s;
        let z2 = z * s;
        let xx = x * x2;
        let xy = x * y2;
        let xz = x * z2;
        let yy = y * y2;
        let yz = y * z2;
        let zz = z * z2;
        let wx = w * x2;
        let wy = w * y2;
        let wz = w * z2;
        Mat::new(1.0 - (yy + zz), xy - wz, xz + wy, xy + wz, 1.0 - (xx + zz), yz - wx, xz - wy, yz + wx, 1.0 - (xx + yy))
    }
    /// gp_Quaternion::SetEulerAngles
    pub fn set_euler_angles(&mut self, order: EulerSequence, alpha: f64, beta: f64, gamma: f64) {
        let o = euler_params(order);
        let (mut a, mut b, mut c) = (alpha, beta, gamma);
        if !o.is_extrinsic {
            a = gamma;
            c = alpha;
        }
        if o.is_odd {
            b = -b;
        }
        let ti = 0.5 * a;
        let tj = 0.5 * b;
        let th = 0.5 * c;
        // OCCT's binary makes three glibc sincos calls here (see elclib::sin_cos).
        let (si, ci) = crate::elclib::sin_cos(ti);
        let (sj, cj) = crate::elclib::sin_cos(tj);
        let (sh, ch) = crate::elclib::sin_cos(th);
        let cc = ci * ch;
        let cs = ci * sh;
        let sc = si * ch;
        let ss = si * sh;
        let mut v = [0.0; 4];
        if o.is_two_axes {
            v[o.i] = cj * (cs + sc);
            v[o.j] = sj * (cc + ss);
            v[o.k] = sj * (cs - sc);
            v[0] = cj * (cc - ss);
        } else {
            v[o.i] = cj * sc - sj * cs;
            v[o.j] = cj * ss + sj * cc;
            v[o.k] = cj * cs - sj * sc;
            v[0] = cj * cc + sj * ss;
        }
        if o.is_odd {
            v[o.j] = -v[o.j];
        }
        self.x = v[1];
        self.y = v[2];
        self.z = v[3];
        self.w = v[0];
    }
    /// gp_Quaternion::GetEulerAngles: (alpha, beta, gamma).
    pub fn get_euler_angles(&self, order: EulerSequence) -> (f64, f64, f64) {
        let m = self.get_matrix();
        let a = |r: usize, c: usize| m.m[r - 1][c - 1];
        let o = euler_params(order);
        let (mut alpha, mut beta, mut gamma);
        if o.is_two_axes {
            let sy = (a(o.i, o.j) * a(o.i, o.j) + a(o.i, o.k) * a(o.i, o.k)).sqrt();
            if sy > 16.0 * f64::EPSILON {
                alpha = a(o.i, o.j).atan2(a(o.i, o.k));
                gamma = a(o.j, o.i).atan2(-a(o.k, o.i));
            } else {
                alpha = (-a(o.j, o.k)).atan2(a(o.j, o.j));
                gamma = 0.;
            }
            beta = sy.atan2(a(o.i, o.i));
        } else {
            let cy = (a(o.i, o.i) * a(o.i, o.i) + a(o.j, o.i) * a(o.j, o.i)).sqrt();
            if cy > 16.0 * f64::EPSILON {
                alpha = a(o.k, o.j).atan2(a(o.k, o.k));
                gamma = a(o.j, o.i).atan2(a(o.i, o.i));
            } else {
                alpha = (-a(o.j, o.k)).atan2(a(o.j, o.j));
                gamma = 0.;
            }
            beta = (-a(o.k, o.i)).atan2(cy);
        }
        if o.is_odd {
            alpha = -alpha;
            beta = -beta;
            gamma = -gamma;
        }
        if !o.is_extrinsic {
            std::mem::swap(&mut alpha, &mut gamma);
        }
        (alpha, beta, gamma)
    }
    #[inline]
    pub fn set(&mut self, x: f64, y: f64, z: f64, w: f64) {
        *self = Quaternion { x, y, z, w };
    }
    #[inline]
    pub fn set_ident(&mut self) {
        *self = Quaternion::default();
    }
    /// gp_Quaternion::Reverse: the conjugate.
    #[inline]
    pub fn reverse(&mut self) {
        self.x = -self.x;
        self.y = -self.y;
        self.z = -self.z;
    }
    #[inline]
    pub fn reversed(&self) -> Quaternion {
        Quaternion::new(-self.x, -self.y, -self.z, self.w)
    }
    /// gp_Quaternion::Invert
    #[inline]
    pub fn invert(&mut self) {
        *self = self.inverted();
    }
    #[inline]
    pub fn inverted(&self) -> Quaternion {
        let i = 1.0 / self.square_norm();
        Quaternion::new(-self.x * i, -self.y * i, -self.z * i, self.w * i)
    }
    #[inline]
    pub fn square_norm(&self) -> f64 {
        self.x * self.x + self.y * self.y + self.z * self.z + self.w * self.w
    }
    #[inline]
    pub fn norm(&self) -> f64 {
        self.square_norm().sqrt()
    }
    #[inline]
    pub fn scale(&mut self, s: f64) {
        self.x *= s;
        self.y *= s;
        self.z *= s;
        self.w *= s;
    }
    #[inline]
    pub fn scaled(&self, s: f64) -> Quaternion {
        Quaternion::new(self.x * s, self.y * s, self.z * s, self.w * s)
    }
    /// gp_Quaternion::StabilizeLength
    pub fn stabilize_length(&mut self) {
        let cs = self.x.abs() + self.y.abs() + self.z.abs() + self.w.abs();
        if cs > 0.0 {
            self.x /= cs;
            self.y /= cs;
            self.z /= cs;
            self.w /= cs;
        } else {
            self.set_ident();
        }
    }
    /// gp_Quaternion::Normalize
    pub fn normalize(&mut self) {
        let mut m = self.norm();
        if m < RESOLUTION {
            self.stabilize_length();
            m = self.norm();
        }
        self.scale(1.0 / m);
    }
    #[inline]
    pub fn normalized(&self) -> Quaternion {
        let mut q = *self;
        q.normalize();
        q
    }
    #[inline]
    pub fn negated(&self) -> Quaternion {
        Quaternion::new(-self.x, -self.y, -self.z, -self.w)
    }
    #[inline]
    pub fn added(&self, o: &Quaternion) -> Quaternion {
        Quaternion::new(self.x + o.x, self.y + o.y, self.z + o.z, self.w + o.w)
    }
    #[inline]
    pub fn subtracted(&self, o: &Quaternion) -> Quaternion {
        Quaternion::new(self.x - o.x, self.y - o.y, self.z - o.z, self.w - o.w)
    }
    /// gp_Quaternion::Multiplied (Hamilton product self * q)
    #[inline]
    pub fn multiplied(&self, q: &Quaternion) -> Quaternion {
        let (x, y, z, w) = (self.x, self.y, self.z, self.w);
        Quaternion::new(
            w * q.x + x * q.w + y * q.z - z * q.y,
            w * q.y + y * q.w + z * q.x - x * q.z,
            w * q.z + z * q.w + x * q.y - y * q.x,
            w * q.w - x * q.x - y * q.y - z * q.z,
        )
    }
    #[inline]
    pub fn multiply(&mut self, q: &Quaternion) {
        *self = self.multiplied(q);
    }
    #[inline]
    pub fn dot(&self, o: &Quaternion) -> f64 {
        self.x * o.x + self.y * o.y + self.z * o.z + self.w * o.w
    }
    /// gp_Quaternion::GetRotationAngle
    pub fn get_rotation_angle(&self) -> f64 {
        let n = (self.x * self.x + self.y * self.y + self.z * self.z).sqrt();
        if self.w < 0.0 {
            2.0 * (-n).atan2(-self.w)
        } else {
            2.0 * n.atan2(self.w)
        }
    }
    /// gp_Quaternion::Multiply(gp_Vec): rotates a vector.
    pub fn multiply_vec(&self, v: &Vec3) -> Vec3 {
        let (x, y, z, w) = (self.x, self.y, self.z, self.w);
        let q = Quaternion::new(
            v.x() * w + v.z() * y - v.y() * z,
            v.y() * w + v.x() * z - v.z() * x,
            v.z() * w + v.y() * x - v.x() * y,
            v.x() * x + v.y() * y + v.z() * z,
        );
        Vec3::new(w * q.x + x * q.w + y * q.z - z * q.y, w * q.y + y * q.w + z * q.x - x * q.z, w * q.z + z * q.w + x * q.y - y * q.x)
            .multiplied(1.0 / self.square_norm())
    }
}

impl std::ops::Mul for Quaternion {
    type Output = Quaternion;
    #[inline]
    fn mul(self, q: Quaternion) -> Quaternion {
        self.multiplied(&q)
    }
}
impl std::ops::Mul<f64> for Quaternion {
    type Output = Quaternion;
    #[inline]
    fn mul(self, s: f64) -> Quaternion {
        self.scaled(s)
    }
}
impl std::ops::Add for Quaternion {
    type Output = Quaternion;
    #[inline]
    fn add(self, q: Quaternion) -> Quaternion {
        self.added(&q)
    }
}
impl std::ops::Sub for Quaternion {
    type Output = Quaternion;
    #[inline]
    fn sub(self, q: Quaternion) -> Quaternion {
        self.subtracted(&q)
    }
}
impl std::ops::Neg for Quaternion {
    type Output = Quaternion;
    #[inline]
    fn neg(self) -> Quaternion {
        self.negated()
    }
}

/// gp_QuaternionSLerp: spherical linear interpolation.
#[derive(Clone, Copy, Debug, Default)]
pub struct QuaternionSLerp {
    q_start: Quaternion,
    q_end: Quaternion,
    omega: f64,
}

impl QuaternionSLerp {
    /// gp_QuaternionSLerp::Interpolate(QStart, QEnd, T)
    pub fn interpolate_once(start: &Quaternion, end: &Quaternion, t: f64) -> Quaternion {
        QuaternionSLerp::new(start, end).interpolate(t)
    }
    /// gp_QuaternionSLerp(QStart, QEnd) (normalises them)
    pub fn new(start: &Quaternion, end: &Quaternion) -> QuaternionSLerp {
        QuaternionSLerp::from_unit(&start.normalized(), &end.normalized())
    }
    /// gp_QuaternionSLerp::InitFromUnit
    pub fn from_unit(start: &Quaternion, end: &Quaternion) -> QuaternionSLerp {
        let mut s = *start;
        let mut e = *end;
        let mut cos_omega = s.dot(&e);
        if cos_omega < 0.0 {
            cos_omega = -cos_omega;
            e = -e;
        }
        if cos_omega > 0.9999 {
            cos_omega = 0.9999;
        }
        let omega = cos_omega.acos();
        let inv = 1.0 / occt_libm::sin(omega);
        s.scale(inv);
        e.scale(inv);
        QuaternionSLerp { q_start: s, q_end: e, omega }
    }
    /// gp_QuaternionSLerp::Interpolate(T)
    pub fn interpolate(&self, t: f64) -> Quaternion {
        self.q_start * occt_libm::sin((1.0 - t) * self.omega) + self.q_end * occt_libm::sin(t * self.omega)
    }
}

/// gp_QuaternionNLerp: normalised linear interpolation (the result is not renormalised, as in OCCT).
#[derive(Clone, Copy, Debug, Default)]
pub struct QuaternionNLerp {
    q_start: Quaternion,
    q_end: Quaternion,
}

impl QuaternionNLerp {
    pub fn interpolate_once(start: &Quaternion, end: &Quaternion, t: f64) -> Quaternion {
        QuaternionNLerp::new(start, end).interpolate(t)
    }
    pub fn new(start: &Quaternion, end: &Quaternion) -> QuaternionNLerp {
        QuaternionNLerp::from_unit(&start.normalized(), &end.normalized())
    }
    pub fn from_unit(start: &Quaternion, end: &Quaternion) -> QuaternionNLerp {
        let s = *start;
        let mut e = *end;
        if s.dot(&e) < 0.0 {
            e = -e;
        }
        e = e.subtracted(&s);
        QuaternionNLerp { q_start: s, q_end: e }
    }
    pub fn interpolate(&self, t: f64) -> Quaternion {
        self.q_start + self.q_end * t
    }
}

/// gp_TrsfNLerp: interpolates translation and scale linearly, rotation with [`QuaternionNLerp`].
#[derive(Clone, Copy, Debug, Default)]
pub struct TrsfNLerp {
    rot: QuaternionNLerp,
    start: Trsf,
    end: Trsf,
}

impl TrsfNLerp {
    pub fn new(start: &Trsf, end: &Trsf) -> TrsfNLerp {
        TrsfNLerp { rot: QuaternionNLerp::new(&start.get_rotation(), &end.get_rotation()), start: *start, end: *end }
    }
    /// gp_TrsfNLerp::Interpolate: Err only if the interpolated scale is null.
    pub fn interpolate(&self, t: f64) -> Result<Trsf> {
        if (t - 0.0).abs() < precision::confusion() {
            return Ok(self.start);
        } else if (t - 1.0).abs() < precision::confusion() {
            return Ok(self.end);
        }
        let (l0, l1) = (self.start.loc, self.end.loc);
        let loc: XYZ = (1.0 - t) * l0 + t * l1;
        let rot = self.rot.interpolate(t);
        let scale = (1.0 - t) * self.start.scale + t * self.end.scale;
        let mut r = Trsf::new();
        r.set_rotation_quat(&rot);
        r.set_translation_part(&Vec3(loc));
        r.set_scale_factor(scale)?;
        Ok(r)
    }
}

impl Trsf {
    /// gp_Trsf::SetRotation(gp_Quaternion)
    pub fn set_rotation_quat(&mut self, r: &Quaternion) {
        self.shape = TrsfForm::Rotation;
        self.scale = 1.;
        self.loc = XYZ::new(0., 0., 0.);
        self.matrix = r.get_matrix();
    }
    /// gp_Trsf::SetRotationPart: replaces the rotation, keeps translation and scale.
    pub fn set_rotation_part(&mut self, r: &Quaternion) {
        let has_rotation = !r.is_equal(&Quaternion::default());
        if has_rotation {
            self.matrix = r.get_matrix();
        } else {
            self.matrix.set_identity();
        }
        use TrsfForm::*;
        match self.shape {
            Identity => {
                if has_rotation {
                    self.shape = Rotation;
                }
            }
            Rotation => {
                if !has_rotation {
                    self.shape = Identity;
                }
            }
            _ => {
                if has_rotation {
                    self.shape = CompoundTrsf;
                }
            }
        }
    }
    /// gp_Trsf::SetTransformation(gp_Quaternion, gp_Vec)
    pub fn set_transformation_quat(&mut self, r: &Quaternion, t: &Vec3) {
        self.shape = TrsfForm::CompoundTrsf;
        self.scale = 1.;
        self.loc = t.0;
        self.matrix = r.get_matrix();
    }
    /// gp_Trsf::GetRotation(): the rotation part as a quaternion.
    #[inline]
    pub fn get_rotation(&self) -> Quaternion {
        Quaternion::from_mat(&self.matrix)
    }
    /// gp_Trsf::GetRotation(Axis, Angle)
    pub fn get_rotation_axis_angle(&self) -> (XYZ, f64) {
        let (v, a) = self.get_rotation().get_vector_and_angle();
        (v.0, a)
    }
}


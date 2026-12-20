//! gp_Ax1: an axis, a point and a direction (ported from gp_Ax1.hxx, gp_Ax1.cxx).

use crate::ax2::Ax2;
use crate::dir::D;
use crate::trsf::Trsf;
use crate::xyz::{Dir, Pnt, Vec3, XYZ};

/// gp_Ax1
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Ax1 {
    pub(crate) loc: Pnt,
    pub(crate) vdir: Dir,
}

impl Default for Ax1 {
    /// gp_Ax1(): origin, +Z.
    fn default() -> Self {
        Ax1 { loc: Pnt::new(0.0, 0.0, 0.0), vdir: Dir::DZ }
    }
}

impl Ax1 {
    /// gp_Ax1(P, V)
    #[inline]
    pub const fn new(p: Pnt, v: Dir) -> Ax1 {
        Ax1 { loc: p, vdir: v }
    }
    /// gp_Ax1(P, D)
    #[inline]
    pub const fn from_pnt_d(p: Pnt, d: D) -> Ax1 {
        Ax1 { loc: p, vdir: Dir::from_d(d) }
    }
    /// gp_Ax1(D): at the origin.
    #[inline]
    pub const fn from_d(d: D) -> Ax1 {
        Ax1 { loc: Pnt(XYZ::new(0.0, 0.0, 0.0)), vdir: Dir::from_d(d) }
    }
    #[inline]
    pub fn set_direction(&mut self, v: Dir) {
        self.vdir = v;
    }
    #[inline]
    pub fn set_location(&mut self, p: Pnt) {
        self.loc = p;
    }
    #[inline]
    pub fn direction(&self) -> &Dir {
        &self.vdir
    }
    #[inline]
    pub fn location(&self) -> &Pnt {
        &self.loc
    }
    /// gp_Ax1::IsCoaxial
    pub fn is_coaxial(&self, other: &Ax1, ang_tol: f64, lin_tol: f64) -> bool {
        let mut xyz1 = self.loc.0;
        xyz1.subtract(other.loc.0);
        xyz1.cross(other.vdir.0);
        let d1 = xyz1.modulus();
        let mut xyz2 = other.loc.0;
        xyz2.subtract(self.loc.0);
        xyz2.cross(self.vdir.0);
        let d2 = xyz2.modulus();
        self.vdir.is_equal(&other.vdir, ang_tol) && d1 <= lin_tol && d2 <= lin_tol
    }
    #[inline]
    pub fn is_normal(&self, other: &Ax1, ang_tol: f64) -> bool {
        self.vdir.is_normal(&other.vdir, ang_tol)
    }
    #[inline]
    pub fn is_opposite(&self, other: &Ax1, ang_tol: f64) -> bool {
        self.vdir.is_opposite(&other.vdir, ang_tol)
    }
    #[inline]
    pub fn is_parallel(&self, other: &Ax1, ang_tol: f64) -> bool {
        self.vdir.is_parallel(&other.vdir, ang_tol)
    }
    #[inline]
    pub fn angle(&self, other: &Ax1) -> f64 {
        self.vdir.angle(&other.vdir)
    }
    #[inline]
    pub fn reverse(&mut self) {
        self.vdir.reverse();
    }
    #[inline]
    pub fn reversed(&self) -> Ax1 {
        Ax1::new(self.loc, self.vdir.reversed())
    }
    /// gp_Ax1::Mirror(gp_Pnt)
    #[inline]
    pub fn mirror(&mut self, p: &Pnt) {
        self.loc.mirror(p);
        self.vdir.reverse();
    }
    #[inline]
    pub fn mirrored(&self, p: &Pnt) -> Ax1 {
        let mut a = *self;
        a.mirror(p);
        a
    }
    /// gp_Ax1::Mirror(gp_Ax1): note OCCT mirrors the direction with gp_Dir::Mirror(gp_Dir), not the (buggy)
    /// gp_Dir::Mirror(gp_Ax1).
    #[inline]
    pub fn mirror_ax1(&mut self, a1: &Ax1) {
        self.loc.mirror_ax1(a1);
        self.vdir.mirror(&a1.vdir);
    }
    #[inline]
    pub fn mirrored_ax1(&self, a1: &Ax1) -> Ax1 {
        let mut a = *self;
        a.mirror_ax1(a1);
        a
    }
    /// gp_Ax1::Mirror(gp_Ax2)
    #[inline]
    pub fn mirror_ax2(&mut self, a2: &Ax2) {
        self.loc.mirror_ax2(a2);
        self.vdir.mirror_ax2(a2);
    }
    #[inline]
    pub fn mirrored_ax2(&self, a2: &Ax2) -> Ax1 {
        let mut a = *self;
        a.mirror_ax2(a2);
        a
    }
    /// gp_Ax1::Rotate
    #[inline]
    pub fn rotate(&mut self, a1: &Ax1, ang: f64) {
        self.loc.rotate(a1, ang);
        self.vdir.rotate(a1, ang);
    }
    #[inline]
    pub fn rotated(&self, a1: &Ax1, ang: f64) -> Ax1 {
        let mut a = *self;
        a.rotate(a1, ang);
        a
    }
    /// gp_Ax1::Scale
    #[inline]
    pub fn scale(&mut self, p: &Pnt, s: f64) {
        self.loc.scale(p, s);
        if s < 0.0 {
            self.vdir.reverse();
        }
    }
    #[inline]
    pub fn scaled(&self, p: &Pnt, s: f64) -> Ax1 {
        let mut a = *self;
        a.scale(p, s);
        a
    }
    /// gp_Ax1::Transform
    #[inline]
    pub fn transform(&mut self, t: &Trsf) {
        self.loc.transform(t);
        self.vdir.transform(t);
    }
    #[inline]
    pub fn transformed(&self, t: &Trsf) -> Ax1 {
        let mut a = *self;
        a.transform(t);
        a
    }
    #[inline]
    pub fn translate(&mut self, v: &Vec3) {
        self.loc.translate(v);
    }
    #[inline]
    pub fn translated(&self, v: &Vec3) -> Ax1 {
        let mut a = *self;
        a.loc.translate(v);
        a
    }
    #[inline]
    pub fn translate_2p(&mut self, p1: &Pnt, p2: &Pnt) {
        self.loc.translate_2p(p1, p2);
    }
    #[inline]
    pub fn translated_2p(&self, p1: &Pnt, p2: &Pnt) -> Ax1 {
        let mut a = *self;
        a.loc.translate_2p(p1, p2);
        a
    }
}

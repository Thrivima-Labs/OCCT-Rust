//! gp_Ax2d: a 2D axis (ported from gp_Ax2d.hxx, gp_Ax2d.cxx).

use super::dir2d::{D2d, Dir2d};
use super::pnt2d::Pnt2d;
use super::trsf2d::Trsf2d;
use super::vec2d::Vec2d;
use super::xy::XY;

/// gp_Ax2d
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Ax2d {
    pub(crate) loc: Pnt2d,
    pub(crate) vdir: Dir2d,
}

impl Ax2d {
    #[inline]
    pub const fn new(p: Pnt2d, v: Dir2d) -> Ax2d {
        Ax2d { loc: p, vdir: v }
    }
    #[inline]
    pub const fn from_pnt_d(p: Pnt2d, d: D2d) -> Ax2d {
        Ax2d {
            loc: p,
            vdir: Dir2d::from_d(d),
        }
    }
    #[inline]
    pub const fn from_d(d: D2d) -> Ax2d {
        Ax2d {
            loc: Pnt2d(XY::new(0.0, 0.0)),
            vdir: Dir2d::from_d(d),
        }
    }
    #[inline]
    pub fn set_location(&mut self, p: Pnt2d) {
        self.loc = p;
    }
    #[inline]
    pub fn set_direction(&mut self, v: Dir2d) {
        self.vdir = v;
    }
    #[inline]
    pub fn location(&self) -> &Pnt2d {
        &self.loc
    }
    #[inline]
    pub fn direction(&self) -> &Dir2d {
        &self.vdir
    }
    /// gp_Ax2d::IsCoaxial
    pub fn is_coaxial(&self, other: &Ax2d, ang_tol: f64, lin_tol: f64) -> bool {
        let mut xy1 = self.loc.0;
        xy1.subtract(other.loc.0);
        let mut d1 = xy1.crossed(other.vdir.0);
        if d1 < 0.0 {
            d1 = -d1;
        }
        let mut xy2 = other.loc.0;
        xy2.subtract(self.loc.0);
        let mut d2 = xy2.crossed(self.vdir.0);
        if d2 < 0.0 {
            d2 = -d2;
        }
        self.vdir.is_parallel(&other.vdir, ang_tol) && d1 <= lin_tol && d2 <= lin_tol
    }
    #[inline]
    pub fn is_normal(&self, o: &Ax2d, ang_tol: f64) -> bool {
        self.vdir.is_normal(&o.vdir, ang_tol)
    }
    #[inline]
    pub fn is_opposite(&self, o: &Ax2d, ang_tol: f64) -> bool {
        self.vdir.is_opposite(&o.vdir, ang_tol)
    }
    #[inline]
    pub fn is_parallel(&self, o: &Ax2d, ang_tol: f64) -> bool {
        self.vdir.is_parallel(&o.vdir, ang_tol)
    }
    #[inline]
    pub fn angle(&self, o: &Ax2d) -> f64 {
        self.vdir.angle(&o.vdir)
    }
    #[inline]
    pub fn reverse(&mut self) {
        self.vdir.reverse();
    }
    #[inline]
    pub fn reversed(&self) -> Ax2d {
        let mut a = *self;
        a.reverse();
        a
    }
    /// gp_Ax2d::Mirror(gp_Pnt2d)
    #[inline]
    pub fn mirror(&mut self, p: &Pnt2d) {
        self.loc.mirror(p);
        self.vdir.reverse();
    }
    #[inline]
    pub fn mirrored(&self, p: &Pnt2d) -> Ax2d {
        let mut a = *self;
        a.mirror(p);
        a
    }
    /// gp_Ax2d::Mirror(gp_Ax2d)
    #[inline]
    pub fn mirror_ax2d(&mut self, a: &Ax2d) {
        self.loc.mirror_ax2d(a);
        self.vdir.mirror(&a.vdir);
    }
    #[inline]
    pub fn mirrored_ax2d(&self, a: &Ax2d) -> Ax2d {
        let mut r = *self;
        r.mirror_ax2d(a);
        r
    }
    /// gp_Ax2d::Rotate
    #[inline]
    pub fn rotate(&mut self, p: &Pnt2d, ang: f64) {
        self.loc.rotate(p, ang);
        self.vdir.rotate(ang);
    }
    #[inline]
    pub fn rotated(&self, p: &Pnt2d, ang: f64) -> Ax2d {
        let mut a = *self;
        a.rotate(p, ang);
        a
    }
    /// gp_Ax2d::Scale
    #[inline]
    pub fn scale(&mut self, p: &Pnt2d, s: f64) {
        self.loc.scale(p, s);
        if s < 0.0 {
            self.vdir.reverse();
        }
    }
    #[inline]
    pub fn scaled(&self, p: &Pnt2d, s: f64) -> Ax2d {
        let mut a = *self;
        a.scale(p, s);
        a
    }
    #[inline]
    pub fn transform(&mut self, t: &Trsf2d) {
        self.loc.transform(t);
        self.vdir.transform(t);
    }
    #[inline]
    pub fn transformed(&self, t: &Trsf2d) -> Ax2d {
        let mut a = *self;
        a.transform(t);
        a
    }
    #[inline]
    pub fn translate(&mut self, v: &Vec2d) {
        self.loc.translate(v);
    }
    #[inline]
    pub fn translated(&self, v: &Vec2d) -> Ax2d {
        let mut a = *self;
        a.loc.translate(v);
        a
    }
    #[inline]
    pub fn translate_2p(&mut self, p1: &Pnt2d, p2: &Pnt2d) {
        self.loc.translate_2p(p1, p2);
    }
    #[inline]
    pub fn translated_2p(&self, p1: &Pnt2d, p2: &Pnt2d) -> Ax2d {
        let mut a = *self;
        a.loc.translate_2p(p1, p2);
        a
    }
}

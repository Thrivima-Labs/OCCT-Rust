//! gp_Lin: an infinite line (ported from gp_Lin.hxx, gp_Lin.cxx).

use crate::error::Result;
use crate::precision::REAL_SMALL as RESOLUTION;
use crate::{Ax1, Ax2, Dir, Pnt, Trsf, Vec3};

/// gp_Lin
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Lin {
    pub(crate) pos: Ax1,
}

impl Lin {
    /// gp_Lin(A1)
    #[inline]
    pub const fn new(a1: Ax1) -> Lin {
        Lin { pos: a1 }
    }
    /// gp_Lin(P, V)
    #[inline]
    pub const fn from_pnt_dir(p: Pnt, v: Dir) -> Lin {
        Lin { pos: Ax1::new(p, v) }
    }
    #[inline]
    pub fn reverse(&mut self) {
        self.pos.reverse();
    }
    #[inline]
    pub fn reversed(&self) -> Lin {
        Lin { pos: self.pos.reversed() }
    }
    #[inline]
    pub fn set_direction(&mut self, v: Dir) {
        self.pos.set_direction(v);
    }
    #[inline]
    pub fn set_location(&mut self, p: Pnt) {
        self.pos.set_location(p);
    }
    #[inline]
    pub fn set_position(&mut self, a1: Ax1) {
        self.pos = a1;
    }
    #[inline]
    pub fn direction(&self) -> &Dir {
        self.pos.direction()
    }
    #[inline]
    pub fn location(&self) -> &Pnt {
        self.pos.location()
    }
    #[inline]
    pub fn position(&self) -> &Ax1 {
        &self.pos
    }
    /// gp_Lin::Angle
    #[inline]
    pub fn angle(&self, other: &Lin) -> f64 {
        self.pos.direction().angle(other.pos.direction())
    }
    /// gp_Lin::Contains
    #[inline]
    pub fn contains(&self, p: &Pnt, lin_tol: f64) -> bool {
        self.distance(p) <= lin_tol
    }
    /// gp_Lin::Distance(gp_Pnt)
    #[inline]
    pub fn distance(&self, p: &Pnt) -> f64 {
        let mut c = p.0;
        c.subtract(self.pos.loc.0);
        c.cross(self.pos.vdir.0);
        c.modulus()
    }
    /// gp_Lin::Distance(gp_Lin)
    pub fn distance_lin(&self, other: &Lin) -> f64 {
        if self.pos.is_parallel(&other.pos, RESOLUTION) {
            other.distance(&self.pos.loc)
        } else {
            let dir = self.pos.vdir.crossed_nc(&other.pos.vdir);
            Vec3::from_points(&self.pos.loc, &other.pos.loc).dot(&Vec3::from_dir(&dir)).abs()
        }
    }
    /// gp_Lin::SquareDistance(gp_Pnt)
    #[inline]
    pub fn square_distance(&self, p: &Pnt) -> f64 {
        let l = self.pos.loc;
        let mut v = Vec3::new(p.x() - l.x(), p.y() - l.y(), p.z() - l.z());
        v.cross(&Vec3::from_dir(&self.pos.vdir));
        v.square_magnitude()
    }
    /// gp_Lin::SquareDistance(gp_Lin)
    #[inline]
    pub fn square_distance_lin(&self, other: &Lin) -> f64 {
        let d = self.distance_lin(other);
        d * d
    }
    /// gp_Lin::Normal: the line through P perpendicular to this one; Err when P is on the line.
    pub fn normal(&self, p: &Pnt) -> Result<Lin> {
        let l = self.pos.loc;
        let v = Dir::new(p.x() - l.x(), p.y() - l.y(), p.z() - l.z())?;
        let n = self.pos.vdir;
        let v = n.cross_crossed(&v, &n)?;
        Ok(Lin::from_pnt_dir(*p, v))
    }
    #[inline]
    pub fn mirror(&mut self, p: &Pnt) {
        self.pos.mirror(p);
    }
    #[inline]
    pub fn mirrored(&self, p: &Pnt) -> Lin {
        Lin { pos: self.pos.mirrored(p) }
    }
    #[inline]
    pub fn mirror_ax1(&mut self, a1: &Ax1) {
        self.pos.mirror_ax1(a1);
    }
    #[inline]
    pub fn mirrored_ax1(&self, a1: &Ax1) -> Lin {
        Lin { pos: self.pos.mirrored_ax1(a1) }
    }
    #[inline]
    pub fn mirror_ax2(&mut self, a2: &Ax2) {
        self.pos.mirror_ax2(a2);
    }
    #[inline]
    pub fn mirrored_ax2(&self, a2: &Ax2) -> Lin {
        Lin { pos: self.pos.mirrored_ax2(a2) }
    }
    #[inline]
    pub fn rotate(&mut self, a1: &Ax1, ang: f64) {
        self.pos.rotate(a1, ang);
    }
    #[inline]
    pub fn rotated(&self, a1: &Ax1, ang: f64) -> Lin {
        Lin { pos: self.pos.rotated(a1, ang) }
    }
    #[inline]
    pub fn scale(&mut self, p: &Pnt, s: f64) {
        self.pos.scale(p, s);
    }
    #[inline]
    pub fn scaled(&self, p: &Pnt, s: f64) -> Lin {
        Lin { pos: self.pos.scaled(p, s) }
    }
    #[inline]
    pub fn transform(&mut self, t: &Trsf) {
        self.pos.transform(t);
    }
    #[inline]
    pub fn transformed(&self, t: &Trsf) -> Lin {
        Lin { pos: self.pos.transformed(t) }
    }
    #[inline]
    pub fn translate(&mut self, v: &Vec3) {
        self.pos.translate(v);
    }
    #[inline]
    pub fn translated(&self, v: &Vec3) -> Lin {
        Lin { pos: self.pos.translated(v) }
    }
    /// gp_Lin::Translate(P1, P2): location += P2, then -= P1.
    #[inline]
    pub fn translate_2p(&mut self, p1: &Pnt, p2: &Pnt) {
        self.pos.translate_2p(p1, p2);
    }
    /// gp_Lin::Translated(P1, P2): unlike `translate_2p`, OCCT goes through gp_Vec(P1, P2) here (other rounding).
    #[inline]
    pub fn translated_2p(&self, p1: &Pnt, p2: &Pnt) -> Lin {
        Lin { pos: self.pos.translated(&Vec3::from_points(p1, p2)) }
    }
}

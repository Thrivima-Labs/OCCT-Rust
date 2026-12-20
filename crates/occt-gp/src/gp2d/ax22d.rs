//! gp_Ax22d: a 2D coordinate system, right- or left-handed (ported from gp_Ax22d.hxx, gp_Ax22d.cxx).

use super::ax2d::Ax2d;
use super::dir2d::{D2d, Dir2d};
use super::pnt2d::Pnt2d;
use super::trsf2d::Trsf2d;
use super::vec2d::Vec2d;

/// gp_Ax22d
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Ax22d {
    pub(crate) point: Pnt2d,
    pub(crate) vydir: Dir2d,
    pub(crate) vxdir: Dir2d,
}

impl Default for Ax22d {
    fn default() -> Self {
        Ax22d {
            point: Pnt2d::default(),
            vydir: Dir2d::from_d(D2d::Y),
            vxdir: Dir2d::default(),
        }
    }
}

impl Ax22d {
    /// gp_Ax22d(P, Vx, Vy): Y is rebuilt perpendicular to Vx, on the side of Vy.
    pub fn new(p: Pnt2d, vx: Dir2d, vy: Dir2d) -> Ax22d {
        let mut a = Ax22d {
            point: p,
            vydir: vy,
            vxdir: vx,
        };
        let v = vx.crossed(&vy);
        if v >= 0.0 {
            a.vydir.set_coord_nc(-a.vxdir.y(), a.vxdir.x());
        } else {
            a.vydir.set_coord_nc(a.vxdir.y(), -a.vxdir.x());
        }
        a
    }
    /// gp_Ax22d(P, V, Sense)
    pub fn from_pnt_dir(p: Pnt2d, v: Dir2d, is_sense: bool) -> Ax22d {
        let mut vydir = Dir2d::default();
        if is_sense {
            vydir.set_coord_nc(-v.y(), v.x());
        } else {
            vydir.set_coord_nc(v.y(), -v.x());
        }
        Ax22d {
            point: p,
            vydir,
            vxdir: v,
        }
    }
    /// gp_Ax22d(A, Sense)
    #[inline]
    pub fn from_ax2d(a: &Ax2d, is_sense: bool) -> Ax22d {
        Ax22d::from_pnt_dir(a.loc, a.vdir, is_sense)
    }
    /// Restores an exact state (no check).
    #[inline]
    pub const fn from_parts_unchecked(p: Pnt2d, vx: Dir2d, vy: Dir2d) -> Ax22d {
        Ax22d {
            point: p,
            vydir: vy,
            vxdir: vx,
        }
    }
    #[inline]
    pub fn set_axis(&mut self, a: &Ax22d) {
        self.point = a.point;
        self.vxdir = a.vxdir;
        self.vydir = a.vydir;
    }
    /// gp_Ax22d::SetXAxis
    pub fn set_x_axis(&mut self, a: &Ax2d) {
        let sign = self.vxdir.crossed(&self.vydir) >= 0.0;
        self.point = a.loc;
        self.vxdir = a.vdir;
        if sign {
            self.vydir.set_coord_nc(-self.vxdir.y(), self.vxdir.x());
        } else {
            self.vydir.set_coord_nc(self.vxdir.y(), -self.vxdir.x());
        }
    }
    /// gp_Ax22d::SetYAxis
    pub fn set_y_axis(&mut self, a: &Ax2d) {
        let sign = self.vxdir.crossed(&self.vydir) >= 0.0;
        self.point = a.loc;
        self.vydir = a.vdir;
        if sign {
            self.vxdir.set_coord_nc(self.vydir.y(), -self.vydir.x());
        } else {
            self.vxdir.set_coord_nc(-self.vydir.y(), self.vydir.x());
        }
    }
    #[inline]
    pub fn set_location(&mut self, p: Pnt2d) {
        self.point = p;
    }
    /// gp_Ax22d::SetXDirection
    pub fn set_x_direction(&mut self, vx: &Dir2d) {
        let sign = self.vxdir.crossed(&self.vydir) >= 0.0;
        self.vxdir = *vx;
        if sign {
            self.vydir.set_coord_nc(-vx.y(), vx.x());
        } else {
            self.vydir.set_coord_nc(vx.y(), -vx.x());
        }
    }
    /// gp_Ax22d::SetYDirection
    pub fn set_y_direction(&mut self, vy: &Dir2d) {
        let sign = self.vxdir.crossed(&self.vydir) >= 0.0;
        self.vydir = *vy;
        if sign {
            self.vxdir.set_coord_nc(vy.y(), -vy.x());
        } else {
            self.vxdir.set_coord_nc(-vy.y(), vy.x());
        }
    }
    #[inline]
    pub fn x_axis(&self) -> Ax2d {
        Ax2d::new(self.point, self.vxdir)
    }
    #[inline]
    pub fn y_axis(&self) -> Ax2d {
        Ax2d::new(self.point, self.vydir)
    }
    #[inline]
    pub fn location(&self) -> &Pnt2d {
        &self.point
    }
    #[inline]
    pub fn x_direction(&self) -> &Dir2d {
        &self.vxdir
    }
    #[inline]
    pub fn y_direction(&self) -> &Dir2d {
        &self.vydir
    }
    /// gp_Ax22d::Mirror(gp_Pnt2d)
    pub fn mirror(&mut self, p: &Pnt2d) {
        self.point.mirror(p);
        self.vxdir.reverse();
        self.vydir.reverse();
    }
    #[inline]
    pub fn mirrored(&self, p: &Pnt2d) -> Ax22d {
        let mut a = *self;
        a.mirror(p);
        a
    }
    /// gp_Ax22d::Mirror(gp_Ax2d)
    pub fn mirror_ax2d(&mut self, a: &Ax2d) {
        self.vydir.mirror_ax2d(a);
        self.vxdir.mirror_ax2d(a);
        self.point.mirror_ax2d(a);
    }
    #[inline]
    pub fn mirrored_ax2d(&self, a: &Ax2d) -> Ax22d {
        let mut r = *self;
        r.mirror_ax2d(a);
        r
    }
    /// gp_Ax22d::Rotate
    pub fn rotate(&mut self, p: &Pnt2d, ang: f64) {
        self.point.rotate(p, ang);
        self.vxdir.rotate(ang);
        self.vydir.rotate(ang);
    }
    #[inline]
    pub fn rotated(&self, p: &Pnt2d, ang: f64) -> Ax22d {
        let mut a = *self;
        a.rotate(p, ang);
        a
    }
    /// gp_Ax22d::Scale
    pub fn scale(&mut self, p: &Pnt2d, s: f64) {
        self.point.scale(p, s);
        if s < 0.0 {
            self.vxdir.reverse();
            self.vydir.reverse();
        }
    }
    #[inline]
    pub fn scaled(&self, p: &Pnt2d, s: f64) -> Ax22d {
        let mut a = *self;
        a.scale(p, s);
        a
    }
    /// gp_Ax22d::Transform
    pub fn transform(&mut self, t: &Trsf2d) {
        self.point.transform(t);
        self.vxdir.transform(t);
        self.vydir.transform(t);
    }
    #[inline]
    pub fn transformed(&self, t: &Trsf2d) -> Ax22d {
        let mut a = *self;
        a.transform(t);
        a
    }
    #[inline]
    pub fn translate(&mut self, v: &Vec2d) {
        self.point.translate(v);
    }
    #[inline]
    pub fn translated(&self, v: &Vec2d) -> Ax22d {
        let mut a = *self;
        a.translate(v);
        a
    }
    #[inline]
    pub fn translate_2p(&mut self, p1: &Pnt2d, p2: &Pnt2d) {
        self.point.translate_2p(p1, p2);
    }
    #[inline]
    pub fn translated_2p(&self, p1: &Pnt2d, p2: &Pnt2d) -> Ax22d {
        let mut a = *self;
        a.translate_2p(p1, p2);
        a
    }
}

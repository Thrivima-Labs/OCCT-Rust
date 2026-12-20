//! gp_Lin2d: an infinite 2D line (ported from gp_Lin2d.hxx, gp_Lin2d.cxx).

use super::ax2d::Ax2d;
use super::dir2d::Dir2d;
use super::pnt2d::Pnt2d;
use super::trsf2d::Trsf2d;
use super::vec2d::Vec2d;
use crate::error::{Error, Result};
use crate::precision::REAL_SMALL as RESOLUTION;

/// gp_Lin2d
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Lin2d {
    pub(crate) pos: Ax2d,
}

impl Lin2d {
    #[inline]
    pub const fn from_ax2d(a: Ax2d) -> Lin2d {
        Lin2d { pos: a }
    }
    #[inline]
    pub const fn new(p: Pnt2d, v: Dir2d) -> Lin2d {
        Lin2d {
            pos: Ax2d::new(p, v),
        }
    }
    /// gp_Lin2d(A, B, C): the line A*X + B*Y + C = 0. Err when A*A + B*B <= gp::Resolution() (a check gp_Lin2d.cxx
    /// compiles out in release builds of OCCT).
    pub fn from_coefficients(a: f64, b: f64, c: f64) -> Result<Lin2d> {
        let norm2 = a * a + b * b;
        if norm2 <= RESOLUTION {
            return Err(Error::Construction("gp_Lin2d() - A*A + B*B is null"));
        }
        let p = Pnt2d::new(-a * c / norm2, -b * c / norm2);
        let v = Dir2d::new_nc(-b, a);
        Ok(Lin2d {
            pos: Ax2d::new(p, v),
        })
    }
    #[inline]
    pub fn reverse(&mut self) {
        self.pos.reverse();
    }
    #[inline]
    pub fn reversed(&self) -> Lin2d {
        Lin2d {
            pos: self.pos.reversed(),
        }
    }
    #[inline]
    pub fn set_direction(&mut self, v: Dir2d) {
        self.pos.set_direction(v);
    }
    #[inline]
    pub fn set_location(&mut self, p: Pnt2d) {
        self.pos.set_location(p);
    }
    #[inline]
    pub fn set_position(&mut self, a: Ax2d) {
        self.pos = a;
    }
    /// gp_Lin2d::Coefficients: (A, B, C) of A*X + B*Y + C = 0.
    #[inline]
    pub fn coefficients(&self) -> (f64, f64, f64) {
        let a = self.pos.vdir.y();
        let b = -self.pos.vdir.x();
        let c = -(a * self.pos.loc.x() + b * self.pos.loc.y());
        (a, b, c)
    }
    #[inline]
    pub fn direction(&self) -> &Dir2d {
        &self.pos.vdir
    }
    #[inline]
    pub fn location(&self) -> &Pnt2d {
        &self.pos.loc
    }
    #[inline]
    pub fn position(&self) -> &Ax2d {
        &self.pos
    }
    #[inline]
    pub fn angle(&self, o: &Lin2d) -> f64 {
        self.pos.vdir.angle(&o.pos.vdir)
    }
    #[inline]
    pub fn contains(&self, p: &Pnt2d, lin_tol: f64) -> bool {
        self.distance(p) <= lin_tol
    }
    /// gp_Lin2d::Distance(gp_Pnt2d)
    #[inline]
    pub fn distance(&self, p: &Pnt2d) -> f64 {
        let mut c = p.0;
        c.subtract(self.pos.loc.0);
        c.crossed(self.pos.vdir.0).abs()
    }
    /// gp_Lin2d::Distance(gp_Lin2d): 0 unless parallel.
    #[inline]
    pub fn distance_lin(&self, o: &Lin2d) -> f64 {
        let mut d = 0.0;
        if self.pos.is_parallel(&o.pos, RESOLUTION) {
            d = o.distance(&self.pos.loc);
        }
        d
    }
    #[inline]
    pub fn square_distance(&self, p: &Pnt2d) -> f64 {
        let mut c = p.0;
        c.subtract(self.pos.loc.0);
        let d = c.crossed(self.pos.vdir.0);
        d * d
    }
    #[inline]
    pub fn square_distance_lin(&self, o: &Lin2d) -> f64 {
        let mut d = 0.0;
        if self.pos.is_parallel(&o.pos, RESOLUTION) {
            d = o.square_distance(&self.pos.loc);
        }
        d
    }
    /// gp_Lin2d::Normal: the line through `p` normal to this one.
    #[inline]
    pub fn normal(&self, p: &Pnt2d) -> Lin2d {
        Lin2d {
            pos: Ax2d::new(*p, Dir2d::new_nc(-(self.pos.vdir.y()), self.pos.vdir.x())),
        }
    }
}

/// The transformation methods every 2D curve delegates to its position (Mirror, Rotate, Translate), with the
/// `*ed` copying forms.
macro_rules! delegate_pos_moves {
    ($t:ty) => {
        impl $t {
            #[inline]
            pub fn mirror(&mut self, p: &Pnt2d) {
                self.pos.mirror(p);
            }
            #[inline]
            pub fn mirrored(&self, p: &Pnt2d) -> Self {
                let mut r = *self;
                r.pos.mirror(p);
                r
            }
            #[inline]
            pub fn mirror_ax2d(&mut self, a: &Ax2d) {
                self.pos.mirror_ax2d(a);
            }
            #[inline]
            pub fn mirrored_ax2d(&self, a: &Ax2d) -> Self {
                let mut r = *self;
                r.pos.mirror_ax2d(a);
                r
            }
            #[inline]
            pub fn rotate(&mut self, p: &Pnt2d, ang: f64) {
                self.pos.rotate(p, ang);
            }
            #[inline]
            pub fn rotated(&self, p: &Pnt2d, ang: f64) -> Self {
                let mut r = *self;
                r.pos.rotate(p, ang);
                r
            }
            #[inline]
            pub fn translate(&mut self, v: &Vec2d) {
                self.pos.translate(v);
            }
            #[inline]
            pub fn translated(&self, v: &Vec2d) -> Self {
                let mut r = *self;
                r.pos.translate(v);
                r
            }
            #[inline]
            pub fn translate_2p(&mut self, p1: &Pnt2d, p2: &Pnt2d) {
                self.pos.translate_2p(p1, p2);
            }
        }
    };
    ($t:ty, translated_2p) => {
        delegate_pos_moves!($t);
        impl $t {
            #[inline]
            pub fn translated_2p(&self, p1: &Pnt2d, p2: &Pnt2d) -> Self {
                let mut r = *self;
                r.pos.translate_2p(p1, p2);
                r
            }
        }
    };
}
pub(crate) use delegate_pos_moves;

delegate_pos_moves!(Lin2d);

impl Lin2d {
    /// gp_Lin2d::Translated(P1, P2). Unlike the in-place `Translate(P1, P2)` (which adds P2 then subtracts P1), OCCT
    /// translates a copy by `gp_Vec2d(P1, P2)`, i.e. adds the rounded difference P2 - P1.
    #[inline]
    pub fn translated_2p(&self, p1: &Pnt2d, p2: &Pnt2d) -> Lin2d {
        Lin2d {
            pos: self.pos.translated(&Vec2d::from_points(p1, p2)),
        }
    }
    #[inline]
    pub fn scale(&mut self, p: &Pnt2d, s: f64) {
        self.pos.scale(p, s);
    }
    #[inline]
    pub fn scaled(&self, p: &Pnt2d, s: f64) -> Lin2d {
        Lin2d {
            pos: self.pos.scaled(p, s),
        }
    }
    #[inline]
    pub fn transform(&mut self, t: &Trsf2d) {
        self.pos.transform(t);
    }
    #[inline]
    pub fn transformed(&self, t: &Trsf2d) -> Lin2d {
        Lin2d {
            pos: self.pos.transformed(t),
        }
    }
}

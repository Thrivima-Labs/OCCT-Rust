//! gp_Pln: a plane (ported from gp_Pln.hxx, gp_Pln.cxx).

use crate::error::Result;
use crate::precision::REAL_SMALL as RESOLUTION;
use crate::{Ax1, Ax3, Dir, Lin, Pnt};

/// gp_Pln: positioned by an Ax3; its main direction is the normal.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Pln {
    pub(crate) pos: Ax3,
}

impl_moves!(Pln, []);

impl Pln {
    /// gp_Pln(A3)
    #[inline]
    pub const fn new(a3: Ax3) -> Pln {
        Pln { pos: a3 }
    }
    /// gp_Pln(P, V): X direction chosen by OCCT's rule.
    pub fn from_pnt_dir(p: Pnt, v: Dir) -> Pln {
        let (a, b, c) = (v.x(), v.y(), v.z());
        let (aa, ba, ca) = (a.abs(), b.abs(), c.abs());
        let x = if ba <= aa && ba <= ca {
            if aa > ca {
                Dir::new_nc(-c, 0., a)
            } else {
                Dir::new_nc(c, 0., -a)
            }
        } else if aa <= ba && aa <= ca {
            if ba > ca {
                Dir::new_nc(0., -c, b)
            } else {
                Dir::new_nc(0., c, -b)
            }
        } else if aa > ba {
            Dir::new_nc(-b, a, 0.)
        } else {
            Dir::new_nc(b, -a, 0.)
        };
        Pln { pos: Ax3::new_nc(p, v, x) }
    }
    /// gp_Pln(A, B, C, D): the plane A*X + B*Y + C*Z + D = 0. Err when (A, B, C) is null (OCCT's gp_Dir check; a
    /// release OCCT build skips it and returns NaNs).
    pub fn from_coefficients(a: f64, b: f64, c: f64, d: f64) -> Result<Pln> {
        let (aa, ba, ca) = (a.abs(), b.abs(), c.abs());
        let n = Dir::new(a, b, c)?;
        let (p, x) = if ba <= aa && ba <= ca {
            if aa > ca {
                (Pnt::new(-d / a, 0., 0.), Dir::new_nc(-c, 0., a))
            } else {
                (Pnt::new(0., 0., -d / c), Dir::new_nc(c, 0., -a))
            }
        } else if aa <= ba && aa <= ca {
            if ba > ca {
                (Pnt::new(0., -d / b, 0.), Dir::new_nc(0., -c, b))
            } else {
                (Pnt::new(0., 0., -d / c), Dir::new_nc(0., c, -b))
            }
        } else if aa > ba {
            (Pnt::new(-d / a, 0., 0.), Dir::new_nc(-b, a, 0.))
        } else {
            (Pnt::new(0., -d / b, 0.), Dir::new_nc(b, -a, 0.))
        };
        Ok(Pln { pos: Ax3::new_nc(p, n, x) })
    }
    /// gp_Pln::Coefficients: (A, B, C, D), the normal oriented by the handedness of the position.
    pub fn coefficients(&self) -> (f64, f64, f64, f64) {
        let d = self.pos.direction();
        let (a, b, c) = if self.pos.direct() { (d.x(), d.y(), d.z()) } else { (-d.x(), -d.y(), -d.z()) };
        let p = self.pos.location();
        (a, b, c, -(a * p.x() + b * p.y() + c * p.z()))
    }
    #[inline]
    pub fn set_axis(&mut self, a1: &Ax1) -> Result<()> {
        self.pos.set_axis(a1)
    }
    #[inline]
    pub fn set_location(&mut self, p: Pnt) {
        self.pos.set_location(p);
    }
    #[inline]
    pub fn set_position(&mut self, a3: Ax3) {
        self.pos = a3;
    }
    #[inline]
    pub fn u_reverse(&mut self) {
        self.pos.x_reverse();
    }
    #[inline]
    pub fn v_reverse(&mut self) {
        self.pos.y_reverse();
    }
    #[inline]
    pub fn direct(&self) -> bool {
        self.pos.direct()
    }
    #[inline]
    pub fn axis(&self) -> &Ax1 {
        self.pos.axis()
    }
    #[inline]
    pub fn location(&self) -> &Pnt {
        self.pos.location()
    }
    #[inline]
    pub fn position(&self) -> &Ax3 {
        &self.pos
    }
    /// gp_Pln::SignedDistance(gp_Pnt)
    #[inline]
    pub fn signed_distance(&self, p: &Pnt) -> f64 {
        let l = self.pos.location();
        let d = self.pos.direction();
        d.x() * (p.x() - l.x()) + d.y() * (p.y() - l.y()) + d.z() * (p.z() - l.z())
    }
    /// gp_Pln::SignedDistance(gp_Lin): 0 unless the line is parallel to the plane.
    #[inline]
    pub fn signed_distance_lin(&self, l: &Lin) -> f64 {
        if !self.pos.direction().is_normal(l.direction(), RESOLUTION) {
            return 0.;
        }
        self.signed_distance(l.location())
    }
    /// gp_Pln::SignedDistance(gp_Pln): 0 unless the planes are parallel.
    #[inline]
    pub fn signed_distance_pln(&self, o: &Pln) -> f64 {
        if !self.pos.direction().is_parallel(o.pos.direction(), RESOLUTION) {
            return 0.;
        }
        self.signed_distance(o.pos.location())
    }
    #[inline]
    pub fn distance(&self, p: &Pnt) -> f64 {
        self.signed_distance(p).abs()
    }
    #[inline]
    pub fn distance_lin(&self, l: &Lin) -> f64 {
        self.signed_distance_lin(l).abs()
    }
    #[inline]
    pub fn distance_pln(&self, o: &Pln) -> f64 {
        self.signed_distance_pln(o).abs()
    }
    #[inline]
    pub fn square_distance(&self, p: &Pnt) -> f64 {
        let d = self.distance(p);
        d * d
    }
    #[inline]
    pub fn square_distance_lin(&self, l: &Lin) -> f64 {
        let d = self.distance_lin(l);
        d * d
    }
    #[inline]
    pub fn square_distance_pln(&self, o: &Pln) -> f64 {
        let d = self.distance_pln(o);
        d * d
    }
    #[inline]
    pub fn x_axis(&self) -> Ax1 {
        Ax1::new(*self.pos.location(), *self.pos.x_direction())
    }
    #[inline]
    pub fn y_axis(&self) -> Ax1 {
        Ax1::new(*self.pos.location(), *self.pos.y_direction())
    }
    #[inline]
    pub fn contains(&self, p: &Pnt, lin_tol: f64) -> bool {
        self.distance(p) <= lin_tol
    }
    #[inline]
    pub fn contains_lin(&self, l: &Lin, lin_tol: f64, ang_tol: f64) -> bool {
        self.contains(l.location(), lin_tol) && self.pos.direction().is_normal(l.direction(), ang_tol)
    }
}

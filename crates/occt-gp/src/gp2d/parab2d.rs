//! gp_Parab2d (ported from gp_Parab2d.hxx, gp_Parab2d.cxx).

use super::ax22d::Ax22d;
use super::ax2d::Ax2d;
use super::circ2d::reversed_pos;
use super::dir2d::Dir2d;
use super::lin2d::delegate_pos_moves;
use super::pnt2d::Pnt2d;
use super::trsf2d::Trsf2d;
use super::vec2d::Vec2d;
use crate::error::{Error, Result};
use crate::precision::REAL_LAST;
use std::f64::consts::FRAC_PI_2;

/// gp_Parab2d
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Parab2d {
    pub(crate) pos: Ax22d,
    pub(crate) focal_length: f64,
}

impl Default for Parab2d {
    /// gp_Parab2d(): focal length RealLast.
    fn default() -> Self {
        Parab2d {
            pos: Ax22d::default(),
            focal_length: REAL_LAST,
        }
    }
}

impl Parab2d {
    /// gp_Parab2d(MirrorAxis, FocalLength, Sense): Err when the focal length is negative.
    pub fn new(mirror_axis: &Ax2d, focal_length: f64, sense: bool) -> Result<Parab2d> {
        Parab2d::from_ax22d(&Ax22d::from_ax2d(mirror_axis, sense), focal_length)
    }
    /// gp_Parab2d(Axes, FocalLength): Err when the focal length is negative.
    pub fn from_ax22d(axes: &Ax22d, focal_length: f64) -> Result<Parab2d> {
        if focal_length < 0.0 {
            return Err(Error::Construction(
                "gp_Parab2d() - focal length should be >= 0",
            ));
        }
        Ok(Parab2d {
            pos: *axes,
            focal_length,
        })
    }
    /// gp_Parab2d(Directrix, Focus, Sense) (gp_Parab2d.cxx, no check).
    pub fn from_directrix_focus(directrix: &Ax2d, focus: &Pnt2d, sense: bool) -> Parab2d {
        let dir_loc = directrix.loc;
        let dir_vec = directrix.vdir;
        let fvec = Vec2d::from_points(&dir_loc, focus);
        let origin = Pnt2d(dir_loc.0 + dir_vec.0 * fvec.dot(&Vec2d::from_dir(&dir_vec)));
        let apex = Pnt2d((origin.0 + focus.0) * 0.5);
        let focal_length = 0.5 * origin.distance(focus);
        let xdir = if focal_length > 0.0 {
            let d = focus.0 - origin.0;
            Dir2d::new_nc(d.x, d.y)
        } else {
            *directrix
                .rotated(&dir_loc, if sense { -FRAC_PI_2 } else { FRAC_PI_2 })
                .direction()
        };
        Parab2d {
            pos: Ax22d::new(apex, xdir, dir_vec),
            focal_length,
        }
    }
    /// Restores an exact state (no check).
    #[inline]
    pub const fn from_parts_unchecked(pos: Ax22d, focal_length: f64) -> Parab2d {
        Parab2d { pos, focal_length }
    }
    pub fn set_focal(&mut self, f: f64) -> Result<()> {
        if f < 0.0 {
            return Err(Error::Construction(
                "gp_Parab2d::SetFocal() - focal length should be >= 0",
            ));
        }
        self.focal_length = f;
        Ok(())
    }
    #[inline]
    pub fn set_location(&mut self, p: Pnt2d) {
        self.pos.set_location(p);
    }
    #[inline]
    pub fn set_mirror_axis(&mut self, a: &Ax2d) {
        self.pos.set_x_axis(a);
    }
    #[inline]
    pub fn set_axis(&mut self, a: &Ax22d) {
        self.pos.set_axis(a);
    }
    /// gp_Parab2d::Coefficients: A*X^2 + B*Y^2 + 2*C*X*Y + 2*D*X + 2*E*Y + F = 0.
    pub fn coefficients(&self) -> [f64; 6] {
        let p = 2.0 * self.focal_length;
        let mut t = Trsf2d::new();
        t.set_transformation_to(&self.pos.x_axis());
        let m = |r: usize, c: usize| t.scale * t.matrix.m[r][c];
        let (t11, t12, t13) = (m(0, 0), m(0, 1), t.loc.x);
        let (t21, t22, t23) = (m(1, 0), m(1, 1), t.loc.y);
        [
            t21 * t21,
            t22 * t22,
            t21 * t22,
            (t21 * t23) - (p * t11),
            (t22 * t23) - (p * t12),
            (t23 * t23) - (2.0 * p * t13),
        ]
    }
    /// gp_Parab2d::Directrix
    pub fn directrix(&self) -> Ax2d {
        let p = Pnt2d::new(
            self.pos.point.x() - self.focal_length * self.pos.vxdir.x(),
            self.pos.point.y() - self.focal_length * self.pos.vxdir.y(),
        );
        Ax2d::new(p, self.pos.vydir)
    }
    #[inline]
    pub fn focal(&self) -> f64 {
        self.focal_length
    }
    #[inline]
    pub fn focus(&self) -> Pnt2d {
        Pnt2d::new(
            self.pos.point.x() + self.focal_length * self.pos.vxdir.x(),
            self.pos.point.y() + self.focal_length * self.pos.vxdir.y(),
        )
    }
    #[inline]
    pub fn location(&self) -> &Pnt2d {
        &self.pos.point
    }
    #[inline]
    pub fn mirror_axis(&self) -> Ax2d {
        self.pos.x_axis()
    }
    #[inline]
    pub fn axis(&self) -> &Ax22d {
        &self.pos
    }
    #[inline]
    pub fn position(&self) -> &Ax22d {
        &self.pos
    }
    #[inline]
    pub fn parameter(&self) -> f64 {
        2.0 * self.focal_length
    }
    #[inline]
    pub fn reverse(&mut self) {
        self.pos = reversed_pos(&self.pos);
    }
    #[inline]
    pub fn reversed(&self) -> Parab2d {
        let mut r = *self;
        r.reverse();
        r
    }
    #[inline]
    pub fn is_direct(&self) -> bool {
        self.pos.vxdir.crossed(&self.pos.vydir) >= 0.0
    }
    pub fn scale(&mut self, p: &Pnt2d, s: f64) {
        self.focal_length *= s;
        if self.focal_length < 0.0 {
            self.focal_length = -self.focal_length;
        }
        self.pos.scale(p, s);
    }
    #[inline]
    pub fn scaled(&self, p: &Pnt2d, s: f64) -> Parab2d {
        let mut r = *self;
        r.scale(p, s);
        r
    }
    pub fn transform(&mut self, t: &Trsf2d) {
        self.focal_length *= t.scale_factor();
        if self.focal_length < 0.0 {
            self.focal_length = -self.focal_length;
        }
        self.pos.transform(t);
    }
    #[inline]
    pub fn transformed(&self, t: &Trsf2d) -> Parab2d {
        let mut r = *self;
        r.transform(t);
        r
    }
}

delegate_pos_moves!(Parab2d, translated_2p);

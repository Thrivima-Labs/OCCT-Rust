//! gp_Ax3: a coordinate system, right- or left-handed (ported from gp_Ax3.hxx, gp_Ax3.cxx).

use crate::ax1::Ax1;
use crate::ax2::{cross_standard_dir, default_x_direction, perpendicular_x_dir, perpendicular_y_dir, Ax2};
use crate::dir::D;
use crate::error::Result;
use crate::precision;
use crate::trsf::Trsf;
use crate::xyz::{Dir, Pnt, Vec3};

/// gp_Ax3
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Ax3 {
    pub(crate) axis: Ax1,
    pub(crate) vydir: Dir,
    pub(crate) vxdir: Dir,
}

impl Default for Ax3 {
    fn default() -> Self {
        Ax3 { axis: Ax1::default(), vydir: Dir::DY, vxdir: Dir::DX }
    }
}

impl From<&Ax2> for Ax3 {
    /// gp_Ax3(gp_Ax2)
    fn from(a: &Ax2) -> Ax3 {
        Ax3 { axis: a.axis, vydir: a.vydir, vxdir: a.vxdir }
    }
}

impl Ax3 {
    /// gp_Ax3(gp_Ax2)
    #[inline]
    pub fn from_ax2(a: &Ax2) -> Ax3 {
        Ax3::from(a)
    }
    /// gp_Ax3(P, N, Vx): Err when N and Vx are parallel.
    pub fn new(p: Pnt, n: Dir, vx: Dir) -> Result<Ax3> {
        let mut vxdir = n;
        vxdir.cross_cross(&vx, &n)?;
        let mut vydir = n;
        vydir.cross(&vxdir)?;
        Ok(Ax3 { axis: Ax1::new(p, n), vydir, vxdir })
    }
    /// gp_Ax3(P, V)
    pub fn from_pnt_dir(p: Pnt, v: Dir) -> Ax3 {
        let vxdir = default_x_direction(&v);
        let vydir = v.crossed_nc(&vxdir);
        Ax3 { axis: Ax1::new(p, v), vydir, vxdir }
    }
    /// gp_Ax3(P, N, Vx) with standard directions.
    pub const fn from_pnt_d_d(p: Pnt, n: D, vx: D) -> Ax3 {
        Ax3 { axis: Ax1::from_pnt_d(p, n), vydir: Dir::from_d(cross_standard_dir(n, vx)), vxdir: Dir::from_d(vx) }
    }
    /// gp_Ax3(P, D)
    pub const fn from_pnt_d(p: Pnt, v: D) -> Ax3 {
        Ax3 {
            axis: Ax1::from_pnt_d(p, v),
            vydir: Dir::from_d(perpendicular_y_dir(v)),
            vxdir: Dir::from_d(perpendicular_x_dir(v)),
        }
    }
    /// gp_Ax3(D)
    pub const fn from_d(v: D) -> Ax3 {
        Ax3::from_pnt_d(Pnt::new(0., 0., 0.), v)
    }
    /// Restores an exact state (no check).
    pub const fn from_parts_unchecked(p: Pnt, n: Dir, vx: Dir, vy: Dir) -> Ax3 {
        Ax3 { axis: Ax1::new(p, n), vydir: vy, vxdir: vx }
    }
    #[inline]
    pub fn x_reverse(&mut self) {
        self.vxdir.reverse();
    }
    #[inline]
    pub fn y_reverse(&mut self) {
        self.vydir.reverse();
    }
    #[inline]
    pub fn z_reverse(&mut self) {
        self.axis.reverse();
    }
    /// gp_Ax3::SetAxis
    pub fn set_axis(&mut self, a1: &Ax1) -> Result<()> {
        self.axis.loc = a1.loc;
        self.set_direction(&a1.vdir)
    }
    /// gp_Ax3::SetDirection
    pub fn set_direction(&mut self, v: &Dir) -> Result<()> {
        let dot = v.dot(&self.vxdir);
        if 1. - dot.abs() <= precision::angular() {
            if dot > 0. {
                self.vxdir = self.vydir;
                self.vydir = self.axis.vdir;
            } else {
                self.vxdir = self.axis.vdir;
            }
            self.axis.vdir = *v;
        } else {
            let direct = self.direct();
            let vx = v.cross_crossed(&self.vxdir, v)?;
            let vy = if direct { v.crossed(&vx)? } else { vx.crossed(v)? };
            self.axis.vdir = *v;
            self.vxdir = vx;
            self.vydir = vy;
        }
        Ok(())
    }
    #[inline]
    pub fn set_location(&mut self, p: Pnt) {
        self.axis.loc = p;
    }
    /// gp_Ax3::SetXDirection
    pub fn set_x_direction(&mut self, vx: &Dir) -> Result<()> {
        let dot = vx.dot(&self.axis.vdir);
        if 1. - dot.abs() <= precision::angular() {
            if dot > 0. {
                self.axis.vdir = self.vxdir;
                self.vydir = -self.vydir;
            } else {
                self.axis.vdir = self.vxdir;
            }
            self.vxdir = *vx;
        } else {
            let direct = self.direct();
            let n = self.axis.vdir;
            let x = n.cross_crossed(vx, &n)?;
            let y = if direct { n.crossed(&x)? } else { x.crossed(&n)? };
            self.vxdir = x;
            self.vydir = y;
        }
        Ok(())
    }
    /// gp_Ax3::SetYDirection
    pub fn set_y_direction(&mut self, vy: &Dir) -> Result<()> {
        let dot = vy.dot(&self.axis.vdir);
        if 1. - dot.abs() <= precision::angular() {
            if dot > 0. {
                self.axis.vdir = self.vydir;
                self.vxdir = -self.vxdir;
            } else {
                self.axis.vdir = self.vydir;
            }
            self.vydir = *vy;
        } else {
            let is_direct = self.direct();
            let n = self.axis.vdir;
            let mut x = vy.crossed(&n)?;
            let y = n.crossed(&x)?;
            if !is_direct {
                x.reverse();
            }
            self.vxdir = x;
            self.vydir = y;
        }
        Ok(())
    }
    #[inline]
    pub fn angle(&self, other: &Ax3) -> f64 {
        self.axis.angle(&other.axis)
    }
    #[inline]
    pub fn axis(&self) -> &Ax1 {
        &self.axis
    }
    /// gp_Ax3::Ax2: the right-handed system with the same X direction (main direction reversed if indirect).
    pub fn ax2(&self) -> Result<Ax2> {
        let mut zz = self.axis.vdir;
        if !self.direct() {
            zz.reverse();
        }
        Ax2::new(self.axis.loc, zz, self.vxdir)
    }
    #[inline]
    pub fn direction(&self) -> &Dir {
        &self.axis.vdir
    }
    #[inline]
    pub fn location(&self) -> &Pnt {
        &self.axis.loc
    }
    #[inline]
    pub fn x_direction(&self) -> &Dir {
        &self.vxdir
    }
    #[inline]
    pub fn y_direction(&self) -> &Dir {
        &self.vydir
    }
    /// gp_Ax3::Direct: true for a right-handed system.
    #[inline]
    pub fn direct(&self) -> bool {
        self.vxdir.crossed_nc(&self.vydir).dot(&self.axis.vdir) > 0.
    }
    /// gp_Ax3::IsCoplanar(gp_Ax3)
    pub fn is_coplanar(&self, other: &Ax3, lin_tol: f64, ang_tol: f64) -> bool {
        let v = Vec3::from_points(&self.axis.loc, &other.axis.loc);
        let mut d1 = Vec3::from_dir(&self.axis.vdir).dot(&v);
        if d1 < 0. {
            d1 = -d1;
        }
        let mut d2 = Vec3::from_dir(&other.axis.vdir).dot(&v);
        if d2 < 0. {
            d2 = -d2;
        }
        d1 <= lin_tol && d2 <= lin_tol && self.axis.is_parallel(&other.axis, ang_tol)
    }
    /// gp_Ax3::IsCoplanar(gp_Ax1)
    pub fn is_coplanar_ax1(&self, a1: &Ax1, lin_tol: f64, ang_tol: f64) -> bool {
        let v = Vec3::from_points(&self.axis.loc, &a1.loc);
        let mut d1 = Vec3::from_dir(&self.axis.vdir).dot(&v);
        if d1 < 0. {
            d1 = -d1;
        }
        let d2 = Vec3::from_dir(&a1.vdir).crossed(&v).magnitude();
        d1 <= lin_tol && d2 <= lin_tol && self.axis.is_normal(a1, ang_tol)
    }
    /// gp_Ax3::Mirror(gp_Pnt)
    pub fn mirror(&mut self, p: &Pnt) {
        self.axis.mirror(p);
        self.vxdir.reverse();
        self.vydir.reverse();
    }
    #[inline]
    pub fn mirrored(&self, p: &Pnt) -> Ax3 {
        let mut a = *self;
        a.mirror(p);
        a
    }
    /// gp_Ax3::Mirror(gp_Ax1)
    pub fn mirror_ax1(&mut self, a1: &Ax1) {
        self.vydir.mirror_ax1(a1);
        self.vxdir.mirror_ax1(a1);
        self.axis.mirror_ax1(a1);
    }
    #[inline]
    pub fn mirrored_ax1(&self, a1: &Ax1) -> Ax3 {
        let mut a = *self;
        a.mirror_ax1(a1);
        a
    }
    /// gp_Ax3::Mirror(gp_Ax2)
    pub fn mirror_ax2(&mut self, a2: &Ax2) {
        self.vydir.mirror_ax2(a2);
        self.vxdir.mirror_ax2(a2);
        self.axis.mirror_ax2(a2);
    }
    #[inline]
    pub fn mirrored_ax2(&self, a2: &Ax2) -> Ax3 {
        let mut a = *self;
        a.mirror_ax2(a2);
        a
    }
    /// gp_Ax3::Rotate
    pub fn rotate(&mut self, a1: &Ax1, ang: f64) {
        self.axis.rotate(a1, ang);
        self.vxdir.rotate(a1, ang);
        self.vydir.rotate(a1, ang);
    }
    #[inline]
    pub fn rotated(&self, a1: &Ax1, ang: f64) -> Ax3 {
        let mut a = *self;
        a.rotate(a1, ang);
        a
    }
    /// gp_Ax3::Scale
    pub fn scale(&mut self, p: &Pnt, s: f64) {
        self.axis.scale(p, s);
        if s < 0. {
            self.vxdir.reverse();
            self.vydir.reverse();
        }
    }
    #[inline]
    pub fn scaled(&self, p: &Pnt, s: f64) -> Ax3 {
        let mut a = *self;
        a.scale(p, s);
        a
    }
    /// gp_Ax3::Transform
    pub fn transform(&mut self, t: &Trsf) {
        self.axis.transform(t);
        self.vxdir.transform(t);
        self.vydir.transform(t);
    }
    #[inline]
    pub fn transformed(&self, t: &Trsf) -> Ax3 {
        let mut a = *self;
        a.transform(t);
        a
    }
    #[inline]
    pub fn translate(&mut self, v: &Vec3) {
        self.axis.translate(v);
    }
    #[inline]
    pub fn translated(&self, v: &Vec3) -> Ax3 {
        let mut a = *self;
        a.translate(v);
        a
    }
    /// gp_Ax3::Translate(P1, P2) (through gp_Vec(P1, P2), unlike gp_Ax2).
    #[inline]
    pub fn translate_2p(&mut self, p1: &Pnt, p2: &Pnt) {
        self.translate(&Vec3::from_points(p1, p2));
    }
    #[inline]
    pub fn translated_2p(&self, p1: &Pnt, p2: &Pnt) -> Ax3 {
        self.translated(&Vec3::from_points(p1, p2))
    }
}

impl Ax3 {
    /// gp_Ax3(P, N, Vx) without the parallel check (library callers whose inputs are perpendicular).
    #[inline]
    pub(crate) fn new_nc(p: Pnt, n: Dir, vx: Dir) -> Ax3 {
        let vxdir = n.cross_crossed_nc(&vx, &n);
        let vydir = n.crossed_nc(&vxdir);
        Ax3 { axis: Ax1::new(p, n), vydir, vxdir }
    }
}

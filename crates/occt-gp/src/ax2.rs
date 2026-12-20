//! gp_Ax2: a right-handed coordinate system (ported from gp_Ax2.hxx, gp_Ax2.cxx).

use crate::ax1::Ax1;
use crate::dir::D;
use crate::error::Result;
use crate::precision;
use crate::trsf::Trsf;
use crate::xyz::{Dir, Pnt, Vec3};

/// gp_Ax2: main axis (location + "Z" direction), X and Y directions.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Ax2 {
    pub(crate) axis: Ax1,
    pub(crate) vydir: Dir,
    pub(crate) vxdir: Dir,
}

impl Default for Ax2 {
    /// gp_Ax2(): origin, Z, X.
    fn default() -> Self {
        Ax2 { axis: Ax1::default(), vydir: Dir::DY, vxdir: Dir::DX }
    }
}

pub(crate) const fn perpendicular_x_dir(main: D) -> D {
    match main {
        D::X | D::NX => D::Y,
        D::Y | D::NY => D::Z,
        _ => D::X,
    }
}

pub(crate) const fn perpendicular_y_dir(main: D) -> D {
    match main {
        D::Z => D::Y,
        D::NZ => D::NY,
        D::X => D::Z,
        D::NX => D::NZ,
        D::Y => D::X,
        _ => D::NX,
    }
}

pub(crate) const fn cross_standard_dir(a: D, b: D) -> D {
    match (a, b) {
        (D::X, D::Y) => D::Z,
        (D::X, D::Z) => D::NY,
        (D::X, D::NY) => D::NZ,
        (D::X, D::NZ) => D::Y,
        (D::X, _) => D::Z,
        (D::Y, D::Z) => D::X,
        (D::Y, D::X) => D::NZ,
        (D::Y, D::NX) => D::Z,
        (D::Y, D::NZ) => D::NX,
        (D::Y, _) => D::X,
        (D::Z, D::X) => D::Y,
        (D::Z, D::Y) => D::NX,
        (D::Z, D::NX) => D::NY,
        (D::Z, D::NY) => D::X,
        (D::Z, _) => D::Y,
        (D::NX, D::Y) => D::NZ,
        (D::NX, D::Z) => D::Y,
        (D::NX, D::NY) => D::Z,
        (D::NX, D::NZ) => D::NY,
        (D::NX, _) => D::NZ,
        (D::NY, D::Z) => D::NX,
        (D::NY, D::X) => D::Z,
        (D::NY, D::NX) => D::NZ,
        (D::NY, D::NZ) => D::X,
        (D::NY, _) => D::NX,
        (D::NZ, D::X) => D::NY,
        (D::NZ, D::Y) => D::X,
        (D::NZ, D::NX) => D::Y,
        (D::NZ, D::NY) => D::NX,
        (D::NZ, _) => D::NY,
    }
}

/// The X direction gp_Ax2(P, V) / gp_Ax3(P, V) pick for a main direction V.
#[inline]
pub(crate) fn default_x_direction(v: &Dir) -> Dir {
    let (a, b, c) = (v.x(), v.y(), v.z());
    let (aa, ba, ca) = (a.abs(), b.abs(), c.abs());
    if ba <= aa && ba <= ca {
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
    }
}

impl Ax2 {
    /// gp_Ax2(P, N, Vx): Err when N and Vx are parallel.
    pub fn new(p: Pnt, n: Dir, vx: Dir) -> Result<Ax2> {
        let mut vxdir = n;
        vxdir.cross_cross(&vx, &n)?;
        let mut vydir = n;
        vydir.cross(&vxdir)?;
        Ok(Ax2 { axis: Ax1::new(p, n), vydir, vxdir })
    }
    /// gp_Ax2(P, V): X direction chosen by OCCT's rule.
    pub fn from_pnt_dir(p: Pnt, v: Dir) -> Ax2 {
        let mut a = Ax2 { axis: Ax1::new(p, v), vydir: Dir::DY, vxdir: Dir::DX };
        let d = default_x_direction(&v);
        a.set_x_direction_nc(&d);
        a
    }
    /// gp_Ax2(P, N, Vx) with standard directions.
    pub const fn from_pnt_d_d(p: Pnt, n: D, vx: D) -> Ax2 {
        Ax2 { axis: Ax1::from_pnt_d(p, n), vydir: Dir::from_d(cross_standard_dir(n, vx)), vxdir: Dir::from_d(vx) }
    }
    /// gp_Ax2(P, D)
    pub const fn from_pnt_d(p: Pnt, v: D) -> Ax2 {
        Ax2 {
            axis: Ax1::from_pnt_d(p, v),
            vydir: Dir::from_d(perpendicular_y_dir(v)),
            vxdir: Dir::from_d(perpendicular_x_dir(v)),
        }
    }
    /// gp_Ax2(D): at the origin.
    pub const fn from_d(v: D) -> Ax2 {
        Ax2::from_pnt_d(Pnt::new(0., 0., 0.), v)
    }
    /// Restores an exact state (no check that the directions form an orthonormal frame).
    pub const fn from_parts_unchecked(p: Pnt, n: Dir, vx: Dir, vy: Dir) -> Ax2 {
        Ax2 { axis: Ax1::new(p, n), vydir: vy, vxdir: vx }
    }
    /// gp_Ax2::SetAxis
    pub fn set_axis(&mut self, a1: &Ax1) -> Result<()> {
        let a = a1.direction().dot(&self.vxdir);
        if (a.abs() - 1.).abs() <= precision::angular() {
            if a > 0. {
                self.vxdir = self.vydir;
                self.vydir = self.axis.vdir;
                self.axis = *a1;
            } else {
                self.vxdir = self.axis.vdir;
                self.axis = *a1;
            }
        } else {
            let n = a1.vdir;
            let vx = n.cross_crossed(&self.vxdir, &n)?;
            let vy = n.crossed(&vx)?;
            self.axis = *a1;
            self.vxdir = vx;
            self.vydir = vy;
        }
        Ok(())
    }
    /// gp_Ax2::SetDirection
    pub fn set_direction(&mut self, v: &Dir) -> Result<()> {
        let a = v.dot(&self.vxdir);
        if (a.abs() - 1.).abs() <= precision::angular() {
            if a > 0. {
                self.vxdir = self.vydir;
                self.vydir = self.axis.vdir;
                self.axis.vdir = *v;
            } else {
                self.vxdir = self.axis.vdir;
                self.axis.vdir = *v;
            }
        } else {
            let vx = v.cross_crossed(&self.vxdir, v)?;
            let vy = v.crossed(&vx)?;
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
    /// gp_Ax2::SetXDirection: Err when Vx is parallel to the main direction.
    pub fn set_x_direction(&mut self, vx: &Dir) -> Result<()> {
        let n = self.axis.vdir;
        let x = n.cross_crossed(vx, &n)?;
        let y = n.crossed(&x)?;
        self.vxdir = x;
        self.vydir = y;
        Ok(())
    }
    #[inline]
    fn set_x_direction_nc(&mut self, vx: &Dir) {
        let n = self.axis.vdir;
        self.vxdir = n.cross_crossed_nc(vx, &n);
        self.vydir = n.crossed_nc(&self.vxdir);
    }
    /// gp_Ax2::SetYDirection: Err when Vy is parallel to the main direction.
    pub fn set_y_direction(&mut self, vy: &Dir) -> Result<()> {
        let n = self.axis.vdir;
        let x = vy.crossed(&n)?;
        let y = n.crossed(&x)?;
        self.vxdir = x;
        self.vydir = y;
        Ok(())
    }
    #[inline]
    pub fn angle(&self, other: &Ax2) -> f64 {
        self.axis.angle(&other.axis)
    }
    #[inline]
    pub fn axis(&self) -> &Ax1 {
        &self.axis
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
    /// gp_Ax2::IsCoplanar(gp_Ax2)
    pub fn is_coplanar(&self, other: &Ax2, lin_tol: f64, ang_tol: f64) -> bool {
        let dd = self.axis.vdir;
        let pp = self.axis.loc;
        let op = other.axis.loc;
        let mut d1 = dd.x() * (op.x() - pp.x()) + dd.y() * (op.y() - pp.y()) + dd.z() * (op.z() - pp.z());
        if d1 < 0. {
            d1 = -d1;
        }
        d1 <= lin_tol && self.axis.is_parallel(&other.axis, ang_tol)
    }
    /// gp_Ax2::IsCoplanar(gp_Ax1)
    pub fn is_coplanar_ax1(&self, a: &Ax1, lin_tol: f64, ang_tol: f64) -> bool {
        let dd = self.axis.vdir;
        let pp = self.axis.loc;
        let ap = a.loc;
        let mut d1 = dd.x() * (ap.x() - pp.x()) + dd.y() * (ap.y() - pp.y()) + dd.z() * (ap.z() - pp.z());
        if d1 < 0. {
            d1 = -d1;
        }
        d1 <= lin_tol && self.axis.is_normal(a, ang_tol)
    }
    /// gp_Ax2::Mirror(gp_Pnt)
    pub fn mirror(&mut self, p: &Pnt) {
        self.axis.loc.mirror(p);
        self.vxdir.reverse();
        self.vydir.reverse();
    }
    #[inline]
    pub fn mirrored(&self, p: &Pnt) -> Ax2 {
        let mut a = *self;
        a.mirror(p);
        a
    }
    /// gp_Ax2::Mirror(gp_Ax1) (uses gp_Dir::Mirror(gp_Ax1), with its OCCT quirk; see [`Dir::mirror_ax1`]).
    pub fn mirror_ax1(&mut self, a1: &Ax1) {
        self.vydir.mirror_ax1(a1);
        self.vxdir.mirror_ax1(a1);
        self.axis.loc.mirror_ax1(a1);
        self.axis.vdir = self.vxdir.crossed_nc(&self.vydir);
    }
    #[inline]
    pub fn mirrored_ax1(&self, a1: &Ax1) -> Ax2 {
        let mut a = *self;
        a.mirror_ax1(a1);
        a
    }
    /// gp_Ax2::Mirror(gp_Ax2)
    pub fn mirror_ax2(&mut self, a2: &Ax2) {
        self.vydir.mirror_ax2(a2);
        self.vxdir.mirror_ax2(a2);
        self.axis.loc.mirror_ax2(a2);
        self.axis.vdir = self.vxdir.crossed_nc(&self.vydir);
    }
    #[inline]
    pub fn mirrored_ax2(&self, a2: &Ax2) -> Ax2 {
        let mut a = *self;
        a.mirror_ax2(a2);
        a
    }
    /// gp_Ax2::Rotate
    pub fn rotate(&mut self, a1: &Ax1, ang: f64) {
        self.axis.loc.rotate(a1, ang);
        self.vxdir.rotate(a1, ang);
        self.vydir.rotate(a1, ang);
        self.axis.vdir = self.vxdir.crossed_nc(&self.vydir);
    }
    #[inline]
    pub fn rotated(&self, a1: &Ax1, ang: f64) -> Ax2 {
        let mut a = *self;
        a.rotate(a1, ang);
        a
    }
    /// gp_Ax2::Scale
    pub fn scale(&mut self, p: &Pnt, s: f64) {
        self.axis.loc.scale(p, s);
        if s < 0.0 {
            self.vxdir.reverse();
            self.vydir.reverse();
        }
    }
    #[inline]
    pub fn scaled(&self, p: &Pnt, s: f64) -> Ax2 {
        let mut a = *self;
        a.scale(p, s);
        a
    }
    /// gp_Ax2::Transform
    pub fn transform(&mut self, t: &Trsf) {
        self.axis.loc.transform(t);
        self.vxdir.transform(t);
        self.vydir.transform(t);
        self.axis.vdir = self.vxdir.crossed_nc(&self.vydir);
    }
    #[inline]
    pub fn transformed(&self, t: &Trsf) -> Ax2 {
        let mut a = *self;
        a.transform(t);
        a
    }
    #[inline]
    pub fn translate(&mut self, v: &Vec3) {
        self.axis.translate(v);
    }
    #[inline]
    pub fn translated(&self, v: &Vec3) -> Ax2 {
        let mut a = *self;
        a.translate(v);
        a
    }
    #[inline]
    pub fn translate_2p(&mut self, p1: &Pnt, p2: &Pnt) {
        self.axis.translate_2p(p1, p2);
    }
    #[inline]
    pub fn translated_2p(&self, p1: &Pnt, p2: &Pnt) -> Ax2 {
        let mut a = *self;
        a.translate_2p(p1, p2);
        a
    }
}

impl Ax2 {
    /// gp_Ax2(P, N, Vx) without the parallel check.
    #[inline]
    pub(crate) fn new_nc(p: Pnt, n: Dir, vx: Dir) -> Ax2 {
        let vxdir = n.cross_crossed_nc(&vx, &n);
        let vydir = n.crossed_nc(&vxdir);
        Ax2 { axis: Ax1::new(p, n), vydir, vxdir }
    }
}

//! Bnd_Box (FoundationClasses/TKMath/Bnd/Bnd_Box.hxx, Bnd_Box.cxx): an axis-aligned 3D box with a gap
//! (enlargement) and per-side openness.

use crate::util::{mn, mx, sq};
use occt_gp::precision::{REAL_EPSILON, REAL_LAST, REAL_SMALL};
use occt_gp::{Dir, Lin, Pln, Pnt, Trsf, TrsfForm, D};

const INF: f64 = 1e100;

const VOID: i32 = 0x01;
const XMIN: i32 = 0x02;
const XMAX: i32 = 0x04;
const YMIN: i32 = 0x08;
const YMAX: i32 = 0x10;
const ZMIN: i32 = 0x20;
const ZMAX: i32 = 0x40;
const WHOLE: i32 = 0x7e;

/// Error: Standard_ConstructionError("Bnd_Box is void") from `Get` / `CornerMin` / `CornerMax`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct VoidBox;

impl std::fmt::Display for VoidBox {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("Bnd_Box is void")
    }
}
impl std::error::Error for VoidBox {}

/// Bnd_Box.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BndBox {
    pub(crate) xmin: f64,
    pub(crate) xmax: f64,
    pub(crate) ymin: f64,
    pub(crate) ymax: f64,
    pub(crate) zmin: f64,
    pub(crate) zmax: f64,
    pub(crate) gap: f64,
    pub(crate) flags: i32,
}

impl Default for BndBox {
    fn default() -> Self {
        Self::new()
    }
}

impl BndBox {
    /// An empty (void) box.
    #[inline]
    pub const fn new() -> Self {
        Self { xmin: REAL_LAST, xmax: -REAL_LAST, ymin: REAL_LAST, ymax: -REAL_LAST, zmin: REAL_LAST, zmax: -REAL_LAST, gap: 0.0, flags: VOID }
    }
    /// Bnd_Box(theMin, theMax): not void, no gap.
    #[inline]
    pub fn from_corners(min: &Pnt, max: &Pnt) -> Self {
        Self { xmin: min.x(), xmax: max.x(), ymin: min.y(), ymax: max.y(), zmin: min.z(), zmax: max.z(), gap: 0.0, flags: 0 }
    }
    /// The raw stored state (Xmin, Xmax, Ymin, Ymax, Zmin, Zmax, Gap, Flags), as DumpJson writes it.
    pub fn raw(&self) -> ([f64; 7], i32) {
        ([self.xmin, self.xmax, self.ymin, self.ymax, self.zmin, self.zmax, self.gap], self.flags)
    }
    #[inline]
    pub fn set_whole(&mut self) {
        self.flags = WHOLE;
    }
    #[inline]
    pub fn set_void(&mut self) {
        *self = Self::new();
    }
    pub fn set(&mut self, p: &Pnt) {
        self.set_void();
        self.add_pnt(p);
    }
    pub fn set_dir(&mut self, p: &Pnt, d: &Dir) {
        self.set_void();
        self.add_pnt_dir(p, d);
    }
    /// Update(xmin, ymin, zmin, xmax, ymax, zmax)
    #[inline]
    pub fn update(&mut self, x: f64, y: f64, z: f64, xx: f64, yy: f64, zz: f64) {
        if self.is_void() {
            self.xmin = x;
            self.ymin = y;
            self.zmin = z;
            self.xmax = xx;
            self.ymax = yy;
            self.zmax = zz;
            self.flags &= !VOID;
        } else {
            self.xmin = mn(self.xmin, x);
            self.xmax = mx(self.xmax, xx);
            self.ymin = mn(self.ymin, y);
            self.ymax = mx(self.ymax, yy);
            self.zmin = mn(self.zmin, z);
            self.zmax = mx(self.zmax, zz);
        }
    }
    /// Update(X, Y, Z)
    #[inline]
    pub fn update_point(&mut self, x: f64, y: f64, z: f64) {
        if self.is_void() {
            self.xmin = x;
            self.ymin = y;
            self.zmin = z;
            self.xmax = x;
            self.ymax = y;
            self.zmax = z;
            self.flags &= !VOID;
        } else {
            self.xmin = mn(self.xmin, x);
            self.xmax = mx(self.xmax, x);
            self.ymin = mn(self.ymin, y);
            self.ymax = mx(self.ymax, y);
            self.zmin = mn(self.zmin, z);
            self.zmax = mx(self.zmax, z);
        }
    }
    #[inline]
    pub fn get_gap(&self) -> f64 {
        self.gap
    }
    #[inline]
    pub fn set_gap(&mut self, tol: f64) {
        self.gap = tol.abs();
    }
    #[inline]
    pub fn enlarge(&mut self, tol: f64) {
        self.gap = mx(self.gap, tol.abs());
    }
    /// Get(): (xmin, ymin, zmin, xmax, ymax, zmax) including the gap; Err on a void box.
    pub fn get(&self) -> Result<(f64, f64, f64, f64, f64, f64), VoidBox> {
        if self.is_void() {
            return Err(VoidBox);
        }
        Ok((self.get_x_min(), self.get_y_min(), self.get_z_min(), self.get_x_max(), self.get_y_max(), self.get_z_max()))
    }
    /// Get() returning Limits {Xmin, Xmax, Ymin, Ymax, Zmin, Zmax} (no void check, as in OCCT).
    pub fn limits(&self) -> [f64; 6] {
        [self.get_x_min(), self.get_x_max(), self.get_y_min(), self.get_y_max(), self.get_z_min(), self.get_z_max()]
    }
    #[inline]
    pub fn get_x_min(&self) -> f64 {
        if self.is_open_x_min() { -INF } else { self.xmin - self.gap }
    }
    #[inline]
    pub fn get_x_max(&self) -> f64 {
        if self.is_open_x_max() { INF } else { self.xmax + self.gap }
    }
    #[inline]
    pub fn get_y_min(&self) -> f64 {
        if self.is_open_y_min() { -INF } else { self.ymin - self.gap }
    }
    #[inline]
    pub fn get_y_max(&self) -> f64 {
        if self.is_open_y_max() { INF } else { self.ymax + self.gap }
    }
    #[inline]
    pub fn get_z_min(&self) -> f64 {
        if self.is_open_z_min() { -INF } else { self.zmin - self.gap }
    }
    #[inline]
    pub fn get_z_max(&self) -> f64 {
        if self.is_open_z_max() { INF } else { self.zmax + self.gap }
    }
    pub fn corner_min(&self) -> Result<Pnt, VoidBox> {
        if self.is_void() {
            return Err(VoidBox);
        }
        Ok(Pnt::new(self.get_x_min(), self.get_y_min(), self.get_z_min()))
    }
    pub fn corner_max(&self) -> Result<Pnt, VoidBox> {
        if self.is_void() {
            return Err(VoidBox);
        }
        Ok(Pnt::new(self.get_x_max(), self.get_y_max(), self.get_z_max()))
    }
    pub fn center(&self) -> Option<Pnt> {
        if self.is_void() {
            return None;
        }
        Some(Pnt::new(
            0.5 * (self.get_x_min() + self.get_x_max()),
            0.5 * (self.get_y_min() + self.get_y_max()),
            0.5 * (self.get_z_min() + self.get_z_max()),
        ))
    }
    #[inline]
    pub fn open_x_min(&mut self) {
        self.flags |= XMIN;
    }
    #[inline]
    pub fn open_x_max(&mut self) {
        self.flags |= XMAX;
    }
    #[inline]
    pub fn open_y_min(&mut self) {
        self.flags |= YMIN;
    }
    #[inline]
    pub fn open_y_max(&mut self) {
        self.flags |= YMAX;
    }
    #[inline]
    pub fn open_z_min(&mut self) {
        self.flags |= ZMIN;
    }
    #[inline]
    pub fn open_z_max(&mut self) {
        self.flags |= ZMAX;
    }
    #[inline]
    pub fn is_open(&self) -> bool {
        self.flags & WHOLE != 0
    }
    #[inline]
    pub fn is_open_x_min(&self) -> bool {
        self.flags & XMIN != 0
    }
    #[inline]
    pub fn is_open_x_max(&self) -> bool {
        self.flags & XMAX != 0
    }
    #[inline]
    pub fn is_open_y_min(&self) -> bool {
        self.flags & YMIN != 0
    }
    #[inline]
    pub fn is_open_y_max(&self) -> bool {
        self.flags & YMAX != 0
    }
    #[inline]
    pub fn is_open_z_min(&self) -> bool {
        self.flags & ZMIN != 0
    }
    #[inline]
    pub fn is_open_z_max(&self) -> bool {
        self.flags & ZMAX != 0
    }
    #[inline]
    pub fn is_whole(&self) -> bool {
        self.flags & WHOLE == WHOLE
    }
    #[inline]
    pub fn is_void(&self) -> bool {
        self.flags & VOID != 0
    }
    pub fn is_x_thin(&self, tol: f64) -> bool {
        if self.is_whole() {
            return false;
        }
        if self.is_void() {
            return true;
        }
        if self.is_open_x_min() || self.is_open_x_max() {
            return false;
        }
        self.xmax - self.xmin < tol
    }
    pub fn is_y_thin(&self, tol: f64) -> bool {
        if self.is_whole() {
            return false;
        }
        if self.is_void() {
            return true;
        }
        if self.is_open_y_min() || self.is_open_y_max() {
            return false;
        }
        self.ymax - self.ymin < tol
    }
    pub fn is_z_thin(&self, tol: f64) -> bool {
        if self.is_whole() {
            return false;
        }
        if self.is_void() {
            return true;
        }
        if self.is_open_z_min() || self.is_open_z_max() {
            return false;
        }
        self.zmax - self.zmin < tol
    }
    pub fn is_thin(&self, tol: f64) -> bool {
        if self.is_whole() {
            return false;
        }
        if self.is_void() {
            return true;
        }
        if self.is_open_x_min() || self.is_open_x_max() || self.xmax - self.xmin >= tol {
            return false;
        }
        if self.is_open_y_min() || self.is_open_y_max() || self.ymax - self.ymin >= tol {
            return false;
        }
        if self.is_open_z_min() || self.is_open_z_max() || self.zmax - self.zmin >= tol {
            return false;
        }
        true
    }

    pub fn transformed(&self, t: &Trsf) -> BndBox {
        if self.is_void() {
            return BndBox::new();
        }
        match t.form() {
            TrsfForm::Identity => return *self,
            TrsfForm::Translation => {
                if !self.has_finite_part() {
                    return *self;
                }
                let d = t.translation_part();
                let mut b = *self;
                b.xmin += d.x;
                b.xmax += d.x;
                b.ymin += d.y;
                b.ymax += d.y;
                b.zmin += d.z;
                b.zmax += d.z;
                return b;
            }
            _ => {}
        }
        let mut b = BndBox::new();
        if self.has_finite_part() {
            let (x0, x1, y0, y1, z0, z1) = (self.xmin, self.xmax, self.ymin, self.ymax, self.zmin, self.zmax);
            let corners = [
                Pnt::new(x0, y0, z0),
                Pnt::new(x1, y0, z0),
                Pnt::new(x0, y1, z0),
                Pnt::new(x1, y1, z0),
                Pnt::new(x0, y0, z1),
                Pnt::new(x1, y0, z1),
                Pnt::new(x0, y1, z1),
                Pnt::new(x1, y1, z1),
            ];
            for mut c in corners {
                c.transform(t);
                b.add_pnt(&c);
            }
        }
        b.gap = self.gap;
        if !self.is_open() {
            return b;
        }
        let dirs = [
            (XMIN, D::NX),
            (XMAX, D::X),
            (YMIN, D::NY),
            (YMAX, D::Y),
            (ZMIN, D::NZ),
            (ZMAX, D::Z),
        ];
        for (m, d) in dirs {
            if self.flags & m != 0 {
                let mut dd = Dir::from_d(d);
                dd.transform(t);
                b.add_dir(&dd);
            }
        }
        b
    }

    /// Add(Bnd_Box)
    pub fn add(&mut self, o: &BndBox) {
        if o.is_void() {
            return;
        } else if self.is_void() {
            *self = *o;
            return;
        }
        self.gap = mx(self.gap, o.gap);
        if self.is_whole() {
            return;
        } else if o.is_whole() {
            self.set_whole();
            return;
        }
        if !self.is_open_x_min() {
            if o.is_open_x_min() {
                self.open_x_min();
            } else if self.xmin > o.xmin {
                self.xmin = o.xmin;
            }
        }
        if !self.is_open_x_max() {
            if o.is_open_x_max() {
                self.open_x_max();
            } else if self.xmax < o.xmax {
                self.xmax = o.xmax;
            }
        }
        if !self.is_open_y_min() {
            if o.is_open_y_min() {
                self.open_y_min();
            } else if self.ymin > o.ymin {
                self.ymin = o.ymin;
            }
        }
        if !self.is_open_y_max() {
            if o.is_open_y_max() {
                self.open_y_max();
            } else if self.ymax < o.ymax {
                self.ymax = o.ymax;
            }
        }
        if !self.is_open_z_min() {
            if o.is_open_z_min() {
                self.open_z_min();
            } else if self.zmin > o.zmin {
                self.zmin = o.zmin;
            }
        }
        if !self.is_open_z_max() {
            if o.is_open_z_max() {
                self.open_z_max();
            } else if self.zmax < o.zmax {
                self.zmax = o.zmax;
            }
        }
    }
    /// Add(gp_Pnt)
    #[inline]
    pub fn add_pnt(&mut self, p: &Pnt) {
        self.update_point(p.x(), p.y(), p.z());
    }
    /// Add(gp_Pnt, gp_Dir)
    pub fn add_pnt_dir(&mut self, p: &Pnt, d: &Dir) {
        self.add_pnt(p);
        self.add_dir(d);
    }
    /// Add(gp_Dir): opens the box in the direction.
    pub fn add_dir(&mut self, d: &Dir) {
        let (dx, dy, dz) = d.coord();
        if dx < -REAL_EPSILON {
            self.open_x_min();
        } else if dx > REAL_EPSILON {
            self.open_x_max();
        }
        if dy < -REAL_EPSILON {
            self.open_y_min();
        } else if dy > REAL_EPSILON {
            self.open_y_max();
        }
        if dz < -REAL_EPSILON {
            self.open_z_min();
        } else if dz > REAL_EPSILON {
            self.open_z_max();
        }
    }

    /// IsOut(gp_Pnt)
    pub fn is_out_pnt(&self, p: &Pnt) -> bool {
        if self.is_whole() {
            return false;
        } else if self.is_void() {
            return true;
        }
        let (x, y, z) = p.coord();
        (!self.is_open_x_min() && x < self.xmin - self.gap)
            || (!self.is_open_x_max() && x > self.xmax + self.gap)
            || (!self.is_open_y_min() && y < self.ymin - self.gap)
            || (!self.is_open_y_max() && y > self.ymax + self.gap)
            || (!self.is_open_z_min() && z < self.zmin - self.gap)
            || (!self.is_open_z_max() && z > self.zmax + self.gap)
    }

    /// IsOut(gp_Pln)
    pub fn is_out_pln(&self, p: &Pln) -> bool {
        if self.is_whole() {
            return false;
        } else if self.is_void() {
            return true;
        }
        let (a, b, c, d) = p.coefficients();
        let x0 = self.get_x_min();
        let x1 = self.get_x_max();
        let y0 = self.get_y_min();
        let y1 = self.get_y_max();
        let z0 = self.get_z_min();
        let z1 = self.get_z_max();
        let plus = a * x0 + b * y0 + c * z0 + d > 0.0;
        if plus != (a * x0 + b * y0 + c * z1 + d > 0.0) {
            return false;
        }
        if plus != (a * x0 + b * y1 + c * z0 + d > 0.0) {
            return false;
        }
        if plus != (a * x0 + b * y1 + c * z1 + d > 0.0) {
            return false;
        }
        if plus != (a * x1 + b * y0 + c * z0 + d > 0.0) {
            return false;
        }
        if plus != (a * x1 + b * y0 + c * z1 + d > 0.0) {
            return false;
        }
        if plus != (a * x1 + b * y1 + c * z0 + d > 0.0) {
            return false;
        }
        plus == (a * x1 + b * y1 + c * z1 + d > 0.0)
    }

    /// IsOut(gp_Lin)
    pub fn is_out_lin(&self, l: &Lin) -> bool {
        if self.is_whole() {
            return false;
        } else if self.is_void() {
            return true;
        }
        let (my_xmin, my_ymin, my_zmin, my_xmax, my_ymax, my_zmax) = self.get().unwrap();
        let lx = l.location().x();
        let ly = l.location().y();
        let lz = l.location().z();
        let (dx, dy, dz) = l.direction().coord();
        let (xmin, xmax, ymin, ymax, zmin, zmax);
        let (mut parmin, mut parmax);
        let x_to_set;
        let y_to_set;
        if dx.abs() > 0.0 {
            let par1 = (my_xmin - lx) / dx;
            let par2 = (my_xmax - lx) / dx;
            parmin = mn(par1, par2);
            parmax = mx(par1, par2);
            x_to_set = true;
        } else {
            if lx < my_xmin || my_xmax < lx {
                return true;
            }
            parmin = -INF;
            parmax = INF;
            x_to_set = false;
        }
        if dy.abs() > 0.0 {
            let par1 = (my_ymin - ly) / dy;
            let par2 = (my_ymax - ly) / dy;
            if parmax < mn(par1, par2) || parmin > mx(par1, par2) {
                return true;
            }
            parmin = mx(parmin, mn(par1, par2));
            parmax = mn(parmax, mx(par1, par2));
            y_to_set = true;
        } else {
            if ly < my_ymin || my_ymax < ly {
                return true;
            }
            y_to_set = false;
        }
        if dz.abs() > 0.0 {
            let par1 = (my_zmin - lz) / dz;
            let par2 = (my_zmax - lz) / dz;
            if parmax < mn(par1, par2) || parmin > mx(par1, par2) {
                return true;
            }
            parmin = mx(parmin, mn(par1, par2));
            parmax = mn(parmax, mx(par1, par2));
            let p1 = lz + parmin * dz;
            let p2 = lz + parmax * dz;
            zmin = mn(p1, p2);
            zmax = mx(p1, p2);
        } else {
            if lz < my_zmin || my_zmax < lz {
                return true;
            }
            zmin = lz;
            zmax = lz;
        }
        if zmax < my_zmin || my_zmax < zmin {
            return true;
        }
        if x_to_set {
            let p1 = lx + parmin * dx;
            let p2 = lx + parmax * dx;
            xmin = mn(p1, p2);
            xmax = mx(p1, p2);
        } else {
            xmin = lx;
            xmax = lx;
        }
        if xmax < my_xmin || my_xmax < xmin {
            return true;
        }
        if y_to_set {
            let p1 = ly + parmin * dy;
            let p2 = ly + parmax * dy;
            ymin = mn(p1, p2);
            ymax = mx(p1, p2);
        } else {
            ymin = ly;
            ymax = ly;
        }
        if ymax < my_ymin || my_ymax < ymin {
            return true;
        }
        false
    }

    /// IsOut(Bnd_Box)
    pub fn is_out(&self, o: &BndBox) -> bool {
        if self.flags == 0 && o.flags == 0 {
            let delta = o.gap + self.gap;
            return self.xmin - o.xmax > delta
                || o.xmin - self.xmax > delta
                || self.ymin - o.ymax > delta
                || o.ymin - self.ymax > delta
                || self.zmin - o.zmax > delta
                || o.zmin - self.zmax > delta;
        }
        if self.is_void() || o.is_void() {
            return true;
        }
        if self.is_whole() || o.is_whole() {
            return false;
        }
        let delta = o.gap + self.gap;
        (!self.is_open_x_min() && !o.is_open_x_max() && self.xmin - o.xmax > delta)
            || (!self.is_open_x_max() && !o.is_open_x_min() && o.xmin - self.xmax > delta)
            || (!self.is_open_y_min() && !o.is_open_y_max() && self.ymin - o.ymax > delta)
            || (!self.is_open_y_max() && !o.is_open_y_min() && o.ymin - self.ymax > delta)
            || (!self.is_open_z_min() && !o.is_open_z_max() && self.zmin - o.zmax > delta)
            || (!self.is_open_z_max() && !o.is_open_z_min() && o.zmin - self.zmax > delta)
    }
    /// IsOut(Bnd_Box, gp_Trsf)
    pub fn is_out_trsf(&self, o: &BndBox, t: &Trsf) -> bool {
        self.is_out(&o.transformed(t))
    }
    /// IsOut(gp_Trsf, Bnd_Box, gp_Trsf)
    pub fn is_out_trsf2(&self, t1: &Trsf, o: &BndBox, t2: &Trsf) -> bool {
        self.transformed(t1).is_out(&o.transformed(t2))
    }
    #[inline]
    pub fn contains(&self, p: &Pnt) -> bool {
        !self.is_out_pnt(p)
    }
    #[inline]
    pub fn intersects(&self, o: &BndBox) -> bool {
        !self.is_out(o)
    }

    /// IsOut(P1, P2, D): is the box out of the prism swept by segment P1P2 along D.
    pub fn is_out_segment_dir(&self, p1: &Pnt, p2: &Pnt, d: &Dir) -> bool {
        if self.is_whole() {
            return false;
        } else if self.is_void() {
            return true;
        }
        let eps = REAL_SMALL;
        let (x0, y0, z0, x1, y1, z1) = self.get().unwrap();
        let (dx, dy, dz) = d.coord();
        let (p1x, p1y, p1z) = p1.coord();
        let (p2x, p2y, p2z) = p2.coord();
        if dx.abs() < eps && dy.abs() < eps {
            return is_segment_out(x0, y0, x1, y1, p1x, p1y, p2x, p2y);
        }
        if dx.abs() < eps && dz.abs() < eps {
            return is_segment_out(x0, z0, x1, z1, p1x, p1z, p2x, p2z);
        }
        if dy.abs() < eps && dz.abs() < eps {
            return is_segment_out(y0, z0, y1, z1, p1y, p1z, p2y, p2z);
        }
        if dx.abs() < eps {
            return is_segment_out(x0, z0, x1, z1, p1x, (y0 - p1y) * dz / dy + p1z, p2x, (y0 - p2y) * dz / dy + p2z)
                && is_segment_out(x0, z0, x1, z1, p1x, (y1 - p1y) * dz / dy + p1z, p2x, (y1 - p2y) * dz / dy + p2z)
                && is_segment_out(x0, y0, x1, y1, p1x, (z0 - p1z) * dy / dz + p1y, p2x, (z0 - p2z) * dy / dz + p2y)
                && is_segment_out(x0, y0, x1, y1, p1x, (z1 - p1z) * dy / dz + p1y, p2x, (z1 - p2z) * dy / dz + p2y);
        }
        if dy.abs() < eps {
            return is_segment_out(y0, z0, y1, z1, p1y, (x0 - p1x) * dz / dx + p1z, p2y, (x0 - p2x) * dz / dx + p2z)
                && is_segment_out(y0, z0, y1, z1, p1y, (x1 - p1x) * dz / dx + p1z, p2y, (x1 - p2x) * dz / dx + p2z)
                && is_segment_out(y0, x0, y1, x1, p1y, (z0 - p1z) * dx / dz + p1x, p2y, (z0 - p2z) * dx / dz + p2x)
                && is_segment_out(y0, x0, y1, x1, p1y, (z1 - p1z) * dx / dz + p1x, p2y, (z1 - p2z) * dx / dz + p2x);
        }
        if dz.abs() < eps {
            return is_segment_out(z0, x0, z1, x1, p1z, (y1 - p1y) * dx / dy + p1x, p2z, (y1 - p2y) * dx / dy + p2x)
                && is_segment_out(z0, x0, z1, x1, p1z, (y0 - p1y) * dx / dy + p1x, p2z, (y0 - p2y) * dx / dy + p2x)
                && is_segment_out(z0, y0, z1, y1, p1z, (x1 - p1x) * dy / dx + p1y, p2z, (x1 - p2x) * dy / dx + p2y)
                && is_segment_out(z0, y0, z1, y1, p1z, (x0 - p1x) * dy / dx + p1y, p2z, (x0 - p2x) * dy / dx + p2y);
        }
        is_segment_out(x0, z0, x1, z1, (y0 - p1y) / dy * dx + p1x, (y0 - p1y) / dy * dz + p1z, (y0 - p2y) / dy * dx + p2x, (y0 - p2y) / dy * dz + p2z)
            && is_segment_out(x0, z0, x1, z1, (y1 - p1y) / dy * dx + p1x, (y1 - p1y) / dy * dz + p1z, (y1 - p2y) / dy * dx + p2x, (y1 - p2y) / dy * dz + p2z)
            && is_segment_out(x0, y0, x1, y1, (z0 - p1z) / dz * dx + p1x, (z0 - p1z) / dz * dy + p1y, (z0 - p2z) / dz * dx + p2x, (z0 - p2z) / dz * dy + p2y)
            && is_segment_out(x0, y0, x1, y1, (z1 - p1z) / dz * dx + p1x, (z1 - p1z) / dz * dy + p1y, (z1 - p2z) / dz * dx + p2x, (z1 - p2z) / dz * dy + p2y)
            && is_segment_out(z0, y0, z1, y1, (x0 - p1x) / dx * dz + p1z, (x0 - p1x) / dx * dy + p1y, (x0 - p2x) / dx * dz + p2z, (x0 - p2x) / dx * dy + p2y)
            && is_segment_out(z0, y0, z1, y1, (x1 - p1x) / dx * dz + p1z, (x1 - p1x) / dx * dy + p1y, (x1 - p2x) / dx * dz + p2z, (x1 - p2x) / dx * dy + p2y)
    }

    /// Distance(Bnd_Box); 0 when either box is void.
    pub fn distance(&self, o: &BndBox) -> f64 {
        if self.is_void() || o.is_void() {
            return 0.0;
        }
        let (ax0, ay0, az0, ax1, ay1, az1) = self.get().unwrap();
        let (bx0, by0, bz0, bx1, by1, bz1) = o.get().unwrap();
        let dx = distance_in_dimension(ax0, ax1, bx0, bx1);
        let dy = distance_in_dimension(ay0, ay1, by0, by1);
        let dz = distance_in_dimension(az0, az1, bz0, bz1);
        (dx + dy + dz).sqrt()
    }

    pub fn square_extent(&self) -> f64 {
        if self.is_void() {
            return 0.0;
        }
        let dx = self.xmax - self.xmin + self.gap + self.gap;
        let dy = self.ymax - self.ymin + self.gap + self.gap;
        let dz = self.zmax - self.zmin + self.gap + self.gap;
        dx * dx + dy * dy + dz * dz
    }
    pub fn finite_part(&self) -> BndBox {
        if !self.has_finite_part() {
            return BndBox::new();
        }
        let mut b = BndBox::new();
        b.update(self.xmin, self.ymin, self.zmin, self.xmax, self.ymax, self.zmax);
        b.set_gap(self.gap);
        b
    }
    #[inline]
    pub fn has_finite_part(&self) -> bool {
        !self.is_void() && self.xmax >= self.xmin
    }
}

#[inline]
fn distance_in_dimension(min1: f64, max1: f64, min2: f64, max2: f64) -> f64 {
    if (min1 <= min2 && min2 <= max1) || (min2 <= min1 && min1 <= max2) {
        return 0.0;
    }
    mn(sq(min1 - max2), sq(max1 - min2))
}

#[allow(clippy::too_many_arguments)]
fn is_segment_out(x1: f64, y1: f64, x2: f64, y2: f64, xs1: f64, ys1: f64, xs2: f64, ys2: f64) -> bool {
    let eps = REAL_SMALL;
    let xs_min = mn(xs1, xs2);
    let xs_max = mx(xs1, xs2);
    let ys_min = mn(ys1, ys2);
    let ys_max = mx(ys1, ys2);
    if ys_max - ys_min < eps
        && (y1 - ys1 < eps && ys1 - y2 < eps)
        && ((xs_min - x1 < eps && x1 - xs_max < eps) || (xs_min - x2 < eps && x2 - xs_max < eps) || (x1 - xs1 < eps && xs1 - x2 < eps))
    {
        return false;
    }
    if xs_max - xs_min < eps
        && (x1 - xs1 < eps && xs1 - x2 < eps)
        && ((ys_min - y1 < eps && y1 - ys_max < eps) || (ys_min - y2 < eps && y2 - ys_max < eps) || (y1 - ys1 < eps && ys1 - y2 < eps))
    {
        return false;
    }
    if (xs1 < x1 && xs2 < x1) || (xs1 > x2 && xs2 > x2) || (ys1 < y1 && ys2 < y1) || (ys1 > y2 && ys2 > y2) {
        return true;
    }
    if (xs2 - xs1).abs() > eps {
        let ya = (mn(x1, x2) - xs1) * (ys2 - ys1) / (xs2 - xs1) + ys1;
        let yb = (mx(x1, x2) - xs1) * (ys2 - ys1) / (xs2 - xs1) + ys1;
        if (ya < y1 && yb < y1) || (ya > y2 && yb > y2) {
            return true;
        }
    } else if (ys2 - ys1).abs() > eps {
        let xa = (mn(y1, y2) - ys1) * (xs2 - xs1) / (ys2 - ys1) + xs1;
        let xb = (mx(y1, y2) - ys1) * (xs2 - xs1) / (ys2 - ys1) + xs1;
        if (xa < x1 && xb < x1) || (xa > x2 && xb > x2) {
            return true;
        }
    } else {
        return true;
    }
    false
}

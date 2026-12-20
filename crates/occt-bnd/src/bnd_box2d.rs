//! Bnd_Box2d (FoundationClasses/TKMath/Bnd/Bnd_Box2d.hxx, Bnd_Box2d.cxx): an axis-aligned 2D box with a gap and
//! per-side openness. Unlike Bnd_Box, Update leaves open sides alone and Add(Box2d) takes the larger gap last.

use crate::bnd_box::VoidBox;
use crate::util::{mn, mx};
use occt_gp::precision::{REAL_EPSILON, REAL_LAST};
use occt_gp::{D2d, Dir2d, Lin2d, Pnt2d, Trsf2d, TrsfForm, XY};

const INF: f64 = 1e100;
const VOID: i32 = 0x01;
const XMIN: i32 = 0x02;
const XMAX: i32 = 0x04;
const YMIN: i32 = 0x08;
const YMAX: i32 = 0x10;
const WHOLE: i32 = 0x1e;

/// Bnd_Box2d.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BndBox2d {
    pub(crate) xmin: f64,
    pub(crate) xmax: f64,
    pub(crate) ymin: f64,
    pub(crate) ymax: f64,
    pub(crate) gap: f64,
    pub(crate) flags: i32,
}

impl Default for BndBox2d {
    fn default() -> Self {
        Self::new()
    }
}

impl BndBox2d {
    pub const fn new() -> Self {
        Self { xmin: REAL_LAST, xmax: -REAL_LAST, ymin: REAL_LAST, ymax: -REAL_LAST, gap: 0.0, flags: VOID }
    }
    /// The raw stored state (Xmin, Xmax, Ymin, Ymax, Gap) and flags.
    pub fn raw(&self) -> ([f64; 5], i32) {
        ([self.xmin, self.xmax, self.ymin, self.ymax, self.gap], self.flags)
    }
    #[inline]
    pub fn set_whole(&mut self) {
        self.flags = WHOLE;
    }
    #[inline]
    pub fn set_void(&mut self) {
        *self = Self::new();
    }
    /// Set(P): flags void, gap 0, then Add (the coordinates are not reset first, as in OCCT).
    pub fn set(&mut self, p: &Pnt2d) {
        self.flags = VOID;
        self.gap = 0.0;
        self.add_pnt(p);
    }
    pub fn set_dir(&mut self, p: &Pnt2d, d: &Dir2d) {
        self.flags = VOID;
        self.gap = 0.0;
        self.add_pnt_dir(p, d);
    }
    pub fn update(&mut self, x: f64, y: f64, xx: f64, yy: f64) {
        if self.flags & VOID != 0 {
            self.xmin = x;
            self.ymin = y;
            self.xmax = xx;
            self.ymax = yy;
            self.flags &= !VOID;
        } else {
            if self.flags & XMIN == 0 {
                self.xmin = mn(self.xmin, x);
            }
            if self.flags & XMAX == 0 {
                self.xmax = mx(self.xmax, xx);
            }
            if self.flags & YMIN == 0 {
                self.ymin = mn(self.ymin, y);
            }
            if self.flags & YMAX == 0 {
                self.ymax = mx(self.ymax, yy);
            }
        }
    }
    #[inline]
    pub fn update_point(&mut self, x: f64, y: f64) {
        if self.flags & VOID != 0 {
            self.xmin = x;
            self.ymin = y;
            self.xmax = x;
            self.ymax = y;
            self.flags &= !VOID;
        } else {
            if self.flags & XMIN == 0 {
                self.xmin = mn(self.xmin, x);
            }
            if self.flags & XMAX == 0 {
                self.xmax = mx(self.xmax, x);
            }
            if self.flags & YMIN == 0 {
                self.ymin = mn(self.ymin, y);
            }
            if self.flags & YMAX == 0 {
                self.ymax = mx(self.ymax, y);
            }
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
    /// Get(): (xmin, ymin, xmax, ymax); Err on a void box.
    pub fn get(&self) -> Result<(f64, f64, f64, f64), VoidBox> {
        if self.flags & VOID != 0 {
            return Err(VoidBox);
        }
        Ok((self.get_x_min(), self.get_y_min(), self.get_x_max(), self.get_y_max()))
    }
    #[inline]
    pub fn get_x_min(&self) -> f64 {
        if self.flags & XMIN != 0 { -INF } else { self.xmin - self.gap }
    }
    #[inline]
    pub fn get_x_max(&self) -> f64 {
        if self.flags & XMAX != 0 { INF } else { self.xmax + self.gap }
    }
    #[inline]
    pub fn get_y_min(&self) -> f64 {
        if self.flags & YMIN != 0 { -INF } else { self.ymin - self.gap }
    }
    #[inline]
    pub fn get_y_max(&self) -> f64 {
        if self.flags & YMAX != 0 { INF } else { self.ymax + self.gap }
    }
    pub fn center(&self) -> Option<Pnt2d> {
        if self.is_void() {
            return None;
        }
        Some(Pnt2d::new(0.5 * (self.get_x_min() + self.get_x_max()), 0.5 * (self.get_y_min() + self.get_y_max())))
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
    pub fn is_whole(&self) -> bool {
        self.flags & WHOLE == WHOLE
    }
    #[inline]
    pub fn is_void(&self) -> bool {
        self.flags & VOID != 0
    }

    pub fn transformed(&self, t: &Trsf2d) -> BndBox2d {
        let f = t.form();
        let mut nb = *self;
        if self.is_void() {
            return nb;
        }
        if f == TrsfForm::Identity {
        } else if f == TrsfForm::Translation {
            let (dx, dy) = t.translation_part().coord();
            if self.flags & XMIN == 0 {
                nb.xmin += dx;
            }
            if self.flags & XMAX == 0 {
                nb.xmax += dx;
            }
            if self.flags & YMIN == 0 {
                nb.ymin += dy;
            }
            if self.flags & YMAX == 0 {
                nb.ymax += dy;
            }
        } else {
            let mut vertex = [true; 4];
            let mut dirs = [Dir2d::default(); 4];
            let mut n = 0;
            if self.flags & XMIN != 0 {
                dirs[n] = Dir2d::from_d(D2d::NX);
                n += 1;
                vertex[0] = false;
                vertex[2] = false;
            }
            if self.flags & XMAX != 0 {
                dirs[n] = Dir2d::from_d(D2d::X);
                n += 1;
                vertex[1] = false;
                vertex[3] = false;
            }
            if self.flags & YMIN != 0 {
                dirs[n] = Dir2d::from_d(D2d::NY);
                n += 1;
                vertex[0] = false;
                vertex[1] = false;
            }
            if self.flags & YMAX != 0 {
                dirs[n] = Dir2d::from_d(D2d::Y);
                n += 1;
                vertex[2] = false;
                vertex[3] = false;
            }
            nb.set_void();
            for d in dirs.iter_mut().take(n) {
                d.transform(t);
                nb.add_dir(d);
            }
            let pts = [
                Pnt2d::new(self.xmin, self.ymin),
                Pnt2d::new(self.xmax, self.ymin),
                Pnt2d::new(self.xmin, self.ymax),
                Pnt2d::new(self.xmax, self.ymax),
            ];
            for (mut p, v) in pts.into_iter().zip(vertex) {
                if v {
                    p.transform(t);
                    nb.add_pnt(&p);
                }
            }
            nb.gap = self.gap;
        }
        nb
    }

    /// Add(Bnd_Box2d)
    pub fn add(&mut self, o: &BndBox2d) {
        if self.is_whole() || o.is_void() {
        } else if o.is_whole() {
            self.set_whole();
        } else if self.is_void() {
            *self = *o;
        } else {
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
            self.gap = mx(self.gap, o.gap);
        }
    }
    #[inline]
    pub fn add_pnt(&mut self, p: &Pnt2d) {
        self.update_point(p.x(), p.y());
    }
    pub fn add_pnt_dir(&mut self, p: &Pnt2d, d: &Dir2d) {
        self.add_pnt(p);
        self.add_dir(d);
    }
    pub fn add_dir(&mut self, d: &Dir2d) {
        let (dx, dy) = d.coord();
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
    }

    pub fn is_out_pnt(&self, p: &Pnt2d) -> bool {
        if self.is_whole() {
            return false;
        } else if self.is_void() {
            return true;
        }
        let (x, y) = (p.x(), p.y());
        (self.flags & XMIN == 0 && x < self.xmin - self.gap)
            || (self.flags & XMAX == 0 && x > self.xmax + self.gap)
            || (self.flags & YMIN == 0 && y < self.ymin - self.gap)
            || (self.flags & YMAX == 0 && y > self.ymax + self.gap)
    }

    pub fn is_out_lin(&self, l: &Lin2d) -> bool {
        if self.is_whole() {
            return false;
        }
        if self.is_void() {
            return true;
        }
        let (x0, y0, x1, y1) = self.get().unwrap();
        let c = XY::new((x0 + x1) / 2.0, (y0 + y1) / 2.0);
        let h = XY::new((x1 - c.x()).abs(), (y1 - c.y()).abs());
        let d = l.direction();
        let p0 = d.xy().crossed(c.subtracted(l.location().xy()));
        let p1 = d.x() * h.y();
        let p2 = d.y() * h.x();
        p0.abs() > p1.abs() + p2.abs()
    }

    /// IsOut(P0, P1): segment test.
    pub fn is_out_segment(&self, p0: &Pnt2d, p1: &Pnt2d) -> bool {
        if self.is_whole() {
            return false;
        }
        if self.is_void() {
            return true;
        }
        let mut status = true;
        let (x0, y0, x1, y1) = self.get().unwrap();
        let sd = p1.xy().subtracted(p0.xy());
        let c = XY::new((x0 + x1) / 2.0, (y0 + y1) / 2.0);
        let h = XY::new((x1 - c.x()).abs(), (y1 - c.y()).abs());
        let a0 = sd.crossed(c.subtracted(p0.xy()));
        let a1 = sd.x() * h.y();
        let a2 = sd.y() * h.x();
        if a0.abs() <= a1.abs() + a2.abs() {
            let hs = XY::new(0.5 * sd.x(), 0.5 * sd.y());
            let hsa = XY::new(hs.x().abs(), hs.y().abs());
            let m = p0.xy().added(hs).subtracted(c);
            let lim = h.added(hsa);
            status = m.x().abs() > lim.x() || m.y().abs() > lim.y();
        }
        status
    }

    pub fn is_out(&self, o: &BndBox2d) -> bool {
        if self.flags == 0 && o.flags == 0 {
            let delta = o.gap + self.gap;
            return self.xmin - o.xmax > delta
                || o.xmin - self.xmax > delta
                || self.ymin - o.ymax > delta
                || o.ymin - self.ymax > delta;
        }
        if self.is_void() || o.is_void() {
            return true;
        }
        if self.is_whole() || o.is_whole() {
            return false;
        }
        let (ox0, oy0, ox1, oy1) = o.get().unwrap();
        (self.flags & XMIN == 0 && ox1 < self.xmin - self.gap)
            || (self.flags & XMAX == 0 && ox0 > self.xmax + self.gap)
            || (self.flags & YMIN == 0 && oy1 < self.ymin - self.gap)
            || (self.flags & YMAX == 0 && oy0 > self.ymax + self.gap)
    }
    pub fn is_out_trsf(&self, o: &BndBox2d, t: &Trsf2d) -> bool {
        self.is_out(&o.transformed(t))
    }
    pub fn is_out_trsf2(&self, t1: &Trsf2d, o: &BndBox2d, t2: &Trsf2d) -> bool {
        self.transformed(t1).is_out(&o.transformed(t2))
    }
    #[inline]
    pub fn contains(&self, p: &Pnt2d) -> bool {
        !self.is_out_pnt(p)
    }
    #[inline]
    pub fn intersects(&self, o: &BndBox2d) -> bool {
        !self.is_out(o)
    }
    pub fn distance(&self, o: &BndBox2d) -> f64 {
        if self.is_void() || o.is_void() {
            return 0.0;
        }
        let (ax0, ay0, ax1, ay1) = self.get().unwrap();
        let (bx0, by0, bx1, by1) = o.get().unwrap();
        let axis = |min1: f64, max1: f64, min2: f64, max2: f64| {
            if min1 > max2 {
                let d = min1 - max2;
                return d * d;
            }
            if min2 > max1 {
                let d = min2 - max1;
                return d * d;
            }
            0.0
        };
        (axis(ax0, ax1, bx0, bx1) + axis(ay0, ay1, by0, by1)).sqrt()
    }
    pub fn square_extent(&self) -> f64 {
        if self.is_void() {
            return 0.0;
        }
        let dx = self.xmax - self.xmin + self.gap + self.gap;
        let dy = self.ymax - self.ymin + self.gap + self.gap;
        dx * dx + dy * dy
    }
}

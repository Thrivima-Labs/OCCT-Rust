//! Bnd_B3<RealType> (FoundationClasses/TKMath/Bnd/Bnd_B3.hxx): a box stored as centre and half-size, in `double`
//! (Bnd_B3d) or `float` (Bnd_B3f).

use crate::real::Real;
use occt_gp::{Ax1, Ax3, Pnt, Trsf, TrsfForm, XYZ};

/// Bnd_B3<T>.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BndB3<T: Real> {
    pub center: [T; 3],
    pub hsize: [T; 3],
}

pub type BndB3d = BndB3<f64>;
pub type BndB3f = BndB3<f32>;

impl<T: Real> Default for BndB3<T> {
    fn default() -> Self {
        Self::new()
    }
}

#[inline(always)]
fn f<T: Real>(x: T) -> f64 {
    x.to_f64()
}
#[inline(always)]
fn t<T: Real>(x: f64) -> T {
    T::from_f64(x)
}

impl<T: Real> BndB3<T> {
    pub fn new() -> Self {
        Self { center: [T::LAST; 3], hsize: [-T::LAST; 3] }
    }
    pub fn from_xyz(c: &XYZ, h: &XYZ) -> Self {
        Self { center: [t(c.x), t(c.y), t(c.z)], hsize: [t(h.x), t(h.y), t(h.z)] }
    }
    pub fn from_arrays(c: [T; 3], h: [T; 3]) -> Self {
        Self { center: c, hsize: h }
    }
    #[inline]
    pub fn is_void(&self) -> bool {
        f(self.hsize[0]) < -1e-5
    }
    pub fn clear(&mut self) {
        *self = Self::new();
    }
    pub fn add_xyz(&mut self, p: &XYZ) {
        let pp = [p.x, p.y, p.z];
        if self.is_void() {
            for (i, v) in pp.iter().enumerate() {
                self.center[i] = t(*v);
                self.hsize[i] = T::ZERO;
            }
        } else {
            let diff = [t::<T>(pp[0]) - self.center[0], t::<T>(pp[1]) - self.center[1], t::<T>(pp[2]) - self.center[2]];
            for (i, d) in diff.into_iter().enumerate() {
                if d > self.hsize[i] {
                    let s = (d - self.hsize[i]) / T::TWO;
                    self.center[i] += s;
                    self.hsize[i] += s;
                } else if d < -self.hsize[i] {
                    let s = (d + self.hsize[i]) / T::TWO;
                    self.center[i] += s;
                    self.hsize[i] -= s;
                }
            }
        }
    }
    #[inline]
    pub fn add_pnt(&mut self, p: &Pnt) {
        self.add_xyz(&p.0);
    }
    pub fn add(&mut self, b: &BndB3<T>) {
        if !b.is_void() {
            self.add_xyz(&b.corner_min());
            self.add_xyz(&b.corner_max());
        }
    }
    pub fn corner_min(&self) -> XYZ {
        XYZ::new(f(self.center[0] - self.hsize[0]), f(self.center[1] - self.hsize[1]), f(self.center[2] - self.hsize[2]))
    }
    pub fn corner_max(&self) -> XYZ {
        XYZ::new(f(self.center[0] + self.hsize[0]), f(self.center[1] + self.hsize[1]), f(self.center[2] + self.hsize[2]))
    }
    pub fn square_extent(&self) -> f64 {
        let h = self.hsize;
        f(T::TWO * T::TWO * (h[0] * h[0] + h[1] * h[1] + h[2] * h[2]))
    }
    pub fn enlarge(&mut self, diff: f64) {
        let d = diff.abs();
        for h in &mut self.hsize {
            *h += t(d);
        }
    }
    pub fn limit(&mut self, b: &BndB3<T>) -> bool {
        let dc = [b.center[0] - self.center[0], b.center[1] - self.center[1], b.center[2] - self.center[2]];
        let sh = [b.hsize[0] + self.hsize[0], b.hsize[1] + self.hsize[1], b.hsize[2] + self.hsize[2]];
        if dc[0].abs() > sh[0] || dc[1].abs() > sh[1] || dc[2].abs() > sh[2] {
            return false;
        }
        let dh = [b.hsize[0] - self.hsize[0], b.hsize[1] - self.hsize[1], b.hsize[2] - self.hsize[2]];
        for i in 0..3 {
            if f(dc[i] - dh[i]) > 0.0 {
                let s = (dc[i] - dh[i]) / T::TWO;
                self.center[i] += s;
                self.hsize[i] -= s;
            } else if f(dc[i] + dh[i]) < 0.0 {
                let s = (dc[i] + dh[i]) / T::TWO;
                self.center[i] += s;
                self.hsize[i] += s;
            }
        }
        true
    }
    pub fn transformed(&self, tr: &Trsf) -> BndB3<T> {
        let mut r = BndB3::new();
        let form = tr.form();
        let scale = tr.scale_factor();
        let sa = scale.abs();
        if form == TrsfForm::Identity {
            r = *self;
        } else if matches!(form, TrsfForm::Translation | TrsfForm::PntMirror | TrsfForm::Scale) {
            let tp = tr.translation_part();
            r.center[0] = t(f(self.center[0]) * scale + tp.x);
            r.center[1] = t(f(self.center[1]) * scale + tp.y);
            r.center[2] = t(f(self.center[2]) * scale + tp.z);
            for i in 0..3 {
                r.hsize[i] = t(f(self.hsize[i]) * sa);
            }
        } else {
            let mut c = XYZ::new(f(self.center[0]), f(self.center[1]), f(self.center[2]));
            tr.transforms(&mut c);
            r.center = [t(c.x), t(c.y), t(c.z)];
            let m = &tr.h_vectorial_part().m;
            let h = [f(self.hsize[0]), f(self.hsize[1]), f(self.hsize[2])];
            for i in 0..3 {
                r.hsize[i] = t(sa * (m[i][0].abs() * h[0] + m[i][1].abs() * h[1] + m[i][2].abs() * h[2]));
            }
        }
        r
    }
    pub fn is_out_xyz(&self, p: &XYZ) -> bool {
        (t::<T>(p.x) - self.center[0]).abs() > self.hsize[0]
            || (t::<T>(p.y) - self.center[1]).abs() > self.hsize[1]
            || (t::<T>(p.z) - self.center[2]).abs() > self.hsize[2]
    }
    /// IsOut(theCenter, theRadius, isSphereHollow)
    pub fn is_out_sphere(&self, c: &XYZ, r: f64, hollow: bool) -> bool {
        let cc = [c.x, c.y, c.z];
        if !hollow {
            let mut d = 0.0;
            for i in 0..3 {
                let di = (cc[i] - f(self.center[i])).abs() - f(self.hsize[i]);
                if di > 0.0 {
                    if i == 0 {
                        d = di * di;
                    } else {
                        d += di * di;
                    }
                }
            }
            d > r * r
        } else {
            let dc = [(cc[0] - f(self.center[0])).abs(), (cc[1] - f(self.center[1])).abs(), (cc[2] - f(self.center[2])).abs()];
            let mut d = 0.0;
            for i in 0..3 {
                let di = dc[i] - f(self.hsize[i]);
                if di > 0.0 {
                    if i == 0 {
                        d = di * di;
                    } else {
                        d += di * di;
                    }
                }
            }
            if d < r * r {
                let a = [dc[0] + f(self.hsize[0]), dc[1] + f(self.hsize[1]), dc[2] + f(self.hsize[2])];
                if a[0] * a[0] + a[1] * a[1] + a[2] * a[2] > r * r {
                    return false;
                }
            }
            true
        }
    }
    pub fn is_out(&self, b: &BndB3<T>) -> bool {
        (b.center[0] - self.center[0]).abs() > b.hsize[0] + self.hsize[0]
            || (b.center[1] - self.center[1]).abs() > b.hsize[1] + self.hsize[1]
            || (b.center[2] - self.center[2]).abs() > b.hsize[2] + self.hsize[2]
    }
    pub fn is_out_trsf(&self, b: &BndB3<T>, tr: &Trsf) -> bool {
        let form = tr.form();
        let scale = tr.scale_factor();
        let sa = scale.abs();
        if matches!(form, TrsfForm::Translation | TrsfForm::Identity | TrsfForm::PntMirror | TrsfForm::Scale) {
            let tp = tr.translation_part();
            let tpa = [tp.x, tp.y, tp.z];
            (0..3).any(|i| {
                (t::<T>(f(b.center[i]) * scale + tpa[i]) - self.center[i]).abs() > t::<T>(f(b.hsize[i]) * sa) + self.hsize[i]
            })
        } else {
            let m = &tr.h_vectorial_part().m;
            let a = [m[0][0], m[0][1], m[0][2], m[1][0], m[1][1], m[1][2], m[2][0], m[2][1], m[2][2]];
            let mut c = XYZ::new(f(b.center[0]), f(b.center[1]), f(b.center[2]));
            tr.transforms(&mut c);
            let dist = [c.x - f(self.center[0]), c.y - f(self.center[1]), c.z - f(self.center[2])];
            let aa = a.map(f64::abs);
            let bh = [f(b.hsize[0]), f(b.hsize[1]), f(b.hsize[2])];
            let mh = [f(self.hsize[0]), f(self.hsize[1]), f(self.hsize[2])];
            if dist[0].abs() > sa * (aa[0] * bh[0] + aa[1] * bh[1] + aa[2] * bh[2]) + mh[0]
                || dist[1].abs() > sa * (aa[3] * bh[0] + aa[4] * bh[1] + aa[5] * bh[2]) + mh[1]
                || dist[2].abs() > sa * (aa[6] * bh[0] + aa[7] * bh[1] + aa[8] * bh[2]) + mh[2]
            {
                true
            } else {
                (a[0] * dist[0] + a[3] * dist[1] + a[6] * dist[2]).abs() > bh[0] * sa + (aa[0] * mh[0] + aa[3] * mh[1] + aa[6] * mh[2])
                    || (a[1] * dist[0] + a[4] * dist[1] + a[7] * dist[2]).abs()
                        > bh[1] * sa + (aa[1] * mh[0] + aa[4] * mh[1] + aa[7] * mh[2])
                    || (a[2] * dist[0] + a[5] * dist[1] + a[8] * dist[2]).abs()
                        > bh[2] * sa + (aa[2] * mh[0] + aa[5] * mh[1] + aa[8] * mh[2])
            }
        }
    }
    /// IsOut(gp_Ax1 line, isRay, theOverthickness)
    pub fn is_out_line(&self, line: &Ax1, is_ray: bool, over: f64) -> bool {
        let res = occt_gp::gp::resolution() * 100.0;
        if self.is_void() {
            return true;
        }
        let mut i0 = [-f64::MAX, f64::MAX];
        let mut i1 = [-f64::MAX, f64::MAX];
        let d = line.direction().xyz();
        let l = line.location();
        let diff = XYZ::new(f(self.center[0]) - l.x(), f(self.center[1]) - l.y(), f(self.center[2]) - l.z());
        let mut h = f(self.hsize[0]) + over;
        if d.x > res {
            i0 = [(diff.x - h) / d.x, (diff.x + h) / d.x];
        } else if d.x < -res {
            i0 = [(diff.x + h) / d.x, (diff.x - h) / d.x];
        } else if diff.x.abs() > h {
            return true;
        }
        h = f(self.hsize[1]) + over;
        if d.y > res {
            i1 = [(diff.y - h) / d.y, (diff.y + h) / d.y];
        } else if d.y < -res {
            i1 = [(diff.y + h) / d.y, (diff.y - h) / d.y];
        } else if diff.y.abs() > h {
            return true;
        }
        if i0[0] > i1[1] + res || i0[1] < i1[0] - res {
            return true;
        }
        if i1[0] > i0[0] {
            i0[0] = i1[0];
        }
        if i1[1] < i0[1] {
            i0[1] = i1[1];
        }
        if is_ray && i0[1] < -res {
            return true;
        }
        h = f(self.hsize[2]) + over;
        if d.z > res {
            i1 = [(diff.z - h) / d.z, (diff.z + h) / d.z];
        } else if d.z < -res {
            i1 = [(diff.z + h) / d.z, (diff.z - h) / d.z];
        } else {
            return diff.z.abs() > h;
        }
        if is_ray && i1[1] < -res {
            return true;
        }
        i0[0] > i1[1] + res || i0[1] < i1[0] - res
    }
    /// IsOut(gp_Ax3 plane)
    pub fn is_out_plane(&self, pl: &Ax3) -> bool {
        if self.is_void() {
            return true;
        }
        let o = pl.location().xyz();
        let d = pl.direction().xyz();
        let c = XYZ::new(f(self.center[0]), f(self.center[1]), f(self.center[2]));
        let d0 = c.subtracted(o).dot(d);
        let d1 = f(self.hsize[0]) * d.x.abs() + f(self.hsize[1]) * d.y.abs() + f(self.hsize[2]) * d.z.abs();
        (d0 + d1) * (d0 - d1) > 0.0
    }
    pub fn is_in(&self, b: &BndB3<T>) -> bool {
        (b.center[0] - self.center[0]).abs() < b.hsize[0] - self.hsize[0]
            && (b.center[1] - self.center[1]).abs() < b.hsize[1] - self.hsize[1]
            && (b.center[2] - self.center[2]).abs() < b.hsize[2] - self.hsize[2]
    }
    pub fn is_in_trsf(&self, b: &BndB3<T>, tr: &Trsf) -> bool {
        let form = tr.form();
        let scale = tr.scale_factor();
        let sa = scale.abs();
        if matches!(form, TrsfForm::Translation | TrsfForm::Identity | TrsfForm::PntMirror | TrsfForm::Scale) {
            let tp = tr.translation_part();
            let tpa = [tp.x, tp.y, tp.z];
            (0..3).all(|i| {
                (t::<T>(f(b.center[i]) * scale + tpa[i]) - self.center[i]).abs() < t::<T>(f(b.hsize[i]) * sa) - self.hsize[i]
            })
        } else {
            let m = &tr.h_vectorial_part().m;
            let a = [m[0][0], m[0][1], m[0][2], m[1][0], m[1][1], m[1][2], m[2][0], m[2][1], m[2][2]];
            let mut c = XYZ::new(f(b.center[0]), f(b.center[1]), f(b.center[2]));
            tr.transforms(&mut c);
            let dist = [c.x - f(self.center[0]), c.y - f(self.center[1]), c.z - f(self.center[2])];
            let bh = [f(b.hsize[0]), f(b.hsize[1]), f(b.hsize[2])];
            let mh = [f(self.hsize[0]), f(self.hsize[1]), f(self.hsize[2])];
            (a[0] * dist[0] + a[3] * dist[1] + a[6] * dist[2]).abs()
                < bh[0] * sa - (a[0].abs() * mh[0] + a[3].abs() * mh[1] + a[6].abs() * mh[2])
                && (a[1] * dist[0] + a[4] * dist[1] + a[7] * dist[2]).abs()
                    < bh[1] * sa - (a[1].abs() * mh[0] + a[4].abs() * mh[1] + a[7].abs() * mh[2])
                && (a[2] * dist[0] + a[5] * dist[1] + a[8] * dist[2]).abs()
                    < bh[2] * sa - (a[2].abs() * mh[0] + a[5].abs() * mh[1] + a[8].abs() * mh[2])
        }
    }
    pub fn set_center(&mut self, c: &XYZ) {
        self.center = [t(c.x), t(c.y), t(c.z)];
    }
    pub fn set_hsize(&mut self, h: &XYZ) {
        self.hsize = [t(h.x), t(h.y), t(h.z)];
    }
}

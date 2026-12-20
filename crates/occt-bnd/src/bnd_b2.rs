//! Bnd_B2<RealType> (FoundationClasses/TKMath/Bnd/Bnd_B2.hxx): a 2D box stored as centre and half-size, in
//! `double` (Bnd_B2d) or `float` (Bnd_B2f).

use crate::real::Real;
use occt_gp::{Ax2d, Pnt2d, Trsf2d, TrsfForm, XY};

/// Bnd_B2<T>.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BndB2<T: Real> {
    pub center: [T; 2],
    pub hsize: [T; 2],
}

pub type BndB2d = BndB2<f64>;
pub type BndB2f = BndB2<f32>;

impl<T: Real> Default for BndB2<T> {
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

impl<T: Real> BndB2<T> {
    pub fn new() -> Self {
        Self { center: [T::LAST; 2], hsize: [-T::LAST; 2] }
    }
    pub fn from_xy(c: &XY, h: &XY) -> Self {
        Self { center: [t(c.x()), t(c.y())], hsize: [t(h.x()), t(h.y())] }
    }
    pub fn from_arrays(c: [T; 2], h: [T; 2]) -> Self {
        Self { center: c, hsize: h }
    }
    #[inline]
    pub fn is_void(&self) -> bool {
        f(self.hsize[0]) < -1e-5
    }
    pub fn clear(&mut self) {
        *self = Self::new();
    }
    pub fn add_xy(&mut self, p: &XY) {
        let pp = [p.x(), p.y()];
        if self.is_void() {
            self.center = [t(pp[0]), t(pp[1])];
            self.hsize = [T::ZERO; 2];
        } else {
            let diff = [t::<T>(pp[0]) - self.center[0], t::<T>(pp[1]) - self.center[1]];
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
    pub fn add_pnt(&mut self, p: &Pnt2d) {
        self.add_xy(&p.xy());
    }
    pub fn add(&mut self, b: &BndB2<T>) {
        if !b.is_void() {
            self.add_xy(&b.corner_min());
            self.add_xy(&b.corner_max());
        }
    }
    pub fn corner_min(&self) -> XY {
        XY::new(f(self.center[0] - self.hsize[0]), f(self.center[1] - self.hsize[1]))
    }
    pub fn corner_max(&self) -> XY {
        XY::new(f(self.center[0] + self.hsize[0]), f(self.center[1] + self.hsize[1]))
    }
    pub fn square_extent(&self) -> f64 {
        let h = self.hsize;
        f(T::TWO * T::TWO * (h[0] * h[0] + h[1] * h[1]))
    }
    pub fn enlarge(&mut self, diff: f64) {
        let d: T = t(diff.abs());
        self.hsize[0] += d;
        self.hsize[1] += d;
    }
    pub fn limit(&mut self, b: &BndB2<T>) -> bool {
        let dc = [b.center[0] - self.center[0], b.center[1] - self.center[1]];
        let sh = [b.hsize[0] + self.hsize[0], b.hsize[1] + self.hsize[1]];
        if dc[0].abs() > sh[0] || dc[1].abs() > sh[1] {
            return false;
        }
        let dh = [b.hsize[0] - self.hsize[0], b.hsize[1] - self.hsize[1]];
        for i in 0..2 {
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
    pub fn transformed(&self, tr: &Trsf2d) -> BndB2<T> {
        let mut r = BndB2::new();
        let form = tr.form();
        let scale = tr.scale_factor();
        let sa = scale.abs();
        if form == TrsfForm::Identity {
            r = *self;
        } else if matches!(form, TrsfForm::Translation | TrsfForm::PntMirror | TrsfForm::Scale) {
            let tp = tr.translation_part();
            r.center[0] = t(f(self.center[0]) * scale + tp.x());
            r.center[1] = t(f(self.center[1]) * scale + tp.y());
            r.hsize[0] = t(f(self.hsize[0]) * sa);
            r.hsize[1] = t(f(self.hsize[1]) * sa);
        } else {
            let mut c = XY::new(f(self.center[0]), f(self.center[1]));
            tr.transforms(&mut c);
            r.center = [t(c.x()), t(c.y())];
            let m = &tr.h_vectorial_part().m;
            let h = [f(self.hsize[0]), f(self.hsize[1])];
            r.hsize[0] = t(sa * (m[0][0].abs() * h[0] + m[0][1].abs() * h[1]));
            r.hsize[1] = t(sa * (m[1][0].abs() * h[0] + m[1][1].abs() * h[1]));
        }
        r
    }
    pub fn is_out_xy(&self, p: &XY) -> bool {
        (t::<T>(p.x()) - self.center[0]).abs() > self.hsize[0] || (t::<T>(p.y()) - self.center[1]).abs() > self.hsize[1]
    }
    pub fn is_out_circle(&self, c: &XY, r: f64, hollow: bool) -> bool {
        let cc = [c.x(), c.y()];
        let dc = [(cc[0] - f(self.center[0])).abs(), (cc[1] - f(self.center[1])).abs()];
        let dist = [dc[0] - f(self.hsize[0]), dc[1] - f(self.hsize[1])];
        let mut d = 0.0;
        if dist[0] > 0.0 {
            d = dist[0] * dist[0];
        }
        if dist[1] > 0.0 {
            d += dist[1] * dist[1];
        }
        if !hollow {
            return d > r * r;
        }
        if d < r * r {
            let a = [dc[0] + f(self.hsize[0]), dc[1] + f(self.hsize[1])];
            if a[0] * a[0] + a[1] * a[1] > r * r {
                return false;
            }
        }
        true
    }
    pub fn is_out(&self, b: &BndB2<T>) -> bool {
        (b.center[0] - self.center[0]).abs() > b.hsize[0] + self.hsize[0]
            || (b.center[1] - self.center[1]).abs() > b.hsize[1] + self.hsize[1]
    }
    pub fn is_out_trsf(&self, b: &BndB2<T>, tr: &Trsf2d) -> bool {
        let form = tr.form();
        let scale = tr.scale_factor();
        let sa = scale.abs();
        if matches!(form, TrsfForm::Translation | TrsfForm::Identity | TrsfForm::PntMirror | TrsfForm::Scale) {
            let tp = tr.translation_part();
            let tpa = [tp.x(), tp.y()];
            (0..2).any(|i| {
                (t::<T>(f(b.center[i]) * scale + tpa[i]) - self.center[i]).abs() > t::<T>(f(b.hsize[i]) * sa) + self.hsize[i]
            })
        } else {
            let m = &tr.h_vectorial_part().m;
            let a = [m[0][0], m[0][1], m[1][0], m[1][1]];
            let mut c = XY::new(f(b.center[0]), f(b.center[1]));
            tr.transforms(&mut c);
            let dist = [c.x() - f(self.center[0]), c.y() - f(self.center[1])];
            let aa = a.map(f64::abs);
            let bh = [f(b.hsize[0]), f(b.hsize[1])];
            let mh = [f(self.hsize[0]), f(self.hsize[1])];
            if dist[0].abs() > sa * (aa[0] * bh[0] + aa[1] * bh[1]) + mh[0]
                || dist[1].abs() > sa * (aa[2] * bh[0] + aa[3] * bh[1]) + mh[1]
            {
                true
            } else {
                (a[0] * dist[0] + a[2] * dist[1]).abs() > bh[0] * sa + (aa[0] * mh[0] + aa[2] * mh[1])
                    || (a[1] * dist[0] + a[3] * dist[1]).abs() > bh[1] * sa + (aa[1] * mh[0] + aa[3] * mh[1])
            }
        }
    }
    /// IsOut(gp_Ax2d line)
    pub fn is_out_line(&self, l: &Ax2d) -> bool {
        if self.is_void() {
            return true;
        }
        let d = l.direction();
        let p0 = d.xy().crossed(XY::new(f(self.center[0]) - l.location().x(), f(self.center[1]) - l.location().y()));
        let p1 = d.x() * f(self.hsize[1]);
        let p2 = d.y() * f(self.hsize[0]);
        p0.abs() > p1.abs() + p2.abs()
    }
    /// IsOut(P0, P1): segment.
    pub fn is_out_segment(&self, p0: &XY, p1: &XY) -> bool {
        if self.is_void() {
            return true;
        }
        let sd = p1.subtracted(*p0);
        let c = XY::new(f(self.center[0]), f(self.center[1]));
        let a0 = sd.crossed(c.subtracted(*p0));
        let a1 = sd.x() * f(self.hsize[1]);
        let a2 = sd.y() * f(self.hsize[0]);
        if a0.abs() < a1.abs() + a2.abs() {
            let hs = XY::new(0.5 * sd.x(), 0.5 * sd.y());
            let hsa = XY::new(hs.x().abs(), hs.y().abs());
            let h = XY::new(f(self.hsize[0]), f(self.hsize[1])).added(hsa);
            let dd = p0.added(hs).subtracted(c);
            return dd.x().abs() > h.x() || dd.y().abs() > h.y();
        }
        true
    }
    pub fn is_in(&self, b: &BndB2<T>) -> bool {
        (b.center[0] - self.center[0]).abs() < b.hsize[0] - self.hsize[0]
            && (b.center[1] - self.center[1]).abs() < b.hsize[1] - self.hsize[1]
    }
    pub fn is_in_trsf(&self, b: &BndB2<T>, tr: &Trsf2d) -> bool {
        let form = tr.form();
        let scale = tr.scale_factor();
        let sa = scale.abs();
        if matches!(form, TrsfForm::Translation | TrsfForm::Identity | TrsfForm::PntMirror | TrsfForm::Scale) {
            let tp = tr.translation_part();
            let tpa = [tp.x(), tp.y()];
            (0..2).all(|i| {
                (t::<T>(f(b.center[i]) * scale + tpa[i]) - self.center[i]).abs() < t::<T>(f(b.hsize[i]) * sa) - self.hsize[i]
            })
        } else {
            let m = &tr.h_vectorial_part().m;
            let a = [m[0][0], m[0][1], m[1][0], m[1][1]];
            let mut c = XY::new(f(b.center[0]), f(b.center[1]));
            tr.transforms(&mut c);
            let dist = [c.x() - f(self.center[0]), c.y() - f(self.center[1])];
            let bh = [f(b.hsize[0]), f(b.hsize[1])];
            let mh = [f(self.hsize[0]), f(self.hsize[1])];
            (a[0] * dist[0] + a[2] * dist[1]).abs() < bh[0] * sa - (a[0].abs() * mh[0] + a[2].abs() * mh[1])
                && (a[1] * dist[0] + a[3] * dist[1]).abs() < bh[1] * sa - (a[1].abs() * mh[0] + a[3].abs() * mh[1])
        }
    }
    pub fn set_center(&mut self, c: &XY) {
        self.center = [t(c.x()), t(c.y())];
    }
    pub fn set_hsize(&mut self, h: &XY) {
        self.hsize = [t(h.x()), t(h.y())];
    }
}

//! Bnd_Range (FoundationClasses/TKMath/Bnd/Bnd_Range.hxx/.cxx): a 1D interval, void when last < first.

use crate::util::{mn, mx};
use occt_gp::precision::REAL_SMALL;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BndRange {
    pub first: f64,
    pub last: f64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum IntersectStatus {
    Out = 0,
    In = 1,
    Boundary = 2,
}

/// Standard_ConstructionError("Last < First").
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct LastBeforeFirst;

impl Default for BndRange {
    fn default() -> Self {
        Self { first: 0.0, last: -1.0 }
    }
}

#[inline]
fn is_equal(a: f64, b: f64) -> bool {
    (a - b).abs() < REAL_SMALL
}

impl BndRange {
    pub fn new(min: f64, max: f64) -> Result<Self, LastBeforeFirst> {
        if max < min {
            return Err(LastBeforeFirst);
        }
        Ok(Self { first: min, last: max })
    }
    pub fn common(&mut self, o: &BndRange) {
        if o.is_void() {
            self.set_void();
            return;
        }
        if self.is_void() {
            return;
        }
        self.first = mx(self.first, o.first);
        self.last = mn(self.last, o.last);
    }
    pub fn union(&mut self, o: &BndRange) -> bool {
        if self.is_void() || o.is_void() || self.last < o.first || self.first > o.last {
            return false;
        }
        self.first = mn(self.first, o.first);
        self.last = mx(self.last, o.last);
        true
    }
    pub fn is_intersected(&self, val: f64, period: f64) -> IntersectStatus {
        if self.is_void() {
            return IntersectStatus::Out;
        }
        let p = period.abs();
        let df = self.first - val;
        let dl = self.last - val;
        if p <= REAL_SMALL {
            let d = df * dl;
            if is_equal(d, 0.0) {
                return IntersectStatus::Boundary;
            }
            if d > 0.0 {
                return IntersectStatus::Out;
            }
            return IntersectStatus::In;
        }
        let v1 = df / p;
        let v2 = dl / p;
        // static_cast<int>(floor(x)): saturating here, UB in C++ outside the int range.
        let p1 = v1.floor() as i32;
        let p2 = v2.floor() as i32;
        if p1 != p2 {
            if is_equal(v2, p2 as f64) {
                return IntersectStatus::Boundary;
            }
            return IntersectStatus::In;
        }
        if is_equal(v1, p1 as f64) {
            return IntersectStatus::Boundary;
        }
        IntersectStatus::Out
    }
    pub fn split(&self, val: f64, list: &mut Vec<BndRange>, period: f64) {
        let p = period.abs();
        if self.is_intersected(val, p) != IntersectStatus::In {
            list.push(*self);
            return;
        }
        let mk = |a: f64, b: f64| BndRange { first: a, last: b };
        if p <= 0.0 {
            list.push(mk(self.first, val));
            list.push(mk(val, self.last));
            return;
        }
        let mut prev = val + p * ((self.first - val) / p).ceil();
        if prev > self.first {
            list.push(mk(self.first, prev));
        }
        let mut v = prev + p;
        while v <= self.last {
            list.push(mk(prev, v));
            prev = v;
            v += p;
        }
        if prev < self.last {
            list.push(mk(prev, self.last));
        }
    }
    pub fn add(&mut self, par: f64) {
        if self.is_void() {
            self.first = par;
            self.last = par;
            return;
        }
        self.first = mn(self.first, par);
        self.last = mx(self.last, par);
    }
    pub fn add_range(&mut self, r: &BndRange) {
        if r.is_void() {
            return;
        } else if self.is_void() {
            *self = *r;
            return;
        }
        self.first = mn(self.first, r.first);
        self.last = mx(self.last, r.last);
    }
    pub fn get_bounds(&self) -> Option<(f64, f64)> {
        if self.is_void() { None } else { Some((self.first, self.last)) }
    }
    pub fn get_intermediate_point(&self, lambda: f64) -> Option<f64> {
        if self.is_void() { None } else { Some(self.first + lambda * (self.last - self.first)) }
    }
    pub fn center(&self) -> Option<f64> {
        if self.is_void() { None } else { Some(0.5 * (self.first + self.last)) }
    }
    pub fn delta(&self) -> f64 {
        self.last - self.first
    }
    #[inline]
    pub fn is_void(&self) -> bool {
        self.last < self.first
    }
    pub fn set_void(&mut self) {
        *self = Self::default();
    }
    pub fn enlarge(&mut self, d: f64) {
        if self.is_void() {
            return;
        }
        self.first -= d;
        self.last += d;
    }
    /// Shifted: OCCT constructs through the checked constructor, which cannot fail here except for NaN shifts.
    pub fn shifted(&self, v: f64) -> BndRange {
        if !self.is_void() { BndRange { first: self.first + v, last: self.last + v } } else { BndRange::default() }
    }
    pub fn shift(&mut self, v: f64) {
        if !self.is_void() {
            self.first += v;
            self.last += v;
        }
    }
    pub fn trim_from(&mut self, lower: f64) {
        if !self.is_void() {
            self.first = mx(self.first, lower);
        }
    }
    pub fn trim_to(&mut self, upper: f64) {
        if !self.is_void() {
            self.last = mn(self.last, upper);
        }
    }
    pub fn is_out(&self, v: f64) -> bool {
        self.is_void() || v < self.first || v > self.last
    }
    pub fn is_out_range(&self, r: &BndRange) -> bool {
        self.is_void() || r.is_void() || r.last < self.first || r.first > self.last
    }
}

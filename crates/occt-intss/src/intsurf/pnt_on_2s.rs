//! Port of IntSurf_PntOn2S.hxx/.lxx/.cxx: a 3D point with its parameters on two surfaces.

use occt_gp::{Pnt, Pnt2d};

/// IntSurf_PntOn2S.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct PntOn2S {
    pub pt: Pnt,
    pub u1: f64,
    pub v1: f64,
    pub u2: f64,
    pub v2: f64,
}

impl PntOn2S {
    pub fn new() -> PntOn2S {
        PntOn2S::default()
    }
    /// SetValue(Pt)
    #[inline]
    pub fn set_value_pnt(&mut self, pt: &Pnt) {
        self.pt = *pt;
    }
    /// SetValue(Pt, OnFirst, U, V)
    #[inline]
    pub fn set_value_on(&mut self, pt: &Pnt, on_first: bool, u: f64, v: f64) {
        self.pt = *pt;
        self.set_value_uv(on_first, u, v);
    }
    /// SetValue(Pt, U1, V1, U2, V2)
    #[inline]
    pub fn set_value(&mut self, pt: &Pnt, u1: f64, v1: f64, u2: f64, v2: f64) {
        self.pt = *pt;
        self.u1 = u1;
        self.v1 = v1;
        self.u2 = u2;
        self.v2 = v2;
    }
    /// SetValue(OnFirst, U, V)
    #[inline]
    pub fn set_value_uv(&mut self, on_first: bool, u: f64, v: f64) {
        if on_first {
            self.u1 = u;
            self.v1 = v;
        } else {
            self.u2 = u;
            self.v2 = v;
        }
    }
    /// SetValue(U1, V1, U2, V2)
    #[inline]
    pub fn set_params(&mut self, u1: f64, v1: f64, u2: f64, v2: f64) {
        self.u1 = u1;
        self.v1 = v1;
        self.u2 = u2;
        self.v2 = v2;
    }
    #[inline]
    pub fn value(&self) -> &Pnt {
        &self.pt
    }
    pub fn value_on_surface(&self, on_first: bool) -> Pnt2d {
        if on_first {
            Pnt2d::new(self.u1, self.v1)
        } else {
            Pnt2d::new(self.u2, self.v2)
        }
    }
    #[inline]
    pub fn parameters_on_s1(&self) -> (f64, f64) {
        (self.u1, self.v1)
    }
    #[inline]
    pub fn parameters_on_s2(&self) -> (f64, f64) {
        (self.u2, self.v2)
    }
    pub fn parameters_on_surface(&self, on_first: bool) -> (f64, f64) {
        if on_first {
            (self.u1, self.v1)
        } else {
            (self.u2, self.v2)
        }
    }
    /// Parameters(U1, V1, U2, V2)
    #[inline]
    pub fn parameters(&self) -> (f64, f64, f64, f64) {
        (self.u1, self.v1, self.u2, self.v2)
    }
    /// IsSame: 3D distance within `tol3d`; if `tol2d >= 0` also both parameter pairs within `tol2d`.
    pub fn is_same(&self, o: &PntOn2S, tol3d: f64, tol2d: f64) -> bool {
        if self.pt.square_distance(&o.pt) > tol3d * tol3d {
            return false;
        }
        if tol2d < 0.0 {
            return true;
        }
        let (au1, av1, au2, av2) = o.parameters();
        let p1 = Pnt2d::new(self.u1, self.v1);
        let p2 = Pnt2d::new(au1, av1);
        if !p1.is_equal(&p2, tol2d) {
            return false;
        }
        let p1 = Pnt2d::new(self.u2, self.v2);
        let p2 = Pnt2d::new(au2, av2);
        p1.is_equal(&p2, tol2d)
    }
}

//! Convert_ElementarySurfaceToBSplineSurface and the cylinder, cone, sphere and torus converters
//! (TKMath/Convert: Convert_ElementarySurfaceToBSplineSurface.cxx, Convert_CylinderToBSplineSurface.cxx,
//! Convert_ConeToBSplineSurface.cxx, Convert_SphereToBSplineSurface.cxx, Convert_TorusToBSplineSurface.cxx).
//!
//! Poles and weights are row-major `nb_u_poles x nb_v_poles` (row = U index), like occt-geom's
//! BSplineSurface. Indexed accessors keep OCCT's 1-based indices.
//!
//! The pole computation works in a fixed `MaxNbUPoles x MaxNbVPoles` grid and trims it at the end
//! (OCCT's `Finalize`/`ResizeWithTrim`), so the arithmetic is OCCT's even where ComputePoles fills rows the
//! periodic forms then drop.

use crate::trig::{cos1, sin_cos};
use occt_geom::{Error, Result};
use occt_gp::{gp, Cone, Cylinder, Pnt, Sphere, Torus, Trsf};
use std::f64::consts::PI;

/// Convert_ElementarySurfaceToBSplineSurface: the B-spline data of an elementary surface.
#[derive(Clone, Debug, PartialEq)]
pub struct ElementarySurfaceToBSplineSurface {
    /// Row-major, `nb_u_poles` rows of `nb_v_poles`.
    pub poles: Vec<Pnt>,
    pub weights: Vec<f64>,
    pub u_knots: Vec<f64>,
    pub v_knots: Vec<f64>,
    pub u_mults: Vec<i32>,
    pub v_mults: Vec<i32>,
    pub u_degree: i32,
    pub v_degree: i32,
    pub nb_u_poles: i32,
    pub nb_v_poles: i32,
    pub u_periodic: bool,
    pub v_periodic: bool,
}

/// The working grid of a converter: `rows x cols` poles and weights plus knot arrays of fixed capacity.
struct Work {
    rows: usize,
    cols: usize,
    poles: Vec<Pnt>,
    weights: Vec<f64>,
    u_knots: Vec<f64>,
    v_knots: Vec<f64>,
    u_mults: Vec<i32>,
    v_mults: Vec<i32>,
}

impl Work {
    fn new(nu: usize, nv: usize, nuk: usize, nvk: usize) -> Work {
        Work {
            rows: nu,
            cols: nv,
            poles: vec![Pnt::default(); nu * nv],
            weights: vec![0.0; nu * nv],
            u_knots: vec![0.0; nuk],
            v_knots: vec![0.0; nvk],
            u_mults: vec![0; nuk],
            v_mults: vec![0; nvk],
        }
    }
    #[inline]
    fn p(&mut self, i: usize, j: usize) -> &mut Pnt {
        &mut self.poles[(i - 1) * self.cols + (j - 1)]
    }
    #[inline]
    fn w(&mut self, i: usize, j: usize) -> &mut f64 {
        &mut self.weights[(i - 1) * self.cols + (j - 1)]
    }

    /// The weights loop shared by every converter: W1(i) * W2(j) and the placement of every used pole.
    fn finish_weights(&mut self, nu: usize, nv: usize, trsf: &Trsf, wu: f64, wv: f64) {
        for i in 1..=nu {
            let w1 = if i % 2 == 0 { wu } else { 1. };
            for j in 1..=nv {
                let w2 = if j % 2 == 0 { wv } else { 1. };
                *self.w(i, j) = w1 * w2;
                self.p(i, j).transform(trsf);
            }
        }
    }

    /// Finalize: trims the grid and knot arrays to the used sizes (in place: rows are compacted).
    fn finalize(mut self, nu: i32, nv: i32, nuk: i32, nvk: i32, udeg: i32, vdeg: i32, uper: bool, vper: bool) -> ElementarySurfaceToBSplineSurface {
        let (nu_, nv_) = (nu as usize, nv as usize);
        debug_assert!(nu_ <= self.rows && nv_ <= self.cols);
        if nv_ != self.cols {
            for i in 1..nu_ {
                self.poles.copy_within(i * self.cols..i * self.cols + nv_, i * nv_);
                self.weights.copy_within(i * self.cols..i * self.cols + nv_, i * nv_);
            }
        }
        self.poles.truncate(nu_ * nv_);
        self.weights.truncate(nu_ * nv_);
        self.u_knots.truncate(nuk as usize);
        self.v_knots.truncate(nvk as usize);
        self.u_mults.truncate(nuk as usize);
        self.v_mults.truncate(nvk as usize);
        ElementarySurfaceToBSplineSurface {
            poles: self.poles,
            weights: self.weights,
            u_knots: self.u_knots,
            v_knots: self.v_knots,
            u_mults: self.u_mults,
            v_mults: self.v_mults,
            u_degree: udeg,
            v_degree: vdeg,
            nb_u_poles: nu,
            nb_v_poles: nv,
            u_periodic: uper,
            v_periodic: vper,
        }
    }
}

#[inline]
fn spans(delta: f64) -> i32 {
    (1.2 * delta / PI).trunc() as i32 + 1
}

#[inline]
fn placement(pos: &occt_gp::Ax3) -> Trsf {
    let mut t = Trsf::default();
    t.set_transformation(pos, &occt_gp::Ax3::from_ax2(&gp::XOY));
    t
}

/// ComputePoles of the cylinder and the cone: `x[j]` and `z[j]` are the two generator points (radius,
/// height), swept around U.
fn sweep_poles(w: &mut Work, x: &[f64], z: &[f64], u1: f64, u2: f64) {
    let delta_u = u2 - u1;
    let nb_u_spans = spans(delta_u);
    let alfa_u = delta_u / (nb_u_spans * 2) as f64;
    let nbvp = x.len();
    let mut u_start = u1;
    let (s0, c0) = sin_cos(u_start);
    for j in 0..nbvp {
        *w.p(1, j + 1) = Pnt::new(x[j] * c0, x[j] * s0, z[j]);
    }
    let ca = cos1(alfa_u);
    for i in 1..=nb_u_spans as usize {
        let (s1, c1) = sin_cos(u_start + alfa_u);
        let (s2, c2) = sin_cos(u_start + 2. * alfa_u);
        for j in 0..nbvp {
            *w.p(2 * i, j + 1) = Pnt::new(x[j] * c1 / ca, x[j] * s1 / ca, z[j]);
            *w.p(2 * i + 1, j + 1) = Pnt::new(x[j] * c2, x[j] * s2, z[j]);
        }
        u_start += 2. * alfa_u;
    }
}

/// Generator points of a V section (at most 9 for the spans OCCT's arrays hold).
struct Generator {
    x: [f64; 9],
    z: [f64; 9],
    n: usize,
}

impl Generator {
    fn x(&self) -> &[f64] {
        &self.x[..self.n]
    }
    fn z(&self) -> &[f64] {
        &self.z[..self.n]
    }
}

/// The V generator of the sphere (`r0 = 0`) and the torus (`r0 = R`): x = r0 + r cos, z = r sin, with the
/// middle poles pushed out by 1 / cos(AlfaV).
fn v_generator(r0: f64, r: f64, v1: f64, v2: f64, torus: bool) -> Generator {
    let delta_v = v2 - v1;
    let nb_v_spans = spans(delta_v);
    let alfa_v = delta_v / (nb_v_spans * 2) as f64;
    let nbvp = (2 * nb_v_spans + 1) as usize;
    let mut g = Generator { x: [0.0; 9], z: [0.0; 9], n: nbvp };
    let (x, z) = (&mut g.x, &mut g.z);
    let (s0, c0) = sin_cos(v1);
    if torus {
        x[0] = r0 + r * c0;
    } else {
        x[0] = r * c0;
    }
    z[0] = r * s0;
    let ca = cos1(alfa_v);
    let mut v_start = v1;
    for i in 1..=nb_v_spans as usize {
        let (s1, c1) = sin_cos(v_start + alfa_v);
        let (s2, c2) = sin_cos(v_start + 2. * alfa_v);
        if torus {
            x[2 * i - 1] = r0 + r * c1 / ca;
            x[2 * i] = r0 + r * c2;
        } else {
            x[2 * i - 1] = r * c1 / ca;
            x[2 * i] = r * c2;
        }
        z[2 * i - 1] = r * s1 / ca;
        z[2 * i] = r * s2;
        v_start += 2. * alfa_v;
    }
    g
}

fn knots_trimmed(knots: &mut [f64], mults: &mut [i32], nk: usize, first: f64, alfa: f64) {
    for i in 1..=nk {
        knots[i - 1] = first + (i - 1) as f64 * 2. * alfa;
        mults[i - 1] = 2;
    }
    mults[0] += 1;
    mults[nk - 1] += 1;
}

fn knots_periodic(knots: &mut [f64], mults: &mut [i32]) {
    for i in 1..=4usize {
        knots[i - 1] = (i - 1) as f64 * 2. * PI / 3.;
        mults[i - 1] = 2;
    }
}

impl ElementarySurfaceToBSplineSurface {
    pub fn pole(&self, ui: i32, vi: i32) -> Result<Pnt> {
        if ui < 1 || ui > self.nb_u_poles || vi < 1 || vi > self.nb_v_poles {
            return Err(Error::OutOfRange("Convert_ElementarySurfaceToBSplineSurface::Pole: Index out of range"));
        }
        Ok(self.poles[((ui - 1) * self.nb_v_poles + vi - 1) as usize])
    }
    pub fn weight(&self, ui: i32, vi: i32) -> Result<f64> {
        if ui < 1 || ui > self.nb_u_poles || vi < 1 || vi > self.nb_v_poles {
            return Err(Error::OutOfRange("Convert_ElementarySurfaceToBSplineSurface::Weight: Index out of range"));
        }
        Ok(self.weights[((ui - 1) * self.nb_v_poles + vi - 1) as usize])
    }
    pub fn nb_u_knots(&self) -> i32 {
        self.u_knots.len() as i32
    }
    pub fn nb_v_knots(&self) -> i32 {
        self.v_knots.len() as i32
    }

    /// Convert_CylinderToBSplineSurface(Cyl, U1, U2, V1, V2). The Standard_DomainError (V range empty, U range
    /// negative or over 2PI; compiled out of release OCCT) is raised.
    pub fn cylinder(cyl: &Cylinder, u1: f64, u2: f64, v1: f64, v2: f64) -> Result<Self> {
        Self::cylinder_with(cyl, u1, u2, v1, v2, true)
    }

    /// `checked` false: release OCCT, whose Standard_DomainError_Raise_if is compiled out (GeomConvert reaches
    /// these with ranges a rounding error over 2PI); only spans that would overflow OCCT's fixed pole arrays
    /// are refused.
    pub(crate) fn cylinder_with(cyl: &Cylinder, u1: f64, u2: f64, v1: f64, v2: f64, checked: bool) -> Result<Self> {
        let delta_u = u2 - u1;
        if (checked && (((v2 - v1).abs() <= occt_bspl::epsilon(v1).abs()) || (delta_u > 2. * PI) || (delta_u < 0.))) || spans(delta_u) > 4 {
            return Err(Error::Domain("Convert_CylinderToBSplineSurface"));
        }
        let mut w = Work::new(9, 2, 5, 2);
        let nb_u_spans = spans(delta_u);
        let alfa_u = delta_u / (nb_u_spans * 2) as f64;
        let nu = 2 * nb_u_spans + 1;
        let nuk = nb_u_spans + 1;
        let r = cyl.radius();
        sweep_poles(&mut w, &[r, r], &[v1, v2], u1, u2);
        knots_trimmed(&mut w.u_knots, &mut w.u_mults, nuk as usize, u1, alfa_u);
        w.v_knots[..2].copy_from_slice(&[v1, v2]);
        w.v_mults[..2].copy_from_slice(&[2, 2]);
        let t = placement(cyl.position());
        w.finish_weights(nu as usize, 2, &t, cos1(alfa_u), 1.);
        Ok(w.finalize(nu, 2, nuk, 2, 2, 1, false, false))
    }

    /// Convert_CylinderToBSplineSurface(Cyl, V1, V2): periodic in U.
    pub fn cylinder_periodic(cyl: &Cylinder, v1: f64, v2: f64) -> Result<Self> {
        if (v2 - v1).abs() <= occt_bspl::epsilon(v1).abs() {
            return Err(Error::Domain("Convert_CylinderToBSplineSurface"));
        }
        let mut w = Work::new(9, 2, 5, 2);
        let r = cyl.radius();
        sweep_poles(&mut w, &[r, r], &[v1, v2], 0., 2. * PI);
        knots_periodic(&mut w.u_knots, &mut w.u_mults);
        w.v_knots[..2].copy_from_slice(&[v1, v2]);
        w.v_mults[..2].copy_from_slice(&[2, 2]);
        let t = placement(cyl.position());
        w.finish_weights(6, 2, &t, 0.5, 1.);
        Ok(w.finalize(6, 2, 4, 2, 2, 1, true, false))
    }

    fn cone_generator(c: &Cone, v1: f64, v2: f64) -> ([f64; 2], [f64; 2]) {
        let r = c.ref_radius();
        let a = c.semi_angle();
        let (sa, ca) = sin_cos(a);
        ([r + v1 * sa, r + v2 * sa], [v1 * ca, v2 * ca])
    }

    /// Convert_ConeToBSplineSurface(C, U1, U2, V1, V2).
    pub fn cone(c: &Cone, u1: f64, u2: f64, v1: f64, v2: f64) -> Result<Self> {
        Self::cone_with(c, u1, u2, v1, v2, true)
    }

    /// `checked` false: release OCCT, whose Standard_DomainError_Raise_if is compiled out (GeomConvert reaches
    /// these with ranges a rounding error over 2PI); only spans that would overflow OCCT's fixed pole arrays
    /// are refused.
    pub(crate) fn cone_with(c: &Cone, u1: f64, u2: f64, v1: f64, v2: f64, checked: bool) -> Result<Self> {
        let delta_u = u2 - u1;
        if (checked && (((v2 - v1).abs() <= occt_bspl::epsilon(v1).abs()) || (delta_u > 2. * PI) || (delta_u < 0.))) || spans(delta_u) > 4 {
            return Err(Error::Domain("Convert_ConeToBSplineSurface"));
        }
        let mut w = Work::new(9, 2, 5, 2);
        let nb_u_spans = spans(delta_u);
        let alfa_u = delta_u / (nb_u_spans * 2) as f64;
        let nu = 2 * nb_u_spans + 1;
        let nuk = nb_u_spans + 1;
        let (x, z) = Self::cone_generator(c, v1, v2);
        sweep_poles(&mut w, &x, &z, u1, u2);
        knots_trimmed(&mut w.u_knots, &mut w.u_mults, nuk as usize, u1, alfa_u);
        w.v_knots[..2].copy_from_slice(&[v1, v2]);
        w.v_mults[..2].copy_from_slice(&[2, 2]);
        let t = placement(c.position());
        w.finish_weights(nu as usize, 2, &t, cos1(alfa_u), 1.);
        Ok(w.finalize(nu, 2, nuk, 2, 2, 1, false, false))
    }

    /// Convert_ConeToBSplineSurface(C, V1, V2): periodic in U.
    pub fn cone_periodic(c: &Cone, v1: f64, v2: f64) -> Result<Self> {
        if (v2 - v1).abs() <= occt_bspl::epsilon(v1).abs() {
            return Err(Error::Domain("Convert_ConeToBSplineSurface"));
        }
        let mut w = Work::new(9, 2, 5, 2);
        let (x, z) = Self::cone_generator(c, v1, v2);
        sweep_poles(&mut w, &x, &z, 0., 2. * PI);
        knots_periodic(&mut w.u_knots, &mut w.u_mults);
        w.v_knots[..2].copy_from_slice(&[v1, v2]);
        w.v_mults[..2].copy_from_slice(&[2, 2]);
        let t = placement(c.position());
        w.finish_weights(6, 2, &t, 0.5, 1.);
        Ok(w.finalize(6, 2, 4, 2, 2, 1, true, false))
    }

    /// Convert_SphereToBSplineSurface(Sph, U1, U2, V1, V2). The Standard_DomainError (compiled out of release
    /// OCCT) is raised.
    pub fn sphere(sph: &Sphere, u1: f64, u2: f64, v1: f64, v2: f64) -> Result<Self> {
        Self::sphere_with(sph, u1, u2, v1, v2, true)
    }

    /// `checked` false: release OCCT, whose Standard_DomainError_Raise_if is compiled out (GeomConvert reaches
    /// these with ranges a rounding error over 2PI); only spans that would overflow OCCT's fixed pole arrays
    /// are refused.
    pub(crate) fn sphere_with(sph: &Sphere, u1: f64, u2: f64, v1: f64, v2: f64, checked: bool) -> Result<Self> {
        let delta_u = u2 - u1;
        let delta_v = v2 - v1;
        if (checked && ((delta_u > 2. * PI) || (delta_u < 0.) || (v1 < -PI / 2.0) || (v2 > PI / 2.))) || spans(delta_u) > 3 || spans(delta_v) > 2 {
            return Err(Error::Domain("Convert_SphereToBSplineSurface"));
        }
        let mut w = Work::new(7, 5, 4, 3);
        let nb_u_spans = spans(delta_u);
        let nb_v_spans = spans(delta_v);
        let alfa_u = delta_u / (nb_u_spans * 2) as f64;
        let alfa_v = delta_v / (nb_v_spans * 2) as f64;
        let nu = 2 * nb_u_spans + 1;
        let nv = 2 * nb_v_spans + 1;
        let nuk = nb_u_spans + 1;
        let nvk = nb_v_spans + 1;
        let g = v_generator(0., sph.radius(), v1, v2, false);
        let (x, z) = (g.x(), g.z());
        sweep_poles(&mut w, x, z, u1, u2);
        knots_trimmed(&mut w.u_knots, &mut w.u_mults, nuk as usize, u1, alfa_u);
        knots_trimmed(&mut w.v_knots, &mut w.v_mults, nvk as usize, v1, alfa_v);
        let t = placement(sph.position());
        w.finish_weights(nu as usize, nv as usize, &t, cos1(alfa_u), cos1(alfa_v));
        Ok(w.finalize(nu, nv, nuk, nvk, 2, 2, false, false))
    }

    /// Convert_SphereToBSplineSurface(Sph, Param1, Param2, UTrim): trimmed in U (UTrim) or in V, periodic in U
    /// when trimmed in V.
    pub fn sphere_trim(sph: &Sphere, param1: f64, param2: f64, u_trim: bool) -> Result<Self> {
        Self::sphere_trim_with(sph, param1, param2, u_trim, true)
    }

    /// `checked` false: release OCCT, whose Standard_DomainError_Raise_if is compiled out (GeomConvert reaches
    /// these with ranges a rounding error over 2PI); only spans that would overflow OCCT's fixed pole arrays
    /// are refused.
    pub(crate) fn sphere_trim_with(sph: &Sphere, param1: f64, param2: f64, u_trim: bool, checked: bool) -> Result<Self> {
        let delta = param2 - param1;
        if (checked && ((delta > 2. * PI) || (delta < 0.))) || spans(delta) > 3 {
            return Err(Error::Domain("Convert_SphereToBSplineSurface"));
        }
        if !u_trim && spans(delta) > 2 {
            // OCCT writes past its 5-column pole array here (undefined behaviour); refused.
            return Err(Error::Domain("Convert_SphereToBSplineSurface: V range over two spans"));
        }
        let mut w = Work::new(7, 5, 4, 3);
        let r = sph.radius();
        let u_periodic = !u_trim;
        let (nu, nv, nuk, nvk, cos_u, cos_v);
        if u_periodic {
            let g = v_generator(0., r, param1, param2, false);
            let (x, z) = (g.x(), g.z());
            sweep_poles(&mut w, x, z, 0., 2. * PI);
            nu = 6;
            nuk = 4;
            let delta_v = param2 - param1;
            let nb_v_spans = spans(delta_v);
            let alfa_v = delta_v / (nb_v_spans * 2) as f64;
            nv = 2 * nb_v_spans + 1;
            nvk = nb_v_spans + 1;
            knots_periodic(&mut w.u_knots, &mut w.u_mults);
            knots_trimmed(&mut w.v_knots, &mut w.v_mults, nvk as usize, param1, alfa_v);
            cos_u = 0.5;
            cos_v = cos1(alfa_v);
        } else {
            let g = v_generator(0., r, -PI / 2., PI / 2., false);
            let (x, z) = (g.x(), g.z());
            sweep_poles(&mut w, x, z, param1, param2);
            nv = 5;
            nvk = 3;
            let delta_u = param2 - param1;
            let nb_u_spans = spans(delta_u);
            let alfa_u = delta_u / (nb_u_spans * 2) as f64;
            nu = 2 * nb_u_spans + 1;
            nuk = nb_u_spans + 1;
            w.v_knots[..3].copy_from_slice(&[-PI / 2., 0., PI / 2.]);
            w.v_mults[..3].copy_from_slice(&[3, 2, 3]);
            knots_trimmed(&mut w.u_knots, &mut w.u_mults, nuk as usize, param1, alfa_u);
            cos_v = 0.5;
            cos_u = cos1(alfa_u);
        }
        let t = placement(sph.position());
        w.finish_weights(nu as usize, nv as usize, &t, cos_u, cos_v);
        Ok(w.finalize(nu, nv, nuk, nvk, 2, 2, u_periodic, false))
    }

    /// Convert_SphereToBSplineSurface(Sph): the whole sphere, periodic in U.
    pub fn sphere_full(sph: &Sphere) -> Self {
        let mut w = Work::new(7, 5, 4, 3);
        let g = v_generator(0., sph.radius(), -PI / 2., PI / 2., false);
        let (x, z) = (g.x(), g.z());
        sweep_poles(&mut w, x, z, 0., 2. * PI);
        w.u_knots[..4].copy_from_slice(&[0., 2. * PI / 3., 4. * PI / 3., 2. * PI]);
        w.v_knots[..3].copy_from_slice(&[-PI / 2., 0., PI / 2.]);
        w.u_mults[..4].copy_from_slice(&[2, 2, 2, 2]);
        w.v_mults[..3].copy_from_slice(&[3, 2, 3]);
        let t = placement(sph.position());
        w.finish_weights(6, 5, &t, 0.5, 2f64.sqrt() / 2.);
        w.finalize(6, 5, 4, 3, 2, 2, true, false)
    }

    /// Convert_TorusToBSplineSurface(T, U1, U2, V1, V2). The Standard_DomainError (compiled out of release
    /// OCCT) is raised.
    pub fn torus(t: &Torus, u1: f64, u2: f64, v1: f64, v2: f64) -> Result<Self> {
        Self::torus_with(t, u1, u2, v1, v2, true)
    }

    /// `checked` false: release OCCT, whose Standard_DomainError_Raise_if is compiled out (GeomConvert reaches
    /// these with ranges a rounding error over 2PI); only spans that would overflow OCCT's fixed pole arrays
    /// are refused.
    pub(crate) fn torus_with(t: &Torus, u1: f64, u2: f64, v1: f64, v2: f64, checked: bool) -> Result<Self> {
        let delta_u = u2 - u1;
        let delta_v = v2 - v1;
        if (checked && ((delta_u > 2. * PI) || (delta_u < 0.) || (delta_v > 2. * PI) || (delta_v < 0.))) || spans(delta_u) > 3 || spans(delta_v) > 3 {
            return Err(Error::Domain("Convert_TorusToBSplineSurface"));
        }
        let mut w = Work::new(7, 7, 4, 4);
        let nb_u_spans = spans(delta_u);
        let nb_v_spans = spans(delta_v);
        let alfa_u = delta_u / (nb_u_spans * 2) as f64;
        let alfa_v = delta_v / (nb_v_spans * 2) as f64;
        let nu = 2 * nb_u_spans + 1;
        let nv = 2 * nb_v_spans + 1;
        let nuk = nb_u_spans + 1;
        let nvk = nb_v_spans + 1;
        let g = v_generator(t.major_radius(), t.minor_radius(), v1, v2, true);
        let (x, z) = (g.x(), g.z());
        sweep_poles(&mut w, x, z, u1, u2);
        knots_trimmed(&mut w.u_knots, &mut w.u_mults, nuk as usize, u1, alfa_u);
        knots_trimmed(&mut w.v_knots, &mut w.v_mults, nvk as usize, v1, alfa_v);
        let tr = placement(t.position());
        w.finish_weights(nu as usize, nv as usize, &tr, cos1(alfa_u), cos1(alfa_v));
        Ok(w.finalize(nu, nv, nuk, nvk, 2, 2, false, false))
    }

    /// Convert_TorusToBSplineSurface(T, Param1, Param2, UTrim): trimmed in one direction, periodic in the other.
    pub fn torus_trim(t: &Torus, param1: f64, param2: f64, u_trim: bool) -> Result<Self> {
        Self::torus_trim_with(t, param1, param2, u_trim, true)
    }

    /// `checked` false: release OCCT, whose Standard_DomainError_Raise_if is compiled out (GeomConvert reaches
    /// these with ranges a rounding error over 2PI); only spans that would overflow OCCT's fixed pole arrays
    /// are refused.
    pub(crate) fn torus_trim_with(t: &Torus, param1: f64, param2: f64, u_trim: bool, checked: bool) -> Result<Self> {
        let delta = param2 - param1;
        if (checked && ((delta > 2. * PI) || (delta < 0.))) || spans(delta) > 3 {
            return Err(Error::Domain("Convert_TorusToBSplineSurface"));
        }
        let mut w = Work::new(7, 7, 4, 4);
        let (rr, r) = (t.major_radius(), t.minor_radius());
        let u_periodic = !u_trim;
        let (nu, nv, nuk, nvk, cos_u, cos_v);
        if u_periodic {
            let g = v_generator(rr, r, param1, param2, true);
            let (x, z) = (g.x(), g.z());
            sweep_poles(&mut w, x, z, 0., 2. * PI);
            nu = 6;
            nuk = 4;
            let delta_v = param2 - param1;
            let nb_v_spans = spans(delta_v);
            let alfa_v = delta_v / (nb_v_spans * 2) as f64;
            nv = 2 * nb_v_spans + 1;
            nvk = nb_v_spans + 1;
            knots_periodic(&mut w.u_knots, &mut w.u_mults);
            knots_trimmed(&mut w.v_knots, &mut w.v_mults, nvk as usize, param1, alfa_v);
            cos_u = 0.5;
            cos_v = cos1(alfa_v);
        } else {
            let g = v_generator(rr, r, 0., 2. * PI, true);
            let (x, z) = (g.x(), g.z());
            sweep_poles(&mut w, x, z, param1, param2);
            nv = 6;
            nvk = 4;
            let delta_u = param2 - param1;
            let nb_u_spans = spans(delta_u);
            let alfa_u = delta_u / (nb_u_spans * 2) as f64;
            nu = 2 * nb_u_spans + 1;
            nuk = nb_u_spans + 1;
            knots_periodic(&mut w.v_knots, &mut w.v_mults);
            knots_trimmed(&mut w.u_knots, &mut w.u_mults, nuk as usize, param1, alfa_u);
            cos_v = 0.5;
            cos_u = cos1(alfa_u);
        }
        let tr = placement(t.position());
        w.finish_weights(nu as usize, nv as usize, &tr, cos_u, cos_v);
        Ok(w.finalize(nu, nv, nuk, nvk, 2, 2, u_periodic, u_trim))
    }

    /// Convert_TorusToBSplineSurface(T): the whole torus, periodic in U and V.
    pub fn torus_full(t: &Torus) -> Self {
        let mut w = Work::new(7, 7, 4, 4);
        let g = v_generator(t.major_radius(), t.minor_radius(), 0., 2. * PI, true);
        let (x, z) = (g.x(), g.z());
        sweep_poles(&mut w, x, z, 0., 2. * PI);
        let k = [0., 2. * PI / 3., 4. * PI / 3., 2. * PI];
        w.u_knots[..4].copy_from_slice(&k);
        w.v_knots[..4].copy_from_slice(&k);
        w.u_mults[..4].copy_from_slice(&[2; 4]);
        w.v_mults[..4].copy_from_slice(&[2; 4]);
        let tr = placement(t.position());
        w.finish_weights(6, 6, &tr, 0.5, 0.5);
        w.finalize(6, 6, 4, 4, 2, 2, true, true)
    }
}

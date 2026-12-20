//! Surface/surface extrema: Extrema_ExtElSS (the plane/plane pair, the only one Extrema_ExtSS uses),
//! Extrema_FuncExtSS, Extrema_GenExtSS (grid start, math_BFGS on Extrema_FuncDistSS, math_FunctionSetRoot),
//! Extrema_GenLocateExtSS, Extrema_ExtSS and GeomAPI_ExtremaSurfaceSurface.

use occt_brepadaptor::SurfaceAdaptor;
use occt_extrema::POnSurf;
use occt_geom::{GeomAdaptorSurface, HSurface, SurfaceType};
use occt_gp::{elclib, precision, Pln, Pnt, Vec3};
use occt_math::{Bfgs, FunctionSet, FunctionSetRoot, FunctionSetWithDerivatives, Matrix, MultipleVarFunction, MultipleVarFunctionWithGradient, Vector};

use crate::grid_eval::surface_grid;
use crate::{Error, Result};

/// Extrema_ExtElSS::Perform(gp_Pln, gp_Pln): parallel planes give their distance, others no extremum.
#[derive(Clone, Copy, Debug, Default)]
pub struct ExtElSSPlanes {
    pub is_par: bool,
    pub sq: f64,
}

impl ExtElSSPlanes {
    pub fn new(s1: &Pln, s2: &Pln) -> Self {
        if s1.axis().direction().is_parallel(s2.axis().direction(), precision::angular()) {
            ExtElSSPlanes { is_par: true, sq: s1.square_distance_pln(s2) }
        } else {
            ExtElSSPlanes { is_par: false, sq: 0.0 }
        }
    }
}

fn keep(err: &mut Option<Error>, r: Result<()>) -> bool {
    match r {
        Ok(()) => true,
        Err(e) => {
            if err.is_none() {
                *err = Some(e);
            }
            false
        }
    }
}
fn take_err(e: &mut Option<Error>) -> Result<()> {
    match e.take() {
        Some(e) => Err(e),
        None => Ok(()),
    }
}

/// Extrema_FuncExtSS: F = ((S1-S2).S1u, (S1-S2).S1v, (S1-S2).S2u, (S1-S2).S2v); every GetStateNumber stores the
/// current pair.
pub struct FuncExtSS<'a> {
    s1: &'a SurfaceAdaptor,
    s2: &'a SurfaceAdaptor,
    uv: [f64; 4],
    p1: Pnt,
    p2: Pnt,
    pub sq: Vec<f64>,
    pub p1s: Vec<POnSurf>,
    pub p2s: Vec<POnSurf>,
    pub err: Option<Error>,
}

impl<'a> FuncExtSS<'a> {
    pub fn new(s1: &'a SurfaceAdaptor, s2: &'a SurfaceAdaptor) -> Self {
        FuncExtSS { s1, s2, uv: [0.0; 4], p1: Pnt::default(), p2: Pnt::default(), sq: vec![], p1s: vec![], p2s: vec![], err: None }
    }
    fn value_r(&mut self, x: &Vector, f: &mut Vector) -> Result<()> {
        self.uv = [x[1], x[2], x[3], x[4]];
        let a = self.s1.d1(self.uv[0], self.uv[1])?;
        let b = self.s2.d1(self.uv[2], self.uv[3])?;
        self.p1 = a.p;
        self.p2 = b.p;
        let p1p2 = Vec3::from_points(&self.p2, &self.p1);
        f[1] = p1p2.dot(&a.d1u);
        f[2] = p1p2.dot(&a.d1v);
        f[3] = p1p2.dot(&b.d1u);
        f[4] = p1p2.dot(&b.d1v);
        Ok(())
    }
    fn values_r(&mut self, x: &Vector, f: &mut Vector, df: &mut Matrix) -> Result<()> {
        self.uv = [x[1], x[2], x[3], x[4]];
        let a = self.s1.d2(self.uv[0], self.uv[1])?;
        let b = self.s2.d2(self.uv[2], self.uv[3])?;
        self.p1 = a.p;
        self.p2 = b.p;
        let p1p2 = Vec3::from_points(&self.p2, &self.p1);
        f[1] = p1p2.dot(&a.d1u);
        f[2] = p1p2.dot(&a.d1v);
        f[3] = p1p2.dot(&b.d1u);
        f[4] = p1p2.dot(&b.d1v);
        df[(1, 1)] = a.d1u.square_magnitude() + p1p2.dot(&a.d2u);
        df[(1, 2)] = a.d1v.dot(&a.d1u) + p1p2.dot(&a.d2uv);
        df[(1, 3)] = -b.d1u.dot(&a.d1u);
        df[(1, 4)] = -b.d1v.dot(&a.d1u);
        df[(2, 1)] = df[(1, 2)];
        df[(2, 2)] = a.d1v.square_magnitude() + p1p2.dot(&a.d2v);
        df[(2, 3)] = -b.d1u.dot(&a.d1v);
        df[(2, 4)] = -b.d1v.dot(&a.d1v);
        df[(3, 1)] = -df[(1, 3)];
        df[(3, 2)] = -df[(2, 3)];
        df[(3, 3)] = -b.d1u.square_magnitude() + p1p2.dot(&b.d2u);
        df[(3, 4)] = -b.d1v.dot(&b.d1u) + p1p2.dot(&b.d2uv);
        df[(4, 1)] = -df[(1, 4)];
        df[(4, 2)] = -df[(2, 4)];
        df[(4, 3)] = df[(3, 4)];
        df[(4, 4)] = -b.d1v.square_magnitude() + p1p2.dot(&b.d2v);
        Ok(())
    }
}

impl FunctionSet for FuncExtSS<'_> {
    fn nb_variables(&self) -> i32 {
        4
    }
    fn nb_equations(&self) -> i32 {
        4
    }
    fn value(&mut self, x: &Vector, f: &mut Vector) -> bool {
        let r = self.value_r(x, f);
        keep(&mut self.err, r)
    }
    fn get_state_number(&mut self) -> i32 {
        self.sq.push(self.p1.square_distance(&self.p2));
        self.p1s.push(POnSurf::new(self.uv[0], self.uv[1], self.p1));
        self.p2s.push(POnSurf::new(self.uv[2], self.uv[3], self.p2));
        0
    }
}

impl FunctionSetWithDerivatives for FuncExtSS<'_> {
    fn derivatives(&mut self, x: &Vector, d: &mut Matrix) -> bool {
        let mut f = Vector::new(1, 4);
        self.values(x, &mut f, d)
    }
    fn values(&mut self, x: &Vector, f: &mut Vector, d: &mut Matrix) -> bool {
        let r = self.values_r(x, f, d);
        keep(&mut self.err, r)
    }
}

/// Extrema_FuncDistSS (Extrema_GenExtSS.cxx): |S1(u1,v1) - S2(u2,v2)|^2 and its gradient, for math_BFGS.
struct FuncDistSS<'a> {
    s1: &'a SurfaceAdaptor,
    s2: &'a SurfaceAdaptor,
    err: Option<Error>,
}

impl FuncDistSS<'_> {
    fn f(&self, x: &Vector) -> Result<f64> {
        Ok(self.s1.value(x[1], x[2])?.square_distance(&self.s2.value(x[3], x[4])?))
    }
    fn g(&self, x: &Vector, g: &mut Vector) -> Result<()> {
        let a = self.s1.d1(x[1], x[2])?;
        let b = self.s2.d1(x[3], x[4])?;
        let p1p2 = Vec3::from_points(&b.p, &a.p);
        g[1] = p1p2.dot(&a.d1u);
        g[2] = p1p2.dot(&a.d1v);
        g[3] = -p1p2.dot(&b.d1u);
        g[4] = -p1p2.dot(&b.d1v);
        Ok(())
    }
}

impl MultipleVarFunction for FuncDistSS<'_> {
    fn nb_variables(&self) -> i32 {
        4
    }
    fn value(&mut self, x: &Vector, f: &mut f64) -> bool {
        match self.f(x) {
            Ok(v) => *f = v,
            Err(e) => {
                keep(&mut self.err, Err(e));
            }
        }
        true
    }
}

impl MultipleVarFunctionWithGradient for FuncDistSS<'_> {
    fn gradient(&mut self, x: &Vector, g: &mut Vector) -> bool {
        let r = self.g(x, g);
        keep(&mut self.err, r);
        true
    }
    fn values(&mut self, x: &Vector, f: &mut f64, g: &mut Vector) -> bool {
        match self.f(x) {
            Ok(v) => *f = v,
            Err(e) => {
                keep(&mut self.err, Err(e));
            }
        }
        let r = self.g(x, g);
        keep(&mut self.err, r);
        true
    }
}

/// Extrema_GenExtSS
pub struct GenExtSS {
    done: bool,
    pub sq: Vec<f64>,
    pub p1: Vec<POnSurf>,
    pub p2: Vec<POnSurf>,
}

/// The sampling of Extrema_GenExtSS: n parameters from min + step/200 with step (max-min-(max-min)/n/100)/(n-1).
fn samples(min: f64, sup: f64, n: i32) -> (f64, f64, Vec<f64>) {
    let mut pas = sup - min;
    let mut x0 = pas / n as f64 / 100.;
    pas = (pas - x0) / (n - 1) as f64;
    x0 = min + x0 / 2.;
    let mut v = Vec::with_capacity(n as usize);
    let mut x = x0;
    for _ in 0..n {
        v.push(x);
        x += pas;
    }
    (x0, pas, v)
}

impl GenExtSS {
    /// Extrema_GenExtSS(S1, S2, NbU, NbV, U1min, ..., V2sup, Tol1, Tol2)
    pub fn new(
        s1: &SurfaceAdaptor,
        s2: &SurfaceAdaptor,
        nbu: i32,
        nbv: i32,
        r1: [f64; 4],
        r2: [f64; 4],
        tol1: f64,
        tol2: f64,
    ) -> Result<Self> {
        let [u1min, u1sup, v1min, v1sup] = r1;
        let [u2min, u2sup, v2min, v2sup] = r2;
        // Initialize(S2, ...)
        let (_, _, us2) = samples(u2min, u2sup, nbu);
        let (_, _, vs2) = samples(v2min, v2sup, nbv);
        let g2 = surface_grid(s2, &us2, &vs2)?;
        // Perform(S1, ...)
        let mut f = FuncExtSS::new(s1, s2);
        let (u10, pas_u1, us1) = samples(u1min, u1sup, nbu);
        let (v10, pas_v1, vs1) = samples(v1min, v1sup, nbv);
        let (u20, pas_u2, _) = samples(u2min, u2sup, nbu);
        let (v20, pas_v2, _) = samples(v2min, v2sup, nbv);
        let g1 = surface_grid(s1, &us1, &vs1)?;
        let mut tol = Vector::new(1, 4);
        tol[1] = tol1;
        tol[2] = tol1;
        tol[3] = tol2;
        tol[4] = tol2;
        let mut inf = Vector::new(1, 4);
        let mut sup = Vector::new(1, 4);
        (inf[1], inf[2], inf[3], inf[4]) = (u1min, v1min, u2min, v2min);
        (sup[1], sup[2], sup[3], sup[4]) = (u1sup, v1sup, u2sup, v2sup);
        let mut distmin = f64::MAX;
        let mut distmax = 0.0;
        let (mut nmin, mut nmax) = ([0i32; 4], [0i32; 4]);
        let (nu, nv) = (nbu as usize, nbv as usize);
        for i1 in 1..=nu {
            for j1 in 1..=nv {
                let p1 = g1.value(i1, j1);
                for i2 in 1..=nu {
                    for j2 in 1..=nv {
                        let d = p1.square_distance(&g2.value(i2, j2));
                        if d < distmin {
                            distmin = d;
                            nmin = [i1 as i32, j1 as i32, i2 as i32, j2 as i32];
                        }
                        if d > distmax {
                            distmax = d;
                            nmax = [i1 as i32, j1 as i32, i2 as i32, j2 as i32];
                        }
                    }
                }
            }
        }
        let start = |n: [i32; 4]| {
            let mut uv = Vector::new(1, 4);
            uv[1] = u10 + (n[0] - 1) as f64 * pas_u1;
            uv[2] = v10 + (n[1] - 1) as f64 * pas_v1;
            uv[3] = u20 + (n[2] - 1) as f64 * pas_u2;
            uv[4] = v20 + (n[3] - 1) as f64 * pas_v2;
            uv
        };
        let mut uv = start(nmin);
        let mut gf = FuncDistSS { s1, s2, err: None };
        let mut bfgs = Bfgs::new(4, 1.0e-8, 200, 1.0e-12);
        bfgs.perform(&mut gf, &uv);
        take_err(&mut gf.err)?;
        if bfgs.is_done() {
            uv = bfgs.location()?.clone();
            let x = uv.clone();
            FunctionSet::value(&mut f, &x, &mut uv);
            take_err(&mut f.err)?;
            f.get_state_number();
        } else {
            let uv = start(nmin);
            let mut sr = FunctionSetRoot::with_tolerance(&f, &tol, 100);
            sr.perform_bounded(&mut f, &uv, &inf, &sup, false);
            take_err(&mut f.err)?;
        }
        let uv = start(nmax);
        let mut sr = FunctionSetRoot::with_tolerance(&f, &tol, 100);
        sr.perform_bounded(&mut f, &uv, &inf, &sup, false);
        take_err(&mut f.err)?;
        Ok(GenExtSS { done: true, sq: f.sq, p1: f.p1s, p2: f.p2s })
    }
    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn nb_ext(&self) -> i32 {
        self.sq.len() as i32
    }
}

/// Extrema_GenLocateExtSS
#[derive(Clone, Copy, Debug)]
pub struct GenLocateExtSS {
    done: bool,
    sq: f64,
    p1: POnSurf,
    p2: POnSurf,
}

impl GenLocateExtSS {
    pub fn new(s1: &SurfaceAdaptor, s2: &SurfaceAdaptor, u1: f64, v1: f64, u2: f64, v2: f64, tol1: f64, tol2: f64) -> Result<Self> {
        let mut r = GenLocateExtSS { done: false, sq: 0.0, p1: POnSurf::default(), p2: POnSurf::default() };
        let mut f = FuncExtSS::new(s1, s2);
        let mut tol = Vector::new(1, 4);
        (tol[1], tol[2], tol[3], tol[4]) = (tol1, tol1, tol2, tol2);
        let mut start = Vector::new(1, 4);
        (start[1], start[2], start[3], start[4]) = (u1, v1, u2, v2);
        let mut inf = Vector::new(1, 4);
        let mut sup = Vector::new(1, 4);
        (inf[1], inf[2], inf[3], inf[4]) = (s1.first_u_parameter(), s1.first_v_parameter(), s2.first_u_parameter(), s2.first_v_parameter());
        (sup[1], sup[2], sup[3], sup[4]) = (s1.last_u_parameter(), s1.last_v_parameter(), s2.last_u_parameter(), s2.last_v_parameter());
        let mut sr = FunctionSetRoot::with_tolerance(&f, &tol, 100);
        sr.perform_bounded(&mut f, &start, &inf, &sup, false);
        take_err(&mut f.err)?;
        if !sr.is_done() {
            return Ok(r);
        }
        if f.sq.is_empty() {
            return Err(Error::OutOfRange("Extrema_FuncExtSS::SquareDistance (no solution stored)"));
        }
        r.sq = f.sq[0];
        r.p1 = f.p1s[0];
        r.p2 = f.p2s[0];
        r.done = true;
        Ok(r)
    }
    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn square_distance(&self) -> Result<f64> {
        if !self.done {
            return Err(Error::NotDone("Extrema_GenLocateExtSS::SquareDistance"));
        }
        Ok(self.sq)
    }
    pub fn point_on_s1(&self) -> Result<POnSurf> {
        if !self.done {
            return Err(Error::NotDone("Extrema_GenLocateExtSS::PointOnS1"));
        }
        Ok(self.p1)
    }
    pub fn point_on_s2(&self) -> Result<POnSurf> {
        if !self.done {
            return Err(Error::NotDone("Extrema_GenLocateExtSS::PointOnS2"));
        }
        Ok(self.p2)
    }
}

/// Extrema_ExtSS
pub struct ExtSS {
    done: bool,
    is_par: bool,
    sq: Vec<f64>,
    p1: Vec<POnSurf>,
    p2: Vec<POnSurf>,
}

impl ExtSS {
    /// Extrema_ExtSS(S1, S2, TolS1, TolS2): the whole ranges.
    pub fn new(s1: &SurfaceAdaptor, s2: &SurfaceAdaptor, tol1: f64, tol2: f64) -> Result<Self> {
        let r1 = [s1.first_u_parameter(), s1.last_u_parameter(), s1.first_v_parameter(), s1.last_v_parameter()];
        let r2 = [s2.first_u_parameter(), s2.last_u_parameter(), s2.first_v_parameter(), s2.last_v_parameter()];
        Self::with_ranges(s1, s2, r1, r2, tol1, tol2)
    }

    /// Extrema_ExtSS(S1, S2, Uinf1, Usup1, Vinf1, Vsup1, Uinf2, Usup2, Vinf2, Vsup2, TolS1, TolS2)
    pub fn with_ranges(s1: &SurfaceAdaptor, s2: &SurfaceAdaptor, r1: [f64; 4], r2: [f64; 4], tol1: f64, tol2: f64) -> Result<Self> {
        let mut r = ExtSS { done: false, is_par: false, sq: vec![], p1: vec![], p2: vec![] };
        let [ui1, us1, vi1, vs1] = r1;
        let [ui2, us2, vi2, vs2] = r2;
        let inside = |u1: f64, v1: f64, u2: f64, v2: f64| {
            (ui1 - u1) <= tol1
                && (u1 - us1) <= tol1
                && (vi1 - v1) <= tol1
                && (v1 - vs1) <= tol1
                && (ui2 - u2) <= tol2
                && (u2 - us2) <= tol2
                && (vi2 - v2) <= tol2
                && (v2 - vs2) <= tol2
        };
        if s1.get_type()? == SurfaceType::Plane && s2.get_type()? == SurfaceType::Plane {
            let e = ExtElSSPlanes::new(&s1.plane()?, &s2.plane()?);
            r.done = true;
            r.is_par = e.is_par;
            if e.is_par {
                r.sq.push(e.sq);
            }
            return Ok(r);
        }
        const NBU: i32 = 20;
        const NBV: i32 = 20;
        // Extrema_GenExtSS(S1, *myS2, NbU, NbV, TolS1, TolS2): S2's and S1's whole ranges.
        let a1 = [s1.first_u_parameter(), s1.last_u_parameter(), s1.first_v_parameter(), s1.last_v_parameter()];
        let a2 = [s2.first_u_parameter(), s2.last_u_parameter(), s2.first_v_parameter(), s2.last_v_parameter()];
        let ext = GenExtSS::new(s1, s2, NBU, NBV, a1, a2, tol1, tol2)?;
        r.done = ext.is_done();
        for i in 0..ext.sq.len() {
            let (mut u1, mut v1) = ext.p1[i].parameter();
            let (mut u2, mut v2) = ext.p2[i].parameter();
            if s1.is_u_periodic()? {
                u1 = elclib::in_period(u1, ui1, ui1 + s1.u_period()?);
            }
            if s1.is_v_periodic()? {
                v1 = elclib::in_period(v1, vi1, vi1 + s1.v_period()?);
            }
            if s2.is_u_periodic()? {
                u2 = elclib::in_period(u2, ui2, ui2 + s2.u_period()?);
            }
            if s2.is_v_periodic()? {
                v2 = elclib::in_period(v2, vi2, vi2 + s2.v_period()?);
            }
            if inside(u1, v1, u2, v2) {
                r.sq.push(ext.sq[i]);
                r.p1.push(POnSurf::new(u1, v1, ext.p1[i].value()));
                r.p2.push(POnSurf::new(u2, v2, ext.p2[i].value()));
            }
        }
        Ok(r)
    }

    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn is_parallel(&self) -> Result<bool> {
        if !self.done {
            return Err(Error::NotDone("Extrema_ExtSS::IsParallel"));
        }
        Ok(self.is_par)
    }
    pub fn nb_ext(&self) -> Result<i32> {
        if !self.done {
            return Err(Error::NotDone("Extrema_ExtSS::NbExt"));
        }
        Ok(self.sq.len() as i32)
    }
    pub fn square_distance(&self, n: i32) -> Result<f64> {
        if n < 1 || n > self.nb_ext()? {
            return Err(Error::OutOfRange("Extrema_ExtSS::SquareDistance"));
        }
        Ok(self.sq[n as usize - 1])
    }
    pub fn points(&self, n: i32) -> Result<(POnSurf, POnSurf)> {
        if !self.done {
            return Err(Error::NotDone("Extrema_ExtSS::Points"));
        }
        if n < 1 || n as usize > self.p1.len() {
            return Err(Error::OutOfRange("Extrema_ExtSS::Points"));
        }
        Ok((self.p1[n as usize - 1], self.p2[n as usize - 1]))
    }
}

/// GeomAPI_ExtremaSurfaceSurface (tolerances PConfusion).
pub struct ExtremaSurfaceSurface {
    done: bool,
    index: i32,
    ext: ExtSS,
}

impl ExtremaSurfaceSurface {
    /// GeomAPI_ExtremaSurfaceSurface(S1, S2)
    pub fn new(s1: &HSurface, s2: &HSurface) -> Result<Self> {
        let a1: SurfaceAdaptor = GeomAdaptorSurface::new(s1)?.into();
        let a2: SurfaceAdaptor = GeomAdaptorSurface::new(s2)?.into();
        let t = precision::p_confusion();
        Self::finish(ExtSS::new(&a1, &a2, t, t)?)
    }
    /// GeomAPI_ExtremaSurfaceSurface(S1, S2, U1min, U1max, V1min, V1max, U2min, U2max, V2min, V2max)
    pub fn with_bounds(s1: &HSurface, s2: &HSurface, r1: [f64; 4], r2: [f64; 4]) -> Result<Self> {
        let a1: SurfaceAdaptor = GeomAdaptorSurface::with_bounds(s1, r1[0], r1[1], r1[2], r1[3], 0.0, 0.0)?.into();
        let a2: SurfaceAdaptor = GeomAdaptorSurface::with_bounds(s2, r2[0], r2[1], r2[2], r2[3], 0.0, 0.0)?.into();
        let t = precision::p_confusion();
        Self::finish(ExtSS::with_ranges(&a1, &a2, r1, r2, t, t)?)
    }
    fn finish(ext: ExtSS) -> Result<Self> {
        let done = ext.is_done() && ext.nb_ext()? > 0;
        let mut index = 0;
        if done {
            let mut dmin = ext.square_distance(1)?;
            index = 1;
            for i in 2..=ext.nb_ext()? {
                let d = ext.square_distance(i)?;
                if d < dmin {
                    dmin = d;
                    index = i;
                }
            }
        }
        Ok(ExtremaSurfaceSurface { done, index, ext })
    }
    pub fn nb_extrema(&self) -> i32 {
        if self.done {
            self.ext.sq.len() as i32
        } else {
            0
        }
    }
    pub fn points(&self, i: i32) -> Result<(Pnt, Pnt)> {
        if i < 1 || i > self.nb_extrema() {
            return Err(Error::OutOfRange("GeomAPI_ExtremaSurfaceSurface::Points"));
        }
        let (a, b) = self.ext.points(i)?;
        Ok((a.value(), b.value()))
    }
    pub fn parameters(&self, i: i32) -> Result<(f64, f64, f64, f64)> {
        if i < 1 || i > self.nb_extrema() {
            return Err(Error::OutOfRange("GeomAPI_ExtremaSurfaceSurface::Parameters"));
        }
        let (a, b) = self.ext.points(i)?;
        let ((u1, v1), (u2, v2)) = (a.parameter(), b.parameter());
        Ok((u1, v1, u2, v2))
    }
    pub fn distance(&self, i: i32) -> Result<f64> {
        if i < 1 || i > self.nb_extrema() {
            return Err(Error::OutOfRange("GeomAPI_ExtremaSurfaceSurface::Distance"));
        }
        Ok(self.ext.square_distance(i)?.sqrt())
    }
    pub fn nearest_points(&self) -> Result<(Pnt, Pnt)> {
        if !self.done {
            return Err(Error::NotDone("GeomAPI_ExtremaSurfaceSurface::NearestPoints"));
        }
        self.points(self.index)
    }
    pub fn lower_distance_parameters(&self) -> Result<(f64, f64, f64, f64)> {
        if !self.done {
            return Err(Error::NotDone("GeomAPI_ExtremaSurfaceSurface::LowerDistanceParameters"));
        }
        self.parameters(self.index)
    }
    pub fn lower_distance(&self) -> Result<f64> {
        if !self.done {
            return Err(Error::NotDone("GeomAPI_ExtremaSurfaceSurface::LowerDistance"));
        }
        Ok(self.ext.square_distance(self.index)?.sqrt())
    }
}

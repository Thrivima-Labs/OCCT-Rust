//! Extrema_GenExtCS (Extrema_GenExtCS.cxx) with what it runs: Extrema_FuncExtCS (the 3x3 system solved by
//! math_FunctionSetRoot), Extrema_GlobOptFuncCS, Extrema_GlobOptFuncConicS and Extrema_GlobOptFuncCQuadric (the
//! functions minimised by math_PSO from a sampled particle pool); and Extrema_GenLocateExtCS.

use occt_brepadaptor::SurfaceAdaptor;
use occt_extrema::{POnCurv, POnSurf};
use occt_geom::{Curve, CurveType, OffsetCurve, SurfaceType};
use occt_gp::{elclib, elslib, precision, Circ, Cone, Cylinder, Elips, Hypr, Lin, Parab, Pln, Pnt, Sphere, Torus, Vec3};
use occt_math::{FunctionSet, FunctionSetRoot, FunctionSetWithDerivatives, Matrix, MultipleVarFunction, Vector};
use std::f64::consts::{FRAC_PI_2, PI};

use crate::curve::Curve3;
use crate::grid_eval::{surface_grid, Grid};
use crate::pso::{pso_given, Pool};
use crate::{Error, Result};

const MAX_PARAM_VAL: f64 = 1.0e+10;
const BORDER_DIVISOR: f64 = 1.0e+4;
const HYPERBOLA_LIMIT: f64 = 23.0;

fn is_quadric(t: SurfaceType) -> bool {
    matches!(t, SurfaceType::Plane | SurfaceType::Cylinder | SurfaceType::Cone | SurfaceType::Sphere | SurfaceType::Torus)
}
fn is_conic(t: CurveType) -> bool {
    matches!(t, CurveType::Line | CurveType::Circle | CurveType::Ellipse | CurveType::Hyperbola | CurveType::Parabola)
}

/// GetCurvMaxParamVal for an offset curve: its basis (through one trimming) is a hyperbola.
pub(crate) fn offset_on_hyperbola(oc: &OffsetCurve) -> bool {
    let mut b: &Curve = oc.basis_curve();
    if let Curve::Trimmed(t) = b {
        b = t.basis_curve();
    }
    matches!(b, Curve::Hyperbola(_))
}

fn curve_max_param_val<C: Curve3 + ?Sized>(c: &C) -> Result<f64> {
    Ok(match c.get_type() {
        CurveType::Hyperbola => HYPERBOLA_LIMIT,
        CurveType::OffsetCurve if c.offset_on_hyperbola()? => HYPERBOLA_LIMIT,
        _ => MAX_PARAM_VAL,
    })
}

fn adaptor_curve_max_param_val(c: &occt_brepadaptor::CurveAdaptor) -> Result<f64> {
    Ok(match c.get_type() {
        CurveType::Hyperbola => HYPERBOLA_LIMIT,
        CurveType::OffsetCurve => {
            let hyp = match c {
                occt_brepadaptor::CurveAdaptor::Geom(g) => offset_on_hyperbola(g.offset_curve()?),
                occt_brepadaptor::CurveAdaptor::Transformed(t) => offset_on_hyperbola(&t.offset_curve()?),
                _ => return Err(Error::NotImplemented("GetCurvMaxParamVal: offset basis of a BRep / composite curve")),
            };
            if hyp {
                HYPERBOLA_LIMIT
            } else {
                MAX_PARAM_VAL
            }
        }
        _ => MAX_PARAM_VAL,
    })
}

/// GetSurfMaxParamVals
pub(crate) fn surf_max_param_vals(s: &SurfaceAdaptor) -> Result<(f64, f64)> {
    let (mut u, mut v) = (MAX_PARAM_VAL, MAX_PARAM_VAL);
    match s.get_type()? {
        SurfaceType::SurfaceOfExtrusion => u = adaptor_curve_max_param_val(&s.basis_curve()?)?,
        SurfaceType::SurfaceOfRevolution => v = adaptor_curve_max_param_val(&s.basis_curve()?)?,
        SurfaceType::OffsetSurface => (u, v) = surf_max_param_vals(&s.basis_surface()?)?,
        _ => {}
    }
    Ok((u, v))
}

/// std::min / std::max (C++ NaN behaviour).
#[inline]
fn min_std(a: f64, b: f64) -> f64 {
    if b < a {
        b
    } else {
        a
    }
}
#[inline]
fn max_std(a: f64, b: f64) -> f64 {
    if a < b {
        b
    } else {
        a
    }
}

// ------------------------------------------------------------------------------------------- Extrema_FuncExtCS

/// Extrema_FuncExtCS: F = ((C(t)-S(u,v)).C', (C(t)-S(u,v)).Su, (C(t)-S(u,v)).Sv); GetStateNumber stores a new
/// solution (unless one with the same t, within SquarePConfusion, is already stored).
pub struct FuncExtCS<'a, C: Curve3 + ?Sized> {
    c: &'a C,
    s: &'a SurfaceAdaptor,
    t: f64,
    u: f64,
    v: f64,
    p1: Pnt,
    p2: Pnt,
    pub sq: Vec<f64>,
    pub pc: Vec<POnCurv>,
    pub ps: Vec<POnSurf>,
    pub err: Option<Error>,
}

impl<'a, C: Curve3 + ?Sized> FuncExtCS<'a, C> {
    pub fn new(c: &'a C, s: &'a SurfaceAdaptor) -> Self {
        FuncExtCS { c, s, t: 0.0, u: 0.0, v: 0.0, p1: Pnt::default(), p2: Pnt::default(), sq: vec![], pc: vec![], ps: vec![], err: None }
    }
    fn value_r(&mut self, x: &Vector, f: &mut Vector) -> Result<()> {
        self.t = x[1];
        self.u = x[2];
        self.v = x[3];
        let (p1, dtc) = self.c.d1(self.t)?;
        let d = self.s.d1(self.u, self.v)?;
        self.p1 = p1;
        self.p2 = d.p;
        let p1p2 = Vec3::from_points(&self.p2, &self.p1);
        f[1] = p1p2.dot(&dtc);
        f[2] = p1p2.dot(&d.d1u);
        f[3] = p1p2.dot(&d.d1v);
        Ok(())
    }
    fn values_r(&mut self, x: &Vector, f: &mut Vector, df: &mut Matrix) -> Result<()> {
        self.t = x[1];
        self.u = x[2];
        self.v = x[3];
        let (p1, dtc, dttc) = self.c.d2(self.t)?;
        let d = self.s.d2(self.u, self.v)?;
        self.p1 = p1;
        self.p2 = d.p;
        let p1p2 = Vec3::from_points(&self.p2, &self.p1);
        f[1] = p1p2.dot(&dtc);
        f[2] = p1p2.dot(&d.d1u);
        f[3] = p1p2.dot(&d.d1v);
        df[(1, 1)] = dtc.square_magnitude() + p1p2.dot(&dttc);
        df[(1, 2)] = -d.d1u.dot(&dtc);
        df[(1, 3)] = -d.d1v.dot(&dtc);
        df[(2, 1)] = -df[(1, 2)];
        df[(2, 2)] = -d.d1u.square_magnitude() + p1p2.dot(&d.d2u);
        df[(2, 3)] = -d.d1v.dot(&d.d1u) + p1p2.dot(&d.d2uv);
        df[(3, 1)] = -df[(1, 3)];
        df[(3, 2)] = df[(2, 3)];
        df[(3, 3)] = -d.d1v.square_magnitude() + p1p2.dot(&d.d2v);
        Ok(())
    }
    fn keep(&mut self, r: Result<()>) -> bool {
        match r {
            Ok(()) => true,
            Err(e) => {
                if self.err.is_none() {
                    self.err = Some(e);
                }
                false
            }
        }
    }
    pub fn nb_ext(&self) -> i32 {
        self.sq.len() as i32
    }
}

impl<C: Curve3 + ?Sized> FunctionSet for FuncExtCS<'_, C> {
    fn nb_variables(&self) -> i32 {
        3
    }
    fn nb_equations(&self) -> i32 {
        3
    }
    fn value(&mut self, x: &Vector, f: &mut Vector) -> bool {
        let r = self.value_r(x, f);
        self.keep(r)
    }
    fn get_state_number(&mut self) -> i32 {
        let tol2d = precision::square_p_confusion();
        for p in &self.pc {
            let mut a = p.parameter();
            a -= self.t;
            a *= a;
            if a <= tol2d {
                return 0;
            }
        }
        self.sq.push(self.p1.square_distance(&self.p2));
        self.pc.push(POnCurv::new(self.t, self.p1));
        self.ps.push(POnSurf::new(self.u, self.v, self.p2));
        0
    }
}

impl<C: Curve3 + ?Sized> FunctionSetWithDerivatives for FuncExtCS<'_, C> {
    fn derivatives(&mut self, x: &Vector, d: &mut Matrix) -> bool {
        let mut f = Vector::new(1, 3);
        self.values(x, &mut f, d)
    }
    fn values(&mut self, x: &Vector, f: &mut Vector, d: &mut Matrix) -> bool {
        let r = self.values_r(x, f, d);
        self.keep(r)
    }
}

// ------------------------------------------------------------------------------- the PSO functions

fn store(err: &mut Option<Error>, e: Error) {
    if err.is_none() {
        *err = Some(e);
    }
}

/// Extrema_GlobOptFuncCS (only Value is used by math_PSO).
struct GlobOptFuncCS<'a, C: Curve3 + ?Sized> {
    c: &'a C,
    s: &'a SurfaceAdaptor,
    err: Option<Error>,
}

impl<C: Curve3 + ?Sized> MultipleVarFunction for GlobOptFuncCS<'_, C> {
    fn nb_variables(&self) -> i32 {
        3
    }
    fn value(&mut self, x: &Vector, f: &mut f64) -> bool {
        let lo = x.lower();
        let (cu, su, sv) = (x[lo], x[lo + 1], x[lo + 2]);
        let s = self.s;
        if !(cu >= self.c.first_parameter()
            && cu <= self.c.last_parameter()
            && su >= s.first_u_parameter()
            && su <= s.last_u_parameter()
            && sv >= s.first_v_parameter()
            && sv <= s.last_v_parameter())
        {
            return false;
        }
        match (|| -> Result<f64> { Ok(self.c.value(cu)?.square_distance(&s.value(su, sv)?)) })() {
            Ok(v) => *f = v,
            Err(e) => store(&mut self.err, e),
        }
        true
    }
}

#[derive(Clone, Copy)]
enum Conic {
    Lin(Lin),
    Circ(Circ),
    Elips(Elips),
    Hypr(Hypr),
    Parab(Parab),
    None,
}

/// Extrema_GlobOptFuncConicS: the distance from S(u, v) to its projection on the conic (or the conic's ends).
struct GlobOptFuncConicS<'a, C: Curve3 + ?Sized> {
    s: &'a SurfaceAdaptor,
    c: &'a C,
    uf: f64,
    ul: f64,
    vf: f64,
    vl: f64,
    tf: f64,
    tl: f64,
    cpf: Pnt,
    cpl: Pnt,
    ctype: CurveType,
    conic: Conic,
    err: Option<Error>,
}

impl<'a, C: Curve3 + ?Sized> GlobOptFuncConicS<'a, C> {
    fn new(s: &'a SurfaceAdaptor, c: &'a C, uf: f64, ul: f64, vf: f64, vl: f64) -> Self {
        GlobOptFuncConicS {
            s,
            c,
            uf,
            ul,
            vf,
            vl,
            tf: 0.0,
            tl: 0.0,
            cpf: Pnt::default(),
            cpl: Pnt::default(),
            ctype: CurveType::OtherCurve,
            conic: Conic::None,
            err: None,
        }
    }
    /// LoadConic(C, Tf, Tl)
    fn load_conic(&mut self, tf: f64, tl: f64) -> Result<()> {
        self.tf = tf;
        self.tl = tl;
        if self.c.is_periodic()? {
            let tmax = 2.0 * PI + precision::p_confusion();
            if self.tf > tmax || self.tf < -precision::p_confusion() || (self.tl - self.tf).abs() > tmax {
                (self.tf, self.tl) =
                    elclib::adjust_periodic(0.0, 2.0 * PI, min_std((self.tl - self.tf).abs() / 2.0, precision::p_confusion()), self.tf, self.tl);
            }
        }
        self.cpf = self.c.value(self.tf)?;
        self.cpl = self.c.value(self.tl)?;
        self.ctype = self.c.get_type();
        self.conic = match self.ctype {
            CurveType::Line => Conic::Lin(self.c.line()?),
            CurveType::Circle => Conic::Circ(self.c.circle()?),
            CurveType::Ellipse => Conic::Elips(self.c.ellipse()?),
            CurveType::Hyperbola => Conic::Hypr(self.c.hyperbola()?),
            CurveType::Parabola => Conic::Parab(self.c.parabola()?),
            _ => Conic::None,
        };
        Ok(())
    }
    fn param(&self, p: &Pnt) -> Option<f64> {
        let mut ct = match &self.conic {
            Conic::Lin(l) => elclib::parameter_lin(l, p),
            Conic::Circ(c) => elclib::parameter_circ(c, p),
            Conic::Elips(e) => elclib::parameter_elips(e, p),
            Conic::Hypr(h) => elclib::parameter_hypr(h, p),
            Conic::Parab(b) => elclib::parameter_parab(b, p),
            Conic::None => return None,
        };
        if matches!(self.ctype, CurveType::Circle | CurveType::Ellipse) && self.tl > 2.0 * PI + precision::p_confusion() {
            ct += 2.0 * PI;
        }
        Some(ct)
    }
    fn value_r(&self, su: f64, sv: f64) -> Result<f64> {
        let ps = self.s.value(su, sv)?;
        let Some(ct) = self.param(&ps) else {
            return Ok(precision::infinite());
        };
        let mut f = f64::MAX;
        if ct >= self.tf && ct <= self.tl {
            let pc = self.c.value(ct)?;
            f = min_std(f, ps.square_distance(&pc));
        }
        f = min_std(f, ps.square_distance(&self.cpf));
        f = min_std(f, ps.square_distance(&self.cpl));
        Ok(f)
    }
    /// ConicParameter(UV)
    fn conic_parameter(&self, u: f64, v: f64) -> Result<f64> {
        let ps = self.s.value(u, v)?;
        let Some(mut ct) = self.param(&ps) else {
            return Ok(self.tf);
        };
        let mut f = f64::MAX;
        if ct >= self.tf && ct <= self.tl {
            let pc = self.c.value(ct)?;
            f = min_std(f, ps.square_distance(&pc));
        }
        let fext = ps.square_distance(&self.cpf);
        if fext < f {
            f = fext;
            ct = self.tf;
        }
        let fext = ps.square_distance(&self.cpl);
        if fext < f {
            ct = self.tl;
        }
        Ok(ct)
    }
}

impl<C: Curve3 + ?Sized> MultipleVarFunction for GlobOptFuncConicS<'_, C> {
    fn nb_variables(&self) -> i32 {
        2
    }
    fn value(&mut self, x: &Vector, f: &mut f64) -> bool {
        let lo = x.lower();
        let (su, sv) = (x[lo], x[lo + 1]);
        if !(su >= self.uf && su <= self.ul && sv >= self.vf && sv <= self.vl) {
            return false;
        }
        match self.value_r(su, sv) {
            Ok(v) => *f = v,
            Err(e) => store(&mut self.err, e),
        }
        !precision::is_infinite(*f)
    }
}

#[derive(Clone, Copy)]
enum Quad {
    Pln(Pln),
    Cyl(Cylinder),
    Cone(Cone),
    Sph(Sphere),
    Tor(Torus),
    None,
}

/// Extrema_GlobOptFuncCQuadric: the distance from C(t) to its projection on the quadric (or the patch corners).
struct GlobOptFuncCQuadric<'a, C: Curve3 + ?Sized> {
    c: &'a C,
    s: &'a SurfaceAdaptor,
    tf: f64,
    tl: f64,
    uf: f64,
    ul: f64,
    vf: f64,
    vl: f64,
    ptrim: [Pnt; 4],
    stype: SurfaceType,
    quad: Quad,
    err: Option<Error>,
}

impl<'a, C: Curve3 + ?Sized> GlobOptFuncCQuadric<'a, C> {
    /// Extrema_GlobOptFuncCQuadric(C, Tf, Tl) then LoadQuad(S, Uf, Ul, Vf, Vl)
    fn new(c: &'a C, tf: f64, tl: f64, s: &'a SurfaceAdaptor, uf: f64, ul: f64, vf: f64, vl: f64) -> Result<Self> {
        let mut r = GlobOptFuncCQuadric {
            c,
            s,
            tf,
            tl,
            uf,
            ul,
            vf,
            vl,
            ptrim: [Pnt::default(); 4],
            stype: SurfaceType::OtherSurface,
            quad: Quad::None,
            err: None,
        };
        let tmax = 2.0 * PI + precision::p_confusion();
        if s.is_u_periodic()? && (r.uf > tmax || r.uf < -precision::p_confusion() || (r.ul - r.uf).abs() > tmax) {
            (r.uf, r.ul) = elclib::adjust_periodic(0.0, 2.0 * PI, min_std((r.ul - r.uf).abs() / 2.0, precision::p_confusion()), r.uf, r.ul);
        }
        if s.is_v_periodic()? && (r.vf > tmax || r.vf < -precision::p_confusion() || (r.vl - r.vf).abs() > tmax) {
            (r.vf, r.vl) = elclib::adjust_periodic(0.0, 2.0 * PI, min_std((r.vl - r.vf).abs() / 2.0, precision::p_confusion()), r.vf, r.vl);
        }
        r.ptrim = [s.value(r.uf, r.vf)?, s.value(r.ul, r.vf)?, s.value(r.ul, r.vl)?, s.value(r.uf, r.vl)?];
        r.stype = s.get_type()?;
        r.quad = match r.stype {
            SurfaceType::Plane => Quad::Pln(s.plane()?),
            SurfaceType::Cylinder => Quad::Cyl(s.cylinder()?),
            SurfaceType::Cone => Quad::Cone(s.cone()?),
            SurfaceType::Sphere => Quad::Sph(s.sphere()?),
            SurfaceType::Torus => Quad::Tor(s.torus()?),
            _ => Quad::None,
        };
        Ok(r)
    }
    fn params(&self, p: &Pnt) -> Option<(f64, f64)> {
        let (mut u, mut v) = match &self.quad {
            Quad::Pln(q) => elslib::parameters_pln(q, p),
            Quad::Cyl(q) => elslib::parameters_cylinder(q, p),
            Quad::Cone(q) => elslib::parameters_cone(q, p),
            Quad::Sph(q) => elslib::parameters_sphere(q, p),
            Quad::Tor(q) => elslib::parameters_torus(q, p),
            Quad::None => return None,
        };
        if self.stype != SurfaceType::Plane && self.ul > 2.0 * PI + precision::p_confusion() {
            u += 2.0 * PI;
        }
        if self.stype == SurfaceType::Torus && self.vl > 2.0 * PI + precision::p_confusion() {
            v += 2.0 * PI;
        }
        Some((u, v))
    }
    fn value_r(&self, ct: f64) -> Result<f64> {
        let cp = self.c.value(ct)?;
        let Some((u, v)) = self.params(&cp) else {
            return Ok(precision::infinite());
        };
        let mut f = f64::MAX;
        if u >= self.uf && u <= self.ul && v >= self.vf && v <= self.vl {
            let ps = self.s.value(u, v)?;
            f = min_std(f, cp.square_distance(&ps));
        }
        for p in &self.ptrim {
            f = min_std(f, cp.square_distance(p));
        }
        Ok(f)
    }
    /// QuadricParameters(CT, UV)
    fn quadric_parameters(&self, t: f64) -> Result<(f64, f64)> {
        let uext = [self.uf, self.ul, self.ul, self.uf];
        let vext = [self.vf, self.vf, self.vl, self.vl];
        let cp = self.c.value(t)?;
        let Some((mut u, mut v)) = self.params(&cp) else {
            return Ok((self.uf, self.ul));
        };
        let mut f = f64::MAX;
        if u >= self.uf && u <= self.ul && v >= self.vf && v <= self.vl {
            let ps = self.s.value(u, v)?;
            f = cp.square_distance(&ps);
        }
        for i in 0..4 {
            let fi = cp.square_distance(&self.ptrim[i]);
            if fi < f {
                f = fi;
                u = uext[i];
                v = vext[i];
            }
        }
        Ok((u, v))
    }
}

impl<C: Curve3 + ?Sized> MultipleVarFunction for GlobOptFuncCQuadric<'_, C> {
    fn nb_variables(&self) -> i32 {
        1
    }
    fn value(&mut self, x: &Vector, f: &mut f64) -> bool {
        let ct = x[x.lower()];
        if !(ct >= self.tf && ct <= self.tl) {
            return false;
        }
        match self.value_r(ct) {
            Ok(v) => *f = v,
            Err(e) => store(&mut self.err, e),
        }
        !precision::is_infinite(*f)
    }
}

fn take_err(e: &mut Option<Error>) -> Result<()> {
    match e.take() {
        Some(e) => Err(e),
        None => Ok(()),
    }
}

// --------------------------------------------------------------------------------------- Extrema_GenExtCS

/// Extrema_GenExtCS: global extrema between a curve and a surface (PSO start, then math_FunctionSetRoot).
pub struct GenExtCS<'a> {
    s: &'a SurfaceAdaptor,
    done: bool,
    umin: f64,
    usup: f64,
    vmin: f64,
    vsup: f64,
    tsample: i32,
    usample: i32,
    vsample: i32,
    tol2: f64,
    surf_pnts: Grid,
    sq: Vec<f64>,
    pc: Vec<POnCurv>,
    ps: Vec<POnSurf>,
}

impl<'a> GenExtCS<'a> {
    /// Initialize(S, NbU, NbV, Tol2): the surface's whole range.
    pub fn initialize(s: &'a SurfaceAdaptor, nbu: i32, nbv: i32, tol2: f64) -> Result<Self> {
        Self::initialize_range(s, nbu, nbv, s.first_u_parameter(), s.last_u_parameter(), s.first_v_parameter(), s.last_v_parameter(), tol2)
    }

    /// Initialize(S, NbU, NbV, Umin, Usup, Vmin, Vsup, Tol2): samples the surface grid the PSO of GlobMinGenCS uses.
    pub fn initialize_range(s: &'a SurfaceAdaptor, nbu: i32, nbv: i32, umin: f64, usup: f64, vmin: f64, vsup: f64, tol2: f64) -> Result<Self> {
        let mut g = GenExtCS {
            s,
            done: false,
            umin,
            usup,
            vmin,
            vsup,
            tsample: 0,
            usample: nbu,
            vsample: nbv,
            tol2,
            surf_pnts: Grid { nu: 0, nv: 0, pts: vec![] },
            sq: vec![],
            pc: vec![],
            ps: vec![],
        };
        let (umaxpar, vmaxpar) = surf_max_param_vals(s)?;
        if precision::is_infinite(g.usup) {
            g.usup = umaxpar;
        }
        if precision::is_infinite(g.umin) {
            g.umin = -umaxpar;
        }
        if precision::is_infinite(g.vsup) {
            g.vsup = vmaxpar;
        }
        if precision::is_infinite(g.vmin) {
            g.vmin = -vmaxpar;
        }
        Ok(g)
    }

    fn ensure_surf_pnts(&mut self) -> Result<()> {
        if !self.surf_pnts.is_empty() {
            return Ok(());
        }
        let du = (self.usup - self.umin) / BORDER_DIVISOR;
        let dv = (self.vsup - self.vmin) / BORDER_DIVISOR;
        let min_u = self.umin + du;
        let min_v = self.vmin + dv;
        let max_u = self.usup - du;
        let max_v = self.vsup - dv;
        let step_u = (max_u - min_u) / self.usample as f64;
        let step_v = (max_v - min_v) / self.vsample as f64;
        let mut us = Vec::with_capacity(self.usample as usize + 1);
        let mut a = min_u;
        for _ in 0..=self.usample {
            us.push(a);
            a += step_u;
        }
        let mut vs = Vec::with_capacity(self.vsample as usize + 1);
        let mut a = min_v;
        for _ in 0..=self.vsample {
            vs.push(a);
            a += step_v;
        }
        self.surf_pnts = surface_grid(self.s, &us, &vs)?;
        Ok(())
    }

    /// Perform(C, NbT, Tol1): the curve's whole range.
    pub fn perform<C: Curve3 + ?Sized>(&mut self, c: &C, nbt: i32, tol1: f64) -> Result<()> {
        self.perform_range(c, nbt, c.first_parameter(), c.last_parameter(), tol1)
    }

    /// Perform(C, NbT, tmin, tsup, Tol1)
    pub fn perform_range<C: Curve3 + ?Sized>(&mut self, c: &C, nbt: i32, tmin: f64, tsup: f64, tol1: f64) -> Result<()> {
        self.done = false;
        let mut f = FuncExtCS::new(c, self.s);
        let (mut tmin, mut tsup) = (tmin, tsup);
        self.tsample = nbt;
        let (trimusup, trimumin, trimvsup, trimvmin) = (self.usup, self.umin, self.vsup, self.vmin);
        let cmax = curve_max_param_val(c)?;
        if precision::is_infinite(tsup) {
            tsup = cmax;
        }
        if precision::is_infinite(tmin) {
            tmin = -cmax;
        }
        let nb_var = if is_quadric(self.s.get_type()?) {
            1
        } else if is_conic(c.get_type()) {
            2
        } else {
            3
        };
        let mut tol = Vector::new(1, 3);
        tol[1] = tol1;
        tol[2] = self.tol2;
        tol[3] = self.tol2;
        const NB_PARTICLES: usize = 48;
        let mut nb_int_c = 1;
        if c.is_closed()? || c.is_periodic()? {
            let period = c.period()?;
            if c.last_parameter() - c.first_parameter() > 2.0 * period / 3.0 {
                nb_int_c = 2;
            }
        }
        let dt = (tsup - tmin) / nb_int_c as f64;
        for an_int in 1..=nb_int_c {
            let mut inf = Vector::new(1, 3);
            let mut sup = Vector::new(1, 3);
            inf[1] = tmin + (an_int - 1) as f64 * dt;
            inf[2] = trimumin;
            inf[3] = trimvmin;
            sup[1] = inf[1] + dt;
            sup[2] = trimusup;
            sup[3] = trimvsup;
            let tuv = match nb_var {
                3 => self.glob_min_gen_cs(c, NB_PARTICLES, &inf, &sup)?,
                2 => self.glob_min_conic_s(c, &mut f, NB_PARTICLES, &inf, &sup)?,
                _ => self.glob_min_c_quadric(c, NB_PARTICLES, &inf, &sup)?,
            };
            let mut a = FunctionSetRoot::with_tolerance(&f, &tol, 100);
            a.perform_bounded(&mut f, &tuv, &inf, &sup, false);
            take_err(&mut f.err)?;
        }
        if nb_int_c > 1 && f.nb_ext() > 1 {
            let mut min = f.sq[0];
            for &d in &f.sq[1..] {
                if d < min {
                    min = d;
                }
            }
            let (sq1, pc1, ps1) = (std::mem::take(&mut f.sq), std::mem::take(&mut f.pc), std::mem::take(&mut f.ps));
            let tol = precision::square_confusion();
            for i in 0..sq1.len() {
                if (sq1[i] - min).abs() <= tol {
                    f.sq.push(sq1[i]);
                    f.pc.push(pc1[i]);
                    f.ps.push(ps1[i]);
                }
            }
        }
        self.sq = f.sq;
        self.pc = f.pc;
        self.ps = f.ps;
        self.done = true;
        Ok(())
    }

    fn glob_min_gen_cs<C: Curve3 + ?Sized>(&mut self, c: &C, nbp: usize, inf: &Vector, sup: &Vector) -> Result<Vector> {
        self.ensure_surf_pnts()?;
        let mut pool = Pool::new(nbp, 3);
        let min_tuv: Vec<f64> = (1..=3).map(|i| inf[i] + (sup[i] - inf[i]) * (1.0 / BORDER_DIVISOR)).collect();
        let max_tuv: Vec<f64> = (1..=3).map(|i| sup[i] - (sup[i] - inf[i]) * (1.0 / BORDER_DIVISOR)).collect();
        let mut step_cu = (max_tuv[0] - min_tuv[0]) / self.tsample as f64;
        let step_su = (max_tuv[1] - min_tuv[1]) / self.usample as f64;
        let step_sv = (max_tuv[2] - min_tuv[2]) / self.vsample as f64;
        let mut new_csample = self.tsample;
        let scale = 5.0;
        let res_cu = step_cu / c.resolution(1.0);
        let min_res = scale * min_std(res_cu, min_std(step_su / self.s.u_resolution(1.0)?, step_sv / self.s.v_resolution(1.0)?));
        if min_res > f64::EPSILON && res_cu > min_res {
            const MAX_NB_NODES: i32 = 50;
            new_csample = MAX_NB_NODES.min(real_to_int(self.tsample as f64 * res_cu / min_res));
            step_cu = (max_tuv[0] - min_tuv[0]) / new_csample as f64;
        }
        let mut curv_pnts = Vec::with_capacity(new_csample as usize + 1);
        let mut cu1 = min_tuv[0];
        for _ in 0..=new_csample {
            curv_pnts.push(c.value(cu1)?);
            cu1 += step_cu;
        }
        let mut w = pool.worst();
        let mut su = min_tuv[1];
        for sui in 0..=self.usample as usize {
            let mut sv = min_tuv[2];
            for svi in 0..=self.vsample as usize {
                let mut cu2 = min_tuv[0];
                for cp in &curv_pnts {
                    let d = self.surf_pnts.value(sui + 1, svi + 1).square_distance(cp);
                    pool.offer(&mut w, &[cu2, su, sv], d);
                    cu2 += step_cu;
                }
                sv += step_sv;
            }
            su += step_su;
        }
        let steps = [step_cu, step_su, step_sv];
        let mut func = GlobOptFuncCS { c, s: self.s, err: None };
        let (_, best) = pso_given(&mut func, &[inf[1], inf[2], inf[3]], &[sup[1], sup[2], sup[3]], &steps, &mut pool, nbp, 100);
        take_err(&mut func.err)?;
        Ok(Vector::from_slice(1, &best))
    }

    fn glob_min_conic_s<C: Curve3 + ?Sized>(
        &self,
        c: &C,
        f: &mut FuncExtCS<'_, C>,
        nbp: usize,
        tuv_inf: &Vector,
        tuv_sup: &Vector,
    ) -> Result<Vector> {
        let uv_inf = [tuv_inf[2], tuv_inf[3]];
        let uv_sup = [tuv_sup[2], tuv_sup[3]];
        let mut pool = Pool::new(nbp, 2);
        let min_uv: Vec<f64> = (0..2).map(|i| uv_inf[i] + (uv_sup[i] - uv_inf[i]) * (1.0 / BORDER_DIVISOR)).collect();
        let max_uv: Vec<f64> = (0..2).map(|i| uv_sup[i] - (uv_sup[i] - uv_inf[i]) * (1.0 / BORDER_DIVISOR)).collect();
        let add = (self.tsample / 2).max(3);
        let usample = self.usample + add;
        let vsample = self.vsample + add;
        let step_su = (max_uv[0] - min_uv[0]) / usample as f64;
        let step_sv = (max_uv[1] - min_uv[1]) / vsample as f64;
        let mut func = GlobOptFuncConicS::new(self.s, c, uv_inf[0], uv_sup[0], uv_inf[1], uv_sup[1]);
        func.load_conic(tuv_inf[1], tuv_sup[1])?;
        let mut w = pool.worst();
        let mut x = Vector::new(1, 2);
        let mut su = min_uv[0];
        for _ in 0..=usample {
            x[1] = su;
            let mut sv = min_uv[1];
            for _ in 0..=vsample {
                x[2] = sv;
                let mut sq = 0.0;
                if !func.value(&x, &mut sq) {
                    sq = precision::infinite();
                }
                take_err(&mut func.err)?;
                pool.offer(&mut w, &[su, sv], sq);
                sv += step_sv;
            }
            su += step_su;
        }
        let (_, best) = pso_given(&mut func, &uv_inf, &uv_sup, &[step_su, step_sv], &mut pool, nbp, 100);
        take_err(&mut func.err)?;
        let mut uv = best;
        let mut ct = func.conic_parameter(uv[0], uv[1])?;
        if c.is_periodic()? && (ct < tuv_inf[1] - precision::p_confusion() || ct > tuv_sup[1] + precision::p_confusion()) {
            ct = elclib::in_period(ct, tuv_inf[1], tuv_inf[1] + 2.0 * PI);
        }
        let mut tuv = Vector::new(1, 3);
        tuv[1] = ct;
        tuv[2] = uv[0];
        tuv[3] = uv[1];
        let mut d = self.s.d1(uv[0], uv[1])?;
        let (pon_c, dt) = c.d1(ct)?;
        let sq = pon_c.square_distance(&d.p);
        if sq <= precision::square_confusion() {
            return Ok(tuv);
        }
        let mut n = d.d1u.crossed(&d.d1v);
        if n.square_magnitude() < precision::square_confusion() {
            return Ok(tuv);
        }
        let mut pcps = Vec3::from_points(&pon_c, &d.p);
        let ang_min = FRAC_PI_2 - FRAC_PI_2 / 10.0;
        let ang_max = FRAC_PI_2 + FRAC_PI_2 / 10.0;
        let mut ang = pcps.angle(&n)?;
        let mut bad = false;
        if ang >= ang_min && ang <= ang_max {
            bad = true;
            'outer: for iu in -1..=1 {
                let mut u = uv[0] + iu as f64 * step_su;
                u = max_std(uv_inf[0], u);
                u = min_std(uv_sup[0], u);
                for iv in -1..=1 {
                    let mut v = uv[1] + iv as f64 * step_sv;
                    v = max_std(uv_inf[1], v);
                    v = min_std(uv_sup[1], v);
                    d = self.s.d1(u, v)?;
                    if pon_c.square_distance(&d.p) < precision::square_confusion() {
                        bad = false;
                        break 'outer;
                    }
                    n = d.d1u.crossed(&d.d1v);
                    if n.square_magnitude() < precision::square_confusion() {
                        bad = false;
                        break 'outer;
                    }
                    pcps = Vec3(d.p.xyz() - pon_c.xyz());
                    ang = pcps.angle(&n)?;
                    if ang < ang_min || ang > ang_max {
                        bad = false;
                        break 'outer;
                    }
                }
            }
        }
        if bad {
            // aDU, aDV and PcPs are those of the last neighbour evaluated, as in OCCT.
            let mut af = Vector::new(1, 3);
            af[1] = pcps.dot(&dt);
            af[2] = pcps.dot(&d.d1u);
            af[3] = pcps.dot(&d.d1v);
            let ff = af.norm2();
            let mut ext = crate::gen_locate_ext_ps::GenLocateExtPS::new(self.s, self.tol2, self.tol2);
            ext.perform(&pon_c, uv[0], uv[1], false)?;
            if ext.is_done() {
                (uv[0], uv[1]) = ext.point()?.parameter();
                let mut atuv = tuv.clone();
                atuv[2] = uv[0];
                atuv[3] = uv[1];
                FunctionSet::value(f, &atuv, &mut af);
                take_err(&mut f.err)?;
                let ff1 = af.norm2();
                if ext.square_distance()? < sq && ff1 <= 1.1 * ff {
                    tuv[2] = atuv[2];
                    tuv[3] = atuv[3];
                }
            }
        }
        Ok(tuv)
    }

    fn glob_min_c_quadric<C: Curve3 + ?Sized>(&self, c: &C, nbp: usize, tuv_inf: &Vector, tuv_sup: &Vector) -> Result<Vector> {
        let (tinf, tsup) = (tuv_inf[1], tuv_sup[1]);
        let mut pool = Pool::new(nbp, 1);
        // math_Vector / x is Multiplied(1. / x).
        let min_t = tinf + (tsup - tinf) * (1.0 / BORDER_DIVISOR);
        let max_t = tsup - (tsup - tinf) * (1.0 / BORDER_DIVISOR);
        const MAX_NB_NODES: i32 = 50;
        let mut new_csample = self.tsample;
        let add = (self.usample / 2).max(3);
        new_csample += add;
        new_csample = new_csample.min(MAX_NB_NODES);
        let mut step_ct = (max_t - min_t) / new_csample as f64;
        let step_su = (tuv_sup[2] - tuv_inf[2]) / self.usample as f64;
        let step_sv = (tuv_sup[3] - tuv_inf[3]) / self.vsample as f64;
        let scale = 5.0;
        let res_cu = step_ct / c.resolution(1.0);
        let min_res = scale * min_std(res_cu, min_std(step_su / self.s.u_resolution(1.0)?, step_sv / self.s.v_resolution(1.0)?));
        if min_res > f64::EPSILON && res_cu > min_res {
            new_csample = MAX_NB_NODES.min(real_to_int(new_csample as f64 * res_cu / min_res));
            step_ct = (max_t - min_t) / new_csample as f64;
        }
        let mut func = GlobOptFuncCQuadric::new(c, tinf, tsup, self.s, tuv_inf[2], tuv_sup[2], tuv_inf[3], tuv_sup[3])?;
        let mut w = pool.worst();
        let mut x = Vector::new(1, 1);
        let mut ct = min_t;
        for _ in 0..=new_csample {
            x[1] = ct;
            let mut sq = 0.0;
            if !func.value(&x, &mut sq) {
                sq = precision::infinite();
            }
            take_err(&mut func.err)?;
            pool.offer(&mut w, &[ct], sq);
            ct += step_ct;
        }
        let (_, best) = pso_given(&mut func, &[tinf], &[tsup], &[step_ct], &mut pool, nbp, 100);
        take_err(&mut func.err)?;
        let (mut u, mut v) = func.quadric_parameters(best[0])?;
        if self.s.is_u_periodic()? && (u < tuv_inf[2] - precision::p_confusion() || u > tuv_sup[2] + precision::p_confusion()) {
            u = elclib::in_period(u, tuv_inf[2], tuv_inf[2] + 2.0 * PI);
        }
        if self.s.is_v_periodic()? && (v < tuv_inf[3] - precision::p_confusion() || v > tuv_sup[3] + precision::p_confusion()) {
            v = elclib::in_period(v, tuv_inf[3], tuv_inf[3] + 2.0 * PI);
        }
        let mut tuv = Vector::new(1, 3);
        tuv[1] = best[0];
        tuv[2] = u;
        tuv[3] = v;
        Ok(tuv)
    }

    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn nb_ext(&self) -> Result<i32> {
        if !self.done {
            return Err(Error::NotDone("Extrema_GenExtCS::NbExt"));
        }
        Ok(self.sq.len() as i32)
    }
    pub fn square_distance(&self, n: i32) -> Result<f64> {
        if n < 1 || n > self.nb_ext()? {
            return Err(Error::OutOfRange("Extrema_GenExtCS::SquareDistance"));
        }
        Ok(self.sq[n as usize - 1])
    }
    pub fn point_on_curve(&self, n: i32) -> Result<POnCurv> {
        if n < 1 || n > self.nb_ext()? {
            return Err(Error::OutOfRange("Extrema_GenExtCS::PointOnCurve"));
        }
        Ok(self.pc[n as usize - 1])
    }
    pub fn point_on_surface(&self, n: i32) -> Result<POnSurf> {
        if n < 1 || n > self.nb_ext()? {
            return Err(Error::OutOfRange("Extrema_GenExtCS::PointOnSurface"));
        }
        Ok(self.ps[n as usize - 1])
    }
}

/// RealToInt: truncation, clamped to the int range.
fn real_to_int(x: f64) -> i32 {
    if x < i32::MIN as f64 {
        i32::MIN
    } else if x > i32::MAX as f64 {
        i32::MAX
    } else {
        x as i32
    }
}

// --------------------------------------------------------------------------------- Extrema_GenLocateExtCS

/// Extrema_GenLocateExtCS: the extremum found by math_FunctionSetRoot from (T, U, V).
#[derive(Clone, Copy, Debug)]
pub struct GenLocateExtCS {
    done: bool,
    sq: f64,
    p1: POnCurv,
    p2: POnSurf,
}

impl GenLocateExtCS {
    pub fn new<C: Curve3 + ?Sized>(c: &C, s: &SurfaceAdaptor, t: f64, u: f64, v: f64, tol1: f64, tol2: f64) -> Result<Self> {
        let mut r = GenLocateExtCS { done: false, sq: f64::MAX, p1: POnCurv::default(), p2: POnSurf::default() };
        let mut f = FuncExtCS::new(c, s);
        let mut tol = Vector::new(1, 3);
        tol[1] = tol1;
        tol[2] = tol2;
        tol[3] = tol2;
        let mut start = Vector::new(1, 3);
        start[1] = t;
        start[2] = u;
        start[3] = v;
        let mut inf = Vector::new(1, 3);
        let mut sup = Vector::new(1, 3);
        inf[1] = c.first_parameter();
        inf[2] = s.first_u_parameter();
        inf[3] = s.first_v_parameter();
        sup[1] = c.last_parameter();
        sup[2] = s.last_u_parameter();
        sup[3] = s.last_v_parameter();
        let mut sr = FunctionSetRoot::with_tolerance(&f, &tol, 100);
        sr.perform_bounded(&mut f, &start, &inf, &sup, false);
        take_err(&mut f.err)?;
        if !sr.is_done() {
            return Ok(r);
        }
        if f.sq.is_empty() {
            return Err(Error::OutOfRange("Extrema_FuncExtCS::SquareDistance (no solution stored)"));
        }
        r.sq = f.sq[0];
        r.p1 = f.pc[0];
        r.p2 = f.ps[0];
        r.done = true;
        Ok(r)
    }
    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn square_distance(&self) -> Result<f64> {
        if !self.done {
            return Err(Error::NotDone("Extrema_GenLocateExtCS::SquareDistance"));
        }
        Ok(self.sq)
    }
    pub fn point_on_curve(&self) -> Result<POnCurv> {
        if !self.done {
            return Err(Error::NotDone("Extrema_GenLocateExtCS::PointOnCurve"));
        }
        Ok(self.p1)
    }
    pub fn point_on_surface(&self) -> Result<POnSurf> {
        if !self.done {
            return Err(Error::NotDone("Extrema_GenLocateExtCS::PointOnSurface"));
        }
        Ok(self.p2)
    }
}

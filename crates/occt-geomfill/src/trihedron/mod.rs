//! Port of OCCT 8.0.2 `GeomFill_TrihedronLaw`, `GeomFill_TrihedronWithGuide`,
//! `GeomFill_Fixed`, `GeomFill_ConstantBiNormal`, `GeomFill_Frenet`,
//! `GeomFill_CorrectedFrenet`, `GeomFill_Darboux`, `GeomFill_DiscreteTrihedron`,
//! `GeomFill_DraftTrihedron`, `GeomFill_GuideTrihedronAC`, `GeomFill_GuideTrihedronPlan`,
//! `GeomFill_SnglrFunc`, and `GeomFill_PlanFunc`.

pub mod corrected_frenet;
pub(crate) mod cslib;
pub mod darboux;
pub mod frenet;
pub mod guide;
pub(crate) mod inertia;
pub mod simple;

pub use corrected_frenet::CorrectedFrenet;
pub use darboux::Darboux;
pub use frenet::Frenet;
pub use guide::{GuideTrihedronAC, GuideTrihedronPlan};
pub use simple::{ConstantBiNormal, DiscreteTrihedron, DraftTrihedron, Fixed};

use occt_extrema::curve_tool::CurveTool;
use occt_geom::{BSplineCurve, BezierCurve, CurveType, GeomAdaptorCurve, Shape};
use occt_gp::precision::{parametric, REAL_SMALL};
use occt_gp::{Circ, Elips, Hypr, Lin, Parab, Pnt, Vec3, XYZ};
use occt_math::function::{Function, FunctionWithDerivative};

use crate::{Error, Result};

/// Port of `GeomFill_PipeError`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum PipeError {
    PipeOk,
    PipeNotOk,
    PlaneNotIntersectGuide,
    ImpossibleContact,
}

/// Port of `GeomFill_Trihedron`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum TrihedronKind {
    CorrectedFrenet,
    Fixed,
    Frenet,
    ConstantNormal,
    Darboux,
    GuideAC,
    GuidePlan,
    GuideACWithContact,
    GuidePlanWithContact,
    DiscreteTrihedron,
}

/// Computes `(F / |F|)'` with OCCT's exact operation order.
#[inline]
pub(crate) fn f_deriv(f: &Vec3, df: &Vec3) -> Vec3 {
    let norma = f.magnitude();
    let ns = norma * norma;
    let num = df.subtracted(&f.multiplied(f.dot(df)).divided(ns));
    num.divided(norma)
}

/// Computes `(F / |F|)''` with OCCT's exact operation order.
#[inline]
pub(crate) fn d_deriv(f: &Vec3, df: &Vec3, d2f: &Vec3) -> Vec3 {
    let norma = f.magnitude();
    let ns = norma * norma;
    let fdf = f.dot(df);
    let t1 = d2f.subtracted(&df.multiplied(2.0).multiplied(fdf).divided(ns)).divided(norma);
    let coef = (df.square_magnitude() + f.dot(d2f) - 3.0 * fdf * fdf / ns) / (ns * norma);
    t1.subtracted(&f.multiplied(coef))
}

/// `CosAngle` from `GeomFill_Frenet.cxx`.
#[inline]
pub(crate) fn cos_angle(v1: &Vec3, v2: &Vec3) -> f64 {
    let m1 = v1.magnitude();
    let m2 = v2.magnitude();
    if m1 <= REAL_SMALL || m2 <= REAL_SMALL {
        return 1.0;
    }
    let ca = v1.dot(v2) / (m1 * m2);
    ca.clamp(-1.0, 1.0)
}

/// Evaluation outputs of a trihedron law.
#[derive(Clone, Copy, Debug, Default)]
pub struct TrihedronD0 {
    pub tangent: Vec3,
    pub normal: Vec3,
    pub binormal: Vec3,
}

#[derive(Clone, Copy, Debug, Default)]
pub struct TrihedronD1 {
    pub tangent: Vec3,
    pub dtangent: Vec3,
    pub normal: Vec3,
    pub dnormal: Vec3,
    pub binormal: Vec3,
    pub dbinormal: Vec3,
}

#[derive(Clone, Copy, Debug, Default)]
pub struct TrihedronD2 {
    pub tangent: Vec3,
    pub dtangent: Vec3,
    pub d2tangent: Vec3,
    pub normal: Vec3,
    pub dnormal: Vec3,
    pub d2normal: Vec3,
    pub binormal: Vec3,
    pub dbinormal: Vec3,
    pub d2binormal: Vec3,
}

/// Trait mirroring `GeomFill_TrihedronLaw`.
pub trait TrihedronLaw {
    fn set_curve(&mut self, c: &GeomAdaptorCurve) -> Result<bool>;
    fn copy_box(&self) -> Result<Box<dyn TrihedronLaw>>;
    fn error_status(&self) -> PipeError {
        PipeError::PipeOk
    }
    fn d0(&mut self, param: f64) -> Result<Option<TrihedronD0>>;
    fn d1(&mut self, _param: f64) -> Result<Option<TrihedronD1>> {
        Err(Error::NotImplemented("GeomFill_TrihedronLaw::D1"))
    }
    fn d2(&mut self, _param: f64) -> Result<Option<TrihedronD2>> {
        Err(Error::NotImplemented("GeomFill_TrihedronLaw::D2"))
    }
    fn nb_intervals(&self, s: Shape) -> Result<i32>;
    fn intervals(&self, t: &mut [f64], s: Shape) -> Result<()>;
    fn set_interval(&mut self, first: f64, last: f64) -> Result<()>;
    fn get_interval(&self) -> (f64, f64);
    fn get_average_law(&mut self) -> Result<TrihedronD0>;
    fn is_constant(&self) -> bool {
        false
    }
    fn is_only_by_3d_curve(&self) -> bool {
        false
    }
}

// ---------------------------------------------------------------------------
// GeomFill_SnglrFunc
// ---------------------------------------------------------------------------

/// Port of `GeomFill_SnglrFunc`: `C'(u) x C''(u)` scaled by `ratio`.
#[derive(Clone)]
pub struct SnglrFunc {
    curve: GeomAdaptorCurve,
    ratio: f64,
}

impl SnglrFunc {
    pub fn new(curve: GeomAdaptorCurve) -> Self {
        Self { curve, ratio: 1.0 }
    }

    pub fn set_ratio(&mut self, ratio: f64) {
        self.ratio = ratio;
    }

    pub fn curve(&self) -> &GeomAdaptorCurve {
        &self.curve
    }

    fn mapped_shape(s: Shape) -> Shape {
        match s {
            Shape::C0 => Shape::C2,
            Shape::C1 => Shape::C3,
            Shape::C2 | Shape::C3 | Shape::CN => Shape::CN,
            _ => Shape::C0,
        }
    }

    pub fn eval_d0(&self, u: f64) -> Result<Pnt> {
        let r = self.curve.d2(u)?;
        let c = r.d1.multiplied(self.ratio).crossed(&r.d2);
        Ok(Pnt::from_xyz(c.xyz()))
    }

    pub fn eval_d1(&self, u: f64) -> Result<(Pnt, Vec3)> {
        let r = self.curve.d3(u)?;
        let dc = r.d1.multiplied(self.ratio);
        Ok((Pnt::from_xyz(dc.crossed(&r.d2).xyz()), dc.crossed(&r.d3)))
    }

    pub fn eval_d2(&self, u: f64) -> Result<(Pnt, Vec3, Vec3)> {
        let r = self.curve.d3(u)?;
        let d4 = self.curve.dn(u, 4)?;
        let p = Pnt::from_xyz(r.d1.crossed(&r.d2).multiplied(self.ratio).xyz());
        let d1 = r.d1.crossed(&r.d3).multiplied(self.ratio);
        let d2 = r.d2.crossed(&r.d3).added(&r.d1.crossed(&d4)).multiplied(self.ratio);
        Ok((p, d1, d2))
    }

    pub fn eval_d3(&self, u: f64) -> Result<(Pnt, Vec3, Vec3, Vec3)> {
        let r = self.curve.d3(u)?;
        let d4 = self.curve.dn(u, 4)?;
        let d5 = self.curve.dn(u, 5)?;
        let p = Pnt::from_xyz(r.d1.crossed(&r.d2).multiplied(self.ratio).xyz());
        let d1 = r.d1.crossed(&r.d3).multiplied(self.ratio);
        let d2 = r.d2.crossed(&r.d3).added(&r.d1.crossed(&d4)).multiplied(self.ratio);
        let d3 = r.d1.crossed(&d5).added(&r.d2.crossed(&d4).multiplied(2.0)).multiplied(self.ratio);
        Ok((p, d1, d2, d3))
    }
}

impl CurveTool for SnglrFunc {
    fn first_parameter(&self) -> f64 {
        self.curve.first_parameter()
    }
    fn last_parameter(&self) -> f64 {
        self.curve.last_parameter()
    }
    fn get_type(&self) -> CurveType {
        CurveType::OtherCurve
    }
    fn nb_intervals(&self, s: Shape) -> occt_extrema::Result<i32> {
        Ok(self.curve.nb_intervals(Self::mapped_shape(s))?)
    }
    fn intervals(&self, s: Shape) -> occt_extrema::Result<Vec<f64>> {
        Ok(self.curve.intervals(Self::mapped_shape(s))?)
    }
    fn is_periodic(&self) -> occt_extrema::Result<bool> {
        Ok(self.curve.is_periodic()?)
    }
    fn period(&self) -> occt_extrema::Result<f64> {
        Ok(self.curve.period()?)
    }
    fn resolution(&self, r3d: f64) -> f64 {
        parametric(r3d)
    }
    fn value(&self, u: f64) -> occt_extrema::Result<Pnt> {
        self.eval_d0(u).map_err(|_| occt_extrema::Error::Domain("SnglrFunc::Value"))
    }
    fn d1(&self, u: f64) -> occt_extrema::Result<(Pnt, Vec3)> {
        self.eval_d1(u).map_err(|_| occt_extrema::Error::Domain("SnglrFunc::D1"))
    }
    fn d2(&self, u: f64) -> occt_extrema::Result<(Pnt, Vec3, Vec3)> {
        self.eval_d2(u).map_err(|_| occt_extrema::Error::Domain("SnglrFunc::D2"))
    }
    fn dn(&self, u: f64, n: i32) -> occt_extrema::Result<Vec3> {
        match n {
            1 => Ok(self.d1(u)?.1),
            2 => Ok(self.d2(u)?.2),
            3 => Ok(self.eval_d3(u).map_err(|_| occt_extrema::Error::Domain("SnglrFunc::DN"))?.3),
            _ => Err(occt_extrema::Error::NotImplemented("SnglrFunc::DN > 3")),
        }
    }
    fn line(&self) -> occt_extrema::Result<Lin> {
        Err(occt_extrema::Error::Domain("SnglrFunc"))
    }
    fn circle(&self) -> occt_extrema::Result<Circ> {
        Err(occt_extrema::Error::Domain("SnglrFunc"))
    }
    fn ellipse(&self) -> occt_extrema::Result<Elips> {
        Err(occt_extrema::Error::Domain("SnglrFunc"))
    }
    fn hyperbola(&self) -> occt_extrema::Result<Hypr> {
        Err(occt_extrema::Error::Domain("SnglrFunc"))
    }
    fn parabola(&self) -> occt_extrema::Result<Parab> {
        Err(occt_extrema::Error::Domain("SnglrFunc"))
    }
    fn bezier(&self) -> occt_extrema::Result<&BezierCurve> {
        Err(occt_extrema::Error::Domain("SnglrFunc"))
    }
    fn bspline(&self) -> occt_extrema::Result<&BSplineCurve> {
        Err(occt_extrema::Error::Domain("SnglrFunc"))
    }
}

// ---------------------------------------------------------------------------
// GeomFill_PlanFunc
// ---------------------------------------------------------------------------

/// Port of `GeomFill_PlanFunc`: `V . (C(X) - P)`.
pub struct PlanFunc<'a> {
    my_pnt: XYZ,
    my_vec: XYZ,
    my_curve: &'a GeomAdaptorCurve,
}

impl<'a> PlanFunc<'a> {
    pub fn new(p: &Pnt, v: &Vec3, c: &'a GeomAdaptorCurve) -> Self {
        Self {
            my_pnt: p.xyz(),
            my_vec: v.xyz(),
            my_curve: c,
        }
    }

    pub fn dedt(&self, x: f64, dpnt: &Vec3, dvec: &Vec3) -> Result<f64> {
        let g = self.my_curve.d0(x)?;
        let mut v = XYZ::default();
        v.set_linear_form_a1_xyz2(-1.0, self.my_pnt, g.xyz());
        Ok(dvec.xyz().dot(v) - self.my_vec.dot(dpnt.xyz()))
    }
}

impl Function for PlanFunc<'_> {
    fn value(&mut self, x: f64, f: &mut f64) -> bool {
        let Ok(g) = self.my_curve.d0(x) else { return false };
        let mut v = XYZ::default();
        v.set_linear_form_a1_xyz2(-1.0, self.my_pnt, g.xyz());
        *f = self.my_vec.dot(v);
        true
    }
}

impl FunctionWithDerivative for PlanFunc<'_> {
    fn derivative(&mut self, x: f64, d: &mut f64) -> bool {
        let Ok(r) = self.my_curve.d1(x) else { return false };
        *d = self.my_vec.dot(r.d1.xyz());
        true
    }

    fn values(&mut self, x: f64, f: &mut f64, d: &mut f64) -> bool {
        let Ok(r) = self.my_curve.d1(x) else { return false };
        let mut v = XYZ::default();
        v.set_linear_form_a1_xyz2(-1.0, self.my_pnt, r.p.xyz());
        *f = self.my_vec.dot(v);
        *d = self.my_vec.dot(r.d1.xyz());
        true
    }
}

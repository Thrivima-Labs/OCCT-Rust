//! ProjLib_ProjectOnPlane (ModelingData/TKGeomBase/ProjLib/ProjLib_ProjectOnPlane.cxx), all of it: the closed
//! forms (as in occt-extrema, whose copy stops at the approximations), PerformApprox (Approx_FitAndDivide on the
//! projected curve, Bezier pieces raised to one degree and joined, knots smoothed), BuildParabolaByApex /
//! BuildHyperbolaByApex (maximum of curvature by math_BrentMinimum on LProp_CLProps3d) and BuildByApprox.

use std::sync::Arc;

use occt_brepadaptor::CurveAdaptor;
use occt_bspl::bsplclib;
use occt_extrema::proj_lib::project_on_plane::{geomlib_tool_parameter, project_pnt, project_vec};
use occt_geom::{
    BSplineCurve, Circle, Curve, CurveD1, CurveD2, CurveD3, CurveType, Ellipse, GeomAdaptorCurve, GeomCurve, HCurve,
    Hyperbola, Line, Parabola, TrimmedCurve,
};
use occt_gp::{elclib, precision, Ax1, Ax2, Ax3, Circ, Dir, Elips, Hypr, Lin, Parab, Pnt, Trsf, Trsf2d, Vec3};
use occt_math::{BrentMinimum, Function, Jacobi, Matrix};

use crate::app_cont::{cmax, cmin, AppContFunction};
use crate::compute_cline::ComputeCLine;
use crate::curve::Curve3d;
use crate::{Error, Result};

const PARABOLA_LIMIT: f64 = 20000.;
const HYPERBOLA_LIMIT: f64 = 10.;

/// OnPlane_Value
fn on_plane_value<C: Curve3d + ?Sized>(u: f64, c: &C, pl: &Ax3, d: &Dir) -> Result<Pnt> {
    let mut point = c.value(u)?;
    let po = Vec3::from_points(&point, pl.location());
    let mut alpha = po.dot(&Vec3::from_dir(pl.direction()));
    alpha /= d.dot(pl.direction());
    point.set_xyz(point.xyz() + alpha * d.xyz());
    Ok(point)
}

/// The derivative part of OnPlane_D1..D3 / OnPlane_DN.
#[inline]
fn proj_deriv(v: &Vec3, z: &Dir, d: &Dir) -> Vec3 {
    let mut alpha = v.dot(&Vec3::from_dir(z));
    alpha /= d.dot(z);
    Vec3(v.xyz() - alpha * d.xyz())
}
#[inline]
fn proj_point(point: &Pnt, pl: &Ax3, z: &Dir, d: &Dir) -> Pnt {
    let po = Vec3::from_points(point, pl.location());
    let mut alpha = po.dot(&Vec3::from_dir(z));
    alpha /= d.dot(z);
    let mut p = Pnt::default();
    p.set_xyz(point.xyz() + alpha * d.xyz());
    p
}

/// OnPlane_D1
fn on_plane_d1<C: Curve3d + ?Sized>(u: f64, c: &C, pl: &Ax3, d: &Dir) -> Result<CurveD1> {
    let z = *pl.direction();
    let r = c.deriv1(u)?;
    Ok(CurveD1 { p: proj_point(&r.p, pl, &z, d), d1: proj_deriv(&r.d1, &z, d) })
}
/// OnPlane_D2
fn on_plane_d2<C: Curve3d + ?Sized>(u: f64, c: &C, pl: &Ax3, d: &Dir) -> Result<CurveD2> {
    let z = *pl.direction();
    let r = c.deriv2(u)?;
    Ok(CurveD2 { p: proj_point(&r.p, pl, &z, d), d1: proj_deriv(&r.d1, &z, d), d2: proj_deriv(&r.d2, &z, d) })
}
/// OnPlane_D3
fn on_plane_d3<C: Curve3d + ?Sized>(u: f64, c: &C, pl: &Ax3, d: &Dir) -> Result<CurveD3> {
    let z = *pl.direction();
    let r = c.deriv3(u)?;
    Ok(CurveD3 {
        p: proj_point(&r.p, pl, &z, d),
        d1: proj_deriv(&r.d1, &z, d),
        d2: proj_deriv(&r.d2, &z, d),
        d3: proj_deriv(&r.d3, &z, d),
    })
}

/// ProjLib_OnPlane: the AppCont_Function of PerformApprox.
struct OnPlaneFunction<'a, C: Curve3d + ?Sized> {
    curve: &'a C,
    plane: Ax3,
    dir: Dir,
}

impl<C: Curve3d + ?Sized> AppContFunction for OnPlaneFunction<'_, C> {
    fn nb_pnt(&self) -> i32 {
        1
    }
    fn nb_pnt2d(&self) -> i32 {
        0
    }
    fn first_parameter(&self) -> f64 {
        self.curve.c_first()
    }
    fn last_parameter(&self) -> f64 {
        self.curve.c_last()
    }
    fn value(&self, t: f64, _p2d: &mut [occt_gp::Pnt2d], p: &mut [Pnt]) -> Result<bool> {
        p[0] = on_plane_value(t, self.curve, &self.plane, &self.dir)?;
        Ok(true)
    }
    fn d1(&self, t: f64, _v2d: &mut [occt_gp::Vec2d], v: &mut [Vec3]) -> Result<bool> {
        v[0] = on_plane_d1(t, self.curve, &self.plane, &self.dir)?.d1;
        Ok(true)
    }
}

/// What PerformApprox did, for the tests.
#[derive(Clone, Debug, Default)]
pub struct PerformApproxTrace {
    pub all_approximated: bool,
    pub nb_curves: i32,
    pub degrees: Vec<i32>,
    pub nb_lsq: i32,
}

/// PerformApprox(C, Pl, D, BSplineCurvePtr): None when Approx_FitAndDivide does not approximate everything.
pub fn perform_approx<C: Curve3d + ?Sized>(
    c: &C,
    pl: &Ax3,
    d: &Dir,
    trace: Option<&mut PerformApproxTrace>,
) -> Result<Option<BSplineCurve>> {
    let f = OnPlaneFunction { curve: c, plane: *pl, dir: *d };
    let mut deg1 = 8;
    let mut deg2 = 8;
    if c.c_type() == CurveType::Parabola {
        deg1 = 2;
        deg2 = 2;
    }
    let mut nb_segm = 100;
    if c.c_type() == CurveType::Hyperbola {
        deg1 = 14;
        deg2 = 14;
        nb_segm = 1000;
    }
    let mut fit = ComputeCLine::new(
        deg1,
        deg2,
        precision::approximation(),
        precision::p_approximation(),
        true,
        occt_approx::app_par_curves::Constraint::TangencyPoint,
        occt_approx::app_par_curves::Constraint::TangencyPoint,
    );
    fit.set_max_segments(nb_segm);
    fit.perform(&f)?;
    if let Some(t) = trace {
        t.all_approximated = fit.is_all_approximated();
        t.nb_curves = fit.nb_multi_curves();
        t.nb_lsq = fit.nb_lsq;
        t.degrees = (1..=fit.nb_multi_curves()).map(|i| fit.value(i).degree()).collect();
    }
    if !fit.is_all_approximated() {
        return Ok(None);
    }
    let nb_curves = fit.nb_multi_curves();
    let mut max_deg = 0;
    for i in 1..=nb_curves {
        max_deg = max_deg.max(fit.value(i).degree());
    }
    let nb_poles = (max_deg * nb_curves + 1) as usize;
    let mut poles = vec![Pnt::default(); nb_poles];
    let mut knots = vec![0.0; (nb_curves + 1) as usize];
    let mut compt = 1usize;
    let mut err_max = 0.0f64;
    for i in 1..=nb_curves {
        let (a, b) = fit.parameters(i);
        knots[(i - 1) as usize] = a;
        knots[i as usize] = b;
        let (e3, _) = fit.error(i);
        err_max = cmax(err_max, e3);
        let mc = fit.value(i);
        let local: Vec<Pnt> = mc.curve3(1).iter().map(|p| Pnt::new(p[0], p[1], p[2])).collect();
        if max_deg > mc.degree() {
            let mut temp = vec![Pnt::default(); (max_deg + 1) as usize];
            bsplclib::bezier_increase_degree::<Pnt, 3>(max_deg, &local, None, &mut temp, None);
            for p in temp.iter().take((max_deg + 1) as usize) {
                poles[compt - 1] = *p;
                compt += 1;
            }
        } else {
            for p in local.iter().take((max_deg + 1) as usize) {
                poles[compt - 1] = *p;
                compt += 1;
            }
        }
        compt -= 1;
    }
    let nb_knots = nb_curves + 1;
    let mut mults = vec![max_deg; nb_knots as usize];
    mults[0] = max_deg + 1;
    mults[(nb_knots - 1) as usize] = max_deg + 1;
    let mut bs = BSplineCurve::new(poles, knots, mults, max_deg, false)?;
    let m1 = max_deg - 1;
    for i in 2..nb_knots {
        if bs.multiplicity(i)? == max_deg {
            bs.remove_knot(i, m1, err_max)?;
        }
    }
    Ok(Some(bs))
}

/// LProp_CLProps3d on an Adaptor3d_Curve (the GeomLProp_CLPropsBase template with its LProp_CurveUtils).
struct CLProps3d<'a> {
    eval: &'a dyn Fn(f64, i32) -> Result<(Pnt, [Vec3; 3])>,
    u: f64,
    der_order: i32,
    cn: i32,
    lin_tol: f64,
    pnt: Pnt,
    deriv: [Vec3; 3],
    curvature: f64,
    /// 0 undecided, 1 undefined, 2 defined (LProp_Status order).
    tangent_status: i32,
    sig_order: i32,
}

impl<'a> CLProps3d<'a> {
    fn new(eval: &'a dyn Fn(f64, i32) -> Result<(Pnt, [Vec3; 3])>, n: i32, resolution: f64) -> Self {
        CLProps3d {
            eval,
            u: f64::MAX,
            der_order: n,
            cn: 4,
            lin_tol: resolution,
            pnt: Pnt::default(),
            deriv: [Vec3::default(); 3],
            curvature: 0.0,
            tangent_status: 0,
            sig_order: 0,
        }
    }
    fn evaluate(&mut self, order: i32) -> Result<()> {
        let (p, d) = (self.eval)(self.u, order)?;
        self.pnt = p;
        for k in 0..order.min(3) as usize {
            self.deriv[k] = d[k];
        }
        Ok(())
    }
    fn set_parameter(&mut self, u: f64) -> Result<()> {
        self.u = u;
        self.evaluate(self.der_order)?;
        self.tangent_status = 0;
        Ok(())
    }
    fn ensure(&mut self, req: i32) -> Result<Vec3> {
        if self.der_order < req {
            self.der_order = req;
            self.evaluate(req)?;
        }
        Ok(self.deriv[(req - 1) as usize])
    }
    fn is_tangent_defined(&mut self) -> Result<bool> {
        if self.tangent_status == 1 {
            return Ok(false);
        }
        if self.tangent_status >= 2 {
            return Ok(true);
        }
        let tol_sq = self.lin_tol * self.lin_tol;
        let mut order = 0;
        while order < 4 {
            order += 1;
            if self.cn >= order {
                let v = match order {
                    1 => self.ensure(1)?,
                    2 => self.ensure(2)?,
                    3 => self.ensure(3)?,
                    _ => {
                        self.tangent_status = 1;
                        return Ok(false);
                    }
                };
                if v.square_magnitude() > tol_sq {
                    self.sig_order = order;
                    self.tangent_status = 2;
                    return Ok(true);
                }
            } else {
                self.tangent_status = 1;
                return Ok(false);
            }
        }
        Ok(false)
    }
    fn curvature(&mut self) -> Result<f64> {
        let _ = self.is_tangent_defined()?;
        if self.sig_order > 1 {
            return Ok(f64::MAX);
        }
        let tol_sq = self.lin_tol * self.lin_tol;
        let d1 = self.deriv[0];
        let d2 = self.deriv[1];
        let dd1 = d1.square_magnitude();
        let dd2 = d2.square_magnitude();
        self.curvature = if dd2 <= tol_sq {
            0.0
        } else {
            let n = d1.cross_square_magnitude(&d2);
            let t = n / dd1 / dd2;
            if t <= tol_sq {
                0.0
            } else {
                n.sqrt() / dd1 / dd1.sqrt()
            }
        };
        Ok(self.curvature)
    }
    /// Normal(N): LProp_NotDefined (thrown) when the curvature is null or infinite.
    fn normal(&mut self) -> Result<Dir> {
        let k = self.curvature()?;
        if k == f64::MAX || k.abs() <= self.lin_tol {
            return Err(Error::Failure("CLProps::Normal(): Curvature is null or infinity"));
        }
        let d1 = self.deriv[0];
        let d2 = self.deriv[1];
        let n = d2 * d1.dot(&d1) - d1 * d1.dot(&d2);
        Ok(Dir::from_vec(n)?)
    }
}

/// ProjLib_MaxCurvature
struct MaxCurvature<'p, 'a> {
    props: &'p mut CLProps3d<'a>,
    err: Option<Error>,
}
impl Function for MaxCurvature<'_, '_> {
    fn value(&mut self, x: f64, f: &mut f64) -> bool {
        let r = self.props.set_parameter(x).and_then(|_| self.props.curvature());
        match r {
            Ok(k) => {
                *f = -k;
                true
            }
            Err(e) => {
                self.err = Some(e);
                *f = 0.0;
                true
            }
        }
    }
}

/// ProjLib_ProjectOnPlane.
#[derive(Clone, Debug)]
pub struct ProjectOnPlane {
    curve: CurveAdaptor,
    plane: Ax3,
    direction: Dir,
    keep_param: bool,
    first_par: f64,
    last_par: f64,
    tolerance: f64,
    ty: CurveType,
    result: Option<GeomAdaptorCurve>,
    result_geom: Option<HCurve>,
    is_approx: bool,
    /// The PerformApprox runs, for the tests.
    pub approx_trace: Vec<PerformApproxTrace>,
}

impl ProjectOnPlane {
    /// ProjLib_ProjectOnPlane(Pl, D) + Load(C, Tolerance, KeepParametrization).
    pub fn new<C: Curve3d + ?Sized>(plane: &Ax3, dir: &Dir, c: &C, tolerance: f64, keep_param: bool) -> Result<Self> {
        let mut p = ProjectOnPlane {
            curve: c.adaptor(),
            plane: *plane,
            direction: *dir,
            keep_param: false,
            first_par: 0.0,
            last_par: 0.0,
            tolerance: 0.0,
            ty: CurveType::OtherCurve,
            result: None,
            result_geom: None,
            is_approx: false,
            approx_trace: Vec::new(),
        };
        p.load(c, tolerance, keep_param)?;
        Ok(p)
    }
    /// ProjLib_ProjectOnPlane(Pl): along the plane's normal.
    pub fn along_normal<C: Curve3d + ?Sized>(plane: &Ax3, c: &C, tolerance: f64, keep_param: bool) -> Result<Self> {
        Self::new(plane, plane.direction(), c, tolerance, keep_param)
    }

    fn set_result(&mut self, g: Curve, bounds: Option<(f64, f64)>) -> Result<()> {
        let h: HCurve = Arc::new(g);
        self.result = Some(match bounds {
            Some((f, l)) => GeomAdaptorCurve::with_bounds(&h, f, l)?,
            None => GeomAdaptorCurve::new(&h)?,
        });
        self.result_geom = Some(h);
        Ok(())
    }
    /// `GeomAdaptor_Curve(ApproxCurve)`: Standard_NullObject when the approximation failed.
    fn set_approx_result(&mut self, bs: Option<BSplineCurve>) -> Result<()> {
        match bs {
            Some(b) => self.set_result(b.into(), None),
            None => Err(Error::NullObject("GeomAdaptor_Curve::Load: null curve (PerformApprox failed)")),
        }
    }

    fn pp(&self, p: &Pnt) -> Pnt {
        project_pnt(&self.plane, &self.direction, p)
    }
    fn pv(&self, v: &Vec3) -> Vec3 {
        project_vec(&self.plane, &self.direction, v)
    }

    fn run_approx<C2: Curve3d + ?Sized>(&mut self, c: &C2) -> Result<Option<BSplineCurve>> {
        let mut t = PerformApproxTrace::default();
        let r = perform_approx(c, &self.plane, &self.direction, Some(&mut t));
        self.approx_trace.push(t);
        r
    }

    fn load<C: Curve3d + ?Sized>(&mut self, c: &C, tolerance: f64, keep_param: bool) -> Result<()> {
        self.ty = CurveType::OtherCurve;
        self.is_approx = false;
        self.tolerance = tolerance;
        self.keep_param = keep_param;
        let ty = c.c_type();
        match ty {
            CurveType::Line => {
                let l = c.line()?;
                let xc = self.pv(&Vec3::from_dir(l.direction()));
                if xc.magnitude() < precision::confusion() {
                    self.ty = CurveType::BSplineCurve;
                    let p = self.pp(l.location());
                    let bsp = BSplineCurve::new(vec![p, p], vec![c.c_first(), c.c_last()], vec![2, 2], 1, false)?;
                    self.set_result(bsp.into(), None)?;
                } else if (xc.magnitude() - 1.0).abs() < precision::confusion() {
                    self.ty = CurveType::Line;
                    let p = self.pp(l.location());
                    self.first_par = c.c_first();
                    self.last_par = c.c_last();
                    let a_line = Lin::from_pnt_dir(p, Dir::from_vec(xc)?);
                    self.set_result(Line::from_lin(&a_line).into(), Some((c.c_first(), c.c_last())))?;
                } else {
                    self.ty = CurveType::Line;
                    let p = self.pp(l.location());
                    let a_line = Lin::from_pnt_dir(p, Dir::from_vec(xc)?);
                    let udeb = c.c_first();
                    let ufin = c.c_last();
                    let p1 = self.pp(&c.value(udeb)?);
                    let p2 = self.pp(&c.value(ufin)?);
                    let ld = Vec3::from_dir(a_line.direction());
                    self.first_par = ld.dot(&Vec3::from_points(&p, &p1));
                    self.last_par = ld.dot(&Vec3::from_points(&p, &p2));
                    if !self.keep_param {
                        let (f, la) = (self.first_par, self.last_par);
                        self.set_result(Line::from_lin(&a_line).into(), Some((f, la)))?;
                    } else {
                        self.ty = CurveType::BSplineCurve;
                        let line: Curve = Line::from_lin(&a_line).into();
                        let tc = TrimmedCurve::with_defaults(line, self.first_par, self.last_par)?;
                        let (u1, u2) = (tc.first_parameter(), tc.last_parameter());
                        let pdeb = tc.start_point()?;
                        let pfin = tc.end_point()?;
                        let mut bsp = BSplineCurve::new(vec![pdeb, pfin], vec![u1, u2], vec![2, 2], 1, false)?;
                        let mut knots = bsp.knots().to_vec();
                        bsplclib::reparametrize(c.c_first(), c.c_last(), &mut knots);
                        bsp.set_knots(&knots)?;
                        self.set_result(bsp.into(), None)?;
                    }
                }
            }
            CurveType::Circle | CurveType::Ellipse => {
                let (axis, r1, r2) = if ty == CurveType::Circle {
                    let circ = c.circle()?;
                    (*circ.position(), circ.radius(), circ.radius())
                } else {
                    let e = c.ellipse()?;
                    (*e.position(), e.major_radius(), e.minor_radius())
                };
                self.load_circle_ellipse(c, &axis, r1, r2)?;
            }
            CurveType::Parabola => {
                let parab = c.parabola()?;
                let axe_ref = *parab.position();
                let xc = self.pv(&Vec3::from_dir(axe_ref.x_direction()));
                let yc = self.pv(&Vec3::from_dir(axe_ref.y_direction()));
                let p = self.pp(axe_ref.location());
                self.is_approx = false;
                let mut geom: Option<Curve> = None;
                if (yc.magnitude() - 1.0).abs() < precision::confusion() && xc.magnitude() < precision::confusion() {
                    // OCCT then calls GetTrimmedResult(GeomParabolaPtr) with a null handle: a crash.
                    self.ty = CurveType::Line;
                    return Err(Error::NullObject(
                        "ProjLib_ProjectOnPlane: parabola projected to a line (OCCT dereferences a null handle)",
                    ));
                } else if xc.is_normal(&yc, precision::angular())? {
                    self.ty = CurveType::Parabola;
                    let f = parab.focal() / xc.magnitude();
                    let pr = Parab::new(Ax2::new(p, Dir::from_vec(xc.crossed(&yc))?, Dir::from_vec(xc)?)?, f)?;
                    geom = Some(Parabola::from_parab(&pr).into());
                } else if yc.magnitude() < precision::confusion() || yc.is_parallel(&xc, precision::angular())? {
                    self.is_approx = true;
                } else if !self.keep_param {
                    match self.build_parabola_by_apex(c)? {
                        Some(g) => geom = Some(g),
                        None => self.is_approx = true,
                    }
                } else {
                    self.is_approx = true;
                }
                if !self.is_approx {
                    self.get_trimmed_result(c, geom.expect("parabola"))?;
                } else {
                    self.build_by_approx(c, PARABOLA_LIMIT)?;
                }
            }
            CurveType::Hyperbola => {
                let hypr = c.hyperbola()?;
                let axe_ref = *hypr.position();
                let xc = self.pv(&Vec3::from_dir(axe_ref.x_direction()));
                let yc = self.pv(&Vec3::from_dir(axe_ref.y_direction()));
                let p = self.pp(axe_ref.location());
                let ar1 = hypr.major_radius();
                let ar2 = hypr.minor_radius();
                let z = *self.plane.direction();
                self.is_approx = false;
                let mut geom: Option<Curve> = None;
                if xc.magnitude() < precision::confusion() {
                    self.ty = CurveType::Hyperbola;
                    let x = Dir::from_vec(yc)?.crossed(&z)?;
                    geom = Some(Hyperbola::from_hypr(&Hypr::new(Ax2::new(p, z, x)?, 0.0, ar2 * yc.magnitude())?).into());
                } else if yc.magnitude() < precision::confusion() {
                    self.ty = CurveType::Hyperbola;
                    geom = Some(Hyperbola::from_hypr(&Hypr::new(Ax2::new(p, z, Dir::from_vec(xc)?)?, ar1 * xc.magnitude(), 0.0)?).into());
                } else if xc.is_normal(&yc, precision::angular())? {
                    self.ty = CurveType::Hyperbola;
                    let h = Hypr::new(
                        Ax2::new(p, Dir::from_vec(xc.crossed(&yc))?, Dir::from_vec(xc)?)?,
                        ar1 * xc.magnitude(),
                        ar2 * yc.magnitude(),
                    )?;
                    geom = Some(Hyperbola::from_hypr(&h).into());
                } else if yc.magnitude() < precision::confusion() || yc.is_parallel(&xc, precision::angular())? {
                    self.is_approx = true;
                } else if !self.keep_param {
                    match self.build_hyperbola_by_apex(c)? {
                        Some(g) => geom = Some(g),
                        None => self.is_approx = true,
                    }
                } else {
                    self.is_approx = true;
                }
                if !self.is_approx {
                    self.get_trimmed_result(c, geom.expect("hyperbola"))?;
                } else {
                    self.build_by_approx(c, HYPERBOLA_LIMIT)?;
                }
            }
            CurveType::BezierCurve => {
                let bz = c.bezier()?;
                let mut proj = bz.clone();
                self.keep_param = true;
                self.is_approx = false;
                self.ty = ty;
                for i in 1..=bz.nb_poles() {
                    proj.set_pole(i, self.pp(&bz.pole(i)?))?;
                }
                self.set_result(proj.into(), None)?;
            }
            CurveType::BSplineCurve => {
                let bs = c.bspline()?;
                let mut proj = bs.clone();
                self.keep_param = true;
                self.is_approx = false;
                self.ty = ty;
                for i in 1..=bs.nb_poles() {
                    proj.set_pole(i, self.pp(&bs.pole(i)?))?;
                }
                self.set_result(proj.into(), None)?;
            }
            _ => {
                self.keep_param = true;
                self.is_approx = true;
                self.ty = CurveType::BSplineCurve;
                let bs = self.run_approx(c)?;
                self.set_approx_result(bs)?;
            }
        }
        Ok(())
    }

    fn load_circle_ellipse<C: Curve3d + ?Sized>(&mut self, c: &C, axis: &Ax2, r1: f64, r2: f64) -> Result<()> {
        let x = *axis.x_direction();
        let y = *axis.y_direction();
        let vdx = self.pv(&Vec3::from_dir(&x));
        let vdy = self.pv(&Vec3::from_dir(&y));
        let tol2 = self.tolerance * self.tolerance;
        if vdx.square_magnitude() < tol2 || vdy.square_magnitude() < tol2 || vdx.cross_square_magnitude(&vdy) < tol2 {
            self.is_approx = true;
        }
        let mut is_circle = false;
        let mut is_ellipse = false;
        let mut result_curve: Option<Curve> = None;
        if !self.is_approx {
            let mut dx = Dir::from_vec(vdx)?;
            let mut dy = Dir::from_vec(vdy)?;
            let o = *axis.location();
            let p = self.pp(&o);
            let px = self.pp(&o.translated(&(r1 * Vec3::from_dir(&x))));
            let py = self.pp(&o.translated(&(r2 * Vec3::from_dir(&y))));
            let mut major = p.distance(&px);
            let mut minor = p.distance(&py);
            if self.keep_param {
                self.is_approx = !Dir::from_vec(vdx)?.is_normal(&Dir::from_vec(vdy)?, precision::angular());
            } else {
                let px_dir = self.plane.x_direction().xyz();
                let py_dir = self.plane.y_direction().xyz();
                let mut a = Matrix::new(1, 2, 1, 2);
                *a.value_mut(1, 1) = px_dir.dot(vdx.0);
                *a.value_mut(1, 2) = px_dir.dot(vdy.0);
                *a.value_mut(2, 1) = py_dir.dot(vdx.0);
                *a.value_mut(2, 2) = py_dir.dot(vdy.0);
                let mut delta2 = Matrix::with_value(1, 2, 1, 2, 0.0);
                *delta2.value_mut(1, 1) = 1.0 / (r1 * r1);
                *delta2.value_mut(2, 2) = 1.0 / (r2 * r2);
                let ainv = a.inverse()?;
                let m = ainv.transposed().multiplied_mat(&delta2).multiplied_mat(&ainv);
                let eig = Jacobi::new(&m)?;
                if eig.is_done() {
                    minor = 1.0 / eig.value(1)?.sqrt();
                    major = 1.0 / eig.value(2)?.sqrt();
                    let ev = eig.vectors()?;
                    let mut trsf_in_plane = Trsf2d::default();
                    trsf_in_plane.set_values(ev.value(1, 2), ev.value(1, 1), 0.0, ev.value(2, 2), ev.value(2, 1), 0.0)?;
                    let mut rot = Trsf::default();
                    rot.set_rotation(&Ax1::new(p, *self.plane.direction()), trsf_in_plane.rotation_part());
                    dx = self.plane.x_direction().transformed(&rot);
                    dy = self.plane.y_direction().transformed(&rot);
                } else {
                    self.is_approx = true;
                }
            }
            if !self.is_approx {
                let axe = Ax2::new(p, dx.crossed(&dy)?, dx)?;
                if (major - minor).abs() < precision::confusion() {
                    self.ty = CurveType::Circle;
                    result_curve = Some(Circle::from_circ(&Circ::new(axe, major)?).into());
                    is_circle = true;
                } else if major > minor {
                    self.ty = CurveType::Ellipse;
                    result_curve = Some(Ellipse::from_elips(&Elips::new(axe, major, minor)?).into());
                    is_ellipse = true;
                } else {
                    self.is_approx = true;
                }
            }
        }
        if self.is_approx {
            self.ty = CurveType::BSplineCurve;
            let bs = self.run_approx(c)?;
            self.set_approx_result(bs)?;
        } else if is_circle || is_ellipse {
            let g = result_curve.expect("circle or ellipse");
            self.set_result(g, None)?;
            let h = self.result_geom.clone().expect("result");
            let par_first = c.c_first();
            let par_last = c.c_last();
            let pnt_first = self.pp(&c.value(par_first)?);
            let pnt_last = self.pp(&c.value(par_last)?);
            self.first_par = geomlib_tool_parameter(&h, &pnt_first, precision::confusion())?.1;
            self.last_par = geomlib_tool_parameter(&h, &pnt_last, precision::confusion())?.1;
            let period = self.result.as_ref().expect("result").period()?;
            while self.last_par <= self.first_par {
                self.last_par += period;
            }
        }
        Ok(())
    }

    /// GetTrimmedResult(theProjCurve)
    fn get_trimmed_result<C: Curve3d + ?Sized>(&mut self, c: &C, g: Curve) -> Result<()> {
        self.first_par = g.first_parameter();
        self.last_par = g.last_parameter();
        if !precision::is_infinite(c.c_first()) {
            let p = self.pp(&c.value(c.c_first())?);
            self.first_par = self.param_on(&g, &p)?;
        }
        if !precision::is_infinite(c.c_last()) {
            let p = self.pp(&c.value(c.c_last())?);
            self.last_par = self.param_on(&g, &p)?;
        }
        let (f, l) = (self.first_par, self.last_par);
        self.set_result(g, Some((f, l)))
    }

    fn param_on(&self, g: &Curve, p: &Pnt) -> Result<f64> {
        Ok(match g {
            Curve::Line(l) => elclib::parameter_lin(&l.lin(), p),
            Curve::Parabola(pa) => elclib::parameter_parab(&pa.parab(), p),
            Curve::Hyperbola(h) => elclib::parameter_hypr(&h.hypr()?, p),
            _ => unreachable!("GetTrimmedResult on a line, parabola or hyperbola"),
        })
    }

    /// BuildParabolaByApex: None where OCCT returns false. The LProp evaluations go through the ShallowCopy with
    /// myType = OtherCurve, i.e. the OnPlane functions on the source curve.
    fn build_parabola_by_apex<C: Curve3d + ?Sized>(&mut self, c: &C) -> Result<Option<Curve>> {
        let af = c.parabola()?.focal();
        let (pl, d) = (self.plane, self.direction);
        let ev = move |u: f64, order: i32| other_curve_eval(c, &pl, &d, u, order);
        let mut props = CLProps3d::new(&ev, 2, precision::confusion());
        let mut solver = BrentMinimum::new(precision::p_confusion(), 100, 1.0e-12);
        {
            let mut mc = MaxCurvature { props: &mut props, err: None };
            solver.perform(&mut mc, -10. * af, 0., 10. * af);
            if let Some(e) = mc.err {
                return Err(e);
            }
        }
        if !solver.is_done() {
            return Ok(None);
        }
        let at = solver.location()?;
        props.set_parameter(at)?;
        let p0 = props.pnt;
        let dy = props.ensure(1)?;
        let y_dir = Dir::from_vec(dy)?;
        let curv = props.curvature()?;
        if precision::is_infinite(curv) || curv < precision::confusion() {
            return Ok(None);
        }
        let x_dir = props.normal()?;
        let x_line = Lin::from_pnt_dir(p0, x_dir);
        // Value(aT + 10 aF): myType is still OtherCurve here.
        let p1 = on_plane_value(at + 10. * af, c, &self.plane, &self.direction)?;
        let an_x = elclib::line_parameter(x_line.position(), &p1);
        let an_y = x_line.distance(&p1);
        let new_f = an_y * an_y / 4. / an_x;
        let an_n = x_dir.crossed(&y_dir)?;
        let a2 = Ax2::new(p0, an_n, x_dir)?;
        // gce_MakeParab: not done for a negative focal (also NaN passes, as in OCCT).
        if new_f < 0.0 {
            return Ok(None);
        }
        let parab = Parab::new(a2, new_f)?;
        self.ty = CurveType::Parabola;
        Ok(Some(Parabola::from_parab(&parab).into()))
    }

    /// BuildHyperbolaByApex: None where OCCT returns false.
    fn build_hyperbola_by_apex<C: Curve3d + ?Sized>(&mut self, c: &C) -> Result<Option<Curve>> {
        let (pl, d) = (self.plane, self.direction);
        let ev = move |u: f64, order: i32| other_curve_eval(c, &pl, &d, u, order);
        let mut props = CLProps3d::new(&ev, 2, precision::confusion());
        let mut solver = BrentMinimum::new(precision::p_confusion(), 100, 1.0e-12);
        {
            let mut mc = MaxCurvature { props: &mut props, err: None };
            solver.perform(&mut mc, -5., 0., 5.);
            if let Some(e) = mc.err {
                return Err(e);
            }
        }
        if !solver.is_done() {
            return Ok(None);
        }
        let at = solver.location()?;
        props.set_parameter(at)?;
        let curv = props.curvature()?;
        if precision::is_infinite(curv) || curv < precision::confusion() {
            return Ok(None);
        }
        let hypr = c.hyperbola()?;
        let axe_ref = *hypr.position();
        let p = self.pp(axe_ref.location());
        let z = *self.plane.direction();
        let p0 = props.pnt;
        // gce_MakeDir: the default gp_Dir (Z) when it fails (StdFail_NotDone is compiled out).
        let x_dir = if p.distance(&p0) <= occt_gp::gp::resolution() {
            Dir::DZ
        } else {
            Dir::from_xyz(p0.xyz() - p.xyz())?
        };
        let d1 = props.ensure(1)?;
        let y_dir = if d1.magnitude() <= occt_gp::gp::resolution() { Dir::DZ } else { Dir::from_vec(d1)? };
        let maj_rad = p.distance(&p0);
        let p1 = on_plane_value(at + 1., c, &self.plane, &self.direction)?;
        let v = Vec3::from_points(&p, &p1);
        let an_x = v.dot(&Vec3::from_dir(&x_dir));
        let an_y = v.dot(&Vec3::from_dir(&y_dir));
        let min_rad = an_y / (an_x * an_x / maj_rad / maj_rad - 1.).sqrt();
        let a2 = Ax2::new(p, z, x_dir)?;
        let h = Hypr::new(a2, maj_rad, min_rad)?;
        self.ty = CurveType::Hyperbola;
        Ok(Some(Hyperbola::from_hypr(&h).into()))
    }

    /// BuildByApprox(theLimitParameter)
    fn build_by_approx<C: Curve3d + ?Sized>(&mut self, c: &C, limit: f64) -> Result<()> {
        self.ty = CurveType::BSplineCurve;
        let bs = if precision::is_infinite(c.c_first()) || precision::is_infinite(c.c_last()) {
            let f = cmax(-limit, c.c_first());
            let l = cmin(limit, c.c_last());
            let t = c.c_trim(f, l, precision::confusion())?;
            self.run_approx(&t)?
        } else {
            self.run_approx(c)?
        };
        // anApproxCurve->FirstParameter() on a null handle: a crash in OCCT.
        let b = bs.ok_or(Error::NullObject("ProjLib_ProjectOnPlane::BuildByApprox: null approximation"))?;
        self.first_par = b.first_parameter();
        self.last_par = b.last_parameter();
        self.set_result(b.into(), None)
    }

    pub fn get_plane(&self) -> &Ax3 {
        &self.plane
    }
    pub fn get_direction(&self) -> &Dir {
        &self.direction
    }
    pub fn get_curve(&self) -> &CurveAdaptor {
        &self.curve
    }
    pub fn get_result(&self) -> Option<&GeomAdaptorCurve> {
        self.result.as_ref()
    }
    pub fn result_curve(&self) -> Option<&HCurve> {
        self.result_geom.as_ref()
    }
    pub fn is_approx(&self) -> bool {
        self.is_approx
    }
    pub fn first_parameter(&self) -> f64 {
        if self.keep_param || self.is_approx {
            self.curve.first_parameter()
        } else {
            self.first_par
        }
    }
    pub fn last_parameter(&self) -> f64 {
        if self.keep_param || self.is_approx {
            self.curve.last_parameter()
        } else {
            self.last_par
        }
    }
    pub fn get_type(&self) -> CurveType {
        self.ty
    }
    pub fn is_periodic(&self) -> Result<bool> {
        if self.is_approx {
            Ok(false)
        } else {
            Ok(self.curve.is_periodic()?)
        }
    }
    fn res(&self) -> Result<&GeomAdaptorCurve> {
        self.result.as_ref().ok_or(Error::NoSuchObject("ProjLib_ProjectOnPlane: no result"))
    }
    pub fn line(&self) -> Result<Lin> {
        if self.ty != CurveType::Line {
            return Err(Error::NoSuchObject("ProjLib_ProjectOnPlane:Line"));
        }
        Ok(self.res()?.line()?)
    }
    pub fn circle(&self) -> Result<Circ> {
        if self.ty != CurveType::Circle {
            return Err(Error::NoSuchObject("ProjLib_ProjectOnPlane:Circle"));
        }
        Ok(self.res()?.circle()?)
    }
    pub fn ellipse(&self) -> Result<Elips> {
        if self.ty != CurveType::Ellipse {
            return Err(Error::NoSuchObject("ProjLib_ProjectOnPlane:Ellipse"));
        }
        Ok(self.res()?.ellipse()?)
    }
    pub fn hyperbola(&self) -> Result<Hypr> {
        if self.ty != CurveType::Hyperbola {
            return Err(Error::NoSuchObject("ProjLib_ProjectOnPlane:Hyperbola"));
        }
        Ok(self.res()?.hyperbola()?)
    }
    pub fn parabola(&self) -> Result<Parab> {
        if self.ty != CurveType::Parabola {
            return Err(Error::NoSuchObject("ProjLib_ProjectOnPlane:Parabola"));
        }
        Ok(self.res()?.parabola()?)
    }
    pub fn bezier(&self) -> Result<HCurve> {
        if self.ty != CurveType::BezierCurve {
            return Err(Error::NoSuchObject("ProjLib_ProjectOnPlane:Bezier"));
        }
        self.result_geom.clone().ok_or(Error::NullObject("ProjLib_ProjectOnPlane:Bezier"))
    }
    pub fn bspline(&self) -> Result<HCurve> {
        if self.ty != CurveType::BSplineCurve {
            return Err(Error::NoSuchObject("ProjLib_ProjectOnPlane:BSpline"));
        }
        self.result_geom.clone().ok_or(Error::NullObject("ProjLib_ProjectOnPlane:BSpline"))
    }
}

/// The evaluator of the ShallowCopy with myType = OtherCurve (EvalD0..D3 through the OnPlane functions).
fn other_curve_eval<C: Curve3d + ?Sized>(c: &C, pl: &Ax3, d: &Dir, u: f64, order: i32) -> Result<(Pnt, [Vec3; 3])> {
    let z = Vec3::default();
    Ok(match order {
        0 => (on_plane_value(u, c, pl, d)?, [z; 3]),
        1 => {
            let r = on_plane_d1(u, c, pl, d)?;
            (r.p, [r.d1, z, z])
        }
        2 => {
            let r = on_plane_d2(u, c, pl, d)?;
            (r.p, [r.d1, r.d2, z])
        }
        _ => {
            let r = on_plane_d3(u, c, pl, d)?;
            (r.p, [r.d1, r.d2, r.d3])
        }
    })
}

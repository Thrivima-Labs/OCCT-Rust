//! ProjLib_ComputeApproxOnPolarSurface (ModelingData/TKGeomBase/ProjLib/ProjLib_ComputeApproxOnPolarSurface.cxx):
//! 2D approximation of the projection of a 3D curve onto a polar or free-form (Bezier, B-spline, offset) surface,
//! using Extrema_GenLocateExtPS / Extrema_ExtPS and Approx_FitAndDivide2d (`ComputeCLine`).

use std::f64::consts::PI;
use std::sync::Arc;

use occt_approx::app_par_curves::Constraint;
use occt_brepadaptor::{Curve2dAdaptor, CurveAdaptor, SurfaceAdaptor};
use occt_brepbuilder2::gcpnts::QuasiUniformAbscissa;
use occt_bspl::bsplclib;
use occt_extrema2::ext_ps::ExtPS;
use occt_extrema2::gen_ext_ps::{ExtAlgo, ExtFlag};
use occt_extrema2::gen_locate_ext_ps::GenLocateExtPS;
use occt_geom::geom2d::{BSplineCurve2d, Curve2d, GeomCurve2d, HCurve2d, TrimmedCurve2d};
use occt_geom::{
    Curve, CurveType, Geom2dAdaptorCurve, GeomAdaptorCurve, GeomAdaptorSurface, GeomCurve, GeomSurface, HCurve,
    HSurface, OffsetSurface, Surface, SurfaceType, TrimmedCurve,
};
use occt_gp::{elslib, precision, Dir2d, Pnt, Pnt2d, Vec2d, Vec3};

use crate::app_cont::{cmax, AppContFunction};
use crate::compute_cline::ComputeCLine;
use crate::{Error, Result};

/// The data struct `aFuncStruct` of ProjLib_ComputeApproxOnPolarSurface.cxx.
struct FuncStruct<'a> {
    surf: &'a SurfaceAdaptor,
    curve: &'a CurveAdaptor,
    init_curve2d: &'a Curve2dAdaptor,
    sq_proj_ort_tol: f64,
    tol_u: f64,
    tol_v: f64,
    period: [f64; 2],
}

/// Untrimmed Geom_Surface bounds corresponding to `GeomAdaptor::MakeSurface(*theSurf, false)->Bounds(...)`.
fn untrimmed_bounds(s: &SurfaceAdaptor) -> Result<(f64, f64, f64, f64)> {
    match s {
        SurfaceAdaptor::Geom(g) => {
            let hs = g.surface().ok_or(Error::NullObject("GeomAdaptor::MakeSurface: null surface"))?;
            Ok(hs.bounds())
        }
        SurfaceAdaptor::Transformed(t) => {
            if let Some(hs) = t.geom_surface_transformed()? {
                Ok(hs.bounds())
            } else {
                let hs = t.surface().surface().ok_or(Error::NullObject("GeomAdaptor::MakeSurface: null surface"))?;
                Ok(hs.bounds())
            }
        }
        SurfaceAdaptor::Extrusion(_) => Ok((s.first_u_parameter(), s.last_u_parameter(), -precision::infinite(), precision::infinite())),
        SurfaceAdaptor::Revolution(_) => Ok((0.0, 2.0 * PI, s.first_v_parameter(), s.last_v_parameter())),
    }
}

/// Rebuilds an HSurface for `SurfLittle` (used by `Function_Value` for non-analytic surfaces).
fn make_surface_for_little(s: &SurfaceAdaptor) -> Result<HSurface> {
    match s.get_type()? {
        SurfaceType::BSplineSurface => Ok(Arc::new(Surface::BSpline(s.bspline()?.clone()))),
        SurfaceType::BezierSurface => Ok(Arc::new(Surface::Bezier(s.bezier()?.clone()))),
        SurfaceType::OffsetSurface => match s {
            SurfaceAdaptor::Geom(g) => {
                let hs = g.surface().ok_or(Error::NullObject("GeomAdaptor::MakeSurface: null surface"))?;
                Ok(hs.clone())
            }
            SurfaceAdaptor::Transformed(t) => {
                if let Some(hs) = t.geom_surface_transformed()? {
                    Ok(hs.clone())
                } else {
                    let basis = s.basis_surface()?;
                    let base_h = make_surface_for_little(&basis)?;
                    Ok(Arc::new(Surface::Offset(OffsetSurface::new(base_h, s.offset_value()?, true)?)))
                }
            }
            _ => {
                let basis = s.basis_surface()?;
                let base_h = make_surface_for_little(&basis)?;
                Ok(Arc::new(Surface::Offset(OffsetSurface::new(base_h, s.offset_value()?, true)?)))
            }
        },
        _ => Err(Error::NoSuchObject(
            "ProjLib_ComputeApproxOnPolarSurface::ProjectUsingInitialCurve2d() - unknown surface type",
        )),
    }
}

/// computePeriodicity
pub(crate) fn compute_periodicity(s: &SurfaceAdaptor) -> Result<(f64, f64)> {
    let mut u_period = 0.0;
    let mut v_period = 0.0;
    let (base_u1, base_u2, base_v1, base_v2) = untrimmed_bounds(s)?;

    if s.is_u_periodic()? {
        u_period = s.u_period()?;
    } else if s.is_u_closed()? {
        u_period = s.last_u_parameter() - s.first_u_parameter();
    }
    if u_period.abs() > precision::p_confusion() {
        let trim_f = s.first_u_parameter();
        let trim_l = s.last_u_parameter();
        if (base_u1 - trim_f).abs() + (base_u2 - trim_l).abs() > precision::p_confusion() {
            u_period = 0.0;
        }
    }

    if s.is_v_periodic()? {
        v_period = s.v_period()?;
    } else if s.is_v_closed()? {
        v_period = s.last_v_parameter() - s.first_v_parameter();
    }
    if v_period.abs() > precision::p_confusion() {
        let trim_f = s.first_v_parameter();
        let trim_l = s.last_v_parameter();
        if (base_v1 - trim_f).abs() + (base_v2 - trim_l).abs() > precision::p_confusion() {
            v_period = 0.0;
        }
    }

    Ok((u_period, v_period))
}

/// anOrthogSqValue
fn orthog_sq_value(base_pnt: &Pnt, surf: &SurfaceAdaptor, u: f64, v: f64) -> Result<f64> {
    let d = surf.d1(u, v)?;
    let base_vec = Vec3::from_points(base_pnt, &d.p);
    let mut su = d.d1u;
    let mut sv = d.d1v;
    if su.square_magnitude() > precision::square_confusion() {
        su = su.normalized()?;
    }
    if sv.square_magnitude() > precision::square_confusion() {
        sv = sv.normalized()?;
    }
    let first_part = su.dot(&base_vec);
    let second_part = sv.dot(&base_vec);
    Ok(first_part * first_part + second_part * second_part)
}

/// Function_Value
fn function_value(the_u: f64, data: &FuncStruct<'_>) -> Result<Pnt2d> {
    let mut p2d = data.init_curve2d.value(the_u)?;
    let p = data.curve.value(the_u)?;
    let surf_pnt = data.surf.value(p2d.x(), p2d.y())?;
    let surf_pnt_dist = surf_pnt.square_distance(&p);

    let uinf = data.surf.first_u_parameter();
    let usup = data.surf.last_u_parameter();
    let vinf = data.surf.first_v_parameter();
    let vsup = data.surf.last_v_parameter();

    // Check case when curve is close to co-parametrized isoline on surf.
    if (p2d.x() - uinf).abs() < precision::p_confusion() || (p2d.x() - usup).abs() < precision::p_confusion() {
        let a_pnt = data.surf.d0(p2d.x(), the_u)?;
        if a_pnt.square_distance(&p) < surf_pnt_dist {
            p2d.set_y(the_u);
        }
    }
    if (p2d.y() - vinf).abs() < precision::p_confusion() || (p2d.y() - vsup).abs() < precision::p_confusion() {
        let a_pnt = data.surf.d0(the_u, p2d.y())?;
        if a_pnt.square_distance(&p) < surf_pnt_dist {
            p2d.set_x(the_u);
        }
    }

    let mut decal_u = 0i32;
    let mut decal_v = 0i32;
    let mut u0 = p2d.x();
    let mut v0 = p2d.y();

    let stype = data.surf.get_type()?;
    if stype != SurfaceType::BSplineSurface && stype != SurfaceType::BezierSurface && stype != SurfaceType::OffsetSurface
    {
        let (mut s, mut t);
        match stype {
            SurfaceType::Cylinder => {
                let cyl = data.surf.cylinder()?;
                (s, t) = elslib::cylinder_parameters(cyl.position(), cyl.radius(), &p);
                if u0 < uinf {
                    decal_u = -(((uinf - u0) / (2.0 * PI)) as i32) - 1;
                }
                if u0 > usup {
                    decal_u = ((u0 - usup) / (2.0 * PI)) as i32 + 1;
                }
                s += decal_u as f64 * 2.0 * PI;
            }
            SurfaceType::Cone => {
                let cone = data.surf.cone()?;
                (s, t) = elslib::cone_parameters(cone.position(), cone.ref_radius(), cone.semi_angle(), &p);
                if u0 < uinf {
                    decal_u = -(((uinf - u0) / (2.0 * PI)) as i32) - 1;
                }
                if u0 > usup {
                    decal_u = ((u0 - usup) / (2.0 * PI)) as i32 + 1;
                }
                s += decal_u as f64 * 2.0 * PI;
            }
            SurfaceType::Sphere => {
                let sph = data.surf.sphere()?;
                (s, t) = elslib::sphere_parameters(sph.position(), sph.radius(), &p);
                if u0 < uinf {
                    decal_u = -(((uinf - u0) / (2.0 * PI)) as i32) - 1;
                }
                if u0 > usup {
                    decal_u = ((u0 - usup) / (2.0 * PI)) as i32 + 1;
                }
                s += decal_u as f64 * 2.0 * PI;
                if v0 < vinf {
                    decal_v = -(((vinf - v0) / (2.0 * PI)) as i32) - 1;
                }
                if v0 > (vsup + (vsup - vinf)) {
                    decal_v = ((v0 - vsup + (vsup - vinf)) / (2.0 * PI)) as i32 + 1;
                }
                t += decal_v as f64 * 2.0 * PI;
                if 0.4 * PI < (u0 - s).abs() && (u0 - s).abs() < 1.6 * PI {
                    t = PI - t;
                    if u0 < s {
                        s -= PI;
                    } else {
                        s += PI;
                    }
                }
            }
            SurfaceType::Torus => {
                let tor = data.surf.torus()?;
                (s, t) = elslib::torus_parameters(tor.position(), tor.major_radius(), tor.minor_radius(), &p);
                if u0 < uinf {
                    decal_u = -(((uinf - u0) / (2.0 * PI)) as i32) - 1;
                }
                if u0 > usup {
                    decal_u = ((u0 - usup) / (2.0 * PI)) as i32 + 1;
                }
                if v0 < vinf {
                    decal_v = -(((vinf - v0) / (2.0 * PI)) as i32) - 1;
                }
                if v0 > vsup {
                    decal_v = ((v0 - vsup) / (2.0 * PI)) as i32 + 1;
                }
                s += decal_u as f64 * 2.0 * PI;
                t += decal_v as f64 * 2.0 * PI;
            }
            _ => return Err(Error::NoSuchObject("ProjLib_ComputeApproxOnPolarSurface::Value")),
        }
        return Ok(Pnt2d::new(s, t));
    }

    // Non-analytical case.
    let uperiod = data.period[0];
    let vperiod = data.period[1];

    if u0 < uinf {
        if uperiod == 0.0 {
            u0 = uinf;
        } else {
            decal_u = ((uinf - u0) / uperiod) as i32 + 1;
            u0 += decal_u as f64 * uperiod;
        }
    }
    if u0 > usup {
        if uperiod == 0.0 {
            u0 = usup;
        } else {
            decal_u = -(((u0 - usup) / uperiod) as i32 + 1);
            u0 += decal_u as f64 * uperiod;
        }
    }
    if v0 < vinf {
        if vperiod == 0.0 {
            v0 = vinf;
        } else {
            decal_v = ((vinf - v0) / vperiod) as i32 + 1;
            v0 += decal_v as f64 * vperiod;
        }
    }
    if v0 > vsup {
        if vperiod == 0.0 {
            v0 = vsup;
        } else {
            decal_v = -(((v0 - vsup) / vperiod) as i32) - 1;
            v0 += decal_v as f64 * vperiod;
        }
    }

    // Reduce surface around (u0, v0).
    let u_little = (usup - uinf) / 10.0;
    let v_little = (vsup - vinf) / 10.0;
    let u_inf_li = if (u0 - uinf) > u_little { u0 - u_little } else { uinf };
    let v_inf_li = if (v0 - vinf) > v_little { v0 - v_little } else { vinf };
    let u_sup_li = if (usup - u0) > u_little { u0 + u_little } else { usup };
    let v_sup_li = if (vsup - v0) > v_little { v0 + v_little } else { vsup };

    let hsurf = make_surface_for_little(data.surf)?;
    let surf_little = SurfaceAdaptor::Geom(GeomAdaptorSurface::with_bounds(
        &hsurf, u_inf_li, u_sup_li, v_inf_li, v_sup_li, 0.0, 0.0,
    )?);

    // Simple local search starting at (u0, v0).
    let mut locext = GenLocateExtPS::new(&surf_little, data.tol_u, data.tol_v);
    locext.perform(&p, u0, v0, false)?;
    if locext.is_done() {
        let (u, v) = locext.point()?.parameter();
        let dist2_min = orthog_sq_value(&p, data.surf, u, v)?;
        if dist2_min < data.sq_proj_ort_tol && locext.square_distance()? < surf_pnt_dist + precision::square_confusion()
        {
            return Ok(Pnt2d::new(u - decal_u as f64 * uperiod, v - decal_v as f64 * vperiod));
        }
    }

    // Whole param space search.
    let ext = ExtPS::new(&p, &surf_little, data.tol_u, data.tol_v, ExtFlag::Min, ExtAlgo::Grad)?;
    if ext.is_done() && ext.nb_ext()? >= 1 {
        let mut dist2_min = ext.square_distance(1)?;
        let mut good_value = 1i32;
        for i in 2..=ext.nb_ext()? {
            let sd = ext.square_distance(i)?;
            if dist2_min > sd {
                dist2_min = sd;
                good_value = i;
            }
        }
        let (u, v) = ext.point(good_value)?.parameter();
        let dist2_orth = orthog_sq_value(&p, data.surf, u, v)?;
        if dist2_orth < data.sq_proj_ort_tol
            && ext.square_distance(good_value)? < surf_pnt_dist + precision::square_confusion()
        {
            return Ok(Pnt2d::new(u - decal_u as f64 * uperiod, v - decal_v as f64 * vperiod));
        }
    }

    Ok(p2d)
}

/// ProjLib_PolarFunction.
struct PolarFunction<'a> {
    data: FuncStruct<'a>,
}

impl<'a> PolarFunction<'a> {
    fn new(
        c: &'a CurveAdaptor,
        surf: &'a SurfaceAdaptor,
        init_curve2d: &'a Curve2dAdaptor,
        tol3d: f64,
    ) -> Result<Self> {
        let (up, vp) = compute_periodicity(surf)?;
        let data = FuncStruct {
            surf,
            curve: c,
            init_curve2d,
            sq_proj_ort_tol: 10000.0 * tol3d * tol3d,
            tol_u: surf.u_resolution(tol3d)?,
            tol_v: surf.v_resolution(tol3d)?,
            period: [up, vp],
        };
        Ok(PolarFunction { data })
    }
}

impl AppContFunction for PolarFunction<'_> {
    fn nb_pnt(&self) -> i32 {
        0
    }
    fn nb_pnt2d(&self) -> i32 {
        1
    }
    fn first_parameter(&self) -> f64 {
        self.data.curve.first_parameter()
    }
    fn last_parameter(&self) -> f64 {
        self.data.curve.last_parameter()
    }
    fn value(&self, t: f64, p2d: &mut [Pnt2d], _p: &mut [Pnt]) -> Result<bool> {
        p2d[0] = function_value(t, &self.data)?;
        Ok(true)
    }
    fn d1(&self, _t: f64, _v2d: &mut [Vec2d], _v: &mut [Vec3]) -> Result<bool> {
        Ok(false)
    }
}

/// Concat (ProjLib_ComputeApproxOnPolarSurface.cxx).
fn concat_bspline2d(
    c1: &mut BSplineCurve2d,
    c2: &mut BSplineCurve2d,
    u_jump: f64,
    v_jump: f64,
) -> Result<BSplineCurve2d> {
    let deg1 = c1.degree();
    let deg2 = c2.degree();
    let deg = if deg1 < deg2 {
        c1.increase_degree(deg2)?;
        deg2
    } else if deg2 < deg1 {
        c2.increase_degree(deg1)?;
        deg1
    } else {
        deg1
    };

    let np1 = c1.nb_poles() as usize;
    let nk1 = c1.nb_knots() as usize;
    let np2 = c2.nb_poles() as usize;
    let nk2 = c2.nb_knots() as usize;
    let nk = nk1 + nk2 - 1;
    let np = np1 + np2 - 1;

    let mut knots = Vec::with_capacity(nk);
    let mut mults = Vec::with_capacity(nk);
    for i in 1..=nk1 {
        knots.push(c1.knot(i as i32)?);
        mults.push(c1.multiplicity(i as i32)?);
    }
    mults[nk1 - 1] = deg;
    for i in 2..=nk2 {
        knots.push(c2.knot(i as i32)?);
        mults.push(c2.multiplicity(i as i32)?);
    }

    let mut poles = Vec::with_capacity(np);
    for i in 1..=np1 {
        poles.push(c1.pole(i as i32)?);
    }
    for i in 2..=np2 {
        let p = c2.pole(i as i32)?;
        poles.push(Pnt2d::new(p.x() + u_jump, p.y() + v_jump));
    }

    Ok(BSplineCurve2d::new(poles, knots, mults, deg, false)?)
}

/// Converts a Curve2dAdaptor's underlying analytic/spline curve to HCurve2d (as in `Perform` lines 789-822).
fn geom2d_from_adaptor(c: &Curve2dAdaptor) -> Result<Option<HCurve2d>> {
    use occt_geom::geom2d::{Circle2d, Ellipse2d, Hyperbola2d, Line2d, Parabola2d};
    Ok(Some(match c.get_type() {
        CurveType::Line => Arc::new(Curve2d::Line(Line2d::from_lin2d(&c.line()?))),
        CurveType::Circle => Arc::new(Curve2d::Circle(Circle2d::from_circ2d(&c.circle()?))),
        CurveType::Ellipse => Arc::new(Curve2d::Ellipse(Ellipse2d::from_elips2d(&c.ellipse()?))),
        CurveType::Hyperbola => Arc::new(Curve2d::Hyperbola(Hyperbola2d::from_hypr2d(&c.hyperbola()?))),
        CurveType::Parabola => Arc::new(Curve2d::Parabola(Parabola2d::from_parab2d(&c.parabola()?))),
        CurveType::BezierCurve => Arc::new(Curve2d::Bezier(c.bezier()?.clone())),
        CurveType::BSplineCurve => Arc::new(Curve2d::BSpline(c.bspline()?.clone())),
        _ => return Ok(None),
    }))
}

/// ProjLib_ComputeApproxOnPolarSurface.
#[derive(Clone, Debug)]
pub struct ComputeApproxOnPolarSurface {
    proj_is_done: bool,
    tolerance: f64,
    bspline: Option<BSplineCurve2d>,
    second_curve: Option<HCurve2d>,
    tol_reached: f64,
    deg_min: i32,
    deg_max: i32,
    max_segments: i32,
    max_dist: f64,
    bnd_pnt: Constraint,
    dist: f64,
}

impl Default for ComputeApproxOnPolarSurface {
    fn default() -> Self {
        ComputeApproxOnPolarSurface {
            proj_is_done: false,
            tolerance: precision::approximation(),
            bspline: None,
            second_curve: None,
            tol_reached: -1.0,
            deg_min: -1,
            deg_max: -1,
            max_segments: -1,
            max_dist: -1.0,
            bnd_pnt: Constraint::TangencyPoint,
            dist: 0.0,
        }
    }
}

impl ComputeApproxOnPolarSurface {
    /// ProjLib_ComputeApproxOnPolarSurface(C, S, Tol = 1e-4)
    pub fn new(c: &CurveAdaptor, s: &SurfaceAdaptor, tol: f64) -> Result<Self> {
        let mut p = Self { tolerance: tol, ..Default::default() };
        p.bspline = p.perform_with_init(None, c, s)?;
        Ok(p)
    }

    /// ProjLib_ComputeApproxOnPolarSurface(InitCurve2d, C, S, Tol)
    pub fn with_init(
        init_curve2d: &Curve2dAdaptor,
        c: &CurveAdaptor,
        s: &SurfaceAdaptor,
        tol: f64,
    ) -> Result<Self> {
        let mut p = Self { tolerance: tol, ..Default::default() };
        p.bspline = p.perform_with_init(Some(init_curve2d), c, s)?;
        Ok(p)
    }

    /// ProjLib_ComputeApproxOnPolarSurface(InitCurve2d, InitCurve2dBis, C, S, Tol)
    pub fn with_two_inits(
        init_curve2d: &Curve2dAdaptor,
        init_curve2d_bis: &Curve2dAdaptor,
        c: &CurveAdaptor,
        s: &SurfaceAdaptor,
        tol: f64,
    ) -> Result<Self> {
        let mut p = Self { tolerance: tol, ..Default::default() };
        let bsc = p.perform_with_init(Some(init_curve2d), c, s)?;
        if p.proj_is_done {
            let bsc = bsc.ok_or(Error::NullObject("ProjLib_ComputeApproxOnPolarSurface: null result"))?;
            let p2d_proj = bsc.start_point();
            let p2d = init_curve2d.value(init_curve2d.first_parameter())?;
            let p2d_bis = init_curve2d_bis.value(init_curve2d_bis.first_parameter())?;
            let dist = p2d_proj.distance(&p2d);
            let dist_bis = p2d_proj.distance(&p2d_bis);
            if dist < dist_bis {
                let mut tr = bsc.clone();
                tr.translate(&Vec2d::from_points(&p2d, &p2d_bis))?;
                p.bspline = Some(bsc);
                p.second_curve = Some(Arc::new(Curve2d::BSpline(tr)));
            } else {
                let mut tr = bsc.clone();
                tr.translate(&Vec2d::from_points(&p2d_bis, &p2d))?;
                p.second_curve = Some(Arc::new(Curve2d::BSpline(bsc)));
                p.bspline = Some(tr);
            }
        }
        Ok(p)
    }

    pub fn set_tolerance(&mut self, t: f64) {
        self.tolerance = t;
    }
    pub fn set_degree(&mut self, deg_min: i32, deg_max: i32) {
        self.deg_min = deg_min;
        self.deg_max = deg_max;
    }
    pub fn set_max_segments(&mut self, n: i32) {
        self.max_segments = n;
    }
    pub fn set_bnd_pnt(&mut self, c: Constraint) {
        self.bnd_pnt = c;
    }
    pub fn set_max_dist(&mut self, d: f64) {
        self.max_dist = d;
    }
    pub fn is_done(&self) -> bool {
        self.proj_is_done
    }
    #[allow(clippy::misnamed_getters)]
    pub fn tolerance(&self) -> f64 {
        self.tol_reached
    }
    pub fn bspline(&self) -> Option<&BSplineCurve2d> {
        self.bspline.as_ref()
    }
    pub fn curve2d(&self) -> Result<Option<&HCurve2d>> {
        if !self.proj_is_done {
            return Err(Error::NoSuchObject("ProjLib_ComputeApproxOnPolarSurface:2ndCurve2d"));
        }
        Ok(self.second_curve.as_ref())
    }

    /// Perform(C, S)
    pub fn perform(&mut self, c: &CurveAdaptor, s: &SurfaceAdaptor) -> Result<()> {
        self.bspline = self.perform_with_init(None, c, s)?;
        Ok(())
    }

    /// Perform(InitCurve2d, C, S)
    pub fn perform_with_init(
        &mut self,
        initial_curve2d: Option<&Curve2dAdaptor>,
        curve: &CurveAdaptor,
        s: &SurfaceAdaptor,
    ) -> Result<Option<BSplineCurve2d>> {
        let tol3d = self.tolerance;
        let param_tol = precision::p_approximation();

        let type_curve = curve.get_type();
        if type_curve == CurveType::BSplineCurve {
            let bsc: HCurve = Arc::new(Curve::BSpline(curve.bspline()?));
            let nb_inter = curve.nb_intervals(occt_geom::Shape::C1)?;
            if nb_inter > 1 {
                let inter = curve.intervals(occt_geom::Shape::C1)?;
                let mut list: Vec<BSplineCurve2d> = Vec::new();
                let first_inter = inter[0];
                let second_inter = inter[1];
                let gtc: HCurve = Arc::new(Curve::Trimmed(TrimmedCurve::new(bsc.clone(), first_inter, second_inter, true, true)?));
                let mut ahc = CurveAdaptor::Geom(GeomAdaptorCurve::new(&gtc)?);

                let mut c2d_is_to_compute = initial_curve2d.is_none();
                let mut g2dc: Option<HCurve2d> = None;

                if let Some(init2d) = initial_curve2d {
                    let nb_inter2d = init2d.nb_intervals(occt_geom::Shape::C1)?;
                    let inter2d = init2d.intervals(occt_geom::Shape::C1)?;
                    let mut j = 0usize;
                    for i in 0..nb_inter as usize {
                        if (inter[i] - inter2d[j]).abs() < param_tol {
                            if j >= nb_inter2d as usize {
                                break;
                            }
                            j += 1;
                        }
                    }
                    if j != nb_inter2d as usize {
                        c2d_is_to_compute = true;
                    }
                }

                let ahc2d: Option<Curve2dAdaptor> = if c2d_is_to_compute {
                    self.build_initial_curve2d(&ahc, s)?
                } else {
                    let init2d = initial_curve2d.unwrap();
                    g2dc = geom2d_from_adaptor(init2d)?;
                    let g2dc_ref = g2dc.as_ref().ok_or(Error::NullObject("ProjLib_ComputeApproxOnPolarSurface: null init curve"))?;
                    let fp2d = g2dc_ref.value(first_inter)?;
                    let lp2d = g2dc_ref.value(second_inter)?;
                    let fps = s.d0(fp2d.x(), fp2d.y())?;
                    let lps = s.d0(lp2d.x(), lp2d.y())?;
                    let fpc = curve.d0(first_inter)?;
                    let lpc = curve.d0(second_inter)?;
                    if fps.is_equal(&fpc, tol3d) && lps.is_equal(&lpc, tol3d) {
                        let g2dtc: HCurve2d = Arc::new(Curve2d::Trimmed(TrimmedCurve2d::new(
                            g2dc_ref.clone(),
                            first_inter,
                            second_inter,
                            true,
                            true,
                        )?));
                        self.proj_is_done = true;
                        Some(Curve2dAdaptor::Geom(Geom2dAdaptorCurve::new(&g2dtc)?))
                    } else {
                        c2d_is_to_compute = true;
                        self.build_initial_curve2d(&ahc, s)?
                    }
                };

                if !self.proj_is_done {
                    return Ok(None);
                }
                let Some(ahc2d) = ahc2d else { return Ok(None) };
                let Some(bsc2d) = self.project_using_initial_curve2d(&ahc, s, &ahc2d)? else {
                    return Ok(None);
                };
                list.push(bsc2d);

                for i in 1..nb_inter as usize {
                    let i_inter = inter[i];
                    let ip1_inter = inter[i + 1];
                    let gtc_i: HCurve =
                        Arc::new(Curve::Trimmed(TrimmedCurve::new(bsc.clone(), i_inter, ip1_inter, true, true)?));
                    ahc = CurveAdaptor::Geom(GeomAdaptorCurve::new(&gtc_i)?);

                    let ahc2d_i = if c2d_is_to_compute {
                        self.build_initial_curve2d(&ahc, s)?
                    } else {
                        let g2dc_ref = g2dc.as_ref().unwrap();
                        let fp2d = g2dc_ref.value(i_inter)?;
                        let lp2d = g2dc_ref.value(ip1_inter)?;
                        let fps = s.d0(fp2d.x(), fp2d.y())?;
                        let lps = s.d0(lp2d.x(), lp2d.y())?;
                        let fpc = curve.d0(i_inter)?;
                        let lpc = curve.d0(ip1_inter)?;
                        if fps.is_equal(&fpc, tol3d) && lps.is_equal(&lpc, tol3d) {
                            let g2dtc: HCurve2d = Arc::new(Curve2d::Trimmed(TrimmedCurve2d::new(
                                g2dc_ref.clone(),
                                i_inter,
                                ip1_inter,
                                true,
                                true,
                            )?));
                            self.proj_is_done = true;
                            Some(Curve2dAdaptor::Geom(Geom2dAdaptorCurve::new(&g2dtc)?))
                        } else {
                            self.build_initial_curve2d(&ahc, s)?
                        }
                    };
                    if !self.proj_is_done {
                        return Ok(None);
                    }
                    let Some(ahc2d_i) = ahc2d_i else { return Ok(None) };
                    let Some(bsc2d_i) = self.project_using_initial_curve2d(&ahc, s, &ahc2d_i)? else {
                        return Ok(None);
                    };
                    list.push(bsc2d_i);
                }

                let (u_period, v_period) = compute_periodicity(s)?;
                let mut cur_bs = list.remove(0);
                for mut bs in list {
                    let c1_end = cur_bs.pole(cur_bs.nb_poles())?;
                    let c2_beg = bs.pole(1)?;
                    let mut u_jump = 0.0;
                    let mut v_jump = 0.0;
                    if u_period > 0.0 && (c1_end.x() - c2_beg.x()).abs() > u_period / 2.01 {
                        let m = if c2_beg.x() < c1_end.x() { 1.0 } else { -1.0 };
                        u_jump = u_period * m;
                    }
                    if v_period != 0.0 && (c1_end.y() - c2_beg.y()).abs() > v_period / 2.01 {
                        let m = if c2_beg.y() < c1_end.y() { 1.0 } else { -1.0 };
                        v_jump = v_period * m;
                    }
                    cur_bs = concat_bspline2d(&mut cur_bs, &mut bs, u_jump, v_jump)?;
                }
                return Ok(Some(cur_bs));
            }
        }

        let owned_init;
        let ahc2d = match initial_curve2d {
            None => {
                let built = self.build_initial_curve2d(curve, s)?;
                if !self.proj_is_done {
                    return Ok(None);
                }
                let Some(b) = built else { return Ok(None) };
                owned_init = b;
                &owned_init
            }
            Some(init) => init,
        };
        self.project_using_initial_curve2d(curve, s, ahc2d)
    }

    /// BuildInitialCurve2d
    pub fn build_initial_curve2d(
        &mut self,
        curve: &CurveAdaptor,
        surf: &SurfaceAdaptor,
    ) -> Result<Option<Curve2dAdaptor>> {
        self.proj_is_done = false;
        let tol3d = self.tolerance;
        let mut tol_u = surf.u_resolution(tol3d)?;
        let mut tol_v = surf.v_resolution(tol3d)?;
        let dist_tol3d = if self.max_dist > 0.0 { self.max_dist } else { 100.0 * tol3d };
        let dist_tol3d2 = dist_tol3d * dist_tol3d;
        let (uperiod, vperiod) = compute_periodicity(surf)?;

        let nb_of_pnts_req = 61i32;
        let qua = QuasiUniformAbscissa::new(curve, nb_of_pnts_req, curve.first_parameter(), curve.last_parameter())?;
        let nb_of_pnts = qua.nb_points()? as usize;
        let mut pts = Vec::with_capacity(nb_of_pnts);
        let mut param = Vec::with_capacity(nb_of_pnts);
        for i in 1..=nb_of_pnts {
            let t = qua.parameter(i as i32)?;
            param.push(t);
            pts.push(curve.value(t)?);
        }

        let mut pts2d = vec![Pnt2d::default(); nb_of_pnts];
        let mut mult = vec![1i32; nb_of_pnts];
        if nb_of_pnts >= 1 {
            mult[0] = 2;
            mult[nb_of_pnts - 1] = 2;
        }

        let uinf = surf.first_u_parameter();
        let usup = surf.last_u_parameter();
        let vinf = surf.first_v_parameter();
        let vsup = surf.last_v_parameter();
        let stype = surf.get_type()?;

        if stype != SurfaceType::BSplineSurface
            && stype != SurfaceType::BezierSurface
            && stype != SurfaceType::OffsetSurface
        {
            match stype {
                SurfaceType::Cylinder => {
                    let cyl = surf.cylinder()?;
                    let mut usens = 0i32;
                    let (mut s, mut t) = elslib::cylinder_parameters(cyl.position(), cyl.radius(), &pts[0]);
                    pts2d[0] = Pnt2d::new(s, t);
                    for i in 1..nb_of_pnts {
                        let sloc = s;
                        (s, t) = elslib::cylinder_parameters(cyl.position(), cyl.radius(), &pts[i]);
                        if (sloc - s).abs() > PI {
                            if sloc > s {
                                usens += 1;
                            } else {
                                usens -= 1;
                            }
                        }
                        pts2d[i] = Pnt2d::new(s + usens as f64 * 2.0 * PI, t);
                    }
                    self.proj_is_done = true;
                }
                SurfaceType::Cone => {
                    let cone = surf.cone()?;
                    let mut usens = 0i32;
                    let (mut s, mut t) =
                        elslib::cone_parameters(cone.position(), cone.ref_radius(), cone.semi_angle(), &pts[0]);
                    pts2d[0] = Pnt2d::new(s, t);
                    for i in 1..nb_of_pnts {
                        let sloc = s;
                        (s, t) =
                            elslib::cone_parameters(cone.position(), cone.ref_radius(), cone.semi_angle(), &pts[i]);
                        if (sloc - s).abs() > PI {
                            if sloc > s {
                                usens += 1;
                            } else {
                                usens -= 1;
                            }
                        }
                        pts2d[i] = Pnt2d::new(s + usens as f64 * 2.0 * PI, t);
                    }
                    self.proj_is_done = true;
                }
                SurfaceType::Sphere => {
                    let sph = surf.sphere()?;
                    let mut usens = 0i32;
                    let mut vsens = 0i32;
                    let mut vparit = false;
                    let (mut s, mut t) = elslib::sphere_parameters(sph.position(), sph.radius(), &pts[0]);
                    pts2d[0] = Pnt2d::new(s, t);
                    for i in 1..nb_of_pnts {
                        let sloc = s;
                        let tloc = t;
                        (s, t) = elslib::sphere_parameters(sph.position(), sph.radius(), &pts[i]);
                        if 1.6 * PI < (sloc - s).abs() {
                            if sloc > s {
                                usens += 2;
                            } else {
                                usens -= 2;
                            }
                        }
                        if 1.6 * PI > (sloc - s).abs() && (sloc - s).abs() > 0.4 * PI {
                            vparit = !vparit;
                            if sloc > s {
                                usens += 1;
                            } else {
                                usens -= 1;
                            }
                            if (tloc - vsup).abs() < (vsup - vinf) / 5.0 {
                                vsens += 1;
                            } else {
                                vsens -= 1;
                            }
                        }
                        if vparit {
                            // OCCT formula preserved verbatim.
                            pts2d[i] = Pnt2d::new(s + usens as f64 * PI, (PI - t) * (vsens - 1) as f64);
                        } else {
                            pts2d[i] = Pnt2d::new(s + usens as f64 * PI, t + vsens as f64 * PI);
                        }
                    }
                    self.proj_is_done = true;
                }
                SurfaceType::Torus => {
                    let tor = surf.torus()?;
                    let mut usens = 0i32;
                    let mut vsens = 0i32;
                    let (mut s, mut t) =
                        elslib::torus_parameters(tor.position(), tor.major_radius(), tor.minor_radius(), &pts[0]);
                    pts2d[0] = Pnt2d::new(s, t);
                    for i in 1..nb_of_pnts {
                        let sloc = s;
                        let tloc = t;
                        (s, t) =
                            elslib::torus_parameters(tor.position(), tor.major_radius(), tor.minor_radius(), &pts[i]);
                        if (sloc - s).abs() > PI {
                            if sloc > s {
                                usens += 1;
                            } else {
                                usens -= 1;
                            }
                        }
                        if (tloc - t).abs() > PI {
                            if tloc > t {
                                vsens += 1;
                            } else {
                                vsens -= 1;
                            }
                        }
                        pts2d[i] = Pnt2d::new(s + usens as f64 * 2.0 * PI, t + vsens as f64 * 2.0 * PI);
                    }
                    self.proj_is_done = true;
                }
                _ => {
                    return Err(Error::NoSuchObject(
                        "ProjLib_ComputeApproxOnPolarSurface::BuildInitialCurve2d",
                    ));
                }
            }
        } else {
            self.proj_is_done = false;
            let mut dist2_min = 1.0e200;
            let mut u = 0.0;
            let mut v = 0.0;
            self.dist = 0.0;
            let mut sols: Vec<Pnt2d> = Vec::new();
            let mut are_many_zeros = false;

            let pntproj = pts[0];
            let mut a_ext_ps = ExtPS::new(&pntproj, surf, tol_u, tol_v, ExtFlag::Min, ExtAlgo::Grad)?;
            let mut a_min_sq_dist = f64::MAX;
            if a_ext_ps.is_done() {
                for i in 1..=a_ext_ps.nb_ext()? {
                    let sq = a_ext_ps.square_distance(i)?;
                    if sq < a_min_sq_dist {
                        a_min_sq_dist = sq;
                    }
                }
            }
            if a_min_sq_dist > dist_tol3d2 {
                tol_u = tol_u.min(precision::p_confusion());
                tol_v = tol_v.min(precision::p_confusion());
                a_ext_ps.initialize(surf, uinf, usup, vinf, vsup, tol_u, tol_v)?;
                a_ext_ps.perform(&pntproj)?;
            }

            if a_ext_ps.is_done() && a_ext_ps.nb_ext()? >= 1 {
                let mut good_value = 1i32;
                for i in 1..=a_ext_ps.nb_ext()? {
                    let sq = a_ext_ps.square_distance(i)?;
                    if sq < dist_tol3d2 {
                        if sq <= 1.0e-18 {
                            let (pu, pv) = a_ext_ps.point(i)?.parameter();
                            let p2d = Pnt2d::new(pu, pv);
                            if !sols.iter().any(|s0| p2d.square_distance(s0) <= 1.0e-18) {
                                sols.push(p2d);
                            }
                        }
                        if dist2_min > sq {
                            dist2_min = sq;
                            good_value = i;
                        }
                    }
                }
                if sols.len() > 1 {
                    are_many_zeros = true;
                }
                if dist2_min <= dist_tol3d2 {
                    if !are_many_zeros {
                        (u, v) = a_ext_ps.point(good_value)?.parameter();
                        pts2d[0] = Pnt2d::new(u, v);
                        self.proj_is_done = true;
                    } else {
                        let mut dist2_max = -1.0e200;
                        for i in 0..sols.len() {
                            for j in (i + 1)..sols.len() {
                                let d2 = sols[i].square_distance(&sols[j]);
                                if d2 > dist2_max {
                                    dist2_max = d2;
                                }
                            }
                        }
                        let mut a_max_t2 = cmax(tol_u, tol_v);
                        a_max_t2 *= a_max_t2;
                        if dist2_max > a_max_t2 {
                            let mut t_pp = 0usize;
                            for i in 1..=5usize {
                                let mut nb_ext_ok = 0;
                                let mut ind_ext = 0i32;
                                let i_t = (nb_of_pnts - 1) / 5 * i; // 0-based equivalent of 1 + (NbOfPnts-1)/5*i
                                let p_i = pts[i_t];
                                let a_tps = ExtPS::new(&p_i, surf, tol_u, tol_v, ExtFlag::Min, ExtAlgo::Grad)?;
                                dist2_min = 1.0e200;
                                if a_tps.is_done() && a_tps.nb_ext()? >= 1 {
                                    for j in 1..=a_tps.nb_ext()? {
                                        let sq = a_tps.square_distance(j)?;
                                        if sq < dist_tol3d2 {
                                            nb_ext_ok += 1;
                                            if sq < dist2_min {
                                                dist2_min = sq;
                                                ind_ext = j;
                                            }
                                        }
                                    }
                                }
                                if nb_ext_ok == 1 {
                                    t_pp = i_t + 1;
                                    (u, v) = a_tps.point(ind_ext)?.parameter();
                                    break;
                                }
                            }
                            if t_pp != 0 && t_pp != nb_of_pnts {
                                let a_pp = Pnt2d::new(u, v);
                                let mut a_pn = Pnt2d::default();
                                let mut is_found = false;
                                for j in t_pp..nb_of_pnts {
                                    let p_j = pts[j];
                                    let a_tps = ExtPS::new(&p_j, surf, tol_u, tol_v, ExtFlag::Min, ExtAlgo::Grad)?;
                                    dist2_min = f64::MAX;
                                    if a_tps.is_done() && a_tps.nb_ext()? >= 1 {
                                        let mut ind_ext = 0i32;
                                        for i in 1..=a_tps.nb_ext()? {
                                            let sq = a_tps.square_distance(i)?;
                                            if sq < dist_tol3d2 && sq < dist2_min {
                                                dist2_min = sq;
                                                ind_ext = i;
                                            }
                                        }
                                        if ind_ext > 0 {
                                            let (pu, pv) = a_tps.point(ind_ext)?.parameter();
                                            a_pn = Pnt2d::new(pu, pv);
                                            is_found = true;
                                            break;
                                        }
                                    }
                                }
                                if is_found {
                                    let at_v = Dir2d::from_xy(Vec2d::from_points(&a_pp, &a_pn).xy())?;
                                    let mut is_chosen = false;
                                    for a_p1 in &sols {
                                        let as_v = Dir2d::from_xy(Vec2d::from_points(a_p1, &a_pp).xy())?;
                                        if as_v.dot(&at_v) > 0.0 {
                                            is_chosen = true;
                                            u = a_p1.x();
                                            v = a_p1.y();
                                            pts2d[0] = Pnt2d::new(u, v);
                                            self.proj_is_done = true;
                                            break;
                                        }
                                    }
                                    if !is_chosen {
                                        (u, v) = a_ext_ps.point(good_value)?.parameter();
                                        pts2d[0] = Pnt2d::new(u, v);
                                        self.proj_is_done = true;
                                    }
                                } else {
                                    (u, v) = a_ext_ps.point(good_value)?.parameter();
                                    pts2d[0] = Pnt2d::new(u, v);
                                    self.proj_is_done = true;
                                }
                            } else {
                                (u, v) = a_ext_ps.point(good_value)?.parameter();
                                pts2d[0] = Pnt2d::new(u, v);
                                self.proj_is_done = true;
                            }
                        } else {
                            (u, v) = a_ext_ps.point(good_value)?.parameter();
                            pts2d[0] = Pnt2d::new(u, v);
                            self.proj_is_done = true;
                        }
                    }
                }

                // Compute following points with GenLocateExtPS.
                let mut usens = 0i32;
                let mut vsens = 0i32;
                let mut u0 = u;
                let mut v0 = v;
                self.dist = dist2_min;

                for i in 1..nb_of_pnts {
                    if !self.proj_is_done {
                        break;
                    }
                    self.proj_is_done = false;
                    let pntproj = pts[i];
                    let mut a_locate = GenLocateExtPS::new(surf, tol_u, tol_v);
                    a_locate.perform(&pntproj, u0, v0, false)?;

                    if a_locate.is_done() {
                        let sq = a_locate.square_distance()?;
                        if sq < dist_tol3d2 {
                            if sq > self.dist {
                                self.dist = sq;
                            }
                            (u0, v0) = a_locate.point()?.parameter();
                            pts2d[i] = Pnt2d::new(u0 + usens as f64 * uperiod, v0 + vsens as f64 * vperiod);
                            self.proj_is_done = true;
                        } else {
                            let a_global = ExtPS::new(&pntproj, surf, tol_u, tol_v, ExtFlag::Min, ExtAlgo::Grad)?;
                            if a_global.is_done() {
                                let mut local_min_sq = f64::MAX;
                                let mut imin = 0i32;
                                for isol in 1..=a_global.nb_ext()? {
                                    let ssq = a_global.square_distance(isol)?;
                                    if ssq < local_min_sq {
                                        local_min_sq = ssq;
                                        imin = isol;
                                    }
                                }
                                if local_min_sq < dist_tol3d2 {
                                    if local_min_sq > self.dist {
                                        self.dist = local_min_sq;
                                    }
                                    let (lu, lv) = a_global.point(imin)?.parameter();
                                    if uperiod > 0.0 && (u0 - lu).abs() >= uperiod / 2.0 {
                                        usens = if lu > u0 { -1 } else { 1 };
                                    }
                                    if vperiod > 0.0 && (v0 - lv).abs() >= vperiod / 2.0 {
                                        vsens = if lv > v0 { -1 } else { 1 };
                                    }
                                    u0 = lu;
                                    v0 = lv;
                                    pts2d[i] = Pnt2d::new(u0 + usens as f64 * uperiod, v0 + vsens as f64 * vperiod);
                                    self.proj_is_done = true;

                                    if i == 1 && (uperiod != 0.0 || vperiod != 0.0) {
                                        let a_p = pts2d[1];
                                        let a_upar = [pts2d[0].x() - uperiod, pts2d[0].x(), pts2d[0].x() + uperiod];
                                        let a_vpar = [pts2d[0].y() - vperiod, pts2d[0].y(), pts2d[0].y() + vperiod];
                                        let mut a_sq_min = f64::MAX;
                                        let mut best_u = 1usize;
                                        let mut best_v = 1usize;
                                        let size_u = if uperiod == 0.0 { 1usize } else { 3 };
                                        let size_v = if vperiod == 0.0 { 1usize } else { 3 };
                                        for ui in 0..size_u {
                                            for vi in 0..size_v {
                                                let sd = a_p.square_distance(&Pnt2d::new(a_upar[ui], a_vpar[vi]));
                                                if sd < a_sq_min {
                                                    a_sq_min = sd;
                                                    best_u = ui;
                                                    best_v = vi;
                                                }
                                            }
                                        }
                                        pts2d[0] = Pnt2d::new(a_upar[best_u], a_vpar[best_v]);
                                    }
                                }
                            }
                        }
                    }

                    if !self.proj_is_done && uperiod != 0.0 {
                        let u_aux = if (usup - u0) > (u0 - uinf) {
                            2.0 * uinf - u0 + uperiod
                        } else {
                            2.0 * usup - u0 - uperiod
                        };
                        let mut locext = GenLocateExtPS::new(surf, tol_u, tol_v);
                        locext.perform(&pntproj, u_aux, v0, false)?;
                        if locext.is_done() {
                            let sq = locext.square_distance()?;
                            if sq < dist_tol3d2 {
                                if sq > self.dist {
                                    self.dist = sq;
                                }
                                let (lu, lv) = locext.point()?.parameter();
                                if (usup - u0) > (u0 - uinf) {
                                    usens -= 1;
                                } else {
                                    usens += 1;
                                }
                                u0 = lu;
                                v0 = lv;
                                pts2d[i] = Pnt2d::new(u0 + usens as f64 * uperiod, v0 + vsens as f64 * vperiod);
                                self.proj_is_done = true;
                            }
                        }
                    }

                    if !self.proj_is_done && vperiod != 0.0 {
                        let v_aux = if (vsup - v0) > (v0 - vinf) {
                            2.0 * vinf - v0 + vperiod
                        } else {
                            2.0 * vsup - v0 - vperiod
                        };
                        let mut locext = GenLocateExtPS::new(surf, tol_u, tol_v);
                        locext.perform(&pntproj, u0, v_aux, false)?;
                        if locext.is_done() {
                            let sq = locext.square_distance()?;
                            if sq < dist_tol3d2 {
                                if sq > self.dist {
                                    self.dist = sq;
                                }
                                let (lu, lv) = locext.point()?.parameter();
                                if (vsup - v0) > (v0 - vinf) {
                                    vsens -= 1;
                                } else {
                                    vsens += 1;
                                }
                                u0 = lu;
                                v0 = lv;
                                pts2d[i] = Pnt2d::new(u0 + usens as f64 * uperiod, v0 + vsens as f64 * vperiod);
                                self.proj_is_done = true;
                            }
                        }
                    }

                    if !self.proj_is_done && uperiod != 0.0 && vperiod != 0.0 {
                        let u_aux = if (usup - u0) > (u0 - uinf) {
                            2.0 * uinf - u0 + uperiod
                        } else {
                            2.0 * usup - u0 - uperiod
                        };
                        let v_aux = if (vsup - v0) > (v0 - vinf) {
                            2.0 * vinf - v0 + vperiod
                        } else {
                            2.0 * vsup - v0 - vperiod
                        };
                        let mut locext = GenLocateExtPS::new(surf, tol_u, tol_v);
                        locext.perform(&pntproj, u_aux, v_aux, false)?;
                        if locext.is_done() {
                            let sq = locext.square_distance()?;
                            if sq < dist_tol3d2 {
                                if sq > self.dist {
                                    self.dist = sq;
                                }
                                let (lu, lv) = locext.point()?.parameter();
                                if (usup - u0) > (u0 - uinf) {
                                    usens -= 1;
                                } else {
                                    usens += 1;
                                }
                                if (vsup - v0) > (v0 - vinf) {
                                    vsens -= 1;
                                } else {
                                    vsens += 1;
                                }
                                u0 = lu;
                                v0 = lv;
                                pts2d[i] = Pnt2d::new(u0 + usens as f64 * uperiod, v0 + vsens as f64 * vperiod);
                                self.proj_is_done = true;
                            }
                        }
                    }

                    if !self.proj_is_done {
                        let ext = ExtPS::new(&pntproj, surf, tol_u, tol_v, ExtFlag::Min, ExtAlgo::Grad)?;
                        if ext.is_done() && ext.nb_ext()? >= 1 {
                            let mut d2m = ext.square_distance(1)?;
                            let mut good = 1i32;
                            for j in 2..=ext.nb_ext()? {
                                let sq = ext.square_distance(j)?;
                                if d2m > sq {
                                    d2m = sq;
                                    good = j;
                                }
                            }
                            if d2m < dist_tol3d2 {
                                if d2m > self.dist {
                                    self.dist = d2m;
                                }
                                let (lu, lv) = ext.point(good)?.parameter();
                                if uperiod != 0.0 {
                                    if (u0 - lu) > (2.0 * uperiod / 3.0) {
                                        usens += 1;
                                    } else if (lu - u0) > (2.0 * uperiod / 3.0) {
                                        usens -= 1;
                                    }
                                }
                                if vperiod != 0.0 {
                                    if (v0 - lv) > (vperiod / 2.0) {
                                        vsens += 1;
                                    } else if (lv - v0) > (vperiod / 2.0) {
                                        vsens -= 1;
                                    }
                                }
                                u0 = lu;
                                v0 = lv;
                                pts2d[i] = Pnt2d::new(u0 + usens as f64 * uperiod, v0 + vsens as f64 * vperiod);
                                self.proj_is_done = true;
                            }
                        }
                    }
                }
            }
        }

        if self.proj_is_done {
            let mut bs = BSplineCurve2d::new(pts2d, param, mult, 1, false)?;
            let mid = bs.value(0.5 * (bs.first_parameter() + bs.last_parameter()))?;
            let mut test_u = mid.x();
            let mut test_v = mid.y();
            if uperiod != 0.0 {
                let sense = if test_u < uinf - tol_u {
                    1.0
                } else if test_u > usup + tol_u {
                    -1.0
                } else {
                    0.0
                };
                if sense != 0.0 {
                    while test_u < uinf - tol_u || test_u > usup + tol_u {
                        test_u += sense * uperiod;
                    }
                }
            }
            if vperiod != 0.0 {
                let sense = if test_v < vinf - tol_v {
                    1.0
                } else if test_v > vsup + tol_v {
                    -1.0
                } else {
                    0.0
                };
                if sense != 0.0 {
                    while test_v < vinf - tol_v || test_v > vsup + tol_v {
                        test_v += sense * vperiod;
                    }
                }
            }
            let offset = Vec2d::new(test_u - mid.x(), test_v - mid.y());
            if offset.x().abs() > precision::REAL_SMALL || offset.y().abs() > precision::REAL_SMALL {
                bs.translate(&offset)?;
            }
            let h2d: HCurve2d = Arc::new(Curve2d::BSpline(bs.clone()));
            self.bspline = Some(bs);
            Ok(Some(Curve2dAdaptor::Geom(Geom2dAdaptorCurve::new(&h2d)?)))
        } else {
            Ok(None)
        }
    }

    /// ProjectUsingInitialCurve2d
    pub fn project_using_initial_curve2d(
        &mut self,
        curve: &CurveAdaptor,
        surf: &SurfaceAdaptor,
        init_curve2d: &Curve2dAdaptor,
    ) -> Result<Option<BSplineCurve2d>> {
        let tol3d = self.tolerance;
        let dist_tol3d = if self.max_dist > 0.0 { self.max_dist } else { 100.0 * tol3d };
        let dist_tol3d2 = dist_tol3d * dist_tol3d;
        let tol_u = surf.u_resolution(tol3d)?;
        let tol_v = surf.v_resolution(tol3d)?;
        let tol2d = cmax((tol_u * tol_u + tol_v * tol_v).sqrt(), precision::p_confusion());

        let type_s = surf.get_type()?;
        let type_c = curve.get_type();

        if type_s == SurfaceType::Plane {
            let plane = surf.plane()?;
            if type_c == CurveType::BSplineCurve {
                self.tol_reached = precision::confusion();
                let bsc = curve.bspline()?;
                let poles2d: Vec<Pnt2d> = bsc
                    .poles()
                    .iter()
                    .map(|p| {
                        let (s, t) = elslib::plane_parameters(plane.position(), p);
                        Pnt2d::new(s, t)
                    })
                    .collect();
                let knots = bsc.knots().to_vec();
                let mults = bsc.multiplicities().to_vec();
                return Ok(Some(if bsc.is_rational() {
                    BSplineCurve2d::new_rational(
                        poles2d,
                        bsc.weights().to_vec(),
                        knots,
                        mults,
                        bsc.degree(),
                        GeomCurve::is_periodic(&bsc),
                    )?
                } else {
                    BSplineCurve2d::new(poles2d, knots, mults, bsc.degree(), GeomCurve::is_periodic(&bsc))?
                }));
            }
            if type_c == CurveType::BezierCurve {
                self.tol_reached = precision::confusion();
                let bc = curve.bezier()?;
                let poles2d: Vec<Pnt2d> = bc
                    .poles()
                    .iter()
                    .map(|p| {
                        let (s, t) = elslib::plane_parameters(plane.position(), p);
                        Pnt2d::new(s, t)
                    })
                    .collect();
                let knots = vec![0.0, 1.0];
                let mults = vec![bc.nb_poles(), bc.nb_poles()];
                return Ok(Some(if bc.is_rational() {
                    BSplineCurve2d::new_rational(
                        poles2d,
                        bc.weights().to_vec(),
                        knots,
                        mults,
                        bc.degree(),
                        GeomCurve::is_periodic(&bc),
                    )?
                } else {
                    BSplineCurve2d::new(poles2d, knots, mults, bc.degree(), GeomCurve::is_periodic(&bc))?
                }));
            }
        }

        // Fast planar bilinear BSpline/Bezier surface shortcut (exact OCCT quirks preserved).
        if type_s == SurfaceType::BSplineSurface || type_s == SurfaceType::BezierSurface {
            let quad = if type_s == SurfaceType::BSplineSurface {
                let bss = surf.bspline()?;
                if bss.u_degree() <= 1 && bss.v_degree() <= 1 && bss.nb_u_poles() == 2 && bss.nb_v_poles() == 2 {
                    Some((bss.pole(1, 1)?, bss.pole(1, 2)?, bss.pole(2, 1)?, bss.pole(2, 2)?))
                } else {
                    None
                }
            } else {
                let bs = surf.bezier()?;
                if bs.u_degree() <= 1 && bs.v_degree() <= 1 && bs.nb_u_poles() == 2 && bs.nb_v_poles() == 2 {
                    Some((bs.pole(1, 1)?, bs.pole(1, 2)?, bs.pole(2, 1)?, bs.pole(2, 2)?))
                } else {
                    None
                }
            };
            if let Some((p11, p12, _p21, p22)) = quad {
                let v1 = Vec3::from_points(&p11, &p12);
                let v2 = Vec3::from_points(&_p21, &p22);
                let ang_tol = tol3d / (p11.distance(&p12) * 180.0 / PI);
                if v1.is_equal(&v2, tol3d, ang_tol)? {
                    if type_c == CurveType::BSplineCurve {
                        self.tol_reached = tol3d;
                        let bsc = curve.bspline()?;
                        let mut poles2d = Vec::with_capacity(bsc.nb_poles() as usize);
                        let u0 = (p11.x() + p22.x()) / 2.0;
                        let v0 = (p11.y() + p22.y()) / 2.0;
                        for pole in bsc.poles() {
                            self.proj_is_done = false;
                            let mut extrloc = GenLocateExtPS::new(surf, tol_u, tol_v);
                            extrloc.perform(pole, u0, v0, false)?;
                            if extrloc.is_done() {
                                // OCCT truncates SquareDistance to int here.
                                let dist2_min = extrloc.square_distance()? as i32;
                                if (dist2_min as f64) < dist_tol3d2 {
                                    let (u, v) = extrloc.point()?.parameter();
                                    poles2d.push(Pnt2d::new(u, v));
                                    self.proj_is_done = true;
                                } else {
                                    break;
                                }
                            } else {
                                break;
                            }
                        }
                        if self.proj_is_done {
                            let knots = bsc.knots().to_vec();
                            let mults = bsc.multiplicities().to_vec();
                            return Ok(Some(if bsc.is_rational() {
                                BSplineCurve2d::new_rational(
                                    poles2d,
                                    bsc.weights().to_vec(),
                                    knots,
                                    mults,
                                    bsc.degree(),
                                    GeomCurve::is_periodic(&bsc),
                                )?
                            } else {
                                BSplineCurve2d::new(poles2d, knots, mults, bsc.degree(), GeomCurve::is_periodic(&bsc))?
                            }));
                        }
                    }
                    if type_c == CurveType::BezierCurve {
                        self.tol_reached = tol3d;
                        let bc = curve.bezier()?;
                        let mut poles2d = Vec::with_capacity(bc.nb_poles() as usize);
                        for pole in bc.poles() {
                            let mut extrloc = GenLocateExtPS::new(surf, tol_u, tol_v);
                            extrloc.perform(pole, 0.5, 0.5, false)?;
                            if extrloc.is_done() {
                                let dist2_min = extrloc.square_distance()? as i32;
                                if (dist2_min as f64) < dist_tol3d2 {
                                    let (u, v) = extrloc.point()?.parameter();
                                    poles2d.push(Pnt2d::new(u, v));
                                    self.proj_is_done = true;
                                } else {
                                    break;
                                }
                            } else {
                                break;
                            }
                            // OCCT resets myProjIsDone to false on every iteration here.
                            if self.proj_is_done {
                                self.proj_is_done = false;
                            } else {
                                break;
                            }
                        }
                        // Unreachable in OCCT because the loop always leaves myProjIsDone == false.
                        if self.proj_is_done {
                            let knots = vec![0.0, 1.0];
                            let mults = vec![bc.nb_poles(), bc.nb_poles()];
                            return Ok(Some(if bc.is_rational() {
                                BSplineCurve2d::new_rational(
                                    poles2d,
                                    bc.weights().to_vec(),
                                    knots,
                                    mults,
                                    bc.degree(),
                                    GeomCurve::is_periodic(&bc),
                                )?
                            } else {
                                BSplineCurve2d::new(poles2d, knots, mults, bc.degree(), GeomCurve::is_periodic(&bc))?
                            }));
                        }
                    }
                }
            }
        }

        let f = PolarFunction::new(curve, surf, init_curve2d, tol3d)?;

        let deg1 = if self.deg_min > 0 { self.deg_min } else { 2 };
        let deg2 = if self.deg_max > 0 { self.deg_max } else { 8 };
        let max_segments = if self.max_segments > 0 { self.max_segments } else { 1000 };
        let mut first_c = Constraint::TangencyPoint;
        let mut last_c = Constraint::TangencyPoint;
        if self.bnd_pnt != Constraint::TangencyPoint {
            first_c = self.bnd_pnt;
            last_c = self.bnd_pnt;
        }
        if self.dist > 10.0 * tol3d {
            first_c = Constraint::PassPoint;
            last_c = Constraint::PassPoint;
        }

        let mut fit = ComputeCLine::new(deg1, deg2, tol3d, tol2d, true, first_c, last_c);
        fit.set_max_segments(max_segments);
        if init_curve2d.get_type() == CurveType::Line {
            fit.set_inv_order(false);
        }
        fit.perform(&f)?;

        let an_old_tol2d = tol2d;
        let mut a_new_tol2d = 0.0;
        if fit.is_all_approximated() {
            let nb_curves = fit.nb_multi_curves() as usize;
            let mut max_deg = 0i32;
            for j in 1..=nb_curves as i32 {
                max_deg = max_deg.max(fit.value(j).degree());
                let (_, t2) = fit.error(j);
                a_new_tol2d = cmax(a_new_tol2d, t2);
            }
            self.tol_reached = cmax(self.tol_reached, self.tolerance * (a_new_tol2d / an_old_tol2d));

            let nb_poles = (max_deg as usize) * nb_curves + 1;
            let mut poles = vec![Pnt2d::default(); nb_poles];
            let mut temp_poles = vec![[0.0f64; 2]; max_deg as usize + 1];
            let mut knots = vec![0.0; nb_curves + 1];

            let mut compt = 0usize;
            for i in 1..=nb_curves {
                let (k1, k2) = fit.parameters(i as i32);
                knots[i - 1] = k1;
                knots[i] = k2;
                let mc = fit.value(i as i32);
                let poles2d: Vec<[f64; 2]> = mc.curve2(1).to_vec();
                let inc = max_deg - mc.degree();
                if inc > 0 {
                    bsplclib::bezier_increase_degree::<[f64; 2], 2>(max_deg, &poles2d, None, &mut temp_poles, None);
                    for k in 0..=max_deg as usize {
                        poles[compt] = Pnt2d::new(temp_poles[k][0], temp_poles[k][1]);
                        compt += 1;
                    }
                } else {
                    for k in 0..=max_deg as usize {
                        poles[compt] = Pnt2d::new(poles2d[k][0], poles2d[k][1]);
                        compt += 1;
                    }
                }
                compt -= 1;
            }

            let nb_knots = nb_curves + 1;
            let mut mults = vec![max_deg; nb_knots];
            mults[0] = max_deg + 1;
            mults[nb_knots - 1] = max_deg + 1;
            self.proj_is_done = true;
            let mut dummy = BSplineCurve2d::new(poles, knots, mults, max_deg, false)?;

            let mut ok = true;
            let mut a_smooth_tol = cmax(precision::confusion(), a_new_tol2d);
            if self.bnd_pnt == Constraint::PassPoint {
                a_smooth_tol *= 10.0;
            }
            for ij in 2..nb_knots as i32 {
                ok = ok && dummy.remove_knot(ij, max_deg - 1, a_smooth_tol)?;
            }
            Ok(Some(dummy))
        } else {
            Ok(None)
        }
    }
}

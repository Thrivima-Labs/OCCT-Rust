//! ProjLib_ProjectedCurve (ModelingData/TKGeomBase/ProjLib/ProjLib_ProjectedCurve.cxx), every branch: the
//! closed-form projections (occt-extrema's ProjLib_Plane .. ProjLib_Torus), ProjLib_ComputeApprox when they fail on
//! an elementary surface (with the sphere-pole trimming), ProjLib_ComputeApproxOnPolarSurface on Bezier / B-spline
//! surfaces (with IsoIsDeg / TrimC3d / ExtendC2d), ProjLib_HCompProjectedCurve + Approx_CurveOnSurface on every
//! other surface (with the surface-of-revolution axis singularities), and the moving of the result into the
//! surface's periods (NCollection_DataMap iteration order reproduced).

use std::sync::Arc;

use occt_approx::app_par_curves::Constraint;
use occt_brepadaptor::{CurveAdaptor, SurfaceAdaptor};
use occt_convert::geom2d_convert::CompCurveToBSplineCurve2d;
use occt_convert::ParameterisationType;
use occt_extrema::proj_lib::{
    project_cone, project_cylinder, project_plane, project_sphere, project_torus, sphere_set_in_bounds, Elementary,
    Projector,
};
use occt_geom::geom2d::{
    BSplineCurve2d, Circle2d, Curve2d, Ellipse2d, GeomCurve2d, HCurve2d, Hyperbola2d, Line2d, Parabola2d,
    TrimmedCurve2d,
};
use occt_geom::{CurveType, SurfaceType};
use occt_gp::{elclib, precision, Circ2d, Dir2d, Elips2d, Hypr2d, Lin, Lin2d, Parab2d, Pnt, Pnt2d, Vec2d};

use crate::app_cont::{cmax, cmin};
use crate::compute_approx::{compute_tol_u, compute_tol_v, ComputeApprox};
use crate::curve::Curve3d;
use crate::{Error, Result};

/// The static Project(ProjLib_Projector&, C).
fn elementary(c: &CurveAdaptor) -> Result<Option<Elementary>> {
    Ok(match c.get_type() {
        CurveType::Line => Some(Elementary::Line(c.line()?)),
        CurveType::Circle => Some(Elementary::Circle(c.circle()?)),
        CurveType::Ellipse => Some(Elementary::Ellipse(c.ellipse()?)),
        CurveType::Hyperbola => Some(Elementary::Hyperbola(c.hyperbola()?)),
        CurveType::Parabola => Some(Elementary::Parabola(c.parabola()?)),
        CurveType::BSplineCurve | CurveType::BezierCurve | CurveType::OffsetCurve | CurveType::OtherCurve => None,
    })
}

/// IsoIsDeg
pub(crate) fn iso_is_deg(s: &SurfaceAdaptor, param: f64, iso_u: bool, tol_min: f64, tol_max: f64) -> Result<bool> {
    let u1 = s.first_u_parameter();
    let u2 = s.last_u_parameter();
    let v1 = s.first_v_parameter();
    let v2 = s.last_v_parameter();
    let mut along = true;
    let mut d1_norm_max = 0.0f64;
    if !iso_u {
        let step = (u2 - u1) / 10.;
        let mut t = u1;
        while t <= u2 {
            let d = s.d1(t, param)?;
            d1_norm_max = cmax(d1_norm_max, d.d1u.magnitude());
            t += step;
        }
    } else {
        let step = (v2 - v1) / 10.;
        let mut t = v1;
        while t <= v2 {
            let d = s.d1(param, t)?;
            d1_norm_max = cmax(d1_norm_max, d.d1v.magnitude());
            t += step;
        }
    }
    if d1_norm_max > tol_max || d1_norm_max < tol_min {
        along = false;
    }
    Ok(along)
}

/// TrimC3d
pub(crate) fn trim_c3d(
    c: &mut CurveAdaptor,
    is_trimmed: &mut [bool; 2],
    dt: f64,
    pole: &Pnt,
    singular_case: &mut [i32; 2],
    number: i32,
    tol_conf: f64,
) -> Result<()> {
    let mut f = c.first_parameter();
    let mut l = c.last_parameter();
    let p = Curve3d::value(c, f)?;
    if p.distance(pole) <= tol_conf {
        is_trimmed[0] = true;
        f += dt;
        *c = c.trim(f, l, precision::confusion())?;
        singular_case[0] = number;
    }
    let p = Curve3d::value(c, l)?;
    if p.distance(pole) <= tol_conf {
        is_trimmed[1] = true;
        l -= dt;
        *c = c.trim(f, l, precision::confusion())?;
        singular_case[1] = number;
    }
    Ok(())
}

/// ExtendC2d
#[allow(clippy::too_many_arguments)]
pub(crate) fn extend_c2d(
    res: &mut BSplineCurve2d,
    u1: f64,
    u2: f64,
    v1: f64,
    v2: f64,
    first_or_last: i32,
    number: i32,
) -> Result<()> {
    let the_param = if first_or_last == 0 { res.first_parameter() } else { res.last_parameter() };
    let mut comp = CompCurveToBSplineCurve2d::with_curve(&Curve2d::BSpline(res.clone()), ParameterisationType::RationalC1)?;
    let tol = precision::confusion();
    let d = res.d1(the_param)?;
    let (pbnd, vbnd) = (d.p, d.d1);
    let dbnd = Dir2d::from_xy(vbnd.xy())?;
    let lin = Lin2d::new(pbnd, dbnd);
    let (pole, bound_dir) = match number {
        1 => (Pnt2d::new(u1, v1), Dir2d::DY),
        2 => (Pnt2d::new(u2, v1), Dir2d::DY),
        3 => (Pnt2d::new(u1, v1), Dir2d::DX),
        4 => (Pnt2d::new(u1, v2), Dir2d::DX),
        // OCCT leaves thePole / theBoundDir default-constructed: (0, 0) and (1, 0).
        _ => (Pnt2d::new(0., 0.), Dir2d::DX),
    };
    let bound_lin = Lin2d::new(pole, bound_dir);
    let par_on_lin = if bound_dir.is_parallel(&dbnd, 100. * precision::angular()) {
        elclib::parameter_lin2d(&lin, &pole)
    } else {
        let u1x = bound_lin.direction().x();
        let u1y = bound_lin.direction().y();
        let u2x = lin.direction().x();
        let u2y = lin.direction().y();
        let uo21x = lin.location().x() - bound_lin.location().x();
        let uo21y = lin.location().y() - bound_lin.location().y();
        let dd = u1y * u2x - u1x * u2y;
        (uo21y * u1x - uo21x * u1y) / dd
    };
    let seg_line: HCurve2d = Arc::new(Curve2d::Line(Line2d::from_lin2d(&lin)));
    let segment = if first_or_last == 0 {
        TrimmedCurve2d::new(seg_line, par_on_lin, 0., true, true)?
    } else {
        TrimmedCurve2d::new(seg_line, 0., par_on_lin, true, true)?
    };
    let after = first_or_last != 0;
    comp.add(&Curve2d::Trimmed(segment), tol, after)?;
    *res = comp.bspline_curve().cloned().ok_or(Error::NullObject("ExtendC2d"))?;
    Ok(())
}

/// GeomLib::SameRange on a B-spline, back to a B-spline (the down_cast of ProjLib_ProjectedCurve).
fn same_range_bs(res: &BSplineCurve2d, first: f64, last: f64) -> Result<Option<BSplineCurve2d>> {
    let h: HCurve2d = Arc::new(Curve2d::BSpline(res.clone()));
    let n = occt_approx2::geomlib::same_range(
        precision::p_confusion(),
        &h,
        res.first_parameter(),
        res.last_parameter(),
        first,
        last,
    )?;
    Ok(n.and_then(|c| match c.as_ref() {
        Curve2d::BSpline(b) => Some(b.clone()),
        _ => None,
    }))
}

/// The key order of an NCollection_DataMap<int, int> grown from empty by Bind with fewer than 102 keys: buckets
/// 1..=101 by (size_t)key % 101, newest first inside a bucket.
pub(crate) fn datamap_int_order(keys_in_insertion_order: &[i32]) -> Vec<i32> {
    let nb = if keys_in_insertion_order.len() > 101 { None } else { Some(101u64) };
    let Some(nb) = nb else {
        // More than 101 keys: the map is re-hashed into 1009 buckets (not met by the projections).
        let mut v = keys_in_insertion_order.to_vec();
        v.sort_by_key(|k| (*k as i64 as u64) % 1009);
        return v;
    };
    let mut buckets: Vec<Vec<i32>> = vec![Vec::new(); nb as usize];
    for &k in keys_in_insertion_order {
        let b = ((k as i64 as u64) % nb) as usize;
        buckets[b].insert(0, k);
    }
    buckets.into_iter().flatten().collect()
}

/// ProjLib_ProjectedCurve.
#[derive(Clone, Debug)]
pub struct ProjectedCurve {
    tolerance: f64,
    deg_min: i32,
    deg_max: i32,
    max_segments: i32,
    max_dist: f64,
    bnd_pnt: Constraint,
    curve: Option<CurveAdaptor>,
    result: Projector,
    /// Which branch ran, for the tests: 0 analytic, 1 ComputeApprox, 2 polar, 3 HCompProjectedCurve.
    pub branch: i32,
}

impl Default for ProjectedCurve {
    fn default() -> Self {
        ProjectedCurve {
            tolerance: precision::confusion(),
            deg_min: -1,
            deg_max: -1,
            max_segments: -1,
            max_dist: -1.0,
            bnd_pnt: Constraint::TangencyPoint,
            curve: None,
            result: Projector::default(),
            branch: 0,
        }
    }
}

impl ProjectedCurve {
    /// ProjLib_ProjectedCurve(S, C, Tol)
    pub fn new(s: &SurfaceAdaptor, c: &CurveAdaptor, tol: f64) -> Result<Self> {
        let mut p = ProjectedCurve { tolerance: cmax(tol, precision::confusion()), ..Default::default() };
        p.perform(s, c)?;
        Ok(p)
    }
    /// ProjLib_ProjectedCurve(S, C): Precision::Confusion().
    pub fn with_default_tolerance(s: &SurfaceAdaptor, c: &CurveAdaptor) -> Result<Self> {
        Self::new(s, c, precision::confusion())
    }
    /// ProjLib_ProjectedCurve(S, Tol) + setters, then perform.
    pub fn empty(tol: f64) -> Self {
        ProjectedCurve { tolerance: cmax(tol, precision::confusion()), ..Default::default() }
    }
    pub fn set_degree(&mut self, dmin: i32, dmax: i32) {
        self.deg_min = dmin;
        self.deg_max = dmax;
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

    /// Perform(C)
    #[allow(unused_assignments)]
    pub fn perform(&mut self, s: &SurfaceAdaptor, c: &CurveAdaptor) -> Result<()> {
        self.tolerance = cmax(self.tolerance, precision::confusion());
        let mut my_curve = c.clone();
        let first_par = c.first_parameter();
        let last_par = c.last_parameter();
        let stype = s.get_type()?;
        let ctype = my_curve.get_type();
        let mut is_analytical_surf = true;
        let mut is_trimmed = [false, false];
        let mut singular_case = [0i32; 2];
        let eps = 0.01;
        let mut tol_conf = precision::confusion();
        let mut dt = (last_par - first_par) * eps;
        let mut u1 = s.first_u_parameter();
        let mut u2 = s.last_u_parameter();
        let mut v1 = s.first_v_parameter();
        let mut v2 = s.last_v_parameter();
        self.branch = 0;

        match stype {
            SurfaceType::Plane => {
                self.result = match elementary(&my_curve)? {
                    Some(e) => project_plane(&s.plane()?, &e)?,
                    None => proj_init(),
                };
            }
            SurfaceType::Cylinder => {
                self.result = match elementary(&my_curve)? {
                    Some(e) => project_cylinder(&s.cylinder()?, &e)?,
                    None => proj_init(),
                };
            }
            SurfaceType::Cone => {
                self.result = match elementary(&my_curve)? {
                    Some(e) => project_cone(&s.cone()?, &e)?,
                    None => proj_init(),
                };
            }
            SurfaceType::Sphere => {
                let mut p = match elementary(&my_curve)? {
                    Some(e) => project_sphere(&s.sphere()?, &e)?,
                    None => proj_init(),
                };
                if p.is_done() {
                    sphere_set_in_bounds(&mut p, my_curve.first_parameter())?;
                } else {
                    let vmax = std::f64::consts::PI / 2.;
                    let vmin = -vmax;
                    let minang = 1.0e-5 * std::f64::consts::PI;
                    let sph = s.sphere()?;
                    let an_r = sph.radius();
                    let f = my_curve.first_parameter();
                    let l = my_curve.last_parameter();
                    let pf = Curve3d::value(&my_curve, f)?;
                    let pl = Curve3d::value(&my_curve, l)?;
                    let loc = *sph.position().location();
                    let maxdist = cmax(pf.distance(&loc), pl.distance(&loc));
                    tol_conf = cmax(an_r * minang, (an_r - maxdist).abs());
                    let pole = s.value(u1, vmin)?;
                    trim_c3d(&mut my_curve, &mut is_trimmed, dt, &pole, &mut singular_case, 3, tol_conf)?;
                    let pole = s.value(u1, vmax)?;
                    trim_c3d(&mut my_curve, &mut is_trimmed, dt, &pole, &mut singular_case, 4, tol_conf)?;
                }
                self.result = p;
            }
            SurfaceType::Torus => {
                self.result = match elementary(&my_curve)? {
                    Some(e) => project_torus(&s.torus()?, &e)?,
                    None => proj_init(),
                };
            }
            SurfaceType::BezierSurface | SurfaceType::BSplineSurface => {
                is_analytical_surf = false;
                self.branch = 2;
                let mut f = my_curve.first_parameter();
                let mut l = my_curve.last_parameter();
                dt = (l - f) * eps;
                u1 = s.first_u_parameter();
                u2 = s.last_u_parameter();
                v1 = s.first_v_parameter();
                v2 = s.last_v_parameter();
                if iso_is_deg(s, u1, true, 0., self.tolerance)? {
                    let pole = s.value(u1, v1)?;
                    trim_c3d(&mut my_curve, &mut is_trimmed, dt, &pole, &mut singular_case, 1, tol_conf)?;
                }
                if iso_is_deg(s, u2, true, 0., self.tolerance)? {
                    let pole = s.value(u2, v1)?;
                    trim_c3d(&mut my_curve, &mut is_trimmed, dt, &pole, &mut singular_case, 2, tol_conf)?;
                }
                if iso_is_deg(s, v1, false, 0., self.tolerance)? {
                    let pole = s.value(u1, v1)?;
                    trim_c3d(&mut my_curve, &mut is_trimmed, dt, &pole, &mut singular_case, 3, tol_conf)?;
                }
                if iso_is_deg(s, v2, false, 0., self.tolerance)? {
                    let pole = s.value(u1, v2)?;
                    trim_c3d(&mut my_curve, &mut is_trimmed, dt, &pole, &mut singular_case, 4, tol_conf)?;
                }
                let mut polar = crate::polar::ComputeApproxOnPolarSurface::default();
                polar.set_tolerance(self.tolerance);
                polar.set_degree(self.deg_min, self.deg_max);
                polar.set_max_segments(self.max_segments);
                polar.set_bnd_pnt(self.bnd_pnt);
                polar.set_max_dist(self.max_dist);
                polar.perform(&my_curve, s)?;
                if let Some(mut res) = polar.bspline().cloned() {
                    self.tolerance = polar.tolerance();
                    if is_trimmed[0] || is_trimmed[1] {
                        if is_trimmed[0] {
                            f = my_curve.first_parameter();
                            let _ = f;
                            extend_c2d(&mut res, u1, u2, v1, v2, 0, singular_case[0])?;
                        }
                        if is_trimmed[1] {
                            l = my_curve.last_parameter();
                            let _ = l;
                            extend_c2d(&mut res, u1, u2, v1, v2, 1, singular_case[1])?;
                        }
                        res = same_range_bs(&res, first_par, last_par)?.ok_or(Error::NullObject("ProjLib_ProjectedCurve"))?;
                    }
                    self.result.set_bspline(Some(Arc::new(Curve2d::BSpline(res))));
                    self.result.done();
                    self.result.set_type(CurveType::BSplineCurve);
                }
            }
            _ => {
                is_analytical_surf = false;
                self.branch = 3;
                let mut vsingular = [0.0f64; 2];
                let mut f = 0.0;
                let mut l = 0.0;
                dt = 0.0;
                if stype == SurfaceType::SurfaceOfRevolution {
                    let axe = s.axe_of_revolution()?;
                    let lin = Lin::new(axe);
                    f = my_curve.first_parameter();
                    l = my_curve.last_parameter();
                    dt = (l - f) * eps;
                    let p = Curve3d::value(&my_curve, f)?;
                    if lin.distance(&p) < precision::confusion() {
                        is_trimmed[0] = true;
                        f += dt;
                        my_curve = my_curve.trim(f, l, precision::confusion())?;
                        vsingular[0] = crate::hcomp::singular_parameter(s, &p, &lin, self.tolerance)?;
                    }
                    let p = Curve3d::value(&my_curve, l)?;
                    if lin.distance(&p) < precision::confusion() {
                        is_trimmed[1] = true;
                        l -= dt;
                        my_curve = my_curve.trim(f, l, precision::confusion())?;
                        vsingular[1] = crate::hcomp::singular_parameter(s, &p, &lin, self.tolerance)?;
                    }
                }
                let mut tol_u = cmax(compute_tol_u(s, self.tolerance)?, precision::confusion());
                let mut tol_v = cmax(compute_tol_v(s, self.tolerance)?, precision::confusion());
                let tol2d = (tol_u * tol_u + tol_v * tol_v).sqrt();
                let mut max_dist = 100. * self.tolerance;
                if self.max_dist > 0. {
                    max_dist = self.max_dist;
                }
                let hproj = crate::hcomp::CompProjectedCurve::new(s, &my_curve, tol_u, tol_v, max_dist)?;
                let nb_curves = hproj.nb_curves();
                if nb_curves <= 0 {
                    self.curve = Some(my_curve);
                    return Ok(());
                }
                let (udeb, ufin) = hproj.bounds(1)?;
                let mut continuity = occt_geom::Shape::C1;
                if self.bnd_pnt == Constraint::PassPoint {
                    continuity = occt_geom::Shape::C0;
                }
                let mut max_degree = 14;
                if self.deg_max > 0 {
                    max_degree = self.deg_max;
                }
                let mut max_seg = 16;
                if self.max_segments > 0 {
                    max_seg = self.max_segments;
                }
                let appr = crate::hcomp::approx_on_surface(&hproj, 1, s, udeb, ufin, self.tolerance, max_seg, max_degree, continuity)?;
                if let Some(mut res) = appr.curve2d {
                    tol_u = appr.max_error_2d_u;
                    tol_v = appr.max_error_2d_v;
                    let new_tol2d = (tol_u * tol_u + tol_v * tol_v).sqrt();
                    self.tolerance *= new_tol2d / tol2d;
                    if is_trimmed[0] || is_trimmed[1] {
                        let su1 = s.first_u_parameter();
                        let su2 = s.last_u_parameter();
                        let sv1 = s.first_v_parameter();
                        let sv2 = s.last_v_parameter();
                        if is_trimmed[0] {
                            extend_c2d(&mut res, su1, su2, vsingular[0], sv2, 0, 3)?;
                        }
                        if is_trimmed[1] {
                            extend_c2d(&mut res, su1, su2, sv1, vsingular[1], 1, 4)?;
                        }
                        res = same_range_bs(&res, first_par, last_par)?.ok_or(Error::NullObject("ProjLib_ProjectedCurve"))?;
                        if continuity == occt_geom::Shape::C0 {
                            let deg = res.degree();
                            let mut ok = true;
                            let smooth_tol = cmax(precision::confusion(), new_tol2d);
                            for ij in 2..res.nb_knots() {
                                ok = ok && res.remove_knot(ij, deg - 1, smooth_tol)?;
                            }
                        }
                    }
                    let _ = (f, l);
                    self.result.set_bspline(Some(Arc::new(Curve2d::BSpline(res))));
                    self.result.done();
                    self.result.set_type(CurveType::BSplineCurve);
                }
            }
        }

        if !self.result.is_done() && is_analytical_surf {
            self.branch = 1;
            let mut comp = ComputeApprox::default();
            comp.set_tolerance(self.tolerance);
            comp.set_degree(self.deg_min, self.deg_max);
            comp.set_max_segments(self.max_segments);
            comp.set_bnd_pnt(self.bnd_pnt);
            comp.perform(&my_curve, s)?;
            if comp.bezier().is_none() && comp.bspline().is_none() {
                self.curve = Some(my_curve);
                return Ok(());
            }
            self.result.done();
            let mut res = match comp.bspline() {
                None => occt_convert::geom2d_convert::curve_to_bspline_curve(
                    &Curve2d::Bezier(comp.bezier().cloned().unwrap()),
                    ParameterisationType::TgtThetaOver2,
                )?,
                Some(b) => b.clone(),
            };
            if is_trimmed[0] || is_trimmed[1] {
                if is_trimmed[0] {
                    extend_c2d(&mut res, u1, u2, v1, v2, 0, singular_case[0])?;
                }
                if is_trimmed[1] {
                    extend_c2d(&mut res, u1, u2, v1, v2, 1, singular_case[1])?;
                }
                let r2 = same_range_bs(&res, first_par, last_par)?;
                self.result.set_bspline(r2.map(|b| Arc::new(Curve2d::BSpline(b)) as HCurve2d));
                self.result.set_type(CurveType::BSplineCurve);
            } else if stype == SurfaceType::Plane && ctype == CurveType::BezierCurve {
                self.result.set_type(CurveType::BezierCurve);
                self.result.set_bezier(comp.bezier().map(|b| Arc::new(Curve2d::Bezier(b.clone())) as HCurve2d));
            } else {
                self.result.set_type(CurveType::BSplineCurve);
                self.result.set_bspline(comp.bspline().map(|b| Arc::new(Curve2d::BSpline(b.clone())) as HCurve2d));
            }
            if stype == SurfaceType::Plane && ctype == CurveType::BSplineCurve && my_curve.is_periodic()? {
                self.result.set_periodic();
            }
            self.tolerance = comp.tolerance();
        }

        let is_periodic = [s.is_u_periodic()?, s.is_v_periodic()?];
        if self.result.is_done() && (is_periodic[0] || is_periodic[1]) {
            let surf_first_par = [s.first_u_parameter(), s.first_v_parameter()];
            let mut surf_period = [0.0, 0.0];
            if is_periodic[0] {
                surf_period[0] = s.u_period()?;
            }
            if is_periodic[1] {
                surf_period[1] = s.v_period()?;
            }
            for an_idx in 1..=2usize {
                if !is_periodic[an_idx - 1] {
                    continue;
                }
                if self.result.get_type() == CurveType::BSplineCurve {
                    // A null B-spline (SameRange gave another curve type) is dereferenced by OCCT.
                    let h = self.result.bspline().cloned().ok_or(Error::NullObject("ProjLib_ProjectedCurve: null BSpline"))?;
                    let Curve2d::BSpline(res) = h.as_ref() else {
                        return Err(Error::NullObject("ProjLib_ProjectedCurve: null BSpline"));
                    };
                    let mut res = res.clone();
                    let deg = res.degree();
                    let mut keys: Vec<i32> = Vec::new();
                    let mut counts: Vec<i32> = Vec::new();
                    for k in res.first_u_knot_index()..res.last_u_knot_index() {
                        let a = res.knot(k)?;
                        let b = res.knot(k + 1)?;
                        for ii in 0..=deg {
                            let t = a + (b - a) * ii as f64 / (deg as f64 + 1.0);
                            let p = res.d0(t)?;
                            let c = if an_idx == 1 { p.x() } else { p.y() };
                            let mut key = ((c - surf_first_par[an_idx - 1]) / surf_period[an_idx - 1]) as i32;
                            if c - surf_first_par[an_idx - 1] < 0.0 {
                                key -= 1;
                            }
                            if let Some(pos) = keys.iter().position(|&x| x == key) {
                                counts[pos] += 1;
                            } else {
                                keys.push(key);
                                counts.push(1);
                            }
                        }
                    }
                    let mut max_points = 0;
                    let mut max_idx = 0;
                    for k in datamap_int_order(&keys) {
                        let v = counts[keys.iter().position(|&x| x == k).unwrap()];
                        if v > max_points {
                            max_points = v;
                            max_idx = k;
                        }
                    }
                    if max_idx != 0 {
                        let fp = res.value(res.first_parameter())?;
                        let mut sp = fp;
                        if an_idx == 1 {
                            sp.set_x(fp.x() - surf_period[0] * max_idx as f64);
                        } else {
                            sp.set_y(fp.y() - surf_period[1] * max_idx as f64);
                        }
                        res.translate(&Vec2d::from_points(&fp, &sp))?;
                        self.result.set_bspline(Some(Arc::new(Curve2d::BSpline(res))));
                    }
                }
                if self.result.get_type() == CurveType::Line {
                    let t1 = my_curve.first_parameter();
                    let t2 = my_curve.last_parameter();
                    if an_idx == 1 {
                        self.result.u_frame(t1, t2, surf_first_par[0], surf_period[0]);
                    } else {
                        self.result.v_frame(t1, t2, surf_first_par[1], surf_period[1]);
                    }
                }
            }
        }
        self.curve = Some(my_curve);
        Ok(())
    }

    /// FirstParameter: of the (possibly trimmed) 3D curve.
    pub fn first_parameter(&self) -> f64 {
        self.curve.as_ref().map(|c| c.first_parameter()).unwrap_or(0.0)
    }
    pub fn last_parameter(&self) -> f64 {
        self.curve.as_ref().map(|c| c.last_parameter()).unwrap_or(0.0)
    }
    pub fn get_tolerance(&self) -> f64 {
        self.tolerance
    }
    pub fn get_type(&self) -> CurveType {
        self.result.get_type()
    }
    pub fn is_done(&self) -> bool {
        self.result.is_done()
    }
    pub fn is_periodic(&self) -> bool {
        self.result.is_periodic()
    }
    pub fn projector(&self) -> &Projector {
        &self.result
    }
    pub fn line(&self) -> Result<Lin2d> {
        Ok(self.result.line()?)
    }
    pub fn circle(&self) -> Result<Circ2d> {
        Ok(self.result.circle()?)
    }
    pub fn ellipse(&self) -> Result<Elips2d> {
        Ok(self.result.ellipse()?)
    }
    pub fn hyperbola(&self) -> Result<Hypr2d> {
        Ok(self.result.hyperbola()?)
    }
    pub fn parabola(&self) -> Result<Parab2d> {
        Ok(self.result.parabola()?)
    }
    /// Bezier(): Standard_NoSuchObject unless the result is a Bezier curve; None for a null handle.
    pub fn bezier(&self) -> Result<Option<HCurve2d>> {
        if self.result.get_type() != CurveType::BezierCurve {
            return Err(Error::NoSuchObject("ProjLib_ProjectedCurve:Bezier"));
        }
        Ok(self.result.bezier().cloned())
    }
    /// BSpline(): Standard_NoSuchObject unless the result is a B-spline curve; None for a null handle.
    pub fn bspline(&self) -> Result<Option<HCurve2d>> {
        if self.result.get_type() != CurveType::BSplineCurve {
            return Err(Error::NoSuchObject("ProjLib_ProjectedCurve:BSpline"));
        }
        Ok(self.result.bspline().cloned())
    }

    /// The Geom2d curve of the result (the switch of GeomProjLib::Curve2d); Ok(None) for OCCT's null handle.
    pub fn geom2d(&self) -> Result<Option<HCurve2d>> {
        Ok(Some(match self.get_type() {
            CurveType::Line => Arc::new(Curve2d::Line(Line2d::from_lin2d(&self.line()?))),
            CurveType::Circle => Arc::new(Curve2d::Circle(Circle2d::from_circ2d(&self.circle()?))),
            CurveType::Ellipse => Arc::new(Curve2d::Ellipse(Ellipse2d::from_elips2d(&self.ellipse()?))),
            CurveType::Parabola => Arc::new(Curve2d::Parabola(Parabola2d::from_parab2d(&self.parabola()?))),
            CurveType::Hyperbola => Arc::new(Curve2d::Hyperbola(Hyperbola2d::from_hypr2d(&self.hyperbola()?))),
            CurveType::BezierCurve => match self.bezier()? {
                Some(b) => b,
                None => return Ok(None),
            },
            CurveType::BSplineCurve => match self.bspline()? {
                Some(b) => b,
                None => return Ok(None),
            },
            _ => return Ok(None),
        }))
    }

    /// Geom2dAdaptor::MakeCurve(*this): the Geom2d curve, trimmed to the 3D curve's range when it differs.
    pub fn make_curve(&self) -> Result<HCurve2d> {
        let c2d: HCurve2d = match self.get_type() {
            CurveType::OffsetCurve => return Err(Error::Domain("Geom2dAdaptor::MakeCurve, Not Geom2dAdaptor_Curve")),
            CurveType::OtherCurve => return Err(Error::Domain("Geom2dAdaptor::MakeCurve, OtherCurve")),
            _ => self.geom2d()?.ok_or(Error::NullObject("Geom2dAdaptor::MakeCurve: null curve"))?,
        };
        let (hf, hl) = (self.first_parameter(), self.last_parameter());
        let (cf, cl) = (c2d.first_parameter(), c2d.last_parameter());
        if hf != cf || hl != cl {
            let t = if c2d.is_periodic() || (hf >= cf && hl <= cl) {
                TrimmedCurve2d::new(c2d, hf, hl, true, false)?
            } else {
                let tf = if hf < cf { cf } else { hf };
                let tl = if cl < hl { cl } else { hl };
                TrimmedCurve2d::new(c2d, tf, tl, true, true)?
            };
            return Ok(Arc::new(Curve2d::Trimmed(t)));
        }
        Ok(c2d)
    }
}

#[allow(dead_code)]
fn _unused() -> f64 {
    cmin(0., 1.)
}

/// The Init of the analytic projectors: OtherCurve, not done.
fn proj_init() -> Projector {
    let mut p = Projector::default();
    p.set_type(CurveType::OtherCurve);
    p
}

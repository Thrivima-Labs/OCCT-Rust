//! ProjLib_ProjectOnPlane (ModelingData/TKGeomBase/ProjLib/ProjLib_ProjectOnPlane.cxx): the projection of a 3D curve
//! onto a plane along a direction, as a 3D curve. Lines, conics, Bezier and B-spline curves are projected exactly
//! (OCCT's closed forms); OCCT's approximation branches (PerformApprox, BuildByApprox, the parabola/hyperbola "by
//! apex" fits) are not ported and return `Err(NotImplemented)`.
//!
//! Also GeomLib_Tool::Parameter (TKGeomBase/GeomLib/GeomLib_Tool.cxx), which the circle and ellipse branches use.

use std::sync::Arc;

use occt_bspl::bsplclib;
use occt_geom::{
    BSplineCurve, Circle, Curve, CurveType, Ellipse, GeomAdaptorCurve, GeomCurve, HCurve, Hyperbola, Line, Parabola, TrimmedCurve,
};
use occt_gp::{
    elclib, precision, Ax1, Ax2, Ax3, Circ, Dir, Elips, Hypr, Lin, Parab, Pnt, Trsf, Trsf2d, Vec3,
};
use occt_math::{Jacobi, Matrix};

use crate::ext_pc::ExtPC;
use crate::ext_pelc::ExtPElC;
use crate::{Error, Result};

/// ProjectPnt (static in ProjLib_ProjectOnPlane.cxx)
#[inline]
pub fn project_pnt(plane: &Ax3, dir: &Dir, point: &Pnt) -> Pnt {
    let po = Vec3::from_points(point, plane.location());
    let mut alpha = po.dot(&Vec3::from_dir(plane.direction()));
    alpha /= dir.dot(plane.direction());
    let mut p = Pnt::default();
    p.set_xyz(point.xyz() + alpha * dir.xyz());
    p
}

/// ProjectVec (static in ProjLib_ProjectOnPlane.cxx). In OCCT `TheDir * Z` (gp_Dir * gp_Vec) converts Z back to a
/// gp_Dir, renormalizing it, before the dot product: kept, as it changes the last bits.
#[inline]
pub fn project_vec(plane: &Ax3, dir: &Dir, v: &Vec3) -> Vec3 {
    let mut d = *v;
    let z = Vec3::from_dir(plane.direction());
    let zd = Dir::from_vec(z).expect("unit vector");
    d -= ((v.dot(&z)) / dir.dot(&zd)) * Vec3::from_dir(dir);
    d
}

/// GeomLib_Tool::Parameter(Curve, Point, MaxDist, U): the parameter of the extremum nearest to Point (through
/// Extrema_ExtPC on the whole curve), if within MaxDist. U is 0 when it fails, as OCCT leaves it.
pub fn geomlib_tool_parameter(curve: &HCurve, point: &Pnt, max_dist: f64) -> Result<(bool, f64)> {
    let tol = max_dist * max_dist;
    match &**curve {
        Curve::Circle(c) => {
            let mut ext = ExtPElC::new();
            let circ = c.circ();
            let uinf = 0.0;
            let usup = std::f64::consts::TAU;
            ext.perform_circ(point, &circ, precision::confusion(), uinf, usup)?;
            if !ext.is_done() {
                return Ok((false, 0.0));
            }
            let tolu = precision::confusion() / circ.radius().max(precision::confusion());
            let mut imin = 0;
            let mut dist2_min = f64::MAX;
            let mut best_u = 0.0;
            for i in 1..=ext.nb_ext()? {
                let mut u = ext.point(i)?.parameter();
                u = elclib::in_period(u, uinf, uinf + std::f64::consts::TAU);
                if u >= uinf - tolu && u <= usup + tolu {
                    let d = ext.square_distance(i)?;
                    if d < dist2_min {
                        imin = i;
                        dist2_min = d;
                        best_u = u;
                    }
                }
            }
            return if imin != 0 && dist2_min <= tol {
                Ok((true, best_u))
            } else {
                Ok((false, 0.0))
            };
        }
        Curve::Line(l) => {
            let mut ext = ExtPElC::new();
            let lin = l.lin();
            ext.perform_lin(point, &lin, precision::confusion(), -precision::infinite(), precision::infinite());
            if !ext.is_done() || ext.nb_ext()? <= 0 {
                return Ok((false, 0.0));
            }
            let d = ext.square_distance(1)?;
            return if d <= tol {
                Ok((true, ext.point(1)?.parameter()))
            } else {
                Ok((false, 0.0))
            };
        }
        _ => {}
    }
    let gac = GeomAdaptorCurve::new(curve)?;
    let ext = ExtPC::new(point, &gac, 1.0e-10)?;
    if !ext.is_done() {
        return Ok((false, 0.0));
    }
    let n = ext.nb_ext()?;
    if n <= 0 {
        return Ok((false, 0.0));
    }
    let mut imin = 0;
    let mut dist2_min = f64::MAX;
    for i in 1..=n {
        let d = ext.square_distance(i)?;
        if d < dist2_min {
            imin = i;
            dist2_min = d;
        }
    }
    if imin != 0 && dist2_min <= tol {
        Ok((true, ext.point(imin)?.parameter()))
    } else {
        Ok((false, 0.0))
    }
}

/// ProjLib_ProjectOnPlane.
#[derive(Clone, Debug)]
pub struct ProjectOnPlane {
    curve: GeomAdaptorCurve,
    plane: Ax3,
    direction: Dir,
    keep_param: bool,
    first_par: f64,
    last_par: f64,
    tolerance: f64,
    ty: CurveType,
    /// myResult: an adaptor on `result_geom`.
    result: Option<GeomAdaptorCurve>,
    result_geom: Option<HCurve>,
    is_approx: bool,
}

impl ProjectOnPlane {
    /// ProjLib_ProjectOnPlane(Pl, D) followed by Load(C, Tolerance, KeepParametrization).
    pub fn new(plane: &Ax3, dir: &Dir, c: &GeomAdaptorCurve, tolerance: f64, keep_param: bool) -> Result<Self> {
        let mut p = ProjectOnPlane {
            curve: c.clone(),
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
        };
        p.load(tolerance, keep_param)?;
        Ok(p)
    }

    /// ProjLib_ProjectOnPlane(Pl): the direction is the plane's normal.
    pub fn along_normal(plane: &Ax3, c: &GeomAdaptorCurve, tolerance: f64, keep_param: bool) -> Result<Self> {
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

    fn pp(&self, p: &Pnt) -> Pnt {
        project_pnt(&self.plane, &self.direction, p)
    }
    fn pv(&self, v: &Vec3) -> Vec3 {
        project_vec(&self.plane, &self.direction, v)
    }

    /// Load(C, Tolerance, KeepParametrization) on the curve given at construction.
    fn load(&mut self, tolerance: f64, keep_param: bool) -> Result<()> {
        self.ty = CurveType::OtherCurve;
        self.is_approx = false;
        self.tolerance = tolerance;
        self.keep_param = keep_param;
        let c = self.curve.clone();
        let ty = c.get_type();
        match ty {
            CurveType::Line => {
                let l = c.line()?;
                let xc = self.pv(&Vec3::from_dir(l.direction()));
                if xc.magnitude() < precision::confusion() {
                    // Line orthogonal to the plane: a degenerate degree-1 B-spline.
                    self.ty = CurveType::BSplineCurve;
                    let p = self.pp(l.location());
                    let bsp = BSplineCurve::new(vec![p, p], vec![c.first_parameter(), c.last_parameter()], vec![2, 2], 1, false)?;
                    self.set_result(bsp.into(), None)?;
                } else if (xc.magnitude() - 1.0).abs() < precision::confusion() {
                    self.ty = CurveType::Line;
                    let p = self.pp(l.location());
                    self.first_par = c.first_parameter();
                    self.last_par = c.last_parameter();
                    let a_line = Lin::from_pnt_dir(p, Dir::from_vec(xc)?);
                    self.set_result(Line::from_lin(&a_line).into(), Some((c.first_parameter(), c.last_parameter())))?;
                } else {
                    self.ty = CurveType::Line;
                    let p = self.pp(l.location());
                    let a_line = Lin::from_pnt_dir(p, Dir::from_vec(xc)?);
                    let udeb = c.first_parameter();
                    let ufin = c.last_parameter();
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
                        // GeomConvert::CurveToBSplineCurve(Geom_TrimmedCurve(line, First, Last)): the degree-1
                        // B-spline between the end points, then reparametrized to the source curve's range.
                        let line: Curve = Line::from_lin(&a_line).into();
                        let tc = TrimmedCurve::with_defaults(line, self.first_par, self.last_par)?;
                        let (u1, u2) = (tc.first_parameter(), tc.last_parameter());
                        let pdeb = tc.start_point()?;
                        let pfin = tc.end_point()?;
                        let mut bsp = BSplineCurve::new(vec![pdeb, pfin], vec![u1, u2], vec![2, 2], 1, false)?;
                        let mut knots = bsp.knots().to_vec();
                        bsplclib::reparametrize(c.first_parameter(), c.last_parameter(), &mut knots);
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
                self.load_circle_ellipse(&c, &axis, r1, r2)?;
            }
            CurveType::Parabola => {
                let parab = c.parabola()?;
                let axe_ref = *parab.position();
                let xc = self.pv(&Vec3::from_dir(axe_ref.x_direction()));
                let yc = self.pv(&Vec3::from_dir(axe_ref.y_direction()));
                let p = self.pp(axe_ref.location());
                self.is_approx = false;
                if (yc.magnitude() - 1.0).abs() < precision::confusion() && xc.magnitude() < precision::confusion() {
                    // OCCT builds a line here but then trims a null parabola handle (a crash in OCCT 8.0.2).
                    return Err(Error::NotImplemented("ProjLib_ProjectOnPlane: parabola projected to a line (OCCT dereferences a null handle)"));
                } else if xc.is_normal(&yc, precision::angular())? {
                    self.ty = CurveType::Parabola;
                    let f = parab.focal() / xc.magnitude();
                    let n = Dir::from_vec(xc.crossed(&yc))?;
                    let pr = Parab::new(Ax2::new(p, n, Dir::from_vec(xc)?)?, f)?;
                    let g: Curve = Parabola::from_parab(&pr).into();
                    self.get_trimmed_result(g)?;
                } else {
                    return Err(Error::NotImplemented("ProjLib_ProjectOnPlane: parabola by apex / approximation"));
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
                let h = if xc.magnitude() < precision::confusion() {
                    let x = Dir::from_vec(yc)?.crossed(&z)?;
                    Hypr::new(Ax2::new(p, z, x)?, 0.0, ar2 * yc.magnitude())?
                } else if yc.magnitude() < precision::confusion() {
                    Hypr::new(Ax2::new(p, z, Dir::from_vec(xc)?)?, ar1 * xc.magnitude(), 0.0)?
                } else if xc.is_normal(&yc, precision::angular())? {
                    Hypr::new(
                        Ax2::new(p, Dir::from_vec(xc.crossed(&yc))?, Dir::from_vec(xc)?)?,
                        ar1 * xc.magnitude(),
                        ar2 * yc.magnitude(),
                    )?
                } else {
                    return Err(Error::NotImplemented("ProjLib_ProjectOnPlane: hyperbola by apex / approximation"));
                };
                self.ty = CurveType::Hyperbola;
                let g: Curve = Hyperbola::from_hypr(&h).into();
                self.get_trimmed_result(g)?;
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
                return Err(Error::NotImplemented("ProjLib_ProjectOnPlane: approximation of offset/other curves"));
            }
        }
        Ok(())
    }

    fn load_circle_ellipse(&mut self, c: &GeomAdaptorCurve, axis: &Ax2, r1: f64, r2: f64) -> Result<()> {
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
            return Err(Error::NotImplemented("ProjLib_ProjectOnPlane: PerformApprox"));
        }
        if is_circle || is_ellipse {
            let g = result_curve.expect("circle or ellipse");
            self.set_result(g, None)?;
            if !self.keep_param {
                let h = self.result_geom.clone().expect("result");
                let par_first = c.first_parameter();
                let par_last = c.last_parameter();
                let pnt_first = self.pp(&c.value(par_first)?);
                let pnt_last = self.pp(&c.value(par_last)?);
                self.first_par = geomlib_tool_parameter(&h, &pnt_first, precision::confusion())?.1;
                self.last_par = geomlib_tool_parameter(&h, &pnt_last, precision::confusion())?.1;
                let period = self.result.as_ref().expect("result").period()?;
                while self.last_par <= self.first_par {
                    self.last_par += period;
                }
            }
        }
        Ok(())
    }

    /// GetTrimmedResult(theProjCurve): the parameters of the projected end points on the line/parabola/hyperbola.
    fn get_trimmed_result(&mut self, g: Curve) -> Result<()> {
        self.first_par = g.first_parameter();
        self.last_par = g.last_parameter();
        let c = &self.curve;
        if !precision::is_infinite(c.first_parameter()) {
            let p = self.pp(&c.value(c.first_parameter())?);
            self.first_par = self.param_on(&g, &p)?;
        }
        if !precision::is_infinite(c.last_parameter()) {
            let p = self.pp(&c.value(c.last_parameter())?);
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

    pub fn get_plane(&self) -> &Ax3 {
        &self.plane
    }
    pub fn get_direction(&self) -> &Dir {
        &self.direction
    }
    pub fn get_curve(&self) -> &GeomAdaptorCurve {
        &self.curve
    }
    /// GetResult: the adaptor on the projected geometry.
    pub fn get_result(&self) -> Option<&GeomAdaptorCurve> {
        self.result.as_ref()
    }
    /// The projected geometry (the curve myResult was loaded with).
    pub fn result_curve(&self) -> Option<&HCurve> {
        self.result_geom.as_ref()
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
    /// Bezier(): the projected Bezier curve (the geometry of myResult).
    pub fn bezier(&self) -> Result<HCurve> {
        if self.ty != CurveType::BezierCurve {
            return Err(Error::NoSuchObject("ProjLib_ProjectOnPlane:Bezier"));
        }
        Ok(self.result_geom.clone().expect("result"))
    }
    /// BSpline(): the projected B-spline curve (the geometry of myResult).
    pub fn bspline(&self) -> Result<HCurve> {
        if self.ty != CurveType::BSplineCurve {
            return Err(Error::NoSuchObject("ProjLib_ProjectOnPlane:BSpline"));
        }
        Ok(self.result_geom.clone().expect("result"))
    }
}

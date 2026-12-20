//! The 2D point/curve extrema the classifiers need, private to this crate until occt-extrema has a 2D instance:
//! - Extrema_Curve2dTool (Extrema_Curve2dTool.hxx/.cxx) as the trait [`Curve2dTool`] on Geom2dAdaptor_Curve;
//! - Extrema_POnCurv2d ([`POnCurv2d`]);
//! - Extrema_ExtPElC2d (Extrema_ExtPElC2d.cxx) ([`ExtPElC2d`]);
//! - Geom2dAPI_ProjectPointOnCurve (Geom2dAPI_ProjectPointOnCurve.cxx) ([`ProjectPointOnCurve2d`]).
//!
//! Extrema_ExtPC2d itself is in `ext_pc2d.rs`.

use std::f64::consts::PI;

use occt_geom::geom2d::{BSplineCurve2d, BezierCurve2d, HCurve2d};
use occt_geom::{CurveType, Geom2dAdaptorCurve, Shape};
use occt_gp::{elclib, precision, Circ2d, Dir2d, Elips2d, Hypr2d, Lin2d, Parab2d, Pnt2d, Vec2d};
use occt_math::{DirectPolynomialRoots, TrigonometricFunctionRoots};

use crate::ext_pc2d::ExtPC2d;
use crate::{Error, Result};

/// Extrema_Curve2dTool over an Adaptor2d_Curve2d (here a Geom2dAdaptor_Curve).
pub trait Curve2dTool {
    fn first_parameter(&self) -> f64;
    fn last_parameter(&self) -> f64;
    fn get_type(&self) -> CurveType;
    fn nb_intervals(&self, s: Shape) -> Result<i32>;
    fn intervals(&self, s: Shape) -> Result<Vec<f64>>;
    /// Extrema_Curve2dTool::IsPeriodic is the adaptor's (no circle/ellipse special case, unlike 3D).
    fn is_periodic(&self) -> Result<bool>;
    fn period(&self) -> Result<f64>;
    fn resolution(&self, r3d: f64) -> f64;
    fn value(&self, u: f64) -> Result<Pnt2d>;
    fn d1(&self, u: f64) -> Result<(Pnt2d, Vec2d)>;
    fn d2(&self, u: f64) -> Result<(Pnt2d, Vec2d, Vec2d)>;
    fn dn(&self, u: f64, n: i32) -> Result<Vec2d>;
    fn line(&self) -> Result<Lin2d>;
    fn circle(&self) -> Result<Circ2d>;
    fn ellipse(&self) -> Result<Elips2d>;
    fn hyperbola(&self) -> Result<Hypr2d>;
    fn parabola(&self) -> Result<Parab2d>;
    fn bezier(&self) -> Result<&BezierCurve2d>;
    fn bspline(&self) -> Result<&BSplineCurve2d>;
    /// GCPnts_TangentialDeflection(C, AngularDeflection, CurvatureDeflection, MinimumOfPoints, UTol, MinLen)
    /// parameters, for Extrema_Curve2dTool::DeflCurvIntervals.
    fn tangential_parameters(&self, _ang: f64, _defl: f64, _min_pts: i32, _utol: f64, _min_len: f64) -> Result<Vec<f64>> {
        Err(crate::Error::NotImplemented("GCPnts_TangentialDeflection on this 2D curve tool"))
    }
}

impl Curve2dTool for Geom2dAdaptorCurve {
    fn tangential_parameters(&self, ang: f64, defl: f64, min_pts: i32, utol: f64, min_len: f64) -> Result<Vec<f64>> {
        let g = crate::gcpnts_td::TangentialDeflection::new_all(self, ang, defl, min_pts, utol, min_len)?;
        Ok(g.parameters().to_vec())
    }
    #[inline]
    fn first_parameter(&self) -> f64 {
        Geom2dAdaptorCurve::first_parameter(self)
    }
    #[inline]
    fn last_parameter(&self) -> f64 {
        Geom2dAdaptorCurve::last_parameter(self)
    }
    #[inline]
    fn get_type(&self) -> CurveType {
        Geom2dAdaptorCurve::get_type(self)
    }
    fn nb_intervals(&self, s: Shape) -> Result<i32> {
        Ok(Geom2dAdaptorCurve::nb_intervals(self, s)?)
    }
    fn intervals(&self, s: Shape) -> Result<Vec<f64>> {
        Ok(Geom2dAdaptorCurve::intervals(self, s)?)
    }
    fn is_periodic(&self) -> Result<bool> {
        Ok(Geom2dAdaptorCurve::is_periodic(self)?)
    }
    fn period(&self) -> Result<f64> {
        Ok(Geom2dAdaptorCurve::period(self)?)
    }
    fn resolution(&self, r3d: f64) -> f64 {
        Geom2dAdaptorCurve::resolution(self, r3d)
    }
    #[inline]
    fn value(&self, u: f64) -> Result<Pnt2d> {
        Ok(Geom2dAdaptorCurve::value(self, u)?)
    }
    #[inline]
    fn d1(&self, u: f64) -> Result<(Pnt2d, Vec2d)> {
        let r = Geom2dAdaptorCurve::d1(self, u)?;
        Ok((r.p, r.d1))
    }
    #[inline]
    fn d2(&self, u: f64) -> Result<(Pnt2d, Vec2d, Vec2d)> {
        let r = Geom2dAdaptorCurve::d2(self, u)?;
        Ok((r.p, r.d1, r.d2))
    }
    fn dn(&self, u: f64, n: i32) -> Result<Vec2d> {
        Ok(Geom2dAdaptorCurve::dn(self, u, n)?)
    }
    fn line(&self) -> Result<Lin2d> {
        Ok(Geom2dAdaptorCurve::line(self)?)
    }
    fn circle(&self) -> Result<Circ2d> {
        Ok(Geom2dAdaptorCurve::circle(self)?)
    }
    fn ellipse(&self) -> Result<Elips2d> {
        Ok(Geom2dAdaptorCurve::ellipse(self)?)
    }
    fn hyperbola(&self) -> Result<Hypr2d> {
        Ok(Geom2dAdaptorCurve::hyperbola(self)?)
    }
    fn parabola(&self) -> Result<Parab2d> {
        Ok(Geom2dAdaptorCurve::parabola(self)?)
    }
    fn bezier(&self) -> Result<&BezierCurve2d> {
        Geom2dAdaptorCurve::bezier(self).ok_or(Error::NoSuchObject("Geom2dAdaptor_Curve::Bezier"))
    }
    fn bspline(&self) -> Result<&BSplineCurve2d> {
        Geom2dAdaptorCurve::bspline(self).ok_or(Error::NoSuchObject("Geom2dAdaptor_Curve::BSpline"))
    }
}

/// Extrema_POnCurv2d
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct POnCurv2d {
    u: f64,
    p: Pnt2d,
}

impl POnCurv2d {
    #[inline]
    pub fn new(u: f64, p: Pnt2d) -> POnCurv2d {
        POnCurv2d { u, p }
    }
    #[inline]
    pub fn parameter(&self) -> f64 {
        self.u
    }
    #[inline]
    pub fn value(&self) -> Pnt2d {
        self.p
    }
}

/// Extrema_ExtPElC2d: up to 4 extrema of the distance between a point and a 2D line or conic.
#[derive(Clone, Debug)]
pub struct ExtPElC2d {
    done: bool,
    nb_ext: usize,
    sq_dist: [f64; 4],
    is_min: [bool; 4],
    point: [POnCurv2d; 4],
}

impl Default for ExtPElC2d {
    fn default() -> Self {
        Self::new()
    }
}

impl ExtPElC2d {
    pub fn new() -> ExtPElC2d {
        ExtPElC2d { done: false, nb_ext: 0, sq_dist: [f64::MAX; 4], is_min: [false; 4], point: Default::default() }
    }

    /// Perform(P, gp_Lin2d, Tol, Uinf, Usup): always done (unlike the 3D line case).
    pub fn perform_lin(&mut self, p: &Pnt2d, l: &Lin2d, tol: f64, uinf: f64, usup: f64) {
        self.done = true;
        self.nb_ext = 0;
        let v1 = Vec2d::from_dir(l.direction());
        let or = *l.location();
        let v = Vec2d::from_points(&or, p);
        let my_dist = v1.dot(&v);
        if my_dist >= uinf - tol && my_dist <= usup + tol {
            self.nb_ext = 1;
            let my_p = or.translated(&v1.multiplied(my_dist));
            self.sq_dist[0] = p.square_distance(&my_p);
            self.point[0] = POnCurv2d::new(my_dist, my_p);
            self.is_min[0] = true;
        }
    }

    /// Perform(P, gp_Circ2d, Tol, Uinf, Usup): not done when P is the centre.
    pub fn perform_circ(&mut self, p: &Pnt2d, c: &Circ2d, tol: f64, uinf: f64, usup: f64) -> Result<()> {
        let oc = *c.location();
        self.nb_ext = 0;
        if oc.is_equal(p, precision::confusion()) {
            self.done = false;
            return Ok(());
        }
        self.done = true;
        let v = Dir2d::from_vec(&Vec2d::from_points(p, &oc))?;
        let radius = c.radius();
        let mut p1 = oc.translated(&Vec2d::from_dir(&v).multiplied(radius));
        let mut u1 = elclib::parameter_circ2d(c, &p1);
        let mut u2 = u1 + PI;
        let mut p2 = oc.translated(&Vec2d::from_dir(&v).multiplied(-radius));
        // AdjustPeriodic writes both its outputs: the second call sees the first's myuinf.
        let (myuinf, a1) = elclib::adjust_periodic(uinf, uinf + 2.0 * PI, precision::p_confusion(), uinf, u1);
        u1 = a1;
        let (_, a2) = elclib::adjust_periodic(uinf, uinf + 2.0 * PI, precision::p_confusion(), myuinf, u2);
        u2 = a2;
        let xd = c.x_axis().direction().xy();
        let yd = c.y_axis().direction().xy();
        if (u1 - 2.0 * PI - uinf) < tol && (u1 - 2.0 * PI - uinf) > -tol {
            u1 = uinf;
            let (s, co) = elclib::sin_cos(u1);
            p1 = Pnt2d::new(oc.x() + radius * (co * xd.x() + s * yd.x()), oc.y() + radius * (co * xd.y() + s * yd.y()));
        }
        if (u2 - 2.0 * PI - uinf) < tol && (u2 - 2.0 * PI - uinf) > -tol {
            u2 = uinf;
            let (s, co) = elclib::sin_cos(u2);
            p2 = Pnt2d::new(oc.x() + radius * (co * xd.x() + s * yd.x()), oc.y() + radius * (co * xd.y() + s * yd.y()));
        }
        if (uinf - u1) < tol && (u1 - usup) < tol {
            self.sq_dist[0] = p.square_distance(&p1);
            self.point[0] = POnCurv2d::new(u1, p1);
            self.is_min[0] = true;
            self.nb_ext += 1;
        }
        if (uinf - u2) < tol && (u2 - usup) < tol {
            let n = self.nb_ext;
            self.sq_dist[n] = p.square_distance(&p2);
            self.point[n] = POnCurv2d::new(u2, p2);
            self.is_min[n] = true;
            self.nb_ext += 1;
        }
        Ok(())
    }

    /// Perform(P, gp_Elips2d, Tol, Uinf, Usup). IsMin is `NoSol == 0` in OCCT, so always false.
    pub fn perform_elips(&mut self, p: &Pnt2d, e: &Elips2d, tol: f64, uinf: f64, usup: f64) -> Result<()> {
        self.done = false;
        self.nb_ext = 0;
        let or = *e.location();
        let a = e.major_radius();
        let b = e.minor_radius();
        let v = Vec2d::from_points(&or, p);
        if or.is_equal(p, precision::confusion()) && (a - b).abs() <= tol {
            return Ok(());
        }
        let x = v.dot(&Vec2d::from_dir(e.x_axis().direction()));
        let y = v.dot(&Vec2d::from_dir(e.y_axis().direction()));
        let sol = TrigonometricFunctionRoots::new(0.0, (b * b - a * a) / 2.0, -b * y, a * x, 0.0, uinf, usup);
        if !sol.is_done() {
            return Ok(());
        }
        let nb_sol = sol.nb_solutions()?;
        self.nb_ext = 0;
        for no_sol in 1..=nb_sol {
            let us = sol.value(no_sol)?;
            let cu = elclib::value_elips2d(us, e);
            let n = self.nb_ext;
            self.sq_dist[n] = cu.square_distance(p);
            self.is_min[n] = false;
            self.point[n] = POnCurv2d::new(us, cu);
            self.nb_ext += 1;
        }
        self.done = true;
        Ok(())
    }

    /// Perform(P, gp_Hypr2d, Tol, Uinf, Usup)
    pub fn perform_hypr(&mut self, p: &Pnt2d, h: &Hypr2d, tol: f64, uinf: f64, usup: f64) -> Result<()> {
        let o = *h.location();
        self.done = false;
        self.nb_ext = 0;
        let r = h.major_radius();
        let rr = h.minor_radius();
        let opp = Vec2d::from_points(&o, p);
        let tol2 = tol * tol;
        let x = opp.dot(&Vec2d::from_dir(h.x_axis().direction()));
        let y = opp.dot(&Vec2d::from_dir(h.y_axis().direction()));
        let c1 = (r * r + rr * rr) / 4.0;
        let sol = DirectPolynomialRoots::quartic(c1, -(x * r + y * rr) / 2.0, 0.0, (x * r - y * rr) / 2.0, -c1);
        if !sol.is_done() {
            return Ok(());
        }
        let nb_sol = sol.nb_solutions();
        let mut tb_ext = [Pnt2d::default(); 4];
        for no_sol in 1..=nb_sol {
            let vs = sol.value(no_sol)?;
            if vs > 0.0 {
                let us = vs.ln();
                if us >= uinf && us <= usup {
                    let cu = elclib::value_hypr2d(us, h);
                    let deja = tb_ext[..self.nb_ext].iter().any(|t| t.square_distance(&cu) < tol2);
                    if !deja {
                        let n = self.nb_ext;
                        tb_ext[n] = cu;
                        self.sq_dist[n] = cu.square_distance(p);
                        self.is_min[n] = false;
                        self.point[n] = POnCurv2d::new(us, cu);
                        self.nb_ext += 1;
                    }
                }
            }
        }
        self.done = true;
        Ok(())
    }

    /// Perform(P, gp_Parab2d, Tol, Uinf, Usup)
    pub fn perform_parab(&mut self, p: &Pnt2d, c: &Parab2d, tol: f64, uinf: f64, usup: f64) -> Result<()> {
        self.done = false;
        self.nb_ext = 0;
        let o = *c.location();
        let tol2 = tol * tol;
        let f = c.focal();
        let opp = Vec2d::from_points(&o, p);
        let x = opp.dot(&Vec2d::from_dir(c.mirror_axis().direction()));
        let y = opp.dot(&Vec2d::from_dir(c.axis().y_direction()));
        let sol = DirectPolynomialRoots::cubic(1.0 / (4.0 * f), 0.0, 2.0 * f - x, -2.0 * f * y);
        if !sol.is_done() {
            return Ok(());
        }
        let nb_sol = sol.nb_solutions();
        let mut tb_ext = [Pnt2d::default(); 3];
        for no_sol in 1..=nb_sol {
            let us = sol.value(no_sol)?;
            if us >= uinf && us <= usup {
                let cu = elclib::value_parab2d(us, c);
                let deja = tb_ext[..self.nb_ext].iter().any(|t| t.square_distance(&cu) < tol2);
                if !deja {
                    let n = self.nb_ext;
                    tb_ext[n] = cu;
                    self.sq_dist[n] = cu.square_distance(p);
                    self.is_min[n] = false;
                    self.point[n] = POnCurv2d::new(us, cu);
                    self.nb_ext += 1;
                }
            }
        }
        self.done = true;
        Ok(())
    }

    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn nb_ext(&self) -> Result<i32> {
        if !self.done {
            return Err(Error::NotDone("Extrema_ExtPElC2d::NbExt"));
        }
        Ok(self.nb_ext as i32)
    }
    fn check(&self, n: i32) -> Result<usize> {
        if n < 1 || n > self.nb_ext()? {
            return Err(Error::OutOfRange("Extrema_ExtPElC2d"));
        }
        Ok(n as usize - 1)
    }
    pub fn square_distance(&self, n: i32) -> Result<f64> {
        Ok(self.sq_dist[self.check(n)?])
    }
    pub fn is_min(&self, n: i32) -> Result<bool> {
        Ok(self.is_min[self.check(n)?])
    }
    pub fn point(&self, n: i32) -> Result<POnCurv2d> {
        Ok(self.point[self.check(n)?])
    }
}

/// Geom2dAPI_ProjectPointOnCurve (Init(P, Curve, Umin, Usup)).
#[derive(Clone, Debug, Default)]
pub struct ProjectPointOnCurve2d {
    is_done: bool,
    index: i32,
    nb: i32,
    sq_dist: Vec<f64>,
    points: Vec<POnCurv2d>,
}

impl ProjectPointOnCurve2d {
    /// Init(P, Curve, Umin, Usup)
    pub fn init(p: &Pnt2d, curve: &HCurve2d, umin: f64, usup: f64) -> Result<Self> {
        let c = Geom2dAdaptorCurve::with_bounds(curve, umin, usup)?;
        let ext = ExtPC2d::with_range(p, &c, umin, usup, 1.0e-10)?;
        let mut r = ProjectPointOnCurve2d { is_done: ext.is_done(), index: 0, ..Default::default() };
        if r.is_done {
            r.nb = ext.nb_ext()?;
            if r.nb > 0 {
                // Index of the smallest distance (first one in case of ties).
                let mut dist2min = ext.square_distance(1)?;
                r.index = 1;
                for i in 2..=r.nb {
                    let d = ext.square_distance(i)?;
                    if d < dist2min {
                        dist2min = d;
                        r.index = i;
                    }
                }
                for i in 1..=r.nb {
                    r.sq_dist.push(ext.square_distance(i)?);
                    r.points.push(ext.point(i)?);
                }
            }
        }
        Ok(r)
    }

    /// NbPoints: 0 when the extrema failed.
    pub fn nb_points(&self) -> i32 {
        if self.is_done {
            self.nb
        } else {
            0
        }
    }
    pub fn nearest_point(&self) -> Result<Pnt2d> {
        if self.index < 1 {
            return Err(Error::OutOfRange("Geom2dAPI_ProjectPointOnCurve::NearestPoint"));
        }
        Ok(self.points[self.index as usize - 1].value())
    }
    pub fn lower_distance(&self) -> Result<f64> {
        if self.index < 1 {
            return Err(Error::OutOfRange("Geom2dAPI_ProjectPointOnCurve::LowerDistance"));
        }
        Ok(self.sq_dist[self.index as usize - 1].sqrt())
    }
}

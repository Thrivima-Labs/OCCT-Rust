//! Port of `IntTools_BeanFaceIntersector.{hxx,cxx}` (OCCT 8.0.2).

use std::collections::HashMap;

use occt_bnd::BndBox;
use occt_brepadaptor::{BRepAdaptorCurve, BRepAdaptorSurface, CurveAdaptor, SurfaceAdaptor};
use occt_extrema::geom_api::ProjectPointOnCurve;
use occt_extrema2::bnd_surface;
use occt_extrema2::curve::AdCurve;
use occt_extrema2::ext_cs::ExtCS;
use occt_extrema2::gen_ext_cs::GenExtCS;
use occt_extrema2::gen_locate_ext_ps::GenLocateExtPS;
use occt_extrema2::int_cs::HInter;
use occt_geom::{CurveType, GeomAdaptorCurve, GeomCurve, GeomSurface, HSurface, Surface, SurfaceType};
use occt_geomint::geom_int::adjust_periodic;
use occt_gp::{elclib, elslib, precision, Ax1, Lin, Pnt, Vec3};
use occt_topo::brep::tool as bt;
use occt_topo::{Edge, Face};

use crate::bnd_curve_helper::add_curve_adaptor_range;
use crate::context::Context;
use crate::error::Result;
use crate::helpers::{cmax, cmin};
use crate::marked_range_set::MarkedRangeSet;
use crate::range::Range;
use crate::range_sample::{
    CurveRangeLocalizeData, CurveRangeSample, SurfaceRangeLocalizeData, SurfaceRangeSample,
};
use crate::tools::Tools;

/// Computes ranges of parameters on the curve of a bean (edge part) that lie on the surface
/// of a face within edge and face tolerances (`IntTools_BeanFaceIntersector`).
pub struct BeanFaceIntersector {
    my_curve: Option<BRepAdaptorCurve>,
    my_surface: Option<BRepAdaptorSurface>,
    my_trsf_surface: Option<HSurface>,
    my_first_parameter: f64,
    my_last_parameter: f64,
    my_u_min: f64,
    my_u_max: f64,
    my_v_min: f64,
    my_v_max: f64,
    my_bean_tolerance: f64,
    my_face_tolerance: f64,
    my_curve_resolution: f64,
    my_criteria: f64,
    my_range_manager: MarkedRangeSet,
    my_results: Vec<Range>,
    my_is_done: bool,
    my_min_sq_distance: f64,
}

impl Default for BeanFaceIntersector {
    fn default() -> Self {
        Self::new()
    }
}

impl BeanFaceIntersector {
    pub fn new() -> Self {
        Self {
            my_curve: None,
            my_surface: None,
            my_trsf_surface: None,
            my_first_parameter: 0.0,
            my_last_parameter: 0.0,
            my_u_min: 0.0,
            my_u_max: 0.0,
            my_v_min: 0.0,
            my_v_max: 0.0,
            my_bean_tolerance: 0.0,
            my_face_tolerance: 0.0,
            my_curve_resolution: precision::p_confusion(),
            my_criteria: precision::confusion(),
            my_range_manager: MarkedRangeSet::new(),
            my_results: Vec::new(),
            my_is_done: false,
            my_min_sq_distance: f64::MAX,
        }
    }

    pub fn from_edge_face(edge: &Edge, face: &Face, ctx: &mut Context) -> Result<Self> {
        let mut s = Self::new();
        s.init_edge_face(edge, face, ctx)?;
        Ok(s)
    }

    pub fn from_adaptors(
        curve: BRepAdaptorCurve,
        surface: BRepAdaptorSurface,
        bean_tol: f64,
        face_tol: f64,
    ) -> Result<Self> {
        let mut s = Self::new();
        s.init_adaptors(curve, surface, bean_tol, face_tol)?;
        Ok(s)
    }

    pub fn init_edge_face(&mut self, edge: &Edge, face: &Face, ctx: &mut Context) -> Result<()> {
        let bac = BRepAdaptorCurve::new(edge)?;
        let bas = ctx.surface_adaptor(face)?.clone();
        let sa = bas.to_surface();
        let bean_tol = bt::tolerance_edge(edge);
        let face_tol = bt::tolerance_face(face);
        let criteria = bean_tol + face_tol + precision::confusion();
        let ca = CurveAdaptor::BRep(Box::new(bac.clone()));
        self.my_first_parameter = ca.first_parameter();
        self.my_last_parameter = ca.last_parameter();
        self.my_curve_resolution = ca.resolution(criteria)?;
        self.my_criteria = criteria;
        self.my_bean_tolerance = bean_tol;
        self.my_face_tolerance = face_tol;
        self.my_u_min = sa.first_u_parameter();
        self.my_u_max = sa.last_u_parameter();
        self.my_v_min = sa.first_v_parameter();
        self.my_v_max = sa.last_v_parameter();
        self.my_curve = Some(bac);
        self.my_surface = Some(bas);
        self.my_trsf_surface = None;
        self.my_results.clear();
        self.my_is_done = false;
        self.my_min_sq_distance = f64::MAX;
        Ok(())
    }

    pub fn init_adaptors(
        &mut self,
        curve: BRepAdaptorCurve,
        surface: BRepAdaptorSurface,
        bean_tol: f64,
        face_tol: f64,
    ) -> Result<()> {
        let sa = surface.to_surface();
        let ca = CurveAdaptor::BRep(Box::new(curve.clone()));
        self.my_bean_tolerance = bean_tol;
        self.my_face_tolerance = face_tol;
        self.my_criteria = bean_tol + face_tol;
        self.my_curve_resolution = ca.resolution(self.my_criteria)?;
        self.my_u_min = sa.first_u_parameter();
        self.my_u_max = sa.last_u_parameter();
        self.my_v_min = sa.first_v_parameter();
        self.my_v_max = sa.last_v_parameter();
        self.my_curve = Some(curve);
        self.my_surface = Some(surface);
        self.my_trsf_surface = None;
        self.my_results.clear();
        self.my_is_done = false;
        self.my_min_sq_distance = f64::MAX;
        Ok(())
    }

    pub fn set_bean_parameters(&mut self, first: f64, last: f64) {
        self.my_first_parameter = first;
        self.my_last_parameter = last;
    }

    pub fn set_surface_parameters(&mut self, umin: f64, umax: f64, vmin: f64, vmax: f64) {
        self.my_u_min = umin;
        self.my_u_max = umax;
        self.my_v_min = vmin;
        self.my_v_max = vmax;
    }

    #[inline]
    pub fn is_done(&self) -> bool {
        self.my_is_done
    }

    #[inline]
    pub fn result(&self) -> &[Range] {
        &self.my_results
    }

    #[inline]
    pub fn minimal_square_distance(&self) -> f64 {
        self.my_min_sq_distance
    }

    pub fn perform(&mut self, ctx: &mut Context) -> Result<()> {
        self.my_is_done = false;
        self.my_results.clear();

        let (Some(ref bac), Some(ref bas)) = (&self.my_curve, &self.my_surface) else {
            return Ok(());
        };
        let ca = CurveAdaptor::BRep(Box::new(bac.clone()));
        let sa = bas.to_surface();

        // Fast Line/Plane case
        if ca.get_type() == CurveType::Line && sa.get_type()? == SurfaceType::Plane {
            self.compute_line_plane(&ca, &sa)?;
            return Ok(());
        }

        // Fast analytic coincidence check
        if self.fast_compute_analytic(&ca, &sa)? {
            self.my_is_done = true;
            return Ok(());
        }

        self.my_range_manager
            .set_boundaries(self.my_first_parameter, self.my_last_parameter, 0);

        if self.test_compute_coinside(ctx)? {
            self.my_results
                .push(Range::new(self.my_first_parameter, self.my_last_parameter));
            self.my_is_done = true;
            return Ok(());
        }

        let st_loc = sa.get_type()?;
        let b_localize = !precision::is_infinite(self.my_u_min)
            && !precision::is_infinite(self.my_u_max)
            && !precision::is_infinite(self.my_v_min)
            && !precision::is_infinite(self.my_v_max)
            && (st_loc == SurfaceType::BezierSurface
                || st_loc == SurfaceType::OtherSurface
                || (st_loc == SurfaceType::BSplineSurface
                    && (sa.u_degree()? > 2 || sa.v_degree()? > 2)
                    && {
                        let bs = sa.bspline()?;
                        bs.nb_u_knots() > 2 && bs.nb_v_knots() > 2
                    }));

        let is_localized = b_localize && self.compute_localized(ctx)?;
        if !is_localized {
            self.compute_around_exact_intersection(ctx)?;
            self.compute_using_extremum(ctx)?;
            self.compute_near_range_boundaries(ctx)?;
        }

        self.my_is_done = true;

        for i in 1..=self.my_range_manager.length() {
            if self.my_range_manager.flag(i) != 2 {
                continue;
            }
            let r = self.my_range_manager.range(i);
            if let Some(last) = self.my_results.last_mut() {
                if (r.first() - last.last()).abs() > precision::p_confusion() {
                    self.my_results.push(r);
                } else {
                    last.set_last(r.last());
                }
            } else {
                self.my_results.push(r);
            }
        }
        Ok(())
    }

    fn compute_line_plane(&mut self, ca: &CurveAdaptor, sa: &SurfaceAdaptor) -> Result<()> {
        let tolang = 1.0e-9;
        let pln = sa.plane()?;
        let lin = ca.line()?;
        self.my_is_done = true;

        let (a, b, c, d) = pln.coefficients();
        let orig = *lin.location();
        let (al, bl, cl) = lin.direction().coord();
        let direc = a * al + b * bl + c * cl;
        let dis = a * orig.x() + b * orig.y() + c * orig.z() + d;

        let mut parallel = false;
        let mut inplane = false;
        if direc.abs() < tolang {
            parallel = true;
            inplane = dis.abs() < self.my_criteria;
        } else {
            let p1 = elclib::value_lin(self.my_first_parameter, &lin);
            let p2 = elclib::value_lin(self.my_last_parameter, &lin);
            let d1 = (a * p1.x() + b * p1.y() + c * p1.z() + d).abs();
            let d2 = (a * p2.x() + b * p2.y() + c * p2.z() + d).abs();
            if d1 <= self.my_criteria && d2 <= self.my_criteria {
                inplane = true;
            }
        }

        if inplane {
            self.my_results
                .push(Range::new(self.my_first_parameter, self.my_last_parameter));
            return Ok(());
        }
        if parallel {
            return Ok(());
        }

        let t = -dis / direc;
        if t < self.my_first_parameter || t > self.my_last_parameter {
            return Ok(());
        }
        let pint = Pnt::new(orig.x() + t * al, orig.y() + t * bl, orig.z() + t * cl);
        let (u, v) = elslib::plane_parameters(pln.position(), &pint);
        if self.my_u_min > u || u > self.my_u_max || self.my_v_min > v || v > self.my_v_max {
            return Ok(());
        }

        let dl = *lin.position().direction();
        let dp = *pln.position().direction();
        let angle = (std::f64::consts::FRAC_PI_2 - dl.angle(&dp)).abs();
        let dt = Tools::compute_int_range(self.my_bean_tolerance, self.my_face_tolerance, angle);
        let t1 = cmax(self.my_first_parameter, t - dt);
        let t2 = cmin(self.my_last_parameter, t + dt);
        self.my_results.push(Range::new(t1, t2));
        Ok(())
    }

    fn fast_compute_analytic(&mut self, ca: &CurveAdaptor, sa: &SurfaceAdaptor) -> Result<bool> {
        let ct = ca.get_type();
        if matches!(
            ct,
            CurveType::BezierCurve
                | CurveType::BSplineCurve
                | CurveType::OffsetCurve
                | CurveType::OtherCurve
        ) {
            return Ok(false);
        }

        let mut is_coincide = false;
        let mut has_intersection = true;
        let st = sa.get_type()?;

        if st == SurfaceType::Plane {
            let pln = sa.plane()?;
            let (dir, p_loc, r_circ) = match ct {
                CurveType::Circle => {
                    let c = ca.circle()?;
                    (*c.axis().direction(), *c.location(), Some(c.radius()))
                }
                CurveType::Ellipse => {
                    let e = ca.ellipse()?;
                    (*e.axis().direction(), *e.location(), None)
                }
                CurveType::Hyperbola => {
                    let h = ca.hyperbola()?;
                    (*h.axis().direction(), *h.location(), None)
                }
                CurveType::Parabola => {
                    let p = ca.parabola()?;
                    (*p.axis().direction(), *p.location(), None)
                }
                _ => return Ok(false),
            };
            if dir.angle(pln.axis().direction()) > precision::angular() {
                if let Some(rc) = r_circ {
                    let sin_a = Vec3::from_dir(&dir)
                        .crossed(&Vec3::from_dir(pln.axis().direction()))
                        .magnitude();
                    if pln.distance(&p_loc) > rc * sin_a + self.my_criteria {
                        return Ok(true);
                    }
                }
                return Ok(false);
            }
            has_intersection = false;
            is_coincide = pln.distance(&p_loc) < self.my_criteria;
        } else if st == SurfaceType::Cylinder {
            let cyl = sa.cylinder()?;
            let cyl_axis = cyl.axis();
            let cyl_dir = *cyl_axis.direction();
            let cyl_r = cyl.radius();
            if ct == CurveType::Line {
                let lin = ca.line()?;
                if !lin.direction().is_parallel(&cyl_dir, precision::angular()) {
                    // Skew/non-parallel line: exact minimum distance to cylinder axis.
                    let cross = Vec3::from_dir(lin.direction()).crossed(&Vec3::from_dir(&cyl_dir));
                    let cm = cross.magnitude();
                    if cm > 1.0e-12 {
                        let d_axis = Vec3::from_points(cyl_axis.location(), lin.location())
                            .dot(&cross)
                            .abs()
                            / cm;
                        if d_axis > cyl_r + self.my_criteria {
                            return Ok(true);
                        }
                    }
                    return Ok(false);
                }
                has_intersection = false;
                let dist = (lin.distance(cyl_axis.location()) - cyl_r).abs();
                is_coincide = dist < self.my_criteria;
            } else if ct == CurveType::Circle {
                let circ = ca.circle()?;
                let dist_loc = Lin::new(*cyl_axis).distance(circ.location());
                if cyl_dir.angle(circ.axis().direction()) > precision::angular() {
                    let rc = circ.radius();
                    if dist_loc - rc > cyl_r + self.my_criteria
                        || dist_loc + rc < cyl_r - self.my_criteria
                    {
                        return Ok(true);
                    }
                    return Ok(false);
                }
                let dist = dist_loc + (circ.radius() - cyl_r).abs();
                is_coincide = dist < self.my_criteria;
                if !is_coincide {
                    has_intersection = (dist_loc - (circ.radius() + cyl_r)) < self.my_criteria
                        && ((circ.radius() - cyl_r).abs() - dist_loc) < self.my_criteria;
                }
            }
        } else if st == SurfaceType::Sphere {
            let sph = sa.sphere()?;
            if ct == CurveType::Line {
                let lin = ca.line()?;
                let dist = lin.distance(sph.location()) - sph.radius();
                has_intersection = dist < self.my_criteria;
            } else if ct == CurveType::Circle {
                let circ = ca.circle()?;
                let rc = circ.radius();
                let rs = sph.radius();
                let dc = sph.location().distance(circ.location());
                let dp = Vec3::from_points(circ.location(), sph.location())
                    .dot(&Vec3::from_dir(circ.axis().direction()))
                    .abs();
                if dp > rs + self.my_criteria
                    || dc - rc > rs + self.my_criteria
                    || dc + rc < rs - self.my_criteria
                {
                    has_intersection = false;
                }
            }
        } else if st == SurfaceType::Torus {
            let tor = sa.torus()?;
            let rmaj = tor.major_radius();
            let rmin = tor.minor_radius();
            let tz = Vec3::from_dir(tor.axis().direction());
            if ct == CurveType::Line {
                let lin = ca.line()?;
                if lin.distance(tor.location()) > rmaj + rmin + self.my_criteria {
                    has_intersection = false;
                } else {
                    let p1 = elclib::value_lin(self.my_first_parameter, &lin);
                    let p2 = elclib::value_lin(self.my_last_parameter, &lin);
                    let z1 = Vec3::from_points(tor.location(), &p1).dot(&tz);
                    let z2 = Vec3::from_points(tor.location(), &p2).dot(&tz);
                    let zlim = rmin + self.my_criteria;
                    if (z1 > zlim && z2 > zlim) || (z1 < -zlim && z2 < -zlim) {
                        has_intersection = false;
                    }
                }
            } else if ct == CurveType::Circle {
                let circ = ca.circle()?;
                let rc = circ.radius();
                let dc = tor.location().distance(circ.location());
                let sin_a = Vec3::from_dir(circ.axis().direction())
                    .crossed(&tz)
                    .magnitude();
                let h = Vec3::from_points(tor.location(), circ.location())
                    .dot(&tz)
                    .abs();
                if dc - rc > rmaj + rmin + self.my_criteria
                    || (rmaj > rmin && dc + rc < rmaj - rmin - self.my_criteria)
                    || h > rmin + rc * sin_a + self.my_criteria
                {
                    has_intersection = false;
                }
            }
        }

        if is_coincide {
            self.my_results
                .push(Range::new(self.my_first_parameter, self.my_last_parameter));
        }
        Ok(is_coincide || !has_intersection)
    }

    fn distance_only(&self, arg: f64, ctx: &mut Context) -> Result<f64> {
        let (d, _, _) = self.distance_uv(arg, ctx)?;
        Ok(d)
    }

    fn distance_uv(&self, arg: f64, ctx: &mut Context) -> Result<(f64, f64, f64)> {
        let bac = self.my_curve.as_ref().unwrap();
        let bas = self.my_surface.as_ref().unwrap();
        let ca = CurveAdaptor::BRep(Box::new(bac.clone()));
        let sa = bas.to_surface();
        let point = ca.value(arg)?;

        let mut u_out = self.my_u_min;
        let mut v_out = self.my_v_min;
        let mut dist = f64::MAX;
        let mut found = false;

        if let Some((u, v, d)) = ctx.project_point_on_face_surf_pub(&point, bas.face())? {
            u_out = u;
            v_out = v;
            dist = d;
            found = true;
        }

        if !found {
            let trsf_s_opt = match self.my_trsf_surface {
                Some(ref s) => Some(s.clone()),
                None => bt::surface_transformed(bas.face())?,
            };
            if let Some(ref trsf_s) = trsf_s_opt {
                for i in 0..4 {
                    let iso_par = match i {
                        0 => self.my_u_min,
                        1 => self.my_u_max,
                        2 => self.my_v_min,
                        _ => self.my_v_max,
                    };
                    let min_par = if i < 2 { self.my_v_min } else { self.my_u_min };
                    let max_par = if i < 2 { self.my_v_max } else { self.my_u_max };
                    let mid_par = (min_par + max_par) * 0.5;
                    let (p_min, p_max, p_mid) = if i < 2 {
                        (
                            sa.value(iso_par, min_par)?,
                            sa.value(iso_par, max_par)?,
                            sa.value(iso_par, mid_par)?,
                        )
                    } else {
                        (
                            sa.value(min_par, iso_par)?,
                            sa.value(max_par, iso_par)?,
                            sa.value(mid_par, iso_par)?,
                        )
                    };
                    let mut use_minmax = true;
                    let compute_iso = !(p_min.is_equal(&p_max, self.my_criteria)
                        && p_min.is_equal(&p_mid, self.my_criteria)
                        && p_max.is_equal(&p_mid, self.my_criteria));
                    if compute_iso {
                        let iso_res = if i < 2 {
                            trsf_s.u_iso(iso_par)
                        } else {
                            trsf_s.v_iso(iso_par)
                        };
                        if let Ok(iso_c) = iso_res {
                            let iso_h: occt_geom::HCurve = std::sync::Arc::new(iso_c);
                            let proj = ProjectPointOnCurve::with_range(
                                &point, &iso_h, min_par, max_par,
                            )?;
                            if proj.nb_points() > 0 {
                                use_minmax = false;
                                let ld = proj.lower_distance()?;
                                if dist > ld {
                                    let lp = proj.lower_distance_parameter()?;
                                    u_out = if i <= 1 { iso_par } else { lp };
                                    v_out = if i >= 2 { iso_par } else { lp };
                                    dist = ld;
                                }
                            }
                        }
                    }
                    if use_minmax {
                        let d_min = point.distance(&p_min);
                        if d_min < dist {
                            u_out = if i <= 1 { iso_par } else { min_par };
                            v_out = if i >= 2 { iso_par } else { min_par };
                            dist = d_min;
                        }
                        let d_max = point.distance(&p_max);
                        if d_max < dist {
                            u_out = if i <= 1 { iso_par } else { max_par };
                            v_out = if i >= 2 { iso_par } else { max_par };
                            dist = d_max;
                        }
                    }
                }
            }
        }

        if self.my_u_min > u_out {
            u_out = self.my_u_min;
        }
        if self.my_u_max < u_out {
            u_out = self.my_u_max;
        }
        if self.my_v_min > v_out {
            v_out = self.my_v_min;
        }
        if self.my_v_max < v_out {
            v_out = self.my_v_max;
        }
        Ok((dist, u_out, v_out))
    }

    fn compute_around_exact_intersection(&mut self, ctx: &mut Context) -> Result<()> {
        let mut bac = self.my_curve.as_ref().unwrap().clone();
        let bas = self.my_surface.as_ref().unwrap().clone();
        let ca_check = CurveAdaptor::BRep(Box::new(bac.clone()));
        let mut sa = bas.to_surface();
        if let Ok(pm) = ca_check.value(0.5 * (self.my_first_parameter + self.my_last_parameter)) {
            if pm.x().is_finite()
                && pm.y().is_finite()
                && pm.z().is_finite()
                && pm.x().abs().max(pm.y().abs()).max(pm.z().abs()) > 1.0e3
            {
                if let Some(gs) = bas.geom_surface() {
                    let mut tr_to = occt_gp::Trsf::new();
                    tr_to.set_translation(&occt_gp::Vec3::new(-pm.x(), -pm.y(), -pm.z()));
                    let mut ts = *bas.trsf();
                    ts.pre_multiply(&tr_to);
                    if let Ok(shifted_s) = gs.transformed(&ts) {
                        if let Ok(gas) = occt_geom::GeomAdaptorSurface::with_bounds(
                            &std::sync::Arc::new(shifted_s),
                            bas.first_u_parameter(),
                            bas.last_u_parameter(),
                            bas.first_v_parameter(),
                            bas.last_v_parameter(),
                            0.0,
                            0.0,
                        ) {
                            let mut tc = *bac.trsf();
                            tc.pre_multiply(&tr_to);
                            bac.set_trsf(&tc);
                            sa = SurfaceAdaptor::Geom(gas);
                        }
                    }
                }
            }
        }
        let ca = CurveAdaptor::BRep(Box::new(bac));
        let adc = AdCurve::new(ca.clone())?;

        let exact = HInter::perform(&adc, &sa)?;
        if exact.is_done() {
            if exact.nb_points()? > 1 {
                self.my_criteria = 3.0 * precision::confusion();
                self.my_curve_resolution = ca.resolution(self.my_criteria)?;
            }
            for pt in &exact.points {
                if pt.w >= self.my_first_parameter && pt.w <= self.my_last_parameter {
                    let u_bad = self.my_u_min > pt.u || pt.u > self.my_u_max;
                    let v_bad = self.my_v_min > pt.v || pt.v > self.my_v_max;
                    let mut sol_valid = !u_bad && !v_bad;
                    let mut u = pt.u;
                    let mut v = pt.v;

                    if u_bad || v_bad {
                        let mut u_corr = true;
                        if u_bad {
                            u_corr = false;
                            sol_valid = false;
                            if sa.is_u_periodic()? {
                                let up = sa.u_period()?;
                                let (_, nu, _) = adjust_periodic(u, self.my_u_min, self.my_u_max, up, precision::p_confusion());
                                u = nu;
                                sol_valid = true;
                                u_corr = true;
                            }
                        }
                        if u_corr && v_bad {
                            sol_valid = false;
                            if sa.is_v_periodic()? {
                                let vp = sa.v_period()?;
                                let (_, nv, _) = adjust_periodic(v, self.my_v_min, self.my_v_max, vp, precision::p_confusion());
                                v = nv;
                                sol_valid = true;
                            }
                        }
                    }
                    if !sol_valid {
                        continue;
                    }
                    let nb_ranges = self.my_range_manager.length();
                    self.compute_range_from_start_point(false, pt.w, u, v, ctx)?;
                    self.compute_range_from_start_point(true, pt.w, u, v, ctx)?;
                    if nb_ranges == self.my_range_manager.length() {
                        set_empty_result_range(pt.w, &mut self.my_range_manager);
                    } else {
                        self.my_min_sq_distance = 0.0;
                    }
                }
            }
        }
        Ok(())
    }

    fn compute_using_extremum(&mut self, ctx: &mut Context) -> Result<()> {
        let tol = precision::p_confusion();
        let bac = self.my_curve.as_ref().unwrap().clone();
        let bas = self.my_surface.as_ref().unwrap().clone();
        let sa = bas.to_surface();
        let (c_opt, _, _) = bt::curve_transformed(bac.edge())?;
        let Some(a_curve) = c_opt else {
            return Ok(());
        };
        let first = a_curve.first_parameter();
        let last = a_curve.last_parameter();
        let is_per = a_curve.is_periodic();

        let mut i = 1i32;
        while i <= self.my_range_manager.length() {
            if self.my_range_manager.flag(i) > 0 {
                i += 1;
                continue;
            }
            let r = self.my_range_manager.range(i);
            let (arg1, arg2) = r.range();
            if arg2 - arg1 < precision::p_confusion()
                && ((i > 1 && self.my_range_manager.flag(i - 1) == 2)
                    || (i < self.my_range_manager.length()
                        && self.my_range_manager.flag(i + 1) == 2))
            {
                self.my_range_manager.set_flag(i, 1);
                i += 1;
                continue;
            }

            let c_tr: occt_geom::HCurve = std::sync::Arc::new(occt_geom::Curve::Trimmed(
                occt_geom::TrimmedCurve::new(a_curve.clone(), arg1, arg2, true, true)?,
            ));
            let gac = GeomAdaptorCurve::new(&c_tr)?;
            let mut ext_cs = ExtCS::initialize(
                &sa,
                self.my_u_min,
                self.my_u_max,
                self.my_v_min,
                self.my_v_max,
                tol,
                tol,
            )?;
            if is_per
                || (arg1 >= first - precision::p_confusion()
                    && arg2 <= last + precision::p_confusion())
            {
                ext_cs.perform(&gac, arg1, arg2)?;
            }

            if ext_cs.is_done() && (ext_cs.nb_ext()? > 0 || ext_cs.is_parallel()?) {
                let old_nb = self.my_range_manager.length();
                if ext_cs.is_parallel()? {
                    let sq_d = ext_cs.square_distance(1)?;
                    self.my_min_sq_distance = cmin(self.my_min_sq_distance, sq_d);
                    if sq_d < self.my_criteria * self.my_criteria {
                        let (d1, u1, v1) = self.distance_uv(arg1, ctx)?;
                        let (d2, u2, v2) = self.distance_uv(arg2, ctx)?;
                        let v1_ok = d1 < self.my_criteria;
                        let v2_ok = d2 < self.my_criteria;
                        if v1_ok && v2_ok {
                            self.my_range_manager.insert_range(arg1, arg2, 2);
                            i += 1;
                            continue;
                        } else if v1_ok {
                            self.compute_range_from_start_point(true, arg1, u1, v1, ctx)?;
                        } else if v2_ok {
                            self.compute_range_from_start_point(false, arg2, u2, v2, ctx)?;
                        } else {
                            let mut a = arg1;
                            let mut b = arg2;
                            let mut da = d1;
                            let mut db = d2;
                            let mut sol = a;
                            let mut su = u1;
                            let mut sv = v1;
                            let mut found = false;
                            while (b - a) > self.my_curve_resolution && !found {
                                sol = (a + b) * 0.5;
                                let (ad, uu, vv) = self.distance_uv(sol, ctx)?;
                                su = uu;
                                sv = vv;
                                if ad < self.my_criteria {
                                    found = true;
                                } else if da < db {
                                    b = sol;
                                    db = ad;
                                } else {
                                    a = sol;
                                    da = ad;
                                }
                            }
                            if found {
                                self.compute_range_from_start_point(false, sol, su, sv, ctx)?;
                                self.compute_range_from_start_point(true, sol, su, sv, ctx)?;
                            } else {
                                self.my_range_manager.set_flag(i, 1);
                            }
                        }
                    } else {
                        self.my_range_manager.set_flag(i, 1);
                    }
                } else {
                    let mut sol_found = false;
                    let nb_ext = ext_cs.nb_ext()?;
                    for j in 1..=nb_ext {
                        let sd = ext_cs.square_distance(j)?;
                        if sd < self.my_criteria * self.my_criteria {
                            let (p1, p2) = ext_cs.points(j)?;
                            let (u, v) = p2.parameter();
                            let nb_ranges = self.my_range_manager.length();
                            self.compute_range_from_start_point(
                                false,
                                p1.parameter(),
                                u,
                                v,
                                ctx,
                            )?;
                            self.compute_range_from_start_point(
                                true,
                                p1.parameter(),
                                u,
                                v,
                                ctx,
                            )?;
                            sol_found = true;
                            if nb_ranges == self.my_range_manager.length() {
                                set_empty_result_range(
                                    p1.parameter(),
                                    &mut self.my_range_manager,
                                );
                            }
                        }
                        self.my_min_sq_distance = cmin(self.my_min_sq_distance, sd);
                    }
                    if !sol_found {
                        self.my_range_manager.set_flag(i, 1);
                    }
                }
                let diff = self.my_range_manager.length() - old_nb;
                if diff > 0 {
                    i += diff;
                }
            }
            i += 1;
        }
        Ok(())
    }

    fn compute_near_range_boundaries(&mut self, ctx: &mut Context) -> Result<()> {
        let mut i = 1i32;
        while i <= self.my_range_manager.length() {
            if self.my_range_manager.flag(i) > 0 {
                i += 1;
                continue;
            }
            if i > 1 && self.my_range_manager.flag(i - 1) > 0 {
                i += 1;
                continue;
            }
            let r = self.my_range_manager.range(i);
            let (d, u, v) = self.distance_uv(r.first(), ctx)?;
            if d < self.my_criteria {
                let nb_ranges = self.my_range_manager.length();
                if i > 1 {
                    self.compute_range_from_start_point_at(false, r.first(), u, v, i - 1, ctx)?;
                }
                let idx = i + (self.my_range_manager.length() - nb_ranges);
                self.compute_range_from_start_point_at(true, r.first(), u, v, idx, ctx)?;
                if nb_ranges == self.my_range_manager.length() {
                    set_empty_result_range(r.first(), &mut self.my_range_manager);
                }
            }
            i += 1;
        }
        let len = self.my_range_manager.length();
        if self.my_range_manager.flag(len) == 0 {
            let r = self.my_range_manager.range(len);
            let (d, u, v) = self.distance_uv(r.last(), ctx)?;
            if d < self.my_criteria {
                let nb_ranges = self.my_range_manager.length();
                self.compute_range_from_start_point_at(false, r.last(), u, v, len, ctx)?;
                if nb_ranges == self.my_range_manager.length() {
                    set_empty_result_range(r.last(), &mut self.my_range_manager);
                }
            }
        }
        Ok(())
    }

    fn compute_range_from_start_point(
        &mut self,
        to_increase: bool,
        par: f64,
        u: f64,
        v: f64,
        ctx: &mut Context,
    ) -> Result<()> {
        let idx = self.my_range_manager.get_index_lower(par, to_increase);
        if idx == 0 {
            return Ok(());
        }
        self.compute_range_from_start_point_at(to_increase, par, u, v, idx, ctx)
    }

    fn compute_range_from_start_point_at(
        &mut self,
        to_increase: bool,
        the_par: f64,
        the_u: f64,
        the_v: f64,
        the_index: i32,
        ctx: &mut Context,
    ) -> Result<()> {
        if self.my_range_manager.flag(the_index) > 0 {
            return Ok(());
        }
        let mut valid_idx = the_index;
        let mut min_delta = self.my_curve_resolution * 0.5;
        let mut delta_restrictor = 0.1 * (self.my_last_parameter - self.my_first_parameter);
        if min_delta > delta_restrictor {
            min_delta = delta_restrictor * 0.5;
        }
        let ten_min_delta = min_delta * 10.0;
        let mut delta = self.my_curve_resolution;
        let mut cur_par = if to_increase { the_par + delta } else { the_par - delta };
        let mut prev_par = the_par;
        let mut cur_range = self.my_range_manager.range(valid_idx);
        let mut bnd_cond = if to_increase {
            cur_par > cur_range.last()
        } else {
            cur_par < cur_range.first()
        };
        if bnd_cond {
            cur_par = if to_increase { cur_range.last() } else { cur_range.first() };
            bnd_cond = false;
        }

        let ca = CurveAdaptor::BRep(Box::new(self.my_curve.as_ref().unwrap().clone()));
        let sa = self.my_surface.as_ref().unwrap().to_surface();
        let mut loop_counter = 0i32;
        let mut u = the_u;
        let mut v = the_v;
        let mut another_sol = false;
        let mut is_bnd_idx = false;
        let mut is_valid_idx = true;

        while delta >= min_delta && loop_counter <= 10 {
            let pnt = ca.value(cur_par)?;
            let mut loc = GenLocateExtPS::new(&sa, 1.0e-10, 1.0e-10);
            loc.perform(&pnt, u, v, false)?;
            let point_found = if loc.is_done() {
                if loc.square_distance()? < self.my_criteria * self.my_criteria {
                    let (nu, nv) = loc.point()?.parameter();
                    u = nu;
                    v = nv;
                    true
                } else {
                    false
                }
            } else {
                self.distance_only(cur_par, ctx)? < self.my_criteria
            };

            if point_found {
                prev_par = cur_par;
                another_sol = true;
                if bnd_cond && (is_bnd_idx || !is_valid_idx) {
                    break;
                }
            } else {
                delta_restrictor = delta;
            }

            delta = if point_found { delta * 2.0 } else { delta * 0.5 };
            if delta > delta_restrictor {
                delta = delta_restrictor;
            }
            cur_par = if to_increase { prev_par + delta } else { prev_par - delta };
            if cur_par == prev_par {
                break;
            }

            bnd_cond = if to_increase {
                cur_par > cur_range.last()
            } else {
                cur_par < cur_range.first()
            };
            is_bnd_idx = false;
            is_valid_idx = true;
            if bnd_cond {
                is_bnd_idx = (!to_increase && valid_idx == 1)
                    || (to_increase && valid_idx == self.my_range_manager.length());
                if !is_bnd_idx {
                    if point_found {
                        let a_flag = if to_increase {
                            self.my_range_manager.flag(valid_idx + 1)
                        } else {
                            self.my_range_manager.flag(valid_idx - 1)
                        };
                        if a_flag == 0 {
                            valid_idx = if to_increase { valid_idx + 1 } else { valid_idx - 1 };
                            cur_range = self.my_range_manager.range(valid_idx);
                            if (to_increase && cur_par > cur_range.last())
                                || (!to_increase && cur_par < cur_range.first())
                            {
                                cur_par = (cur_range.first() + cur_range.last()) * 0.5;
                                delta *= 0.5;
                            }
                        } else {
                            is_valid_idx = false;
                            cur_par =
                                if to_increase { cur_range.last() } else { cur_range.first() };
                        }
                    }
                } else {
                    cur_par = if to_increase { cur_range.last() } else { cur_range.first() };
                }
                if delta < ten_min_delta {
                    loop_counter += 1;
                } else {
                    loop_counter = 0;
                }
            }
        }

        if another_sol {
            if to_increase {
                self.my_range_manager.insert_range(the_par, prev_par, 2);
            } else {
                self.my_range_manager.insert_range(prev_par, the_par, 2);
            }
        }
        Ok(())
    }

    fn test_compute_coinside(&mut self, ctx: &mut Context) -> Result<bool> {
        let cfp = self.my_first_parameter;
        let clp = self.my_last_parameter;
        let nb_seg = 23i32;
        let cdp = (clp - cfp) / (nb_seg as f64);

        let (d, u, v) = self.distance_uv(cfp, ctx)?;
        if d > self.my_criteria {
            return Ok(false);
        }
        self.compute_range_from_start_point(true, cfp, u, v, ctx)?;
        let idx = self.my_range_manager.get_index_lower(clp, false);
        if idx != 0 && self.my_range_manager.flag(idx) == 2 {
            return Ok(true);
        }

        let (d, u, v) = self.distance_uv(clp, ctx)?;
        if d > self.my_criteria {
            return Ok(false);
        }
        self.compute_range_from_start_point(false, clp, u, v, ctx)?;

        for i in 1..nb_seg {
            let par = cfp + (i as f64) * cdp;
            let (d, u, v) = self.distance_uv(par, ctx)?;
            if d > self.my_criteria {
                return Ok(false);
            }
            let nb_ranges = self.my_range_manager.length();
            self.compute_range_from_start_point(false, par, u, v, ctx)?;
            self.compute_range_from_start_point(true, par, u, v, ctx)?;
            if nb_ranges == self.my_range_manager.length() {
                set_empty_result_range(par, &mut self.my_range_manager);
            }
        }
        Ok(true)
    }

    fn compute_localized(&mut self, ctx: &mut Context) -> Result<bool> {
        let tol = precision::p_confusion();
        let surf_range = SurfaceRangeSample::new(0, 0, 0, 0);
        let d_min_u = 10.0 * precision::p_confusion();
        let d_min_v = d_min_u;
        let bac = self.my_curve.as_ref().unwrap().clone();
        let bas = self.my_surface.as_ref().unwrap().clone();
        let sa = bas.to_surface();
        let ca = CurveAdaptor::BRep(Box::new(bac.clone()));

        let mut surf_data = ctx.surface_data(bas.face()).clone();
        surf_data.remove_range_out_all();
        surf_data.clear_grid();

        // The boxes are kept without a tolerance, and each edge enlarges them by its own. OCCT keeps them as the first edge
        // needed them. Then the result for an edge can depend on which others came before it, and that is left to chance
        // when several threads share the edges of a face.
        let mut f_box = BndBox::new();
        let f_box_found = if let Some(b) = surf_data.find_box(&surf_range) {
            f_box = b;
            true
        } else {
            false
        };

        if sa.get_type()? == SurfaceType::BSplineSurface {
            if self.my_trsf_surface.is_none() {
                self.my_trsf_surface = bt::surface_transformed(bas.face())?;
            }
            if let Some(ref ts) = self.my_trsf_surface {
                if let Surface::BSpline(ref bs) = ts.as_ref() {
                    compute_grid_points(
                        &sa,
                        bs.u_knots(),
                        bs.v_knots(),
                        self.my_u_min,
                        self.my_u_max,
                        self.my_v_min,
                        self.my_v_max,
                        self.my_face_tolerance,
                        &mut surf_data,
                    )?;
                }
            }
            if !f_box_found {
                f_box = get_surface_box(
                    &sa,
                    self.my_u_min,
                    self.my_u_max,
                    self.my_v_min,
                    self.my_v_max,
                    &mut surf_data,
                )?;
                surf_data.add_box(surf_range, f_box);
            }
        } else if !f_box_found {
            bnd_surface::add_surface(
                &sa,
                self.my_u_min,
                self.my_u_max,
                self.my_v_min,
                self.my_v_max,
                0.0,
                &mut f_box,
            )?;
            surf_data.add_box(surf_range, f_box);
        }
        f_box.enlarge(self.tolerance_of_whole(&sa)?);

        let mut e_box = BndBox::new();
        add_curve_adaptor_range(
            &ca,
            self.my_first_parameter,
            self.my_last_parameter,
            self.my_bean_tolerance,
            &mut e_box,
        )?;

        if e_box.is_out(&f_box) {
            for i in 1..=self.my_range_manager.length() {
                self.my_range_manager.set_flag(i, 1);
            }
            surf_data.clear_grid();
            *ctx.surface_data(bas.face()) = surf_data;
            return Ok(true);
        }

        let curve_range = CurveRangeSample::with_depth(0, 0);
        let nb_sample_c = 3i32;
        let nb_sample_u = surf_data.get_nb_sample_u();
        let nb_sample_v = surf_data.get_nb_sample_v();
        let d_min_c = 10.0 * self.my_curve_resolution;

        let curve_data_tmp = CurveRangeLocalizeData::new(nb_sample_c, d_min_c);
        let surf_data_tmp = SurfaceRangeLocalizeData::new(nb_sample_u, nb_sample_v, d_min_u, d_min_v);
        let (allow_c, allow_u, allow_v) = check_sampling(
            &curve_range,
            &surf_range,
            &curve_data_tmp,
            &surf_data_tmp,
            self.my_last_parameter - self.my_first_parameter,
            self.my_u_max - self.my_u_min,
            self.my_v_max - self.my_v_min,
        );

        let mut list_c = Vec::new();
        let mut list_s = Vec::new();
        let mut curve_data = CurveRangeLocalizeData::new(nb_sample_c, d_min_c);
        curve_data.add_box(curve_range, e_box);

        if !self.localize_solutions(
            &ca,
            &sa,
            &curve_range,
            &e_box,
            &surf_range,
            &f_box,
            &mut curve_data,
            &mut surf_data,
            &mut list_c,
            &mut list_s,
        )? {
            surf_data.clear_grid();
            *ctx.surface_data(bas.face()) = surf_data;
            return Ok(false);
        }

        let (list_c_sort, list_s_sort) = merge_solutions(&list_c, &list_s);
        let mut prev_s: Option<SurfaceRangeSample> = None;
        let mut gen_ext: Option<GenExtCS<'_>> = None;
        let adc = AdCurve::new(ca.clone())?;

        for (rc, rs) in list_c_sort.iter().zip(list_s_sort.iter()) {
            let range_c = if allow_c {
                rc.get_range(self.my_first_parameter, self.my_last_parameter, nb_sample_c)
            } else {
                Range::new(self.my_first_parameter, self.my_last_parameter)
            };
            let range_u = if allow_u {
                rs.get_range_u(self.my_u_min, self.my_u_max, nb_sample_u)
            } else {
                Range::new(self.my_u_min, self.my_u_max)
            };
            let range_v = if allow_v {
                rs.get_range_v(self.my_v_min, self.my_v_max, nb_sample_v)
            } else {
                Range::new(self.my_v_min, self.my_v_max)
            };
            let (arg1, arg2) = range_c.range();

            let mut b_found = false;
            let mut n_min = self.my_range_manager.length();
            let mut n_max = -1i32;
            for &ni in self.my_range_manager.get_indices(arg1) {
                if n_min > ni {
                    n_min = ni;
                }
                if n_max < ni {
                    n_max = ni;
                }
            }
            for ni in n_min..=n_max {
                if self.my_range_manager.flag(ni) == 2 {
                    b_found = true;
                    break;
                }
            }
            if b_found {
                continue;
            }
            n_min = if n_max >= 0 { n_max } else { n_min };
            for &ni in self.my_range_manager.get_indices(arg2) {
                if n_min > ni {
                    n_min = ni;
                }
                if n_max < ni {
                    n_max = ni;
                }
            }
            for ni in n_min..=n_max {
                if self.my_range_manager.flag(ni) == 2 {
                    b_found = true;
                    break;
                }
            }
            if b_found {
                continue;
            }

            let (par_uf, par_ul) = range_u.range();
            let (par_vf, par_vl) = range_v.range();
            if prev_s.as_ref() != Some(rs) || gen_ext.is_none() {
                gen_ext = Some(GenExtCS::initialize_range(
                    &sa, 10, 10, par_uf, par_ul, par_vf, par_vl, tol,
                )?);
            }
            let ge = gen_ext.as_mut().unwrap();
            ge.perform_range(&adc, 10, arg1, arg2, tol)?;
            if ge.is_done() && ge.nb_ext()? > 0 {
                let nb_ext = ge.nb_ext()?;
                for j in 1..=nb_ext {
                    if ge.square_distance(j)? < self.my_criteria * self.my_criteria {
                        let p1 = ge.point_on_curve(j)?;
                        let p2 = ge.point_on_surface(j)?;
                        let mut t = p1.parameter();
                        let (mut u, mut v) = p2.parameter();
                        if ca.is_periodic()? {
                            t = elclib::in_period(t, arg1, arg1 + ca.period()?);
                        }
                        if sa.is_u_periodic()? {
                            u = elclib::in_period(u, par_uf, par_uf + sa.u_period()?);
                        }
                        if sa.is_v_periodic()? {
                            v = elclib::in_period(v, par_vf, par_vf + sa.v_period()?);
                        }
                        u = u.clamp(self.my_u_min, self.my_u_max);
                        v = v.clamp(self.my_v_min, self.my_v_max);
                        let nb_ranges = self.my_range_manager.length();
                        self.compute_range_from_start_point(false, t, u, v, ctx)?;
                        self.compute_range_from_start_point(true, t, u, v, ctx)?;
                        if nb_ranges == self.my_range_manager.length() {
                            set_empty_result_range(t, &mut self.my_range_manager);
                        }
                    }
                }
            } else {
                self.my_range_manager.insert_range(arg1, arg2, 0);
            }
            prev_s = Some(*rs);
        }

        if allow_c {
            for rc in curve_data.list_range_out() {
                let r = rc.get_range(self.my_first_parameter, self.my_last_parameter, nb_sample_c);
                self.my_range_manager.insert_range(r.first(), r.last(), 1);
            }
        }
        self.compute_near_range_boundaries(ctx)?;
        surf_data.clear_grid();
        *ctx.surface_data(bas.face()) = surf_data;
        Ok(true)
    }

    /// What the box of the whole surface is enlarged by; those of its parts are enlarged by `my_criteria`.
    fn tolerance_of_whole(&self, sa: &SurfaceAdaptor) -> Result<f64> {
        Ok(if sa.get_type()? == SurfaceType::BSplineSurface { self.my_criteria } else { self.my_face_tolerance })
    }

    #[allow(clippy::too_many_arguments)]
    fn localize_solutions(
        &self,
        ca: &CurveAdaptor,
        sa: &SurfaceAdaptor,
        curve_range: &CurveRangeSample,
        box_curve: &BndBox,
        surf_range: &SurfaceRangeSample,
        box_surf: &BndBox,
        curve_data: &mut CurveRangeLocalizeData,
        surf_data: &mut SurfaceRangeLocalizeData,
        list_c: &mut Vec<CurveRangeSample>,
        list_s: &mut Vec<SurfaceRangeSample>,
    ) -> Result<bool> {
        let root_c = CurveRangeSample::with_depth(0, 0);
        let root_s = SurfaceRangeSample::new(0, 0, 0, 0);
        let mut main_box_c = *box_curve;
        let mut main_box_s = *box_surf;
        let mut main_box_found_s = false;
        let mut main_box_found_c = false;
        let mut found_c = Vec::new();
        let mut found_s = Vec::new();

        let range_c = curve_range.get_range(
            self.my_first_parameter,
            self.my_last_parameter,
            curve_data.get_nb_sample(),
        );
        let mut local_diff_c =
            (range_c.last() - range_c.first()) / (curve_data.get_nb_sample() as f64);
        let mut cur_index_init = curve_range.get_range_index_deeper(curve_data.get_nb_sample());
        let mut list_c_avoid: Vec<i32> = Vec::new();
        let mut global_check_done = false;

        let mut cur_index_u = surf_range.get_range_index_u_deeper(surf_data.get_nb_sample_u());
        let mut cur_index_v_init = surf_range.get_range_index_v_deeper(surf_data.get_nb_sample_v());
        let range_u = surf_range.get_range_u(self.my_u_min, self.my_u_max, surf_data.get_nb_sample_u());
        let range_v = surf_range.get_range_v(self.my_v_min, self.my_v_max, surf_data.get_nb_sample_v());
        let mut local_diff_u = (range_u.last() - range_u.first()) / (surf_data.get_nb_sample_u() as f64);
        let mut local_diff_v = (range_v.last() - range_v.first()) / (surf_data.get_nb_sample_v() as f64);

        let (allow_c, allow_u, allow_v) = check_sampling(
            curve_range,
            surf_range,
            curve_data,
            surf_data,
            local_diff_c,
            local_diff_u,
            local_diff_v,
        );
        if !allow_c && !allow_u && !allow_v {
            list_c.push(*curve_range);
            list_s.push(*surf_range);
            return Ok(true);
        }

        let new_c_tmpl = if !allow_c {
            cur_index_init = curve_range.get_range_index();
            local_diff_c = range_c.last() - range_c.first();
            *curve_range
        } else {
            CurveRangeSample::with_depth(cur_index_init, curve_range.get_depth() + 1)
        };
        let mut new_s_tmpl = *surf_range;
        if allow_u {
            new_s_tmpl.set_depth_u(surf_range.get_depth_u() + 1);
        } else {
            cur_index_u = new_s_tmpl.get_index_u();
            local_diff_u = range_u.last() - range_u.first();
        }
        if allow_v {
            new_s_tmpl.set_depth_v(surf_range.get_depth_v() + 1);
        } else {
            cur_index_v_init = surf_range.get_index_v();
            local_diff_v = range_v.last() - range_v.first();
        }

        let nb_u = if allow_u { surf_data.get_nb_sample_u() } else { 1 };
        let nb_v = if allow_v { surf_data.get_nb_sample_v() } else { 1 };
        let nb_c = if allow_c { curve_data.get_nb_sample() } else { 1 };
        let mut has_out = false;
        let mut cur_par_u = range_u.first();
        let mut prev_par_u = cur_par_u;

        for _ in 1..=nb_u {
            cur_par_u += local_diff_u;
            let mut cur_par_v = range_v.first();
            let mut prev_par_v = cur_par_v;
            let mut cur_index_v = cur_index_v_init;
            let mut has_out_v = false;

            for _ in 1..=nb_v {
                cur_par_v += local_diff_v;
                let mut new_s = new_s_tmpl;
                if allow_u {
                    new_s.set_index_u(cur_index_u);
                }
                if allow_v {
                    new_s.set_index_v(cur_index_v);
                }
                if surf_data.is_range_out(&new_s) {
                    has_out_v = true;
                    cur_index_v += 1;
                    prev_par_v = cur_par_v;
                    continue;
                }

                let mut box_s = if let Some(b) = surf_data.find_box(&new_s) {
                    b
                } else {
                    let mut b = BndBox::new();
                    if sa.get_type()? == SurfaceType::BSplineSurface {
                        b = get_surface_box(
                            sa,
                            prev_par_u,
                            cur_par_u,
                            prev_par_v,
                            cur_par_v,
                            surf_data,
                        )?;
                    } else {
                        bnd_surface::add_surface(
                            sa,
                            prev_par_u,
                            cur_par_u,
                            prev_par_v,
                            cur_par_v,
                            0.0,
                            &mut b,
                        )?;
                    }
                    if !main_box_found_c {
                        if let Some(mb) = curve_data.find_box(&root_c) {
                            main_box_c = mb;
                            main_box_found_c = true;
                        }
                    }
                    let mut enlarged = b;
                    enlarged.enlarge(self.my_criteria);
                    if enlarged.is_out(&main_box_c) {
                        surf_data.add_out_range(new_s);
                        has_out_v = true;
                        cur_index_v += 1;
                        prev_par_v = cur_par_v;
                        continue;
                    }
                    surf_data.add_box(new_s, b);
                    b
                };
                box_s.enlarge(self.my_criteria);

                if box_s.is_out(box_curve) {
                    has_out_v = true;
                    cur_index_v += 1;
                    prev_par_v = cur_par_v;
                    continue;
                }

                let mut list_box = Vec::new();
                let mut list_idx = Vec::new();
                let mut has_out_c = false;
                let mut cur_index = cur_index_init;
                let mut cur_par = range_c.first();
                let mut prev_par = cur_par;
                let mut cur_c = new_c_tmpl;

                for t_it in 1..=nb_c {
                    cur_par += local_diff_c;
                    let mut skip = list_c_avoid.contains(&t_it);
                    if !skip {
                        if allow_c {
                            cur_c.set_range_index(cur_index);
                        }
                        skip = curve_data.is_range_out(&cur_c);
                    }
                    if skip {
                        has_out_c = true;
                        cur_index += 1;
                        prev_par = cur_par;
                        continue;
                    }
                    let box_c = if let Some(b) = curve_data.find_box(&cur_c) {
                        b
                    } else {
                        let mut b = BndBox::new();
                        add_curve_adaptor_range(ca, prev_par, cur_par, self.my_criteria, &mut b)?;
                        if !main_box_found_s {
                            if let Some(mb) = surf_data.find_box(&root_s) {
                                main_box_s = mb;
                                main_box_s.enlarge(self.tolerance_of_whole(sa)?);
                                main_box_found_s = true;
                            }
                        }
                        if b.is_out(&main_box_s) {
                            curve_data.add_out_range(cur_c);
                            has_out_c = true;
                            cur_index += 1;
                            prev_par = cur_par;
                            continue;
                        }
                        curve_data.add_box(cur_c, b);
                        b
                    };
                    if !global_check_done && box_c.is_out(box_surf) {
                        list_c_avoid.push(t_it);
                        has_out_c = true;
                        cur_index += 1;
                        prev_par = cur_par;
                        continue;
                    }
                    if box_c.is_out(&box_s) {
                        has_out_v = true;
                        has_out_c = true;
                        cur_index += 1;
                        prev_par = cur_par;
                        continue;
                    }
                    list_idx.push(t_it);
                    list_box.push(box_c);
                    cur_index += 1;
                    prev_par = cur_par;
                }

                global_check_done = true;
                if has_out_c {
                    has_out_v = true;
                }

                let mut new_c = new_c_tmpl;
                let mut use_old_c = false;
                let check_size = !has_out_c;
                for (it_i, it_box) in list_idx.iter().zip(list_box.iter()) {
                    let ci = cur_index_init + *it_i - 1;
                    let mut use_old_s = false;
                    if allow_c {
                        new_c.set_range_index(ci);
                    }
                    if check_size {
                        if curve_range.get_depth() == 0
                            || surf_range.get_depth_u() == 0
                            || surf_range.get_depth_v() == 0
                        {
                            has_out_c = true;
                            has_out_v = true;
                        } else if curve_range.get_depth() < 4
                            && surf_range.get_depth_u() < 4
                            && surf_range.get_depth_v() < 4
                            && !it_box.is_whole()
                            && !box_s.is_whole()
                        {
                            let diag_c = it_box.square_extent();
                            let diag_s = box_s.square_extent();
                            if diag_c < diag_s {
                                if diag_c * 10.0 < diag_s {
                                    use_old_c = true;
                                    has_out_v = true;
                                    break;
                                }
                            } else if diag_s * 10.0 < diag_c {
                                use_old_s = true;
                                has_out_c = true;
                                has_out_v = true;
                            }
                        }
                    }
                    if !has_out_c {
                        found_c.push(new_c);
                        found_s.push(new_s);
                    } else {
                        if use_old_s && new_c.is_equal(curve_range) {
                            return Ok(false);
                        }
                        let rs_next = if use_old_s { surf_range } else { &new_s };
                        let bs_next = if use_old_s { box_surf } else { &box_s };
                        if !self.localize_solutions(
                            ca, sa, &new_c, it_box, rs_next, bs_next, curve_data, surf_data,
                            list_c, list_s,
                        )? {
                            return Ok(false);
                        }
                    }
                }
                if has_out_v && use_old_c && allow_c && (allow_u || allow_v) {
                    if !self.localize_solutions(
                        ca,
                        sa,
                        curve_range,
                        box_curve,
                        &new_s,
                        &box_s,
                        curve_data,
                        surf_data,
                        list_c,
                        list_s,
                    )? {
                        return Ok(false);
                    }
                }
                cur_index_v += 1;
                prev_par_v = cur_par_v;
            }
            if has_out_v {
                has_out = true;
            }
            cur_index_u += 1;
            prev_par_u = cur_par_u;
        }

        if !has_out {
            list_c.push(*curve_range);
            list_s.push(*surf_range);
        } else {
            list_c.extend(found_c);
            list_s.extend(found_s);
        }
        Ok(true)
    }
}

fn set_empty_result_range(par: f64, mr: &mut MarkedRangeSet) -> bool {
    let inds: Vec<i32> = mr.get_indices(par).to_vec();
    let mut add = !inds.is_empty();
    for k in inds {
        if mr.flag(k) == 2 {
            add = false;
            break;
        }
    }
    if add {
        mr.insert_range(par, par, 2);
    }
    add
}

fn get_surface_box(
    surf: &SurfaceAdaptor,
    u1: f64,
    u2: f64,
    v1: f64,
    v2: f64,
    sdata: &mut SurfaceRangeLocalizeData,
) -> Result<BndBox> {
    let mut total = BndBox::new();
    build_box(surf, u1, u2, v1, v2, sdata, &mut total)?;
    Ok(total)
}

#[allow(clippy::too_many_arguments)]
fn compute_grid_points(
    surf: &SurfaceAdaptor,
    u_knots: &[f64],
    v_knots: &[f64],
    u1: f64,
    u2: f64,
    v1: f64,
    v2: f64,
    tol: f64,
    sdata: &mut SurfaceRangeLocalizeData,
) -> Result<()> {
    let nb_samples = [surf.u_degree()?, surf.v_degree()?];
    let nb_knots = [u_knots.len() as i32, v_knots.len() as i32];
    let fpar = [u1, v1];
    let lpar = [u2, v2];
    let fp_tol = [u1 + tol, v1 + tol];
    let fm_tol = [u1 - tol, v1 - tol];
    let lp_tol = [u2 + tol, v2 + tol];
    let lm_tol = [u2 - tol, v2 - tol];
    let mut nb_grid = [0i32, 0i32];

    for j in 0..2 {
        let knots = if j == 0 { u_knots } else { v_knots };
        let mut i_min = -1i32;
        let mut i_max = -1i32;
        for i in 1..=nb_knots[j] {
            if i_min != -1 && i_max != -1 {
                break;
            }
            if i_min == -1 && fp_tol[j] < knots[(i - 1) as usize] {
                i_min = i - 1;
            }
            let lmi = nb_knots[j] - i + 1;
            if i_max == -1 && lm_tol[j] > knots[(lmi - 1) as usize] {
                i_max = lmi + 1;
            }
        }
        if i_min == -1 {
            i_min = 1;
        }
        if i_max == -1 {
            i_max = nb_knots[j];
        }
        if i_min == 0 {
            i_min = 1;
        }
        if i_max > nb_knots[j] {
            i_max = nb_knots[j];
        }
        if i_max < i_min {
            return Ok(());
        }
        if i_max == i_min {
            i_max += 1;
            i_min -= 1;
            if i_min == 0 {
                i_min = 1;
            }
            if i_max > nb_knots[j] {
                i_max = nb_knots[j];
            }
        }
        nb_grid[j] = (i_max - i_min) * nb_samples[j] + 1;
        if j == 0 {
            sdata.set_range_u_grid(nb_grid[j]);
        } else {
            sdata.set_range_v_grid(nb_grid[j]);
        }

        let mut i_abs = 1i32;
        let mut max_par = if j == 0 { u2 } else { v2 };
        for i in i_min..i_max {
            let mut min_par = if i == i_min {
                if fm_tol[j] > knots[(i_min - 1) as usize] {
                    fpar[j]
                } else {
                    knots[(i_min - 1) as usize]
                }
            } else {
                knots[(i - 1) as usize]
            };
            max_par = if i == i_max - 1 {
                if lp_tol[j] < knots[(i_max - 1) as usize] {
                    lpar[j]
                } else {
                    knots[(i_max - 1) as usize]
                }
            } else {
                knots[i as usize]
            };
            let delta = (max_par - min_par) / (nb_samples[j] as f64);
            for _ in 0..nb_samples[j] {
                if j == 0 {
                    sdata.set_u_param(i_abs, min_par);
                } else {
                    sdata.set_v_param(i_abs, min_par);
                }
                i_abs += 1;
                min_par += delta;
            }
        }
        if j == 0 {
            sdata.set_u_param(i_abs, max_par);
        } else {
            sdata.set_v_param(i_abs, max_par);
        }
    }

    let calc_defl = nb_grid[0] < 30 && nb_grid[1] < 30;
    let mut grid_box = BndBox::new();
    let mut ext_box = BndBox::new();
    let nu_g = nb_grid[0] as usize;
    let nv_g = nb_grid[1] as usize;
    let mut grid_pts: Vec<Pnt> = if calc_defl {
        vec![Pnt::default(); nu_g * nv_g]
    } else {
        Vec::new()
    };
    let mut ext_pts: Vec<Pnt> = if calc_defl {
        vec![Pnt::default(); nu_g * nv_g]
    } else {
        Vec::new()
    };
    let mut du = 0.0;
    for i in 1..=nb_grid[0] {
        let pu = sdata.get_u_param(i);
        if calc_defl && i < nb_grid[0] {
            du = 0.5 * (sdata.get_u_param(i + 1) - pu);
        }
        for j in 1..=nb_grid[1] {
            let pv = sdata.get_v_param(j);
            if calc_defl {
                let d1 = surf.d1(pu, pv)?;
                sdata.set_grid_point(i, j, d1.p);
                grid_box.add_pnt(&d1.p);
                let idx = (i as usize - 1) * nv_g + (j as usize - 1);
                grid_pts[idx] = d1.p;
                if i < nb_grid[0] && j < nb_grid[1] {
                    let dv = 0.5 * (sdata.get_v_param(j + 1) - pv);
                    let shift = Vec3::from_xyz(d1.d1u.xyz() * du + d1.d1v.xyz() * dv);
                    let p2 = d1.p.translated(&shift);
                    ext_box.add_pnt(&p2);
                    ext_pts[idx] = p2;
                }
            } else {
                let p = surf.value(pu, pv)?;
                sdata.set_grid_point(i, j, p);
            }
        }
    }

    let mut def = 0.0;
    if calc_defl {
        let (xmin, ymin, zmin, xmax, ymax, zmax) = grid_box.get().map_err(|_| crate::error::Error::Domain("void grid_box"))?;
        let (xmin1, ymin1, zmin1, xmax1, ymax1, zmax1) = ext_box.get().map_err(|_| crate::error::Error::Domain("void ext_box"))?;
        let mut ext_cnt = 0;
        if xmin1 < xmin {
            def = cmax(xmin - xmin1, def);
            ext_cnt += 1;
        }
        if ymin1 < ymin {
            def = cmax(ymin - ymin1, def);
            ext_cnt += 1;
        }
        if zmin1 < zmin {
            def = cmax(zmin - zmin1, def);
            ext_cnt += 1;
        }
        if xmax1 > xmax {
            def = cmax(xmax1 - xmax, def);
            ext_cnt += 1;
        }
        if ymax1 > ymax {
            def = cmax(ymax1 - ymax, def);
            ext_cnt += 1;
        }
        if zmax1 > zmax {
            def = cmax(zmax1 - zmax, def);
            ext_cnt += 1;
        }
        if ext_cnt < 3 {
            def /= 2.0;
        }
        // Rotation-invariant cell-local sagitta bound: when a curved surface is rotated,
        // tangent extrapolations at interior hills can lie inside the global AABB of its
        // corners so `ext_box` vs `grid_box` collapses to 0 and `build_box` prunes valid
        // intersections. For each grid cell, `0.5 * |p2 - p_mid|` vanishes identically on
        // planes and equals the exact parabolic sagitta on quadratics.
        for i in 0..nu_g.saturating_sub(1) {
            for j in 0..nv_g.saturating_sub(1) {
                let p00 = grid_pts[i * nv_g + j];
                let p10 = grid_pts[(i + 1) * nv_g + j];
                let p01 = grid_pts[i * nv_g + j + 1];
                let p11 = grid_pts[(i + 1) * nv_g + j + 1];
                let p_mid = Pnt::from_xyz((p00.xyz() + p10.xyz() + p01.xyz() + p11.xyz()) * 0.25);
                let p2 = ext_pts[i * nv_g + j];
                let local_sag = 0.5 * p2.distance(&p_mid);
                if local_sag > def {
                    def = local_sag;
                }
            }
        }
    }
    if tol > def {
        def = 2.0 * tol;
    }
    sdata.set_grid_deflection(def);
    Ok(())
}

fn build_box(
    surf: &SurfaceAdaptor,
    u1: f64,
    u2: f64,
    v1: f64,
    v2: f64,
    sdata: &mut SurfaceRangeLocalizeData,
    box_out: &mut BndBox,
) -> Result<()> {
    sdata.set_frame(u1, u2, v1, v2);
    let nb_u = sdata.get_nb_u_points_in_frame();
    let nb_v = sdata.get_nb_v_points_in_frame();
    box_out.add_pnt(&surf.value(u1, v1)?);
    box_out.add_pnt(&surf.value(u2, v1)?);
    box_out.add_pnt(&surf.value(u1, v2)?);
    box_out.add_pnt(&surf.value(u2, v2)?);
    for i in 1..=nb_u {
        let p = sdata.get_u_param_in_frame(i);
        box_out.add_pnt(&surf.value(p, v1)?);
        box_out.add_pnt(&surf.value(p, v2)?);
        for j in 1..=nb_v {
            box_out.add_pnt(&sdata.get_point_in_frame(i, j));
        }
    }
    for j in 1..=nb_v {
        let p = sdata.get_v_param_in_frame(j);
        box_out.add_pnt(&surf.value(u1, p)?);
        box_out.add_pnt(&surf.value(u2, p)?);
    }
    let mut def = sdata.get_grid_deflection();
    if nb_u == 0 && nb_v == 0 {
        let nu = sdata.get_range_u_grid();
        let nv = sdata.get_range_v_grid();
        if nu >= 2 && nv >= 2 {
            let h_u = (sdata.get_u_param(nu) - sdata.get_u_param(1)) / ((nu - 1) as f64);
            let h_v = (sdata.get_v_param(nv) - sdata.get_v_param(1)) / ((nv - 1) as f64);
            if h_u > precision::p_confusion() && h_v > precision::p_confusion() {
                let r = ((u2 - u1) / h_u).max((v2 - v1) / h_v).min(1.0);
                if r < 1.0 {
                    box_out.add_pnt(&surf.value(0.5 * (u1 + u2), 0.5 * (v1 + v2))?);
                    def *= r * r;
                }
            }
        }
    }
    box_out.enlarge(def);
    Ok(())
}

fn merge_solutions(
    list_c: &[CurveRangeSample],
    list_s: &[SurfaceRangeSample],
) -> (Vec<CurveRangeSample>, Vec<SurfaceRangeSample>) {
    let mut map_s: HashMap<SurfaceRangeSample, usize> = HashMap::new();
    let mut order_s: Vec<SurfaceRangeSample> = Vec::new();
    let mut groups: Vec<Vec<CurveRangeSample>> = Vec::new();
    for (rc, rs) in list_c.iter().zip(list_s.iter()) {
        if let Some(&idx) = map_s.get(rs) {
            groups[idx].push(*rc);
        } else {
            let idx = order_s.len();
            map_s.insert(*rs, idx);
            order_s.push(*rs);
            groups.push(vec![*rc]);
        }
    }
    let mut out_c = Vec::new();
    let mut out_s = Vec::new();
    for (rs, grp) in order_s.into_iter().zip(groups) {
        for rc in grp {
            out_s.push(rs);
            out_c.push(rc);
        }
    }
    (out_c, out_s)
}

fn check_sampling(
    cr: &CurveRangeSample,
    sr: &SurfaceRangeSample,
    cd: &CurveRangeLocalizeData,
    sd: &SurfaceRangeLocalizeData,
    diff_c: f64,
    diff_u: f64,
    diff_v: f64,
) -> (bool, bool, bool) {
    const LIMIT: f64 = 1000.0;
    let mut allow_c = true;
    let mut allow_u = true;
    let mut allow_v = true;

    let nc = if cr.get_depth() == 0 { 1 } else { cd.get_nb_sample() };
    if (cd.get_nb_sample() as f64).powf((cr.get_depth() + 1) as f64) > LIMIT
        || (diff_c / (nc as f64)) < cd.get_min_range()
    {
        allow_c = false;
    }

    let nu = if sr.get_depth_u() == 0 { 1 } else { sd.get_nb_sample_u() };
    if (sd.get_nb_sample_u() as f64).powf((sr.get_depth_u() + 1) as f64) > LIMIT
        || (diff_u / (nu as f64)) < sd.get_min_range_u()
    {
        allow_u = false;
    }

    let nv = if sr.get_depth_v() == 0 { 1 } else { sd.get_nb_sample_v() };
    if (sd.get_nb_sample_v() as f64).powf((sr.get_depth_v() + 1) as f64) > LIMIT
        || (diff_v / (nv as f64)) < sd.get_min_range_v()
    {
        allow_v = false;
    }
    (allow_c, allow_u, allow_v)
}

// Keep unused imports quiet if needed.
#[allow(dead_code)]
fn _check_ax1(_: &Ax1) {}

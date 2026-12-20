//! Port of `ShapeAnalysis_Curve.{hxx,cxx}`.

use std::ops::Sub;
use std::sync::Arc;

use occt_bnd::BndBox2d;
use occt_brepadaptor::CurveAdaptor;
use occt_extrema::curve_tool::CurveTool;
use occt_extrema::ext_pc::ExtPC;
use occt_extrema2::locate_ext_pc::LocateExtPC;
use occt_geom::geom2d::{Curve2d, GeomCurve2d, HCurve2d, Line2d};
use occt_geom::Geom2dAdaptorCurve;
use occt_geom::{BSplineCurve, BezierCurve, Curve, CurveType, GeomAdaptorCurve, GeomCurve, HCurve};
use occt_gp::{elclib, Dir2d, Lin2d, Pnt, Pnt2d, precision, Vec2d, XYZ};
use occt_int2d::curve_tool::CurveTool as Geom2dCurveTool;

use crate::shape_analysis::adjust_by_period;
use crate::shape_extend::ComplexCurve;

/// Wrapper adapting `occt_brepadaptor::CurveAdaptor` to `occt_extrema::ext_pc::CurveTool`.
///
/// Caches owned `BezierCurve`/`BSplineCurve` if needed so `CurveTool::{bezier, bspline}` can
/// return references for non-`GeomAdaptorCurve` adaptors (e.g. `CurveOnSurface`).
pub struct AdaptorCurveTool {
    inner: CurveAdaptor,
    bezier_cache: Option<BezierCurve>,
    bspline_cache: Option<BSplineCurve>,
}

impl AdaptorCurveTool {
    pub fn new(inner: CurveAdaptor) -> Self {
        let bezier_cache = inner.bezier().ok();
        let bspline_cache = inner.bspline().ok();
        Self { inner, bezier_cache, bspline_cache }
    }

    pub fn is_closed(&self) -> bool {
        self.inner.is_closed().unwrap_or(false)
    }

    pub fn inner(&self) -> &CurveAdaptor {
        &self.inner
    }
}

impl CurveTool for AdaptorCurveTool {
    fn first_parameter(&self) -> f64 {
        self.inner.first_parameter()
    }
    fn last_parameter(&self) -> f64 {
        self.inner.last_parameter()
    }
    fn get_type(&self) -> CurveType {
        self.inner.get_type()
    }
    fn nb_intervals(&self, s: occt_geom::Shape) -> occt_extrema::Result<i32> {
        self.inner.nb_intervals(s).map_err(|_| occt_extrema::Error::Construction("nb_intervals"))
    }
    fn intervals(&self, s: occt_geom::Shape) -> occt_extrema::Result<Vec<f64>> {
        self.inner.intervals(s).map_err(|_| occt_extrema::Error::Construction("intervals"))
    }
    fn is_periodic(&self) -> occt_extrema::Result<bool> {
        self.inner.is_periodic().map_err(|_| occt_extrema::Error::Construction("is_periodic"))
    }
    fn period(&self) -> occt_extrema::Result<f64> {
        self.inner.period().map_err(|_| occt_extrema::Error::Construction("period"))
    }
    fn resolution(&self, r3d: f64) -> f64 {
        self.inner.resolution(r3d).unwrap_or(r3d)
    }
    fn value(&self, u: f64) -> occt_extrema::Result<Pnt> {
        self.inner.d0(u).map_err(|_| occt_extrema::Error::Construction("d0"))
    }
    fn d1(&self, u: f64) -> occt_extrema::Result<(Pnt, occt_gp::Vec3)> {
        let r = self.inner.d1(u).map_err(|_| occt_extrema::Error::Construction("d1"))?;
        Ok((r.p, r.d1))
    }
    fn d2(&self, u: f64) -> occt_extrema::Result<(Pnt, occt_gp::Vec3, occt_gp::Vec3)> {
        let r = self.inner.d2(u).map_err(|_| occt_extrema::Error::Construction("d2"))?;
        Ok((r.p, r.d1, r.d2))
    }
    fn dn(&self, u: f64, n: i32) -> occt_extrema::Result<occt_gp::Vec3> {
        self.inner.dn(u, n).map_err(|_| occt_extrema::Error::Construction("dn"))
    }
    fn line(&self) -> occt_extrema::Result<occt_gp::Lin> {
        self.inner.line().map_err(|_| occt_extrema::Error::Construction("line"))
    }
    fn circle(&self) -> occt_extrema::Result<occt_gp::Circ> {
        self.inner.circle().map_err(|_| occt_extrema::Error::Construction("circle"))
    }
    fn ellipse(&self) -> occt_extrema::Result<occt_gp::Elips> {
        self.inner.ellipse().map_err(|_| occt_extrema::Error::Construction("ellipse"))
    }
    fn hyperbola(&self) -> occt_extrema::Result<occt_gp::Hypr> {
        self.inner.hyperbola().map_err(|_| occt_extrema::Error::Construction("hyperbola"))
    }
    fn parabola(&self) -> occt_extrema::Result<occt_gp::Parab> {
        self.inner.parabola().map_err(|_| occt_extrema::Error::Construction("parabola"))
    }
    fn bezier(&self) -> occt_extrema::Result<&BezierCurve> {
        self.bezier_cache.as_ref().ok_or(occt_extrema::Error::Construction("bezier"))
    }
    fn bspline(&self) -> occt_extrema::Result<&BSplineCurve> {
        self.bspline_cache.as_ref().ok_or(occt_extrema::Error::Construction("bspline"))
    }
}

/// Helper trait for curve projection inside `ShapeAnalysis_Curve`.
pub trait ProjectableCurve: CurveTool {
    fn is_closed_curve(&self) -> bool;
}

impl ProjectableCurve for GeomAdaptorCurve {
    fn is_closed_curve(&self) -> bool {
        self.is_closed().unwrap_or(false)
    }
}

impl ProjectableCurve for AdaptorCurveTool {
    fn is_closed_curve(&self) -> bool {
        self.is_closed()
    }
}

fn project_on_segments<C: ProjectableCurve + ?Sized>(
    curve: &C,
    point: &Pnt,
    seg_count: i32,
    start_param: &mut f64,
    end_param: &mut f64,
    proj_distance: &mut f64,
    proj_point: &mut Pnt,
    proj_param: &mut f64,
) {
    if seg_count <= 0 {
        return;
    }
    let param_step = (*end_param - *start_param) / seg_count as f64;
    let mut min_sq_dist = (*proj_distance) * (*proj_distance);
    let mut has_changed = false;
    for i in 0..=seg_count {
        let cur_param = *start_param + param_step * i as f64;
        if let Ok(cur_pt) = curve.value(cur_param) {
            let cur_sq = cur_pt.square_distance(point);
            if cur_sq < min_sq_dist {
                min_sq_dist = cur_sq;
                *proj_point = cur_pt;
                *proj_param = cur_param;
                has_changed = true;
            }
        }
    }
    if has_changed {
        *proj_distance = min_sq_dist.sqrt();
    }
    *end_param = (*end_param).min(*proj_param + param_step);
    *start_param = (*start_param).max(*proj_param - param_step);
}

fn is_bounded_curve(c: &HCurve) -> bool {
    matches!(c.as_ref(), Curve::Bezier(_) | Curve::BSpline(_) | Curve::Trimmed(_))
}

/// `ShapeAnalysis_Curve`: point-on-curve projection, validation, sampling, planarity, and
/// seam selection helpers.
#[derive(Clone, Copy, Debug, Default)]
pub struct ShapeAnalysisCurve;

impl ShapeAnalysisCurve {
    pub fn new() -> Self {
        Self
    }

    pub fn project(
        &self,
        c3d: &HCurve,
        p3d: &Pnt,
        preci: f64,
        adjust_to_ends: bool,
    ) -> (f64, Pnt, f64) {
        let u_min = c3d.first_parameter();
        let u_max = c3d.last_parameter();
        if u_min < u_max {
            self.project_range(c3d, p3d, preci, u_min, u_max, adjust_to_ends)
        } else {
            self.project_range(c3d, p3d, preci, u_max, u_min, adjust_to_ends)
        }
    }

    pub fn project_range(
        &self,
        c3d: &HCurve,
        p3d: &Pnt,
        preci: f64,
        cf: f64,
        cl: f64,
        adjust_to_ends: bool,
    ) -> (f64, Pnt, f64) {
        let mut u_min = if cf < cl { cf } else { cl };
        let mut u_max = if cf < cl { cl } else { cf };
        let Ok(mut gac) = GeomAdaptorCurve::with_bounds(c3d, u_min, u_max) else {
            return (precision::infinite(), Pnt::new(0.0, 0.0, 0.0), 0.0);
        };
        if is_bounded_curve(c3d) {
            let prec = if adjust_to_ends { preci } else { precision::confusion() };
            if let (Ok(low_bound), Ok(hig_bound)) = (gac.d0(u_min), gac.d0(u_max)) {
                let d_low = low_bound.distance(p3d);
                if d_low <= prec {
                    return (d_low, low_bound, u_min);
                }
                let d_hig = hig_bound.distance(p3d);
                if d_hig <= prec {
                    return (d_hig, hig_bound, u_max);
                }
            }
        }
        if !c3d.is_closed() {
            let res = gac.resolution(preci);
            let delta = res.min((u_max - u_min) * 0.1);
            u_min -= delta;
            u_max += delta;
            let _ = gac.load_with_bounds(c3d, u_min, u_max);
        }
        self.project_act(&gac, p3d, preci)
    }

    pub fn project_adaptor<C: ProjectableCurve + ?Sized>(
        &self,
        c3d: &C,
        p3d: &Pnt,
        preci: f64,
        adjust_to_ends: bool,
    ) -> (f64, Pnt, f64) {
        let u_min = c3d.first_parameter();
        let u_max = c3d.last_parameter();
        if precision::is_infinite(u_min) && precision::is_infinite(u_max) {
            return self.project_act(c3d, p3d, preci);
        }
        let prec = if adjust_to_ends { preci } else { precision::confusion() };
        let low_bound = c3d.value(u_min).unwrap_or(Pnt::new(0.0, 0.0, 0.0));
        let hig_bound = c3d.value(u_max).unwrap_or(Pnt::new(0.0, 0.0, 0.0));
        let distmin_l = low_bound.distance(p3d);
        let distmin_h = hig_bound.distance(p3d);
        if distmin_l <= prec {
            return (distmin_l, low_bound, u_min);
        }
        if distmin_h <= prec {
            return (distmin_h, hig_bound, u_max);
        }
        let (dist_proj, proj, param) = self.project_act(c3d, p3d, preci);
        if dist_proj < distmin_l + precision::confusion() && dist_proj < distmin_h + precision::confusion() {
            return (dist_proj, proj, param);
        }
        if distmin_l < distmin_h {
            (distmin_l, low_bound, u_min)
        } else {
            (distmin_h, hig_bound, u_max)
        }
    }

    pub fn project_act<C: ProjectableCurve + ?Sized>(
        &self,
        curve: &C,
        point: &Pnt,
        tolerance: f64,
    ) -> (f64, Pnt, f64) {
        let mut ok = false;
        let mut proj_param = 0.0;
        let mut proj_point = Pnt::new(0.0, 0.0, 0.0);

        if let Ok(ext) = ExtPC::new(point, curve, precision::p_confusion()) {
            if ext.is_done() {
                if let Ok(nb) = ext.nb_ext() {
                    if nb > 0 {
                        let mut min_dist = precision::REAL_LAST;
                        let mut min_idx = 0;
                        for i in 1..=nb {
                            if !ext.is_min(i).unwrap_or(false) {
                                continue;
                            }
                            if let Ok(d2) = ext.square_distance(i) {
                                if d2 < min_dist {
                                    min_dist = d2;
                                    min_idx = i;
                                }
                            }
                        }
                        if min_idx != 0 {
                            if let Ok(pt) = ext.point(min_idx) {
                                proj_param = pt.parameter();
                                proj_point = pt.value();
                                ok = true;
                            }
                        }
                    }
                }
            }
        }

        let mut u_min = curve.first_parameter();
        let mut u_max = curve.last_parameter();
        let mut is_closed_curve = false;
        let mut curve_period = 0.0;
        let mut proj_distance;
        let mut mod_min = precision::infinite();
        let computed_param = proj_param;
        let computed_proj = proj_point;
        let mut has_old_solution = false;
        let mut old_param = 0.0;
        let mut old_proj = Pnt::new(0.0, 0.0, 0.0);

        if ok {
            has_old_solution = true;
            old_proj = proj_point;
            old_param = proj_param;
            proj_distance = proj_point.distance(point);
            mod_min = proj_distance;
            if proj_distance > tolerance {
                ok = false;
            }
            if curve.is_closed_curve() {
                is_closed_curve = true;
                curve_period = u_max - u_min;
            }
        }

        if !ok {
            proj_param = 0.0;
            match curve.get_type() {
                CurveType::Circle => {
                    if let Ok(circ) = curve.circle() {
                        proj_point = *circ.location();
                        if circ.radius() <= occt_gp::gp::resolution()
                            || point.square_distance(&proj_point) <= occt_gp::gp::resolution()
                        {
                            proj_param = curve.first_parameter();
                            let d = circ.x_axis().direction().xyz();
                            proj_point = Pnt::from_xyz(proj_point.xyz().added(d.multiplied(circ.radius())));
                        } else {
                            proj_param = elclib::parameter_circ(&circ, point);
                            proj_point = elclib::value_circ(proj_param, &circ);
                        }
                        is_closed_curve = true;
                        curve_period = 2.0 * std::f64::consts::PI;
                    }
                }
                CurveType::Hyperbola => {
                    if let Ok(hypr) = curve.hyperbola() {
                        proj_param = elclib::parameter_hypr(&hypr, point);
                        proj_point = elclib::value_hypr(proj_param, &hypr);
                    }
                }
                CurveType::Parabola => {
                    if let Ok(parab) = curve.parabola() {
                        proj_param = elclib::parameter_parab(&parab, point);
                        proj_point = elclib::value_parab(proj_param, &parab);
                    }
                }
                CurveType::Line => {
                    if let Ok(lin) = curve.line() {
                        proj_param = elclib::parameter_lin(&lin, point);
                        proj_point = elclib::value_lin(proj_param, &lin);
                    }
                }
                CurveType::Ellipse => {
                    if let Ok(elips) = curve.ellipse() {
                        proj_param = elclib::parameter_elips(&elips, point);
                        proj_point = elclib::value_elips(proj_param, &elips);
                        is_closed_curve = true;
                        curve_period = 2.0 * std::f64::consts::PI;
                    }
                }
                _ => {
                    proj_distance = precision::infinite();
                    project_on_segments(
                        curve,
                        point,
                        25,
                        &mut u_min,
                        &mut u_max,
                        &mut proj_distance,
                        &mut proj_point,
                        &mut proj_param,
                    );
                    if proj_distance <= tolerance {
                        return (proj_distance, proj_point, proj_param);
                    }

                    if let Ok(loc) = LocateExtPC::with_range(point, curve, proj_param, u_min, u_max, tolerance) {
                        if loc.is_done() {
                            if let Ok(pt) = loc.point() {
                                proj_param = pt.parameter();
                                proj_point = pt.value();
                                let d_newton = point.distance(&proj_point);
                                if d_newton < mod_min {
                                    return (d_newton, proj_point, proj_param);
                                }
                            }
                        }
                    }

                    for seg_count in [40, 20, 25, 40] {
                        project_on_segments(
                            curve,
                            point,
                            seg_count,
                            &mut u_min,
                            &mut u_max,
                            &mut proj_distance,
                            &mut proj_point,
                            &mut proj_param,
                        );
                        if proj_distance <= tolerance {
                            return (proj_distance, proj_point, proj_param);
                        }
                    }

                    if proj_distance > mod_min {
                        proj_distance = mod_min;
                        proj_param = computed_param;
                        proj_point = computed_proj;
                    }
                    return (proj_distance, proj_point, proj_param);
                }
            }
        }

        if is_closed_curve && (proj_param < u_min || proj_param > u_max) {
            proj_param += adjust_by_period(proj_param, 0.5 * (u_min + u_max), curve_period);
        }

        if has_old_solution {
            let old_dist = old_proj.square_distance(point);
            let new_dist = proj_point.square_distance(point);
            if old_dist < new_dist {
                proj_point = old_proj;
                proj_param = old_param;
            }
        }
        (proj_point.distance(point), proj_point, proj_param)
    }

    pub fn next_project_range(
        &self,
        param_prev: f64,
        c3d: &HCurve,
        p3d: &Pnt,
        preci: f64,
        cf: f64,
        cl: f64,
        adjust_to_ends: bool,
    ) -> (f64, Pnt, f64) {
        let mut u_min = if cf < cl { cf } else { cl };
        let mut u_max = if cf < cl { cl } else { cf };
        let Ok(mut gac) = GeomAdaptorCurve::with_bounds(c3d, u_min, u_max) else {
            return (precision::infinite(), Pnt::new(0.0, 0.0, 0.0), 0.0);
        };
        if is_bounded_curve(c3d) {
            let prec = if adjust_to_ends { preci } else { precision::confusion() };
            if let (Ok(low_bound), Ok(hig_bound)) = (gac.d0(u_min), gac.d0(u_max)) {
                let d_low = low_bound.distance(p3d);
                if d_low <= prec {
                    return (d_low, low_bound, u_min);
                }
                let d_hig = hig_bound.distance(p3d);
                if d_hig <= prec {
                    return (d_hig, hig_bound, u_max);
                }
            }
        }
        if !c3d.is_closed() {
            let delta = gac.resolution(preci).min((u_max - u_min) * 0.1);
            u_min -= delta;
            u_max += delta;
            let _ = gac.load_with_bounds(c3d, u_min, u_max);
        }
        self.next_project_adaptor(param_prev, &gac, p3d, preci)
    }

    pub fn next_project_adaptor<C: ProjectableCurve + ?Sized>(
        &self,
        param_prev: f64,
        c3d: &C,
        p3d: &Pnt,
        preci: f64,
    ) -> (f64, Pnt, f64) {
        let u_min = c3d.first_parameter();
        let u_max = c3d.last_parameter();
        if let Ok(loc) = LocateExtPC::with_range(p3d, c3d, param_prev, u_min, u_max, preci) {
            if loc.is_done() {
                if let Ok(pt) = loc.point() {
                    let proj = pt.value();
                    let param = pt.parameter();
                    return (p3d.distance(&proj), proj, param);
                }
            }
        }
        self.project_adaptor(c3d, p3d, preci, false)
    }

    pub fn validate_range(
        &self,
        curve: &mut HCurve,
        first: &mut f64,
        last: &mut f64,
        preci: f64,
    ) -> bool {
        let cf = curve.first_parameter();
        let cl = curve.last_parameter();
        if is_bounded_curve(curve) && !curve.is_closed() {
            if *first < cf {
                *first = cf;
            } else if *first > cl {
                *first = cl;
            }
            if *last < cf {
                *last = cf;
            } else if *last > cl {
                *last = cl;
            }
        }

        if Self::is_periodic(curve) {
            let (f, l) = elclib::adjust_periodic(cf, cl, precision::p_confusion(), *first, *last);
            *first = f;
            *last = l;
        } else if *first < *last {
            // OK
        } else if curve.is_closed() {
            if (*last - cf).abs() < precision::p_confusion() {
                *last = cl;
            } else if (*first - cl).abs() < precision::p_confusion() {
                *first = cf;
            } else {
                if let (Ok(pf), Ok(pcf)) = (curve.value(*first), curve.value(cf)) {
                    if pf.distance(&pcf) < preci {
                        *first = cf;
                    }
                }
                if let (Ok(pl), Ok(pcl)) = (curve.value(*last), curve.value(cl)) {
                    if pl.distance(&pcl) < preci {
                        *last = cl;
                    }
                }
                if *first > *last {
                    std::mem::swap(first, last);
                }
            }
        } else if let Curve::BSpline(bs) = curve.as_ref() {
            let closed_tol = bs.start_point().distance(&bs.end_point())
                <= preci;
            if closed_tol {
                if (*last - cf).abs() < precision::p_confusion() {
                    *last = cl;
                } else if (*first - cl).abs() < precision::p_confusion() {
                    *first = cf;
                } else {
                    std::mem::swap(first, last);
                }
            } else if *first > *last {
                *first = curve.reversed_parameter(*first);
                *last = curve.reversed_parameter(*last);
                let mut c = (**curve).clone();
                c.reverse();
                *curve = Arc::new(c);
            }
            if *first == *last {
                *first = cf;
                *last = cl;
                return false;
            }
        } else {
            if *first > *last {
                *first = curve.reversed_parameter(*first);
                *last = curve.reversed_parameter(*last);
                let mut c = (**curve).clone();
                c.reverse();
                *curve = Arc::new(c);
            }
            if *first == *last {
                *first -= precision::p_confusion();
                *last += precision::p_confusion();
            }
            return false;
        }
        true
    }

    pub fn fill_bnd_box(
        &self,
        c2d: &HCurve2d,
        first: f64,
        last: f64,
        n_points: i32,
        exact: bool,
        box2d: &mut BndBox2d,
    ) {
        if !exact {
            let nseg = if n_points < 2 { 1 } else { n_points - 1 };
            let step = (last - first) / nseg as f64;
            for i in 0..=nseg {
                let par = first + i as f64 * step;
                if let Ok(pnt) = c2d.value(par) {
                    box2d.add_pnt(&pnt);
                }
            }
            return;
        }

        let Ok(ac) = Geom2dAdaptorCurve::with_bounds(c2d, first, last) else {
            return;
        };
        let nb_int = ac.nb_intervals(occt_geom::Shape::C2).unwrap_or(1);
        let nb_samples = if nb_int < 2 { n_points - 1 } else { nb_int };
        let params: Vec<f64> = if nb_samples == nb_int {
            ac.intervals(occt_geom::Shape::C2).unwrap_or_default()
        } else {
            let step = (last - first) / nb_samples as f64;
            (0..=nb_samples).map(|i| first + i as f64 * step).collect()
        };
        for i in 0..params.len() {
            let par1 = params[i];
            if let Ok(pnt) = c2d.value(par1) {
                box2d.add_pnt(&pnt);
            }
            if i + 1 < params.len() {
                let par2 = params[i + 1];
                let par = (par1 + par2) * 0.5;
                if let Some(pextr) = search_for_extremum(c2d, par1, par2, Vec2d::new(1.0, 0.0), par) {
                    box2d.add_pnt(&pextr);
                }
                if let Some(pextr) = search_for_extremum(c2d, par1, par2, Vec2d::new(0.0, 1.0), par) {
                    box2d.add_pnt(&pextr);
                }
            }
        }
    }

    pub fn select_forward_seam(&self, c1: &HCurve2d, c2: &HCurve2d) -> i32 {
        let Some(l1) = line_from_curve2d(c1) else { return 0 };
        let Some(l2) = line_from_curve2d(c2) else { return 0 };

        let the_dir = l1.direction();
        let the_loc1 = l1.location();
        let the_loc2 = l2.location();

        let (mut u_pos, mut u_neg, mut v_pos, mut v_neg) = (false, false, false, false);
        if the_dir.x() > 0.0 {
            u_pos = true;
        } else if the_dir.x() < 0.0 {
            u_neg = true;
        } else if the_dir.y() > 0.0 {
            v_pos = true;
        } else if the_dir.y() < 0.0 {
            v_neg = true;
        }

        if v_pos {
            if the_loc1.x() > the_loc2.x() { 1 } else { 2 }
        } else if v_neg {
            if the_loc1.x() > the_loc2.x() { 2 } else { 1 }
        } else if u_pos {
            if the_loc1.y() < the_loc2.y() { 1 } else { 2 }
        } else if u_neg {
            if the_loc1.y() < the_loc2.y() { 2 } else { 1 }
        } else {
            0
        }
    }

    pub fn is_planar_points(pnts: &[Pnt], normal: &mut XYZ, preci: f64) -> bool {
        let precision = if preci > 0.0 { preci } else { precision::confusion() };
        let no_norm = normal.square_modulus() == 0.0;

        if pnts.len() < 3 {
            let n1 = pnts[0].xyz().sub(pnts[1].xyz());
            if no_norm {
                *normal = get_any_normal(n1);
                return true;
            }
            return n1.dot(*normal).abs() < precision::confusion();
        }

        let mut max_dir = XYZ::new(0.0, 0.0, 0.0);
        if no_norm {
            let mut center = XYZ::new(0.0, 0.0, 0.0);
            for p in pnts {
                center = center.added(p.xyz());
            }
            center = center.divided(pnts.len() as f64);

            max_dir = pnts[0].xyz().sub(center);
            *normal = pnts[pnts.len() - 1].xyz().sub(center).crossed(max_dir);

            for i in 0..pnts.len() - 1 {
                let tmp_dir = pnts[i + 1].xyz().sub(center);
                if tmp_dir.square_modulus() > max_dir.square_modulus() {
                    max_dir = tmp_dir;
                }
                let mut delta = pnts[i].xyz().sub(center).crossed(pnts[i + 1].xyz().sub(center));
                if normal.dot(delta) < 0.0 {
                    delta = delta.multiplied(-1.0);
                }
                *normal = normal.added(delta);
            }
        }

        let nrm = normal.modulus();
        if nrm < precision::confusion() {
            *normal = get_any_normal(max_dir);
            return true;
        }
        *normal = normal.divided(nrm);

        let mut mind = precision::REAL_LAST;
        let mut maxd = -precision::REAL_LAST;
        for p in pnts {
            let dev = p.xyz().dot(*normal);
            if dev < mind {
                mind = dev;
            }
            if dev > maxd {
                maxd = dev;
            }
        }
        (maxd - mind) <= precision
    }

    pub fn is_planar_curve(curve: &HCurve, normal: &mut XYZ, preci: f64) -> bool {
        let precision = if preci > 0.0 { preci } else { precision::confusion() };
        let no_norm = normal.square_modulus() == 0.0;

        match curve.as_ref() {
            Curve::Line(line) => {
                let n1 = line.position().direction().xyz();
                if no_norm {
                    *normal = get_any_normal(n1);
                    return true;
                }
                n1.dot(*normal).abs() < precision::confusion()
            }
            Curve::Circle(c) => is_planar_conic(c.axis().direction().xyz(), normal, no_norm),
            Curve::Ellipse(c) => is_planar_conic(c.axis().direction().xyz(), normal, no_norm),
            Curve::Hyperbola(c) => is_planar_conic(c.axis().direction().xyz(), normal, no_norm),
            Curve::Parabola(c) => is_planar_conic(c.axis().direction().xyz(), normal, no_norm),
            Curve::Trimmed(t) => Self::is_planar_curve(t.basis_curve(), normal, precision),
            Curve::Offset(o) => Self::is_planar_curve(o.basis_curve(), normal, precision),
            Curve::BSpline(bs) => {
                let poles: Vec<Pnt> = (1..=bs.nb_poles()).filter_map(|i| bs.pole(i).ok()).collect();
                Self::is_planar_points(&poles, normal, precision)
            }
            Curve::Bezier(bz) => {
                let poles: Vec<Pnt> = (1..=bz.nb_poles()).filter_map(|i| bz.pole(i).ok()).collect();
                Self::is_planar_points(&poles, normal, precision)
            }
        }
    }

    pub fn is_planar_complex_curve<C: ComplexCurve>(complex: &C, normal: &mut XYZ, preci: f64) -> bool {
        let precision = if preci > 0.0 { preci } else { precision::confusion() };
        let mut seq = Vec::new();
        for i in 1..=complex.nb_curves() {
            append_control_poles(&mut seq, complex.curve(i));
        }
        Self::is_planar_points(&seq, normal, precision)
    }

    pub fn get_sample_points_3d(curve: &HCurve, first: f64, last: f64, seq: &mut Vec<Pnt>) -> bool {
        let adelta = curve.last_parameter() - curve.first_parameter();
        if adelta == 0.0 {
            return false;
        }
        let ak = ((last - first) / adelta).ceil() as i32;
        let mut nbp = 100 * ak;
        match curve.as_ref() {
            Curve::Line(_) => nbp = 2,
            Curve::Circle(_) => nbp = 360 * ak,
            Curve::BSpline(bs) => {
                nbp = bs.nb_knots() * bs.degree() * ak;
                if nbp < 2 {
                    nbp = 2;
                }
            }
            Curve::Bezier(bz) => {
                nbp = 3 + bz.nb_poles();
            }
            Curve::Offset(o) => return Self::get_sample_points_3d(o.basis_curve(), first, last, seq),
            Curve::Trimmed(t) => return Self::get_sample_points_3d(t.basis_curve(), first, last, seq),
            _ => {}
        }
        let Ok(gac) = GeomAdaptorCurve::new(curve) else {
            return false;
        };
        let step = (last - first) / (nbp - 1) as f64;
        for i in 0..nbp - 1 {
            if let Ok(p) = gac.d0(first + step * i as f64) {
                seq.push(p);
            }
        }
        if let Ok(p) = gac.d0(last) {
            seq.push(p);
        }
        true
    }

    pub fn get_sample_points_2d(curve: &HCurve2d, first: f64, last: f64, seq: &mut Vec<Pnt2d>) -> bool {
        let Ok(c) = Geom2dAdaptorCurve::with_bounds(curve, first, last) else {
            return false;
        };
        let mut nbs = Geom2dCurveTool(&c).nb_samples_all().unwrap_or(2);
        if nbs > 2 {
            nbs *= 4;
        }
        let step = (last - first) / (nbs - 1) as f64;
        for i in 0..nbs - 1 {
            if let Ok(p) = c.d0(first + step * i as f64) {
                seq.push(p);
            }
        }
        if let Ok(p) = c.d0(last) {
            seq.push(p);
        }
        true
    }

    pub fn is_closed(curve: &HCurve, preci: f64) -> bool {
        if curve.is_closed() {
            return true;
        }
        let prec = preci.max(precision::confusion());
        let f = curve.first_parameter();
        let l = curve.last_parameter();
        if precision::is_infinite(f) || precision::is_infinite(l) {
            return false;
        }
        let (Ok(pf), Ok(pl)) = (curve.value(f), curve.value(l)) else {
            return false;
        };
        pf.square_distance(&pl) <= prec * prec
    }

    pub fn is_periodic(curve: &HCurve) -> bool {
        let mut cur = curve;
        loop {
            match cur.as_ref() {
                Curve::Offset(o) => cur = o.basis_curve(),
                Curve::Trimmed(t) => cur = t.basis_curve(),
                _ => return cur.is_periodic(),
            }
        }
    }

    pub fn is_periodic_2d(curve: &HCurve2d) -> bool {
        let mut cur = curve;
        loop {
            match cur.as_ref() {
                Curve2d::Offset(o) => cur = o.basis_curve(),
                Curve2d::Trimmed(t) => cur = t.basis_curve(),
                _ => return cur.is_periodic(),
            }
        }
    }
}

fn search_for_extremum(
    c2d: &HCurve2d,
    first: f64,
    last: f64,
    dir: Vec2d,
    mut par: f64,
) -> Option<Pnt2d> {
    let mut nb_out = 0;
    let mut res = Pnt2d::new(0.0, 0.0);
    for _ in 0..10 {
        let prev_par = par;
        let d2 = c2d.d2(par).ok()?;
        res = d2.p;
        let det = d2.d2.dot(&dir);
        if det.abs() < 1e-10 {
            return Some(res);
        }
        par -= d2.d1.dot(&dir) / det;
        if (par - prev_par).abs() < precision::p_confusion() {
            return Some(res);
        }
        if par < first {
            nb_out += 1;
            if nb_out > 3 || prev_par == first {
                return None;
            }
            par = first;
        }
        if par > last {
            nb_out += 1;
            if nb_out > 3 || prev_par == last {
                return None;
            }
            par = last;
        }
    }
    Some(res)
}

fn line_from_curve2d(c: &HCurve2d) -> Option<Line2d> {
    match c.as_ref() {
        Curve2d::Line(l) => Some(*l),
        Curve2d::Bezier(b) => {
            let s = b.start_point();
            let e = b.end_point();
            let v = Vec2d::from_points(&s, &e);
            if v.square_magnitude() < occt_gp::gp::resolution() {
                return None;
            }
            Some(Line2d::from_lin2d(&Lin2d::new(s, Dir2d::from_vec(&v).ok()?)))
        }
        Curve2d::BSpline(b) => {
            let s = b.start_point();
            let e = b.end_point();
            let v = Vec2d::from_points(&s, &e);
            if v.square_magnitude() < occt_gp::gp::resolution() {
                return None;
            }
            Some(Line2d::from_lin2d(&Lin2d::new(s, Dir2d::from_vec(&v).ok()?)))
        }
        Curve2d::Trimmed(t) => {
            let s = t.value(t.first_parameter()).ok()?;
            let e = t.value(t.last_parameter()).ok()?;
            let v = Vec2d::from_points(&s, &e);
            if v.square_magnitude() < occt_gp::gp::resolution() {
                return None;
            }
            Some(Line2d::from_lin2d(&Lin2d::new(s, Dir2d::from_vec(&v).ok()?)))
        }
        _ => None,
    }
}

fn get_any_normal(orig: XYZ) -> XYZ {
    if orig.z().abs() < precision::confusion() {
        XYZ::new(0.0, 0.0, 1.0)
    } else {
        let norm = XYZ::new(orig.z(), 0.0, -orig.x());
        let nrm = norm.modulus();
        if nrm < precision::confusion() {
            XYZ::new(0.0, 0.0, 1.0)
        } else {
            norm.divided(nrm)
        }
    }
}

fn is_planar_conic(n1: XYZ, normal: &mut XYZ, no_norm: bool) -> bool {
    if no_norm {
        *normal = n1;
        return true;
    }
    n1.crossed(*normal).square_modulus() < precision::square_confusion()
}

fn append_control_poles(seq: &mut Vec<Pnt>, curve: &HCurve) {
    match curve.as_ref() {
        Curve::Line(_) => {
            if let Ok(p) = curve.value(0.0) {
                seq.push(p);
            }
            if let Ok(p) = curve.value(1.0) {
                seq.push(p);
            }
        }
        Curve::Circle(_) | Curve::Ellipse(_) | Curve::Hyperbola(_) | Curve::Parabola(_) => {
            for u in [0.0, std::f64::consts::FRAC_PI_2, std::f64::consts::PI] {
                if let Ok(p) = curve.value(u) {
                    seq.push(p);
                }
            }
        }
        Curve::Trimmed(t) => {
            let f = curve.first_parameter();
            let l = curve.last_parameter();
            let mut done = false;
            match t.basis_curve().as_ref() {
                Curve::BSpline(bs) => {
                    let mut c = bs.clone();
                    if c.segment(f, l, precision::p_confusion()).is_ok() {
                        append_control_poles(seq, &Arc::new(Curve::BSpline(c)));
                        done = true;
                    }
                }
                Curve::Bezier(bz) => {
                    let mut c = bz.clone();
                    if c.segment(f, l).is_ok() {
                        append_control_poles(seq, &Arc::new(Curve::Bezier(c)));
                        done = true;
                    }
                }
                _ => {}
            }
            if !done {
                for u in [f, (f + l) / 2.0, l] {
                    if let Ok(p) = curve.value(u) {
                        seq.push(p);
                    }
                }
            }
        }
        Curve::Offset(_) => {
            let f = curve.first_parameter();
            let l = curve.last_parameter();
            for u in [f, (f + l) / 2.0, l] {
                if let Ok(p) = curve.value(u) {
                    seq.push(p);
                }
            }
        }
        Curve::BSpline(bs) => {
            for i in 1..=bs.nb_poles() {
                if let Ok(p) = bs.pole(i) {
                    seq.push(p);
                }
            }
        }
        Curve::Bezier(bz) => {
            for i in 1..=bz.nb_poles() {
                if let Ok(p) = bz.pole(i) {
                    seq.push(p);
                }
            }
        }
    }
}

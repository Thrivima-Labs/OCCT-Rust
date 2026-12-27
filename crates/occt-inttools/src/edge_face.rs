//! Port of `IntTools_EdgeFace.{hxx,cxx}` (OCCT 8.0.2).

use occt_brepadaptor::{BRepAdaptorCurve, BRepAdaptorSurface, CurveAdaptor, SurfaceAdaptor};
use occt_extrema2::ext_cs::ExtCS;
use occt_extrema2::int_cs::HInter;
use occt_geom::{CurveType, GeomAdaptorCurve, SurfaceType};
use occt_gp::{precision, Lin, Pnt, Pnt2d};
use occt_topo::brep::tool as bt;
use occt_topo::{Edge, Face, ShapeEnum, State};

use crate::bean_face::BeanFaceIntersector;
use crate::common_prt::CommonPrt;
use crate::context::Context;
use crate::error::Result;
use crate::helpers::cmax;
use crate::range::Range;
use crate::tools::Tools;

/// Edge/Face intersection algorithm (`IntTools_EdgeFace`).
pub struct EdgeFace {
    my_edge: Option<Edge>,
    my_face: Option<Face>,
    my_fuzzy_value: f64,
    my_c: Option<BRepAdaptorCurve>,
    my_s: Option<BRepAdaptorSurface>,
    my_criteria: f64,
    my_is_done: bool,
    my_error_status: i32,
    my_seq_of_common_prts: Vec<CommonPrt>,
    my_range: Range,
    my_quick_coincidence_check: bool,
    my_min_distance: f64,
}

impl Default for EdgeFace {
    fn default() -> Self {
        Self::new()
    }
}

impl EdgeFace {
    pub fn new() -> Self {
        Self {
            my_edge: None,
            my_face: None,
            my_fuzzy_value: precision::confusion(),
            my_c: None,
            my_s: None,
            my_criteria: 0.0,
            my_is_done: false,
            my_error_status: 1,
            my_seq_of_common_prts: Vec::new(),
            my_range: Range::empty(),
            my_quick_coincidence_check: false,
            my_min_distance: f64::MAX,
        }
    }

    pub fn set_edge(&mut self, e: Edge) {
        self.my_edge = Some(e);
    }

    pub fn edge(&self) -> Option<&Edge> {
        self.my_edge.as_ref()
    }

    pub fn set_face(&mut self, f: Face) {
        self.my_face = Some(f);
    }

    pub fn face(&self) -> Option<&Face> {
        self.my_face.as_ref()
    }

    pub fn set_range(&mut self, r: Range) {
        self.my_range = r;
    }

    pub fn set_range_bounds(&mut self, first: f64, last: f64) {
        self.my_range = Range::new(first, last);
    }

    pub fn range(&self) -> &Range {
        &self.my_range
    }

    #[inline]
    pub fn set_fuzzy_value(&mut self, fuzz: f64) {
        self.my_fuzzy_value = cmax(fuzz, precision::confusion());
    }

    #[inline]
    pub fn fuzzy_value(&self) -> f64 {
        self.my_fuzzy_value
    }

    #[inline]
    pub fn use_quick_coincidence_check(&mut self, flag: bool) {
        self.my_quick_coincidence_check = flag;
    }

    #[inline]
    pub fn is_coincidence_checked_quickly(&self) -> bool {
        self.my_quick_coincidence_check
    }

    #[inline]
    pub fn is_done(&self) -> bool {
        self.my_is_done
    }

    #[inline]
    pub fn error_status(&self) -> i32 {
        self.my_error_status
    }

    #[inline]
    pub fn common_parts(&self) -> &[CommonPrt] {
        &self.my_seq_of_common_prts
    }

    #[inline]
    pub fn minimal_distance(&self) -> f64 {
        self.my_min_distance
    }

    fn check_data(&mut self) {
        let Some(ref e) = self.my_edge else {
            self.my_error_status = 2;
            return;
        };
        if bt::degenerated(e) {
            self.my_error_status = 2;
        }
        if !bt::is_geometric_edge(e) {
            self.my_error_status = 3;
        }
    }

    pub fn is_eq_distance(p: &Pnt, bas: &SurfaceAdaptor, tol: f64) -> Result<Option<f64>> {
        match bas.get_type()? {
            SurfaceType::Cylinder => {
                let cyl = bas.cylinder()?;
                let lin_axis = Lin::new(*cyl.axis());
                let dc = lin_axis.distance(p);
                if dc < tol {
                    return Ok(Some(cyl.radius()));
                }
            }
            SurfaceType::Cone => {
                let cone = bas.cone()?;
                let lin_axis = Lin::new(*cone.axis());
                let dc = lin_axis.distance(p);
                if dc < tol {
                    let apex = cone.apex();
                    let ds = p.distance(&apex);
                    return Ok(Some(ds * cone.semi_angle().tan()));
                }
            }
            SurfaceType::Torus => {
                let torus = bas.torus()?;
                let dc = (torus.location().distance(p) - torus.major_radius()).abs();
                if dc < tol {
                    return Ok(Some(torus.minor_radius()));
                }
            }
            _ => {}
        }
        Ok(None)
    }

    fn is_projectable(&self, t: f64, ctx: &mut Context) -> Result<bool> {
        let ca = CurveAdaptor::BRep(Box::new(self.my_c.as_ref().unwrap().clone()));
        let pc = ca.value(t)?;
        ctx.is_valid_point_for_face(&pc, self.my_face.as_ref().unwrap(), self.my_criteria)
    }

    fn distance_function(&mut self, t: f64, ctx: &mut Context) -> Result<f64> {
        let ca = CurveAdaptor::BRep(Box::new(self.my_c.as_ref().unwrap().clone()));
        let sa = self.my_s.as_ref().unwrap().to_surface();
        let p = ca.value(t)?;
        if let Some(d) = Self::is_eq_distance(&p, &sa, 1.0e-7)? {
            return Ok(d - self.my_criteria);
        }
        let face = self.my_face.as_ref().unwrap();
        if let Some((_, _, d)) = ctx.project_point_on_face_surf_pub(&p, face)? {
            Ok(d - self.my_criteria)
        } else {
            self.my_error_status = 4;
            Ok(99.0)
        }
    }

    fn is_coincident(&self, ctx: &mut Context) -> Result<bool> {
        let ca = CurveAdaptor::BRep(Box::new(self.my_c.as_ref().unwrap().clone()));
        let sa = self.my_s.as_ref().unwrap().to_surface();
        let face = self.my_face.as_ref().unwrap();

        let nb_seg = if ca.get_type() == CurveType::Line && sa.get_type()? == SurfaceType::Plane {
            2i32
        } else {
            23i32
        };
        let thresh = 0.5;
        let thresh_f = ((nb_seg + 1) as f64 * 0.25) as i32;
        let thresh_l = ((nb_seg + 1) as f64 * 0.75) as i32;

        let (mut t1, mut t2) = self.my_range.range();
        let bnd_shift = 0.01 * (t2 - t1);
        t1 += bnd_shift;
        t2 -= bnd_shift;
        let dt = (t2 - t1) / (nb_seg as f64);

        let mut is_classified = false;
        let mut cnt = 0i32;
        for i in 0..=nb_seg {
            let t = t1 + (i as f64) * dt;
            let p = ca.value(t)?;
            let Some((u, v, d)) = ctx.project_point_on_face_surf_pub(&p, face)? else {
                continue;
            };
            if d > self.my_criteria {
                if d > 100.0 * self.my_criteria {
                    return Ok(false);
                }
                continue;
            }
            cnt += 1;
            if (0 < i && i < thresh_f) || (thresh_l < i && i < nb_seg) {
                continue;
            }
            if is_classified && i != nb_seg {
                continue;
            }
            let st = ctx.fclass2d(face)?.perform(&Pnt2d::new(u, v))?;
            if st == State::Out {
                return Ok(false);
            }
            if i != 0 {
                is_classified = true;
            }
        }
        let coeff = (cnt as f64) / ((nb_seg + 1) as f64);
        Ok(coeff > thresh)
    }

    pub fn perform(&mut self, ctx: &mut Context) -> Result<()> {
        self.my_seq_of_common_prts.clear();
        self.my_is_done = false;
        self.my_min_distance = f64::MAX;
        self.my_error_status = 0;

        self.check_data();
        if self.my_error_status != 0 {
            return Ok(());
        }
        let edge = self.my_edge.as_ref().unwrap().clone();
        let face = self.my_face.as_ref().unwrap().clone();
        let mut cp_tmpl = CommonPrt::new();
        cp_tmpl.set_edge1(edge.clone());

        let bac = BRepAdaptorCurve::new(&edge)?;
        let ca = CurveAdaptor::BRep(Box::new(bac.clone()));
        let ct = ca.get_type();
        self.my_c = Some(bac.clone());

        let fuzz = self.my_fuzzy_value / 2.0;
        let tol_f = bt::tolerance_face(&face) + fuzz;
        let tol_e = bt::tolerance_edge(&edge) + fuzz;
        self.my_criteria = if ct == CurveType::BSplineCurve || ct == CurveType::BezierCurve {
            let diff1 = tol_e / tol_f;
            let diff2 = tol_f / tol_e;
            if diff1 > 100.0 || diff2 > 100.0 {
                cmax(tol_e, tol_f)
            } else {
                1.5 * tol_e + tol_f
            }
        } else {
            tol_e + tol_f
        };

        let bas = ctx.surface_adaptor(&face)?.clone();
        let sa = bas.to_surface();
        self.my_s = Some(bas.clone());

        if self.my_quick_coincidence_check && self.is_coincident(ctx)? {
            cp_tmpl.set_type(ShapeEnum::Edge);
            cp_tmpl.set_range1_bounds(self.my_range.first(), self.my_range.last());
            self.my_seq_of_common_prts.push(cp_tmpl);
            self.my_is_done = true;
            return Ok(());
        }

        // Exact 2D-projected intersection for BSpline/Bezier edges against a SurfaceOfExtrusion:
        // avoids shallow-angle tangency drift in BeanFaceIntersector and matches parallel_extrusion
        // Face-Face curve endpoints to 1e-12.
        if matches!(ct, CurveType::BSplineCurve | CurveType::BezierCurve)
            && sa.get_type()? == SurfaceType::SurfaceOfExtrusion
        {
            if let Ok((Some(c_edge), _, _)) = bt::curve_transformed(&edge) {
                if let Ok(Some(hs_surf)) = bt::surface_transformed(&face) {
                    if let Ok((u1, u2, v1, v2)) = ctx.uv_bounds(&face) {
                        if let Ok(ga_s) = occt_geom::GeomAdaptorSurface::with_bounds(
                            &hs_surf, u1, u2, v1, v2, 0.0, 0.0,
                        ) {
                            let tr = (self.my_range.first(), self.my_range.last());
                            if let Some(params) = crate::parallel_extrusion::intersect_edge_extrusion(
                                &c_edge,
                                tr,
                                &face,
                                &ga_s,
                                (u1, u2, v1, v2),
                                self.my_criteria,
                                ctx,
                            )? {
                                let dt = ca.resolution(self.my_criteria)?.min(1.0e-6);
                                for t_int in params {
                                    let p = ca.value(t_int)?;
                                    let r0 = (t_int - dt).max(tr.0);
                                    let r1 = (t_int + dt).min(tr.1);
                                    let mut cp = cp_tmpl.clone();
                                    cp.set_type(ShapeEnum::Vertex);
                                    cp.set_range1_bounds(r0, r1);
                                    cp.set_vertex_parameter1(t_int);
                                    cp.set_bounding_points(p, p);
                                    self.my_seq_of_common_prts.push(cp);
                                }
                                if !self.my_seq_of_common_prts.is_empty() {
                                    self.my_min_distance = 0.0;
                                }
                                self.my_is_done = true;
                                return Ok(());
                            }
                        }
                    }
                }
            }
        }

        let mut bfi = BeanFaceIntersector::from_adaptors(bac.clone(), bas.clone(), tol_e, tol_f)?;
        bfi.set_bean_parameters(self.my_range.first(), self.my_range.last());
        bfi.perform(ctx)?;

        if bfi.minimal_square_distance() < f64::MAX {
            self.my_min_distance = bfi.minimal_square_distance().sqrt();
        }
        if !bfi.is_done() {
            return Ok(());
        }

        let st = sa.get_type()?;
        for r in bfi.result() {
            // When a Circle crosses a Plane just past tangency, BeanFaceIntersector may merge
            // two distinct transverse crossings into one range where the distance stays below
            // `my_criteria`. If the exact analytic crossings lie inside the range and are
            // separated by more than `2 * my_criteria` in 3D, split them into two Vertex parts
            // so downstream section curves attach to distinct seam vertices without UV gaps.
            if ct == CurveType::Circle && st == SurfaceType::Plane && !is_coplanar(&ca, &sa)? {
                if let (Ok(circ), Ok(pln)) = (ca.circle(), sa.plane()) {
                    let center = *circ.location();
                    let radius = circ.radius();
                    let xd = occt_gp::Vec3::from_dir(circ.position().x_direction());
                    let yd = occt_gp::Vec3::from_dir(circ.position().y_direction());
                    let pn = occt_gp::Vec3::from_dir(pln.axis().direction());
                    let d0 = occt_gp::Vec3::from_points(pln.location(), &center).dot(&pn);
                    let a_coef = radius * xd.dot(&pn);
                    let b_coef = radius * yd.dot(&pn);
                    let m = a_coef.hypot(b_coef);
                    if m > 1.0e-12 && d0.abs() < m {
                        let phi = b_coef.atan2(a_coef);
                        let alpha = (-d0 / m).clamp(-1.0, 1.0).acos();
                        let tau = std::f64::consts::TAU;
                        let wrap_into = |t: f64, lo: f64, hi: f64| -> Option<f64> {
                            let k = ((lo - t) / tau).ceil();
                            let w = t + k * tau;
                            (w > lo && w < hi).then_some(w)
                        };
                        let r1 = wrap_into(phi - alpha, r.first(), r.last());
                        let r2 = wrap_into(phi + alpha, r.first(), r.last());
                        if let (Some(mut t1), Some(mut t2)) = (r1, r2) {
                            if t1 > t2 {
                                std::mem::swap(&mut t1, &mut t2);
                            }
                            if let (Ok(p1), Ok(p2)) = (ca.value(t1), ca.value(t2)) {
                                if p1.distance(&p2) > 2.0 * self.my_criteria {
                                    let dt = ca
                                        .resolution(self.my_criteria)?
                                        .min(0.25 * (t2 - t1));
                                    for t_root in [t1, t2] {
                                        if self.is_projectable(t_root, ctx)? {
                                            let mut cp = cp_tmpl.clone();
                                            cp.set_range1_bounds(
                                                (t_root - dt).max(r.first()),
                                                (t_root + dt).min(r.last()),
                                            );
                                            cp.set_type(ShapeEnum::Vertex);
                                            cp.set_vertex_parameter1(t_root);
                                            self.my_seq_of_common_prts.push(cp);
                                        }
                                    }
                                    continue;
                                }
                            }
                        }
                    }
                }
            }
            if self.is_projectable(Tools::intermediate_point(r.first(), r.last()), ctx)? {
                let mut cp = cp_tmpl.clone();
                cp.set_range1_bounds(r.first(), r.last());
                self.my_seq_of_common_prts.push(cp);
            }
        }

        let nb = self.my_seq_of_common_prts.len();
        for i in 0..nb {
            let (tx1, tx2) = self.my_seq_of_common_prts[i].range1_bounds();
            let px1 = ca.value(tx1)?;
            let px2 = ca.value(tx2)?;
            self.my_seq_of_common_prts[i].set_bounding_points(px1, px2);
            if self.my_seq_of_common_prts[i].shape_type() == ShapeEnum::Vertex {
                continue;
            }
            let mut cp = self.my_seq_of_common_prts[i].clone_full();
            self.make_type(&mut cp, ctx)?;
            self.my_seq_of_common_prts[i] = cp;
        }

        let st = sa.get_type()?;
        if ct == CurveType::Line && st == SurfaceType::Cylinder {
            for i in 0..nb {
                let t = self.my_seq_of_common_prts[i].shape_type();
                let cp = self.my_seq_of_common_prts[i].clone_full();
                if t == ShapeEnum::Edge {
                    if let Some(tx) = self.check_touch(&cp, ctx)? {
                        self.my_seq_of_common_prts[i].set_type(ShapeEnum::Vertex);
                        self.my_seq_of_common_prts[i].set_vertex_parameter1(tx);
                    }
                } else if t == ShapeEnum::Vertex {
                    if let Some(tx) = self.check_touch_vertex(&cp, ctx)? {
                        self.my_seq_of_common_prts[i].set_vertex_parameter1(tx);
                    }
                }
            }
        }

        if ct == CurveType::Circle && st == SurfaceType::Plane {
            let is_coplanar = is_coplanar(&ca, &sa)?;
            let is_radius = is_radius(&ca, &sa, self.my_criteria)?;
            if !is_coplanar && !is_radius {
                for i in 0..nb {
                    let t = self.my_seq_of_common_prts[i].shape_type();
                    let cp = self.my_seq_of_common_prts[i].clone_full();
                    if t == ShapeEnum::Edge {
                        if let Some(tx) = self.check_touch(&cp, ctx)? {
                            self.my_seq_of_common_prts[i].set_type(ShapeEnum::Vertex);
                            self.my_seq_of_common_prts[i].set_vertex_parameter1(tx);
                        }
                    } else if t == ShapeEnum::Vertex {
                        if let Some(tx) = self.check_touch_vertex(&cp, ctx)? {
                            self.my_seq_of_common_prts[i].set_vertex_parameter1(tx);
                        }
                    }
                }
            }
        }

        self.my_is_done = true;
        Ok(())
    }

    fn make_type(&mut self, cp: &mut CommonPrt, ctx: &mut Context) -> Result<()> {
        if cp.all_null_flag() {
            cp.set_type(ShapeEnum::Edge);
            return Ok(());
        }
        let ca = CurveAdaptor::BRep(Box::new(self.my_c.as_ref().unwrap().clone()));
        let (af1, al1) = cp.range1_bounds();
        let pf = ca.value(af1)?;
        let pl = ca.value(al1)?;
        let df1 = pf.distance(&pl);
        let res = ca.resolution(self.my_criteria)?;
        let is_whole_range = (af1 - self.my_range.first()).abs() < res
            && (al1 - self.my_range.last()).abs() < res;
        if df1 > self.my_criteria * 2.0 && is_whole_range {
            cp.set_type(ShapeEnum::Edge);
        } else {
            if is_whole_range {
                let tm = (af1 + al1) * 0.5;
                if pf.distance(&ca.value(tm)?) > self.my_criteria * 2.0 {
                    cp.set_type(ShapeEnum::Edge);
                    return Ok(());
                }
            }
            let tm = match self.check_touch(cp, ctx)? {
                Some(t) => t,
                None => (af1 + al1) * 0.5,
            };
            cp.set_type(ShapeEnum::Vertex);
            cp.set_vertex_parameter1(tm);
            cp.set_range1_bounds(af1, al1);
        }
        Ok(())
    }

    fn check_touch(&mut self, cp: &CommonPrt, ctx: &mut Context) -> Result<Option<f64>> {
        let (atf, atl) = cp.range1_bounds();
        let ca = CurveAdaptor::BRep(Box::new(self.my_c.as_ref().unwrap().clone()));
        let sa = self.my_s.as_ref().unwrap().to_surface();
        let acr = ca.resolution(self.my_criteria)?;
        if (atf - self.my_range.first()).abs() < acr && (atl - self.my_range.last()).abs() < acr {
            return Ok(None);
        }
        let tol = precision::p_confusion();
        let (c_opt, _, _) = bt::curve_transformed(self.my_edge.as_ref().unwrap())?;
        let Some(curve) = c_opt else {
            return Ok(None);
        };
        let (u1f, u1l, v1f, v1l) = (
            sa.first_u_parameter(),
            sa.last_u_parameter(),
            sa.first_v_parameter(),
            sa.last_v_parameter(),
        );
        let surf_h = bt::surface_transformed(self.my_face.as_ref().unwrap())?
            .ok_or(crate::error::Error::NoSuchObject("EdgeFace::CheckTouch: null surface"))?;
        let (curve_use, surf_use) = shift_curve_surface_if_far(&curve, &surf_h, 0.5 * (atf + atl));
        let c_tr: occt_geom::HCurve = std::sync::Arc::new(occt_geom::Curve::Trimmed(
            occt_geom::TrimmedCurve::new(curve_use, atf, atl, true, true)?,
        ));
        let the_curve = GeomAdaptorCurve::new(&c_tr)?;
        let the_surf = SurfaceAdaptor::Geom(occt_geom::GeomAdaptorSurface::with_bounds(
            &surf_use, u1f, u1l, v1f, v1l, 0.0, 0.0,
        )?);
        let ext = ExtCS::with_ranges(&the_curve, &the_surf, atf, atl, u1f, u1l, v1f, v1l, tol, tol)?;

        let mut dist2 = 1.0e100_f64;
        let mut tx = 0.0_f64;
        if ext.is_done() {
            if ext.is_parallel()? {
                return Ok(None);
            }
            let nb_ext = ext.nb_ext()?;
            if nb_ext > 0 {
                let mut min_d2 = dist2;
                let mut i_lower = 1;
                for i in 1..=nb_ext {
                    let d = ext.square_distance(i)?;
                    if d < min_d2 {
                        min_d2 = d;
                        i_lower = i;
                    }
                }
                dist2 = ext.square_distance(i_lower)?;
                let (pon_c, _) = ext.points(i_lower)?;
                tx = pon_c.parameter();
            } else {
                let exact = HInter::perform(&the_curve, &the_surf)?;
                if exact.is_done() {
                    for pt in &exact.points {
                        if pt.w >= atf && pt.w <= atl {
                            dist2 = 0.0;
                            tx = pt.w;
                        }
                    }
                }
            }
        }

        let bd1 = self.distance_function(atf, ctx)? + self.my_criteria;
        if bd1 * bd1 < dist2 {
            dist2 = bd1 * bd1;
            tx = atf;
        }
        let bd2 = self.distance_function(atl, ctx)? + self.my_criteria;
        if bd2 * bd2 < dist2 {
            dist2 = bd2 * bd2;
            tx = atl;
        }
        let mid = (atf + atl) * 0.5;
        let bdm = self.distance_function(mid, ctx)? + self.my_criteria;
        if bdm * bdm < dist2 {
            dist2 = bdm * bdm;
            tx = mid;
        }

        if dist2 > self.my_criteria * self.my_criteria {
            return Ok(None);
        }
        if (tx - atf).abs() < precision::p_confusion()
            || (tx - atl).abs() < precision::p_confusion()
            || (tx > atf && tx < atl)
        {
            return Ok(Some(tx));
        }
        Ok(None)
    }

    fn check_touch_vertex(&mut self, cp: &CommonPrt, ctx: &mut Context) -> Result<Option<f64>> {
        let (atf, atl) = cp.range1_bounds();
        let ca = CurveAdaptor::BRep(Box::new(self.my_c.as_ref().unwrap().clone()));
        let ct = ca.get_type();
        let eps_t = if ct == CurveType::Line { 9.0e-5 } else { 8.0e-5 };
        let atm = 0.5 * (atf + atl);
        let d_mid = self.distance_function(atm, ctx)?;
        let _d_mid2 = d_mid * d_mid;
        let tol = precision::p_confusion();
        let (c_opt, _, _) = bt::curve_transformed(self.my_edge.as_ref().unwrap())?;
        let Some(curve) = c_opt else {
            return Ok(None);
        };
        let surf_h = bt::surface_transformed(self.my_face.as_ref().unwrap())?
            .ok_or(crate::error::Error::NoSuchObject("EdgeFace::CheckTouchVertex: null surface"))?;
        let (u1f, u1l, v1f, v1l) = occt_geom::GeomSurface::bounds(surf_h.as_ref());
        let (curve_use, surf_use) = shift_curve_surface_if_far(&curve, &surf_h, atm);
        let c_tr: occt_geom::HCurve = std::sync::Arc::new(occt_geom::Curve::Trimmed(
            occt_geom::TrimmedCurve::new(curve_use, atf, atl, true, true)?,
        ));
        let the_curve = GeomAdaptorCurve::new(&c_tr)?;
        let the_surf = SurfaceAdaptor::Geom(occt_geom::GeomAdaptorSurface::with_bounds(
            &surf_use, u1f, u1l, v1f, v1l, 0.0, 0.0,
        )?);
        let ext = ExtCS::with_ranges(&the_curve, &the_surf, atf, atl, u1f, u1l, v1f, v1l, tol, tol)?;
        if !ext.is_done() || ext.is_parallel()? {
            return Ok(None);
        }
        let nb_ext = ext.nb_ext()?;
        if nb_ext == 0 {
            return Ok(None);
        }
        let mut i_lower = 1;
        let mut min_d2 = 1.0e100;
        let mut last_d2 = 0.0;
        for i in 1..=nb_ext {
            last_d2 = ext.square_distance(i)?;
            if last_d2 < min_d2 {
                min_d2 = last_d2;
                i_lower = i;
            }
        }
        let dist2_new = ext.square_distance(i_lower)?;
        if dist2_new > last_d2 {
            return Ok(Some(atm));
        }
        if dist2_new > self.my_criteria * self.my_criteria {
            return Ok(None);
        }
        let (pon_c, _) = ext.points(i_lower)?;
        let tx = pon_c.parameter();
        if (tx - atf).abs() < eps_t || (tx - atl).abs() < eps_t {
            return Ok(None);
        }
        if tx > atf && tx < atl {
            return Ok(Some(tx));
        }
        Ok(None)
    }
}

fn shift_curve_surface_if_far(
    curve: &occt_geom::HCurve,
    surf: &occt_geom::HSurface,
    t_mid: f64,
) -> (occt_geom::HCurve, occt_geom::HSurface) {
    if let Ok(pm) = occt_geom::GeomCurve::d0(curve.as_ref(), t_mid) {
        if pm.x().is_finite()
            && pm.y().is_finite()
            && pm.z().is_finite()
            && pm.x().abs().max(pm.y().abs()).max(pm.z().abs()) > 1.0e3
        {
            let mut tr = occt_gp::Trsf::new();
            tr.set_translation(&occt_gp::Vec3::new(-pm.x(), -pm.y(), -pm.z()));
            if let (Ok(sc), Ok(ss)) = (curve.transformed(&tr), surf.transformed(&tr)) {
                return (std::sync::Arc::new(sc), std::sync::Arc::new(ss));
            }
        }
    }
    (curve.clone(), surf.clone())
}

fn is_coplanar(curve: &CurveAdaptor, surface: &SurfaceAdaptor) -> Result<bool> {
    if curve.get_type() == CurveType::Circle && surface.get_type()? == SurfaceType::Plane {
        let circ = curve.circle()?;
        let pln = surface.plane()?;
        Ok(Tools::is_dirs_coinside(circ.axis().direction(), pln.axis().direction()))
    } else {
        Ok(false)
    }
}

fn is_radius(curve: &CurveAdaptor, surface: &SurfaceAdaptor, criteria: f64) -> Result<bool> {
    if curve.get_type() == CurveType::Circle && surface.get_type()? == SurfaceType::Plane {
        let circ = curve.circle()?;
        let pln = surface.plane()?;
        let d = pln.distance(circ.location());
        Ok((d - circ.radius()).abs() < criteria)
    } else {
        Ok(false)
    }
}

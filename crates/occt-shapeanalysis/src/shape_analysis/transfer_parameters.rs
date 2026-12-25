//! Port of `ShapeAnalysis_TransferParameters.{hxx,cxx}` and
//! `ShapeAnalysis_TransferParametersProj.{hxx,cxx}`.

use std::sync::Arc;

use occt_brepadaptor::{CurveAdaptor, CurveOnSurface};
use occt_geom::geom2d::{Curve2d, GeomCurve2d, HCurve2d};
use occt_geom::Geom2dAdaptorCurve;
use occt_geom::{GeomAdaptorCurve, GeomAdaptorSurface, GeomCurve, GeomSurface, HCurve};
use occt_gp::{Pnt, precision};
use occt_topo::brep::tool as bt;
use occt_topo::brep::PointRepresentation;
use occt_topo::topods::{Edge, Face, Vertex};
use occt_topo::{Builder, Location, Orientation};

use crate::shape_analysis::curve::{AdaptorCurveTool, ShapeAnalysisCurve};
use crate::shape_analysis::edge::ShapeAnalysisEdge;
use crate::shape_analysis::surface::ShapeAnalysisSurface;
use crate::shape_build::ShapeBuildEdge;

/// `ShapeAnalysis_TransferParameters`: linear parameter transfer between 3D curve and pcurve.
#[derive(Clone, Debug)]
pub struct TransferParameters {
    pub scale: f64,
    pub shift: f64,
    pub edge: Edge,
    pub face: Face,
    pub first: f64,
    pub last: f64,
    pub first2d: f64,
    pub last2d: f64,
    pub max_tolerance: f64,
}

impl Default for TransferParameters {
    fn default() -> Self {
        Self::new()
    }
}

impl TransferParameters {
    pub fn new() -> Self {
        Self {
            scale: 1.0,
            shift: 0.0,
            edge: Edge::default(),
            face: Face::default(),
            first: 0.0,
            last: 0.0,
            first2d: 0.0,
            last2d: 0.0,
            max_tolerance: 0.0,
        }
    }

    pub fn from_edge_face(edge: &Edge, face: &Face) -> Self {
        let mut tp = Self::new();
        tp.init(edge, face);
        tp
    }

    pub fn init(&mut self, edge: &Edge, face: &Face) {
        self.scale = 1.0;
        self.shift = 0.0;
        self.edge = edge.clone();
        self.face = face.clone();
        let sae = ShapeAnalysisEdge::new();
        let (curve3d, f, l) = sae.curve3d(edge, false);
        self.first = f;
        self.last = l;
        let mut f2d = 0.0;
        let mut l2d = 0.0;
        let mut curve2d = None;
        if !face.as_shape().is_null() {
            let (c2, a, b) = sae.pcurve_face(edge, face, false);
            curve2d = c2;
            f2d = a;
            l2d = b;
        }
        self.first2d = f2d;
        self.last2d = l2d;
        if curve3d.is_none() || curve2d.is_none() {
            return;
        }
        let ln2d = l2d - f2d;
        let ln3d = l - f;
        self.scale = if ln3d <= occt_gp::gp::resolution() { 1.0 } else { ln2d / ln3d };
        self.shift = f2d - f * self.scale;
    }

    pub fn set_max_tolerance(&mut self, maxtol: f64) {
        self.max_tolerance = maxtol;
    }

    pub fn perform(&self, param: f64, to_2d: bool) -> f64 {
        if to_2d {
            self.shift + param * self.scale
        } else {
            -self.shift / self.scale + param * 1.0 / self.scale
        }
    }

    pub fn perform_seq(&self, params: &[f64], to_2d: bool) -> Vec<f64> {
        params.iter().map(|&p| self.perform(p, to_2d)).collect()
    }

    pub fn transfer_range(&self, new_edge: &Edge, prev_par: f64, curr_par: f64, is_2d: bool) {
        let sbe = ShapeBuildEdge;
        if is_2d {
            let span2d = self.last2d - self.first2d;
            let (tmp1, tmp2) = if prev_par > curr_par {
                (curr_par, prev_par)
            } else {
                (prev_par, curr_par)
            };
            let alpha = (tmp1 - self.first2d) / span2d;
            let beta = (tmp2 - self.first2d) / span2d;
            sbe.copy_ranges(new_edge, &self.edge, alpha, beta);
        } else {
            let alpha = (prev_par - self.first) / (self.last - self.first);
            let beta = (curr_par - self.first) / (self.last - self.first);
            sbe.copy_ranges(new_edge, &self.edge, alpha, beta);
        }
    }

    pub fn is_same_range(&self) -> bool {
        self.shift == 0.0 && self.scale == 1.0
    }
}

fn correct_parameter(crv: &HCurve2d, param: f64) -> f64 {
    match crv.as_ref() {
        Curve2d::Trimmed(t) => correct_parameter(t.basis_curve(), param),
        Curve2d::Offset(o) => correct_parameter(o.basis_curve(), param),
        Curve2d::BSpline(bs) => {
            for j in bs.first_u_knot_index()..=bs.last_u_knot_index() {
                if let Ok(valknot) = bs.knot(j) {
                    if (valknot - param).abs() < precision::p_confusion() {
                        return valknot;
                    }
                }
            }
            param
        }
        _ => param,
    }
}

/// `ShapeAnalysis_TransferParametersProj`: transfers parameters between 3D curve and pcurve
/// by projection when the edge is not `SameParameter` (or when `force_proj` is enabled).
pub struct TransferParametersProj {
    base: TransferParameters,
    curve: Option<HCurve>,
    curve2d: Option<HCurve2d>,
    ac3d: Option<CurveOnSurface>,
    precision: f64,
    location: Location,
    force_proj: bool,
    init_ok: bool,
}

impl Default for TransferParametersProj {
    fn default() -> Self {
        Self::new()
    }
}

impl TransferParametersProj {
    pub fn new() -> Self {
        let mut base = TransferParameters::new();
        base.max_tolerance = 1.0;
        Self {
            base,
            curve: None,
            curve2d: None,
            ac3d: None,
            precision: 0.0,
            location: Location::default(),
            force_proj: false,
            init_ok: false,
        }
    }

    pub fn from_edge_face(edge: &Edge, face: &Face) -> Self {
        let mut tp = Self::new();
        tp.init(edge, face);
        tp
    }

    pub fn init(&mut self, edge: &Edge, face: &Face) {
        self.init_ok = false;
        self.base.init(edge, face);
        self.base.edge = edge.clone();
        self.precision = bt::tolerance_edge(edge);

        let (c3d, f, l) = match bt::curve_transformed(edge) {
            Ok((c, f, l)) => (c, f, l),
            Err(_) => (None, 0.0, 0.0),
        };
        self.curve = c3d;
        self.base.first = f;
        self.base.last = l;
        if self.curve.is_none() {
            self.base.first = 0.0;
            self.base.last = 1.0;
            return;
        }
        if face.as_shape().is_null() {
            return;
        }
        let sae = ShapeAnalysisEdge::new();
        let (c2d_opt, f2d, l2d) = sae.pcurve_face(edge, face, false);
        if let Some(c2d) = c2d_opt {
            self.curve2d = Some(c2d.clone());
            let (surf_opt, loc) = bt::surface(face);
            self.location = loc;
            if let Some(surf) = surf_opt {
                if let (Ok(ac2d), Ok(ads)) = (
                    Geom2dAdaptorCurve::with_bounds(&c2d, f2d, l2d),
                    GeomAdaptorSurface::new(&surf),
                ) {
                    if let Ok(cos) = CurveOnSurface::new(
                        occt_brepadaptor::Curve2dAdaptor::Geom(ac2d),
                        occt_brepadaptor::SurfaceAdaptor::Geom(ads),
                    ) {
                        self.ac3d = Some(cos);
                        self.init_ok = true;
                    }
                }
            }
        }
    }

    pub fn set_max_tolerance(&mut self, maxtol: f64) {
        self.base.set_max_tolerance(maxtol);
    }

    pub fn force_projection(&self) -> bool {
        self.force_proj
    }

    pub fn set_force_projection(&mut self, force: bool) {
        self.force_proj = force;
    }

    fn use_linear(&self) -> bool {
        !self.init_ok
            || (!self.force_proj
                && self.precision < self.base.max_tolerance
                && bt::same_parameter(&self.base.edge))
    }

    pub fn is_same_range(&self) -> bool {
        if self.use_linear() {
            self.base.is_same_range()
        } else {
            false
        }
    }

    pub fn perform_seq(&self, knots: &[f64], to_2d: bool) -> Vec<f64> {
        if self.use_linear() {
            return self.base.perform_seq(knots, to_2d);
        }
        let ac3d = self.ac3d.as_ref().unwrap();
        let curve = self.curve.as_ref().unwrap();
        let preci = 2.0 * precision::p_confusion();
        let first = if to_2d { ac3d.first_parameter() } else { self.base.first };
        let last = if to_2d { ac3d.last_parameter() } else { self.base.last };
        let mut max_par = first;
        let last_par = last;
        let mut prev_par = max_par;
        let mut res = Vec::with_capacity(knots.len());

        for &k in knots {
            let par = self.perform_segment(k, to_2d, prev_par, last_par);
            prev_par = par;
            if prev_par > last_par {
                prev_par -= preci;
            }
            res.push(par);
            if par > max_par {
                max_par = par;
            }
        }

        if curve.is_closed() {
            let len = res.len();
            for j in (0..len).rev() {
                if res[j] < max_par {
                    let base_last = if to_2d { ac3d.last_parameter() } else { curve.last_parameter() };
                    res[j] = base_last - (len - 1 - j) as f64 * preci;
                } else {
                    break;
                }
            }
        }

        for r in &mut res {
            if *r < first {
                *r = first;
            }
            if *r > last {
                *r = last;
            }
        }
        res
    }

    pub fn perform(&self, knot: f64, to_2d: bool) -> f64 {
        if self.use_linear() {
            return self.base.perform(knot, to_2d);
        }
        let ac3d = self.ac3d.as_ref().unwrap();
        let (first, last) = if to_2d {
            (ac3d.first_parameter(), ac3d.last_parameter())
        } else {
            (self.base.first, self.base.last)
        };
        let mut res = self.perform_segment(knot, to_2d, first, last);
        if res < first {
            res = first;
        }
        if res > last {
            res = last;
        }
        res
    }

    fn perform_segment(&self, param: f64, to_2d: bool, first: f64, last: f64) -> f64 {
        let lin_par = self.base.perform(param, to_2d);
        if self.use_linear() {
            return lin_par;
        }
        let sac = ShapeAnalysisCurve::new();
        let ac3d = self.ac3d.as_ref().unwrap();
        let curve = self.curve.as_ref().unwrap();
        let (proj_dev, lin_dev, mut ppar) = if to_2d {
            let p1 = curve
                .value(param)
                .unwrap_or(Pnt::new(0.0, 0.0, 0.0))
                .transformed(self.location.inverted().transformation());
            let c2d = self.curve2d.as_ref().unwrap().clone();
            let ac2d = Geom2dAdaptorCurve::with_bounds(&c2d, first, last).unwrap();
            let ads = match ac3d.get_surface() {
                Some(occt_brepadaptor::SurfaceAdaptor::Geom(g)) => g.clone(),
                _ => return lin_par,
            };
            let Ok(ad1) = CurveOnSurface::new(
                occt_brepadaptor::Curve2dAdaptor::Geom(ac2d),
                occt_brepadaptor::SurfaceAdaptor::Geom(ads),
            ) else {
                return lin_par;
            };
            let tool = AdaptorCurveTool::new(CurveAdaptor::OnSurface(Box::new(ad1.clone())));
            let (pd, _, pp) = sac.project_adaptor(&tool, &p1, self.precision, true);
            let ld = p1.distance(&ad1.d0(lin_par).unwrap_or(Pnt::new(0.0, 0.0, 0.0)));
            (pd, ld, pp)
        } else {
            let p1 = ac3d
                .d0(param)
                .unwrap_or(Pnt::new(0.0, 0.0, 0.0))
                .transformed(self.location.transformation());
            let (pd, _, pp) = sac.project_range(curve, &p1, self.precision, first, last, false);
            let ld = p1.distance(&curve.value(lin_par).unwrap_or(Pnt::new(0.0, 0.0, 0.0)));
            (pd, ld, pp)
        };
        if lin_dev <= proj_dev || (lin_dev < self.precision && lin_dev <= 2.0 * proj_dev) {
            ppar = lin_par;
        }
        ppar
    }

    pub fn transfer_range(&self, new_edge: &Edge, prev_par: f64, curr_par: f64, is_2d: bool) {
        if self.use_linear() {
            self.base.transfer_range(new_edge, prev_par, curr_par, is_2d);
            return;
        }
        let b = Builder;
        let mut samerange = true;
        ShapeBuildEdge.copy_ranges(new_edge, &self.base.edge, 0.0, 1.0);
        let preci = precision::p_confusion();
        let (first_par, last_par) = if prev_par < curr_par {
            (prev_par, curr_par)
        } else {
            (curr_par, prev_par)
        };
        let ac3d = self.ac3d.as_ref().unwrap();
        let curve = self.curve.as_ref().unwrap();
        let mut alpha = 0.0;
        let mut beta = 1.0;

        let (p1, p2) = if is_2d {
            let p1 = ac3d.d0(first_par).unwrap_or(Pnt::new(0.0, 0.0, 0.0)).transformed(self.location.transformation());
            if precision::is_infinite(p1.x()) || precision::is_infinite(p1.y()) || precision::is_infinite(p1.z()) {
                let _ = b.same_range(new_edge, false);
                return;
            }
            let p2 = ac3d.d0(last_par).unwrap_or(Pnt::new(0.0, 0.0, 0.0)).transformed(self.location.transformation());
            if precision::is_infinite(p2.x()) || precision::is_infinite(p2.y()) || precision::is_infinite(p2.z()) {
                let _ = b.same_range(new_edge, false);
                return;
            }
            let fact = ac3d.last_parameter() - ac3d.first_parameter();
            if fact > occt_bspl::epsilon(ac3d.last_parameter()) {
                alpha = (first_par - ac3d.first_parameter()) / fact;
                beta = (last_par - ac3d.first_parameter()) / fact;
            }
            (p1, p2)
        } else {
            let p1 = curve.value(first_par).unwrap_or(Pnt::new(0.0, 0.0, 0.0));
            if precision::is_infinite(p1.x()) || precision::is_infinite(p1.y()) || precision::is_infinite(p1.z()) {
                let _ = b.same_range(new_edge, false);
                return;
            }
            let p2 = curve.value(last_par).unwrap_or(Pnt::new(0.0, 0.0, 0.0));
            if precision::is_infinite(p2.x()) || precision::is_infinite(p2.y()) || precision::is_infinite(p2.z()) {
                let _ = b.same_range(new_edge, false);
                return;
            }
            let fact = self.base.last - self.base.first;
            if fact > occt_bspl::epsilon(self.base.last) {
                alpha = (first_par - self.base.first) / fact;
                beta = (last_par - self.base.first) / fact;
            }
            (p1, p2)
        };

        let use_linear_first = alpha < preci;
        let use_linear_last = 1.0 - beta < preci;
        let edge_loc = self.base.edge.as_shape().location().clone();
        let sac = ShapeAnalysisCurve::new();

        let Some(ts) = new_edge.tshape() else { return };
        let Some(mut te) = ts.edge_data_mut() else { return };
        for cr in te.curves.iter_mut() {
            if !cr.is_gcurve() {
                continue;
            }
            let loc = edge_loc.multiplied(cr.location()).inverted();
            if cr.is_curve3d() {
                let (mut ppar1, mut ppar2) = if !is_2d {
                    (first_par, last_par)
                } else {
                    let Some(c3d) = cr.curve3d() else { continue };
                    let (first, last) = cr.range();
                    let len = last - first;
                    let ploc1 = p1.transformed(loc.transformation());
                    let ploc2 = p2.transformed(loc.transformation());
                    let Ok(gac) = GeomAdaptorCurve::with_bounds(c3d, first, last) else { continue };
                    let lin_first = first + alpha * len;
                    let lin_last = first + beta * len;
                    let (dist1, _, mut pp1) = sac.next_project_adaptor(lin_first, &gac, &ploc1, self.precision);
                    let (dist2, _, mut pp2) = sac.next_project_adaptor(lin_last, &gac, &ploc2, self.precision);
                    let use_linear = (pp1 - pp2).abs() < preci;
                    let d01 = c3d.value(lin_first).map(|p| p.distance(&ploc1)).unwrap_or(precision::infinite());
                    let d02 = c3d.value(lin_last).map(|p| p.distance(&ploc2)).unwrap_or(precision::infinite());
                    if use_linear_first || use_linear || d01 <= dist1 || (d01 < self.precision && d01 <= 2.0 * dist1) {
                        pp1 = lin_first;
                    }
                    if use_linear_last || use_linear || d02 <= dist2 || (d02 < self.precision && d02 <= 2.0 * dist2) {
                        pp2 = lin_last;
                    }
                    (pp1, pp2)
                };
                if ppar1 > ppar2 {
                    std::mem::swap(&mut ppar1, &mut ppar2);
                }
                if ppar2 - ppar1 < preci {
                    let (cf, cl) = cr.range();
                    if ppar1 - cf < preci {
                        ppar2 += 2.0 * preci;
                    } else if cl - ppar2 < preci {
                        ppar1 -= 2.0 * preci;
                    } else {
                        ppar1 -= preci;
                        ppar2 += preci;
                    }
                }
                cr.set_range(ppar1, ppar2);
                if ppar1 != first_par || ppar2 != last_par {
                    samerange = false;
                }
            } else if cr.is_curve_on_surface() {
                let mut local_linear_first = use_linear_first;
                let mut local_linear_last = use_linear_last;
                let Some(c2d) = cr.pcurve().cloned() else { continue };
                let Some(surf) = cr.surface().cloned() else { continue };
                let (first, last) = cr.range();
                let len = last - first;
                let (Ok(ac2d), Ok(ads)) = (
                    Geom2dAdaptorCurve::with_bounds(&c2d, first, last),
                    GeomAdaptorSurface::new(&surf),
                ) else {
                    continue;
                };
                let Ok(ad1) = CurveOnSurface::new(
                    occt_brepadaptor::Curve2dAdaptor::Geom(ac2d),
                    occt_brepadaptor::SurfaceAdaptor::Geom(ads),
                ) else {
                    continue;
                };
                let tool = AdaptorCurveTool::new(CurveAdaptor::OnSurface(Box::new(ad1.clone())));
                let ploc1 = p1.transformed(loc.transformation());
                let ploc2 = p2.transformed(loc.transformation());
                let lin_first = first + alpha * len;
                let lin_last = first + beta * len;
                let (dist1, _, mut ppar1) = sac.next_project_adaptor(lin_first, &tool, &ploc1, self.precision);
                let (dist2, _, mut ppar2) = sac.next_project_adaptor(lin_last, &tool, &ploc2, self.precision);
                let is_first_on_end = (ppar1 - first) / len < precision::p_confusion();
                let is_last_on_end = (last - ppar2) / len < precision::p_confusion();
                let use_linear = (ppar1 - ppar2).abs() < precision::p_confusion();
                if is_first_on_end && !local_linear_first {
                    local_linear_first = true;
                }
                if is_last_on_end && !local_linear_last {
                    local_linear_last = true;
                }
                let d01 = ad1.d0(lin_first).map(|p| p.distance(&ploc1)).unwrap_or(precision::infinite());
                let d02 = ad1.d0(lin_last).map(|p| p.distance(&ploc2)).unwrap_or(precision::infinite());
                if local_linear_first || use_linear || d01 <= dist1 || (d01 < self.precision && d01 <= 2.0 * dist1) {
                    ppar1 = lin_first;
                }
                if local_linear_last || use_linear || d02 <= dist2 || (d02 < self.precision && d02 <= 2.0 * dist2) {
                    ppar2 = lin_last;
                }
                if ppar1 > ppar2 {
                    std::mem::swap(&mut ppar1, &mut ppar2);
                }
                ppar1 = correct_parameter(&c2d, ppar1);
                ppar2 = correct_parameter(&c2d, ppar2);
                if ppar2 - ppar1 < preci {
                    if ppar1 - first < preci {
                        ppar2 += 2.0 * preci;
                    } else if last - ppar2 < preci {
                        ppar1 -= 2.0 * preci;
                    } else {
                        ppar1 -= preci;
                        ppar2 += preci;
                    }
                }
                cr.set_range(ppar1, ppar2);
                if ppar1 != first_par || ppar2 != last_par {
                    samerange = false;
                }
            }
        }
        drop(te);
        let _ = b.same_range(new_edge, samerange);
    }

    pub fn copy_nm_vertex_edge(the_v: &Vertex, toedge: &Edge, fromedge: &Edge) -> Vertex {
        let ori = the_v.as_shape().orientation();
        if ori != Orientation::Internal && ori != Orientation::External {
            return Vertex::default();
        }
        let (c1, from_loc_raw, f1, l1) = bt::curve(fromedge);
        let from_loc = from_loc_raw.predivided(the_v.as_shape().location());
        let (c2, f2, l2) = bt::curve_transformed(toedge).unwrap_or((None, 0.0, 0.0));

        let anew_v = the_v.as_shape().empty_copied().clone().try_into().ok().unwrap();
        let apv = bt::pnt(&anew_v);
        let old_pts = the_v
            .tshape()
            .and_then(|t| t.vertex_data())
            .map(|tv| tv.points.clone())
            .unwrap_or_default();
        let from_curves = fromedge
            .tshape()
            .and_then(|t| t.edge_data())
            .map(|te| te.curves.clone())
            .unwrap_or_default();

        let mut new_pts = Vec::new();
        let mut old_par = precision::REAL_LAST;
        let mut has_repr = false;
        for pr in &old_pts {
            if pr.is_point_on_curve(c1.as_ref(), &from_loc) {
                old_par = pr.parameter();
                has_repr = true;
                continue;
            }
            if matches!(pr, PointRepresentation::OnSurface { .. }) {
                new_pts.push(pr.clone());
                continue;
            }
            if matches!(pr, PointRepresentation::OnCurveOnSurface { .. }) {
                let mut found = false;
                for fcr in &from_curves {
                    if !fcr.is_gcurve() || !fcr.is_curve_on_surface() {
                        continue;
                    }
                    let al = fcr.location().predivided(the_v.as_shape().location());
                    if pr.is_point_on_curve_on_surface(fcr.pcurve(), fcr.surface(), &al) {
                        found = true;
                        if !has_repr {
                            old_par = pr.parameter();
                        }
                        break;
                    }
                }
                if found {
                    continue;
                }
            }
            new_pts.push(pr.clone());
        }
        if let Some(ts) = anew_v.tshape() {
            if let Some(mut tv) = ts.vertex_data_mut() {
                tv.points = new_pts;
            }
        }

        let mut apar = old_par;
        let mut atol = bt::tolerance_vertex(the_v);
        if !has_repr || (f1 - f2).abs() > precision::p_confusion() || (l1 - l2).abs() > precision::p_confusion() {
            if let Some(c2_ref) = &c2 {
                let (adist, _, pp) = ShapeAnalysisCurve::new().project(c2_ref, &apv, precision::confusion(), true);
                apar = pp;
                if atol < adist {
                    atol = adist;
                }
            }
        }
        let b = Builder;
        let _ = b.update_vertex_on_edge(&anew_v, apar, toedge, atol);

        let mut need_update = false;
        let apv_new = bt::pnt(&anew_v);
        let to_loc = toedge.as_shape().location().clone();
        if let Some(te) = toedge.tshape().and_then(|t| t.edge_data()) {
            for tcr in &te.curves {
                if !tcr.is_gcurve() || !tcr.is_curve_on_surface() {
                    continue;
                }
                let al = to_loc.multiplied(tcr.location()).predivided(the_v.as_shape().location());
                if let (Some(surf), Some(pc)) = (tcr.surface(), tcr.pcurve()) {
                    if let Ok(p2d) = pc.value(apar) {
                        if let Ok(mut p3d) = surf.value(p2d.x(), p2d.y()) {
                            p3d.transform(al.transformation());
                            let adist = apv_new.distance(&p3d);
                            if adist > atol {
                                atol = adist;
                                need_update = true;
                            }
                        }
                    }
                }
            }
        }
        if need_update {
            let _ = b.update_vertex_tol(&anew_v, atol);
        }
        anew_v
    }

    pub fn copy_nm_vertex_face(the_v: &Vertex, to_face: &Face, from_face: &Face) -> Vertex {
        let ori = the_v.as_shape().orientation();
        if ori != Orientation::Internal && ori != Orientation::External {
            return Vertex::default();
        }
        let (from_surf, from_loc_raw) = bt::surface(from_face);
        let (to_surf, to_loc) = bt::surface(to_face);
        let from_loc = from_loc_raw.predivided(the_v.as_shape().location());

        let anew_v = the_v.as_shape().empty_copied().clone().try_into().ok().unwrap();
        let apv = bt::pnt(&anew_v);
        let old_pts = the_v
            .tshape()
            .and_then(|t| t.vertex_data())
            .map(|tv| tv.points.clone())
            .unwrap_or_default();

        let mut new_pts = Vec::new();
        let mut has_repr = false;
        let mut apar1 = 0.0;
        let mut apar2 = 0.0;
        for pr in &old_pts {
            if let PointRepresentation::OnSurface { parameter, parameter2, .. } = pr {
                if pr.is_point_on_surface(from_surf.as_ref(), &from_loc) {
                    apar1 = *parameter;
                    apar2 = *parameter2;
                    has_repr = true;
                } else {
                    new_pts.push(pr.clone());
                }
            } else {
                new_pts.push(pr.clone());
            }
        }
        if let Some(ts) = anew_v.tshape() {
            if let Some(mut tv) = ts.vertex_data_mut() {
                tv.points = new_pts;
            }
        }

        let same_surf = match (&from_surf, &to_surf) {
            (Some(a), Some(b)) => Arc::ptr_eq(a, b),
            (None, None) => true,
            _ => false,
        };
        let mut atol = bt::tolerance_vertex(&anew_v);
        if !has_repr || !same_surf || from_loc != to_loc {
            if let Ok(Some(s)) = bt::surface_transformed(to_face) {
                let mut sas = ShapeAnalysisSurface::new(s);
                let p2d = sas.value_of_uv(apv, precision::confusion());
                apar1 = p2d.x();
                apar2 = p2d.y();
                if atol < sas.gap() {
                    atol = sas.gap() + 0.1 * precision::confusion();
                }
            }
        }
        let _ = Builder.update_vertex_on_face(&anew_v, apar1, apar2, to_face, atol);
        anew_v
    }
}

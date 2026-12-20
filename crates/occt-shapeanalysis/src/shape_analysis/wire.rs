//! Port of `ShapeAnalysis_Wire.{hxx,lxx,cxx}`.

use std::ops::Sub;
use std::sync::Arc;

use occt_bnd::geom_bnd_lib2d;
use occt_bnd::BndBox2d;
use occt_brepadaptor::{CurveAdaptor, CurveOnSurface};
use occt_brepbuilder2::gcpnts::abscissa::AbscissaPoint;
use occt_geom::geom2d::GeomCurve2d;
use occt_geom::Geom2dAdaptorCurve;
use occt_geom::{GeomAdaptorCurve, GeomAdaptorSurface, GeomCurve, Plane, Surface};
use occt_gp::{Ax3, Pnt, Pnt2d, precision, Vec2d, XYZ};
use occt_gprop::{linear_properties, surface_properties};
use occt_int2d::ginter::GInter;
use occt_int2d::intres2d::{Domain, IntersectionPoint, Position};
use occt_topo::brep::tool as bt;
use occt_topo::topods::{Edge, Face, Shape, Wire};
use occt_topo::{Builder, Location, Orientation, ShapeEnum};

use crate::shape_analysis::curve::{AdaptorCurveTool, ShapeAnalysisCurve};
use crate::shape_analysis::edge::ShapeAnalysisEdge;
use crate::shape_analysis::surface::ShapeAnalysisSurface;
use crate::shape_analysis::transfer_parameters::TransferParametersProj;
use crate::shape_analysis::wire_order::WireOrder;
use crate::shape_analysis::{find_bounds, is_outer_bound};
use crate::shape_build::ShapeBuildEdge;
use crate::shape_extend::{decode_status, encode_status, Status, WireData};

/// `ShapeAnalysis_Wire`: comprehensive wire analysis (ordering, connectivity, small edges,
/// seams, degenerated edges, gaps, self-intersections, lacking edges, outer bound, tails).
pub struct ShapeAnalysisWire {
    wire: Option<WireData>,
    face: Face,
    surf: Option<ShapeAnalysisSurface>,
    precision: f64,
    min_3d: f64,
    min_2d: f64,
    max_3d: f64,
    max_2d: f64,
    pub status_order: i32,
    pub status_connected: i32,
    pub status_edge_curves: i32,
    pub status_degenerated: i32,
    pub status_closed: i32,
    pub status_lacking: i32,
    pub status_self_intersection: i32,
    pub status_small: i32,
    pub status_gaps_3d: i32,
    pub status_gaps_2d: i32,
    pub status_curve_gaps: i32,
    pub status_loop: i32,
    pub status: i32,
}

impl Default for ShapeAnalysisWire {
    fn default() -> Self {
        Self::new()
    }
}

fn get_point_on_edge(
    edge: &Edge,
    surf: &ShapeAnalysisSurface,
    crv2d: &Geom2dAdaptorCurve,
    param: f64,
) -> Pnt {
    if bt::same_parameter(edge) {
        let (cons, loc, _, _) = bt::curve(edge);
        if let Some(c) = cons {
            if let Ok(mut p) = c.value(param) {
                p.transform(loc.transformation());
                return p;
            }
        }
    }
    let p2d = crv2d.d0(param).unwrap_or(Pnt2d::new(0.0, 0.0));
    surf.value(p2d.x(), p2d.y())
}

fn project_inside(
    ad: &CurveOnSurface,
    pnt: &Pnt,
    preci: f64,
    adjust_to_ends: bool,
) -> (f64, Pnt, f64) {
    let sac = ShapeAnalysisCurve::new();
    let tool = AdaptorCurveTool::new(CurveAdaptor::OnSurface(Box::new(ad.clone())));
    let (dist, mut proj, mut param) = sac.project_adaptor(&tool, pnt, preci, adjust_to_ends);
    let u_first = ad.first_parameter();
    let u_last = ad.last_parameter();
    if param < u_first {
        param = u_first;
        proj = ad.d0(u_first).unwrap_or(Pnt::new(0.0, 0.0, 0.0));
        return (proj.distance(pnt), proj, param);
    }
    if param > u_last {
        param = u_last;
        proj = ad.d0(u_last).unwrap_or(Pnt::new(0.0, 0.0, 0.0));
        return (proj.distance(pnt), proj, param);
    }
    (dist, proj, param)
}

fn project_clamped(
    curve: &occt_geom::HCurve,
    first: f64,
    last: f64,
    point: &Pnt,
    precision: f64,
) -> (f64, f64, Pnt) {
    let sac = ShapeAnalysisCurve::new();
    let (dist, proj, param) = sac.project_range(curve, point, precision, first, last, true);
    if param >= first && param <= last {
        return (dist, param, proj);
    }
    let p0 = curve.value(first).unwrap_or(Pnt::new(0.0, 0.0, 0.0));
    let p1 = curve.value(last).unwrap_or(Pnt::new(0.0, 0.0, 0.0));
    let d0 = point.distance(&p0);
    let d1 = point.distance(&p1);
    if d0 <= d1 {
        (d0, first, p0)
    } else {
        (d1, last, p1)
    }
}



impl ShapeAnalysisWire {
    pub fn new() -> Self {
        Self {
            wire: None,
            face: Face::default(),
            surf: None,
            precision: precision::confusion(),
            min_3d: 0.0,
            min_2d: 0.0,
            max_3d: 0.0,
            max_2d: 0.0,
            status_order: 0,
            status_connected: 0,
            status_edge_curves: 0,
            status_degenerated: 0,
            status_closed: 0,
            status_lacking: 0,
            status_self_intersection: 0,
            status_small: 0,
            status_gaps_3d: 0,
            status_gaps_2d: 0,
            status_curve_gaps: 0,
            status_loop: 0,
            status: 0,
        }
    }

    pub fn from_wire_face(wire: &Wire, face: &Face, precision: f64) -> Self {
        let mut s = Self::new();
        s.init_wire(wire, face, precision);
        s
    }

    pub fn from_wire_data_face(wd: WireData, face: &Face, precision: f64) -> Self {
        let mut s = Self::new();
        s.init(wd, face, precision);
        s
    }

    pub fn init_wire(&mut self, wire: &Wire, face: &Face, precision: f64) {
        let (wd, _) = WireData::from_wire(wire, true, true);
        self.init(wd, face, precision);
    }

    pub fn init(&mut self, wd: WireData, face: &Face, precision: f64) {
        self.load(wd);
        self.set_face(face);
        self.set_precision(precision);
    }

    pub fn load_wire(&mut self, wire: &Wire) {
        self.clear_statuses();
        let (wd, _) = WireData::from_wire(wire, true, true);
        self.wire = Some(wd);
    }

    pub fn load(&mut self, wd: WireData) {
        self.clear_statuses();
        self.wire = Some(wd);
    }

    pub fn set_face(&mut self, face: &Face) {
        self.face = face.clone();
        if face.as_shape().is_null() {
            return;
        }
        if let Ok(Some(s)) = bt::surface_transformed(face) {
            self.surf = Some(ShapeAnalysisSurface::new(s));
        }
    }

    pub fn set_surface(&mut self, surface: occt_geom::HSurface, location: &Location) {
        let face = Builder.make_face_loc(Some(surface), location, precision::confusion());
        self.set_face(&face);
    }

    pub fn set_precision(&mut self, precision: f64) {
        self.precision = precision;
    }

    pub fn precision(&self) -> f64 {
        self.precision
    }

    pub fn clear_statuses(&mut self) {
        self.status_order = 0;
        self.status_connected = 0;
        self.status_edge_curves = 0;
        self.status_degenerated = 0;
        self.status_closed = 0;
        self.status_lacking = 0;
        self.status_self_intersection = 0;
        self.status_small = 0;
        self.status_gaps_3d = 0;
        self.status_gaps_2d = 0;
        self.status_curve_gaps = 0;
        self.status_loop = 0;
        self.status = 0;
        self.min_3d = 0.0;
        self.min_2d = 0.0;
        self.max_3d = 0.0;
        self.max_2d = 0.0;
    }

    pub fn is_loaded(&self) -> bool {
        self.wire.is_some()
    }

    pub fn is_ready(&self) -> bool {
        self.wire.is_some() && !self.face.as_shape().is_null() && self.surf.is_some()
    }

    pub fn nb_edges(&self) -> i32 {
        self.wire.as_ref().map_or(0, |w| w.nb_edges())
    }

    pub fn wire_data(&self) -> Option<&WireData> {
        self.wire.as_ref()
    }

    pub fn wire_data_mut(&mut self) -> Option<&mut WireData> {
        self.wire.as_mut()
    }

    pub fn face(&self) -> &Face {
        &self.face
    }

    pub fn min_distance_3d(&self) -> f64 {
        self.min_3d
    }

    pub fn min_distance_2d(&self) -> f64 {
        self.min_2d
    }

    pub fn max_distance_3d(&self) -> f64 {
        self.max_3d
    }

    pub fn max_distance_2d(&self) -> f64 {
        self.max_2d
    }

    pub fn last_check_status(&self, s: Status) -> bool {
        decode_status(self.status, s)
    }

    pub fn perform(&mut self) -> bool {
        let mut result = false;
        result |= self.check_order(true, true);
        result |= self.check_small(self.precision);
        result |= self.check_connected(self.precision);
        result |= self.check_edge_curves();
        result |= self.check_degenerated();
        result |= self.check_self_intersection();
        result |= self.check_lacking();
        result |= self.check_closed(self.precision);
        result
    }

    pub fn check_order(&mut self, is_closed: bool, mode3d: bool) -> bool {
        let mut sawo = WireOrder::new();
        self.check_order_with(&mut sawo, is_closed, mode3d, false);
        self.status_order = self.status;
        decode_status(self.status_order, Status::Done)
    }

    pub fn check_order_with(&mut self, sawo: &mut WireOrder, is_closed: bool, mode_3d: bool, mode_both: bool) -> bool {
        if (!mode_3d || mode_both) && self.face.as_shape().is_null() {
            self.status = encode_status(Status::Fail2);
            return false;
        }
        self.status = encode_status(Status::Ok);
        sawo.set_mode(mode_3d, 0.0, mode_both);
        let Some(wd) = self.wire.as_ref() else {
            self.status = encode_status(Status::Fail2);
            return false;
        };
        let nb = wd.nb_edges();
        let ea = ShapeAnalysisEdge::new();
        let mut all_2d_ok = true;
        let mut tmp_f = self.face.clone();
        tmp_f.set_orientation(Orientation::Forward);

        for i in 1..=nb {
            let e = wd.edge(i);
            let mut p1_xyz = occt_gp::XYZ::new(0.0, 0.0, 0.0);
            let mut p2_xyz = occt_gp::XYZ::new(0.0, 0.0, 0.0);
            let mut p1_xy = occt_gp::XY::new(0.0, 0.0);
            let mut p2_xy = occt_gp::XY::new(0.0, 0.0);
            if mode_3d || mode_both {
                let v1 = ea.first_vertex(&e);
                let v2 = ea.last_vertex(&e);
                if v1.as_shape().is_null() || v2.as_shape().is_null() {
                    self.status = encode_status(Status::Fail2);
                    return false;
                }
                p1_xyz = bt::pnt(&v1).xyz();
                p2_xyz = bt::pnt(&v2).xyz();
            }
            if !mode_3d || mode_both {
                let (c2d, f, l) = ea.pcurve_face(&e, &tmp_f, true);
                match c2d {
                    None => {
                        if !mode_3d && !mode_both {
                            self.status = encode_status(Status::Fail2);
                            return false;
                        }
                        all_2d_ok = false;
                    }
                    Some(c2d) => {
                        if let (Ok(pa), Ok(pb)) = (c2d.value(f), c2d.value(l)) {
                            p1_xy = pa.xy();
                            p2_xy = pb.xy();
                        }
                    }
                }
            }
            if mode_3d && !mode_both {
                sawo.add_3d(p1_xyz, p2_xyz);
            } else if !mode_3d && !mode_both {
                sawo.add_2d(p1_xy, p2_xy);
            } else {
                sawo.add_both(p1_xyz, p2_xyz, p1_xy, p2_xy);
            }
        }
        if mode_both && !all_2d_ok {
            sawo.set_mode(true, 0.0, false);
        }
        sawo.perform(is_closed);
        self.status = match sawo.status() {
            0 => encode_status(Status::Ok),
            1 => encode_status(Status::Done1),
            2 => encode_status(Status::Done2),
            -1 => encode_status(Status::Done3),
            -2 => encode_status(Status::Done4),
            3 => encode_status(Status::Done5),
            -10 => encode_status(Status::Fail1),
            _ => encode_status(Status::Ok),
        };
        self.last_check_status(Status::Done)
    }

    pub fn check_small(&mut self, precsmall: f64) -> bool {
        let nb = self.nb_edges();
        for i in 1..=nb {
            self.check_small_edge(i, precsmall);
            self.status_small |= self.status;
        }
        decode_status(self.status_small, Status::Done)
    }

    pub fn check_small_edge(&mut self, num: i32, precsmall: f64) -> bool {
        self.status = encode_status(Status::Ok);
        if !self.is_loaded() || self.nb_edges() <= 1 {
            return false;
        }
        let wd = self.wire.as_ref().unwrap();
        let e = wd.edge(if num != 0 { num } else { wd.nb_edges() });
        let sae = ShapeAnalysisEdge::new();
        if bt::degenerated(&e) {
            if !self.face.as_shape().is_null() && sae.has_pcurve_face(&e, &self.face) {
                return false;
            }
            self.status = encode_status(Status::Fail1);
        }
        let v1 = sae.first_vertex(&e);
        let v2 = sae.last_vertex(&e);
        if v1.as_shape().is_null() || v2.as_shape().is_null() {
            self.status = encode_status(Status::Fail2);
            return false;
        }
        let p1 = bt::pnt(&v1);
        let p2 = bt::pnt(&v2);
        if p1.distance(&p2) > precsmall {
            return false;
        }
        let (c3d, cf, cl) = sae.curve3d(&e, false);
        let midpoint = if let Some(c3d) = c3d {
            c3d.value((cf + cl) / 2.0).unwrap_or(p1)
        } else {
            let (c2d, f2, l2) = if !self.face.as_shape().is_null() && self.surf.is_some() {
                sae.pcurve_face(&e, &self.face, false)
            } else {
                (None, 0.0, 0.0)
            };
            if let (Some(c2d), Some(surf)) = (c2d, self.surf.as_ref()) {
                let p2m = c2d.value((f2 + l2) / 2.0).unwrap_or(Pnt2d::new(0.0, 0.0));
                surf.value(p2m.x(), p2m.y())
            } else {
                self.status = encode_status(Status::Fail1);
                p1
            }
        };
        if midpoint.distance(&p1) > precsmall || midpoint.distance(&p2) > precsmall {
            return false;
        }
        self.status |= encode_status(if v1.as_shape().is_same(v2.as_shape()) {
            Status::Done1
        } else {
            Status::Done2
        });
        true
    }

    pub fn check_connected(&mut self, prec: f64) -> bool {
        let nb = self.nb_edges();
        for i in 1..=nb {
            self.check_connected_edge(i, prec);
            self.status_connected |= self.status;
        }
        decode_status(self.status_connected, Status::Done)
    }

    pub fn check_connected_edge(&mut self, num: i32, prec: f64) -> bool {
        self.status = encode_status(Status::Ok);
        if !self.is_loaded() || self.nb_edges() < 1 {
            return false;
        }
        let nb = self.nb_edges();
        let n2 = if num > 0 { num } else { nb };
        let n1 = if n2 > 1 { n2 - 1 } else { nb };
        let wd = self.wire.as_ref().unwrap();
        let e1 = wd.edge(n1);
        let e2 = wd.edge(n2);
        let sae = ShapeAnalysisEdge::new();
        let v1 = sae.last_vertex(&e1);
        let mut v2 = sae.first_vertex(&e2);
        if v1.as_shape().is_null() || v2.as_shape().is_null() {
            self.status = encode_status(Status::Fail2);
            return false;
        }
        if v1.as_shape().is_same(v2.as_shape()) {
            return false;
        }
        let p1 = bt::pnt(&v1);
        let p2 = bt::pnt(&v2);
        self.min_3d = p1.distance(&p2);
        if self.min_3d <= occt_gp::gp::resolution() {
            self.status |= encode_status(Status::Done1);
        } else if self.min_3d <= self.precision {
            self.status |= encode_status(Status::Done2);
        } else if self.min_3d <= prec {
            self.status |= encode_status(Status::Done3);
        } else {
            if n1 == n2 {
                self.status = encode_status(Status::Fail1);
            } else {
                v2 = sae.last_vertex(&e2);
                let dist = p1.distance(&bt::pnt(&v2));
                if dist > self.precision {
                    self.status = encode_status(Status::Fail1);
                } else {
                    self.min_3d = dist;
                    self.status = encode_status(Status::Fail2);
                }
            }
            return false;
        }
        true
    }

    pub fn check_edge_curves(&mut self) -> bool {
        self.status_edge_curves = encode_status(Status::Ok);
        if !self.is_ready() {
            return false;
        }
        let nb = self.nb_edges();
        let mut sae = ShapeAnalysisEdge::new();
        for i in 1..=nb {
            let e = self.wire.as_ref().unwrap().edge(i);
            sae.check_curve3d_with_pcurve_face(&e, &self.face);
            if sae.status(Status::Done) {
                self.status_edge_curves |= encode_status(Status::Done1);
            }
            if sae.status(Status::Fail) {
                self.status_edge_curves |= encode_status(Status::Fail1);
            }

            sae.check_vertices_with_pcurve_face(&e, &self.face, -1.0, 0);
            if sae.status(Status::Done) {
                self.status_edge_curves |= encode_status(Status::Done2);
            }
            if sae.status(Status::Fail) {
                self.status_edge_curves |= encode_status(Status::Fail2);
            }

            sae.check_vertices_with_curve3d(&e, -1.0, 0);
            if sae.status(Status::Done) {
                self.status_edge_curves |= encode_status(Status::Done3);
            }
            if sae.status(Status::Fail) {
                self.status_edge_curves |= encode_status(Status::Fail3);
            }

            self.check_seam(i);
            if self.last_check_status(Status::Done) {
                self.status_edge_curves |= encode_status(Status::Done4);
            }
            if self.last_check_status(Status::Fail) {
                self.status_edge_curves |= encode_status(Status::Fail4);
            }

            self.check_gap_3d(i);
            if self.last_check_status(Status::Done) {
                self.status_edge_curves |= encode_status(Status::Done5);
            }
            if self.last_check_status(Status::Fail) {
                self.status_edge_curves |= encode_status(Status::Fail5);
            }

            self.check_gap_2d(i);
            if self.last_check_status(Status::Done) {
                self.status_edge_curves |= encode_status(Status::Done6);
            }
            if self.last_check_status(Status::Fail) {
                self.status_edge_curves |= encode_status(Status::Fail6);
            }

            sae.check_same_parameter(&e, 23);
            if sae.status(Status::Done) {
                self.status_edge_curves |= encode_status(Status::Done7);
            }
            if sae.status(Status::Fail) {
                self.status_edge_curves |= encode_status(Status::Fail7);
            }
        }
        decode_status(self.status_edge_curves, Status::Done)
    }

    pub fn check_seam(&mut self, num: i32) -> bool {
        self.check_seam_curves(num).is_some()
    }

    pub fn check_seam_curves(&mut self, num: i32) -> Option<(occt_geom::geom2d::HCurve2d, occt_geom::geom2d::HCurve2d, f64, f64)> {
        self.status = encode_status(Status::Ok);
        if !self.is_ready() {
            return None;
        }
        let wd = self.wire.as_ref().unwrap();
        let n = if num == 0 { wd.nb_edges() } else { num };
        let e = wd.edge(n);
        if !ShapeAnalysisEdge::new().is_seam_face(&e, &self.face) {
            return None;
        }
        let mut fwd_face = self.face.clone();
        fwd_face.set_orientation(Orientation::Forward);
        let mut ef = e.clone();
        ef.set_orientation(Orientation::Forward);
        let mut er = e;
        er.set_orientation(Orientation::Reversed);
        let (c1, _, _, _) = bt::curve_on_surface(&ef, &fwd_face);
        let (c2, cf, cl, _) = bt::curve_on_surface(&er, &fwd_face);
        let (c1, c2) = (c1?, c2?);
        if ShapeAnalysisCurve::new().select_forward_seam(&c1, &c2) != 2 {
            return None;
        }
        self.status = encode_status(Status::Done1);
        Some((c1, c2, cf, cl))
    }

    pub fn check_degenerated(&mut self) -> bool {
        let nb = self.nb_edges();
        for i in 1..=nb {
            self.check_degenerated_edge(i);
            self.status_degenerated |= self.status;
        }
        decode_status(self.status_degenerated, Status::Done)
    }

    pub fn check_degenerated_edge(&mut self, num: i32) -> bool {
        let (ok, _, _) = self.check_degenerated_p2d(num);
        ok
    }

    pub fn check_degenerated_p2d(&mut self, num: i32) -> (bool, Pnt2d, Pnt2d) {
        self.status = encode_status(Status::Ok);
        let mut p2d1 = Pnt2d::new(0.0, 0.0);
        let mut p2d2 = Pnt2d::new(0.0, 0.0);
        if !self.is_ready() || self.nb_edges() < 1 {
            return (false, p2d1, p2d2);
        }
        let nb = self.nb_edges();
        let n2 = if num > 0 { num } else { nb };
        let n1 = if n2 > 1 { n2 - 1 } else { nb };
        let n3 = if n2 < nb { n2 + 1 } else { 1 };
        let wd = self.wire.as_ref().unwrap();
        let e1 = wd.edge(n1);
        let e2 = wd.edge(n2);
        let e3 = wd.edge(n3);
        let sae = ShapeAnalysisEdge::new();

        if bt::degenerated(&e2) && sae.has_pcurve_face(&e2, &self.face) {
            if sae.has_pcurve_face(&e1, &self.face) && sae.has_pcurve_face(&e3, &self.face) {
                if let ((Some(c2), f2, l2), (Some(c1), _, l1), (Some(c3), f3, _)) = (
                    sae.pcurve_face(&e2, &self.face, true),
                    sae.pcurve_face(&e1, &self.face, true),
                    sae.pcurve_face(&e3, &self.face, true),
                ) {
                    if let (Ok(p21), Ok(p22), Ok(p12), Ok(p31)) = (c2.value(f2), c2.value(l2), c1.value(l1), c3.value(f3)) {
                        if (p12.distance(&p31) - p21.distance(&p22)).abs() > 2.0 * precision::p_confusion() {
                            self.status = encode_status(Status::Fail2);
                        }
                    }
                }
            }
            return (false, p2d1, p2d2);
        }

        if n1 != n2 && bt::degenerated(&e1) && !sae.has_pcurve_face(&e1, &self.face) {
            if bt::degenerated(&e2) {
                self.status |= encode_status(Status::Fail2);
            }
            return (false, p2d1, p2d2);
        }

        let vp = sae.first_vertex(&e1);
        let v0 = sae.last_vertex(&e1);
        let v1 = sae.first_vertex(&e2);
        let v2 = sae.last_vertex(&e2);
        if vp.as_shape().is_null() || v0.as_shape().is_null() || v1.as_shape().is_null() || v2.as_shape().is_null() {
            return (false, p2d1, p2d2);
        }
        let pp = bt::pnt(&vp);
        let p0 = bt::pnt(&v0);
        let p1 = bt::pnt(&v1);
        let p2 = bt::pnt(&v2);
        let tol_v1 = bt::tolerance_vertex(&v1);
        let prec_first = self.precision.min(tol_v1);
        let prec_fin = self.precision.max(tol_v1);
        let prec_vtx = if self.precision < tol_v1 { 2.0 * prec_fin } else { prec_fin };
        let mut dgnr = false;
        let mut lack = false;
        let surf = self.surf.as_mut().unwrap();

        if p1.distance(&p2) <= prec_first {
            if let Some((fp2d, lp2d, _, _)) = surf.degenerated_values(p1, prec_vtx) {
                p2d1 = fp2d;
                p2d2 = lp2d;
                dgnr = true;
                let (c3d, _, a, b) = bt::curve(&e2);
                if let Some(c3d) = c3d {
                    if let Ok(pm) = c3d.value(0.5 * (a + b)) {
                        if pm.square_distance(&p1) > prec_vtx * prec_vtx {
                            dgnr = false;
                        }
                    }
                }
            }
        }
        if !dgnr {
            if n1 != n2 && p1.distance(&pp) <= prec_first && surf.is_degenerated_pnt(pp, prec_first) && !bt::degenerated(&e1) {
                return (false, p2d1, p2d2);
            }
            if p0.distance(&p1) <= prec_fin {
                let mut ind_min = -1;
                let mut gap_min2 = precision::REAL_LAST;
                let nb_s = surf.nb_singularities(prec_vtx);
                for i in 1..=nb_s {
                    if let Some((_, tmp_p3d, fp2d, lp2d, _, _, _)) = surf.singularity(i) {
                        p2d1 = fp2d;
                        p2d2 = lp2d;
                        let gap2 = p1.square_distance(&tmp_p3d);
                        if gap2 <= prec_vtx * prec_vtx && gap_min2 > gap2 {
                            gap_min2 = gap2;
                            ind_min = i;
                        }
                    }
                }
                if ind_min >= 1 {
                    if let Some((_, _, fp2d, lp2d, _, _, _)) = surf.singularity(ind_min) {
                        p2d1 = fp2d;
                        p2d2 = lp2d;
                        lack = true;
                    }
                }
            }
        }

        if !lack && !dgnr {
            if bt::degenerated(&e2) && !sae.has_pcurve_face(&e2, &self.face) {
                self.status |= encode_status(Status::Fail2);
            }
            return (false, p2d1, p2d2);
        }

        if lack || n1 != n2 {
            let (c2d, _, b) = sae.pcurve_face(&e1, &self.face, true);
            if let Some(c2d) = c2d {
                if let Ok(p) = c2d.value(b) {
                    p2d1 = p;
                }
            } else {
                self.status |= encode_status(Status::Fail1);
            }
            let target = if dgnr { &e3 } else { &e2 };
            let (c2d, a, _) = sae.pcurve_face(target, &self.face, true);
            if let Some(c2d) = c2d {
                if let Ok(p) = c2d.value(a) {
                    p2d2 = p;
                }
            } else {
                self.status |= encode_status(Status::Fail1);
            }
        }

        if !surf.is_degenerated_segment(p2d1, p2d2, prec_vtx, 10.0) {
            if bt::degenerated(&e2) {
                self.status |= encode_status(Status::Fail2);
            }
            return (false, p2d1, p2d2);
        }

        let ads = surf.adaptor3d();
        let max_res = ads
            .u_resolution(self.precision)
            .max(ads.v_resolution(self.precision));
        if p2d1.distance(&p2d2) <= max_res + occt_gp::gp::resolution() {
            return (false, p2d1, p2d2);
        }
        self.status = encode_status(if dgnr { Status::Done2 } else { Status::Done1 });
        (true, p2d1, p2d2)
    }

    pub fn check_closed(&mut self, prec: f64) -> bool {
        self.status_closed = encode_status(Status::Ok);
        if !self.is_ready() || self.nb_edges() < 1 {
            return false;
        }
        self.check_connected_edge(1, prec);
        if self.last_check_status(Status::Done) {
            self.status_closed |= encode_status(Status::Done1);
        }
        if self.last_check_status(Status::Fail) {
            self.status_closed |= encode_status(Status::Fail1);
        }
        self.check_degenerated_edge(1);
        if self.last_check_status(Status::Done) {
            self.status_closed |= encode_status(Status::Done2);
        }
        if self.last_check_status(Status::Fail) {
            self.status_closed |= encode_status(Status::Fail2);
        }
        decode_status(self.status_closed, Status::Done)
    }

    pub fn check_gap_3d(&mut self, num: i32) -> bool {
        self.status = encode_status(Status::Ok);
        if !self.is_loaded() || self.nb_edges() < 1 {
            return false;
        }
        let nb = self.nb_edges();
        let n2 = if num > 0 { num } else { nb };
        let n1 = if n2 > 1 { n2 - 1 } else { nb };
        let wd = self.wire.as_ref().unwrap();
        let e1 = wd.edge(n1);
        let e2 = wd.edge(n2);
        let sae = ShapeAnalysisEdge::new();
        let (c1, _, ul1) = sae.curve3d(&e1, true);
        let (c2, uf2, _) = sae.curve3d(&e2, true);
        let (Some(c1), Some(c2)) = (c1, c2) else {
            self.status = encode_status(Status::Fail1);
            return false;
        };
        let (Ok(p1), Ok(p2)) = (c1.value(ul1), c2.value(uf2)) else {
            self.status = encode_status(Status::Fail1);
            return false;
        };
        let d = p1.distance(&p2);
        self.min_3d = d;
        self.max_3d = d;
        if d > self.precision {
            self.status = encode_status(Status::Done1);
        }
        self.last_check_status(Status::Done)
    }

    pub fn check_gap_2d(&mut self, num: i32) -> bool {
        if self.face.as_shape().is_null() || self.surf.is_none() {
            self.status = encode_status(Status::Fail1);
            return false;
        }
        self.status = encode_status(Status::Ok);
        if !self.is_ready() || self.nb_edges() < 1 {
            return false;
        }
        let nb = self.nb_edges();
        let n2 = if num > 0 { num } else { nb };
        let n1 = if n2 > 1 { n2 - 1 } else { nb };
        let wd = self.wire.as_ref().unwrap();
        let e1 = wd.edge(n1);
        let e2 = wd.edge(n2);
        let sae = ShapeAnalysisEdge::new();
        let (c1, _, ul1) = sae.pcurve_face(&e1, &self.face, true);
        let (c2, uf2, _) = sae.pcurve_face(&e2, &self.face, true);
        let (Some(c1), Some(c2)) = (c1, c2) else {
            self.status = encode_status(Status::Fail1);
            return false;
        };
        let (Ok(p1), Ok(p2)) = (c1.value(ul1), c2.value(uf2)) else {
            self.status = encode_status(Status::Fail1);
            return false;
        };
        let d = p1.distance(&p2);
        self.min_2d = d;
        self.max_2d = d;
        let sa = self.surf.as_ref().unwrap().adaptor3d();
        let tol2d = sa
            .u_resolution(self.precision)
            .max(sa.v_resolution(self.precision))
            + precision::p_confusion();
        if d > tol2d {
            self.status = encode_status(Status::Done1);
        }
        self.last_check_status(Status::Done)
    }

    pub fn check_gaps_3d(&mut self) -> bool {
        self.status_gaps_3d = encode_status(Status::Ok);
        if !self.is_loaded() || self.nb_edges() < 1 {
            return false;
        }
        let mut maxdist = 0.0_f64;
        for i in 1..=self.nb_edges() {
            self.check_gap_3d(i);
            self.status_gaps_3d |= self.status;
            if !self.last_check_status(Status::Fail1) && maxdist < self.min_3d {
                maxdist = self.min_3d;
            }
        }
        self.min_3d = maxdist;
        self.max_3d = maxdist;
        decode_status(self.status_gaps_3d, Status::Done)
    }

    pub fn check_gaps_2d(&mut self) -> bool {
        self.status_gaps_2d = encode_status(Status::Ok);
        if !self.is_ready() || self.nb_edges() < 1 {
            return false;
        }
        let mut maxdist = 0.0_f64;
        for i in 1..=self.nb_edges() {
            self.check_gap_2d(i);
            self.status_gaps_2d |= self.status;
            if !self.last_check_status(Status::Fail1) && maxdist < self.min_2d {
                maxdist = self.min_2d;
            }
        }
        self.min_2d = maxdist;
        self.max_2d = maxdist;
        decode_status(self.status_gaps_2d, Status::Done)
    }

    pub fn check_curve_gap(&mut self, num: i32) -> bool {
        self.status = encode_status(Status::Ok);
        if !self.is_loaded() || self.nb_edges() < 1 {
            return false;
        }
        let nb = self.nb_edges();
        let n = if num > 0 { num } else { nb };
        let e = self.wire.as_ref().unwrap().edge(n);
        let sae = ShapeAnalysisEdge::new();
        let (c, cuf, cul) = sae.curve3d(&e, false);
        let Some(c) = c else {
            self.status = encode_status(Status::Fail1);
            return false;
        };
        let (pc, pcuf, pcul) = sae.pcurve_face(&e, &self.face, false);
        let Some(pc) = pc else {
            self.status = encode_status(Status::Fail1);
            return false;
        };
        let Some(surf) = self.surf.as_ref() else {
            self.status = encode_status(Status::Fail1);
            return false;
        };
        let (Ok(ac), Ok(as_ad)) = (
            Geom2dAdaptorCurve::with_bounds(&pc, pcuf, pcul),
            GeomAdaptorSurface::new(surf.surface()),
        ) else {
            self.status = encode_status(Status::Fail1);
            return false;
        };
        let Ok(acs) = CurveOnSurface::new(
            occt_brepadaptor::Curve2dAdaptor::Geom(ac),
            occt_brepadaptor::SurfaceAdaptor::Geom(as_ad),
        ) else {
            self.status = encode_status(Status::Fail1);
            return false;
        };
        let nbp = 45;
        let mut maxdist = 0.0_f64;
        for i in 0..nbp {
            let t = i as f64 / (nbp - 1) as f64;
            let u3 = cuf + i as f64 * (cul - cuf) / (nbp - 1) as f64;
            let u2 = pcuf + i as f64 * (pcul - pcuf) / (nbp - 1) as f64;
            let _ = t;
            if let (Ok(cp), Ok(pcp)) = (c.value(u3), acs.d0(u2)) {
                let d = cp.square_distance(&pcp);
                if maxdist < d {
                    maxdist = d;
                }
            }
        }
        let d = maxdist.sqrt();
        self.min_3d = d;
        self.max_3d = d;
        if d > self.precision {
            self.status = encode_status(Status::Done1);
        }
        self.last_check_status(Status::Done)
    }

    pub fn check_curve_gaps(&mut self) -> bool {
        self.status_curve_gaps = encode_status(Status::Ok);
        if !self.is_ready() || self.nb_edges() < 1 {
            return false;
        }
        let mut maxdist = 0.0_f64;
        for i in 1..=self.nb_edges() {
            self.check_curve_gap(i);
            self.status_curve_gaps |= self.status;
            if !self.last_check_status(Status::Fail1) && maxdist < self.min_3d {
                maxdist = self.min_3d;
            }
        }
        self.min_3d = maxdist;
        self.max_3d = maxdist;
        decode_status(self.status_curve_gaps, Status::Done)
    }

    pub fn check_self_intersection(&mut self) -> bool {
        self.status_self_intersection = encode_status(Status::Ok);
        if !self.is_ready() {
            return false;
        }
        let nb = self.nb_edges();
        for i in 1..=nb {
            self.check_self_intersecting_edge(i);
            if self.last_check_status(Status::Done) {
                self.status_self_intersection |= encode_status(Status::Done1);
            }
            if self.last_check_status(Status::Fail) {
                self.status_self_intersection |= encode_status(Status::Fail1);
            }
            self.check_intersecting_adj(i);
            if self.last_check_status(Status::Done) {
                self.status_self_intersection |= encode_status(Status::Done2);
            }
            if self.last_check_status(Status::Fail) {
                self.status_self_intersection |= encode_status(Status::Fail2);
            }
        }

        let mut boxes = vec![BndBox2d::new(); nb as usize];
        let (s, l) = bt::surface(&self.face);
        let sae = ShapeAnalysisEdge::new();
        if let Some(s) = s {
            for i in 1..=nb {
                let e = self.wire.as_ref().unwrap().edge(i);
                let (c2d, cf, cl) = sae.pcurve(&e, &s, &l, false);
                if let Some(c2d) = c2d {
                    if let Ok(gac) = Geom2dAdaptorCurve::with_bounds(&c2d, cf, cl) {
                        let _ = geom_bnd_lib2d::add_curve2d(&gac, precision::confusion(), &mut boxes[(i - 1) as usize]);
                    }
                }
            }
        }

        let is_closed_wire = self.check_closed(precision::confusion());
        let mut is_fail = false;
        let mut is_done = false;
        for num1 in 1..(nb - 1) {
            let fin = if is_closed_wire && num1 == 1 { nb - 1 } else { nb };
            for num2 in (num1 + 2)..=fin {
                if !boxes[(num1 - 1) as usize].is_out(&boxes[(num2 - 1) as usize]) {
                    self.check_intersecting_pair(num1, num2);
                    is_fail |= self.last_check_status(Status::Fail1);
                    is_done |= self.last_check_status(Status::Done1);
                }
            }
        }
        if is_fail {
            self.status_self_intersection |= encode_status(Status::Fail3);
        }
        if is_done {
            self.status_self_intersection |= encode_status(Status::Done3);
        }
        decode_status(self.status_self_intersection, Status::Done)
    }

    pub fn check_self_intersecting_edge(&mut self, num: i32) -> bool {
        let (ok, _, _) = self.check_self_intersecting_edge_pts(num);
        ok
    }

    pub fn check_self_intersecting_edge_pts(&mut self, num: i32) -> (bool, Vec<IntersectionPoint>, Vec<Pnt>) {
        let mut pts2d = Vec::new();
        let mut pts3d = Vec::new();
        self.status = encode_status(Status::Ok);
        if !self.is_ready() {
            return (false, pts2d, pts3d);
        }
        let wd = self.wire.as_ref().unwrap();
        let edge = wd.edge(if num > 0 { num } else { wd.nb_edges() });
        let sae = ShapeAnalysisEdge::new();
        let (crv, a, b) = sae.pcurve_face(&edge, &self.face, false);
        let Some(crv) = crv else {
            self.status |= encode_status(Status::Fail1);
            return (false, pts2d, pts3d);
        };
        if (a - b).abs() <= precision::p_confusion() {
            return (false, pts2d, pts3d);
        }
        let tolint = 1.0e-10;
        let (Ok(pa), Ok(pb)) = (crv.value(a), crv.value(b)) else {
            return (false, pts2d, pts3d);
        };
        let domain = Domain::new(&pa, a, tolint, &pb, b, tolint);
        let Ok(ac) = Geom2dAdaptorCurve::new(&crv) else {
            return (false, pts2d, pts3d);
        };
        // Note: occt-int2d does not yet port single-curve self-intersection (Geom2dInt_GInter(C, D)).
        // If `inter` is unsupported, return false without panicking.
        let mut inter = GInter::new();
        if inter.perform_domains(&ac, &domain, &ac, &domain, tolint, tolint).is_err() || !inter.is_done() {
            return (false, pts2d, pts3d);
        }
        let v1 = sae.first_vertex(&edge);
        let v2 = sae.last_vertex(&edge);
        if v1.as_shape().is_null() || v2.as_shape().is_null() {
            self.status |= encode_status(Status::Fail2);
            return (false, pts2d, pts3d);
        }
        let tol1 = bt::tolerance_vertex(&v1);
        let tol2 = bt::tolerance_vertex(&v2);
        let pnt1 = bt::pnt(&v1);
        let pnt2 = bt::pnt(&v2);
        let surf = self.surf.as_ref().unwrap();
        for i in 1..=inter.nb_points().unwrap_or(0) {
            let Ok(ip) = inter.point(i) else { continue };
            if ip.transition_of_first().position_on_curve() != Position::Middle
                && ip.transition_of_second().position_on_curve() != Position::Middle
            {
                continue;
            }
            let pint = get_point_on_edge(&edge, surf, &ac, ip.param_on_first());
            let d21 = pnt1.square_distance(&pint);
            let d22 = pnt2.square_distance(&pint);
            if d21 > tol1 * tol1 && d22 > tol2 * tol2 {
                pts2d.push(*ip);
                pts3d.push(pint);
                self.status |= encode_status(Status::Done1);
            }
        }
        (self.last_check_status(Status::Done), pts2d, pts3d)
    }

    pub fn check_intersecting_adj(&mut self, num: i32) -> bool {
        let (ok, _, _, _) = self.check_intersecting_adj_pts(num);
        ok
    }

    pub fn check_intersecting_adj_pts(&mut self, num: i32) -> (bool, Vec<IntersectionPoint>, Vec<Pnt>, Vec<f64>) {
        let mut pts2d = Vec::new();
        let mut pts3d = Vec::new();
        let mut errs = Vec::new();
        self.status = encode_status(Status::Ok);
        if !self.is_ready() || self.nb_edges() < 2 {
            return (false, pts2d, pts3d, errs);
        }
        let nb = self.nb_edges();
        let n2 = if num > 0 { num } else { nb };
        let n1 = if n2 > 1 { n2 - 1 } else { nb };
        let wd = self.wire.as_ref().unwrap();
        let edge1 = wd.edge(n1);
        let edge2 = wd.edge(n2);
        let sae = ShapeAnalysisEdge::new();
        let v1 = sae.last_vertex(&edge1);
        let v2 = sae.first_vertex(&edge2);
        if v1.as_shape().is_null() || v2.as_shape().is_null() {
            self.status |= encode_status(Status::Fail1);
            return (false, pts2d, pts3d, errs);
        }
        if !occt_brepbuilder::tools::compare_vertices(&v1, &v2) {
            self.status |= encode_status(Status::Fail2);
            return (false, pts2d, pts3d, errs);
        }
        let vp = sae.first_vertex(&edge1);
        let vn = sae.last_vertex(&edge2);
        let (crv1, a1, b1) = sae.pcurve_face(&edge1, &self.face, false);
        let (crv2, a2, b2) = sae.pcurve_face(&edge2, &self.face, false);
        let (Some(crv1), Some(crv2)) = (crv1, crv2) else {
            self.status |= encode_status(Status::Fail3);
            return (false, pts2d, pts3d, errs);
        };
        if (a1 - b1).abs() <= precision::p_confusion() || (a2 - b2).abs() <= precision::p_confusion() {
            return (false, pts2d, pts3d, errs);
        }
        let is_fwd1 = edge1.as_shape().orientation() == Orientation::Forward;
        let is_fwd2 = edge2.as_shape().orientation() == Orientation::Forward;
        let tol0 = bt::tolerance_vertex(&v1).max(bt::tolerance_vertex(&v2));
        let pnt = bt::pnt(&v1);
        let tolint = 1.0e-10;
        let (Ok(c1), Ok(c2)) = (Geom2dAdaptorCurve::new(&crv1), Geom2dAdaptorCurve::new(&crv2)) else {
            return (false, pts2d, pts3d, errs);
        };
        let (Ok(p1a), Ok(p1b), Ok(p2a), Ok(p2b)) = (c1.d0(a1), c1.d0(b1), c2.d0(a2), c2.d0(b2)) else {
            return (false, pts2d, pts3d, errs);
        };
        let d1 = Domain::new(&p1a, a1, tolint, &p1b, b1, tolint);
        let d2 = Domain::new(&p2a, a2, tolint, &p2b, b2, tolint);
        let mut inter = GInter::new();
        let res = if num == 1 {
            inter.perform_domains(&c2, &d2, &c1, &d1, tolint, tolint)
        } else {
            inter.perform_domains(&c1, &d1, &c2, &d2, tolint, tolint)
        };
        if res.is_err() || !inter.is_done() {
            return (false, pts2d, pts3d, errs);
        }

        let tole = (if bt::same_parameter(&edge1) { bt::tolerance_edge(&edge1) } else { tol0 })
            .max(if bt::same_parameter(&edge2) { bt::tolerance_edge(&edge2) } else { tol0 });
        let tolt = tol0.min(tole.max(self.precision));
        let mut is_lacking: i32 = -1;
        let nb_pts = inter.nb_points().unwrap_or(0);
        let nb_segs = inter.nb_segments().unwrap_or(0);
        let surf = self.surf.as_ref().unwrap();
        for i in 1..=(nb_pts + nb_segs) {
            let ip = if i <= nb_pts {
                match inter.point(i) {
                    Ok(p) => *p,
                    Err(_) => continue,
                }
            } else {
                let Ok(seg) = inter.segment(i - nb_pts) else { continue };
                if !seg.has_first_point() || !seg.has_last_point() {
                    continue;
                }
                let Ok(fp) = seg.first_point() else { continue };
                let Ok(lp) = seg.last_point() else { continue };
                if fp.transition_of_first().position_on_curve() == Position::Middle
                    || fp.transition_of_second().position_on_curve() == Position::Middle
                {
                    *lp
                } else {
                    *fp
                }
            };
            if ip.transition_of_first().position_on_curve() != Position::Middle
                && ip.transition_of_second().position_on_curve() != Position::Middle
            {
                continue;
            }
            let param1 = if num == 1 { ip.param_on_second() } else { ip.param_on_first() };
            let param2 = if num == 1 { ip.param_on_first() } else { ip.param_on_second() };
            if a1 - param1 > precision::p_confusion()
                || param1 - b1 > precision::p_confusion()
                || a2 - param2 > precision::p_confusion()
                || param2 - b2 > precision::p_confusion()
            {
                continue;
            }
            let pi1 = get_point_on_edge(&edge1, surf, &c1, param1);
            let pi2 = get_point_on_edge(&edge2, surf, &c2, param2);
            let pint = Pnt::from_xyz(pi1.xyz().added(pi2.xyz()).multiplied(0.5));
            let dist2 = pi1.square_distance(&pnt).max(pi2.square_distance(&pnt));
            if is_lacking < 0 {
                if let (Ok(end1), Ok(end2)) = (
                    crv1.value(if is_fwd1 { b1 } else { a1 }),
                    crv2.value(if is_fwd2 { a2 } else { b2 }),
                ) {
                    let ads = surf.adaptor3d();
                    let tol2d = 2.0 * ads.u_resolution(tol0).max(ads.v_resolution(tol0));
                    is_lacking = i32::from(end1.square_distance(&end2) >= tol2d * tol2d);
                } else {
                    is_lacking = 0;
                }
            }
            if (dist2 > tolt * tolt || is_lacking != 0)
                && (!occt_brepbuilder::tools::compare_vertices(&vp, &vn)
                    || dist2 < pint.square_distance(&bt::pnt(&vp)))
            {
                pts2d.push(ip);
                pts3d.push(pint);
                errs.push(0.5 * pi1.distance(&pi2));
                self.status |= encode_status(Status::Done1);
            }
        }
        (self.last_check_status(Status::Done), pts2d, pts3d, errs)
    }

    pub fn check_intersecting_pair(&mut self, num1: i32, num2: i32) -> bool {
        let (ok, _, _, _) = self.check_intersecting_pair_pts(num1, num2);
        ok
    }

    pub fn check_intersecting_pair_pts(
        &mut self,
        num1: i32,
        num2: i32,
    ) -> (bool, Vec<IntersectionPoint>, Vec<Pnt>, Vec<f64>) {
        let mut pts2d = Vec::new();
        let mut pts3d = Vec::new();
        let mut errs = Vec::new();
        self.status = encode_status(Status::Ok);
        if !self.is_ready() {
            return (false, pts2d, pts3d, errs);
        }
        let wd = self.wire.as_ref().unwrap();
        let n1 = if num1 > 0 { num1 } else { wd.nb_edges() };
        let n2 = if num2 > 0 { num2 } else { wd.nb_edges() };
        let edge1 = wd.edge(n1);
        let edge2 = wd.edge(n2);
        let sae = ShapeAnalysisEdge::new();
        let (crv1, a1, b1) = sae.pcurve_face(&edge1, &self.face, false);
        let (crv2, a2, b2) = sae.pcurve_face(&edge2, &self.face, false);
        let (Some(crv1), Some(crv2)) = (crv1, crv2) else {
            self.status |= encode_status(Status::Fail3);
            return (false, pts2d, pts3d, errs);
        };
        if (a1 - b1).abs() <= precision::p_confusion() || (a2 - b2).abs() <= precision::p_confusion() {
            return (false, pts2d, pts3d, errs);
        }
        let v1f = sae.first_vertex(&edge1);
        let v1l = sae.last_vertex(&edge1);
        let v2f = sae.first_vertex(&edge2);
        let v2l = sae.last_vertex(&edge2);
        let vpts = [bt::pnt(&v1f), bt::pnt(&v1l), bt::pnt(&v2f), bt::pnt(&v2l)];
        let vtols = [
            bt::tolerance_vertex(&v1f),
            bt::tolerance_vertex(&v1l),
            bt::tolerance_vertex(&v2f),
            bt::tolerance_vertex(&v2l),
        ];
        let tolint = 1.0e-10;
        let (Ok(c1), Ok(c2)) = (Geom2dAdaptorCurve::new(&crv1), Geom2dAdaptorCurve::new(&crv2)) else {
            return (false, pts2d, pts3d, errs);
        };
        let (Ok(p1a), Ok(p1b), Ok(p2a), Ok(p2b)) = (crv1.value(a1), crv1.value(b1), crv2.value(a2), crv2.value(b2)) else {
            return (false, pts2d, pts3d, errs);
        };
        let d1 = Domain::new(&p1a, a1, tolint, &p1b, b1, tolint);
        let d2 = Domain::new(&p2a, a2, tolint, &p2b, b2, tolint);
        let mut inter = GInter::new();
        if inter.perform_domains(&c1, &d1, &c2, &d2, tolint, tolint).is_err() || !inter.is_done() {
            return (false, pts2d, pts3d, errs);
        }
        let nb_pts = inter.nb_points().unwrap_or(0);
        let nb_segs = inter.nb_segments().unwrap_or(0);
        let surf = self.surf.as_ref().unwrap();
        for i in 1..=(nb_pts + nb_segs) {
            let ip = if i <= nb_pts {
                match inter.point(i) {
                    Ok(p) => *p,
                    Err(_) => continue,
                }
            } else {
                let Ok(seg) = inter.segment(i - nb_pts) else { continue };
                if !seg.has_first_point() || !seg.has_last_point() {
                    continue;
                }
                let Ok(fp) = seg.first_point() else { continue };
                let Ok(lp) = seg.last_point() else { continue };
                if fp.transition_of_first().position_on_curve() == Position::Middle
                    || fp.transition_of_second().position_on_curve() == Position::Middle
                {
                    *lp
                } else {
                    *fp
                }
            };
            if ip.transition_of_first().position_on_curve() != Position::Middle
                && ip.transition_of_second().position_on_curve() != Position::Middle
            {
                continue;
            }
            let pi1 = get_point_on_edge(&edge1, surf, &c1, ip.param_on_first());
            let pi2 = get_point_on_edge(&edge2, surf, &c2, ip.param_on_second());
            let ok1 = (0..2).any(|j| pi1.square_distance(&vpts[j]) < vtols[j] * vtols[j]);
            let ok2 = (2..4).any(|j| pi2.square_distance(&vpts[j]) < vtols[j] * vtols[j]);
            if !ok1 || !ok2 {
                pts2d.push(ip);
                pts3d.push(Pnt::from_xyz(pi1.xyz().added(pi2.xyz()).multiplied(0.5)));
                errs.push(0.5 * pi1.distance(&pi2));
                self.status |= encode_status(Status::Done1);
            }
        }
        (self.last_check_status(Status::Done), pts2d, pts3d, errs)
    }

    pub fn check_lacking(&mut self) -> bool {
        if !self.is_ready() || self.nb_edges() < 2 {
            return false;
        }
        for i in 1..=self.nb_edges() {
            self.check_lacking_edge(i, 0.0);
            self.status_lacking |= self.status;
        }
        decode_status(self.status_lacking, Status::Done)
    }

    pub fn check_lacking_edge(&mut self, num: i32, tolerance: f64) -> (bool, Pnt2d, Pnt2d) {
        self.status = encode_status(Status::Ok);
        let mut p2d1 = Pnt2d::new(0.0, 0.0);
        let mut p2d2 = Pnt2d::new(0.0, 0.0);
        if !self.is_ready() {
            return (false, p2d1, p2d2);
        }
        let nb = self.nb_edges();
        let n2 = if num > 0 { num } else { nb };
        let n1 = if n2 > 1 { n2 - 1 } else { nb };
        let wd = self.wire.as_ref().unwrap();
        let e1 = wd.edge(n1);
        let e2 = wd.edge(n2);
        let sae = ShapeAnalysisEdge::new();
        let v1 = sae.last_vertex(&e1);
        let v2 = sae.first_vertex(&e2);
        if v1.as_shape().is_null() || v2.as_shape().is_null() {
            self.status |= encode_status(Status::Fail1);
            return (false, p2d1, p2d2);
        }
        if !occt_brepbuilder::tools::compare_vertices(&v1, &v2) {
            self.status |= encode_status(Status::Fail2);
            return (false, p2d1, p2d2);
        }
        let (c2d1, _, b1) = sae.pcurve_face(&e1, &self.face, true);
        let Some(c2d1) = c2d1 else {
            self.status |= encode_status(Status::Fail3);
            return (false, p2d1, p2d2);
        };
        let Ok(d1_1) = c2d1.d1(b1) else {
            self.status |= encode_status(Status::Fail3);
            return (false, p2d1, p2d2);
        };
        p2d1 = d1_1.p;
        let mut v_1 = d1_1.d1;
        if e1.as_shape().orientation() == Orientation::Reversed {
            v_1.reverse();
        }
        let (c2d2, a2, _) = sae.pcurve_face(&e2, &self.face, true);
        let Some(c2d2) = c2d2 else {
            self.status |= encode_status(Status::Fail3);
            return (false, p2d1, p2d2);
        };
        let Ok(d1_2) = c2d2.d1(a2) else {
            self.status |= encode_status(Status::Fail3);
            return (false, p2d1, p2d2);
        };
        p2d2 = d1_2.p;
        let mut v_2 = d1_2.d1;
        if e2.as_shape().orientation() == Orientation::Reversed {
            v_2.reverse();
        }
        let v12 = Vec2d::from_xy(p2d2.xy().sub(p2d1.xy()));
        self.max_2d = v12.square_magnitude();
        let mut tol = bt::tolerance_vertex(&v1).max(bt::tolerance_vertex(&v2));
        if tolerance > occt_gp::gp::resolution() && tolerance < tol {
            tol = tolerance;
        }
        let ads = self.surf.as_ref().unwrap().adaptor3d();
        let tol2d = 2.0 * ads.u_resolution(tol).max(ads.v_resolution(tol));
        if self.max_2d < tol2d * tol2d {
            return (false, p2d1, p2d2);
        }
        self.max_2d = self.max_2d.sqrt();
        self.max_3d = tol * self.max_2d / tol2d.max(occt_gp::gp::resolution());
        self.status |= encode_status(Status::Done1);
        let pi = std::f64::consts::PI;
        if self.max_2d < precision::p_confusion()
            || (v_1.square_magnitude() > occt_gp::gp::resolution() && v12.angle(&v_1).unwrap_or(0.0).abs() > 0.9 * pi)
            || (v_2.square_magnitude() > occt_gp::gp::resolution() && v12.angle(&v_2).unwrap_or(0.0).abs() > 0.9 * pi)
        {
            self.status |= encode_status(Status::Done2);
        }
        (true, p2d1, p2d2)
    }

    pub fn check_outer_bound(&mut self, api_make: bool) -> bool {
        self.status = encode_status(Status::Ok);
        if !self.is_ready() {
            return false;
        }
        let wd = self.wire.as_ref().unwrap();
        let wire = if api_make { wd.wire_api_make() } else { wd.wire() };
        let face_sh = self.face.as_shape().empty_copied();
        let Ok(face) = Face::try_from(face_sh) else { return false };
        let _ = Builder.add(face.as_shape(), wire.as_shape());
        if is_outer_bound(&face).unwrap_or(false) {
            return false;
        }
        self.status = encode_status(Status::Done1);
        true
    }

    pub fn check_notched_edges(&mut self, num: i32, tolerance: f64) -> Option<(i32, f64)> {
        self.status = encode_status(Status::Ok);
        if !self.is_ready() {
            return None;
        }
        let nb = self.nb_edges();
        let n2 = if num > 0 { num } else { nb };
        let n1 = if n2 > 1 { n2 - 1 } else { nb };
        let wd = self.wire.as_ref().unwrap();
        let e1 = wd.edge(n1);
        let e2 = wd.edge(n2);
        if bt::degenerated(&e1) || bt::degenerated(&e2) {
            return None;
        }
        let sae = ShapeAnalysisEdge::new();
        let v1 = sae.last_vertex(&e1);
        let v2 = sae.first_vertex(&e2);
        if v1.as_shape().is_null() || v2.as_shape().is_null() {
            self.status |= encode_status(Status::Fail1);
            return None;
        }
        if !occt_brepbuilder::tools::compare_vertices(&v1, &v2) {
            self.status |= encode_status(Status::Fail2);
            return None;
        }
        let (c2d1, a1, b1) = sae.pcurve_face(&e1, &self.face, false);
        let Some(c2d1) = c2d1 else {
            self.status |= encode_status(Status::Fail3);
            return None;
        };
        let (p2d1, mut v_1) = if e1.as_shape().orientation() == Orientation::Reversed {
            let d = c2d1.d1(a1).ok()?;
            (d.p, d.d1)
        } else {
            let d = c2d1.d1(b1).ok()?;
            let mut v = d.d1;
            v.reverse();
            (d.p, v)
        };
        let (c2d2, a2, b2) = sae.pcurve_face(&e2, &self.face, false);
        let Some(c2d2) = c2d2 else {
            self.status |= encode_status(Status::Fail3);
            return None;
        };
        let (p2d2, mut v_2) = if e2.as_shape().orientation() == Orientation::Reversed {
            let d = c2d2.d1(b2).ok()?;
            let mut v = d.d1;
            v.reverse();
            (d.p, v)
        } else {
            let d = c2d2.d1(a2).ok()?;
            (d.p, d.d1)
        };
        if v_2.magnitude() < occt_gp::gp::resolution() || v_1.magnitude() < occt_gp::gp::resolution() {
            return None;
        }
        if v_2.angle(&v_1).unwrap_or(0.0).abs() > 0.1 || p2d1.distance(&p2d2) > tolerance {
            return None;
        }
        let _ = &mut v_1;
        let _ = &mut v_2;
        let pln = Arc::new(Surface::Plane(Plane::new(Ax3::default())));
        let ad1 = CurveOnSurface::new(
            occt_brepadaptor::Curve2dAdaptor::Geom(Geom2dAdaptorCurve::with_bounds(&c2d1, a1, b1).ok()?),
            occt_brepadaptor::SurfaceAdaptor::Geom(GeomAdaptorSurface::new(&pln).ok()?),
        ).ok()?;
        let ad2 = CurveOnSurface::new(
            occt_brepadaptor::Curve2dAdaptor::Geom(Geom2dAdaptorCurve::with_bounds(&c2d2, a2, b2).ok()?),
            occt_brepadaptor::SurfaceAdaptor::Geom(GeomAdaptorSurface::new(&pln).ok()?),
        ).ok()?;
        let p2d2_e = c2d2.value(if e2.as_shape().orientation() == Orientation::Forward { b2 } else { a2 }).ok()?;
        let p2d1_e = c2d1.value(if e1.as_shape().orientation() == Orientation::Forward { a1 } else { b1 }).ok()?;
        let (dist1, _, param1) = project_inside(&ad1, &Pnt::new(p2d2_e.x(), p2d2_e.y(), 0.0), tolerance, false);
        let (dist2, _, param2) = project_inside(&ad2, &Pnt::new(p2d1_e.x(), p2d1_e.y(), 0.0), tolerance, false);
        if dist1 > tolerance && dist2 > tolerance {
            return None;
        }
        let (short_ad, long_ad, len_p, mut first_p, short_num, param) = if dist1 < dist2 {
            (ad2, ad1, b2 - a2, a2, n2, param1)
        } else {
            (ad1, ad2, b1 - a1, a1, n1, param2)
        };
        let step = len_p / 23.0;
        let sac = ShapeAnalysisCurve::new();
        let long_tool = AdaptorCurveTool::new(CurveAdaptor::OnSurface(Box::new(long_ad)));
        for _ in 1..23 {
            let p = short_ad.d0(first_p).ok()?;
            let (d1, _, _) = sac.project_adaptor(&long_tool, &p, tolerance, true);
            if d1 > tolerance {
                return None;
            }
            first_p += step;
        }
        Some((short_num, param))
    }

    pub fn check_small_area(&mut self, the_wire: &Wire) -> bool {
        self.status = encode_status(Status::Fail1);
        const NB_CONTROL: usize = 23;
        let nb_edges = self.nb_edges();
        if !self.is_ready() || nb_edges < 1 {
            return false;
        }
        self.status = encode_status(Status::Ok);
        let inv = 1.0 / (NB_CONTROL - 1) as f64;
        let mut center2d = occt_gp::XY::new(0.0, 0.0);
        let sae = ShapeAnalysisEdge::new();
        let wd = self.wire.as_ref().unwrap();
        for j in 1..=nb_edges {
            let (c2d, f, l) = sae.pcurve_face(&wd.edge(j), &self.face, true);
            let Some(c2d) = c2d else {
                self.status = encode_status(Status::Fail2);
                return false;
            };
            for i in 1..NB_CONTROL {
                let v = inv * ((NB_CONTROL - 1 - i) as f64 * f + i as f64 * l);
                if let Ok(p) = c2d.value(v) {
                    center2d = center2d.added(p.xy());
                }
            }
        }
        center2d = center2d.multiplied(1.0 / (nb_edges as usize * (NB_CONTROL - 1)) as f64);

        let center = self.surf.as_ref().unwrap().value(center2d.x(), center2d.y()).xyz();
        let mut pnt3d = Pnt::new(0.0, 0.0, 0.0);
        let mut prev3d = XYZ::new(0.0, 0.0, 0.0);
        let mut cross = XYZ::new(0.0, 0.0, 0.0);
        let mut length = 0.0;
        for j in 1..=nb_edges {
            let (c3d, f, l) = sae.curve3d(&wd.edge(j), true);
            let Some(c3d) = c3d else {
                self.status = encode_status(Status::Fail2);
                return false;
            };
            if precision::is_infinite(f) || precision::is_infinite(l) {
                continue;
            }
            let mut begin = 0;
            if j == 1 {
                begin = 1;
                pnt3d = c3d.value(f).unwrap_or(Pnt::new(0.0, 0.0, 0.0));
                prev3d = pnt3d.xyz().sub(center);
            }
            for i in begin..NB_CONTROL {
                let u = inv * ((NB_CONTROL - 1 - i) as f64 * f + i as f64 * l);
                let pnt = c3d.value(u).unwrap_or(Pnt::new(0.0, 0.0, 0.0));
                let vec = pnt.xyz().sub(center);
                cross = cross.added(prev3d.crossed(vec));
                length += pnt3d.distance(&pnt);
                pnt3d = pnt;
                prev3d = vec;
            }
        }

        let tol = length * self.precision;
        if cross.modulus() < tol {
            let a_face = self.face.as_shape().empty_copied();
            let _ = Builder.add(&a_face, the_wire.as_shape());
            if let (Ok(sprops), Ok(lprops)) = (surface_properties(&a_face, false), linear_properties(&a_face, false)) {
                let new_tol = lprops.mass() * self.precision;
                if sprops.mass().abs() < 0.5 * new_tol {
                    self.status = encode_status(Status::Done1);
                    return true;
                }
            }
        }
        false
    }

    pub fn check_shape_connect(&mut self, shape: &Shape, prec: f64) -> (bool, f64, f64, f64, f64) {
        self.status = encode_status(Status::Fail1);
        if !self.is_loaded() || shape.is_null() {
            return (false, 0.0, 0.0, 0.0, 0.0);
        }
        let sae = ShapeAnalysisEdge::new();
        let (v1, v2) = match shape.shape_type() {
            ShapeEnum::Edge => {
                let e = shape.clone().try_into().ok().unwrap();
                (sae.first_vertex(&e), sae.last_vertex(&e))
            }
            ShapeEnum::Wire => find_bounds(shape),
            _ => return (false, 0.0, 0.0, 0.0, 0.0),
        };
        self.status = encode_status(Status::Done1);
        let p1 = bt::pnt(&v1);
        let p2 = bt::pnt(&v2);
        let wd = self.wire.as_ref().unwrap();
        let vfirst = sae.first_vertex(&wd.edge(1));
        let vlast = sae.last_vertex(&wd.edge(wd.nb_edges()));
        let pf = bt::pnt(&vfirst);
        let pl = bt::pnt(&vlast);

        let tailhead = p1.distance(&pl);
        let tailtail = p2.distance(&pl);
        let headhead = p1.distance(&pf);
        let headtail = p2.distance(&pf);
        let mut dm1 = tailhead;
        let mut dm2 = headtail;
        let mut res1 = 0;
        let mut res2 = 0;
        if tailhead > tailtail {
            res1 = 1;
            dm1 = tailtail;
        }
        if headtail > headhead {
            res2 = 1;
            dm2 = headhead;
        }
        let mut result = res1;
        self.min_3d = dm1.min(dm2);
        self.max_3d = dm1.max(dm2);
        if dm1 > dm2 {
            result = res2 + 2;
        }
        match result {
            1 => self.status = encode_status(Status::Done2),
            2 => self.status = encode_status(Status::Done3),
            3 => self.status = encode_status(Status::Done4),
            _ => {}
        }
        if res1 == 0 {
            self.status |= encode_status(Status::Done5);
        }
        if res2 == 0 {
            self.status |= encode_status(Status::Done6);
        }
        if self.min_3d > self.precision.max(prec) {
            self.status = encode_status(Status::Fail2);
        }
        (self.last_check_status(Status::Done), tailhead, tailtail, headtail, headhead)
    }

    pub fn check_tail(
        &mut self,
        edge1: &Edge,
        edge2: &Edge,
        max_sine: f64,
        max_width: f64,
        max_tolerance: f64,
    ) -> Option<(Edge, Edge, Edge, Edge)> {
        let es = [edge1, edge2];
        if !self.is_ready() || bt::degenerated(edge1) || bt::degenerated(edge2) {
            return None;
        }
        let tol2 = max_width + 0.5 * precision::confusion();
        let tol3 = max_width + precision::confusion();
        let tol4 = max_width + 1.5 * precision::confusion();
        let sq_tol2 = tol2 * tol2;
        let sq_tol3 = tol3 * tol3;
        let sae = ShapeAnalysisEdge::new();
        let (c0, f0, l0) = sae.curve3d(edge1, false);
        let (c1, f1, l1) = sae.curve3d(edge2, false);
        let cs = [c0?, c1?];
        let ls = [[f0, l0], [f1, l1]];
        let vis = [
            usize::from(edge1.as_shape().orientation() != Orientation::Reversed),
            usize::from(edge2.as_shape().orientation() == Orientation::Reversed),
        ];
        let vps = [cs[0].value(ls[0][vis[0]]).ok()?, cs[1].value(ls[1][vis[1]]).ok()?];
        if vps[0].square_distance(&vps[1]) > sq_tol2 {
            return None;
        }

        if max_sine >= 0.0 {
            let sq_max_sine = max_sine * max_sine;
            let mut ds = [XYZ::new(0.0, 0.0, 0.0); 2];
            let mut rev = 0usize;
            for ei in 0..2 {
                let ca = GeomAdaptorCurve::new(&cs[ei]).ok()?;
                if AbscissaPoint::length(&ca, ls[ei][0], ls[ei][1], Some(0.25 * precision::confusion())).unwrap_or(0.0)
                    < 0.5 * precision::confusion()
                {
                    return None;
                }
                let dist = 0.5 * precision::confusion() * (1.0 - 2.0 * vis[ei] as f64);
                let ap = AbscissaPoint::new_tol(0.25 * precision::confusion(), &ca, dist, ls[ei][vis[ei]]).ok()?;
                if !ap.is_done() {
                    return None;
                }
                let mut ps = [XYZ::new(0.0, 0.0, 0.0); 2];
                ps[vis[ei]] = vps[ei].xyz();
                ps[1 - vis[ei]] = cs[ei].value(ap.parameter().ok()?).ok()?.xyz();
                ds[ei] = ps[1].sub(ps[0]);
                let dn = ds[ei].modulus();
                if dn < 0.1 * precision::confusion() {
                    return None;
                }
                ds[ei] = ds[ei].multiplied(1.0 / dn);
                rev ^= vis[ei];
            }
            if rev != 0 {
                ds[0] = ds[0].multiplied(-1.0);
            }
            if ds[0].dot(ds[1]) < 0.0 || ds[0].crossed(ds[1]).square_modulus() > sq_max_sine {
                return None;
            }
        }

        let mut ps = [Pnt::new(0.0, 0.0, 0.0); 2];
        let mut params1 = [0.0; 2];
        let mut params2 = [0.0; 2];
        let mut dists = [0.0; 2];
        let mut is_wholes = [true, true];
        for ei in 0..2 {
            let mut param1 = ls[ei][vis[ei]];
            params1[ei] = ls[ei][1 - vis[ei]];
            ps[ei] = cs[ei].value(params1[ei]).ok()?;
            let (d, p2, _) = project_clamped(&cs[1 - ei], ls[1 - ei][0], ls[1 - ei][1], &ps[ei], 0.25 * precision::confusion());
            dists[ei] = d;
            params2[ei] = p2;
            if dists[ei] <= tol2 {
                continue;
            }
            is_wholes[ei] = false;
            loop {
                let param = (param1 + params1[ei]) * 0.5;
                ps[ei] = cs[ei].value(param).ok()?;
                let (d, p2, _) = project_clamped(&cs[1 - ei], ls[1 - ei][0], ls[1 - ei][1], &ps[ei], 0.25 * precision::confusion());
                params2[ei] = p2;
                if d <= tol2 {
                    param1 = param;
                } else {
                    params1[ei] = param;
                    if d <= tol3 {
                        break;
                    }
                }
            }
        }

        for ei in 0..2 {
            let param1 = ls[ei][vis[ei]];
            let param2 = params1[ei];
            let step_l = (param2 - param1) / 23.0;
            for step_n in 1..23 {
                let param = param1 + step_n as f64 * step_l;
                let p = cs[ei].value(param).ok()?;
                let (d, _, _) = project_clamped(&cs[1 - ei], ls[1 - ei][0], ls[1 - ei][1], &p, 0.25 * precision::confusion());
                if d > tol4 {
                    return None;
                }
            }
        }

        if is_wholes[0] && is_wholes[1] && ps[0].square_distance(&ps[1]) <= sq_tol3 {
            return Some((edge1.clone(), Edge::default(), edge2.clone(), Edge::default()));
        }

        let mut fi = 0;
        if is_wholes[0] || is_wholes[1] {
            fi = usize::from(!is_wholes[0]);
            if dists[1 - fi] < dists[fi] && is_wholes[1 - fi] {
                fi = 1 - fi;
            }
        }
        let mut params = [0.0; 2];
        params[fi] = params1[fi];
        params[1 - fi] = params2[fi];

        let mut out = [(Edge::default(), Edge::default()), (Edge::default(), Edge::default())];
        let mut results = [1i32, 1i32];
        for ei in 0..2 {
            if (params[ei] - ls[ei][1 - vis[ei]]).abs() <= precision::p_confusion() {
                results[ei] = 2;
                out[ei].0 = es[ei].clone();
            } else if (params[ei] - ls[ei][vis[ei]]).abs() <= precision::p_confusion() {
                results[ei] = 0;
            }
        }
        let b = Builder;
        for ei in 0..2 {
            if results[ei] != 1 {
                continue;
            }
            let mut fe = es[ei].clone();
            fe.set_orientation(Orientation::Forward);
            let mut satpp = TransferParametersProj::from_edge_face(&fe, &Face::default());
            satpp.set_max_tolerance(max_tolerance);
            let split_v = b.make_vertex(&cs[ei].value(params[ei]).ok()?, precision::confusion());
            let mut split_v_rev = split_v.clone();
            split_v_rev.set_orientation(Orientation::Reversed);
            let null = Shape::default();
            let e_parts = [
                ShapeBuildEdge.copy_replace_vertices(&fe, &null, split_v_rev.as_shape()),
                ShapeBuildEdge.copy_replace_vertices(&fe, split_v.as_shape(), &null),
            ];
            ShapeBuildEdge.copy_pcurves(&e_parts[0], &fe);
            ShapeBuildEdge.copy_pcurves(&e_parts[1], &fe);
            let _ = b.same_range(&e_parts[0], false);
            let _ = b.same_range(&e_parts[1], false);
            let _ = b.same_parameter(&e_parts[0], false);
            let _ = b.same_parameter(&e_parts[1], false);
            satpp.transfer_range(&e_parts[0], ls[ei][0], params[ei], false);
            satpp.transfer_range(&e_parts[1], params[ei], ls[ei][1], false);
            let m_other = linear_properties(e_parts[1 - vis[ei]].as_shape(), false).map(|p| p.mass()).unwrap_or(0.0);
            if m_other <= precision::confusion() {
                results[ei] = 2;
                out[ei].0 = es[ei].clone();
            } else {
                let m_this = linear_properties(e_parts[vis[ei]].as_shape(), false).map(|p| p.mass()).unwrap_or(0.0);
                if m_this <= precision::confusion() {
                    results[ei] = 0;
                } else {
                    out[ei] = (e_parts[0].clone(), e_parts[1].clone());
                }
            }
        }
        if results[0] + results[1] != 0 {
            Some((out[0].0.clone(), out[0].1.clone(), out[1].0.clone(), out[1].1.clone()))
        } else {
            None
        }
    }
}

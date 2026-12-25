//! Port of `ShapeAnalysis_Edge.{hxx,cxx}`.

use std::ops::Sub;
use std::sync::Arc;

use occt_brepadaptor::{BRepAdaptorCurve, CurveOnSurface};
use occt_brepbuilder2::gcpnts::abscissa::AbscissaPoint;
use occt_extrema2::brep_extrema::DistShapeShape;
use occt_geom::geom2d::{Curve2d, GeomCurve2d, HCurve2d};
use occt_geom::Geom2dAdaptorCurve;
use occt_geom::{GeomAdaptorCurve, GeomAdaptorSurface, GeomCurve, GeomSurface, HCurve, HSurface, Surface};
use occt_gp::{Pnt, Pnt2d, precision, Vec2d};
use occt_topo::brep::tool as bt;
use occt_topo::top_exp;
use occt_topo::topods::{Edge, Face, Vertex};
use occt_topo::{Builder, Location, Orientation};

use crate::shape_extend::{decode_status, encode_status, Status};

/// `ShapeAnalysis_Edge`: edge geometry queries and consistency checks.
#[derive(Clone, Copy, Debug, Default)]
pub struct ShapeAnalysisEdge {
    status: i32,
}

impl ShapeAnalysisEdge {
    pub fn new() -> Self {
        Self { status: 0 }
    }

    pub fn status(&self, status: Status) -> bool {
        decode_status(self.status, status)
    }

    pub fn status_flags(&self) -> i32 {
        self.status
    }

    pub fn bound_uv_face(&self, edge: &Edge, face: &Face) -> Option<(Pnt2d, Pnt2d)> {
        let (s, l) = bt::surface(face);
        self.bound_uv(edge, s.as_ref()?, &l)
    }

    pub fn bound_uv(&self, edge: &Edge, surface: &HSurface, location: &Location) -> Option<(Pnt2d, Pnt2d)> {
        let (c2d, uf, ul) = self.pcurve(edge, surface, location, true);
        let c2d = c2d?;
        Some((c2d.value(uf).ok()?, c2d.value(ul).ok()?))
    }

    pub fn has_curve3d(&self, edge: &Edge) -> bool {
        if edge.as_shape().is_null() {
            return false;
        }
        let (c3d, _, _, _) = bt::curve(edge);
        c3d.is_some()
    }

    pub fn curve3d(&self, edge: &Edge, orient: bool) -> (Option<HCurve>, f64, f64) {
        let (mut c3d, loc, mut cf, mut cl) = bt::curve(edge);
        if let Some(c) = c3d.take() {
            if !loc.is_identity() {
                if let Ok(tc) = c.transformed(loc.transformation()) {
                    cf = tc.transformed_parameter(cf, loc.transformation());
                    cl = tc.transformed_parameter(cl, loc.transformation());
                    c3d = Some(Arc::new(tc));
                } else {
                    c3d = Some(c);
                }
            } else {
                c3d = Some(c);
            }
        }
        if orient && edge.as_shape().orientation() == Orientation::Reversed {
            std::mem::swap(&mut cf, &mut cl);
        }
        (c3d, cf, cl)
    }

    pub fn is_closed3d(&self, edge: &Edge) -> bool {
        let (c3d, _, _, _) = bt::curve(edge);
        let Some(c3d) = c3d else { return false };
        if !c3d.is_closed() {
            return false;
        }
        self.first_vertex(edge).as_shape().is_same(self.last_vertex(edge).as_shape())
    }

    pub fn has_pcurve_face(&self, edge: &Edge, face: &Face) -> bool {
        let (s, l) = bt::surface(face);
        match s {
            Some(s) => self.has_pcurve(edge, &s, &l),
            None => false,
        }
    }

    pub fn has_pcurve(&self, edge: &Edge, surface: &HSurface, location: &Location) -> bool {
        let (c2d, _, _, _) = bt::curve_on_surface_sl(edge, Some(surface), location);
        c2d.is_some()
    }

    pub fn pcurve_face(&self, edge: &Edge, face: &Face, orient: bool) -> (Option<HCurve2d>, f64, f64) {
        let (s, l) = bt::surface(face);
        match s {
            Some(s) => self.pcurve(edge, &s, &l, orient),
            None => (None, 0.0, 0.0),
        }
    }

    pub fn pcurve(&self, edge: &Edge, surface: &HSurface, location: &Location, orient: bool) -> (Option<HCurve2d>, f64, f64) {
        let (c2d, mut cf, mut cl, _) = bt::curve_on_surface_sl(edge, Some(surface), location);
        if orient && edge.as_shape().orientation() == Orientation::Reversed {
            std::mem::swap(&mut cf, &mut cl);
        }
        (c2d, cf, cl)
    }

    pub fn is_seam_face(&self, edge: &Edge, face: &Face) -> bool {
        bt::is_closed_on_face(edge, face)
    }

    pub fn is_seam(&self, edge: &Edge, surface: &HSurface, location: &Location) -> bool {
        bt::is_closed_on_surface(edge, Some(surface), location)
    }

    pub fn first_vertex(&self, edge: &Edge) -> Vertex {
        if edge.as_shape().orientation() == Orientation::Reversed {
            let mut v = top_exp::last_vertex(edge, false);
            v.reverse();
            v
        } else {
            top_exp::first_vertex(edge, false)
        }
    }

    pub fn last_vertex(&self, edge: &Edge) -> Vertex {
        if edge.as_shape().orientation() == Orientation::Reversed {
            let mut v = top_exp::first_vertex(edge, false);
            v.reverse();
            v
        } else {
            top_exp::last_vertex(edge, false)
        }
    }

    pub fn get_end_tangent2d_face(&self, edge: &Edge, face: &Face, at_end: bool, dparam: f64) -> Option<(Pnt2d, Vec2d)> {
        let (s, l) = bt::surface(face);
        self.get_end_tangent2d(edge, s.as_ref()?, &l, at_end, dparam)
    }

    pub fn get_end_tangent2d(
        &self,
        edge: &Edge,
        s: &HSurface,
        l: &Location,
        at_end: bool,
        dparam: f64,
    ) -> Option<(Pnt2d, Vec2d)> {
        let (c2d, cf, cl) = self.pcurve(edge, s, l, true);
        let c2d = c2d?;
        let mut pnt = Pnt2d::new(0.0, 0.0);
        let mut v = Vec2d::new(0.0, 0.0);
        let mut dpnew = dparam;
        let pc2 = precision::p_confusion() * precision::p_confusion();

        if dpnew > precision::confusion() {
            let delta = (cl - cf) * dpnew;
            if delta.abs() < precision::p_confusion() {
                dpnew = 0.0;
            } else {
                if at_end {
                    let par1 = cl;
                    let par2 = cl - delta;
                    pnt = c2d.d0(par1).ok()?;
                    let ptmp = c2d.d0(par2).ok()?;
                    v = Vec2d::from_xy(pnt.xy().sub(ptmp.xy()));
                } else {
                    let par1 = cf;
                    let par2 = cf + delta;
                    pnt = c2d.d0(par1).ok()?;
                    let ptmp = c2d.d0(par2).ok()?;
                    v = Vec2d::from_xy(ptmp.xy().sub(pnt.xy()));
                }
                if v.square_magnitude() < pc2 {
                    dpnew = 0.0;
                }
            }
        }

        if dpnew <= precision::confusion() {
            let par = if at_end { cl } else { cf };
            let d1 = c2d.d1(par).ok()?;
            pnt = d1.p;
            v = d1.d1;
            if v.square_magnitude() < pc2 {
                let d2 = c2d.d2(par).ok()?;
                pnt = d2.p;
                v = d2.d2;
                if v.square_magnitude() < pc2 {
                    let d3 = c2d.d3(par).ok()?;
                    pnt = d3.p;
                    v = d3.d3;
                    if v.square_magnitude() < pc2 {
                        let p2 = c2d.d0(if at_end { cf } else { cl }).ok()?;
                        v = Vec2d::from_xy(p2.xy().sub(pnt.xy()));
                        if v.square_magnitude() < pc2 {
                            return None;
                        }
                    }
                }
            }
            if edge.as_shape().orientation() == Orientation::Reversed {
                v.reverse();
            }
        }
        Some((pnt, v))
    }

    pub fn check_curve3d_with_pcurve_face(&mut self, edge: &Edge, face: &Face) -> bool {
        let (s, l) = bt::surface(face);
        match s {
            Some(s) => self.check_curve3d_with_pcurve(edge, &s, &l),
            None => {
                self.status = encode_status(Status::Fail1);
                false
            }
        }
    }

    pub fn check_curve3d_with_pcurve(&mut self, edge: &Edge, surface: &HSurface, location: &Location) -> bool {
        self.status = encode_status(Status::Ok);
        if matches!(surface.as_ref(), Surface::Plane(_)) {
            return false;
        }
        let (c2d, f2d, l2d) = self.pcurve(edge, surface, location, false);
        let Some(c2d) = c2d else {
            self.status |= encode_status(Status::Fail1);
            return false;
        };
        let (c3d, f3d, l3d) = self.curve3d(edge, false);
        let Some(c3d) = c3d else {
            self.status |= encode_status(Status::Fail2);
            return false;
        };
        let fv = self.first_vertex(edge);
        let lv = self.last_vertex(edge);
        if fv.as_shape().is_null() || lv.as_shape().is_null() {
            return false;
        }
        let preci1 = bt::tolerance_vertex(&fv);
        let preci2 = bt::tolerance_vertex(&lv);
        let (Ok(p2d1), Ok(p2d2)) = (c2d.value(f2d), c2d.value(l2d)) else {
            return false;
        };
        let (Ok(p1a), Ok(p1b)) = (c3d.value(f3d), c3d.value(l3d)) else {
            return false;
        };
        let (Ok(mut p2a), Ok(mut p2b)) = (surface.value(p2d1.x(), p2d1.y()), surface.value(p2d2.x(), p2d2.y())) else {
            return false;
        };
        p2a.transform(location.transformation());
        p2b.transform(location.transformation());
        self.check_points(&p1a, &p1b, &p2a, &p2b, preci1, preci2)
    }

    pub fn check_points(&mut self, p1a: &Pnt, p1b: &Pnt, p2a: &Pnt, p2b: &Pnt, preci1: f64, preci2: f64) -> bool {
        self.status = encode_status(Status::Ok);
        if p1a.square_distance(p2a) <= preci1 * preci1 && p1b.square_distance(p2b) <= preci2 * preci2 {
            false
        } else {
            if p1a.distance(p2b) + p1b.distance(p2a) < p1a.distance(p2a) + p1b.distance(p2b) {
                self.status |= encode_status(Status::Done1);
            }
            true
        }
    }

    pub fn check_vertices_with_curve3d(&mut self, edge: &Edge, preci: f64, vtx: i32) -> bool {
        self.status = encode_status(Status::Ok);
        let v1 = self.first_vertex(edge);
        let v2 = self.last_vertex(edge);
        let p1v = bt::pnt(&v1);
        let p2v = bt::pnt(&v2);
        let (c3d, cf, cl) = self.curve3d(edge, true);
        let Some(c3d) = c3d else {
            self.status |= encode_status(Status::Fail1);
            return false;
        };
        if vtx != 2 {
            if let Ok(p13d) = c3d.value(cf) {
                let tol = if preci < 0.0 { bt::tolerance_vertex(&v1) } else { preci };
                if p1v.distance(&p13d) > tol {
                    self.status |= encode_status(Status::Done1);
                }
            }
        }
        if vtx != 1 {
            if let Ok(p23d) = c3d.value(cl) {
                let tol = if preci < 0.0 { bt::tolerance_vertex(&v2) } else { preci };
                if p2v.distance(&p23d) > tol {
                    self.status |= encode_status(Status::Done2);
                }
            }
        }
        self.status(Status::Done)
    }

    pub fn check_vertices_with_pcurve_face(&mut self, edge: &Edge, face: &Face, preci: f64, vtx: i32) -> bool {
        let (s, l) = bt::surface(face);
        match s {
            Some(s) => self.check_vertices_with_pcurve(edge, &s, &l, preci, vtx),
            None => {
                self.status = encode_status(Status::Fail1);
                false
            }
        }
    }

    pub fn check_vertices_with_pcurve(
        &mut self,
        edge: &Edge,
        surf: &HSurface,
        loc: &Location,
        preci: f64,
        vtx: i32,
    ) -> bool {
        self.status = encode_status(Status::Ok);
        let v1 = self.first_vertex(edge);
        let v2 = self.last_vertex(edge);
        let p1v = bt::pnt(&v1);
        let p2v = bt::pnt(&v2);
        let (c2d, cf, cl) = self.pcurve(edge, surf, loc, true);
        let Some(c2d) = c2d else {
            self.status |= encode_status(Status::Fail1);
            return false;
        };
        if vtx != 2 {
            if let Ok(p1uv) = c2d.value(cf) {
                if let Ok(mut p12d) = surf.value(p1uv.x(), p1uv.y()) {
                    if !loc.is_identity() {
                        p12d.transform(loc.transformation());
                    }
                    let tol = if preci < 0.0 { bt::tolerance_vertex(&v1) } else { preci };
                    if p1v.distance(&p12d) > tol {
                        self.status |= encode_status(Status::Done1);
                    }
                }
            }
        }
        if vtx != 1 {
            if let Ok(p2uv) = c2d.value(cl) {
                if let Ok(mut p22d) = surf.value(p2uv.x(), p2uv.y()) {
                    if !loc.is_identity() {
                        p22d.transform(loc.transformation());
                    }
                    let tol = if preci < 0.0 { bt::tolerance_vertex(&v2) } else { preci };
                    if p2v.distance(&p22d) > tol {
                        self.status |= encode_status(Status::Done2);
                    }
                }
            }
        }
        self.status(Status::Done)
    }

    fn check_vertex_tol_impl(&mut self, edge: &Edge, face: Option<&Face>, check_all: bool) -> (bool, f64, f64) {
        let mut status = encode_status(Status::Ok);
        let v1 = self.first_vertex(edge);
        let v2 = self.last_vertex(edge);
        if v1.as_shape().is_null() || v2.as_shape().is_null() {
            self.status = status | encode_status(Status::Fail1);
            return (false, 0.0, 0.0);
        }
        let old1 = bt::tolerance_vertex(&v1);
        let old2 = bt::tolerance_vertex(&v2);
        let pnt1 = bt::pnt(&v1);
        let pnt2 = bt::pnt(&v2);

        let mut toler1 = 0.0_f64;
        let mut toler2 = 0.0_f64;
        let (c3d, a, b) = self.curve3d(edge, true);
        if let Some(c3d) = c3d {
            if let (Ok(pa), Ok(pb)) = (c3d.value(a), c3d.value(b)) {
                toler1 = pnt1.square_distance(&pa);
                toler2 = pnt2.square_distance(&pb);
            }
        } else if !bt::degenerated(edge) {
            status |= encode_status(Status::Fail2);
        }

        if check_all {
            if let Some(te) = edge.tshape().and_then(|t| t.edge_data()) {
                for cr in &te.curves {
                    if !cr.is_gcurve() || !cr.is_curve_on_surface() {
                        continue;
                    }
                    let (Some(s), l) = (cr.surface().cloned(), edge.as_shape().location().multiplied(cr.location())) else {
                        continue;
                    };
                    let (pc, pa_u, pb_u) = self.pcurve(edge, &s, &l, true);
                    if let Some(pc) = pc {
                        if let (Ok(p1), Ok(p2)) = (pc.value(pa_u), pc.value(pb_u)) {
                            if let (Ok(mut p1_3), Ok(mut p2_3)) = (s.value(p1.x(), p1.y()), s.value(p2.x(), p2.y())) {
                                p1_3.transform(l.transformation());
                                p2_3.transform(l.transformation());
                                toler1 = toler1.max(pnt1.square_distance(&p1_3));
                                toler2 = toler2.max(pnt2.square_distance(&p2_3));
                            }
                        }
                    }
                }
            }
        } else if let Some(face) = face {
            if !face.as_shape().is_null() {
                let (s, l) = bt::surface(face);
                if let Some(s) = s {
                    let (pc, pa_u, pb_u) = self.pcurve(edge, &s, &l, true);
                    if let Some(pc) = pc {
                        if let (Ok(p1), Ok(p2)) = (pc.value(pa_u), pc.value(pb_u)) {
                            if let (Ok(mut p1_3), Ok(mut p2_3)) = (s.value(p1.x(), p1.y()), s.value(p2.x(), p2.y())) {
                                p1_3.transform(l.transformation());
                                p2_3.transform(l.transformation());
                                toler1 = toler1.max(pnt1.square_distance(&p1_3));
                                toler2 = toler2.max(pnt2.square_distance(&p2_3));
                            }
                        }
                    } else {
                        status |= encode_status(Status::Fail3);
                    }
                }
            }
        }

        let tole = bt::tolerance_edge(edge);
        toler1 = (1.0000001 * toler1.sqrt()).max(tole);
        toler2 = (1.0000001 * toler2.sqrt()).max(tole);
        if toler1 > old1 {
            status |= encode_status(Status::Done1);
        }
        if toler2 > old2 {
            status |= encode_status(Status::Done2);
        }
        self.status = status;
        (self.status(Status::Done), toler1, toler2)
    }

    pub fn check_vertex_tolerance_face(&mut self, edge: &Edge, face: &Face) -> (bool, f64, f64) {
        self.check_vertex_tol_impl(edge, Some(face), false)
    }

    pub fn check_vertex_tolerance(&mut self, edge: &Edge) -> (bool, f64, f64) {
        self.check_vertex_tol_impl(edge, None, true)
    }

    pub fn check_same_parameter(&mut self, edge: &Edge, nb_control: i32) -> (bool, f64) {
        self.check_same_parameter_face(edge, &Face::default(), nb_control)
    }

    pub fn check_same_parameter_face(&mut self, edge: &Edge, face: &Face, nb_control: i32) -> (bool, f64) {
        self.status = encode_status(Status::Ok);
        let mut maxdev = 0.0_f64;
        if bt::degenerated(edge) {
            return (false, maxdev);
        }
        let same_parameter = bt::same_parameter(edge);
        let (c3d_opt, curve_loc, mut a_first, mut a_last) = bt::curve(edge);
        let Some(mut c3d) = c3d_opt else {
            self.status |= encode_status(Status::Fail1);
            return (false, maxdev);
        };
        if !curve_loc.is_identity() {
            if let Ok(tc) = c3d.transformed(curve_loc.transformation()) {
                a_first = tc.transformed_parameter(a_first, curve_loc.transformation());
                a_last = tc.transformed_parameter(a_last, curve_loc.transformation());
                c3d = Arc::new(tc);
            }
        }
        let Ok(gac) = GeomAdaptorCurve::with_bounds(&c3d, a_first, a_last) else {
            self.status |= encode_status(Status::Fail2);
            return (false, maxdev);
        };

        let (face_surf, face_loc) = if !face.as_shape().is_null() {
            bt::surface(face)
        } else {
            (None, Location::default())
        };

        let mut is_pcurve_found = false;
        let mut i = 1;
        loop {
            let Some((pc_opt, s_opt, loc, f, l)) = bt::curve_on_surface_index(edge, i) else { break };
            i += 1;
            let (Some(pc), Some(s)) = (pc_opt, s_opt) else {
                break;
            };
            if let Some(fs) = &face_surf {
                if !Arc::ptr_eq(fs, &s) || face_loc != loc {
                    continue;
                }
            }
            is_pcurve_found = true;
            let st = if loc.is_identity() {
                s
            } else {
                match s.transformed(loc.transformation()) {
                    Ok(t) => Arc::new(t),
                    Err(_) => {
                        self.status |= encode_status(Status::Fail2);
                        continue;
                    }
                }
            };
            if let (Ok(ghpc), Ok(gahs)) = (Geom2dAdaptorCurve::with_bounds(&pc, f, l), GeomAdaptorSurface::new(&st)) {
                let acs = CurveOnSurface::new(
                    occt_brepadaptor::Curve2dAdaptor::Geom(ghpc),
                    occt_brepadaptor::SurfaceAdaptor::Geom(gahs),
                );
                let ok = acs
                    .map(|acs| validate_edge_approx(&gac, &acs, same_parameter, (nb_control - 1).max(1), &mut maxdev))
                    .unwrap_or(false);
                if !ok {
                    self.status |= encode_status(Status::Fail2);
                }
            } else {
                self.status |= encode_status(Status::Fail2);
            }
        }

        if !is_pcurve_found {
            if let Some(fs) = &face_surf {
                if let Ok((Some(pc), _, _)) = bt::curve_on_plane(edge, Some(fs), &face_loc) {
                    let st = if face_loc.is_identity() {
                        fs.clone()
                    } else {
                        fs.transformed(face_loc.transformation()).map(Arc::new).unwrap_or_else(|_| fs.clone())
                    };
                    if let (Ok(ghpc), Ok(gahs)) =
                        (Geom2dAdaptorCurve::with_bounds(&pc, a_first, a_last), GeomAdaptorSurface::new(&st))
                    {
                        let acs = CurveOnSurface::new(
                            occt_brepadaptor::Curve2dAdaptor::Geom(ghpc),
                            occt_brepadaptor::SurfaceAdaptor::Geom(gahs),
                        );
                        let ok = acs
                            .map(|acs| validate_edge_approx(&gac, &acs, same_parameter, (nb_control - 1).max(1), &mut maxdev))
                            .unwrap_or(false);
                        if !ok {
                            self.status |= encode_status(Status::Fail2);
                        }
                    }
                }
            }
        }

        if maxdev > bt::tolerance_edge(edge) {
            self.status |= encode_status(Status::Done1);
        }
        if !same_parameter {
            self.status |= encode_status(Status::Done2);
        }
        (self.status(Status::Done), maxdev)
    }

    pub fn check_overlapping(&mut self, edge1: &Edge, edge2: &Edge, tol_overlap: &mut f64, domain_dist: f64) -> bool {
        let mut is_overlap;
        let Ok(ac1) = BRepAdaptorCurve::new(edge1) else { return false };
        let Ok(ac2) = BRepAdaptorCurve::new(edge2) else { return false };
        let len1 = abscissa_length_brep(&ac1);
        let len2 = abscissa_length_brep(&ac2);
        let (first_edge, sec_edge) = if len1 >= len2 { (edge2, edge1) } else { (edge1, edge2) };
        let length = len1.min(len2);
        let step = length / 2.0;
        is_overlap = is_overlap_part_edges(first_edge, sec_edge, *tol_overlap, step, 0.0, length);
        if is_overlap {
            self.status |= encode_status(Status::Done3);
            return true;
        }
        if domain_dist == 0.0 {
            return false;
        }

        let domain_tol = if domain_dist > length { length } else { domain_dist };
        let mut min_dist = DistShapeShape::default();
        min_dist.set_deflection(*tol_overlap);
        min_dist.load_s1(first_edge.as_shape());
        min_dist.load_s2(sec_edge.as_shape());
        let mut res_tol = *tol_overlap;
        if min_dist.perform().is_ok() && min_dist.is_done() {
            res_tol = min_dist.value().unwrap_or(*tol_overlap);
            if res_tol >= *tol_overlap {
                return false;
            }
            let nb_sol = min_dist.nb_solution();
            let mut i = 1;
            while i <= nb_sol && !is_overlap {
                let st1 = min_dist.support_type_shape1(i).ok();
                let length_p = match st1 {
                    Some(occt_extrema2::brep_extrema::SupportType::IsVertex) => {
                        let sup = min_dist.support_on_shape1(i).ok();
                        let (v1, _) = top_exp::vertices(first_edge, true);
                        if sup.as_ref().is_some_and(|s| s.is_same(v1.as_shape())) {
                            0.0
                        } else {
                            length
                        }
                    }
                    Some(occt_extrema2::brep_extrema::SupportType::IsOnEdge) => {
                        let param1 = min_dist.par_on_edge_s1(i).unwrap_or(0.0);
                        let (a_first, _) = bt::range(first_edge);
                        if let Ok(an_ad) = BRepAdaptorCurve::new(first_edge) {
                            abscissa_length_brep_range(&an_ad, a_first, param1)
                        } else {
                            0.0
                        }
                    }
                    _ => {
                        i += 1;
                        continue;
                    }
                };
                let mut start_length = length_p - domain_tol / 2.0;
                if start_length < 0.0 {
                    start_length = 0.0;
                }
                let mut end_length = length_p + domain_tol / 2.0;
                if end_length > length {
                    end_length = length;
                    start_length = end_length - domain_tol;
                }
                let step = (end_length - start_length) / 5.0;
                is_overlap = is_overlap_part_edges(first_edge, sec_edge, *tol_overlap, step, start_length, end_length);
                i += 1;
            }
        }
        if is_overlap {
            self.status |= encode_status(Status::Done4);
        }
        *tol_overlap = res_tol;
        is_overlap
    }

    pub fn check_pcurve_range(the_first: f64, the_last: f64, the_pc: &HCurve2d) -> bool {
        let eps = precision::p_confusion();
        let mut is_valid = true;
        let mut is_periodic = the_pc.is_periodic();
        let mut a_period = precision::REAL_LAST;
        if is_periodic {
            a_period = the_pc.period().unwrap_or(precision::REAL_LAST);
        }
        let mut fp = the_pc.first_parameter();
        let mut lp = the_pc.last_parameter();
        if let Curve2d::Trimmed(t) = the_pc.as_ref() {
            fp = t.basis_curve().first_parameter();
            lp = t.basis_curve().last_parameter();
            is_periodic = t.basis_curve().is_periodic();
            if is_periodic {
                a_period = t.basis_curve().period().unwrap_or(precision::REAL_LAST);
            }
        }
        #[allow(clippy::if_same_then_else)]
        if is_periodic && (the_last - the_first > a_period + eps) {
            is_valid = false;
        } else if !is_periodic && (the_first < fp - eps || the_last > lp + eps) {
            is_valid = false;
        }
        is_valid
    }
}

/// Faithful port of `BRepLib_ValidateEdge::Process()` (approximate mode used by
/// `ShapeAnalysis_Edge::CheckSameParameter`).
fn validate_edge_approx(
    c3d: &GeomAdaptorCurve,
    acs: &CurveOnSurface,
    same_parameter: bool,
    nb_intervals: i32,
    maxdev: &mut f64,
) -> bool {
    let f = c3d.first_parameter();
    let l = c3d.last_parameter();
    let f2 = acs.first_parameter();
    let l2 = acs.last_parameter();
    let nb = nb_intervals.max(1);
    let mut tol = 0.0_f64;
    let mut any_ok = false;

    for i in 0..=nb {
        let u = ((nb - i) as f64 * f + i as f64 * l) / nb as f64;
        let u2 = if same_parameter {
            u
        } else {
            ((nb - i) as f64 * f2 + i as f64 * l2) / nb as f64
        };
        let (Ok(p1), Ok(p2)) = (c3d.d0(u), acs.d0(u2)) else {
            return false;
        };
        let d2 = p1.square_distance(&p2);
        if d2 > tol {
            tol = d2;
        }
        any_ok = true;
    }
    if any_ok {
        let d = tol.sqrt() * 1.00001;
        if d > *maxdev {
            *maxdev = d;
        }
    }
    any_ok
}

struct _Unused;

fn abscissa_length_brep(c: &BRepAdaptorCurve) -> f64 {
    let e = c.edge();
    let (Some(c3d), _, f, l) = bt::curve(e) else { return 0.0 };
    let Ok(gac) = GeomAdaptorCurve::with_bounds(&c3d, f, l) else { return 0.0 };
    AbscissaPoint::length(&gac, f, l, None).unwrap_or(0.0)
}

fn abscissa_length_brep_range(c: &BRepAdaptorCurve, u1: f64, u2: f64) -> f64 {
    let e = c.edge();
    let (Some(c3d), _, f, l) = bt::curve(e) else { return 0.0 };
    let Ok(gac) = GeomAdaptorCurve::with_bounds(&c3d, f, l) else { return 0.0 };
    AbscissaPoint::length(&gac, u1, u2, None).unwrap_or(0.0)
}

fn is_overlap_part_edges(
    first_edge: &Edge,
    sec_edge: &Edge,
    tolerance: f64,
    step: f64,
    start_length: f64,
    end_length: f64,
) -> bool {
    if step <= 0.0 {
        return true;
    }
    let Ok((Some(c3d), f, l)) = bt::curve_transformed(first_edge) else { return false };
    let Ok(gac) = GeomAdaptorCurve::with_bounds(&c3d, f, l) else { return false };
    let mut min_dist = DistShapeShape::default();
    min_dist.load_s1(sec_edge.as_shape());

    let mut a_s = start_length;
    while a_s <= end_length {
        let a_point = if a_s <= precision::confusion() {
            let v1 = top_exp::first_vertex(first_edge, true);
            bt::pnt(&v1)
        } else {
            let ap = AbscissaPoint::new_tol(precision::confusion(), &gac, a_s, f);
            match ap {
                Ok(ap) if ap.is_done() => match ap.parameter().ok().and_then(|u| gac.d0(u).ok()) {
                    Some(p) => p,
                    None => {
                        a_s += step / 2.0;
                        continue;
                    }
                },
                _ => {
                    a_s += step / 2.0;
                    continue;
                }
            }
        };
        let v = Builder.make_vertex(&a_point, precision::confusion());
        min_dist.load_s2(v.as_shape());
        if min_dist.perform().is_ok() && min_dist.is_done() && min_dist.value().unwrap_or(0.0) >= tolerance {
            return false;
        }
        a_s += step / 2.0;
    }
    true
}

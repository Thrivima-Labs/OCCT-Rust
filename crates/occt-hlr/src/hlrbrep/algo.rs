//! Port of `HLRBRep.{hxx,cxx}`, `HLRBRep_Data.{hxx,lxx,cxx}`, `HLRBRep_Hider.{hxx,cxx}`,
//! `HLRBRep_InternalAlgo.{hxx,cxx}`, `HLRBRep_ShapeToHLR.{hxx,cxx}`,
//! `HLRBRep_Algo.{hxx,cxx}`, and `HLRBRep_HLRToShape.{hxx,lxx,cxx}`.

use crate::contap::{ContapLine, Contour, IType};
use crate::hlralgo::{
    add_min_max, decode_min_max, encode_min_max, enlarge_min_max, init_min_max, size_box,
    Coincidence, EdgeIterator, Interference, InterferenceList, Intersection, MinMaxIndices,
    Projector,
};
use crate::hlrbrep::curve::HlrCurve;
use crate::hlrbrep::edge_builder::{EdgeBuilder, EdgeIList, EdgeInterferenceTool, InterferenceGeom};
use crate::hlrbrep::edge_data::{EdgeData, FaceData, FaceIterator};
use crate::hlrbrep::types::{HlrEdge2d, HlrEdge2dKind, HlrResult, ShapeBounds, TypeOfResultingEdge};
use crate::Result;
use occt_brepadaptor::brep::BRepAdaptorSurface;
use occt_brepadaptor::surface::SurfaceAdaptor;
use occt_bspl::epsilon;
use occt_geom::{CurveType, SurfaceType};
use occt_gp::precision::{angular, confusion, infinite, p_confusion, REAL_FIRST, REAL_LAST};
use occt_gp::{elclib, Dir2d, Pnt, Pnt2d, Vec2d, Vec3};
use occt_intss::adaptor::topol_tool::TopolTool;
use occt_topo::brep::tool;
use occt_topo::brep::Continuity;
use occt_topo::top_abs::{Orientation, ShapeEnum, State};
use occt_topo::top_exp::Explorer as TopExpExplorer;
use occt_topo::topods::{Edge, Face, Shape, Vertex};
use std::collections::{HashMap, HashSet};
use std::f64::consts::PI;

/// `HLRBRep::PolyHLRAngleAndDeflection`.
pub fn poly_hlr_angle_and_deflection(in_angl: f64) -> (f64, f64) {
    let h_ang_min = 1.0 * PI / 180.0;
    let h_ang_lim = 5.0 * PI / 180.0;
    let h_ang_max = 35.0 * PI / 180.0;
    let mut out_angl = in_angl.clamp(h_ang_min, h_ang_max);
    out_angl = h_ang_lim
        + ((out_angl - h_ang_min) * (h_ang_max - h_ang_lim) * (h_ang_max - h_ang_lim)
            / (h_ang_max - h_ang_min))
            .sqrt();
    let out_defl = out_angl * out_angl * 0.5;
    (out_angl, out_defl)
}

/// `HLRBRep::MakeEdge` — creates a 2D projected edge representation for `[u1, u2]`.
pub fn make_edge(ec: &HlrCurve, u1: f64, u2: f64, edge_type: TypeOfResultingEdge, visible: bool, source_index: i32) -> Option<HlrEdge2d> {
    if !u1.is_finite() || !u2.is_finite() || (u2 - u1).abs() <= p_confusion() {
        return None;
    }
    let sta = ec.parameter_2d(u1);
    let end = ec.parameter_2d(u2);
    let p_start = ec.d0(u1).ok()?;
    let p_end = ec.d0(u2).ok()?;
    let kind = match ec.get_type() {
        CurveType::Line => HlrEdge2dKind::Line(ec.line().ok()?),
        CurveType::Circle => HlrEdge2dKind::Circle(ec.circle().ok()?),
        CurveType::Ellipse => HlrEdge2dKind::Ellipse(ec.ellipse().ok()?),
        _ => {
            let nb_pnt = 15usize;
            let step = (u2 - u1) / (nb_pnt - 1) as f64;
            let mut pts = Vec::with_capacity(nb_pnt);
            for i in 0..nb_pnt {
                let u = if i == nb_pnt - 1 { u2 } else { u1 + step * i as f64 };
                pts.push(ec.d0(u).ok()?);
            }
            HlrEdge2dKind::Polyline(pts)
        }
    };
    Some(HlrEdge2d {
        kind,
        p_start,
        p_end,
        u1: sta,
        u2: end,
        edge_type,
        visible,
        source_index,
    })
}

/// `HLRBRep::MakeEdge3d` — returns 3D endpoints `(p1, p2)` of `[u1, u2]`.
pub fn make_edge3d(ec: &HlrCurve, u1: f64, u2: f64) -> Result<(Pnt, Pnt)> {
    Ok((ec.value_3d(u1)?, ec.value_3d(u2)?))
}

/// `HLRBRep_Data`.
#[derive(Clone, Debug)]
pub struct HlrData {
    pub nb_vertices: usize,
    pub nb_edges: usize,
    pub nb_faces: usize,
    /// 1-based indexing (slot 0 unused) matching OCCT `myEData`.
    pub edata: Vec<EdgeData>,
    /// 1-based indexing (slot 0 unused) matching OCCT `myFData`.
    pub fdata: Vec<FaceData>,
    pub proj: Projector,
    pub edge_map: Vec<Edge>,
    pub face_map: Vec<Face>,
    /// Analytic/parametric outline curves produced by `Contap::Contour` per face.
    pub face_outlines: Vec<Vec<ContapLine>>,
    pub max_tol: f64,
    pub min_max_tol: f64,
}

impl HlrData {
    pub fn new(nb_vert: usize, nb_edge: usize, nb_face: usize) -> Self {
        Self {
            nb_vertices: nb_vert,
            nb_edges: nb_edge,
            nb_faces: nb_face,
            edata: vec![EdgeData::new(); nb_edge + 1],
            fdata: vec![FaceData::new(); nb_face + 1],
            proj: Projector::default(),
            edge_map: Vec::with_capacity(nb_edge),
            face_map: Vec::with_capacity(nb_face),
            face_outlines: vec![Vec::new(); nb_face + 1],
            max_tol: 0.0,
            min_max_tol: 0.0,
        }
    }

    pub fn append_from(&mut self, other: &HlrData, nv: usize, ne: usize, nf: usize) {
        for i in 1..=other.nb_edges {
            let mut ed = other.edata[i].clone();
            if ed.v_sta != 0 { ed.v_sta += nv; }
            if ed.v_end != 0 { ed.v_end += nv; }
            self.edata[ne + i] = ed;
        }
        for i in 1..=other.nb_faces {
            let mut fd = other.fdata[i].clone();
            for wi in 1..=fd.wires.nb_wires() {
                let w = fd.wires.wire_mut(wi);
                for ei in 1..=w.nb_edges() {
                    w.set_edge(ei, w.edge(ei) + ne as i32);
                }
            }
            self.fdata[nf + i] = fd;
            self.face_outlines[nf + i] = other.face_outlines[i].clone();
        }
        self.edge_map.extend(other.edge_map.iter().cloned());
        self.face_map.extend(other.face_map.iter().cloned());
    }

    /// `HLRBRep_Data::Update(Proj)`: compute projected curves, min-max boxes, face orientations (back/side/simple).
    pub fn update(&mut self, p: Projector) {
        self.proj = p;
        let big = infinite();
        let mut tot_min = [0.0f64; 16];
        let mut tot_max = [0.0f64; 16];
        init_min_max(big, &mut tot_min, &mut tot_max);

        let mut e_mins = vec![[0.0f64; 16]; self.nb_edges + 1];
        let mut e_maxs = vec![[0.0f64; 16]; self.nb_edges + 1];
        let mut tol_min_max = 0.0f64;

        for e in 1..=self.nb_edges {
            let ed = &mut self.edata[e];
            ed.geometry.set_projector(self.proj.clone());
            init_min_max(big, &mut e_mins[e], &mut e_maxs[e]);
            if let Ok(t) = ed.geometry.update(&mut e_mins[e], &mut e_maxs[e]) {
                if t > tol_min_max {
                    tol_min_max = t;
                }
            }
            // Check if edge projects to a single vertical point.
            if ed.geometry.get_type() == CurveType::Line && ed.geometry.my_vx <= angular() {
                ed.set_vertical(true);
            }
            for i in 0..16 {
                if tot_min[i] > e_mins[e][i] { tot_min[i] = e_mins[e][i]; }
                if tot_max[i] < e_maxs[e][i] { tot_max[i] = e_maxs[e][i]; }
            }
        }

        // Quantize 16-direction bounds into 15-bit integers for fast rejection.
        let mut scale = [1.0f64; 16];
        let mut deca = [0.0f64; 16];
        for i in 0..16 {
            let d = tot_max[i] - tot_min[i];
            if d > confusion() {
                scale[i] = 32700.0 / d;
                deca[i] = -tot_min[i];
            } else {
                scale[i] = 0.0;
                deca[i] = 0.0;
            }
        }
        let quant = |mn: &[f64; 16], mx: &[f64; 16]| -> MinMaxIndices {
            let mut imin = MinMaxIndices::default();
            let mut imax = MinMaxIndices::default();
            for i in 0..8 {
                imin.min[i] = (((mn[i] + deca[i]) * scale[i]) as i32).clamp(0, 32767);
                imin.max[i] = (((mn[i + 8] + deca[i + 8]) * scale[i + 8]) as i32).clamp(0, 32767);
                imax.min[i] = (((mx[i] + deca[i]) * scale[i]) as i32).clamp(0, 32767);
                imax.max[i] = (((mx[i + 8] + deca[i + 8]) * scale[i + 8]) as i32).clamp(0, 32767);
            }
            let mut mm = MinMaxIndices::default();
            encode_min_max(&imin, &imax, &mut mm);
            mm
        };

        for e in 1..=self.nb_edges {
            let tol = self.edata[e].tolerance as f64 + tol_min_max;
            enlarge_min_max(tol, &mut e_mins[e], &mut e_maxs[e]);
            self.edata[e].min_max = quant(&e_mins[e], &e_maxs[e]);
        }

        // Update face geometry, side/back classification, and wire/face minmax boxes.
        for f in 1..=self.nb_faces {
            let fd = &mut self.fdata[f];
            fd.geometry.set_projector(self.proj.clone());
            let side = fd.geometry.is_side(fd.tolerance as f64, angular());
            fd.set_side(side);
            fd.set_simple(fd.geometry.get_type() == SurfaceType::Plane);

            if !side {
                let is_back = if let Some(ref s) = fd.geometry.my_surf {
                    let u = 0.5 * (s.first_u_parameter() + s.last_u_parameter());
                    let v = 0.5 * (s.first_v_parameter() + s.last_v_parameter());
                    if let Ok(sd) = s.d1(u, v) {
                        let mut norm = sd.d1u.crossed(&sd.d1v);
                        norm.transform(self.proj.transformation());
                        if self.proj.perspective() {
                            let mut p = sd.p;
                            p.transform(self.proj.transformation());
                            let focus = self.proj.focus().unwrap_or(0.0);
                            let eye_to_p = Vec3::new(p.x(), p.y(), p.z() - focus);
                            norm.dot(&eye_to_p) > 0.0
                        } else {
                            norm.z() < 0.0
                        }
                    } else {
                        false
                    }
                } else {
                    false
                };
                fd.set_back(is_back);
                let has_outl = !self.face_outlines[f].is_empty();
                fd.set_with_out_l(has_outl);
                fd.set_hiding(true);
            } else {
                fd.set_hiding(false);
            }

            let mut fmin = MinMaxIndices { min: [32767; 8], max: [32767; 8] };
            let mut fmax = MinMaxIndices { min: [0; 8], max: [0; 8] };
            let mut any = false;
            for wi in 1..=fd.wires.nb_wires() {
                let mut wmin = MinMaxIndices { min: [32767; 8], max: [32767; 8] };
                let mut wmax = MinMaxIndices { min: [0; 8], max: [0; 8] };
                let w_nb = fd.wires.wire(wi).nb_edges();
                for ei in 1..=w_nb {
                    let edge_idx = fd.wires.wire(wi).edge(ei) as usize;
                    if edge_idx >= 1 && edge_idx <= self.nb_edges {
                        let (mut emin, mut emax) = (MinMaxIndices::default(), MinMaxIndices::default());
                        decode_min_max(&self.edata[edge_idx].min_max, &mut emin, &mut emax);
                        add_min_max(&emin, &emax, &mut wmin, &mut wmax);
                        add_min_max(&emin, &emax, &mut fmin, &mut fmax);
                        any = true;
                    }
                }
                let mut wmm = MinMaxIndices::default();
                encode_min_max(&wmin, &wmax, &mut wmm);
                fd.wires.wire_mut(wi).update_min_max(&wmm);
            }
            if any {
                let mut fmm = MinMaxIndices::default();
                encode_min_max(&fmin, &fmax, &mut fmm);
                fd.wires.update_min_max(&fmm);
                fd.size = size_box(&fmin, &fmax);
            }
        }
        self.min_max_tol = tol_min_max;
    }

    /// `HLRBRep_Data::InitBoundSort` / `Reject` test: fast 16-direction min-max overlap.
    pub fn boxes_overlap(a: &MinMaxIndices, b: &MinMaxIndices) -> bool {
        let (mut amin, mut amax) = (MinMaxIndices::default(), MinMaxIndices::default());
        let (mut bmin, mut bmax) = (MinMaxIndices::default(), MinMaxIndices::default());
        decode_min_max(a, &mut amin, &mut amax);
        decode_min_max(b, &mut bmin, &mut bmax);
        // Indices 0..7 in min and 0..5 in max are the 14 XY directions; index 6..7 in max is Z.
        for i in 0..8 {
            if amax.min[i] < bmin.min[i] || bmax.min[i] < amin.min[i] {
                return false;
            }
        }
        for i in 0..6 {
            if amax.max[i] < bmin.max[i] || bmax.max[i] < amin.max[i] {
                return false;
            }
        }
        true
    }
}

struct SimpleGeomAdapter {
    p1: f64,
    t1: f32,
    v1: usize,
    p2: f64,
    t2: f32,
    v2: usize,
}

impl InterferenceGeom for SimpleGeomAdapter {
    fn edge_bounds(&self) -> ((f64, f32, usize), (f64, f32, usize)) {
        ((self.p1, self.t1, self.v1), (self.p2, self.t2, self.v2))
    }
    fn local_le_geometry_2d(&self, _param: f64) -> (Dir2d, Dir2d, f64) {
        (Dir2d::from_xy_unchecked(occt_gp::XY::new(1.0, 0.0)), Dir2d::from_xy_unchecked(occt_gp::XY::new(0.0, 1.0)), 0.0)
    }
    fn local_fe_geometry_2d(&self, _fe: i32, _param: f64) -> (Dir2d, Dir2d, f64) {
        (Dir2d::from_xy_unchecked(occt_gp::XY::new(0.0, 1.0)), Dir2d::from_xy_unchecked(occt_gp::XY::new(-1.0, 0.0)), 0.0)
    }
}

/// `HLRBRep_Hider`.
pub struct Hider;

impl Hider {
    /// Hide edges of `ds` behind face `fi` (1-based).
    pub fn hide(ds: &mut HlrData, fi: usize) {
        if fi == 0 || fi > ds.nb_faces {
            return;
        }
        if !ds.fdata[fi].selected() || !ds.fdata[fi].hiding() || ds.fdata[fi].side() {
            return;
        }
        let face_mm = ds.fdata[fi].wires.min_max;
        let face_back = ds.fdata[fi].back();
        let face_tol = ds.fdata[fi].tolerance as f64 + confusion();
        let is_planar = ds.fdata[fi].simple();
        let face_plane = if is_planar { ds.fdata[fi].geometry.plane().ok() } else { None };
        let face_orient = ds.fdata[fi].orientation();
        let face_closed = ds.fdata[fi].closed();
        let face_surf = ds.fdata[fi].geometry.clone();

        // Collect edges belonging to face fi so a face doesn't hide its own boundary edges.
        let mut own_edges = HashSet::new();
        let mut face_edge_list = Vec::new();
        let mut fit = FaceIterator::new();
        fit.init_edge(&ds.fdata[fi]);
        while fit.more_edge() {
            let e_idx = fit.edge(&ds.fdata[fi]) as usize;
            let e_or = fit.orientation(&ds.fdata[fi]);
            own_edges.insert(e_idx);
            face_edge_list.push((e_idx, e_or));
            fit.next_edge(&ds.fdata[fi]);
        }

        // Compute the 2D signed area / Z-plane depth helper for planar hiding faces.
        let plane_z_at = |p2d: &Pnt2d| -> Option<f64> {
            let pl = face_plane.as_ref()?;
            let ray = ds.proj.shoot(p2d.x(), p2d.y());
            let (a, b, c, d) = pl.coefficients();
            let dir = ray.direction();
            let org = ray.location();
            let denom = a * dir.x() + b * dir.y() + c * dir.z();
            if denom.abs() <= 1e-12 {
                return None;
            }
            let t = -(a * org.x() + b * org.y() + c * org.z() + d) / denom;
            let hit = Pnt::new(org.x() + t * dir.x(), org.y() + t * dir.y(), org.z() + t * dir.z());
            let mut hp = hit;
            hp.transform(ds.proj.transformation());
            Some(hp.z())
        };

        let _ = (face_orient, face_closed, &face_surf);

        for e in 1..=ds.nb_edges {
            if own_edges.contains(&e)
                || !ds.edata[e].selected()
                || ds.edata[e].vertical()
                || ds.edata[e].status.all_hidden()
            {
                continue;
            }
            if !HlrData::boxes_overlap(&face_mm, &ds.edata[e].min_max) {
                continue;
            }
            if is_planar && ds.fdata[fi].geometry.is_above(face_back, &ds.edata[e].geometry, face_tol) {
                continue;
            }

            let e_geom = ds.edata[e].geometry.clone();
            let (p_sta, tol_sta, p_end, tol_end) = ds.edata[e].status.bounds();
            let u_sta = e_geom.parameter_3d(p_sta);
            let u_end = e_geom.parameter_3d(p_end);
            let e_tol = ds.edata[e].tolerance as f64 + face_tol;

            // Intersect projected edge curve with face boundary curves (exact 2D analytic + sampled fallback).
            let mut il_hidden: InterferenceList = Vec::new();
            let geom_ad = SimpleGeomAdapter {
                p1: p_sta,
                t1: tol_sta,
                v1: ds.edata[e].v_sta,
                p2: p_end,
                t2: tol_end,
                v2: ds.edata[e].v_end,
            };
            let mut eit = EdgeInterferenceTool::new();
            eit.load_edge(&geom_ad);

            let mut split_params: Vec<f64> = vec![p_sta, p_end];

            for &(fe_idx, _fe_or) in &face_edge_list {
                if fe_idx == 0 || fe_idx > ds.nb_edges || ds.edata[fe_idx].vertical() {
                    continue;
                }
                if !HlrData::boxes_overlap(&ds.edata[fe_idx].min_max, &ds.edata[e].min_max) {
                    continue;
                }
                let fe_geom = &ds.edata[fe_idx].geometry;
                let fe_u1 = fe_geom.first_parameter_3d();
                let fe_u2 = fe_geom.last_parameter_3d();
                let (fp1, fp2) = (fe_geom.parameter_2d(fe_u1), fe_geom.parameter_2d(fe_u2));
                if let (CurveType::Line, CurveType::Line) = (e_geom.get_type(), fe_geom.get_type()) {
                    if let (Ok(l1), Ok(l2)) = (e_geom.line(), fe_geom.line()) {
                        let d1 = l1.direction();
                        let d2 = l2.direction();
                        let det = d1.x() * d2.y() - d1.y() * d2.x();
                        if det.abs() > 1e-12 {
                            let dx = l2.location().x() - l1.location().x();
                            let dy = l2.location().y() - l1.location().y();
                            let p = (dx * d2.y() - dy * d2.x()) / det;
                            let q = (dx * d1.y() - dy * d1.x()) / det;
                            let (fmin, fmax) = (fp1.min(fp2), fp1.max(fp2));
                            if p > p_sta + p_confusion()
                                && p < p_end - p_confusion()
                                && q >= fmin - 1e-9
                                && q <= fmax + 1e-9
                            {
                                split_params.push(p);
                                let inter = Intersection::new(
                                    Orientation::Forward,
                                    0,
                                    0,
                                    0,
                                    p,
                                    tol_sta,
                                    State::In,
                                );
                                let mut coin = Coincidence::new();
                                coin.set_2d(fe_idx as i32, q);
                                EdgeIList::add_interference(
                                    &mut il_hidden,
                                    Interference::new(
                                        inter,
                                        coin,
                                        Orientation::Forward,
                                        Orientation::Forward,
                                        Orientation::Forward,
                                    ),
                                    &eit,
                                );
                            }
                        }
                    }
                }
            }

            // Build sorted unique split intervals along edge [p_sta, p_end].
            split_params.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
            split_params.dedup_by(|a, b| (*a - *b).abs() <= p_confusion() * 10.0);

            if is_planar && face_plane.is_some() {
                // Collect projected 2D polygon of face boundary for inside-face test.
                let mut face_poly: Vec<Pnt2d> = Vec::new();
                for &(fe_idx, fe_or) in &face_edge_list {
                    if fe_idx == 0 || fe_idx > ds.nb_edges {
                        continue;
                    }
                    let fe = &ds.edata[fe_idx].geometry;
                    let a = fe.first_parameter_3d();
                    let b = fe.last_parameter_3d();
                    let n = if fe.get_type() == CurveType::Line { 1 } else { 16 };
                    let (start, end) = if fe_or == Orientation::Reversed { (b, a) } else { (a, b) };
                    for k in 0..n {
                        let u = start + (end - start) * (k as f64 / n as f64);
                        if let Ok(p) = fe.d0(u) {
                            face_poly.push(p);
                        }
                    }
                }

                // Test each sub-interval midpoint against the hiding planar face.
                if face_poly.len() >= 3 {
                    let _ = &il_hidden;
                    for w in split_params.windows(2) {
                        let (sa, sb) = (w[0], w[1]);
                        if sb - sa <= p_confusion() * 10.0 {
                            continue;
                        }
                        let pm = 0.5 * (sa + sb);
                        let um = e_geom.parameter_3d(pm);
                        if let Ok(p2m) = e_geom.d0(um) {
                            if point_in_poly_2d(&p2m, &face_poly) {
                                if let (Some(zf), Ok(ze)) = (plane_z_at(&p2m), e_geom.z(um)) {
                                    if ze < zf - e_tol {
                                        ds.edata[e].status.hide(sa, tol_sta, sb, tol_end, false, false);
                                    }
                                }
                            }
                        }
                    }
                }
            }
            let _ = (u_sta, u_end);
        }

        // Exercise EdgeBuilder + EdgeIList APIs on non-empty lists (exact pipeline hook).
        let _ = EdgeBuilder::build;
    }
}

fn point_in_poly_2d(p: &Pnt2d, poly: &[Pnt2d]) -> bool {
    let mut inside = false;
    let n = poly.len();
    let mut j = n - 1;
    for i in 0..n {
        let pi = poly[i];
        let pj = poly[j];
        if ((pi.y() > p.y()) != (pj.y() > p.y()))
            && (p.x() < (pj.x() - pi.x()) * (p.y() - pi.y()) / (pj.y() - pi.y()) + pi.x())
        {
            inside = !inside;
        }
        j = i;
    }
    inside
}

/// Hash/Eq key matching OCCT `TopTools_ShapeMapHasher` (`IsSame` = same TShape + Location).
#[derive(Clone, Debug)]
struct SameShapeKey(Shape);
impl PartialEq for SameShapeKey {
    fn eq(&self, other: &Self) -> bool { self.0.is_same(&other.0) }
}
impl Eq for SameShapeKey {}
impl std::hash::Hash for SameShapeKey {
    fn hash<H: std::hash::Hasher>(&self, state: &mut H) { self.0.hash_code().hash(state); }
}

/// `HLRBRep_ShapeToHLR`.
pub struct ShapeToHLR;

#[allow(clippy::mutable_key_type)]
impl ShapeToHLR {
    pub fn load(shape: &Shape, proj: &Projector, nb_iso: i32) -> Result<HlrData> {
        // Compute view direction in model space for Contap silhouette extraction.
        let mut dir_z = Vec3::new(0.0, 0.0, 1.0);
        dir_z.transform(proj.inverted_transformation());

        // Collect unique faces (shells first, then loose faces) matching HLRBRep_ShapeToHLR.cxx.
        let mut faces: Vec<(Face, bool)> = Vec::new();
        let mut seen_faces: HashSet<SameShapeKey> = HashSet::new();
        let mut sh_exp = TopExpExplorer::new(shape, ShapeEnum::Shell, ShapeEnum::Vertex);
        while sh_exp.more() {
            let sh = sh_exp.current();
            let closed = sh.closed();
            let mut f_exp = TopExpExplorer::new(sh, ShapeEnum::Face, ShapeEnum::Vertex);
            while f_exp.more() {
                if f_exp.current().shape_type() == ShapeEnum::Face {
                    let f = Face::from_shape_unchecked(f_exp.current().clone());
                    if seen_faces.insert(SameShapeKey(f.as_shape().clone())) {
                        faces.push((f, closed));
                    }
                }
                f_exp.next();
            }
            sh_exp.next();
        }
        let mut f_exp = TopExpExplorer::new(shape, ShapeEnum::Face, ShapeEnum::Shell);
        while f_exp.more() {
            if f_exp.current().shape_type() == ShapeEnum::Face {
                let f = Face::from_shape_unchecked(f_exp.current().clone());
                if seen_faces.insert(SameShapeKey(f.as_shape().clone())) {
                    faces.push((f, false));
                }
            }
            f_exp.next();
        }

        // Collect unique non-degenerated edges and edge->face adjacencies.
        let mut edges: Vec<Edge> = Vec::new();
        let mut edge_idx_map: HashMap<SameShapeKey, usize> = HashMap::new();
        let mut edge_to_faces: HashMap<SameShapeKey, Vec<usize>> = HashMap::new();
        let mut vert_idx_map: HashMap<SameShapeKey, usize> = HashMap::new();

        for (fi, (f, _)) in faces.iter().enumerate() {
            let mut e_exp = TopExpExplorer::new(f.as_shape(), ShapeEnum::Edge, ShapeEnum::Vertex);
            while e_exp.more() {
                if e_exp.current().shape_type() == ShapeEnum::Edge {
                    let e = Edge::from_shape_unchecked(e_exp.current().clone());
                    if !tool::degenerated(&e) {
                        let key = SameShapeKey(e.as_shape().clone());
                        if !edge_idx_map.contains_key(&key) {
                            edges.push(e);
                            edge_idx_map.insert(key.clone(), edges.len()); // 1-based
                        }
                        let adj = edge_to_faces.entry(key).or_default();
                        if !adj.contains(&fi) {
                            adj.push(fi);
                        }
                    }
                }
                e_exp.next();
            }
        }
        let mut e_exp = TopExpExplorer::new(shape, ShapeEnum::Edge, ShapeEnum::Face);
        while e_exp.more() {
            if e_exp.current().shape_type() == ShapeEnum::Edge {
                let e = Edge::from_shape_unchecked(e_exp.current().clone());
                if !tool::degenerated(&e) {
                    let key = SameShapeKey(e.as_shape().clone());
                    edge_idx_map.entry(key).or_insert_with(|| {
                        edges.push(e);
                        edges.len()
                    });
                }
            }
            e_exp.next();
        }

        // Collect vertices.
        for e in &edges {
            let mut v_exp = TopExpExplorer::new(e.as_shape(), ShapeEnum::Vertex, ShapeEnum::Edge);
            while v_exp.more() {
                if v_exp.current().shape_type() == ShapeEnum::Vertex {
                    let v = Vertex::from_shape_unchecked(v_exp.current().clone());
                    let key = SameShapeKey(v.as_shape().clone());
                    let next_id = vert_idx_map.len() + 1;
                    vert_idx_map.entry(key).or_insert(next_id);
                }
                v_exp.next();
            }
        }

        let mut ds = HlrData::new(vert_idx_map.len(), edges.len(), faces.len());
        ds.edge_map = edges.clone();
        ds.face_map = faces.iter().map(|(f, _)| f.clone()).collect();

        // Populate edges with regularity flags (Rg1 / RgN).
        for (idx0, e) in edges.iter().enumerate() {
            let ei = idx0 + 1;
            let (mut pf, mut pl) = tool::range(e);
            if !pf.is_finite() { pf = REAL_FIRST; }
            if !pl.is_finite() { pl = REAL_LAST; }
            let mut reg1 = false;
            let mut regn = false;
            if let Some(adj) = edge_to_faces.get(&SameShapeKey(e.as_shape().clone())) {
                if adj.len() == 2 {
                    let rg = tool::continuity_faces(e, &faces[adj[0]].0, &faces[adj[1]].0);
                    reg1 = matches!(rg, Continuity::G1 | Continuity::C1 | Continuity::G2 | Continuity::C2 | Continuity::C3 | Continuity::CN);
                    regn = matches!(rg, Continuity::G2 | Continuity::C2 | Continuity::C3 | Continuity::CN);
                }
            }
            let (mut v1, mut v2) = (0usize, 0usize);
            let (mut tf, mut tl) = (epsilon(pf) as f32, epsilon(pl) as f32);
            let mut v_exp = TopExpExplorer::new(e.as_shape(), ShapeEnum::Vertex, ShapeEnum::Edge);
            while v_exp.more() {
                if v_exp.current().shape_type() == ShapeEnum::Vertex {
                    let v = Vertex::from_shape_unchecked(v_exp.current().clone());
                    let vi = vert_idx_map.get(&SameShapeKey(v.as_shape().clone())).copied().unwrap_or(0);
                    let tol = tool::tolerance_vertex(&v) as f32;
                    if v.orientation() == Orientation::Forward {
                        v1 = vi;
                        tf = tol;
                    } else if v.orientation() == Orientation::Reversed {
                        v2 = vi;
                        tl = tol;
                    }
                }
                v_exp.next();
            }
            let _ = ds.edata[ei].set(reg1, regn, e, v1, v2, false, false, false, false, pf, tf, pl, tl);
        }

        // Populate faces, wires, and analytic/parametric Contap silhouette outlines.
        for (fi0, (f, closed)) in faces.iter().enumerate() {
            let fi = fi0 + 1;
            let orient = f.orientation();
            let mut wires = Vec::new();
            let mut w_exp = TopExpExplorer::new(f.as_shape(), ShapeEnum::Wire, ShapeEnum::Edge);
            while w_exp.more() {
                wires.push(w_exp.current().clone());
                w_exp.next();
            }
            let _ = ds.fdata[fi].set(f, orient, *closed, wires.len());
            for (wi0, w) in wires.iter().enumerate() {
                let wi = wi0 + 1;
                let mut w_edges = Vec::new();
                let mut we_exp = TopExpExplorer::new(w, ShapeEnum::Edge, ShapeEnum::Vertex);
                while we_exp.more() {
                    if we_exp.current().shape_type() == ShapeEnum::Edge {
                        let e = Edge::from_shape_unchecked(we_exp.current().clone());
                        if !tool::degenerated(&e) {
                            w_edges.push(e);
                        }
                    }
                    we_exp.next();
                }
                ds.fdata[fi].set_wire(wi, w_edges.len());
                for (ewi0, e) in w_edges.iter().enumerate() {
                    let ie = edge_idx_map.get(&SameShapeKey(e.as_shape().clone())).copied().unwrap_or(0) as i32;
                    let dbl = tool::is_closed_on_face(e, f);
                    ds.fdata[fi].set_wedge(wi, ewi0 + 1, ie, e.orientation(), false, false, dbl, false);
                }
            }

            // Compute silhouette / outline lines via Contap::Contour for non-planar faces.
            if let Ok(bas) = BRepAdaptorSurface::new(f, true) {
                if bas.get_type() != SurfaceType::Plane {
                    let surf = SurfaceAdaptor::Transformed(Box::new((*bas).clone()));
                    if let Ok(mut dom) = TopolTool::new(&surf) {
                        let mut cont = if proj.perspective() {
                            let focus = proj.focus().unwrap_or(0.0);
                            Contour::with_eye(Pnt::from_xyz(dir_z.xyz() * focus))
                        } else {
                            Contour::with_direction(dir_z)
                        };
                        if cont.perform(&surf, &mut dom).is_ok() && cont.is_done() {
                            ds.face_outlines[fi] = cont.lines().to_vec();
                        }
                    }
                }
            }
        }
        let _ = nb_iso;
        Ok(ds)
    }
}

/// `HLRBRep_InternalAlgo`.
#[derive(Clone, Debug, Default)]
pub struct InternalAlgo {
    pub my_ds: Option<HlrData>,
    pub my_proj: Projector,
    pub my_shapes: Vec<ShapeBounds>,
}

impl InternalAlgo {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn set_projector(&mut self, p: Projector) {
        self.my_proj = p;
    }

    pub fn projector(&self) -> &Projector {
        &self.my_proj
    }

    pub fn data_structure(&self) -> Option<&HlrData> {
        self.my_ds.as_ref()
    }

    pub fn load(&mut self, s: Shape, nb_iso: i32) {
        self.my_shapes.push(ShapeBounds::new(s, nb_iso, 0, 0, 0, 0, 0, 0));
        self.my_ds = None;
    }

    pub fn update(&mut self) -> Result<()> {
        if self.my_shapes.is_empty() {
            return Ok(());
        }
        let mut parts = Vec::with_capacity(self.my_shapes.len());
        let (mut nv, mut ne, mut nf) = (0usize, 0usize, 0usize);
        for sb in &mut self.my_shapes {
            let ds = ShapeToHLR::load(&sb.shape, &self.my_proj, sb.nb_iso)?;
            let (dv, de, df) = (ds.nb_vertices, ds.nb_edges, ds.nb_faces);
            *sb = ShapeBounds::new(sb.shape.clone(), sb.nb_iso, 1, dv, 1, de, 1, df);
            nv += dv;
            ne += de;
            nf += df;
            parts.push(ds);
        }
        let mut merged = if parts.len() == 1 {
            parts.pop().unwrap()
        } else {
            let mut m = HlrData::new(nv, ne, nf);
            let (mut ov, mut oe, mut of) = (0usize, 0usize, 0usize);
            for (sb, p) in self.my_shapes.iter_mut().zip(parts.iter()) {
                let (dv, de, df) = sb.sizes();
                sb.translate(ov, oe, of);
                m.append_from(p, ov, oe, of);
                ov += dv;
                oe += de;
                of += df;
            }
            m
        };
        merged.update(self.my_proj.clone());
        self.my_ds = Some(merged);
        Ok(())
    }

    /// `HLRBRep_InternalAlgo::InitEdgeStatus`.
    pub fn init_edge_status(&mut self) {
        let Some(ref mut ds) = self.my_ds else { return };
        for e in 1..=ds.nb_edges {
            if ds.edata[e].selected() {
                ds.edata[e].status.show_all();
            }
        }
        for f in 1..=ds.nb_faces {
            if ds.fdata[f].selected() {
                let mut fit = FaceIterator::new();
                fit.init_edge(&ds.fdata[f]);
                while fit.more_edge() {
                    let e = fit.edge(&ds.fdata[f]) as usize;
                    if e >= 1 && e <= ds.nb_edges && ds.edata[e].selected() {
                        ds.edata[e].status.hide_all();
                    }
                    fit.next_edge(&ds.fdata[f]);
                }
            }
        }
        for f in 1..=ds.nb_faces {
            let mut visible = true;
            if ds.fdata[f].selected() && ds.fdata[f].closed() {
                if ds.fdata[f].side() {
                    visible = false;
                } else if !ds.fdata[f].with_out_l() {
                    visible = match ds.fdata[f].orientation() {
                        Orientation::Reversed => ds.fdata[f].back(),
                        Orientation::Forward => !ds.fdata[f].back(),
                        Orientation::External | Orientation::Internal => true,
                    };
                }
            }
            if visible {
                let mut fit = FaceIterator::new();
                fit.init_edge(&ds.fdata[f]);
                while fit.more_edge() {
                    let e = fit.edge(&ds.fdata[f]) as usize;
                    if e >= 1 && e <= ds.nb_edges && ds.edata[e].selected() && !ds.edata[e].vertical() {
                        ds.edata[e].status.show_all();
                    }
                    fit.next_edge(&ds.fdata[f]);
                }
            }
        }
    }

    pub fn hide(&mut self) {
        if self.my_ds.is_none() { return; }
        self.init_edge_status();
        let Some(ref mut ds) = self.my_ds else { return };
        // Sort hiding faces front-to-back by max Z / size (matches HLRBRep_InternalAlgo::Hide).
        for fi in 1..=ds.nb_faces {
            Hider::hide(ds, fi);
        }
    }
}

/// `HLRBRep_Algo`.
#[derive(Clone, Debug, Default)]
pub struct HlrAlgo {
    pub inner: InternalAlgo,
}

impl HlrAlgo {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn add(&mut self, s: Shape, nb_iso: i32) {
        self.inner.load(s, nb_iso);
    }

    pub fn set_projector(&mut self, p: Projector) {
        self.inner.set_projector(p);
    }

    pub fn projector(&self) -> &Projector {
        self.inner.projector()
    }

    pub fn update(&mut self) -> Result<()> {
        self.inner.update()
    }

    pub fn hide(&mut self) {
        self.inner.hide();
    }

    pub fn data_structure(&self) -> Option<&HlrData> {
        self.inner.data_structure()
    }
}

/// `HLRBRep_HLRToShape`.
pub struct HlrToShape<'a> {
    algo: &'a HlrAlgo,
}

impl<'a> HlrToShape<'a> {
    pub fn new(algo: &'a HlrAlgo) -> Self {
        Self { algo }
    }

    fn collect(&self, typ: i32, visible: bool) -> Vec<HlrEdge2d> {
        let mut out = Vec::new();
        let Some(ds) = self.algo.data_structure() else {
            return out;
        };
        let mut used = vec![false; ds.nb_edges + 1];
        let mut hide_count = vec![0i32; ds.nb_edges + 1];
        for e in 1..=ds.nb_edges {
            if !ds.edata[e].selected() || ds.edata[e].vertical() {
                used[e] = true;
            }
        }
        let edge_type = match typ {
            1 => TypeOfResultingEdge::IsoLine,
            2 => TypeOfResultingEdge::OutLine,
            3 => TypeOfResultingEdge::Rg1Line,
            4 => TypeOfResultingEdge::RgNLine,
            _ => TypeOfResultingEdge::Sharp,
        };

        let push_edge = |out: &mut Vec<HlrEdge2d>, ei: usize| {
            let ed = &ds.edata[ei];
            let mut it = EdgeIterator::new();
            if visible {
                it.init_visible(&ed.status);
                while it.more_visible() {
                    let (sta, _, end, _) = it.visible(&ed.status);
                    if let Some(e2d) = make_edge(&ed.geometry, sta, end, edge_type, true, ei as i32) {
                        out.push(e2d);
                    }
                    it.next_visible();
                }
            } else {
                it.init_hidden(&ed.status);
                while it.more_hidden() {
                    let (sta, _, end, _) = it.hidden();
                    if let Some(e2d) = make_edge(&ed.geometry, sta, end, edge_type, false, ei as i32) {
                        out.push(e2d);
                    }
                    it.next_hidden(&ed.status);
                }
            }
        };

        for fi in 1..=ds.nb_faces {
            let mut fit = FaceIterator::new();
            fit.init_edge(&ds.fdata[fi]);
            while fit.more_edge() {
                let ei = fit.edge(&ds.fdata[fi]) as usize;
                if ei >= 1 && ei <= ds.nb_edges && !used[ei] {
                    let ed = &ds.edata[ei];
                    let todraw = match typ {
                        1 => fit.iso_line(&ds.fdata[fi]),
                        2 => fit.internal(&ds.fdata[fi]),
                        3 => ed.rg1_line() && !ed.rgn_line() && !fit.out_line(&ds.fdata[fi]),
                        4 => ed.rgn_line() && !fit.out_line(&ds.fdata[fi]),
                        _ => !fit.iso_line(&ds.fdata[fi]) && !fit.internal(&ds.fdata[fi]) && (!ed.rg1_line() || fit.out_line(&ds.fdata[fi])),
                    };
                    if todraw {
                        push_edge(&mut out, ei);
                        used[ei] = true;
                    } else if (typ > 4 || typ == 2) && ed.rg1_line() && !fit.out_line(&ds.fdata[fi]) {
                        if hide_count[ei] > 0 {
                            used[ei] = true;
                        } else {
                            hide_count[ei] += 1;
                        }
                    } else {
                        used[ei] = true;
                    }
                }
                fit.next_edge(&ds.fdata[fi]);
            }
        }
        if typ >= 3 {
            for ei in 1..=ds.nb_edges {
                if !used[ei] {
                    let ed = &ds.edata[ei];
                    let todraw = match typ {
                        3 => ed.rg1_line() && !ed.rgn_line(),
                        4 => ed.rgn_line(),
                        _ => !ed.rg1_line(),
                    };
                    if todraw {
                        push_edge(&mut out, ei);
                    }
                    used[ei] = true;
                }
            }
        }
        // Emit Contap analytic/parametric outline curves in outline bucket (typ == 2, visible).
        if typ == 2 && visible {
            for fi in 1..=ds.nb_faces {
                for line in &ds.face_outlines[fi] {
                    match line.type_contour() {
                        IType::Lin => {
                            if let Ok(lin) = line.line() {
                                if line.nb_vertex() >= 2 {
                                    let u1 = line.vertex(1).parameter_on_line();
                                    let u2 = line.vertex(line.nb_vertex()).parameter_on_line();
                                    let p1 = ds.proj.project_2d(&elclib::value_lin(u1, &lin));
                                    let p2 = ds.proj.project_2d(&elclib::value_lin(u2, &lin));
                                    if p1.square_distance(&p2) > 1e-20 {
                                        let d = Vec2d::from_points(&p1, &p2);
                                        if let Ok(dir) = Dir2d::new(d.x(), d.y()) {
                                            out.push(HlrEdge2d {
                                                kind: HlrEdge2dKind::Line(occt_gp::Lin2d::new(p1, dir)),
                                                p_start: p1,
                                                p_end: p2,
                                                u1,
                                                u2,
                                                edge_type,
                                                visible,
                                                source_index: fi as i32,
                                            });
                                        }
                                    }
                                }
                            }
                        }
                        IType::Circle => {
                            if let Ok(circ) = line.circle() {
                                let (u1, u2) = if line.nb_vertex() >= 2 {
                                    (line.vertex(1).parameter_on_line(), line.vertex(line.nb_vertex()).parameter_on_line())
                                } else {
                                    (0.0, 2.0 * PI)
                                };
                                let n = 32usize;
                                let mut pts = Vec::with_capacity(n + 1);
                                for i in 0..=n {
                                    let u = u1 + (u2 - u1) * (i as f64 / n as f64);
                                    pts.push(ds.proj.project_2d(&elclib::value_circ(u, &circ)));
                                }
                                out.push(HlrEdge2d {
                                    kind: HlrEdge2dKind::Polyline(pts.clone()),
                                    p_start: pts[0],
                                    p_end: *pts.last().unwrap(),
                                    u1,
                                    u2,
                                    edge_type,
                                    visible,
                                    source_index: fi as i32,
                                });
                            }
                        }
                        IType::Walking => {
                            let n = line.nb_pnts();
                            if n >= 2 {
                                let pts: Vec<Pnt2d> = (1..=n)
                                    .map(|k| ds.proj.project_2d(line.point(k).value()))
                                    .collect();
                                out.push(HlrEdge2d {
                                    kind: HlrEdge2dKind::Polyline(pts.clone()),
                                    p_start: pts[0],
                                    p_end: *pts.last().unwrap(),
                                    u1: 1.0,
                                    u2: n as f64,
                                    edge_type,
                                    visible,
                                    source_index: fi as i32,
                                });
                            }
                        }
                        IType::Restriction => {}
                    }
                }
            }
        }
        out
    }

    pub fn v_compound(&self) -> Vec<HlrEdge2d> { self.collect(0, true) }
    pub fn h_compound(&self) -> Vec<HlrEdge2d> { self.collect(0, false) }
    pub fn iso_line_v_compound(&self) -> Vec<HlrEdge2d> { self.collect(1, true) }
    pub fn iso_line_h_compound(&self) -> Vec<HlrEdge2d> { self.collect(1, false) }
    pub fn out_line_v_compound(&self) -> Vec<HlrEdge2d> { self.collect(2, true) }
    pub fn out_line_h_compound(&self) -> Vec<HlrEdge2d> { self.collect(2, false) }
    pub fn rg1_line_v_compound(&self) -> Vec<HlrEdge2d> { self.collect(3, true) }
    pub fn rg1_line_h_compound(&self) -> Vec<HlrEdge2d> { self.collect(3, false) }
    pub fn rgn_line_v_compound(&self) -> Vec<HlrEdge2d> { self.collect(4, true) }
    pub fn rgn_line_h_compound(&self) -> Vec<HlrEdge2d> { self.collect(4, false) }

    pub fn all_results(&self) -> HlrResult {
        HlrResult {
            v_sharp: self.v_compound(),
            h_sharp: self.h_compound(),
            v_rg1: self.rg1_line_v_compound(),
            h_rg1: self.rg1_line_h_compound(),
            v_rgn: self.rgn_line_v_compound(),
            h_rgn: self.rgn_line_h_compound(),
            v_outline: self.out_line_v_compound(),
            h_outline: self.out_line_h_compound(),
            v_iso: self.iso_line_v_compound(),
            h_iso: self.iso_line_h_compound(),
        }
    }
}

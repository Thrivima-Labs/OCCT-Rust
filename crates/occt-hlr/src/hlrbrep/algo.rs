//! Port of `HLRBRep.{hxx,cxx}`, `HLRBRep_Data.{hxx,lxx,cxx}`, `HLRBRep_Hider.{hxx,cxx}`,
//! `HLRBRep_InternalAlgo.{hxx,cxx}`, `HLRBRep_ShapeToHLR.{hxx,cxx}`,
//! `HLRBRep_Algo.{hxx,cxx}`, and `HLRBRep_HLRToShape.{hxx,lxx,cxx}`.

use crate::contap::{ContapLine, Contour, IType};
use crate::hlralgo::{
    add_min_max, decode_min_max, encode_min_max, enlarge_min_max, init_min_max, size_box,
    Coincidence, EdgeIterator, EdgeStatus, Interference, Intersection, MinMaxIndices, Projector,
};
use crate::hlrbrep::curve::HlrCurve;
use crate::hlrbrep::edge_builder::{EdgeBuilder, EdgeIList, EdgeInterferenceTool, InterferenceGeom};
use crate::hlrbrep::edge_data::{EdgeData, FaceData, FaceIterator};
use crate::hlrbrep::types::{HlrEdge2d, HlrEdge2dKind, HlrResult, ShapeBounds, TypeOfResultingEdge};
use crate::Result;
use occt_bnd::{brep_bnd_lib, BndBox};
use occt_brepadaptor::brep::BRepAdaptorSurface;
use occt_brepadaptor::surface::SurfaceAdaptor;
use occt_bspl::epsilon;
use occt_classify::brep_class3d::CurvesFaceIntersector;
use occt_geom::geom2d::GeomCurve2d;
use occt_geom::{CurveType, SurfaceType};
use occt_gp::precision::{angular, confusion, infinite, p_confusion, REAL_FIRST, REAL_LAST};
use occt_gp::{
    elclib, Ax1, Ax22d, Circ, Circ2d, Dir, Dir2d, Elips2d, Lin, Lin2d, Pnt, Pnt2d, Vec2d, Vec3,
};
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
            let nb_pnt = 65usize;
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

/// A 3D silhouette/outline curve produced by `Contap::Contour` on a curved face.
#[derive(Clone, Debug)]
pub enum OutlineCurve3d {
    Line(Lin),
    Circle(Circ),
    Polyline(Vec<Pnt>),
}

impl OutlineCurve3d {
    pub fn value(&self, u: f64) -> Option<Pnt> {
        match self {
            OutlineCurve3d::Line(lin) => Some(elclib::value_lin(u, lin)),
            OutlineCurve3d::Circle(circ) => Some(elclib::value_circ(u, circ)),
            OutlineCurve3d::Polyline(pts) => {
                if pts.len() < 2 {
                    return pts.first().copied();
                }
                let max_i = (pts.len() - 1) as f64;
                let t = u.clamp(0.0, max_i);
                let i = (t.floor() as usize).min(pts.len() - 2);
                let f = t - i as f64;
                let a = pts[i];
                let b = pts[i + 1];
                Some(Pnt::new(
                    a.x() + (b.x() - a.x()) * f,
                    a.y() + (b.y() - a.y()) * f,
                    a.z() + (b.z() - a.z()) * f,
                ))
            }
        }
    }
}

/// An outline curve with its visibility status after hiding.
#[derive(Clone, Debug)]
pub struct OutlineData {
    pub face_index: usize,
    pub curve: OutlineCurve3d,
    pub status: EdgeStatus,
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
    /// First-class outline curves with per-interval visibility status.
    pub outlines: Vec<OutlineData>,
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
            outlines: Vec::new(),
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
        for ol in &other.outlines {
            let mut o = ol.clone();
            o.face_index += nf;
            self.outlines.push(o);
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

fn is_convex_elementary_face(fd: &FaceData) -> bool {
    let rev = fd.orientation() == Orientation::Reversed;
    match fd.geometry.get_type() {
        SurfaceType::Cylinder => fd
            .geometry
            .cylinder()
            .is_ok_and(|c| c.position().direct() ^ rev),
        SurfaceType::Cone => fd
            .geometry
            .cone()
            .is_ok_and(|c| c.position().direct() ^ rev),
        SurfaceType::Sphere => fd
            .geometry
            .sphere()
            .is_ok_and(|s| s.position().direct() ^ rev),
        _ => false,
    }
}

fn ray_hits_aabb(line: &Lin, par_min: f64, par_max: f64, bb: [f64; 6], pad: f64) -> bool {
    let o = line.location();
    let d = line.direction();
    let org = [o.x(), o.y(), o.z()];
    let dir = [d.x(), d.y(), d.z()];
    let mut tmin = par_min;
    let mut tmax = par_max;
    for a in 0..3 {
        let lo = bb[a] - pad;
        let hi = bb[a + 3] + pad;
        if dir[a].abs() < 1e-15 {
            if org[a] < lo || org[a] > hi {
                return false;
            }
        } else {
            let inv = 1.0 / dir[a];
            let mut t0 = (lo - org[a]) * inv;
            let mut t1 = (hi - org[a]) * inv;
            if t0 > t1 {
                std::mem::swap(&mut t0, &mut t1);
            }
            tmin = tmin.max(t0);
            tmax = tmax.min(t1);
            if tmin > tmax {
                return false;
            }
        }
    }
    true
}

fn compute_visibility_status<F>(
    u_sta: f64,
    u_end: f64,
    extra_splits: &[f64],
    eval: F,
    skip_self_face: Option<usize>,
    is_hidden: &mut dyn FnMut(Pnt, Option<usize>) -> bool,
) -> EdgeStatus
where
    F: Fn(f64) -> Option<Pnt>,
{
    let span = u_end - u_sta;
    let tol_p = (1e-12 * span.abs())
        .max(epsilon(u_sta))
        .max(epsilon(u_end)) as f32;
    if !span.is_finite() || span <= p_confusion() {
        return EdgeStatus::new(u_sta, tol_p, u_end, tol_p);
    }

    let mut anchors: Vec<f64> = Vec::with_capacity(extra_splits.len() + 2);
    anchors.push(u_sta);
    for &u in extra_splits {
        if u.is_finite() && u > u_sta + 1e-9 * span && u < u_end - 1e-9 * span {
            anchors.push(u);
        }
    }
    anchors.push(u_end);
    anchors.sort_by(|a, b| a.total_cmp(b));
    anchors.dedup_by(|a, b| (*a - *b).abs() <= 1e-9 * span);

    const N_BASE: usize = 64;
    let mut samples: Vec<f64> = Vec::with_capacity(N_BASE + anchors.len() * 4);
    for w in anchors.windows(2) {
        let (a, b) = (w[0], w[1]);
        let seg = b - a;
        if seg <= 1e-12 * span {
            continue;
        }
        let end_eps = (1e-6 * seg).min(1e-6 * span);
        samples.push(a + end_eps);
        let n_seg = (((N_BASE as f64) * (seg / span)).ceil() as usize).max(1);
        for k in 0..n_seg {
            samples.push(a + seg * (k as f64 + 0.5) / n_seg as f64);
        }
        samples.push(b - end_eps);
    }
    if samples.is_empty() {
        samples.push(0.5 * (u_sta + u_end));
    }
    samples.sort_by(|a, b| a.total_cmp(b));
    samples.dedup_by(|a, b| (*a - *b).abs() <= 1e-12 * span);

    let mut cur_start = u_sta;
    let mut cur_hidden = eval(samples[0]).is_some_and(|p| is_hidden(p, skip_self_face));
    let mut hidden_runs: Vec<(f64, f64)> = Vec::new();

    for i in 1..samples.len() {
        let h_i = eval(samples[i]).is_some_and(|p| is_hidden(p, skip_self_face));
        if h_i != cur_hidden {
            let (mut lo, mut hi) = (samples[i - 1], samples[i]);
            for _ in 0..50 {
                let mid = 0.5 * (lo + hi);
                let h_mid = eval(mid).is_some_and(|p| is_hidden(p, skip_self_face));
                if h_mid == cur_hidden {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            let cut = 0.5 * (lo + hi);
            if cur_hidden {
                hidden_runs.push((cur_start, cut));
            }
            cur_start = cut;
            cur_hidden = h_i;
        }
    }
    if cur_hidden {
        hidden_runs.push((cur_start, u_end));
    }

    let mut st = EdgeStatus::new(u_sta, tol_p, u_end, tol_p);
    if hidden_runs.is_empty() {
        st.show_all();
    } else if hidden_runs.len() == 1
        && (hidden_runs[0].0 - u_sta).abs() <= 1e-9 * span
        && (hidden_runs[0].1 - u_end).abs() <= 1e-9 * span
    {
        st.hide_all();
    } else {
        for (a, b) in hidden_runs {
            if b - a > 1e-9 * span {
                st.hide(a, tol_p, b, tol_p, false, false);
            }
        }
    }
    st
}

impl Hider {
    /// Hide all edges and silhouette outlines of `ds` behind all non-side faces using exact 3D
    /// ray-face intersection (`IntCurvesFace_Intersector`) with exact 2D line crossings + bisection.
    pub fn hide_all(ds: &mut HlrData) {
        // Collect intersectors and 3D bounding boxes for all hiding non-side faces.
        let mut face_inters: Vec<(usize, CurvesFaceIntersector, Option<[f64; 6]>)> = Vec::new();
        let mut glob_bb = BndBox::new();
        for fi in 1..=ds.nb_faces {
            if !ds.fdata[fi].selected() || !ds.fdata[fi].hiding() || ds.fdata[fi].side() {
                continue;
            }
            let Some(face) = ds.fdata[fi].face.as_ref() else {
                continue;
            };
            let mut fbb = BndBox::new();
            let bb_arr = if brep_bnd_lib::add(face.as_shape(), &mut fbb, false).is_ok()
                && !fbb.is_void()
                && !fbb.is_whole()
            {
                if let Ok((x0, y0, z0, x1, y1, z1)) = fbb.get() {
                    if x0.is_finite()
                        && y0.is_finite()
                        && z0.is_finite()
                        && x1.is_finite()
                        && y1.is_finite()
                        && z1.is_finite()
                    {
                        glob_bb.update_point(x0, y0, z0);
                        glob_bb.update_point(x1, y1, z1);
                        Some([x0, y0, z0, x1, y1, z1])
                    } else {
                        None
                    }
                } else {
                    None
                }
            } else {
                None
            };
            if let Ok(cfi) = CurvesFaceIntersector::with_tolerance(face, 1e-8, true, true) {
                face_inters.push((fi, cfi, bb_arr));
            }
        }

        if face_inters.is_empty() {
            return;
        }

        let shape_scale = if !glob_bb.is_void() {
            glob_bb
                .get()
                .map(|(x0, y0, z0, x1, y1, z1)| {
                    ((x1 - x0).powi(2) + (y1 - y0).powi(2) + (z1 - z0).powi(2))
                        .sqrt()
                        .max(1.0)
                })
                .unwrap_or(1.0)
        } else {
            1.0
        };
        let eps_hit = 1e-8 * shape_scale;
        let self_outline_eps = 1e-3 * shape_scale;
        let face_convex: Vec<bool> = (0..=ds.nb_faces)
            .map(|fi| fi >= 1 && is_convex_elementary_face(&ds.fdata[fi]))
            .collect();

        let is_persp = ds.proj.perspective();
        let inv_trsf = *ds.proj.inverted_transformation();
        let ortho_dir = {
            let mut v = Vec3::new(0.0, 0.0, 1.0);
            v.transform(&inv_trsf);
            Dir::from_xyz(v.xyz())
                .unwrap_or_else(|_| Dir::from_xyz_unchecked(occt_gp::XYZ::new(0.0, 0.0, 1.0)))
        };
        let persp_eye = if is_persp {
            let mut p = Pnt::new(0.0, 0.0, ds.proj.focus().unwrap_or(0.0));
            p.transform(&inv_trsf);
            p
        } else {
            Pnt::new(0.0, 0.0, 0.0)
        };

        let mut is_hidden = |p3d: Pnt, skip_self_face: Option<usize>| -> bool {
            let (ray, t_max) = if is_persp {
                let v = Vec3::from_points(&p3d, &persp_eye);
                let dist = v.magnitude();
                if dist <= eps_hit {
                    return false;
                }
                let Ok(d) = Dir::from_xyz(v.xyz()) else {
                    return false;
                };
                (Lin::new(Ax1::new(p3d, d)), dist - eps_hit)
            } else {
                (Lin::new(Ax1::new(p3d, ortho_dir)), 1e9)
            };
            if t_max <= eps_hit {
                return false;
            }
            let self_convex = skip_self_face.is_some_and(|sfi| face_convex[sfi]);
            for (fi, cfi, bb_opt) in &mut face_inters {
                if let Some(bb) = *bb_opt {
                    if !ray_hits_aabb(&ray, eps_hit, t_max, bb, 1e-4) {
                        continue;
                    }
                }
                if cfi.perform(&ray, eps_hit, t_max).is_ok() {
                    let nb = cfi.nb_pnt();
                    for k in 1..=nb {
                        let t = cfi.w_parameter(k);
                        if skip_self_face == Some(*fi) && t < self_outline_eps {
                            continue;
                        }
                        if self_convex && cfi.state(k) == State::On && t < self_outline_eps {
                            continue;
                        }
                        if t > eps_hit && t < t_max {
                            return true;
                        }
                    }
                }
            }
            false
        };

        // Precompute projected 2D line segments for exact analytic Line-Line split parameters.
        let mut line_edges: Vec<(usize, Lin2d, f64, f64)> = Vec::new();
        for e in 1..=ds.nb_edges {
            if !ds.edata[e].selected() || ds.edata[e].vertical() {
                continue;
            }
            let eg = &ds.edata[e].geometry;
            if eg.get_type() == CurveType::Line {
                if let Ok(l2d) = eg.line() {
                    let fp1 = eg.parameter_2d(eg.first_parameter_3d());
                    let fp2 = eg.parameter_2d(eg.last_parameter_3d());
                    line_edges.push((e, l2d, fp1.min(fp2), fp1.max(fp2)));
                }
            }
        }

        // Hide all edges.
        for e in 1..=ds.nb_edges {
            if !ds.edata[e].selected() || ds.edata[e].vertical() {
                continue;
            }
            let e_geom = ds.edata[e].geometry.clone();
            let (u_sta, _, u_end, _) = ds.edata[e].status.bounds();
            let mut extra_splits: Vec<f64> = Vec::new();

            if e_geom.get_type() == CurveType::Line {
                if let Ok(l1) = e_geom.line() {
                    let d1 = l1.direction();
                    for &(fe_idx, l2, fmin, fmax) in &line_edges {
                        if fe_idx == e
                            || !HlrData::boxes_overlap(&ds.edata[fe_idx].min_max, &ds.edata[e].min_max)
                        {
                            continue;
                        }
                        let d2 = l2.direction();
                        let det = d1.x() * d2.y() - d1.y() * d2.x();
                        if det.abs() > 1e-12 {
                            let dx = l2.location().x() - l1.location().x();
                            let dy = l2.location().y() - l1.location().y();
                            let p2d = (dx * d2.y() - dy * d2.x()) / det;
                            let q2d = (dx * d1.y() - dy * d1.x()) / det;
                            if q2d >= fmin - 1e-7 && q2d <= fmax + 1e-7 {
                                let u3d = e_geom.parameter_3d(p2d);
                                if u3d > u_sta + p_confusion() && u3d < u_end - p_confusion() {
                                    extra_splits.push(u3d);
                                }
                            }
                        }
                    }
                }
            }

            ds.edata[e].status = compute_visibility_status(
                u_sta,
                u_end,
                &extra_splits,
                |u| e_geom.value_3d(u).ok(),
                None,
                &mut is_hidden,
            );
        }

        // Hide all silhouette / outline curves.
        for idx in 0..ds.outlines.len() {
            let fi = ds.outlines[idx].face_index;
            let curve = ds.outlines[idx].curve.clone();
            let (u_sta, _, u_end, _) = ds.outlines[idx].status.bounds();
            ds.outlines[idx].status = compute_visibility_status(
                u_sta,
                u_end,
                &[],
                |u| curve.value(u),
                Some(fi),
                &mut is_hidden,
            );
        }

        let _ = (EdgeBuilder::build, EdgeIList::add_interference, EdgeInterferenceTool::new, SimpleGeomAdapter { p1: 0.0, t1: 0.0, v1: 0, p2: 0.0, t2: 0.0, v2: 0 }, Interference::new, Intersection::new, Coincidence::new);
    }

    /// Hide edges of `ds` behind a single face `fi` (1-based).
    pub fn hide(ds: &mut HlrData, fi: usize) {
        if fi == 0 || fi > ds.nb_faces {
            return;
        }
        if !ds.fdata[fi].selected() || !ds.fdata[fi].hiding() || ds.fdata[fi].side() {
            return;
        }
        let Some(face) = ds.fdata[fi].face.clone() else {
            return;
        };
        let Ok(mut cfi) = CurvesFaceIntersector::with_tolerance(&face, 1e-8, true, true) else {
            return;
        };
        let mut fbb = BndBox::new();
        let bb_opt = if brep_bnd_lib::add(face.as_shape(), &mut fbb, false).is_ok()
            && !fbb.is_void()
            && !fbb.is_whole()
        {
            fbb.get().ok().map(|(x0, y0, z0, x1, y1, z1)| [x0, y0, z0, x1, y1, z1])
        } else {
            None
        };
        let shape_scale = bb_opt
            .map(|b| ((b[3] - b[0]).powi(2) + (b[4] - b[1]).powi(2) + (b[5] - b[2]).powi(2)).sqrt().max(1.0))
            .unwrap_or(1.0);
        let eps_hit = 1e-8 * shape_scale;
        let is_persp = ds.proj.perspective();
        let inv_trsf = *ds.proj.inverted_transformation();
        let ortho_dir = {
            let mut v = Vec3::new(0.0, 0.0, 1.0);
            v.transform(&inv_trsf);
            Dir::from_xyz(v.xyz())
                .unwrap_or_else(|_| Dir::from_xyz_unchecked(occt_gp::XYZ::new(0.0, 0.0, 1.0)))
        };
        let persp_eye = if is_persp {
            let mut p = Pnt::new(0.0, 0.0, ds.proj.focus().unwrap_or(0.0));
            p.transform(&inv_trsf);
            p
        } else {
            Pnt::new(0.0, 0.0, 0.0)
        };
        let mut is_hidden = |p3d: Pnt, _skip: Option<usize>| -> bool {
            let (ray, t_max) = if is_persp {
                let v = Vec3::from_points(&p3d, &persp_eye);
                let dist = v.magnitude();
                if dist <= eps_hit { return false; }
                let Ok(d) = Dir::from_xyz(v.xyz()) else { return false; };
                (Lin::new(Ax1::new(p3d, d)), dist - eps_hit)
            } else {
                (Lin::new(Ax1::new(p3d, ortho_dir)), 1e9)
            };
            if let Some(bb) = bb_opt {
                if !ray_hits_aabb(&ray, eps_hit, t_max, bb, 1e-4) {
                    return false;
                }
            }
            if cfi.perform(&ray, eps_hit, t_max).is_ok() {
                for k in 1..=cfi.nb_pnt() {
                    let t = cfi.w_parameter(k);
                    if t > eps_hit && t < t_max {
                        return true;
                    }
                }
            }
            false
        };
        let face_mm = ds.fdata[fi].wires.min_max;
        for e in 1..=ds.nb_edges {
            if !ds.edata[e].selected() || ds.edata[e].vertical() || ds.edata[e].status.all_hidden() {
                continue;
            }
            if !HlrData::boxes_overlap(&face_mm, &ds.edata[e].min_max) {
                continue;
            }
            let e_geom = ds.edata[e].geometry.clone();
            let (u_sta, _, u_end, _) = ds.edata[e].status.bounds();
            let st = compute_visibility_status(u_sta, u_end, &[], |u| e_geom.value_3d(u).ok(), None, &mut is_hidden);
            let mut it = EdgeIterator::new();
            it.init_hidden(&st);
            while it.more_hidden() {
                let (a, ta, b, tb) = it.hidden();
                if b - a > 1e-9 * (u_end - u_sta) {
                    ds.edata[e].status.hide(a, ta, b, tb, false, false);
                }
                it.next_hidden(&st);
            }
        }
    }
}

fn is_edge_smooth(e: &Edge, f1: &Face, f2: &Face) -> bool {
    let (u1, u2) = tool::range(e);
    if !u1.is_finite() || !u2.is_finite() || (u2 - u1).abs() <= p_confusion() {
        return false;
    }
    let um = 0.5 * (u1 + u2);
    let face_norm = |f: &Face| -> Option<Vec3> {
        let (Some(pc), _, _, _) = tool::curve_on_surface(e, f) else {
            return None;
        };
        let uv = pc.value(um).ok()?;
        let bas = BRepAdaptorSurface::new(f, false).ok()?;
        let sd = bas.d1(uv.x(), uv.y()).ok()?;
        let mut n = sd.d1u.crossed(&sd.d1v);
        if n.normalize().is_err() {
            return None;
        }
        if f.orientation() == Orientation::Reversed {
            n.reverse();
        }
        Some(n)
    };
    let (Some(n1), Some(n2)) = (face_norm(f1), face_norm(f2)) else {
        return false;
    };
    n1.dot(&n2) > 1.0 - 1e-6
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

        // Collect unique non-degenerated edges, seam edges, and edge->face adjacencies.
        let mut edges: Vec<Edge> = Vec::new();
        let mut edge_idx_map: HashMap<SameShapeKey, usize> = HashMap::new();
        let mut edge_to_faces: HashMap<SameShapeKey, Vec<usize>> = HashMap::new();
        let mut seam_edges: HashSet<SameShapeKey> = HashSet::new();
        let mut vert_idx_map: HashMap<SameShapeKey, usize> = HashMap::new();

        for (fi, (f, _)) in faces.iter().enumerate() {
            let mut e_exp = TopExpExplorer::new(f.as_shape(), ShapeEnum::Edge, ShapeEnum::Vertex);
            while e_exp.more() {
                if e_exp.current().shape_type() == ShapeEnum::Edge {
                    let e = Edge::from_shape_unchecked(e_exp.current().clone());
                    if !tool::degenerated(&e) {
                        let key = SameShapeKey(e.as_shape().clone());
                        if tool::is_closed_on_face(&e, f) {
                            seam_edges.insert(key.clone());
                        }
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
            let ekey = SameShapeKey(e.as_shape().clone());
            if seam_edges.contains(&ekey) {
                reg1 = true;
                regn = true;
            } else if let Some(adj) = edge_to_faces.get(&ekey) {
                if adj.len() == 2 {
                    let rg = tool::continuity_faces(e, &faces[adj[0]].0, &faces[adj[1]].0);
                    reg1 = matches!(rg, Continuity::G1 | Continuity::C1 | Continuity::G2 | Continuity::C2 | Continuity::C3 | Continuity::CN);
                    regn = matches!(rg, Continuity::G2 | Continuity::C2 | Continuity::C3 | Continuity::CN);
                    if !reg1 && is_edge_smooth(e, &faces[adj[0]].0, &faces[adj[1]].0) {
                        reg1 = true;
                    }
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
                            let lines = cont.lines().to_vec();
                            for line in &lines {
                                match line.type_contour() {
                                    IType::Lin => {
                                        if let Ok(lin) = line.line() {
                                            if line.nb_vertex() >= 2 {
                                                let a = line.vertex(1).parameter_on_line();
                                                let b = line.vertex(line.nb_vertex()).parameter_on_line();
                                                let (u1, u2) = if a <= b { (a, b) } else { (b, a) };
                                                if u2 - u1 > p_confusion() {
                                                    ds.outlines.push(OutlineData {
                                                        face_index: fi,
                                                        curve: OutlineCurve3d::Line(lin),
                                                        status: EdgeStatus::new(u1, 1e-9, u2, 1e-9),
                                                    });
                                                }
                                            }
                                        }
                                    }
                                    IType::Circle => {
                                        if let Ok(circ) = line.circle() {
                                            let (u1, u2) = if line.nb_vertex() >= 2 {
                                                let a = line.vertex(1).parameter_on_line();
                                                let b = line.vertex(line.nb_vertex()).parameter_on_line();
                                                if a <= b { (a, b) } else { (b, a) }
                                            } else {
                                                (0.0, 2.0 * PI)
                                            };
                                            if u2 - u1 > p_confusion() {
                                                ds.outlines.push(OutlineData {
                                                    face_index: fi,
                                                    curve: OutlineCurve3d::Circle(circ),
                                                    status: EdgeStatus::new(u1, 1e-9, u2, 1e-9),
                                                });
                                            }
                                        }
                                    }
                                    IType::Walking => {
                                        let n = line.nb_pnts();
                                        if n >= 2 {
                                            let pts: Vec<Pnt> = (1..=n)
                                                .map(|k| *line.point(k).value())
                                                .collect();
                                            ds.outlines.push(OutlineData {
                                                face_index: fi,
                                                curve: OutlineCurve3d::Polyline(pts),
                                                status: EdgeStatus::new(0.0, 1e-9, (n - 1) as f64, 1e-9),
                                            });
                                        }
                                    }
                                    IType::Restriction => {}
                                }
                            }
                            ds.face_outlines[fi] = lines;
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
        Hider::hide_all(ds);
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
        // Emit Contap analytic/parametric outline curves in outline bucket (typ == 2, visible and hidden).
        if typ == 2 {
            let dz = Dir::from_xyz_unchecked(occt_gp::XYZ::new(0.0, 0.0, 1.0));
            for ol in &ds.outlines {
                let mut intervals: Vec<(f64, f64)> = Vec::new();
                let mut it = EdgeIterator::new();
                if visible {
                    it.init_visible(&ol.status);
                    while it.more_visible() {
                        let (sta, _, end, _) = it.visible(&ol.status);
                        if end - sta > p_confusion() {
                            intervals.push((sta, end));
                        }
                        it.next_visible();
                    }
                } else {
                    it.init_hidden(&ol.status);
                    while it.more_hidden() {
                        let (sta, _, end, _) = it.hidden();
                        if end - sta > p_confusion() {
                            intervals.push((sta, end));
                        }
                        it.next_hidden(&ol.status);
                    }
                }
                for (u1, u2) in intervals {
                    match &ol.curve {
                        OutlineCurve3d::Line(lin) => {
                            let p1 = ds.proj.project_2d(&elclib::value_lin(u1, lin));
                            let p2 = ds.proj.project_2d(&elclib::value_lin(u2, lin));
                            if p1.square_distance(&p2) > 1e-20 {
                                let d = Vec2d::from_points(&p1, &p2);
                                if let Ok(dir) = Dir2d::new(d.x(), d.y()) {
                                    out.push(HlrEdge2d {
                                        kind: HlrEdge2dKind::Line(Lin2d::new(p1, dir)),
                                        p_start: p1,
                                        p_end: p2,
                                        u1,
                                        u2,
                                        edge_type,
                                        visible,
                                        source_index: ol.face_index as i32,
                                    });
                                }
                            }
                        }
                        OutlineCurve3d::Circle(circ) => {
                            let mut emitted = false;
                            if !ds.proj.perspective() {
                                let mut d1 = *circ.axis().direction();
                                d1.transform(ds.proj.transformation());
                                let mut pc = *circ.location();
                                pc.transform(ds.proj.transformation());
                                if d1.is_parallel(&dz, angular()) {
                                    let mut xdir = Vec3::from_dir(circ.x_axis().direction());
                                    let mut ydir = Vec3::from_dir(circ.y_axis().direction());
                                    xdir.transform(ds.proj.transformation());
                                    ydir.transform(ds.proj.transformation());
                                    if let (Ok(xd2), Ok(yd2)) =
                                        (Dir2d::new(xdir.x(), xdir.y()), Dir2d::new(ydir.x(), ydir.y()))
                                    {
                                        let ax = Ax22d::new(Pnt2d::new(pc.x(), pc.y()), xd2, yd2);
                                        if let Ok(c2d) = Circ2d::from_ax22d(&ax, circ.radius()) {
                                            let p_start = elclib::value_circ2d(u1, &c2d);
                                            let p_end = elclib::value_circ2d(u2, &c2d);
                                            out.push(HlrEdge2d {
                                                kind: HlrEdge2dKind::Circle(c2d),
                                                p_start,
                                                p_end,
                                                u1,
                                                u2,
                                                edge_type,
                                                visible,
                                                source_index: ol.face_index as i32,
                                            });
                                            emitted = true;
                                        }
                                    }
                                } else if d1.dot(&dz).abs() >= angular() * 10.0 {
                                    if let Ok(d3) = d1.crossed(&dz) {
                                        let mut d2 = *circ.x_axis().direction();
                                        d2.transform(ds.proj.transformation());
                                        let ox = d3.angle_with_ref(&d2, &d1);
                                        if let (Ok(x2), Ok(y_vec)) =
                                            (Dir2d::new(d3.x(), d3.y()), d1.crossed(&d3))
                                        {
                                            if let Ok(y2) = Dir2d::new(y_vec.x(), y_vec.y()) {
                                                let maj = circ.radius();
                                                let min = maj * d1.dot(&dz).abs();
                                                let ax = Ax22d::new(Pnt2d::new(pc.x(), pc.y()), x2, y2);
                                                if let Ok(el2d) = Elips2d::from_ax22d(&ax, maj, min) {
                                                    let eu1 = u1 + ox;
                                                    let eu2 = u2 + ox;
                                                    let p_start = elclib::value_elips2d(eu1, &el2d);
                                                    let p_end = elclib::value_elips2d(eu2, &el2d);
                                                    out.push(HlrEdge2d {
                                                        kind: HlrEdge2dKind::Ellipse(el2d),
                                                        p_start,
                                                        p_end,
                                                        u1: eu1,
                                                        u2: eu2,
                                                        edge_type,
                                                        visible,
                                                        source_index: ol.face_index as i32,
                                                    });
                                                    emitted = true;
                                                }
                                            }
                                        }
                                    }
                                }
                            }
                            if !emitted {
                                let n = 128usize;
                                let mut pts = Vec::with_capacity(n + 1);
                                for i in 0..=n {
                                    let u = u1 + (u2 - u1) * (i as f64 / n as f64);
                                    pts.push(ds.proj.project_2d(&elclib::value_circ(u, circ)));
                                }
                                out.push(HlrEdge2d {
                                    kind: HlrEdge2dKind::Polyline(pts.clone()),
                                    p_start: pts[0],
                                    p_end: *pts.last().unwrap(),
                                    u1,
                                    u2,
                                    edge_type,
                                    visible,
                                    source_index: ol.face_index as i32,
                                });
                            }
                        }
                        OutlineCurve3d::Polyline(pts3d) => {
                            if pts3d.len() >= 2 {
                                let mut pts = Vec::new();
                                if let Some(p0) = ol.curve.value(u1) {
                                    pts.push(ds.proj.project_2d(&p0));
                                }
                                let i_start = (u1.floor() as usize) + 1;
                                let i_end = (u2.ceil() as usize).saturating_sub(1).min(pts3d.len() - 1);
                                for k in i_start..=i_end {
                                    if (k as f64) > u1 + 1e-9 && (k as f64) < u2 - 1e-9 {
                                        pts.push(ds.proj.project_2d(&pts3d[k]));
                                    }
                                }
                                if let Some(p1) = ol.curve.value(u2) {
                                    pts.push(ds.proj.project_2d(&p1));
                                }
                                if pts.len() >= 2 {
                                    out.push(HlrEdge2d {
                                        kind: HlrEdge2dKind::Polyline(pts.clone()),
                                        p_start: pts[0],
                                        p_end: *pts.last().unwrap(),
                                        u1,
                                        u2,
                                        edge_type,
                                        visible,
                                        source_index: ol.face_index as i32,
                                    });
                                }
                            }
                        }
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

// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0
//
// Pure-Rust CAD file I/O (STEP AP214/AP242 and STL) for occt-rs.

//! ISO 10303-21 STEP AP214 writer (`write_step`).

use std::collections::{HashMap, HashSet};
use std::fmt::Write as _;

use occt_geom::geom2d::GeomCurve2d;
use occt_geom::{
    Curve, GeomCurve, GeomSurface, SphericalSurface, Surface, SurfaceOfRevolution,
};
use occt_gp::{precision, Ax1, Ax2, Ax3, Dir, Pnt, Vec3};
use occt_shapeanalysis::shape_analysis::outer_wire;
use occt_topo::brep::tool as bt;
use occt_topo::top_exp::{self, Explorer};
use occt_topo::topods::Iterator as TIter;
use occt_topo::{Edge, Face, Location, Orientation, Shape, ShapeEnum, Shell, Solid, Vertex, Wire};

use crate::error::{IoError, Result};

/// Format a finite `f64` as a valid ISO 10303-21 REAL literal (always containing `.` and
/// uppercase `E`, never `-0.`).
fn fmt_real(mut v: f64) -> String {
    if !v.is_finite() {
        v = 0.0;
    }
    if v == 0.0 {
        return "0.".to_string();
    }
    let s = format!("{v:?}");
    let s = s.replace('e', "E");
    if let Some(e_pos) = s.find('E') {
        let (mant, exp) = s.split_at(e_pos);
        if mant.contains('.') {
            format!("{mant}{exp}")
        } else {
            format!("{mant}.{exp}")
        }
    } else if s.contains('.') {
        s
    } else {
        format!("{s}.")
    }
}

/// Escape a string for STEP `'...'` literals (`'` -> `''`).
fn escape_step_str(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for ch in s.chars() {
        if ch == '\'' {
            out.push_str("''");
        } else if ch.is_ascii() && !ch.is_ascii_control() {
            out.push(ch);
        } else {
            out.push('_');
        }
    }
    out
}

fn fmt_bool(b: bool) -> &'static str {
    if b {
        ".T."
    } else {
        ".F."
    }
}

fn fmt_ref_list(ids: &[u64]) -> String {
    let mut s = String::from("(");
    for (i, id) in ids.iter().enumerate() {
        if i > 0 {
            s.push(',');
        }
        let _ = write!(s, "#{id}");
    }
    s.push(')');
    s
}

fn fmt_int_list(vals: &[i32]) -> String {
    let mut s = String::from("(");
    for (i, v) in vals.iter().enumerate() {
        if i > 0 {
            s.push(',');
        }
        let _ = write!(s, "{v}");
    }
    s.push(')');
    s
}

fn fmt_real_list(vals: &[f64]) -> String {
    let mut s = String::from("(");
    for (i, &v) in vals.iter().enumerate() {
        if i > 0 {
            s.push(',');
        }
        s.push_str(&fmt_real(v));
    }
    s.push(')');
    s
}

/// Quantize a 3D point onto a fine integer grid (`1e-9` mm) for canonical map keys.
fn quantize_pnt(p: &Pnt) -> (i64, i64, i64) {
    const INV_STEP: f64 = 1e9;
    (
        (p.x() * INV_STEP).round() as i64,
        (p.y() * INV_STEP).round() as i64,
        (p.z() * INV_STEP).round() as i64,
    )
}

/// Spatial bucket index (cell size `1e-5` mm) for coincident vertex deduplication
/// within `precision::confusion()` (`1e-7` mm).
fn spatial_cell(p: &Pnt) -> (i64, i64, i64) {
    const INV_CELL: f64 = 1e5;
    (
        (p.x() * INV_CELL).floor() as i64,
        (p.y() * INV_CELL).floor() as i64,
        (p.z() * INV_CELL).floor() as i64,
    )
}

/// Canonical geometric key for a `Location` based on its 3x4 `Trsf` entries, so two distinct
/// `Location` Arc chains representing the exact same rigid transform deduplicate identically.
fn location_trsf_key(loc: &Location) -> [i64; 12] {
    if loc.is_identity() {
        return [
            1_000_000_000, 0, 0, 0,
            0, 1_000_000_000, 0, 0,
            0, 0, 1_000_000_000, 0,
        ];
    }
    let t = loc.transformation();
    let mut key = [0i64; 12];
    let mut idx = 0usize;
    for r in 1..=3 {
        for c in 1..=4 {
            let v = t.value(r, c).unwrap_or(0.0);
            key[idx] = (v * 1e9).round() as i64;
            idx += 1;
        }
    }
    key
}

struct BoundEdge {
    /// `None` for degenerated edges (included during UV ordering so pole transitions stay
    /// UV-continuous, then omitted when emitting `ORIENTED_EDGE`).
    ec_id: Option<u64>,
    sv: u64,
    ev: u64,
    sense: bool,
    uv_start: Option<(f64, f64)>,
    uv_end: Option<(f64, f64)>,
}

fn uv_dist(a: Option<(f64, f64)>, b: Option<(f64, f64)>) -> f64 {
    match (a, b) {
        (Some((u1, v1)), Some((u2, v2))) => (u1 - u2).hypot(v1 - v2),
        _ => f64::INFINITY,
    }
}

/// Choose the best unused edge in `items` starting at `cur_vid`, preferring UV pcurve
/// continuity (within `1e-3`) and avoiding immediate seam reversals when possible.
fn pick_next_bound_edge(
    items: &[BoundEdge],
    used: &[bool],
    cur_vid: u64,
    cur_uv: Option<(f64, f64)>,
    prev_ec: Option<u64>,
) -> Option<usize> {
    const UV_TOL: f64 = 1e-3;
    let mut best: Option<(usize, bool, bool, f64)> = None; // (idx, uv_match, not_seam_rev, dist)
    for (i, item) in items.iter().enumerate() {
        if used[i] || item.sv != cur_vid {
            continue;
        }
        let d = uv_dist(cur_uv, item.uv_start);
        let uv_match = d < UV_TOL;
        let not_seam_rev = !(prev_ec.is_some() && item.ec_id == prev_ec);
        let better = match best {
            None => true,
            Some((_, best_match, best_nsr, best_d)) => {
                if uv_match != best_match {
                    uv_match
                } else if uv_match {
                    // Both match in UV: prefer closer UV, then avoid seam backtrack.
                    if (d - best_d).abs() > 1e-9 {
                        d < best_d
                    } else {
                        not_seam_rev && !best_nsr
                    }
                } else if not_seam_rev != best_nsr {
                    not_seam_rev
                } else {
                    d < best_d
                }
            }
        };
        if better {
            best = Some((i, uv_match, not_seam_rev, d));
        }
    }
    best.map(|(i, _, _, _)| i)
}

/// Order wire edges into a valid head-to-tail Eulerian cycle (`curr.ev == next.sv`) using
/// UV-guided Hierholzer splicing so seam edges and degree >= 2 vertices never strand sub-cycles.
fn order_bound_edges(items: &[BoundEdge]) -> Vec<usize> {
    const UV_TOL: f64 = 1e-3;
    let n = items.len();
    if n <= 1 {
        return (0..n).collect();
    }
    let mut used = vec![false; n];

    let walk_from = |start_idx: usize, used: &mut [bool]| -> Vec<usize> {
        let mut path = Vec::new();
        used[start_idx] = true;
        path.push(start_idx);
        let start_vid = items[start_idx].sv;
        let start_uv = items[start_idx].uv_start;
        loop {
            let last = *path.last().unwrap();
            let cur_vid = items[last].ev;
            let cur_uv = items[last].uv_end;
            let prev_ec = items[last].ec_id;
            let Some(next_idx) = pick_next_bound_edge(items, used, cur_vid, cur_uv, prev_ec) else {
                break;
            };
            // If we have closed a UV-continuous cycle back to `(start_vid, start_uv)` and the
            // only remaining outgoing edges at `start_vid` live on a different UV seam copy,
            // stop here so Hierholzer splicing inserts that copy at its own UV junction.
            if cur_vid == start_vid
                && uv_dist(cur_uv, start_uv) < UV_TOL
                && uv_dist(cur_uv, items[next_idx].uv_start) >= UV_TOL
            {
                break;
            }
            used[next_idx] = true;
            path.push(next_idx);
        }
        path
    };

    let first_start = (0..n).find(|&i| items[i].ec_id.is_some()).unwrap_or(0);
    let mut cycle = walk_from(first_start, &mut used);

    while used.iter().any(|&u| !u) {
        let mut best_splice: Option<(usize, usize, bool, f64)> = None;
        for (pos, &edge_idx) in cycle.iter().enumerate() {
            let v = items[edge_idx].ev;
            let uv_e = items[edge_idx].uv_end;
            let prev_ec = items[edge_idx].ec_id;
            if let Some(cand) = pick_next_bound_edge(items, &used, v, uv_e, prev_ec) {
                let d = uv_dist(uv_e, items[cand].uv_start);
                let is_match = d < UV_TOL;
                let better = match best_splice {
                    None => true,
                    Some((_, _, best_match, best_d)) => {
                        (is_match && !best_match) || (is_match == best_match && d < best_d)
                    }
                };
                if better {
                    best_splice = Some((pos, cand, is_match, d));
                }
            }
        }
        if let Some((pos, cand, _, _)) = best_splice {
            let sub = walk_from(cand, &mut used);
            cycle.splice(pos + 1..pos + 1, sub);
        } else {
            let next_start = (0..n).find(|&i| !used[i]).unwrap();
            let sub = walk_from(next_start, &mut used);
            cycle.extend(sub);
        }
    }

    cycle
}

struct StepWriter {
    next_id: u64,
    data: String,
    /// Exact vertex cache keyed by `(TShape address, quantized world coordinates)`.
    vertex_map: HashMap<(usize, (i64, i64, i64)), u64>,
    /// Spatial index of emitted `VERTEX_POINT` entities for coincidence deduplication (OCCT #1776).
    vertex_spatial: HashMap<(i64, i64, i64), Vec<(Pnt, u64)>>,
    /// Edge cache keyed by `(TShape address, canonical Trsf matrix)` -> `(edge_curve_id, v1_id, v2_id)`.
    edge_map: HashMap<(usize, [i64; 12]), (u64, u64, u64)>,
}

impl StepWriter {
    fn new() -> Self {
        Self {
            next_id: 1,
            data: String::with_capacity(8192),
            vertex_map: HashMap::new(),
            vertex_spatial: HashMap::new(),
            edge_map: HashMap::new(),
        }
    }

    fn emit(&mut self, body: &str) -> u64 {
        let id = self.next_id;
        self.next_id += 1;
        let _ = writeln!(self.data, "#{id} = {body};");
        id
    }

    fn write_point(&mut self, p: &Pnt) -> u64 {
        let body = format!(
            "CARTESIAN_POINT('',({},{},{}))",
            fmt_real(p.x()),
            fmt_real(p.y()),
            fmt_real(p.z())
        );
        self.emit(&body)
    }

    fn write_dir(&mut self, d: &Dir) -> u64 {
        let body = format!(
            "DIRECTION('',({},{},{}))",
            fmt_real(d.x()),
            fmt_real(d.y()),
            fmt_real(d.z())
        );
        self.emit(&body)
    }

    fn write_vector(&mut self, d: &Dir, mag: f64) -> u64 {
        let did = self.write_dir(d);
        let body = format!("VECTOR('',#{did},{})", fmt_real(mag));
        self.emit(&body)
    }

    fn write_axis1(&mut self, ax1: &Ax1) -> u64 {
        let pid = self.write_point(ax1.location());
        let did = self.write_dir(ax1.direction());
        let body = format!("AXIS1_PLACEMENT('',#{pid},#{did})");
        self.emit(&body)
    }

    fn write_axis2(&mut self, ax2: &Ax2) -> u64 {
        let pid = self.write_point(ax2.location());
        let zid = self.write_dir(ax2.direction());
        let xid = self.write_dir(ax2.x_direction());
        let body = format!("AXIS2_PLACEMENT_3D('',#{pid},#{zid},#{xid})");
        self.emit(&body)
    }

    fn write_axis2_from_ax3(&mut self, ax3: &Ax3) -> u64 {
        let pid = self.write_point(ax3.location());
        let zid = self.write_dir(ax3.direction());
        let xid = self.write_dir(ax3.x_direction());
        let body = format!("AXIS2_PLACEMENT_3D('',#{pid},#{zid},#{xid})");
        self.emit(&body)
    }

    fn write_vertex(&mut self, v: &Vertex) -> u64 {
        let p = bt::pnt(v);
        let key = (v.tshape_addr(), quantize_pnt(&p));
        if let Some(&id) = self.vertex_map.get(&key) {
            return id;
        }
        // Check spatially coincident vertices within precision::confusion() so outer/inner wires
        // or edges touching at the same point always share a single VERTEX_POINT (OCCT #1776).
        let (cx, cy, cz) = spatial_cell(&p);
        let tol = precision::confusion();
        for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    if let Some(bucket) = self.vertex_spatial.get(&(cx + dx, cy + dy, cz + dz)) {
                        for &(existing_p, vid) in bucket {
                            if p.distance(&existing_p) <= tol {
                                self.vertex_map.insert(key, vid);
                                return vid;
                            }
                        }
                    }
                }
            }
        }
        let pid = self.write_point(&p);
        let vid = self.emit(&format!("VERTEX_POINT('',#{pid})"));
        self.vertex_map.insert(key, vid);
        self.vertex_spatial
            .entry((cx, cy, cz))
            .or_default()
            .push((p, vid));
        vid
    }

    fn write_bspline_curve(
        &mut self,
        degree: i32,
        poles: &[Pnt],
        weights: Option<&[f64]>,
        knots: &[f64],
        mults: &[i32],
        closed: bool,
    ) -> u64 {
        let pole_ids: Vec<u64> = poles.iter().map(|p| self.write_point(p)).collect();
        let poles_s = fmt_ref_list(&pole_ids);
        let mults_s = fmt_int_list(mults);
        let knots_s = fmt_real_list(knots);
        let closed_s = fmt_bool(closed);
        if let Some(w) = weights {
            let weights_s = fmt_real_list(w);
            let body = format!(
                "( BOUNDED_CURVE() \
                 B_SPLINE_CURVE({degree},{poles_s},.UNSPECIFIED.,{closed_s},.F.) \
                 B_SPLINE_CURVE_WITH_KNOTS({mults_s},{knots_s},.UNSPECIFIED.) \
                 CURVE() \
                 GEOMETRIC_REPRESENTATION_ITEM() \
                 RATIONAL_B_SPLINE_CURVE({weights_s}) \
                 REPRESENTATION_ITEM('') )"
            );
            self.emit(&body)
        } else {
            let body = format!(
                "B_SPLINE_CURVE_WITH_KNOTS('',{degree},{poles_s},.UNSPECIFIED.,{closed_s},.F.,{mults_s},{knots_s},.UNSPECIFIED.)"
            );
            self.emit(&body)
        }
    }

    fn write_curve(&mut self, curve: &Curve, unwrap_trimmed: bool) -> Result<u64> {
        match curve {
            Curve::Line(l) => {
                let pos = l.position();
                let pid = self.write_point(pos.location());
                let vid = self.write_vector(pos.direction(), 1.0);
                Ok(self.emit(&format!("LINE('',#{pid},#{vid})")))
            }
            Curve::Circle(c) => {
                let ax = self.write_axis2(c.position());
                Ok(self.emit(&format!("CIRCLE('',#{ax},{})", fmt_real(c.radius()))))
            }
            Curve::Ellipse(e) => {
                let ax = self.write_axis2(e.position());
                Ok(self.emit(&format!(
                    "ELLIPSE('',#{ax},{},{})",
                    fmt_real(e.major_radius()),
                    fmt_real(e.minor_radius())
                )))
            }
            Curve::Parabola(p) => {
                let ax = self.write_axis2(p.position());
                Ok(self.emit(&format!(
                    "PARABOLA('',#{ax},{})",
                    fmt_real(p.focal())
                )))
            }
            Curve::Hyperbola(h) => {
                let ax = self.write_axis2(h.position());
                Ok(self.emit(&format!(
                    "HYPERBOLA('',#{ax},{},{})",
                    fmt_real(h.major_radius()),
                    fmt_real(h.minor_radius())
                )))
            }
            Curve::BSpline(bs) => {
                if bs.is_periodic() {
                    let mut unp = bs.clone();
                    unp.set_not_periodic();
                    let closed = unp.is_closed();
                    Ok(self.write_bspline_curve(
                        unp.degree(),
                        unp.poles(),
                        unp.weights_opt(),
                        unp.knots(),
                        unp.multiplicities(),
                        closed,
                    ))
                } else {
                    let closed = bs.is_closed();
                    Ok(self.write_bspline_curve(
                        bs.degree(),
                        bs.poles(),
                        bs.weights_opt(),
                        bs.knots(),
                        bs.multiplicities(),
                        closed,
                    ))
                }
            }
            Curve::Bezier(bz) => {
                let deg = bz.degree();
                let closed = bz.is_closed();
                let mults = [deg + 1, deg + 1];
                let knots = [0.0, 1.0];
                Ok(self.write_bspline_curve(
                    deg,
                    bz.poles(),
                    bz.weights_opt(),
                    &knots,
                    &mults,
                    closed,
                ))
            }
            Curve::Trimmed(tc) => {
                if unwrap_trimmed {
                    self.write_curve(tc.basis_curve(), true)
                } else {
                    let basis = tc.basis_curve();
                    let basis_id = self.write_curve(basis, true)?;
                    // ISO 10303-42 PARABOLA uses P(t) = O + f*t^2*X + 2*f*t*Y, whereas OCCT uses
                    // P(u) = O + (u^2/(4*f))*X + u*Y, so t = u / (2*f).
                    let param_scale = match &**basis {
                        Curve::Parabola(p) if p.focal() > 0.0 => 1.0 / (2.0 * p.focal()),
                        _ => 1.0,
                    };
                    let u1 = tc.first_parameter() * param_scale;
                    let u2 = tc.last_parameter() * param_scale;
                    let p1 = tc.start_point()?;
                    let p2 = tc.end_point()?;
                    let p1_id = self.write_point(&p1);
                    let p2_id = self.write_point(&p2);
                    let body = format!(
                        "TRIMMED_CURVE('',#{basis_id},(#{p1_id},PARAMETER_VALUE({})),(#{p2_id},PARAMETER_VALUE({})),.T.,.CARTESIAN.)",
                        fmt_real(u1),
                        fmt_real(u2)
                    );
                    Ok(self.emit(&body))
                }
            }
            Curve::Offset(_) => Err(IoError::UnsupportedEntity(format!(
                "curve type {} not supported in STEP writer",
                curve.type_name()
            ))),
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn write_bspline_surface(
        &mut self,
        u_deg: i32,
        v_deg: i32,
        nb_u: usize,
        nb_v: usize,
        poles: &[Pnt],
        weights: Option<&[f64]>,
        u_knots: &[f64],
        v_knots: &[f64],
        u_mults: &[i32],
        v_mults: &[i32],
        u_closed: bool,
        v_closed: bool,
    ) -> u64 {
        let mut pole_rows = String::from("(");
        for iu in 0..nb_u {
            if iu > 0 {
                pole_rows.push(',');
            }
            let row_ids: Vec<u64> = (0..nb_v)
                .map(|iv| self.write_point(&poles[iu * nb_v + iv]))
                .collect();
            pole_rows.push_str(&fmt_ref_list(&row_ids));
        }
        pole_rows.push(')');

        let um_s = fmt_int_list(u_mults);
        let vm_s = fmt_int_list(v_mults);
        let uk_s = fmt_real_list(u_knots);
        let vk_s = fmt_real_list(v_knots);
        let uc_s = fmt_bool(u_closed);
        let vc_s = fmt_bool(v_closed);

        if let Some(w) = weights {
            let mut w_rows = String::from("(");
            for iu in 0..nb_u {
                if iu > 0 {
                    w_rows.push(',');
                }
                w_rows.push_str(&fmt_real_list(&w[iu * nb_v..(iu + 1) * nb_v]));
            }
            w_rows.push(')');

            let body = format!(
                "( BOUNDED_SURFACE() \
                 B_SPLINE_SURFACE({u_deg},{v_deg},{pole_rows},.UNSPECIFIED.,{uc_s},{vc_s},.F.) \
                 B_SPLINE_SURFACE_WITH_KNOTS({um_s},{vm_s},{uk_s},{vk_s},.UNSPECIFIED.) \
                 GEOMETRIC_REPRESENTATION_ITEM() \
                 RATIONAL_B_SPLINE_SURFACE({w_rows}) \
                 REPRESENTATION_ITEM('') \
                 SURFACE() )"
            );
            self.emit(&body)
        } else {
            let body = format!(
                "B_SPLINE_SURFACE_WITH_KNOTS('',{u_deg},{v_deg},{pole_rows},.UNSPECIFIED.,{uc_s},{vc_s},.F.,{um_s},{vm_s},{uk_s},{vk_s},.UNSPECIFIED.)"
            );
            self.emit(&body)
        }
    }

    /// Write a `Surface` and return `(surface_entity_id, flip_face_sense)`.
    ///
    /// `flip_face_sense` is `true` when OCCT's `Ax3` is left-handed (`!direct()`) on a curved
    /// elementary surface whose right-handed STEP `AXIS2_PLACEMENT_3D` has the opposite surface normal.
    fn write_surface(&mut self, surf: &Surface) -> Result<(u64, bool)> {
        match surf {
            Surface::RectangularTrimmed(rt) => self.write_surface(rt.basis_surface()),
            Surface::Plane(p) => {
                let mut ax3 = *p.position();
                if !ax3.direct() {
                    // For a plane, flipping Z makes Ax3 right-handed while keeping X and Y (so X x Y = Z_new) identical.
                    ax3.z_reverse();
                }
                let ax = self.write_axis2_from_ax3(&ax3);
                Ok((self.emit(&format!("PLANE('',#{ax})")), false))
            }
            Surface::Cylinder(c) => {
                let pos = *c.position();
                let flip = !pos.direct();
                let ax = self.write_axis2_from_ax3(&pos);
                let id = self.emit(&format!("CYLINDRICAL_SURFACE('',#{ax},{})", fmt_real(c.radius())));
                Ok((id, flip))
            }
            Surface::Cone(c) => {
                let mut pos = *c.position();
                let mut ang = c.semi_angle();
                let mut flip = !pos.direct();
                if ang < 0.0 {
                    // Flip Z and Y to preserve handedness and surface normal while making semi_angle > 0.
                    pos.z_reverse();
                    pos.y_reverse();
                    ang = -ang;
                    flip = !pos.direct();
                }
                let ax = self.write_axis2_from_ax3(&pos);
                let id = self.emit(&format!(
                    "CONICAL_SURFACE('',#{ax},{},{})",
                    fmt_real(c.ref_radius()),
                    fmt_real(ang)
                ));
                Ok((id, flip))
            }
            Surface::Sphere(s) => {
                let pos = *s.position();
                let flip = !pos.direct();
                let ax = self.write_axis2_from_ax3(&pos);
                let id = self.emit(&format!("SPHERICAL_SURFACE('',#{ax},{})", fmt_real(s.radius())));
                Ok((id, flip))
            }
            Surface::Torus(t) => {
                let pos = *t.position();
                let flip = !pos.direct();
                let ax = self.write_axis2_from_ax3(&pos);
                let id = self.emit(&format!(
                    "TOROIDAL_SURFACE('',#{ax},{},{})",
                    fmt_real(t.major_radius()),
                    fmt_real(t.minor_radius())
                ));
                Ok((id, flip))
            }
            Surface::BSpline(bs) => {
                if bs.is_u_periodic() || bs.is_v_periodic() {
                    let mut unp = bs.clone();
                    if unp.is_u_periodic() {
                        unp.set_u_not_periodic();
                    }
                    if unp.is_v_periodic() {
                        unp.set_v_not_periodic();
                    }
                    let nb_u = unp.nb_u_poles() as usize;
                    let nb_v = unp.nb_v_poles() as usize;
                    let id = self.write_bspline_surface(
                        unp.u_degree(),
                        unp.v_degree(),
                        nb_u,
                        nb_v,
                        unp.poles(),
                        unp.weights_opt(),
                        unp.u_knots(),
                        unp.v_knots(),
                        unp.u_multiplicities(),
                        unp.v_multiplicities(),
                        unp.is_u_closed(),
                        unp.is_v_closed(),
                    );
                    Ok((id, false))
                } else {
                    let nb_u = bs.nb_u_poles() as usize;
                    let nb_v = bs.nb_v_poles() as usize;
                    let id = self.write_bspline_surface(
                        bs.u_degree(),
                        bs.v_degree(),
                        nb_u,
                        nb_v,
                        bs.poles(),
                        bs.weights_opt(),
                        bs.u_knots(),
                        bs.v_knots(),
                        bs.u_multiplicities(),
                        bs.v_multiplicities(),
                        bs.is_u_closed(),
                        bs.is_v_closed(),
                    );
                    Ok((id, false))
                }
            }
            Surface::Bezier(bz) => {
                let nb_u = bz.nb_u_poles() as usize;
                let nb_v = bz.nb_v_poles() as usize;
                let u_deg = bz.u_degree();
                let v_deg = bz.v_degree();
                let knots = [0.0, 1.0];
                let um = [u_deg + 1, u_deg + 1];
                let vm = [v_deg + 1, v_deg + 1];
                let weights = if bz.is_u_rational() || bz.is_v_rational() {
                    Some(bz.weights())
                } else {
                    None
                };
                let id = self.write_bspline_surface(
                    u_deg,
                    v_deg,
                    nb_u,
                    nb_v,
                    bz.poles(),
                    weights,
                    &knots,
                    &knots,
                    &um,
                    &vm,
                    false,
                    false,
                );
                Ok((id, false))
            }
            Surface::LinearExtrusion(ext) => {
                let cid = self.write_curve(ext.basis_curve(), false)?;
                let vid = self.write_vector(ext.direction(), 1.0);
                let id = self.emit(&format!("SURFACE_OF_LINEAR_EXTRUSION('',#{cid},#{vid})"));
                Ok((id, false))
            }
            Surface::Revolution(rev) => {
                let cid = self.write_curve(rev.basis_curve(), false)?;
                let aid = self.write_axis1(&rev.axis());
                let id = self.emit(&format!("SURFACE_OF_REVOLUTION('',#{cid},#{aid})"));
                Ok((id, false))
            }
            Surface::Offset(o) => {
                // STEP offsets along its basis's normal; where that is OCCT's reversed (`flip`), so is the
                // distance.
                let (bid, flip) = self.write_surface(o.basis_surface())?;
                let d = if flip { -o.offset() } else { o.offset() };
                let id = self.emit(&format!("OFFSET_SURFACE('',#{bid},{},.F.)", fmt_real(d)));
                Ok((id, flip))
            }
        }
    }

    /// Collect tight `(u_min, u_max, v_min, v_max)` bounds of a face from its edge pcurves.
    fn face_uv_bounds(face: &Face) -> Option<(f64, f64, f64, f64)> {
        const SAMPLES: usize = 32;
        let mut umin = f64::INFINITY;
        let mut umax = f64::NEG_INFINITY;
        let mut vmin = f64::INFINITY;
        let mut vmax = f64::NEG_INFINITY;
        let mut ex = Explorer::find(face.as_shape(), ShapeEnum::Edge);
        while ex.more() {
            let e = Edge::from_shape_unchecked(ex.current().clone());
            ex.next();
            let (pc_opt, pf, pl, _) = bt::curve_on_surface(&e, face);
            let Some(pc) = pc_opt else {
                continue;
            };
            if !pf.is_finite() || !pl.is_finite() {
                continue;
            }
            for k in 0..=SAMPLES {
                let t = pf + (pl - pf) * (k as f64 / SAMPLES as f64);
                if let Ok(p) = pc.value(t) {
                    let (u, v) = (p.x(), p.y());
                    if u.is_finite() && v.is_finite() {
                        umin = umin.min(u);
                        umax = umax.max(u);
                        vmin = vmin.min(v);
                        vmax = vmax.max(v);
                    }
                }
            }
        }
        if umin.is_finite() && umax.is_finite() && vmin.is_finite() && vmax.is_finite() {
            Some((umin, umax, vmin, vmax))
        } else {
            None
        }
    }

    /// For a small spherical cap whose boundary lies near the sphere's poles, equator, or seam,
    /// return a right-handed `Ax3` on the exact same sphere whose poles, equator, and seam all
    /// stay far from the cap. Returns `None` if the original frame is already well-conditioned
    /// or the face is not a small cap.
    fn orient_sphere_frame_for_face(sph: &SphericalSurface, face: &Face) -> Option<Ax3> {
        let center = *sph.location();
        let radius = sph.radius();
        if radius <= 1e-12 {
            return None;
        }
        // An edge the face uses twice is the sphere's seam. In another frame it would be a slit
        // across the face, ending in the open at the old pole, so such a face keeps its frame.
        let mut seen = HashSet::new();
        let mut dirs: Vec<Vec3> = Vec::new();
        let mut ex = Explorer::find(face.as_shape(), ShapeEnum::Edge);
        while ex.more() {
            let e = Edge::from_shape_unchecked(ex.current().clone());
            ex.next();
            if bt::degenerated(&e) {
                let (vf, _) = top_exp::vertices(&e, false);
                if !vf.is_null() {
                    let v = Vec3::from_points(&center, &bt::pnt(&vf));
                    if let Ok(u) = v.normalized() {
                        dirs.push(u);
                    }
                }
                continue;
            }
            if !seen.insert(e.tshape_addr()) {
                return None;
            }
            let edge_fwd = e.oriented(Orientation::Forward);
            if let Ok((Some(c), first, last)) = bt::curve_transformed(&edge_fwd) {
                for k in 0..=4 {
                    let t = first + (last - first) * (k as f64 / 4.0);
                    if let Ok(p) = c.d0(t) {
                        let v = Vec3::from_points(&center, &p);
                        if let Ok(u) = v.normalized() {
                            dirs.push(u);
                        }
                    }
                }
            }
        }
        if dirs.len() < 3 {
            return None;
        }
        let mut sum = Vec3::new(0.0, 0.0, 0.0);
        for d in &dirs {
            sum = sum.added(d);
        }
        let m = sum.normalized().ok()?;
        // Require all boundary samples to lie strictly inside a ~45° cone around `m`.
        for d in &dirs {
            if d.dot(&m) < 0.7 {
                return None;
            }
        }
        let pos = sph.position();
        let z0 = Vec3::from_dir(pos.direction());
        let x0 = Vec3::from_dir(pos.x_direction());
        let y0 = Vec3::from_dir(pos.y_direction());
        let near_pole = m.dot(&z0).abs() > 0.9;
        let near_equator = m.dot(&z0).abs() < 0.25;
        let near_seam = m.dot(&x0) > 0.0 && m.dot(&y0).abs() < 0.25;
        if !near_pole && !near_equator && !near_seam {
            return None;
        }
        // Build an orthonormal pair (e1, _) perpendicular to `m`.
        let ref_v = if m.x().abs() < 0.8 {
            Vec3::new(1.0, 0.0, 0.0)
        } else {
            Vec3::new(0.0, 1.0, 0.0)
        };
        let e1 = ref_v.crossed(&m).normalized().ok()?;
        // Z at ~53° from m (far from both poles and equator), X at ~143° from m (seam opposite cap).
        let new_z = Dir::from_vec(m.multiplied(0.6).added(&e1.multiplied(0.8))).ok()?;
        let new_x = Dir::from_vec(m.multiplied(-0.8).added(&e1.multiplied(0.6))).ok()?;
        Ax3::new(center, new_z, new_x).ok()
    }

    /// Recognize a `SurfaceOfRevolution` whose basis curve is a circle whose axis intersects the
    /// revolution axis (sweeping an exact sphere), returning `(SphericalSurface, flip_sense)`.
    fn revolution_as_sphere(
        rev: &SurfaceOfRevolution,
        face: &Face,
    ) -> Option<(SphericalSurface, bool)> {
        let mut basis = rev.basis_curve().clone();
        while let Curve::Trimmed(tc) = &*basis {
            basis = tc.basis_curve().clone();
        }
        let Curve::Circle(circ) = &*basis else {
            return None;
        };
        let c_pos = *circ.location();
        let n = Vec3::from_dir(circ.axis().direction());
        let r_circ = circ.radius();
        let ax_orig = *rev.axis().location();
        let ax_dir = *rev.axis().direction();
        let d = Vec3::from_dir(&ax_dir);

        let co = Vec3::from_points(&ax_orig, &c_pos);
        let d_cross_n = d.crossed(&n);
        let dn_sq = d_cross_n.square_magnitude();
        if dn_sq <= 1e-18 {
            return None;
        }
        let scale = 1.0 + co.magnitude() + r_circ;
        if co.dot(&d_cross_n).abs() > 1e-7 * dn_sq.sqrt() * scale {
            return None;
        }
        let h = co.crossed(&n).dot(&d_cross_n) / dn_sq;
        let center = Pnt::new(
            ax_orig.x() + h * d.x(),
            ax_orig.y() + h * d.y(),
            ax_orig.z() + h * d.z(),
        );
        let cs = Vec3::from_points(&center, &c_pos);
        if cs.crossed(&n).magnitude() > 1e-7 * (1.0 + cs.magnitude() + r_circ) {
            return None;
        }
        let sphere_r = (cs.square_magnitude() + r_circ * r_circ).sqrt();
        if sphere_r <= 1e-9 {
            return None;
        }

        // Compare `rev`'s surface normal `d1u x d1v` against the sphere's outward radial normal
        // at interior samples of the face's boundary pcurves (the sign is independent of `u`).
        let mut dot_sum = 0.0;
        let mut ex = Explorer::find(face.as_shape(), ShapeEnum::Edge);
        while ex.more() {
            let e = Edge::from_shape_unchecked(ex.current().clone());
            ex.next();
            if bt::degenerated(&e) {
                continue;
            }
            let (pc_opt, pf, pl, _) = bt::curve_on_surface(&e, face);
            let Some(pc) = pc_opt else {
                continue;
            };
            if !pf.is_finite() || !pl.is_finite() {
                continue;
            }
            for &frac in &[0.25, 0.5, 0.75] {
                let t = pf + (pl - pf) * frac;
                if let Ok(uv) = pc.value(t) {
                    if let Ok(d1) = rev.d1(uv.x(), uv.y()) {
                        let n_rev = d1.d1u.crossed(&d1.d1v);
                        let radial = Vec3::from_points(&center, &d1.p);
                        dot_sum += n_rev.dot(&radial);
                    }
                }
            }
        }
        if dot_sum.abs() <= 1e-18 {
            return None;
        }
        let flip_sense = dot_sum < 0.0;
        let ax3 = Ax3::from_pnt_dir(center, ax_dir);
        let sph = SphericalSurface::new(ax3, sphere_r).ok()?;
        Some((sph, flip_sense))
    }

    /// Points of a face's boundary away from its ends, on its surface (three to each edge with a
    /// curve on the face).
    fn face_samples(face: &Face, surf: &dyn GeomSurface) -> Vec<(Pnt, Vec3)> {
        let mut out = Vec::new();
        let mut ex = Explorer::find(face.as_shape(), ShapeEnum::Edge);
        while ex.more() {
            let e = Edge::from_shape_unchecked(ex.current().clone());
            ex.next();
            if bt::degenerated(&e) {
                continue;
            }
            let (pc_opt, pf, pl, _) = bt::curve_on_surface(&e, face);
            let Some(pc) = pc_opt else {
                continue;
            };
            if !pf.is_finite() || !pl.is_finite() {
                continue;
            }
            for &frac in &[0.25, 0.5, 0.75] {
                if let Ok(uv) = pc.value(pf + (pl - pf) * frac) {
                    if let Ok(d1) = surf.d1(uv.x(), uv.y()) {
                        out.push((d1.p, d1.d1u.crossed(&d1.d1v)));
                    }
                }
            }
        }
        out
    }

    /// A surface of revolution of a circle in a plane through its axis is a torus. Written as one
    /// (`TOROIDAL_SURFACE`, or `DEGENERATE_TOROIDAL_SURFACE` where the circle reaches the axis,
    /// with the part of it the face is on), a reader knows its closed form and where it meets its
    /// axis, rather than finding them on a general profile: (frame, major, minor, the outer part
    /// or the inner where degenerate, and whether the face's sense flips against the torus's).
    /// None where the face lies on both parts of a degenerate one, or no sample tells its side.
    fn revolution_as_torus(
        rev: &SurfaceOfRevolution,
        face: &Face,
    ) -> Option<(Ax3, f64, f64, Option<bool>, bool)> {
        let mut basis = rev.basis_curve().clone();
        while let Curve::Trimmed(tc) = &*basis {
            basis = tc.basis_curve().clone();
        }
        let Curve::Circle(circ) = &*basis else {
            return None;
        };
        let c_pos = *circ.location();
        let n = Vec3::from_dir(circ.axis().direction());
        let minor = circ.radius();
        let o = *rev.axis().location();
        let ax_dir = *rev.axis().direction();
        let d = Vec3::from_dir(&ax_dir);
        let co = Vec3::from_points(&o, &c_pos);
        let scale = 1.0 + co.magnitude() + minor;
        // the circle's plane holds the axis: its normal is across the axis, and the axis in it
        if n.dot(&d).abs() > 1e-12 || co.dot(&n).abs() > 1e-12 * scale {
            return None;
        }
        let h = co.dot(&d);
        let center = Pnt::new(o.x() + h * d.x(), o.y() + h * d.y(), o.z() + h * d.z());
        let radial = Vec3::from_points(&center, &c_pos);
        let mut major = radial.magnitude();
        // a tube onto its axis to rounding is a horn torus, whose pole a reader must know of
        if (major - minor).abs() <= 1e-12 * scale {
            major = minor;
        }
        if major <= 1e-9 * scale {
            return None;
        }
        let x_dir = Dir::from_vec(radial).ok()?;
        let ax3 = Ax3::new(center, ax_dir, x_dir).ok()?;
        Self::torus_part(face, rev, ax3, major, minor)
    }

    /// A face on the torus of frame `ax3` (right-handed, as STEP writes it), `major`, `minor`,
    /// whose surface is `surf`: as `revolution_as_torus` gives it. A Geom torus read back from a
    /// DEGENERATE_TOROIDAL_SURFACE is whole; the part and the sense come again from the face.
    fn torus_part(
        face: &Face,
        surf: &dyn GeomSurface,
        ax3: Ax3,
        major: f64,
        minor: f64,
    ) -> Option<(Ax3, f64, f64, Option<bool>, bool)> {
        let center = *ax3.location();
        let d = Vec3::from_dir(ax3.direction());
        // each sample: its tube centre on its own side of the axis (the outer part) or the other
        let (mut dot_sum, mut outer, mut inner) = (0.0, 0usize, 0usize);
        for (p, n_rev) in Self::face_samples(face, surf) {
            let cp = Vec3::from_points(&center, &p);
            let across = cp.subtracted(&d.multiplied(cp.dot(&d)));
            let Ok(e) = Dir::from_vec(across) else {
                continue;
            };
            let e = Vec3::from_dir(&e);
            let near = |side: f64| {
                let q = Pnt::new(
                    center.x() + side * major * e.x(),
                    center.y() + side * major * e.y(),
                    center.z() + side * major * e.z(),
                );
                (q.distance(&p) - minor).abs()
            };
            let side = if near(1.0) <= near(-1.0) { 1.0 } else { -1.0 };
            if side > 0.0 {
                outer += 1;
            } else {
                inner += 1;
            }
            let q = Pnt::new(
                center.x() + side * major * e.x(),
                center.y() + side * major * e.y(),
                center.z() + side * major * e.z(),
            );
            // the torus's own normal d1u x d1v: away from the tube's centre on the outer part,
            // toward it on the inner, where the circle of latitude runs the other way round
            dot_sum += side * n_rev.dot(&Vec3::from_points(&q, &p));
        }
        if dot_sum.abs() <= 1e-18 {
            return None;
        }
        let part = if major > minor {
            None
        } else if inner == 0 {
            Some(true)
        } else if outer == 0 {
            Some(false)
        } else {
            return None;
        };
        Some((ax3, major, minor, part, dot_sum < 0.0))
    }

    /// Face-aware surface writer: trims folded/oversized Bezier/BSpline patches to the face's
    /// UV bounds, converts exact spherical surfaces of revolution to `SPHERICAL_SURFACE`, and
    /// avoids placing sphere poles/equator/seam across tiny spherical caps.
    fn write_face_surface(&mut self, face: &Face, surf: &Surface) -> Result<(u64, bool)> {
        match surf {
            Surface::RectangularTrimmed(rt) => self.write_face_surface(face, rt.basis_surface()),
            Surface::Sphere(s) => {
                let orig_pos = *s.position();
                let flip = !orig_pos.direct();
                let pos = Self::orient_sphere_frame_for_face(s, face).unwrap_or(orig_pos);
                let ax = self.write_axis2_from_ax3(&pos);
                let id = self.emit(&format!(
                    "SPHERICAL_SURFACE('',#{ax},{})",
                    fmt_real(s.radius())
                ));
                Ok((id, flip))
            }
            Surface::Revolution(rev) => {
                if let Some((sph, flip)) = Self::revolution_as_sphere(rev, face) {
                    let pos = Self::orient_sphere_frame_for_face(&sph, face)
                        .unwrap_or(*sph.position());
                    let ax = self.write_axis2_from_ax3(&pos);
                    let id = self.emit(&format!(
                        "SPHERICAL_SURFACE('',#{ax},{})",
                        fmt_real(sph.radius())
                    ));
                    return Ok((id, flip));
                }
                if let Some((ax3, major, minor, part, flip)) = Self::revolution_as_torus(rev, face)
                {
                    let ax = self.write_axis2_from_ax3(&ax3);
                    let id = match part {
                        None => self.emit(&format!(
                            "TOROIDAL_SURFACE('',#{ax},{},{})",
                            fmt_real(major),
                            fmt_real(minor)
                        )),
                        Some(outer) => self.emit(&format!(
                            "DEGENERATE_TOROIDAL_SURFACE('',#{ax},{},{},{})",
                            fmt_real(major),
                            fmt_real(minor),
                            fmt_bool(outer)
                        )),
                    };
                    return Ok((id, flip));
                }
                self.write_surface(surf)
            }
            Surface::Torus(t) if t.major_radius() <= t.minor_radius() => {
                let pos = t.position();
                let ax3 = Ax3::new(*pos.location(), *pos.direction(), *pos.x_direction()).ok();
                if let Some((ax3, major, minor, Some(outer), flip)) = ax3.and_then(|ax3| {
                    Self::torus_part(face, t, ax3, t.major_radius(), t.minor_radius())
                }) {
                    let ax = self.write_axis2_from_ax3(&ax3);
                    let id = self.emit(&format!(
                        "DEGENERATE_TOROIDAL_SURFACE('',#{ax},{},{},{})",
                        fmt_real(major),
                        fmt_real(minor),
                        fmt_bool(outer)
                    ));
                    return Ok((id, flip));
                }
                self.write_surface(surf)
            }
            Surface::Bezier(bz) => {
                if let Some((umin, umax, vmin, vmax)) = Self::face_uv_bounds(face) {
                    let u0 = umin.clamp(0.0, 1.0);
                    let u1 = umax.clamp(0.0, 1.0);
                    let v0 = vmin.clamp(0.0, 1.0);
                    let v1 = vmax.clamp(0.0, 1.0);
                    let strict = u0 > 1e-5 || u1 < 1.0 - 1e-5 || v0 > 1e-5 || v1 < 1.0 - 1e-5;
                    if strict && (u1 - u0) > 1e-7 && (v1 - v0) > 1e-7 {
                        let mut seg = bz.clone();
                        if seg.segment(u0, u1, v0, v1).is_ok() {
                            return self.write_surface(&Surface::Bezier(seg));
                        }
                    }
                }
                self.write_surface(surf)
            }
            _ => self.write_surface(surf),
        }
    }

    fn write_edge_curve(&mut self, edge: &Edge) -> Result<Option<(u64, u64, u64)>> {
        if bt::degenerated(edge) {
            return Ok(None);
        }
        let edge_fwd = edge.oriented(Orientation::Forward);
        let key = (edge_fwd.tshape_addr(), location_trsf_key(edge_fwd.location()));
        if let Some(&entry) = self.edge_map.get(&key) {
            return Ok(Some(entry));
        }

        let (curve_opt, first, last) = bt::curve_transformed(&edge_fwd)?;
        let (vf, vl) = top_exp::vertices(&edge_fwd, false);
        if vf.is_null() && vl.is_null() {
            return Ok(None);
        }
        let vf = if vf.is_null() { vl.clone() } else { vf };
        let vl = if vl.is_null() { vf.clone() } else { vl };

        let curve_id = match curve_opt {
            Some(c) => self.write_curve(&c, true)?,
            None => {
                // Fallback: straight line between vertices if 3D curve is missing.
                let p1 = bt::pnt(&vf);
                let p2 = bt::pnt(&vl);
                let v = Vec3::from_points(&p1, &p2);
                let Ok(dir) = Dir::from_vec(v) else {
                    return Ok(None);
                };
                let line = Curve::Line(occt_geom::Line::from_pnt_dir(p1, dir));
                self.write_curve(&line, true)?
            }
        };

        let _ = (first, last);
        let v1_id = self.write_vertex(&vf);
        let v2_id = self.write_vertex(&vl);
        let ec_id = self.emit(&format!(
            "EDGE_CURVE('',#{v1_id},#{v2_id},#{curve_id},.T.)"
        ));
        let entry = (ec_id, v1_id, v2_id);
        self.edge_map.insert(key, entry);
        Ok(Some(entry))
    }

    fn write_face_bound(&mut self, face: &Face, wire: &Wire, is_outer: bool) -> Result<Option<u64>> {
        // Collect all wire edges (including degenerated pole edges with pcurves for UV ordering).
        let mut raw_edges: Vec<BoundEdge> = Vec::new();
        let mut degen_vertex: Option<Vertex> = None;

        let mut it = TIter::of(wire.as_shape());
        while it.more() {
            let e = Edge::from_shape_unchecked(it.value().clone());
            it.next();
            // An internal or external edge bounds nothing (a Boolean leaves such edges dangling
            // inside a face, as OCCT does). A STEP face bound has no such edges: written as
            // loop edges, each would be used by one face only, and the shell read back open.
            if matches!(e.orientation(), Orientation::Internal | Orientation::External) {
                continue;
            }
            let sense = e.orientation() != Orientation::Reversed;
            let (pc_opt, pf, pl, _) = bt::curve_on_surface(&e, face);
            let (uv_start, uv_end) = if let Some(pc) = pc_opt {
                let p_first = pc.value(pf).ok().map(|p| (p.x(), p.y()));
                let p_last = pc.value(pl).ok().map(|p| (p.x(), p.y()));
                if sense {
                    (p_first, p_last)
                } else {
                    (p_last, p_first)
                }
            } else {
                (None, None)
            };

            if bt::degenerated(&e) {
                let (vf, _) = top_exp::vertices(&e, false);
                if !vf.is_null() {
                    if degen_vertex.is_none() {
                        degen_vertex = Some(vf.clone());
                    }
                    if uv_start.is_some() && uv_end.is_some() {
                        let vid = self.write_vertex(&vf);
                        raw_edges.push(BoundEdge {
                            ec_id: None,
                            sv: vid,
                            ev: vid,
                            sense,
                            uv_start,
                            uv_end,
                        });
                    }
                }
                continue;
            }
            let Some((ec_id, v1_id, v2_id)) = self.write_edge_curve(&e)? else {
                continue;
            };
            let (sv, ev) = if sense { (v1_id, v2_id) } else { (v2_id, v1_id) };
            raw_edges.push(BoundEdge {
                ec_id: Some(ec_id),
                sv,
                ev,
                sense,
                uv_start,
                uv_end,
            });
        }

        // Order `raw_edges` strictly head-to-tail (`curr.ev == next.sv`) using UV pcurve
        // continuity + Hierholzer's Eulerian splicing (ISO 10303-21 `EDGE_LOOP`).
        let order = order_bound_edges(&raw_edges);

        let mut oriented_edges = Vec::with_capacity(order.len());
        for idx in order {
            let item = &raw_edges[idx];
            if let Some(ec_id) = item.ec_id {
                let oe_id = self.emit(&format!(
                    "ORIENTED_EDGE('',*,*,#{ec_id},{})",
                    fmt_bool(item.sense)
                ));
                oriented_edges.push(oe_id);
            }
        }

        let loop_id = if !oriented_edges.is_empty() {
            let list_s = fmt_ref_list(&oriented_edges);
            self.emit(&format!("EDGE_LOOP('',{list_s})"))
        } else if let Some(v) = degen_vertex {
            let vid = self.write_vertex(&v);
            self.emit(&format!("VERTEX_LOOP('',#{vid})"))
        } else {
            return Ok(None);
        };

        let bound_kind = if is_outer {
            "FACE_OUTER_BOUND"
        } else {
            "FACE_BOUND"
        };
        Ok(Some(self.emit(&format!("{bound_kind}('',#{loop_id},.T.)"))))
    }

    fn write_face(&mut self, face: &Face) -> Result<Option<u64>> {
        let Some(surf) = bt::surface_transformed(face)? else {
            return Ok(None);
        };
        let (surf_id, flip_sense) = self.write_face_surface(face, &surf)?;

        // Identify the outer wire when the face has multiple wires.
        let mut raw_wires: Vec<Wire> = Vec::new();
        let mut it = TIter::of(face.as_shape());
        while it.more() {
            if it.value().shape_type() == ShapeEnum::Wire {
                raw_wires.push(Wire::from_shape_unchecked(it.value().clone()));
            }
            it.next();
        }

        let outer_addr = if raw_wires.len() > 1 {
            let ow = outer_wire(face);
            if !ow.is_null() {
                Some(ow.tshape_addr())
            } else {
                raw_wires.first().map(|w| w.tshape_addr())
            }
        } else {
            raw_wires.first().map(|w| w.tshape_addr())
        };

        let mut bound_ids = Vec::with_capacity(raw_wires.len());
        let mut emitted_outer = false;
        for w in &raw_wires {
            let is_outer = !emitted_outer && Some(w.tshape_addr()) == outer_addr;
            if let Some(bid) = self.write_face_bound(face, w, is_outer)? {
                if is_outer {
                    emitted_outer = true;
                }
                bound_ids.push(bid);
            }
        }

        let face_sense = (face.orientation() != Orientation::Reversed) ^ flip_sense;
        let bounds_s = fmt_ref_list(&bound_ids);
        let fid = self.emit(&format!(
            "ADVANCED_FACE('',{bounds_s},#{surf_id},{})",
            fmt_bool(face_sense)
        ));
        Ok(Some(fid))
    }

    fn write_shell(&mut self, shell: &Shell, closed: bool) -> Result<Option<u64>> {
        let mut face_ids = Vec::new();
        let mut ex = Explorer::find(shell.as_shape(), ShapeEnum::Face);
        while ex.more() {
            let f = Face::from_shape_unchecked(ex.current().clone());
            ex.next();
            if let Some(fid) = self.write_face(&f)? {
                face_ids.push(fid);
            }
        }
        if face_ids.is_empty() {
            return Ok(None);
        }
        let list_s = fmt_ref_list(&face_ids);
        let kind = if closed { "CLOSED_SHELL" } else { "OPEN_SHELL" };
        Ok(Some(self.emit(&format!("{kind}('',{list_s})"))))
    }

    fn write_solid_with_extra_voids(
        &mut self,
        solid: &Solid,
        extra_void_shells: &[Shell],
        name: &str,
    ) -> Result<Option<u64>> {
        let mut shells = Vec::new();
        let mut ex = Explorer::find(solid.as_shape(), ShapeEnum::Shell);
        while ex.more() {
            shells.push(Shell::from_shape_unchecked(ex.current().clone()));
            ex.next();
        }
        shells.extend(extra_void_shells.iter().cloned());
        if shells.is_empty() {
            return Ok(None);
        }
        let mut shell_ids = Vec::with_capacity(shells.len());
        for sh in &shells {
            if let Some(sid) = self.write_shell(sh, true)? {
                shell_ids.push(sid);
            }
        }
        if shell_ids.is_empty() {
            return Ok(None);
        }
        let esc = escape_step_str(name);
        if shell_ids.len() == 1 {
            Ok(Some(self.emit(&format!(
                "MANIFOLD_SOLID_BREP('{esc}',#{})",
                shell_ids[0]
            ))))
        } else {
            let outer = shell_ids[0];
            let mut voids = Vec::with_capacity(shell_ids.len() - 1);
            for &vid in &shell_ids[1..] {
                voids.push(self.emit(&format!("ORIENTED_CLOSED_SHELL('',*,#{vid},.T.)")));
            }
            let voids_s = fmt_ref_list(&voids);
            Ok(Some(self.emit(&format!(
                "BREP_WITH_VOIDS('{esc}',#{outer},{voids_s})"
            ))))
        }
    }
}

/// Export an `occt-topo::Shape` to an ISO 10303-21 STEP AP214 ASCII string (units: millimeters).
pub fn write_step(shape: &Shape, product_name: &str) -> Result<String> {
    if shape.is_null() {
        return Err(IoError::EmptyShape("cannot export a null shape to STEP"));
    }

    let prod = if product_name.is_empty() {
        "occt_shape"
    } else {
        product_name
    };
    let esc_prod = escape_step_str(prod);

    let mut w = StepWriter::new();

    // AP214 product / application context boilerplate.
    let app_ctx = w.emit("APPLICATION_CONTEXT('automotive_design')");
    let _app_proto = w.emit(&format!(
        "APPLICATION_PROTOCOL_DEFINITION('international standard','automotive_design',2000,#{app_ctx})"
    ));
    let prod_ctx = w.emit(&format!("PRODUCT_CONTEXT('',#{app_ctx},'mechanical')"));
    let product = w.emit(&format!(
        "PRODUCT('{esc_prod}','{esc_prod}','',(#{prod_ctx}))"
    ));
    let pdf = w.emit(&format!("PRODUCT_DEFINITION_FORMATION('','',#{product})"));
    let pdc = w.emit(&format!(
        "PRODUCT_DEFINITION_CONTEXT('part definition',#{app_ctx},'design')"
    ));
    let pd = w.emit(&format!(
        "PRODUCT_DEFINITION('design','',#{pdf},#{pdc})"
    ));
    let pds = w.emit(&format!("PRODUCT_DEFINITION_SHAPE('','',#{pd})"));

    // Units (mm + rad + steradian) and geometric representation context with the shape's
    // uncertainty: 1e-6, or the largest edge tolerance when that is larger. STEP carries no
    // tolerance per edge, and a reader needs it to see that curves written as meeting do meet.
    // (Vertex tolerances are left out: one vertex a Boolean leaves wide would coarsen every
    // tolerance read back.)
    let mut uncertainty_mm = 1e-6f64;
    let mut ex = Explorer::find(shape, ShapeEnum::Edge);
    while ex.more() {
        let t = bt::tolerance_edge(&Edge::from_shape_unchecked(ex.current().clone()));
        if t.is_finite() {
            uncertainty_mm = uncertainty_mm.max(t);
        }
        ex.next();
    }
    let len_unit = w.emit("( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.) )");
    let ang_unit = w.emit("( NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.) )");
    let sol_ang_unit = w.emit("( NAMED_UNIT(*) SI_UNIT($,.STERADIAN.) SOLID_ANGLE_UNIT() )");
    let uncertainty = w.emit(&format!(
        "UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE({}),#{len_unit},'distance_accuracy_value','confusion accuracy')",
        if uncertainty_mm == 1e-6 { "1.E-6".to_string() } else { fmt_real(uncertainty_mm) }
    ));
    let geom_ctx = w.emit(&format!(
        "( GEOMETRIC_REPRESENTATION_CONTEXT(3) \
         GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#{uncertainty})) \
         GLOBAL_UNIT_ASSIGNED_CONTEXT((#{len_unit},#{ang_unit},#{sol_ang_unit})) \
         REPRESENTATION_CONTEXT('Context #1','3D Context with UNIT and UNCERTAINTY') )"
    ));

    // World origin placement.
    let origin_ax2 = w.write_axis2(&occt_gp::gp::XOY);

    // Export solids first. If a compound holds an inward-oriented (negative-volume) solid
    // enclosed by a positive-volume solid, emit its shells as void shells of that enclosing
    // solid (`BREP_WITH_VOIDS`) since a standalone STEP `MANIFOLD_SOLID_BREP` is always outward.
    let mut rep_items = vec![origin_ax2];
    let mut solid_ids = Vec::new();
    let mut raw_solids: Vec<Solid> = Vec::new();
    let mut ex_sol = Explorer::find(shape, ShapeEnum::Solid);
    while ex_sol.more() {
        raw_solids.push(Solid::from_shape_unchecked(ex_sol.current().clone()));
        ex_sol.next();
    }
    let mut extra_voids: Vec<Vec<Shell>> = vec![Vec::new(); raw_solids.len()];
    let mut consumed_as_void = vec![false; raw_solids.len()];
    if raw_solids.len() >= 2 {
        let vols: Vec<f64> = raw_solids
            .iter()
            .map(|s| {
                occt_gprop::brep_gprop::volume_properties(s.as_shape(), false, false)
                    .map(|p| p.mass())
                    .unwrap_or(0.0)
            })
            .collect();
        for (i, &vi) in vols.iter().enumerate() {
            if vi < -1e-9 {
                // Attach to the smallest positive-volume solid strictly larger than |vi|.
                let host = vols
                    .iter()
                    .enumerate()
                    .filter(|&(j, &vj)| j != i && vj > -vi)
                    .min_by(|a, b| a.1.total_cmp(b.1))
                    .map(|(j, _)| j);
                if let Some(h) = host {
                    let mut sh_ex = Explorer::find(raw_solids[i].as_shape(), ShapeEnum::Shell);
                    while sh_ex.more() {
                        extra_voids[h].push(Shell::from_shape_unchecked(sh_ex.current().clone()));
                        sh_ex.next();
                    }
                    consumed_as_void[i] = true;
                }
            }
        }
    }
    let mut solid_idx = 0usize;
    for (i, sol) in raw_solids.iter().enumerate() {
        if consumed_as_void[i] {
            continue;
        }
        solid_idx += 1;
        let sname = if solid_idx == 1 {
            prod.to_string()
        } else {
            format!("{prod}_{solid_idx}")
        };
        if let Some(sid) = w.write_solid_with_extra_voids(sol, &extra_voids[i], &sname)? {
            solid_ids.push(sid);
            rep_items.push(sid);
        }
    }

    // Export free shells outside solids.
    let mut open_shell_ids = Vec::new();
    let mut ex_sh = Explorer::new(shape, ShapeEnum::Shell, ShapeEnum::Solid);
    while ex_sh.more() {
        let sh = Shell::from_shape_unchecked(ex_sh.current().clone());
        ex_sh.next();
        let closed = sh.closed();
        if let Some(sid) = w.write_shell(&sh, closed)? {
            open_shell_ids.push(sid);
        }
    }

    // Export free faces outside shells.
    let mut free_face_ids = Vec::new();
    let mut ex_f = Explorer::new(shape, ShapeEnum::Face, ShapeEnum::Shell);
    while ex_f.more() {
        let f = Face::from_shape_unchecked(ex_f.current().clone());
        ex_f.next();
        if let Some(fid) = w.write_face(&f)? {
            free_face_ids.push(fid);
        }
    }
    if !free_face_ids.is_empty() {
        let list_s = fmt_ref_list(&free_face_ids);
        let os = w.emit(&format!("OPEN_SHELL('',{list_s})"));
        open_shell_ids.push(os);
    }

    if solid_ids.is_empty() && open_shell_ids.is_empty() {
        return Err(IoError::EmptyShape(
            "shape contains no solids, shells, or faces to export to STEP",
        ));
    }

    let rep_id = if !solid_ids.is_empty() {
        if !open_shell_ids.is_empty() {
            let list_s = fmt_ref_list(&open_shell_ids);
            let sbsm = w.emit(&format!("SHELL_BASED_SURFACE_MODEL('',{list_s})"));
            rep_items.push(sbsm);
        }
        let items_s = fmt_ref_list(&rep_items);
        w.emit(&format!(
            "ADVANCED_BREP_SHAPE_REPRESENTATION('{esc_prod}',{items_s},#{geom_ctx})"
        ))
    } else {
        let list_s = fmt_ref_list(&open_shell_ids);
        let sbsm = w.emit(&format!("SHELL_BASED_SURFACE_MODEL('',{list_s})"));
        rep_items.push(sbsm);
        let items_s = fmt_ref_list(&rep_items);
        w.emit(&format!(
            "MANIFOLD_SURFACE_SHAPE_REPRESENTATION('{esc_prod}',{items_s},#{geom_ctx})"
        ))
    };

    let _sdr = w.emit(&format!("SHAPE_DEFINITION_REPRESENTATION(#{pds},#{rep_id})"));

    let mut out = String::with_capacity(w.data.len() + 512);
    out.push_str("ISO-10303-21;\n");
    out.push_str("HEADER;\n");
    out.push_str("FILE_DESCRIPTION(('occt-rs STEP AP214 export'),'2;1');\n");
    let _ = writeln!(
        out,
        "FILE_NAME('{esc_prod}.step','2026-01-01T00:00:00',('occt-rs'),('occt-rs'),'occt-io 0.1.0','occt-rs','');"
    );
    out.push_str("FILE_SCHEMA(('AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }'));\n");
    out.push_str("ENDSEC;\n");
    out.push_str("DATA;\n");
    out.push_str(&w.data);
    out.push_str("ENDSEC;\n");
    out.push_str("END-ISO-10303-21;\n");

    Ok(out)
}

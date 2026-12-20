// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0
//
// Pure-Rust CAD file I/O (STEP AP214/AP242 and STL) for occt-rs.

//! ISO 10303-21 STEP AP214 writer (`write_step`).

use std::collections::HashMap;
use std::fmt::Write as _;

use occt_geom::{Curve, GeomCurve, GeomSurface, Surface};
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

struct StepWriter {
    next_id: u64,
    data: String,
    /// Exact vertex cache keyed by `(TShape address, quantized world coordinates)`.
    vertex_map: HashMap<(usize, (i64, i64, i64)), u64>,
    /// Spatial index of emitted `VERTEX_POINT` entities for coincidence deduplication (OCCT #1776).
    vertex_spatial: HashMap<(i64, i64, i64), Vec<(Pnt, u64)>>,
    /// Edge cache keyed by `(TShape address, canonical Trsf matrix)`.
    edge_map: HashMap<(usize, [i64; 12]), u64>,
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
            Curve::BSpline(bs) => {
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
                    let basis_id = self.write_curve(tc.basis_curve(), true)?;
                    let u1 = tc.first_parameter();
                    let u2 = tc.last_parameter();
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
            Curve::Hyperbola(_) | Curve::Parabola(_) | Curve::Offset(_) => Err(
                IoError::UnsupportedEntity(format!("curve type {} not supported in STEP writer", curve.type_name())),
            ),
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
            Surface::Offset(_) => Err(IoError::UnsupportedEntity(
                "OffsetSurface is not supported in STEP writer".into(),
            )),
        }
    }

    fn write_edge_curve(&mut self, edge: &Edge) -> Result<Option<u64>> {
        if bt::degenerated(edge) {
            return Ok(None);
        }
        let edge_fwd = edge.oriented(Orientation::Forward);
        let key = (edge_fwd.tshape_addr(), location_trsf_key(edge_fwd.location()));
        if let Some(&id) = self.edge_map.get(&key) {
            return Ok(Some(id));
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
        self.edge_map.insert(key, ec_id);
        Ok(Some(ec_id))
    }

    fn write_face_bound(&mut self, wire: &Wire, is_outer: bool) -> Result<Option<u64>> {
        let mut oriented_edges = Vec::new();
        let mut degen_vertex: Option<Vertex> = None;

        let mut it = TIter::of(wire.as_shape());
        while it.more() {
            let e = Edge::from_shape_unchecked(it.value().clone());
            it.next();
            if bt::degenerated(&e) {
                if degen_vertex.is_none() {
                    let (vf, _) = top_exp::vertices(&e, false);
                    if !vf.is_null() {
                        degen_vertex = Some(vf);
                    }
                }
                continue;
            }
            let Some(ec_id) = self.write_edge_curve(&e)? else {
                continue;
            };
            let sense = e.orientation() != Orientation::Reversed;
            let oe_id = self.emit(&format!(
                "ORIENTED_EDGE('',*,*,#{ec_id},{})",
                fmt_bool(sense)
            ));
            oriented_edges.push(oe_id);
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
        let (surf_id, flip_sense) = self.write_surface(&surf)?;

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
            if let Some(bid) = self.write_face_bound(w, is_outer)? {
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

    fn write_solid(&mut self, solid: &Solid, name: &str) -> Result<Option<u64>> {
        let mut shells = Vec::new();
        let mut ex = Explorer::find(solid.as_shape(), ShapeEnum::Shell);
        while ex.more() {
            shells.push(Shell::from_shape_unchecked(ex.current().clone()));
            ex.next();
        }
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

    // Units (mm + rad + steradian) and geometric representation context with uncertainty 1e-6.
    let len_unit = w.emit("( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.) )");
    let ang_unit = w.emit("( NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.) )");
    let sol_ang_unit = w.emit("( NAMED_UNIT(*) SI_UNIT($,.STERADIAN.) SOLID_ANGLE_UNIT() )");
    let uncertainty = w.emit(&format!(
        "UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-6),#{len_unit},'distance_accuracy_value','confusion accuracy')"
    ));
    let geom_ctx = w.emit(&format!(
        "( GEOMETRIC_REPRESENTATION_CONTEXT(3) \
         GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#{uncertainty})) \
         GLOBAL_UNIT_ASSIGNED_CONTEXT((#{len_unit},#{ang_unit},#{sol_ang_unit})) \
         REPRESENTATION_CONTEXT('Context #1','3D Context with UNIT and UNCERTAINTY') )"
    ));

    // World origin placement.
    let origin_ax2 = w.write_axis2(&occt_gp::gp::XOY);

    // Export solids first.
    let mut rep_items = vec![origin_ax2];
    let mut solid_ids = Vec::new();
    let mut ex_sol = Explorer::find(shape, ShapeEnum::Solid);
    let mut solid_idx = 0usize;
    while ex_sol.more() {
        let sol = Solid::from_shape_unchecked(ex_sol.current().clone());
        ex_sol.next();
        solid_idx += 1;
        let sname = if solid_idx == 1 {
            prod.to_string()
        } else {
            format!("{prod}_{solid_idx}")
        };
        if let Some(sid) = w.write_solid(&sol, &sname)? {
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

//! Port of `BRepOffsetAPI_MakeOffset.hxx` / `BRepOffsetAPI_MakeOffset.cxx`.
//!
//! Computes 2D planar wire offsets (closed contours of `Line` and `Circle`
//! segments) with `Arc`, `Intersection`, and `Tangent` join types, supporting
//! inward and outward offsets, CW and CCW wires, arbitrary planes, arc/edge
//! collapse, and full collapse detection.
//!
//! Note: OCCT delegates to `BRepFill_OffsetWire` (`MAT2d` / `Bisector`), which
//! is deferred in `occt-brepfill`. This module provides an exact analytic 2D
//! offset engine for planar line/arc contours and documents that difference in
//! `docs/occt-offset.md`.
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

use std::f64::consts::{PI, TAU};
use std::sync::Arc;

use occt_brepbuilder::MakeEdge;
use occt_brepbuilder2::find_surface::find_plane;
use occt_geom::{Circle, Curve, GeomCurve, Line};
use occt_gp::{precision, Ax2, Dir, Pnt, Vec3};
use occt_topo::brep::tool as bt;
use occt_topo::{top_exp, Builder, Compound, Edge, Explorer, Face, Orientation, Shape, ShapeEnum, Vertex, Wire};

use crate::enums::JoinType;
use crate::error::{Error, Result};
use crate::shape_maps::oriented_clone;

/// 2D point helper (plain copy).
#[derive(Debug, Clone, Copy)]
struct Pt {
    x: f64,
    y: f64,
}

impl Pt {
    #[inline]
    fn new(x: f64, y: f64) -> Self {
        Self { x, y }
    }
    #[inline]
    fn sub(self, o: Self) -> Self {
        Self::new(self.x - o.x, self.y - o.y)
    }
    #[inline]
    fn add(self, o: Self) -> Self {
        Self::new(self.x + o.x, self.y + o.y)
    }
    #[inline]
    fn scale(self, s: f64) -> Self {
        Self::new(self.x * s, self.y * s)
    }
    #[inline]
    fn dot(self, o: Self) -> f64 {
        self.x * o.x + self.y * o.y
    }
    #[inline]
    fn cross(self, o: Self) -> f64 {
        self.x * o.y - self.y * o.x
    }
    #[inline]
    fn len(self) -> f64 {
        (self.x * self.x + self.y * self.y).sqrt()
    }
    #[inline]
    fn dist(self, o: Self) -> f64 {
        self.sub(o).len()
    }
    #[inline]
    fn norm(self) -> Self {
        let l = self.len();
        if l > 0.0 {
            self.scale(1.0 / l)
        } else {
            Self::new(1.0, 0.0)
        }
    }
    #[inline]
    fn angle(self) -> f64 {
        self.y.atan2(self.x)
    }
}

/// Plane coordinate frame `(origin, xdir, ydir, zdir)`.
#[derive(Debug, Clone, Copy)]
struct PlaneFrame {
    origin: Pnt,
    xdir: Vec3,
    ydir: Vec3,
    zdir: Vec3,
}

impl PlaneFrame {
    fn from_ax3(ax: &occt_gp::Ax3) -> Self {
        Self {
            origin: *ax.location(),
            xdir: Vec3::from_dir(ax.x_direction()),
            ydir: Vec3::from_dir(ax.y_direction()),
            zdir: Vec3::from_dir(ax.direction()),
        }
    }

    fn project(&self, p: Pnt) -> Pt {
        let v = Vec3::from_points(&self.origin, &p);
        Pt::new(v.dot(&self.xdir), v.dot(&self.ydir))
    }

    fn unproject(&self, p: Pt, alt: f64) -> Pnt {
        let mut v = self.xdir.multiplied(p.x);
        v = v.added(&self.ydir.multiplied(p.y));
        if alt != 0.0 {
            v = v.added(&self.zdir.multiplied(alt));
        }
        self.origin.translated(&v)
    }

    fn normal_dir(&self) -> Result<Dir> {
        Ok(Dir::from_vec(self.zdir)?)
    }

    fn x_dir(&self) -> Result<Dir> {
        Ok(Dir::from_vec(self.xdir)?)
    }
}

/// Oriented 2D contour primitive (either a line segment or circular arc).
#[derive(Debug, Clone, Copy)]
enum Prim {
    Seg {
        p0: Pt,
        p1: Pt,
        dir: Pt, // unit direction of the original segment
    },
    Arc {
        center: Pt,
        radius: f64,
        a0: f64,
        sweep: f64, // signed angle: >0 CCW, <0 CW
    },
}

impl Prim {
    fn start(self) -> Pt {
        match self {
            Prim::Seg { p0, .. } => p0,
            Prim::Arc {
                center,
                radius,
                a0,
                ..
            } => {
                let (s, c) = occt_libm::sin_cos(a0);
                Pt::new(center.x + radius * c, center.y + radius * s)
            }
        }
    }

    fn end(self) -> Pt {
        match self {
            Prim::Seg { p1, .. } => p1,
            Prim::Arc {
                center,
                radius,
                a0,
                sweep,
            } => {
                let a1 = a0 + sweep;
                let (sin_a1, cos_a1) = occt_libm::sin_cos(a1);
                Pt::new(center.x + radius * cos_a1, center.y + radius * sin_a1)
            }
        }
    }

    fn start_tangent(self) -> Pt {
        match self {
            Prim::Seg { dir, .. } => dir,
            Prim::Arc { a0, sweep, .. } => {
                let s = if sweep >= 0.0 { 1.0 } else { -1.0 };
                let (sin_a0, cos_a0) = occt_libm::sin_cos(a0);
                Pt::new(-s * sin_a0, s * cos_a0)
            }
        }
    }

    fn end_tangent(self) -> Pt {
        match self {
            Prim::Seg { dir, .. } => dir,
            Prim::Arc { a0, sweep, .. } => {
                let a1 = a0 + sweep;
                let s = if sweep >= 0.0 { 1.0 } else { -1.0 };
                let (sin_a1, cos_a1) = occt_libm::sin_cos(a1);
                Pt::new(-s * sin_a1, s * cos_a1)
            }
        }
    }

    fn set_start(&mut self, p: Pt) {
        match self {
            Prim::Seg { p0, .. } => *p0 = p,
            Prim::Arc {
                center,
                a0,
                sweep,
                ..
            } => {
                let a1 = *a0 + *sweep;
                let na0 = p.sub(*center).angle();
                let mut ns = norm_signed_angle(a1 - na0, *sweep >= 0.0);
                if ns.abs() > TAU {
                    ns = if *sweep >= 0.0 { TAU } else { -TAU };
                }
                *a0 = na0;
                *sweep = ns;
            }
        }
    }

    fn set_end(&mut self, p: Pt) {
        match self {
            Prim::Seg { p1, .. } => *p1 = p,
            Prim::Arc {
                center,
                a0,
                sweep,
                ..
            } => {
                let na1 = p.sub(*center).angle();
                let mut ns = norm_signed_angle(na1 - *a0, *sweep >= 0.0);
                if ns.abs() > TAU {
                    ns = if *sweep >= 0.0 { TAU } else { -TAU };
                }
                *sweep = ns;
            }
        }
    }

    fn is_valid_after_trim(&self, tol: f64) -> bool {
        match *self {
            Prim::Seg { p0, p1, dir } => p1.sub(p0).dot(dir) > tol,
            Prim::Arc { radius, sweep, .. } => radius > tol && sweep.abs() * radius > tol,
        }
    }

    fn signed_area_contrib(self) -> f64 {
        match self {
            Prim::Seg { p0, p1, .. } => 0.5 * p0.cross(p1),
            Prim::Arc {
                center,
                radius,
                a0,
                sweep,
            } => {
                let p0 = self.start();
                let p1 = self.end();
                let chord = 0.5 * p0.cross(p1);
                let _ = (center, a0);
                let seg = 0.5 * radius * radius * (sweep - occt_libm::sin(sweep));
                chord + seg
            }
        }
    }
}

fn norm_signed_angle(mut d: f64, ccw: bool) -> f64 {
    if ccw {
        while d < -1e-12 {
            d += TAU;
        }
        while d > TAU + 1e-12 {
            d -= TAU;
        }
        d.max(0.0)
    } else {
        while d > 1e-12 {
            d -= TAU;
        }
        while d < -TAU - 1e-12 {
            d += TAU;
        }
        d.min(0.0)
    }
}

fn wrap_ccw_pos(mut d: f64) -> f64 {
    while d < 0.0 {
        d += TAU;
    }
    while d >= TAU {
        d -= TAU;
    }
    d
}

/// Port of `BRepOffsetAPI_MakeOffset` for planar 2D wires and faces.
pub struct MakeWireOffset {
    initialized: bool,
    join: JoinType,
    is_open_result: bool,
    is_to_approx: bool,
    face: Option<Face>,
    wires: Vec<Wire>,
    shape: Shape,
    done: bool,
    last_is_left: bool,
}

impl Default for MakeWireOffset {
    fn default() -> Self {
        Self::new()
    }
}

impl MakeWireOffset {
    pub fn new() -> Self {
        Self {
            initialized: false,
            join: JoinType::Arc,
            is_open_result: false,
            is_to_approx: false,
            face: None,
            wires: Vec::new(),
            shape: Shape::default(),
            done: false,
            last_is_left: false,
        }
    }

    pub fn from_face(spine: &Face, join: JoinType, is_open_result: bool) -> Self {
        let mut s = Self::new();
        s.init_face(spine, join, is_open_result);
        s
    }

    pub fn from_wire(spine: &Wire, join: JoinType, is_open_result: bool) -> Self {
        let mut s = Self::new();
        s.wires.push(spine.clone());
        s.initialized = true;
        s.join = join;
        s.is_open_result = is_open_result;
        s
    }

    pub fn init_face(&mut self, spine: &Face, join: JoinType, is_open_result: bool) {
        self.face = Some(spine.clone());
        self.wires.clear();
        self.initialized = true;
        self.join = join;
        self.is_open_result = is_open_result;
        self.is_to_approx = false;
        let mut exp = Explorer::find(spine.as_shape(), ShapeEnum::Wire);
        while exp.more() {
            if let Ok(w) = Wire::try_from(exp.current().clone()) {
                self.wires.push(w);
            }
            exp.next();
        }
    }

    pub fn init_mode(&mut self, join: JoinType, is_open_result: bool) {
        self.join = join;
        self.is_open_result = is_open_result;
    }

    pub fn set_approx(&mut self, to_approx: bool) {
        self.is_to_approx = to_approx;
    }

    pub fn add_wire(&mut self, spine: &Wire) {
        self.initialized = true;
        self.wires.push(spine.clone());
    }

    pub fn perform(&mut self, offset: f64, alt: f64) -> Result<()> {
        if !self.initialized || self.wires.is_empty() {
            return Err(Error::NotDone(
                "BRepOffsetAPI_MakeOffset : Perform without Init",
            ));
        }
        self.done = false;
        self.shape = Shape::default();
        self.last_is_left = offset <= 0.0;

        // Determine plane frame.
        let frame = if let Some(ref f) = self.face {
            let (Some(surf), _) = bt::surface(f) else {
                return Ok(());
            };
            match surf.as_ref() {
                occt_geom::Surface::Plane(pl) => {
                    let mut fr = PlaneFrame::from_ax3(pl.position());
                    if f.orientation() == Orientation::Reversed {
                        fr.zdir.reverse();
                        fr.ydir.reverse();
                    }
                    fr
                }
                _ => return Ok(()),
            }
        } else {
            match find_plane(self.wires[0].as_shape(), precision::confusion())? {
                Some(pl) => PlaneFrame::from_ax3(pl.position()),
                None => return Ok(()),
            }
        };

        let mut results: Vec<Wire> = Vec::new();
        for w in &self.wires {
            if let Some(ow) = offset_single_wire(w, &frame, offset, alt, self.join) {
                results.push(ow);
            }
        }

        if results.is_empty() {
            self.done = false;
            return Ok(());
        }

        if results.len() == 1 {
            self.shape = results[0].as_shape().clone();
        } else {
            let bb = Builder;
            let comp: Compound = bb.make_compound();
            for rw in &results {
                let _ = bb.add(comp.as_shape(), rw.as_shape());
            }
            self.shape = comp.as_shape().clone();
        }
        self.done = true;
        Ok(())
    }

    pub fn is_done(&self) -> bool {
        self.done
    }

    pub fn shape(&self) -> &Shape {
        &self.shape
    }
}

/// Extract ordered edges from a wire (walking vertex-to-vertex if needed).
fn extract_ordered_edges(wire: &Wire) -> Vec<(Edge, Pnt, Pnt)> {
    let mut raw: Vec<Edge> = Vec::new();
    let mut exp = Explorer::find(wire.as_shape(), ShapeEnum::Edge);
    while exp.more() {
        if let Ok(e) = Edge::try_from(exp.current().clone()) {
            if !bt::degenerated(&e) {
                raw.push(e);
            }
        }
        exp.next();
    }
    if raw.is_empty() {
        return Vec::new();
    }

    // Check endpoints respecting edge orientation.
    let mut out = Vec::with_capacity(raw.len());
    let mut used = vec![false; raw.len()];

    let edge_endpoints = |e: &Edge| -> (Pnt, Pnt) {
        let (v1, v2) = top_exp::vertices(e, true);
        let p1 = if !v1.is_null() {
            bt::pnt(&v1)
        } else {
            let Ok((Some(c), f, _)) = bt::curve_transformed(e) else {
                return (Pnt::default(), Pnt::default());
            };
            c.value(f).unwrap_or_default()
        };
        let p2 = if !v2.is_null() {
            bt::pnt(&v2)
        } else {
            let Ok((Some(c), _, l)) = bt::curve_transformed(e) else {
                return (Pnt::default(), Pnt::default());
            };
            c.value(l).unwrap_or_default()
        };
        (p1, p2)
    };

    used[0] = true;
    let (s0, e0) = edge_endpoints(&raw[0]);
    out.push((raw[0].clone(), s0, e0));
    let mut cur_end = e0;

    for _ in 1..raw.len() {
        let mut best_idx = None;
        let mut best_d = f64::INFINITY;
        let mut flip = false;
        for (idx, edge) in raw.iter().enumerate() {
            if used[idx] {
                continue;
            }
            let (p0, p1) = edge_endpoints(edge);
            let d0 = cur_end.distance(&p0);
            if d0 < best_d {
                best_d = d0;
                best_idx = Some(idx);
                flip = false;
            }
            let d1 = cur_end.distance(&p1);
            if d1 < best_d {
                best_d = d1;
                best_idx = Some(idx);
                flip = true;
            }
        }
        let Some(idx) = best_idx else {
            break;
        };
        used[idx] = true;
        let (mut p0, mut p1) = edge_endpoints(&raw[idx]);
        let mut e = raw[idx].clone();
        if flip {
            let rev_ori = match e.orientation() {
                Orientation::Forward => Orientation::Reversed,
                Orientation::Reversed => Orientation::Forward,
                other => other,
            };
            e = Edge::try_from(oriented_clone(e.as_shape(), rev_ori)).unwrap_or(e);
            std::mem::swap(&mut p0, &mut p1);
        }
        cur_end = p1;
        out.push((e, p0, p1));
    }

    out
}

fn edge_to_prim(edge: &Edge, p0_3d: Pnt, p1_3d: Pnt, frame: &PlaneFrame) -> Option<Prim> {
    let Ok((Some(c3d), f, l)) = bt::curve_transformed(edge) else {
        return None;
    };
    let rev = edge.orientation() == Orientation::Reversed;
    let p0 = frame.project(p0_3d);
    let p1 = frame.project(p1_3d);

    match c3d.as_ref() {
        Curve::Line(_) => {
            let d = p1.sub(p0);
            if d.len() <= precision::confusion() {
                return None;
            }
            Some(Prim::Seg {
                p0,
                p1,
                dir: d.norm(),
            })
        }
        Curve::Circle(circ) => {
            let center = frame.project(*circ.location());
            let radius = circ.radius();
            let axis_dot = Vec3::from_dir(circ.position().direction()).dot(&frame.zdir);
            let is_ccw = (axis_dot >= 0.0) ^ rev;
            let mid_u = 0.5 * (f + l);
            let a0 = p0.sub(center).angle();
            if p0.dist(p1) <= precision::confusion() && (l - f).abs() > PI {
                // Full circle.
                let sweep = if is_ccw { TAU } else { -TAU };
                return Some(Prim::Arc {
                    center,
                    radius,
                    a0,
                    sweep,
                });
            }
            let a1 = p1.sub(center).angle();
            let mut sweep = norm_signed_angle(a1 - a0, is_ccw);
            if let Ok(pm_3d) = c3d.value(mid_u) {
                let pm = frame.project(pm_3d);
                let am = pm.sub(center).angle();
                let d_mid = wrap_ccw_pos(am - a0);
                let d_end = wrap_ccw_pos(a1 - a0);
                if is_ccw {
                    if d_mid > d_end + 1e-6 && d_end > 1e-6 {
                        sweep = d_end;
                    }
                } else {
                    let cw_mid = wrap_ccw_pos(a0 - am);
                    let cw_end = wrap_ccw_pos(a0 - a1);
                    if cw_mid > cw_end + 1e-6 && cw_end > 1e-6 {
                        sweep = -cw_end;
                    }
                }
            }
            Some(Prim::Arc {
                center,
                radius,
                a0,
                sweep,
            })
        }
        Curve::Trimmed(tc) => {
            let inner = tc.basis_curve();
            match inner.as_ref() {
                Curve::Line(_) => {
                    let d = p1.sub(p0);
                    if d.len() <= precision::confusion() {
                        return None;
                    }
                    Some(Prim::Seg {
                        p0,
                        p1,
                        dir: d.norm(),
                    })
                }
                Curve::Circle(circ) => {
                    let center = frame.project(*circ.location());
                    let radius = circ.radius();
                    let axis_dot = Vec3::from_dir(circ.position().direction()).dot(&frame.zdir);
                    let is_ccw = (axis_dot >= 0.0) ^ rev;
                    let a0 = p0.sub(center).angle();
                    let a1 = p1.sub(center).angle();
                    let sweep = norm_signed_angle(a1 - a0, is_ccw);
                    Some(Prim::Arc {
                        center,
                        radius,
                        a0,
                        sweep,
                    })
                }
                _ => None,
            }
        }
        _ => None,
    }
}

/// Exact outward offset of a single 2D primitive by signed distance `d`
/// (`d > 0` outward / to the right of CCW edges, `d < 0` inward).
fn offset_prim(prim: Prim, d: f64, loop_ccw: bool, tol: f64) -> Option<Prim> {
    let outward_sign = if loop_ccw { 1.0 } else { -1.0 };
    match prim {
        Prim::Seg { p0, p1, dir } => {
            // For CCW loop, outward normal is (dir.y, -dir.x)
            let n = Pt::new(dir.y * outward_sign, -dir.x * outward_sign);
            let np0 = p0.add(n.scale(d));
            let np1 = p1.add(n.scale(d));
            Some(Prim::Seg {
                p0: np0,
                p1: np1,
                dir,
            })
        }
        Prim::Arc {
            center,
            radius,
            a0,
            sweep,
        } => {
            // For a CCW arc on a CCW loop, radial direction points outward.
            let same_sense = (sweep >= 0.0) == loop_ccw;
            let nr = if same_sense { radius + d } else { radius - d };
            if nr <= tol {
                return None;
            }
            Some(Prim::Arc {
                center,
                radius: nr,
                a0,
                sweep,
            })
        }
    }
}

/// Compute exact intersections between two infinite/extended primitives.
fn intersect_prims(a: Prim, b: Prim) -> Vec<Pt> {
    match (a, b) {
        (
            Prim::Seg { p0: p1, dir: d1, .. },
            Prim::Seg { p0: p2, dir: d2, .. },
        ) => {
            let det = d1.cross(d2);
            if det.abs() < 1e-12 {
                return Vec::new();
            }
            let t = p2.sub(p1).cross(d2) / det;
            vec![p1.add(d1.scale(t))]
        }
        (
            Prim::Seg { p0, dir, .. },
            Prim::Arc { center, radius, .. },
        )
        | (
            Prim::Arc { center, radius, .. },
            Prim::Seg { p0, dir, .. },
        ) => {
            let m = p0.sub(center);
            let b_c = m.dot(dir);
            let c_c = m.dot(m) - radius * radius;
            let disc = b_c * b_c - c_c;
            if disc < -1e-10 {
                return Vec::new();
            }
            let s = disc.max(0.0).sqrt();
            if s < 1e-12 {
                vec![p0.add(dir.scale(-b_c))]
            } else {
                vec![
                    p0.add(dir.scale(-b_c - s)),
                    p0.add(dir.scale(-b_c + s)),
                ]
            }
        }
        (
            Prim::Arc {
                center: c1,
                radius: r1,
                ..
            },
            Prim::Arc {
                center: c2,
                radius: r2,
                ..
            },
        ) => {
            let diff = c2.sub(c1);
            let d = diff.len();
            if d < 1e-12 || d > r1 + r2 + 1e-10 || d < (r1 - r2).abs() - 1e-10 {
                return Vec::new();
            }
            let a_dist = (r1 * r1 - r2 * r2 + d * d) / (2.0 * d);
            let h2 = r1 * r1 - a_dist * a_dist;
            let h = h2.max(0.0).sqrt();
            let u = diff.scale(1.0 / d);
            let mid = c1.add(u.scale(a_dist));
            let perp = Pt::new(-u.y, u.x);
            if h < 1e-12 {
                vec![mid]
            } else {
                vec![mid.add(perp.scale(h)), mid.sub(perp.scale(h))]
            }
        }
    }
}

fn closest_intersection(a: Prim, b: Prim, ref_pt: Pt) -> Option<Pt> {
    let pts = intersect_prims(a, b);
    pts.into_iter()
        .min_by(|p, q| p.dist(ref_pt).partial_cmp(&q.dist(ref_pt)).unwrap_or(std::cmp::Ordering::Equal))
}

/// Build the corner join between offset primitive `prev` and `next` around `orig_corner`.
/// Returns `Some(arc)` if an arc fillet must be inserted (Arc join on convex corner),
/// or trims `prev`/`next` in place if they intersect.
fn join_corner(
    prev: &mut Prim,
    next: &mut Prim,
    orig_corner: Pt,
    offset: f64,
    loop_ccw: bool,
    join: JoinType,
    tol: f64,
) -> Option<Prim> {
    let pe = prev.end();
    let ns = next.start();
    if pe.dist(ns) <= tol {
        return None;
    }

    let t1 = prev.end_tangent();
    let t2 = next.start_tangent();
    let turn = t1.cross(t2);
    // Outward (convex) corner opens up when turning left for a CCW loop (turn > 0) with offset > 0,
    // or turning right (turn < 0, reflex corner) with offset < 0.
    let outward_sign = if loop_ccw { 1.0 } else { -1.0 };
    let is_opening = (turn * outward_sign * offset) > 1e-12;

    if is_opening && matches!(join, JoinType::Arc) {
        let r = offset.abs();
        let a0 = pe.sub(orig_corner).angle();
        let a1 = ns.sub(orig_corner).angle();
        // Arc sweeps the shorter corner angle: CCW for positive offset on CCW loop (and CW for negative).
        let arc_ccw = if offset >= 0.0 { loop_ccw } else { !loop_ccw };
        let sweep = norm_signed_angle(a1 - a0, arc_ccw);
        if sweep.abs() * r > tol {
            return Some(Prim::Arc {
                center: orig_corner,
                radius: r,
                a0,
                sweep,
            });
        }
    }

    if is_opening && matches!(join, JoinType::Tangent) {
        let l1 = Prim::Seg {
            p0: pe,
            p1: pe.add(t1),
            dir: t1,
        };
        let l2 = Prim::Seg {
            p0: ns,
            p1: ns.add(t2),
            dir: t2,
        };
        if let Some(ip) = closest_intersection(l1, l2, orig_corner) {
            prev.set_end(ip);
            next.set_start(ip);
            return None;
        }
    }

    // Intersection (or concave/closing corner under Arc join): trim to closest intersection.
    let ref_pt = pe.add(ns).scale(0.5);
    if let Some(ip) = closest_intersection(*prev, *next, ref_pt) {
        prev.set_end(ip);
        next.set_start(ip);
    }
    None
}

fn offset_single_wire(
    wire: &Wire,
    frame: &PlaneFrame,
    offset: f64,
    alt: f64,
    join: JoinType,
) -> Option<Wire> {
    let tol = precision::confusion();
    let ordered = extract_ordered_edges(wire);
    if ordered.is_empty() {
        return None;
    }

    let mut orig_prims: Vec<Prim> = Vec::with_capacity(ordered.len());
    for (edge, p0, p1) in &ordered {
        let prim = edge_to_prim(edge, *p0, *p1, frame)?;
        orig_prims.push(prim);
    }

    // Determine loop orientation via signed area.
    let orig_area: f64 = orig_prims.iter().map(|p| p.signed_area_contrib()).sum();
    if orig_area.abs() <= tol * tol {
        return None;
    }
    let loop_ccw = orig_area > 0.0;

    // Zero offset: return copy at altitude.
    if offset.abs() <= tol {
        return build_wire_from_prims(&orig_prims, frame, alt, tol);
    }

    // Offset every primitive; drop primitives whose radius collapsed (e.g. inward arc).
    let mut off_prims: Vec<(Prim, Pt)> = Vec::new(); // (offset_prim, orig_start_corner)
    let mut orig_corners: Vec<Pt> = Vec::new();
    for &p in &orig_prims {
        orig_corners.push(p.start());
        if let Some(op) = offset_prim(p, offset, loop_ccw, tol) {
            off_prims.push((op, p.start()));
        }
    }

    if off_prims.is_empty() {
        return None;
    }

    // Full circle special case.
    if off_prims.len() == 1 {
        if let Prim::Arc { sweep, .. } = off_prims[0].0 {
            if (sweep.abs() - TAU).abs() < 1e-6 {
                return build_wire_from_prims(&[off_prims[0].0], frame, alt, tol);
            }
        }
        return None;
    }

    // Join consecutive offset primitives and iteratively prune collapsed edges.
    let mut current: Vec<(Prim, Pt)> = off_prims;
    for _iter in 0..32 {
        let n = current.len();
        if n < 2 {
            return None;
        }
        let mut work = current.clone();
        let mut joins: Vec<Option<Prim>> = Vec::with_capacity(n);

        for i in 0..n {
            let j = (i + 1) % n;
            let orig_corner = work[j].1;
            let (mut p_prev, mut p_next) = (work[i].0, work[j].0);
            let arc_join = join_corner(&mut p_prev, &mut p_next, orig_corner, offset, loop_ccw, join, tol);
            work[i].0 = p_prev;
            work[j].0 = p_next;
            joins.push(arc_join);
        }

        // Check for collapsed/inverted segments.
        let mut collapsed = None;
        for (i, (p, _)) in work.iter().enumerate() {
            if !p.is_valid_after_trim(tol) {
                collapsed = Some(i);
                break;
            }
        }

        if let Some(rem) = collapsed {
            current.remove(rem);
            continue;
        }

        // Assemble final primitive list interleaving arc joins.
        let mut final_prims: Vec<Prim> = Vec::with_capacity(n * 2);
        for i in 0..n {
            final_prims.push(work[i].0);
            if let Some(j_arc) = joins[i] {
                final_prims.push(j_arc);
            }
        }

        // Verify area sign has not inverted (catches full collapse).
        let new_area: f64 = final_prims.iter().map(|p| p.signed_area_contrib()).sum();
        if new_area * orig_area <= tol * tol {
            return None;
        }

        return build_wire_from_prims(&final_prims, frame, alt, tol);
    }

    // Fallback to global 2D arrangement solver for self-intersecting / pinched contours.
    let frame2 = crate::offset2d::PlaneFrame {
        origin: frame.origin,
        xdir: frame.xdir,
        ydir: frame.ydir,
        zdir: frame.zdir,
    };
    let mut ccw_prims: Vec<crate::offset2d::Prim> = orig_prims
        .iter()
        .map(|p| match *p {
            Prim::Seg { p0, p1, dir } => crate::offset2d::Prim::Seg {
                p0: crate::offset2d::Pt::new(p0.x, p0.y),
                p1: crate::offset2d::Pt::new(p1.x, p1.y),
                dir: crate::offset2d::Pt::new(dir.x, dir.y),
            },
            Prim::Arc {
                center,
                radius,
                a0,
                sweep,
            } => crate::offset2d::Prim::Arc {
                center: crate::offset2d::Pt::new(center.x, center.y),
                radius,
                a0,
                sweep,
            },
        })
        .collect();
    if !loop_ccw {
        ccw_prims = crate::offset2d::reverse_loop(&ccw_prims);
    }
    let inputs: Vec<crate::offset2d::OffsetInput> = ccw_prims
        .into_iter()
        .map(|prim| crate::offset2d::OffsetInput {
            prim,
            offset,
            is_closing: false,
        })
        .collect();
    let mut loops = crate::offset2d::offset_ccw_loop(&inputs, join, tol);
    if loops.is_empty() {
        return None;
    }
    let best = loops.remove(0);
    let oriented = if loop_ccw {
        best
    } else {
        crate::offset2d::reverse_loop(&best)
    };
    crate::offset2d::build_wire_from_prims(&oriented, &frame2, alt, tol)
}

fn build_wire_from_prims(prims: &[Prim], frame: &PlaneFrame, alt: f64, tol: f64) -> Option<Wire> {
    if prims.is_empty() {
        return None;
    }
    let bb = Builder;
    let wire = bb.make_wire();
    let n = prims.len();

    // Create shared corner vertices.
    let mut verts: Vec<Vertex> = Vec::with_capacity(n);
    for p in prims {
        let pt3 = frame.unproject(p.start(), alt);
        verts.push(bb.make_vertex(&pt3, tol));
    }

    let zdir = frame.normal_dir().ok()?;
    let xdir = frame.x_dir().ok()?;

    for i in 0..n {
        let p = prims[i];
        let v1 = &verts[i];
        let v2 = &verts[(i + 1) % n];

        let edge: Edge = match p {
            Prim::Seg { p0, p1, .. } => {
                if p0.dist(p1) <= tol {
                    continue;
                }
                let p0_3 = frame.unproject(p0, alt);
                let p1_3 = frame.unproject(p1, alt);
                let dir3 = Dir::from_vec(Vec3::from_points(&p0_3, &p1_3)).ok()?;
                let len = p0_3.distance(&p1_3);
                let lin: Arc<Curve> = Arc::new(Curve::Line(Line::from_pnt_dir(p0_3, dir3)));
                let me = MakeEdge::curve_vertices_params(&lin, v1, v2, 0.0, len).ok()?;
                me.edge().ok()?.clone()
            }
            Prim::Arc {
                center,
                radius,
                a0,
                sweep,
            } => {
                let c3 = frame.unproject(center, alt);
                let circ_z = if sweep >= 0.0 { zdir } else { zdir.reversed() };
                let ax2 = Ax2::new(c3, circ_z, xdir).ok()?;
                let c_geom = Circle::new(ax2, radius).ok()?;
                let ch: Arc<Curve> = Arc::new(Curve::Circle(c_geom));
                let (u0, u1) = if sweep >= 0.0 {
                    (a0, a0 + sweep)
                } else {
                    (-a0, -a0 - sweep)
                };
                if (sweep.abs() - TAU).abs() < 1e-6 {
                    let me = MakeEdge::curve_params(&ch, 0.0, TAU).ok()?;
                    me.edge().ok()?.clone()
                } else {
                    let me = MakeEdge::curve_vertices_params(&ch, v1, v2, u0, u1).ok()?;
                    me.edge().ok()?.clone()
                }
            }
        };
        let _ = bb.add(wire.as_shape(), edge.as_shape());
    }

    let w_shape = wire.as_shape().clone();
    w_shape.set_closed(true);
    Wire::try_from(w_shape).ok()
}

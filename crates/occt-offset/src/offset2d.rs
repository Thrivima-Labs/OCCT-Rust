//! Exact 2D planar contour offset engine with per-edge offsets, arc collapse,
//! and global self-intersection trimming (2D arrangement + distance filtering).
//!
//! Used by prismatic/revolved solid shelling (`shell_builders.rs`) and as a
//! self-intersection fallback for `MakeWireOffset`.

use std::collections::HashMap;
use std::f64::consts::{PI, TAU};
use std::sync::Arc;

use occt_bop::ShapeKey;
use occt_brepbuilder::{MakeEdge, MakeFace};
use occt_geom::{Circle, Curve, GeomCurve, Line, Plane, Surface};
use occt_gp::{precision, Ax2, Ax3, Dir, Pnt, Vec3};
use occt_shapefix::edge::ShapeFixEdge;
use occt_topo::brep::tool as bt;
use occt_topo::{top_exp, Builder, Edge, Explorer, Face, Orientation, ShapeEnum, Vertex, Wire};

use crate::enums::JoinType;
use crate::shape_maps::oriented_clone;

/// 2D point helper.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Pt {
    pub x: f64,
    pub y: f64,
}

impl Pt {
    #[inline]
    pub fn new(x: f64, y: f64) -> Self {
        Self { x, y }
    }
    #[inline]
    pub fn sub(self, o: Self) -> Self {
        Self::new(self.x - o.x, self.y - o.y)
    }
    #[inline]
    pub fn add(self, o: Self) -> Self {
        Self::new(self.x + o.x, self.y + o.y)
    }
    #[inline]
    pub fn scale(self, s: f64) -> Self {
        Self::new(self.x * s, self.y * s)
    }
    #[inline]
    pub fn dot(self, o: Self) -> f64 {
        self.x * o.x + self.y * o.y
    }
    #[inline]
    pub fn cross(self, o: Self) -> f64 {
        self.x * o.y - self.y * o.x
    }
    #[inline]
    pub fn len(self) -> f64 {
        (self.x * self.x + self.y * self.y).sqrt()
    }
    #[inline]
    pub fn dist(self, o: Self) -> f64 {
        self.sub(o).len()
    }
    #[inline]
    pub fn norm(self) -> Self {
        let l = self.len();
        if l > 0.0 {
            self.scale(1.0 / l)
        } else {
            Self::new(1.0, 0.0)
        }
    }
    #[inline]
    pub fn angle(self) -> f64 {
        self.y.atan2(self.x)
    }
}

/// Right-handed orthonormal plane coordinate frame `(origin, xdir, ydir, zdir)`.
#[derive(Debug, Clone, Copy)]
pub(crate) struct PlaneFrame {
    pub origin: Pnt,
    pub xdir: Vec3,
    pub ydir: Vec3,
    pub zdir: Vec3,
}

impl PlaneFrame {
    pub fn from_origin_dir(origin: Pnt, z_dir: Dir) -> Option<Self> {
        let ax3 = Ax3::from_pnt_dir(origin, z_dir);
        Some(Self {
            origin: *ax3.location(),
            xdir: Vec3::from_dir(ax3.x_direction()),
            ydir: Vec3::from_dir(ax3.y_direction()),
            zdir: Vec3::from_dir(ax3.direction()),
        })
    }

    pub fn project(&self, p: Pnt) -> Pt {
        let v = Vec3::from_points(&self.origin, &p);
        Pt::new(v.dot(&self.xdir), v.dot(&self.ydir))
    }

    pub fn unproject(&self, p: Pt, alt: f64) -> Pnt {
        let mut v = self.xdir.multiplied(p.x);
        v = v.added(&self.ydir.multiplied(p.y));
        if alt != 0.0 {
            v = v.added(&self.zdir.multiplied(alt));
        }
        self.origin.translated(&v)
    }

    pub fn normal_dir(&self) -> Option<Dir> {
        Dir::from_vec(self.zdir).ok()
    }

    pub fn x_dir(&self) -> Option<Dir> {
        Dir::from_vec(self.xdir).ok()
    }
}

/// Oriented 2D contour primitive (either a line segment or circular arc).
#[derive(Debug, Clone, Copy)]
pub(crate) enum Prim {
    Seg {
        p0: Pt,
        p1: Pt,
        dir: Pt,
    },
    Arc {
        center: Pt,
        radius: f64,
        a0: f64,
        sweep: f64, // signed angle: >0 CCW, <0 CW
    },
}

/// Input primitive with per-edge offset specification for a CCW loop.
#[derive(Debug, Clone, Copy)]
pub(crate) struct OffsetInput {
    pub prim: Prim,
    /// Signed outward offset relative to the CCW loop (`>0` pushes right/outward, `<0` pushes left/inward).
    pub offset: f64,
    /// True if this edge belongs to a removed/closing face.
    pub is_closing: bool,
}

impl Prim {
    pub fn start(self) -> Pt {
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

    pub fn end(self) -> Pt {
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

    pub fn midpoint(self) -> Pt {
        self.eval(0.5)
    }

    pub fn eval(self, t: f64) -> Pt {
        match self {
            Prim::Seg { p0, p1, .. } => Pt::new(p0.x + (p1.x - p0.x) * t, p0.y + (p1.y - p0.y) * t),
            Prim::Arc {
                center,
                radius,
                a0,
                sweep,
            } => {
                let a = a0 + sweep * t;
                let (sin_a, cos_a) = occt_libm::sin_cos(a);
                Pt::new(center.x + radius * cos_a, center.y + radius * sin_a)
            }
        }
    }

    pub fn length(self) -> f64 {
        match self {
            Prim::Seg { p0, p1, .. } => p0.dist(p1),
            Prim::Arc { radius, sweep, .. } => radius * sweep.abs(),
        }
    }

    pub fn start_tangent(self) -> Pt {
        match self {
            Prim::Seg { dir, .. } => dir,
            Prim::Arc { a0, sweep, .. } => {
                let s = if sweep >= 0.0 { 1.0 } else { -1.0 };
                let (sin_a0, cos_a0) = occt_libm::sin_cos(a0);
                Pt::new(-s * sin_a0, s * cos_a0)
            }
        }
    }

    pub fn end_tangent(self) -> Pt {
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

    pub fn reversed(self) -> Self {
        match self {
            Prim::Seg { p0, p1, dir } => Prim::Seg {
                p0: p1,
                p1: p0,
                dir: Pt::new(-dir.x, -dir.y),
            },
            Prim::Arc {
                center,
                radius,
                a0,
                sweep,
            } => Prim::Arc {
                center,
                radius,
                a0: a0 + sweep,
                sweep: -sweep,
            },
        }
    }

    pub fn set_start(&mut self, p: Pt) {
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

    pub fn set_end(&mut self, p: Pt) {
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

    pub fn is_valid_after_trim(&self, tol: f64) -> bool {
        match *self {
            Prim::Seg { p0, p1, dir } => p1.sub(p0).dot(dir) > tol,
            Prim::Arc { radius, sweep, .. } => radius > tol && sweep.abs() * radius > tol,
        }
    }

    pub fn signed_area_contrib(self) -> f64 {
        match self {
            Prim::Seg { p0, p1, .. } => 0.5 * p0.cross(p1),
            Prim::Arc { radius, sweep, .. } => {
                let p0 = self.start();
                let p1 = self.end();
                let chord = 0.5 * p0.cross(p1);
                let seg = 0.5 * radius * radius * (sweep - occt_libm::sin(sweep));
                chord + seg
            }
        }
    }

    pub fn param_of_point(self, p: Pt, tol: f64) -> Option<f64> {
        match self {
            Prim::Seg { p0, p1, dir } => {
                let len = p1.sub(p0).dot(dir);
                if len <= tol {
                    return None;
                }
                let v = p.sub(p0);
                let proj = v.dot(dir);
                let perp = v.cross(dir).abs();
                if perp > tol * 10.0 + 1e-6 {
                    return None;
                }
                let t = proj / len;
                if (-1e-5..=1.0 + 1e-5).contains(&t) {
                    Some(t.clamp(0.0, 1.0))
                } else {
                    None
                }
            }
            Prim::Arc {
                center,
                radius,
                a0,
                sweep,
            } => {
                if radius <= tol || sweep.abs() <= 1e-12 {
                    return None;
                }
                let d = p.sub(center);
                if (d.len() - radius).abs() > tol * 10.0 + 1e-6 {
                    return None;
                }
                let ang = d.angle();
                let rel = if sweep >= 0.0 {
                    wrap_ccw_pos(ang - a0)
                } else {
                    -wrap_ccw_pos(a0 - ang)
                };
                if (sweep.abs() - TAU).abs() < 1e-6 {
                    let t = (rel / sweep).clamp(0.0, 1.0);
                    return Some(t);
                }
                let ang_tol = (tol / radius).max(1e-5);
                if sweep > 0.0 {
                    if rel <= sweep + ang_tol {
                        Some((rel / sweep).clamp(0.0, 1.0))
                    } else if TAU - rel <= ang_tol {
                        Some(0.0)
                    } else {
                        None
                    }
                } else {
                    if rel >= sweep - ang_tol {
                        Some((rel / sweep).clamp(0.0, 1.0))
                    } else if TAU + rel <= ang_tol {
                        Some(0.0)
                    } else {
                        None
                    }
                }
            }
        }
    }

    pub fn sub_prim(self, t0: f64, t1: f64) -> Option<Self> {
        if t1 - t0 <= 1e-9 {
            return None;
        }
        match self {
            Prim::Seg { dir, .. } => {
                let np0 = self.eval(t0);
                let np1 = self.eval(t1);
                if np1.sub(np0).dot(dir) <= 1e-9 {
                    return None;
                }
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
                let na0 = a0 + sweep * t0;
                let ns = sweep * (t1 - t0);
                if ns.abs() * radius <= 1e-9 {
                    return None;
                }
                Some(Prim::Arc {
                    center,
                    radius,
                    a0: na0,
                    sweep: ns,
                })
            }
        }
    }
}

pub(crate) fn norm_signed_angle(mut d: f64, ccw: bool) -> f64 {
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

pub(crate) fn wrap_ccw_pos(mut d: f64) -> f64 {
    while d < 0.0 {
        d += TAU;
    }
    while d >= TAU {
        d -= TAU;
    }
    d
}

pub(crate) fn loop_signed_area(prims: &[Prim]) -> f64 {
    prims.iter().map(|p| p.signed_area_contrib()).sum()
}

pub(crate) fn reverse_loop(prims: &[Prim]) -> Vec<Prim> {
    prims.iter().rev().map(|p| p.reversed()).collect()
}

/// Exact Euclidean distance from point `p` to bounded primitive `prim`.
pub(crate) fn point_to_prim_dist(p: Pt, prim: Prim) -> f64 {
    match prim {
        Prim::Seg { p0, p1, .. } => {
            let ab = p1.sub(p0);
            let l2 = ab.dot(ab);
            if l2 <= 1e-24 {
                return p.dist(p0);
            }
            let t = (p.sub(p0).dot(ab) / l2).clamp(0.0, 1.0);
            let proj = p0.add(ab.scale(t));
            p.dist(proj)
        }
        Prim::Arc {
            center,
            radius,
            a0,
            sweep,
        } => {
            let d = p.sub(center);
            let r_p = d.len();
            if r_p <= 1e-15 {
                return radius;
            }
            let ang = d.angle();
            let on_arc = if (sweep.abs() - TAU).abs() < 1e-6 {
                true
            } else if sweep > 0.0 {
                wrap_ccw_pos(ang - a0) <= sweep + 1e-9
            } else {
                wrap_ccw_pos(a0 - ang) <= -sweep + 1e-9
            };
            if on_arc {
                (r_p - radius).abs()
            } else {
                p.dist(prim.start()).min(p.dist(prim.end()))
            }
        }
    }
}

/// Point-in-loop test for a closed CCW loop of `Seg` and `Arc` primitives.
/// Uses exact ray casting along `+X` (or exact circle check for full-circle loop).
pub(crate) fn point_in_loop(p: Pt, prims: &[Prim]) -> bool {
    if prims.len() == 1 {
        if let Prim::Arc {
            center,
            radius,
            sweep,
            ..
        } = prims[0]
        {
            if (sweep.abs() - TAU).abs() < 1e-6 {
                return p.dist(center) < radius;
            }
        }
    }
    // Use an irrational-slope ray to avoid hitting vertices cleanly.
    let dir = Pt::new(0.9961946980917455, 0.08715574274765817); // cos(5 deg), sin(5 deg)
    let ray = Prim::Seg {
        p0: p,
        p1: p.add(dir),
        dir,
    };
    let mut crossings = 0usize;
    for &pr in prims {
        let pts = intersect_prims_infinite(ray, pr);
        for ip in pts {
            let t_ray = ip.sub(p).dot(dir);
            if t_ray <= 1e-11 {
                continue;
            }
            if let Some(t_pr) = pr.param_of_point(ip, 1e-7) {
                // Half-open interval [0, 1) to avoid double counting vertices.
                if t_pr < 1.0 - 1e-8 {
                    // For tangent hit on circle, check transverse crossing.
                    if let Prim::Arc { center, .. } = pr {
                        let rad = ip.sub(center);
                        if rad.dot(dir).abs() < 1e-10 * rad.len() {
                            continue;
                        }
                    }
                    crossings += 1;
                }
            }
        }
    }
    crossings % 2 == 1
}

/// Check if any primitive of loop `a` intersects or comes within `tol` of loop `b`.
pub(crate) fn loops_intersect_or_touch(a: &[Prim], b: &[Prim], tol: f64) -> bool {
    for &pa in a {
        for &pb in b {
            let pts = intersect_prims_infinite(pa, pb);
            for ip in pts {
                if pa.param_of_point(ip, tol).is_some() && pb.param_of_point(ip, tol).is_some() {
                    return true;
                }
            }
            // Also check endpoint proximity for near-tangent/overlapping arcs.
            for t in [0.0, 0.5, 1.0] {
                if point_to_prim_dist(pa.eval(t), pb) <= tol {
                    return true;
                }
                if point_to_prim_dist(pb.eval(t), pa) <= tol {
                    return true;
                }
            }
        }
    }
    false
}

/// Compute exact intersections between two infinite/unbounded primitives.
pub(crate) fn intersect_prims_infinite(a: Prim, b: Prim) -> Vec<Pt> {
    match (a, b) {
        (Prim::Seg { p0: p1, dir: d1, .. }, Prim::Seg { p0: p2, dir: d2, .. }) => {
            let det = d1.cross(d2);
            if det.abs() < 1e-12 {
                return Vec::new();
            }
            let t = p2.sub(p1).cross(d2) / det;
            vec![p1.add(d1.scale(t))]
        }
        (Prim::Seg { p0, dir, .. }, Prim::Arc { center, radius, .. })
        | (Prim::Arc { center, radius, .. }, Prim::Seg { p0, dir, .. }) => {
            let m = p0.sub(center);
            let b_c = m.dot(dir);
            let c_c = m.dot(m) - radius * radius;
            let disc = b_c * b_c - c_c;
            if disc < -1e-9 {
                return Vec::new();
            }
            let s = disc.max(0.0).sqrt();
            if s < 1e-11 {
                vec![p0.add(dir.scale(-b_c))]
            } else {
                vec![p0.add(dir.scale(-b_c - s)), p0.add(dir.scale(-b_c + s))]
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
            if d < 1e-12 || d > r1 + r2 + 1e-9 || d < (r1 - r2).abs() - 1e-9 {
                return Vec::new();
            }
            let a_dist = (r1 * r1 - r2 * r2 + d * d) / (2.0 * d);
            let h2 = r1 * r1 - a_dist * a_dist;
            let h = h2.max(0.0).sqrt();
            let u = diff.scale(1.0 / d);
            let mid = c1.add(u.scale(a_dist));
            let perp = Pt::new(-u.y, u.x);
            if h < 1e-11 {
                vec![mid]
            } else {
                vec![mid.add(perp.scale(h)), mid.sub(perp.scale(h))]
            }
        }
    }
}

fn closest_intersection(a: Prim, b: Prim, ref_pt: Pt) -> Option<Pt> {
    let pts = intersect_prims_infinite(a, b);
    pts.into_iter().min_by(|&p, &q| {
        let dp = p.dist(ref_pt);
        let dq = q.dist(ref_pt);
        if (dp - dq).abs() > 1e-5 {
            return dp
                .partial_cmp(&dq)
                .unwrap_or(std::cmp::Ordering::Equal);
        }
        // Tie-breaker for equidistant intersections (e.g. a segment tangent to a shifted arc):
        // prefer the intersection that actually lies on the bounded circular arc(s) rather
        // than on the opposite, non-existent half of the full circle.
        let arc_hits = |pt: Pt| -> u8 {
            let mut hits = 0u8;
            if matches!(a, Prim::Arc { .. }) && a.param_of_point(pt, 1e-5).is_some() {
                hits += 1;
            }
            if matches!(b, Prim::Arc { .. }) && b.param_of_point(pt, 1e-5).is_some() {
                hits += 1;
            }
            hits
        };
        let hp = arc_hits(p);
        let hq = arc_hits(q);
        if hp != hq {
            return hq.cmp(&hp);
        }
        dp.partial_cmp(&dq).unwrap_or(std::cmp::Ordering::Equal)
    })
}

/// Exact outward offset of a single primitive on a CCW loop (`d > 0` outward, `d < 0` inward).
pub(crate) fn offset_prim_ccw(prim: Prim, d: f64, tol: f64) -> Option<Prim> {
    match prim {
        Prim::Seg { p0, p1, dir } => {
            let n = Pt::new(dir.y, -dir.x);
            Some(Prim::Seg {
                p0: p0.add(n.scale(d)),
                p1: p1.add(n.scale(d)),
                dir,
            })
        }
        Prim::Arc {
            center,
            radius,
            a0,
            sweep,
        } => {
            let nr = if sweep >= 0.0 {
                radius + d
            } else {
                radius - d
            };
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

fn join_corner_ccw(
    prev: &mut Prim,
    next: &mut Prim,
    orig_corner: Pt,
    d_prev: f64,
    d_next: f64,
    had_collapsed_between: bool,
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
    let same_d = (d_prev - d_next).abs() <= 1e-9;
    let is_opening = same_d && !had_collapsed_between && (turn * d_prev) > 1e-12;

    if is_opening && matches!(join, JoinType::Arc) {
        let r = d_prev.abs();
        let a0 = pe.sub(orig_corner).angle();
        let a1 = ns.sub(orig_corner).angle();
        let arc_ccw = d_prev >= 0.0;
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

    let ref_pt = pe.add(ns).scale(0.5);
    if let Some(ip) = closest_intersection(*prev, *next, ref_pt) {
        prev.set_end(ip);
        next.set_start(ip);
    }
    None
}

/// Check whether a candidate loop has any non-adjacent self-intersection.
fn loop_has_self_intersection(prims: &[Prim], tol: f64) -> bool {
    let n = prims.len();
    if n <= 2 {
        return false;
    }
    for i in 0..n {
        for j in (i + 1)..n {
            let adj = j == i + 1 || (i == 0 && j == n - 1);
            let pts = intersect_prims_infinite(prims[i], prims[j]);
            for ip in pts {
                let (Some(ti), Some(tj)) = (
                    prims[i].param_of_point(ip, tol),
                    prims[j].param_of_point(ip, tol),
                ) else {
                    continue;
                };
                if adj {
                    // Ignore the shared endpoint.
                    let is_shared = if j == i + 1 {
                        (1.0 - ti) < 1e-4 && tj < 1e-4
                    } else {
                        ti < 1e-4 && (1.0 - tj) < 1e-4
                    };
                    if is_shared {
                        continue;
                    }
                }
                return true;
            }
        }
    }
    false
}

/// Build the extended reference contour `C_ext` where closing edges are shifted
/// by their closing offset (`+ext`) and kept edges stay at `0.0`.
fn build_extended_ref_contour(items: &[OffsetInput], tol: f64) -> Vec<Prim> {
    let has_closing = items.iter().any(|it| it.is_closing && it.offset.abs() > tol);
    if !has_closing {
        return items.iter().map(|it| it.prim).collect();
    }
    let mut shifted: Vec<Prim> = Vec::with_capacity(items.len());
    for it in items {
        let d = if it.is_closing { it.offset } else { 0.0 };
        if let Some(op) = offset_prim_ccw(it.prim, d, tol) {
            shifted.push(op);
        }
    }
    let n = shifted.len();
    if n < 2 {
        return items.iter().map(|it| it.prim).collect();
    }
    for i in 0..n {
        let j = (i + 1) % n;
        let pe = shifted[i].end();
        let ns = shifted[j].start();
        if pe.dist(ns) > tol {
            let ref_pt = pe.add(ns).scale(0.5);
            if let Some(ip) = closest_intersection(shifted[i], shifted[j], ref_pt) {
                shifted[i].set_end(ip);
                shifted[j].set_start(ip);
            }
        }
    }
    shifted
}

/// Validate a candidate CCW offset loop against the original inputs.
fn validate_offset_loop(
    prims: &[Prim],
    items: &[OffsetInput],
    ref_contour: &[Prim],
    all_inward_kept: bool,
    all_outward_kept: bool,
    tol: f64,
) -> bool {
    if prims.is_empty() {
        return false;
    }
    // Check closure.
    let n = prims.len();
    for i in 0..n {
        if prims[i].end().dist(prims[(i + 1) % n].start()) > tol.max(1e-4) {
            return false;
        }
    }
    if loop_signed_area(prims) <= tol * tol {
        return false;
    }
    if loop_has_self_intersection(prims, tol) {
        return false;
    }

    // Distance check at midpoints of every output primitive against kept input edges.
    let dist_tol = tol.max(1e-4);
    for &p in prims {
        let m = p.midpoint();
        // Skip midpoint-inside check for closing edges (they sit right on ref_contour boundary).
        let on_ref = ref_contour
            .iter()
            .any(|rp| point_to_prim_dist(m, *rp) <= dist_tol);
        if !on_ref {
            if all_inward_kept && !point_in_loop(m, ref_contour) {
                return false;
            }
            if all_outward_kept && point_in_loop(m, ref_contour) {
                return false;
            }
        }
        // Check distance to every kept original primitive when all kept edges move
        // strictly in the same direction (uniform inward/outward offset). For selective
        // per-face moves (e.g. moving one face with default_offset == 0), stationary
        // adjacent edges are allowed to extend across the moved edge's original position.
        if all_inward_kept || all_outward_kept {
            for it in items {
                if it.is_closing {
                    continue;
                }
                let req = it.offset.abs();
                if req > dist_tol {
                    let d = point_to_prim_dist(m, it.prim);
                    if d + dist_tol * 2.0 < req {
                        return false;
                    }
                }
            }
        }
    }
    true
}

/// Offsets a closed CCW 2D loop with per-edge offsets.
/// Returns 0, 1, or multiple valid non-self-intersecting CCW loops.
pub(crate) fn offset_ccw_loop(
    items: &[OffsetInput],
    join: JoinType,
    tol: f64,
) -> Vec<Vec<Prim>> {
    if items.is_empty() {
        return Vec::new();
    }
    let orig_prims: Vec<Prim> = items.iter().map(|it| it.prim).collect();
    let orig_area = loop_signed_area(&orig_prims);
    if orig_area <= tol * tol {
        return Vec::new();
    }

    // Special case: all zero offsets.
    if items.iter().all(|it| it.offset.abs() <= tol) {
        return vec![orig_prims];
    }

    // Special case: single full circle.
    if items.len() == 1 {
        if let Prim::Arc { sweep, .. } = items[0].prim {
            if (sweep.abs() - TAU).abs() < 1e-6 {
                return match offset_prim_ccw(items[0].prim, items[0].offset, tol) {
                    Some(op) => vec![vec![op]],
                    None => Vec::new(),
                };
            }
        }
        return Vec::new();
    }

    let ref_contour = build_extended_ref_contour(items, tol);
    let all_inward_kept = items
        .iter()
        .filter(|it| !it.is_closing)
        .all(|it| it.offset < -tol);
    let all_outward_kept = items
        .iter()
        .filter(|it| !it.is_closing)
        .all(|it| it.offset > tol);

    // Offset each primitive individually; track whether an adjacent arc/edge collapsed.
    #[derive(Clone, Copy)]
    struct OffItem {
        prim: Prim,
        orig_start: Pt,
        offset: f64,
        collapsed_before: bool,
    }

    let mut off_items: Vec<OffItem> = Vec::with_capacity(items.len());
    let mut collapsed_prev = false;
    let is_selective = !all_inward_kept && !all_outward_kept;
    let n_items = items.len();
    for (idx, it) in items.iter().enumerate() {
        // Direct-edit tangent fillet carry: when an un-offset circular arc connects
        // two tangent segments with different offsets (e.g., moving a rounded block's
        // top face up while keeping the adjacent side fixed), translate the fillet arc
        // center so it remains tangent to both shifted lines with the same radius.
        let mut carried_arc: Option<Prim> = None;
        if is_selective && it.offset.abs() <= tol && n_items >= 3 {
            if let Prim::Arc {
                center: orig_c,
                radius,
                a0,
                sweep,
            } = it.prim
            {
                let prev = items[(idx + n_items - 1) % n_items];
                let next = items[(idx + 1) % n_items];
                if matches!(prev.prim, Prim::Seg { .. })
                    && matches!(next.prim, Prim::Seg { .. })
                    && (prev.offset - next.offset).abs() > tol
                {
                    let tan_tol = 1e-3;
                    let t_prev_ok =
                        prev.prim.end_tangent().dot(it.prim.start_tangent()) > 1.0 - tan_tol;
                    let t_next_ok =
                        it.prim.end_tangent().dot(next.prim.start_tangent()) > 1.0 - tan_tol;
                    if t_prev_ok && t_next_ok {
                        let s = if sweep >= 0.0 { -1.0 } else { 1.0 };
                        if let (Some(l_prev), Some(l_next)) = (
                            offset_prim_ccw(prev.prim, prev.offset + s * radius, tol),
                            offset_prim_ccw(next.prim, next.offset + s * radius, tol),
                        ) {
                            if let Some(new_c) = closest_intersection(l_prev, l_next, orig_c) {
                                carried_arc = Some(Prim::Arc {
                                    center: new_c,
                                    radius,
                                    a0,
                                    sweep,
                                });
                            }
                        }
                    }
                }
            }
        }

        if let Some(op) = carried_arc.or_else(|| offset_prim_ccw(it.prim, it.offset, tol)) {
            off_items.push(OffItem {
                prim: op,
                orig_start: it.prim.start(),
                offset: it.offset,
                collapsed_before: collapsed_prev,
            });
            collapsed_prev = false;
        } else {
            collapsed_prev = true;
        }
    }
    if collapsed_prev && !off_items.is_empty() {
        off_items[0].collapsed_before = true;
    }

    if off_items.is_empty() {
        return Vec::new();
    }
    if off_items.len() == 1 {
        if let Prim::Arc { sweep, .. } = off_items[0].prim {
            if (sweep.abs() - TAU).abs() < 1e-6 {
                return vec![vec![off_items[0].prim]];
            }
        }
        return Vec::new();
    }

    // -----------------------------------------------------------------------
    // Tier 1: Fast local corner join + iterative collapse pruning.
    // -----------------------------------------------------------------------
    let mut current = off_items.clone();
    for _iter in 0..(current.len() + 8) {
        let n = current.len();
        if n < 2 {
            break;
        }
        let mut work = current.clone();
        let mut joins: Vec<Option<Prim>> = Vec::with_capacity(n);
        let mut any_disconnected = false;

        for i in 0..n {
            let j = (i + 1) % n;
            let orig_corner = work[j].orig_start;
            let (mut p_prev, mut p_next) = (work[i].prim, work[j].prim);
            let arc_join = join_corner_ccw(
                &mut p_prev,
                &mut p_next,
                orig_corner,
                work[i].offset,
                work[j].offset,
                work[j].collapsed_before,
                join,
                tol,
            );
            if arc_join.is_none() && p_prev.end().dist(p_next.start()) > tol.max(1e-4) {
                any_disconnected = true;
            }
            work[i].prim = p_prev;
            work[j].prim = p_next;
            joins.push(arc_join);
        }

        let collapsed = work
            .iter()
            .position(|w| !w.prim.is_valid_after_trim(tol));
        if let Some(rem) = collapsed {
            let next_idx = (rem + 1) % current.len();
            current[next_idx].collapsed_before = true;
            current.remove(rem);
            continue;
        }

        if any_disconnected {
            // If an edge no longer intersects its neighbor (e.g. a moved spherical/cylindrical face
            // pulled away from a flat cap that now lies outside the offset surface), try pruning
            // the unreachable edge when its two neighbors intersect each other cleanly.
            if n >= 3 {
                let mut prune_idx: Option<usize> = None;
                for i in 0..n {
                    let j = (i + 1) % n;
                    if joins[i].is_none()
                        && work[i].prim.end().dist(work[j].prim.start()) > tol.max(1e-4)
                        && (matches!(current[i].prim, Prim::Arc { .. })
                            || matches!(current[j].prim, Prim::Arc { .. }))
                        && intersect_prims_infinite(current[i].prim, current[j].prim).is_empty()
                    {
                        let j_next = (j + 1) % n;
                        let i_prev = (i + n - 1) % n;
                        let j_bridge =
                            !intersect_prims_infinite(current[i].prim, current[j_next].prim)
                                .is_empty();
                        let i_bridge =
                            !intersect_prims_infinite(current[i_prev].prim, current[j].prim)
                                .is_empty();
                        if j_bridge && (!i_bridge || current[j].offset.abs() <= current[i].offset.abs()) {
                            prune_idx = Some(j);
                            break;
                        } else if i_bridge {
                            prune_idx = Some(i);
                            break;
                        }
                    }
                }
                if let Some(rem) = prune_idx {
                    let next_idx = (rem + 1) % current.len();
                    current[next_idx].collapsed_before = true;
                    current.remove(rem);
                    continue;
                }
            }
            break;
        }

        let mut final_prims: Vec<Prim> = Vec::with_capacity(n * 2);
        for i in 0..n {
            final_prims.push(work[i].prim);
            if let Some(j_arc) = joins[i] {
                final_prims.push(j_arc);
            }
        }

        if validate_offset_loop(
            &final_prims,
            items,
            &ref_contour,
            all_inward_kept,
            all_outward_kept,
            tol,
        ) {
            return vec![final_prims];
        }
        break;
    }

    // -----------------------------------------------------------------------
    // Tier 2: Global 2D Arrangement + Distance Filtering + Loop Tracing.
    // Handles self-intersecting concave corners, narrow legs pinching off,
    // antiparallel wall collisions, and splitting into multiple pockets.
    // -----------------------------------------------------------------------
    offset_ccw_arrangement(
        items,
        &ref_contour,
        all_inward_kept,
        all_outward_kept,
        join,
        tol,
    )
}

/// Global 2D arrangement offset solver for complex/self-intersecting contours.
fn offset_ccw_arrangement(
    items: &[OffsetInput],
    ref_contour: &[Prim],
    all_inward_kept: bool,
    all_outward_kept: bool,
    join: JoinType,
    tol: f64,
) -> Vec<Vec<Prim>> {
    #[derive(Clone, Copy)]
    struct CandPrim {
        prim: Prim,
        is_closing: bool,
    }

    let mut cands: Vec<CandPrim> = Vec::new();
    let max_off = items
        .iter()
        .map(|it| it.offset.abs())
        .fold(0.0f64, f64::max);

    // Step 1: Collect offset primitives + opening-corner extensions/arcs.
    let n_in = items.len();
    let mut raw_offs: Vec<Option<Prim>> = Vec::with_capacity(n_in);
    for it in items {
        raw_offs.push(offset_prim_ccw(it.prim, it.offset, tol));
    }

    // Determine bounding-box scale to cap segment extensions cleanly.
    let mut xmin = f64::INFINITY;
    let mut xmax = f64::NEG_INFINITY;
    let mut ymin = f64::INFINITY;
    let mut ymax = f64::NEG_INFINITY;
    for it in items {
        for t in [0.0, 0.5, 1.0] {
            let p = it.prim.eval(t);
            xmin = xmin.min(p.x);
            xmax = xmax.max(p.x);
            ymin = ymin.min(p.y);
            ymax = ymax.max(p.y);
        }
    }
    let max_ext = ((xmax - xmin).hypot(ymax - ymin) + max_off * 4.0).max(10.0);

    // Build extended primitives at corners so non-adjacent intersections are found cleanly.
    let active_indices: Vec<usize> = (0..n_in).filter(|&i| raw_offs[i].is_some()).collect();
    if active_indices.len() < 2 {
        return Vec::new();
    }

    let m = active_indices.len();
    let mut work: Vec<Prim> = active_indices
        .iter()
        .map(|&idx| raw_offs[idx].unwrap())
        .collect();

    for k in 0..m {
        let k_next = (k + 1) % m;
        let idx_prev = active_indices[k];
        let idx_next = active_indices[k_next];
        let collapsed_between = (idx_prev + 1) % n_in != idx_next;
        let orig_corner = items[idx_next].prim.start();
        let d_prev = items[idx_prev].offset;
        let d_next = items[idx_next].offset;

        let pe = work[k].end();
        let ns = work[k_next].start();
        if pe.dist(ns) <= tol {
            continue;
        }
        let t1 = work[k].end_tangent();
        let t2 = work[k_next].start_tangent();
        let turn = t1.cross(t2);
        let same_d = (d_prev - d_next).abs() <= 1e-9;
        let is_opening = same_d && !collapsed_between && (turn * d_prev) > 1e-12;

        if is_opening && matches!(join, JoinType::Arc) {
            let r = d_prev.abs();
            let a0 = pe.sub(orig_corner).angle();
            let a1 = ns.sub(orig_corner).angle();
            let arc_ccw = d_prev >= 0.0;
            let sweep = norm_signed_angle(a1 - a0, arc_ccw);
            if sweep.abs() * r > tol {
                cands.push(CandPrim {
                    prim: Prim::Arc {
                        center: orig_corner,
                        radius: r,
                        a0,
                        sweep,
                    },
                    is_closing: false,
                });
            }
        } else if is_opening || d_prev != d_next {
            // Extend segments to their corner intersection (bounded by max_ext).
            let ref_pt = pe.add(ns).scale(0.5);
            if let Some(ip) = closest_intersection(work[k], work[k_next], ref_pt) {
                if ip.dist(pe) <= max_ext && ip.dist(ns) <= max_ext {
                    work[k].set_end(ip);
                    work[k_next].set_start(ip);
                }
            }
        }
    }

    // Also include original un-trimmed offset segments for segments that might cross
    // non-adjacent edges even if their adjacent corner inverted.
    for (k, &idx) in active_indices.iter().enumerate() {
        let p = work[k];
        if p.is_valid_after_trim(tol) {
            cands.push(CandPrim {
                prim: p,
                is_closing: items[idx].is_closing,
            });
        } else if let Some(orig_off) = raw_offs[idx] {
            cands.push(CandPrim {
                prim: orig_off,
                is_closing: items[idx].is_closing,
            });
        }
    }
    let _ = active_indices.len();

    // Step 2: Intersect ALL pairs of candidate primitives and collect split parameters.
    let nc = cands.len();
    let mut splits: Vec<Vec<f64>> = vec![vec![0.0, 1.0]; nc];
    for i in 0..nc {
        for j in (i + 1)..nc {
            let pts = intersect_prims_infinite(cands[i].prim, cands[j].prim);
            for ip in pts {
                if let (Some(ti), Some(tj)) = (
                    cands[i].prim.param_of_point(ip, tol),
                    cands[j].prim.param_of_point(ip, tol),
                ) {
                    splits[i].push(ti);
                    splits[j].push(tj);
                }
            }
        }
    }

    // Step 3: Split into elementary sub-primitives and filter by validity.
    let dist_tol = tol.max(1e-4);
    let mut kept_subs: Vec<Prim> = Vec::new();
    for i in 0..nc {
        let ts = &mut splits[i];
        ts.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
        let mut uniq: Vec<f64> = Vec::with_capacity(ts.len());
        for &t in ts.iter() {
            if uniq.last().is_none_or(|&prev| (t - prev).abs() > 1e-7) {
                uniq.push(t);
            }
        }
        for w in uniq.windows(2) {
            let Some(sub) = cands[i].prim.sub_prim(w[0], w[1]) else {
                continue;
            };
            if sub.length() <= tol.max(1e-6) {
                continue;
            }
            let mid = sub.midpoint();

            // Check contour side (for non-closing edges).
            if !cands[i].is_closing {
                let on_ref = ref_contour
                    .iter()
                    .any(|rp| point_to_prim_dist(mid, *rp) <= dist_tol);
                if !on_ref {
                    if all_inward_kept && !point_in_loop(mid, ref_contour) {
                        continue;
                    }
                    if all_outward_kept && point_in_loop(mid, ref_contour) {
                        continue;
                    }
                }
            }

            // Check distance to every kept original primitive when all kept edges move
            // strictly in the same direction (uniform inward/outward offset). For selective
            // per-face moves (e.g. pushing a slot wall across to merge with the opposite wall),
            // stationary neighbor edges extend across the moved edge's original position.
            if all_inward_kept || all_outward_kept {
                let mut valid = true;
                for it in items {
                    if it.is_closing {
                        continue;
                    }
                    let req = it.offset.abs();
                    if req > dist_tol {
                        let d = point_to_prim_dist(mid, it.prim);
                        if d + dist_tol * 2.0 < req {
                            valid = false;
                            break;
                        }
                    }
                }
                if !valid {
                    continue;
                }
            }

            // For closing edges, check that midpoint lies on ref_contour and isn't inside kept wall margin.
            kept_subs.push(sub);
        }
    }

    if kept_subs.is_empty() {
        return Vec::new();
    }

    // Step 4: Remove duplicate or antiparallel-coincident sub-primitives (zero-width pinches).
    let merge_tol = tol.max(1e-4);
    let mut alive = vec![true; kept_subs.len()];
    for i in 0..kept_subs.len() {
        if !alive[i] {
            continue;
        }
        let mi = kept_subs[i].midpoint();
        let si = kept_subs[i].start();
        let ei = kept_subs[i].end();
        for j in (i + 1)..kept_subs.len() {
            if !alive[j] {
                continue;
            }
            let mj = kept_subs[j].midpoint();
            if mi.dist(mj) > merge_tol {
                continue;
            }
            let sj = kept_subs[j].start();
            let ej = kept_subs[j].end();
            if si.dist(sj) <= merge_tol && ei.dist(ej) <= merge_tol {
                // Exact duplicate: drop j.
                alive[j] = false;
            } else if si.dist(ej) <= merge_tol && ei.dist(sj) <= merge_tol {
                // Antiparallel coincident (zero-width pinch): drop both!
                alive[i] = false;
                alive[j] = false;
                break;
            }
        }
    }
    let filtered: Vec<Prim> = kept_subs
        .into_iter()
        .enumerate()
        .filter_map(|(i, p)| if alive[i] { Some(p) } else { None })
        .collect();

    // Step 5: Trace closed CCW loops from the directed graph of surviving sub-primitives.
    trace_ccw_loops(&filtered, merge_tol)
}

/// Trace closed CCW loops from a set of directed non-intersecting sub-primitives.
fn trace_ccw_loops(prims: &[Prim], snap_tol: f64) -> Vec<Vec<Prim>> {
    if prims.is_empty() {
        return Vec::new();
    }

    // Cluster endpoints into vertex indices.
    let mut verts: Vec<Pt> = Vec::new();
    let mut get_vid = |p: Pt| -> usize {
        for (i, v) in verts.iter().enumerate() {
            if v.dist(p) <= snap_tol {
                return i;
            }
        }
        let id = verts.len();
        verts.push(p);
        id
    };

    let mut edges: Vec<(usize, usize, Prim)> = Vec::with_capacity(prims.len());
    for &p in prims {
        let u = get_vid(p.start());
        let v = get_vid(p.end());
        if u == v {
            // Standalone closed loop (e.g. full circle).
            if loop_signed_area(&[p]) > snap_tol * snap_tol {
                // Keep directly below.
            }
        }
        edges.push((u, v, p));
    }

    // Iteratively prune dead-end edges (in-degree 0 or out-degree 0).
    let mut active = vec![true; edges.len()];
    loop {
        let mut in_deg = vec![0usize; verts.len()];
        let mut out_deg = vec![0usize; verts.len()];
        for (i, &(u, v, _)) in edges.iter().enumerate() {
            if active[i] {
                out_deg[u] += 1;
                in_deg[v] += 1;
            }
        }
        let mut changed = false;
        for (i, &(u, v, _)) in edges.iter().enumerate() {
            if active[i] && (in_deg[u] == 0 || out_deg[v] == 0) {
                active[i] = false;
                changed = true;
            }
        }
        if !changed {
            break;
        }
    }

    // Build outgoing adjacency list.
    let mut out_adj: Vec<Vec<usize>> = vec![Vec::new(); verts.len()];
    for (i, &(u, _, _)) in edges.iter().enumerate() {
        if active[i] {
            out_adj[u].push(i);
        }
    }

    let mut used = vec![false; edges.len()];
    let mut loops: Vec<Vec<Prim>> = Vec::new();

    for start_e in 0..edges.len() {
        if !active[start_e] || used[start_e] {
            continue;
        }
        let mut chain_indices: Vec<usize> = Vec::new();
        let mut cur_e = start_e;
        let start_v = edges[start_e].0;
        let mut closed = false;

        for _step in 0..=edges.len() {
            if used[cur_e] {
                break;
            }
            used[cur_e] = true;
            chain_indices.push(cur_e);
            let cur_v = edges[cur_e].1;
            if cur_v == start_v {
                closed = true;
                break;
            }
            // Pick unused outgoing edge from cur_v with sharpest left turn (smallest CCW interior angle).
            let incoming_dir = edges[cur_e].2.end_tangent();
            let back_ang = (-incoming_dir.y).atan2(-incoming_dir.x);
            let mut best_next = None;
            let mut best_angle = f64::INFINITY;
            for &cand_e in &out_adj[cur_v] {
                if used[cand_e] {
                    continue;
                }
                let out_dir = edges[cand_e].2.start_tangent();
                let out_ang = out_dir.angle();
                // CCW turn angle from incoming reversed direction to outgoing direction.
                let ang = wrap_ccw_pos(out_ang - back_ang);
                if ang < best_angle {
                    best_angle = ang;
                    best_next = Some(cand_e);
                }
            }
            match best_next {
                Some(ne) => cur_e = ne,
                None => break,
            }
        }

        if closed && !chain_indices.is_empty() {
            let mut lp: Vec<Prim> = chain_indices.iter().map(|&i| edges[i].2).collect();
            // Merge consecutive collinear segments or concentric arcs.
            lp = merge_consecutive_prims(lp, snap_tol);
            if loop_signed_area(&lp) > snap_tol * snap_tol {
                loops.push(lp);
            }
        }
    }

    loops
}

/// Merge adjacent collinear line segments or adjacent arcs of the same circle.
fn merge_consecutive_prims(mut prims: Vec<Prim>, tol: f64) -> Vec<Prim> {
    if prims.len() < 2 {
        return prims;
    }
    let mut changed = true;
    while changed && prims.len() >= 2 {
        changed = false;
        let mut i = 0;
        while i < prims.len() && prims.len() >= 2 {
            let j = (i + 1) % prims.len();
            let merged = match (prims[i], prims[j]) {
                (
                    Prim::Seg {
                        p0: a0,
                        p1: a1,
                        dir: da,
                    },
                    Prim::Seg {
                        p0: b0,
                        p1: b1,
                        dir: db,
                    },
                ) if a1.dist(b0) <= tol && da.dot(db) > 1.0 - 1e-8 => {
                    let d = b1.sub(a0);
                    if d.len() > tol {
                        Some(Prim::Seg {
                            p0: a0,
                            p1: b1,
                            dir: d.norm(),
                        })
                    } else {
                        None
                    }
                }
                (
                    Prim::Arc {
                        center: c1,
                        radius: r1,
                        a0,
                        sweep: s1,
                    },
                    Prim::Arc {
                        center: c2,
                        radius: r2,
                        sweep: s2,
                        ..
                    },
                ) if c1.dist(c2) <= tol
                    && (r1 - r2).abs() <= tol
                    && s1 * s2 > 0.0
                    && (s1 + s2).abs() <= TAU + 1e-6 =>
                {
                    Some(Prim::Arc {
                        center: c1,
                        radius: r1,
                        a0,
                        sweep: s1 + s2,
                    })
                }
                _ => None,
            };
            if let Some(mp) = merged {
                prims[i] = mp;
                prims.remove(j);
                changed = true;
            } else {
                i += 1;
            }
        }
    }
    prims
}

// ===========================================================================
// Topology <-> 2D conversion helpers (Location-safe!)
// ===========================================================================

/// Extract ordered edges from a wire (walking vertex-to-vertex).
pub(crate) fn extract_ordered_edges(wire: &Wire) -> Vec<(Edge, Pnt, Pnt)> {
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

    let mut out = Vec::with_capacity(raw.len());
    let mut used = vec![false; raw.len()];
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

/// Convert a 3D edge on a planar face to a 2D `Prim` in `frame`.
/// If the edge's curve is a BSpline/Trimmed curve, recovers exact analytic
/// Line/Arc geometry from the optional adjacent extruded `side_face`.
pub(crate) fn edge_to_prim(
    edge: &Edge,
    p0_3d: Pnt,
    p1_3d: Pnt,
    frame: &PlaneFrame,
    side_face: Option<&Face>,
) -> Option<Prim> {
    let p0 = frame.project(p0_3d);
    let p1 = frame.project(p1_3d);
    let rev = edge.orientation() == Orientation::Reversed;

    if let Ok((Some(c3d), f, l)) = bt::curve_transformed(edge) {
        let inner_ref = match c3d.as_ref() {
            Curve::Trimmed(tc) => tc.basis_curve().as_ref(),
            other => other,
        };
        match inner_ref {
            Curve::Line(_) => {
                let d = p1.sub(p0);
                if d.len() <= precision::confusion() {
                    return None;
                }
                return Some(Prim::Seg {
                    p0,
                    p1,
                    dir: d.norm(),
                });
            }
            Curve::Circle(circ) => {
                let center = frame.project(*circ.location());
                let radius = circ.radius();
                let axis_dot = Vec3::from_dir(circ.position().direction()).dot(&frame.zdir);
                let is_ccw = (axis_dot >= 0.0) ^ rev;
                let a0 = p0.sub(center).angle();
                if p0.dist(p1) <= precision::confusion() && (l - f).abs() > PI {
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
                if let Ok(pm_3d) = c3d.value(0.5 * (f + l)) {
                    let pm = frame.project(pm_3d);
                    let am = pm.sub(center).angle();
                    let d_mid = wrap_ccw_pos(am - a0);
                    let d_end = wrap_ccw_pos(a1 - a0);
                    if is_ccw {
                        if d_mid > d_end + 1e-5 && d_end > 1e-5 {
                            sweep = d_end;
                        }
                    } else {
                        let cw_mid = wrap_ccw_pos(a0 - am);
                        let cw_end = wrap_ccw_pos(a0 - a1);
                        if cw_mid > cw_end + 1e-5 && cw_end > 1e-5 {
                            sweep = -cw_end;
                        }
                    }
                }
                return Some(Prim::Arc {
                    center,
                    radius,
                    a0,
                    sweep,
                });
            }
            _ => {
                // Fallback: recover exact analytic curve from adjacent extruded side face!
                if let Some(sf) = side_face {
                    if let Ok(Some(surf)) = bt::surface_transformed(sf) {
                        let basis = match surf.as_ref() {
                            Surface::RectangularTrimmed(rt) => rt.basis_surface().as_ref(),
                            other => other,
                        };
                        match basis {
                            Surface::Plane(_) => {
                                let d = p1.sub(p0);
                                if d.len() > precision::confusion() {
                                    return Some(Prim::Seg {
                                        p0,
                                        p1,
                                        dir: d.norm(),
                                    });
                                }
                            }
                            Surface::Cylinder(cyl) => {
                                let center = frame.project(*cyl.location());
                                let radius = cyl.radius();
                                let a0 = p0.sub(center).angle();
                                if p0.dist(p1) <= precision::confusion() {
                                    // Determine CCW/CW from midpoint and quarter point.
                                    let p_q = c3d
                                        .value(f + 0.25 * (l - f))
                                        .map(|p| frame.project(p))
                                        .ok()?;
                                    let p_h = c3d
                                        .value(f + 0.5 * (l - f))
                                        .map(|p| frame.project(p))
                                        .ok()?;
                                    let cross = p_q.sub(p0).cross(p_h.sub(p_q));
                                    let is_ccw = (cross >= 0.0) ^ rev;
                                    return Some(Prim::Arc {
                                        center,
                                        radius,
                                        a0,
                                        sweep: if is_ccw { TAU } else { -TAU },
                                    });
                                }
                                let a1 = p1.sub(center).angle();
                                let pm = c3d
                                    .value(0.5 * (f + l))
                                    .map(|p| frame.project(p))
                                    .ok()?;
                                let am = pm.sub(center).angle();
                                let d_mid_ccw = wrap_ccw_pos(am - a0);
                                let d_end_ccw = wrap_ccw_pos(a1 - a0);
                                let is_ccw = d_mid_ccw < d_end_ccw;
                                let sweep = norm_signed_angle(a1 - a0, is_ccw);
                                return Some(Prim::Arc {
                                    center,
                                    radius,
                                    a0,
                                    sweep,
                                });
                            }
                            _ => {}
                        }
                    }
                }
            }
        }
    }

    None
}

/// Build a closed 3D `Wire` on `frame` at altitude `alt` from 2D primitives.
pub(crate) fn build_wire_from_prims(
    prims: &[Prim],
    frame: &PlaneFrame,
    alt: f64,
    tol: f64,
) -> Option<Wire> {
    if prims.is_empty() {
        return None;
    }
    let bb = Builder;
    let wire = bb.make_wire();
    let n = prims.len();
    let zdir = frame.normal_dir()?;
    let xdir = frame.x_dir()?;

    // Special case: single full circle.
    if n == 1 {
        if let Prim::Arc {
            center,
            radius,
            sweep,
            ..
        } = prims[0]
        {
            if (sweep.abs() - TAU).abs() < 1e-6 {
                let c3 = frame.unproject(center, alt);
                let circ_z = if sweep >= 0.0 { zdir } else { zdir.reversed() };
                let ax2 = Ax2::new(c3, circ_z, xdir).ok()?;
                let c_geom = Circle::new(ax2, radius).ok()?;
                let ch: Arc<Curve> = Arc::new(Curve::Circle(c_geom));
                let me = MakeEdge::curve_params(&ch, 0.0, TAU).ok()?;
                let edge = me.edge().ok()?.clone();
                let _ = bb.add(wire.as_shape(), edge.as_shape());
                let ws = wire.as_shape().clone();
                ws.set_closed(true);
                return Wire::try_from(ws).ok();
            }
        }
    }

    let mut verts: Vec<Vertex> = Vec::with_capacity(n);
    for p in prims {
        let pt3 = frame.unproject(p.start(), alt);
        verts.push(bb.make_vertex(&pt3, tol));
    }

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

/// Build a valid planar `Face` on `frame` at altitude `alt` with a CCW `outer`
/// loop and optional CCW `holes` (automatically reversed to CW for inner wires).
pub(crate) fn build_planar_face_from_loops(
    outer: &[Prim],
    holes: &[Vec<Prim>],
    frame: &PlaneFrame,
    alt: f64,
    tol: f64,
) -> Option<Face> {
    let origin = frame.unproject(Pt::new(0.0, 0.0), alt);
    let ax3 = Ax3::new(origin, frame.normal_dir()?, frame.x_dir()?).ok()?;
    let surf: Arc<Surface> = Arc::new(Surface::Plane(Plane::new(ax3)));

    let outer_wire = build_wire_from_prims(outer, frame, alt, tol)?;
    let mut mf = MakeFace::surface_wire(&surf, &outer_wire, true).ok()?;

    for hole_ccw in holes {
        let hole_cw = reverse_loop(hole_ccw);
        if let Some(hw) = build_wire_from_prims(&hole_cw, frame, alt, tol) {
            let _ = mf.add(&hw);
        }
    }

    let face = mf.face_result().ok()?.clone();
    // Ensure every edge on the face has exact 2D pcurves and same-parameter flags.
    let mut sfe = ShapeFixEdge::new();
    let mut exp_e = Explorer::find(face.as_shape(), ShapeEnum::Edge);
    while exp_e.more() {
        if let Ok(e) = Edge::try_from(exp_e.current().clone()) {
            let _ = sfe.fix_add_pcurve_face(&e, &face, false, tol);
            let _ = sfe.fix_same_parameter_face(&e, &face, tol);
        }
        exp_e.next();
    }
    Some(face)
}

/// Map every edge of `shape` to its incident faces.
pub(crate) fn build_edge_to_faces_map(shape: &occt_topo::Shape) -> HashMap<ShapeKey, Vec<Face>> {
    let mut map: HashMap<ShapeKey, Vec<Face>> = HashMap::new();
    let mut exp_f = Explorer::find(shape, ShapeEnum::Face);
    while exp_f.more() {
        if let Ok(f) = Face::try_from(exp_f.current().clone()) {
            let mut exp_e = Explorer::find(f.as_shape(), ShapeEnum::Edge);
            while exp_e.more() {
                let ek = ShapeKey(exp_e.current().clone());
                let entry = map.entry(ek).or_default();
                if !entry.iter().any(|existing| existing.is_same(f.as_shape())) {
                    entry.push(f.clone());
                }
                exp_e.next();
            }
        }
        exp_f.next();
    }
    map
}

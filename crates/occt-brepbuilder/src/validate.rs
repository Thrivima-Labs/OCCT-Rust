//! Native 2D planar wire validation and tangential contact vertex-sharing for `MakeFace`.
//!
//! Validates that closed wires on a planar face do not cross or overlap themselves, that inner
//! (hole) wires lie inside the outer wire without crossing any other wire, and splits edges at
//! isolated tangential wire-to-wire contact points so adjacent loops share a topological vertex.

use crate::error::{Error, Result};
use occt_geom::{Curve, CurveType, GeomAdaptorCurve, GeomCurve, Plane, Surface};
use occt_gp::{precision as prec, Pnt};
use occt_topo::brep::tool as bt;
use occt_topo::topods::Iterator as TIter;
use occt_topo::{top_exp, Builder, Edge, Explorer, Face, Orientation, ShapeEnum, Vertex, Wire};
use std::f64::consts::PI;
use std::sync::Arc;

const CONF: f64 = prec::confusion();
const CONTACT_TOL: f64 = 1e-5;

/// Project a 3D point onto a plane's `(u, v)` frame.
fn project_2d(pln: &Plane, p: &Pnt) -> [f64; 2] {
    let ax = pln.position();
    let o = ax.location();
    let x = ax.x_direction();
    let y = ax.y_direction();
    let dx = p.x() - o.x();
    let dy = p.y() - o.y();
    let dz = p.z() - o.z();
    [
        dx * x.x() + dy * x.y() + dz * x.z(),
        dx * y.x() + dy * y.y() + dz * y.z(),
    ]
}

fn dist2(a: [f64; 2], b: [f64; 2]) -> f64 {
    let dx = a[0] - b[0];
    let dy = a[1] - b[1];
    dx * dx + dy * dy
}

fn dist(a: [f64; 2], b: [f64; 2]) -> f64 {
    dist2(a, b).sqrt()
}

fn cross2(a: [f64; 2], b: [f64; 2]) -> f64 {
    a[0] * b[1] - a[1] * b[0]
}

fn sub2(a: [f64; 2], b: [f64; 2]) -> [f64; 2] {
    [a[0] - b[0], a[1] - b[1]]
}

struct EdgeRep {
    edge: Edge,
    curve: Arc<Curve>,
    first: f64,
    last: f64,
    reversed: bool,
    closed: bool,
    periodic: bool,
    is_line: bool,
    /// Polyline samples in edge traversal order (`t_samples[k]` corresponds to `pts[k]`).
    pts: Vec<[f64; 2]>,
    ts: Vec<f64>,
    bbox: [f64; 4], // [xmin, ymin, xmax, ymax]
}

impl EdgeRep {
    fn eval(&self, pln: &Plane, t: f64) -> Result<[f64; 2]> {
        Ok(project_2d(pln, &self.curve.d0(t)?))
    }

    fn d1(&self, pln: &Plane, t: f64) -> Result<([f64; 2], [f64; 2])> {
        let r = self.curve.d1(t)?;
        let p = project_2d(pln, &r.p);
        let ax = pln.position();
        let x = ax.x_direction();
        let y = ax.y_direction();
        let d = [
            r.d1.x() * x.x() + r.d1.y() * x.y() + r.d1.z() * x.z(),
            r.d1.x() * y.x() + r.d1.y() * y.y() + r.d1.z() * y.z(),
        ];
        Ok((p, d))
    }

    fn start_pt(&self) -> [f64; 2] {
        self.pts[0]
    }

    fn end_pt(&self) -> [f64; 2] {
        *self.pts.last().unwrap()
    }
}

fn extract_wire_edges(pln: &Plane, w: &Wire) -> Result<Vec<EdgeRep>> {
    let mut out = Vec::new();
    let mut ex = Explorer::find(w.as_shape(), ShapeEnum::Edge);
    while ex.more() {
        let edge = Edge::from_shape_unchecked(ex.current().clone());
        ex.next();
        if bt::degenerated(&edge) {
            continue;
        }
        let (Some(c3d), first, last) = bt::curve_transformed(&edge)? else {
            continue;
        };
        let aca = GeomAdaptorCurve::with_bounds(&c3d, first, last)?;
        let ctype = aca.get_type();
        let is_line = ctype == CurveType::Line;
        let periodic = c3d.is_periodic();
        let (vf, vl) = top_exp::vertices(&edge, false);
        let closed = !vf.is_null() && vf.is_same(vl.as_shape());
        let reversed = edge.orientation() == Orientation::Reversed;

        let n = if is_line {
            1usize
        } else if ctype == CurveType::BSplineCurve {
            96usize
        } else {
            64usize
        };

        let mut pts = Vec::with_capacity(n + 1);
        let mut ts = Vec::with_capacity(n + 1);
        let mut xmin = f64::INFINITY;
        let mut ymin = f64::INFINITY;
        let mut xmax = f64::NEG_INFINITY;
        let mut ymax = f64::NEG_INFINITY;
        for k in 0..=n {
            let s = k as f64 / n as f64;
            let t = if reversed {
                last + (first - last) * s
            } else {
                first + (last - first) * s
            };
            let p = project_2d(pln, &c3d.d0(t)?);
            xmin = xmin.min(p[0]);
            ymin = ymin.min(p[1]);
            xmax = xmax.max(p[0]);
            ymax = ymax.max(p[1]);
            pts.push(p);
            ts.push(t);
        }
        out.push(EdgeRep {
            edge,
            curve: c3d,
            first,
            last,
            reversed,
            closed,
            periodic,
            is_line,
            pts,
            ts,
            bbox: [xmin, ymin, xmax, ymax],
        });
    }
    Ok(out)
}

fn bbox_overlap(a: [f64; 4], b: [f64; 4], pad: f64) -> bool {
    a[0] <= b[2] + pad && b[0] <= a[2] + pad && a[1] <= b[3] + pad && b[1] <= a[3] + pad
}

/// Minimum squared distance between two 2D segments AB and CD, plus their closest parameters `(u, v) in [0,1]^2`
/// and whether the segments properly cross in their interiors.
fn seg_seg_closest(a: [f64; 2], b: [f64; 2], c: [f64; 2], d: [f64; 2]) -> (f64, f64, f64, bool) {
    let ab = sub2(b, a);
    let cd = sub2(d, c);
    let ac = sub2(c, a);
    let denom = cross2(ab, cd);
    if denom.abs() > 1e-18 {
        let u = cross2(ac, cd) / denom;
        let v = cross2(ac, ab) / denom;
        if (0.0..=1.0).contains(&u) && (0.0..=1.0).contains(&v) {
            let proper = u > 1e-9 && u < 1.0 - 1e-9 && v > 1e-9 && v < 1.0 - 1e-9;
            return (0.0, u, v, proper);
        }
    }
    // Check point-to-segment distances for all 4 endpoints.
    let pt_seg = |p: [f64; 2], s0: [f64; 2], s1: [f64; 2]| -> (f64, f64) {
        let v = sub2(s1, s0);
        let l2 = v[0] * v[0] + v[1] * v[1];
        if l2 <= 1e-30 {
            return (dist2(p, s0), 0.0);
        }
        let t = (((p[0] - s0[0]) * v[0] + (p[1] - s0[1]) * v[1]) / l2).clamp(0.0, 1.0);
        let q = [s0[0] + t * v[0], s0[1] + t * v[1]];
        (dist2(p, q), t)
    };
    let (d0, v0) = pt_seg(a, c, d);
    let mut best = (d0, 0.0, v0);
    let (d1, v1) = pt_seg(b, c, d);
    if d1 < best.0 {
        best = (d1, 1.0, v1);
    }
    let (d2, u2) = pt_seg(c, a, b);
    if d2 < best.0 {
        best = (d2, u2, 0.0);
    }
    let (d3, u3) = pt_seg(d, a, b);
    if d3 < best.0 {
        best = (d3, u3, 1.0);
    }
    (best.0, best.1, best.2, false)
}

/// Refine a closest/intersection pair `(t1, t2)` on two exact 2D projected curves inside `[lo1, hi1] x [lo2, hi2]`.
fn refine_pair(
    pln: &Plane,
    e1: &EdgeRep,
    e2: &EdgeRep,
    t1_init: f64,
    lo1: f64,
    hi1: f64,
    t2_init: f64,
    lo2: f64,
    hi2: f64,
) -> Result<(f64, f64, f64)> {
    let mut t1 = t1_init.clamp(lo1, hi1);
    let mut t2 = t2_init.clamp(lo2, hi2);
    let (p1, _) = e1.d1(pln, t1)?;
    let (p2, _) = e2.d1(pln, t2)?;
    let mut best_d2 = dist2(p1, p2);
    let mut best = (t1, t2);

    // Damped Gauss-Newton minimizing |c1(t1) - c2(t2)|^2
    for _ in 0..24 {
        let (q1, d1) = e1.d1(pln, t1)?;
        let (q2, d2) = e2.d1(pln, t2)?;
        let r = sub2(q1, q2);
        let cur_d2 = r[0] * r[0] + r[1] * r[1];
        if cur_d2 < best_d2 {
            best_d2 = cur_d2;
            best = (t1, t2);
        }
        if cur_d2 < 1e-26 {
            break;
        }
        // Jacobian J = [d1, -d2]
        let a11 = d1[0] * d1[0] + d1[1] * d1[1];
        let a12 = -(d1[0] * d2[0] + d1[1] * d2[1]);
        let a22 = d2[0] * d2[0] + d2[1] * d2[1];
        let b1 = -(r[0] * d1[0] + r[1] * d1[1]);
        let b2 = r[0] * d2[0] + r[1] * d2[1];
        let det = a11 * a22 - a12 * a12;
        let (dt1, dt2) = if det.abs() > 1e-18 * (a11 * a22).max(1e-30) {
            ((a22 * b1 - a12 * b2) / det, (-a12 * b1 + a11 * b2) / det)
        } else {
            // Nearly parallel tangents (e.g. tangential contact): take coordinate descent steps.
            let s1 = if a11 > 1e-24 { b1 / a11 } else { 0.0 };
            let s2 = if a22 > 1e-24 { b2 / a22 } else { 0.0 };
            (0.5 * s1, 0.5 * s2)
        };
        if dt1.abs() + dt2.abs() < 1e-14 * ((hi1 - lo1) + (hi2 - lo2)).max(1.0) {
            break;
        }
        let mut alpha = 1.0;
        let mut improved = false;
        for _ in 0..8 {
            let nt1 = (t1 + alpha * dt1).clamp(lo1, hi1);
            let nt2 = (t2 + alpha * dt2).clamp(lo2, hi2);
            let nq1 = e1.eval(pln, nt1)?;
            let nq2 = e2.eval(pln, nt2)?;
            let nd2 = dist2(nq1, nq2);
            if nd2 < cur_d2 {
                t1 = nt1;
                t2 = nt2;
                if nd2 < best_d2 {
                    best_d2 = nd2;
                    best = (t1, t2);
                }
                improved = true;
                break;
            }
            alpha *= 0.5;
        }
        if !improved {
            break;
        }
    }
    Ok((best.0, best.1, best_d2.sqrt()))
}

/// Closest distance from a 2D point `q` to an edge (coarse polyline + exact refinement).
fn point_to_edge_dist(pln: &Plane, q: [f64; 2], e: &EdgeRep) -> Result<(f64, f64)> {
    let mut best_d2 = f64::INFINITY;
    let mut best_k = 0usize;
    let mut best_u = 0.0;
    for k in 0..e.pts.len() - 1 {
        let a = e.pts[k];
        let b = e.pts[k + 1];
        let v = sub2(b, a);
        let l2 = v[0] * v[0] + v[1] * v[1];
        let u = if l2 > 1e-30 {
            (((q[0] - a[0]) * v[0] + (q[1] - a[1]) * v[1]) / l2).clamp(0.0, 1.0)
        } else {
            0.0
        };
        let p = [a[0] + u * v[0], a[1] + u * v[1]];
        let d2 = dist2(q, p);
        if d2 < best_d2 {
            best_d2 = d2;
            best_k = k;
            best_u = u;
        }
    }
    let t0 = e.ts[best_k];
    let t1 = e.ts[best_k + 1];
    let (lo, hi) = if t0 <= t1 { (t0, t1) } else { (t1, t0) };
    let mut t = t0 + best_u * (t1 - t0);
    // Newton refinement on |c(t) - q|^2
    for _ in 0..12 {
        let (p, d1) = e.d1(pln, t)?;
        let r = sub2(p, q);
        let denom = d1[0] * d1[0] + d1[1] * d1[1];
        if denom <= 1e-24 {
            break;
        }
        let dt = -(r[0] * d1[0] + r[1] * d1[1]) / denom;
        let nt = (t + dt).clamp(lo, hi);
        if (nt - t).abs() < 1e-14 * (hi - lo).max(1.0) {
            t = nt;
            break;
        }
        t = nt;
    }
    let p = e.eval(pln, t)?;
    Ok((dist(p, q), t))
}

/// Winding number of a closed wire `edges` around a 2D point `q`.
fn wire_winding(edges: &[EdgeRep], q: [f64; 2]) -> f64 {
    let mut total = 0.0;
    for e in edges {
        for k in 0..e.pts.len() - 1 {
            let a = sub2(e.pts[k], q);
            let b = sub2(e.pts[k + 1], q);
            total += cross2(a, b).atan2(a[0] * b[0] + a[1] * b[1]);
        }
    }
    total / (2.0 * PI)
}

/// Minimum distance from point `q` to any edge in `edges` (fast polyline approximation).
fn point_to_wire_poly_dist(q: [f64; 2], edges: &[EdgeRep]) -> f64 {
    let mut best = f64::INFINITY;
    for e in edges {
        for k in 0..e.pts.len() - 1 {
            let a = e.pts[k];
            let b = e.pts[k + 1];
            let v = sub2(b, a);
            let l2 = v[0] * v[0] + v[1] * v[1];
            let u = if l2 > 1e-30 {
                (((q[0] - a[0]) * v[0] + (q[1] - a[1]) * v[1]) / l2).clamp(0.0, 1.0)
            } else {
                0.0
            };
            let p = [a[0] + u * v[0], a[1] + u * v[1]];
            best = best.min(dist2(q, p));
        }
    }
    best.sqrt()
}

/// Check if a single curved edge self-intersects (e.g. a figure-eight periodic spline).
fn edge_self_intersects(pln: &Plane, e: &EdgeRep) -> Result<bool> {
    if e.is_line || e.pts.len() < 5 {
        return Ok(false);
    }
    let nseg = e.pts.len() - 1;
    let span = (e.last - e.first).abs();
    for i in 0..nseg {
        for j in (i + 2)..nseg {
            if e.closed && i == 0 && j == nseg - 1 {
                continue;
            }
            let (d2, u, v, _proper) = seg_seg_closest(e.pts[i], e.pts[i + 1], e.pts[j], e.pts[j + 1]);
            // Use generous chord-level prefilter for curves.
            let seg_len = dist(e.pts[i], e.pts[i + 1]).max(dist(e.pts[j], e.pts[j + 1]));
            if d2 > (0.25 * seg_len + 1e-4).powi(2) {
                continue;
            }
            let (lo1, hi1) = if e.ts[i] <= e.ts[i + 1] {
                (e.ts[i], e.ts[i + 1])
            } else {
                (e.ts[i + 1], e.ts[i])
            };
            let (lo2, hi2) = if e.ts[j] <= e.ts[j + 1] {
                (e.ts[j], e.ts[j + 1])
            } else {
                (e.ts[j + 1], e.ts[j])
            };
            let t1_0 = e.ts[i] + u * (e.ts[i + 1] - e.ts[i]);
            let t2_0 = e.ts[j] + v * (e.ts[j + 1] - e.ts[j]);
            let (t1, t2, d) = refine_pair(pln, e, e, t1_0, lo1, hi1, t2_0, lo2, hi2)?;
            if d <= CONTACT_TOL {
                let dt = (t1 - t2).abs();
                let wrap_dt = if e.closed { (span - dt).abs() } else { dt };
                if dt > 1e-4 * span && wrap_dt > 1e-4 * span {
                    return Ok(true);
                }
            }
        }
    }
    Ok(false)
}

/// Check if a single closed wire crosses or overlaps itself.
fn validate_single_wire(pln: &Plane, edges: &[EdgeRep]) -> Result<()> {
    if edges.is_empty() {
        return Ok(());
    }
    // 1. Single-edge self-intersection.
    for e in edges {
        if edge_self_intersects(pln, e)? {
            return Err(Error::Construction("MakeFace: self-intersecting edge in wire"));
        }
    }
    // 2. Pairwise edge-edge crossing or overlap.
    let m = edges.len();
    for i in 0..m {
        for j in (i + 1)..m {
            let ei = &edges[i];
            let ej = &edges[j];
            if !bbox_overlap(ei.bbox, ej.bbox, 1e-3) {
                continue;
            }
            let adjacent_fwd = (i + 1) % m == j;
            let adjacent_bwd = (j + 1) % m == i;

            // Check for retracing / overlapping edges: sample interior points of ei against ej (and vice versa).
            for &(a, b) in &[(ei, ej), (ej, ei)] {
                let mut coinc_interior = 0usize;
                for frac in [0.25, 0.5, 0.75] {
                    let t = a.first + frac * (a.last - a.first);
                    let q = a.eval(pln, t)?;
                    let (d, _) = point_to_edge_dist(pln, q, b)?;
                    if d <= CONTACT_TOL {
                        coinc_interior += 1;
                    }
                }
                if coinc_interior >= 2 {
                    return Err(Error::Construction("MakeFace: overlapping edges in wire"));
                }
            }

            // Check segment-segment intersections between ei and ej.
            let ni = ei.pts.len() - 1;
            let nj = ej.pts.len() - 1;
            for ki in 0..ni {
                for kj in 0..nj {
                    let (d2, u, v, _proper) =
                        seg_seg_closest(ei.pts[ki], ei.pts[ki + 1], ej.pts[kj], ej.pts[kj + 1]);
                    let seg_len = dist(ei.pts[ki], ei.pts[ki + 1]).max(dist(ej.pts[kj], ej.pts[kj + 1]));
                    if d2 > (0.25 * seg_len + 1e-4).powi(2) {
                        continue;
                    }
                    let (lo1, hi1) = if ei.ts[ki] <= ei.ts[ki + 1] {
                        (ei.ts[ki], ei.ts[ki + 1])
                    } else {
                        (ei.ts[ki + 1], ei.ts[ki])
                    };
                    let (lo2, hi2) = if ej.ts[kj] <= ej.ts[kj + 1] {
                        (ej.ts[kj], ej.ts[kj + 1])
                    } else {
                        (ej.ts[kj + 1], ej.ts[kj])
                    };
                    let t1_0 = ei.ts[ki] + u * (ei.ts[ki + 1] - ei.ts[ki]);
                    let t2_0 = ej.ts[kj] + v * (ej.ts[kj + 1] - ej.ts[kj]);
                    let (t1, _t2, d) = refine_pair(pln, ei, ej, t1_0, lo1, hi1, t2_0, lo2, hi2)?;
                    if d > CONTACT_TOL {
                        continue;
                    }
                    let p = ei.eval(pln, t1)?;
                    // Ignore the shared connection vertex of adjacent edges, UNLESS the edges retrace out of it.
                    let at_i_start = dist(p, ei.start_pt()) <= CONTACT_TOL;
                    let at_i_end = dist(p, ei.end_pt()) <= CONTACT_TOL;
                    let at_j_start = dist(p, ej.start_pt()) <= CONTACT_TOL;
                    let at_j_end = dist(p, ej.end_pt()) <= CONTACT_TOL;
                    if adjacent_fwd && at_i_end && at_j_start {
                        // Check if ej retraces back onto ei past the vertex. Require BOTH near (0.02)
                        // and further-out (0.15) samples to lie on the partner edge so a smooth
                        // zero-angle tangent cusp (e.g. a line meeting a circle tangentially, where
                        // separation grows quadratically as dy^2/(2R)) is not falsely rejected.
                        let v_shared = ei.end_pt();
                        let check_retrace = |frac: f64| -> Result<(bool, bool)> {
                            let dt_i = frac * (ei.last - ei.first);
                            let dt_j = frac * (ej.last - ej.first);
                            let ti = if ei.reversed { ei.first + dt_i } else { ei.last - dt_i };
                            let tj = if ej.reversed { ej.last - dt_j } else { ej.first + dt_j };
                            let pi = ei.eval(pln, ti)?;
                            let pj = ej.eval(pln, tj)?;
                            let sep_i = dist(pi, v_shared);
                            let sep_j = dist(pj, v_shared);
                            let (d_ji, _) = point_to_edge_dist(pln, pj, ei)?;
                            let (d_ij, _) = point_to_edge_dist(pln, pi, ej)?;
                            Ok((
                                sep_j > 0.0 && d_ji <= CONTACT_TOL.min(0.1 * sep_j),
                                sep_i > 0.0 && d_ij <= CONTACT_TOL.min(0.1 * sep_i),
                            ))
                        };
                        let (j_near, i_near) = check_retrace(0.02)?;
                        if j_near || i_near {
                            let (j_far, i_far) = check_retrace(0.15)?;
                            if (j_near && j_far) || (i_near && i_far) {
                                return Err(Error::Construction("MakeFace: retracing edges in wire"));
                            }
                        }
                        continue;
                    }
                    if adjacent_bwd && at_j_end && at_i_start {
                        let v_shared = ei.start_pt();
                        let check_retrace = |frac: f64| -> Result<(bool, bool)> {
                            let dt_i = frac * (ei.last - ei.first);
                            let dt_j = frac * (ej.last - ej.first);
                            let ti = if ei.reversed { ei.last - dt_i } else { ei.first + dt_i };
                            let tj = if ej.reversed { ej.first + dt_j } else { ej.last - dt_j };
                            let pi = ei.eval(pln, ti)?;
                            let pj = ej.eval(pln, tj)?;
                            let sep_i = dist(pi, v_shared);
                            let sep_j = dist(pj, v_shared);
                            let (d_ji, _) = point_to_edge_dist(pln, pj, ei)?;
                            let (d_ij, _) = point_to_edge_dist(pln, pi, ej)?;
                            Ok((
                                sep_j > 0.0 && d_ji <= CONTACT_TOL.min(0.1 * sep_j),
                                sep_i > 0.0 && d_ij <= CONTACT_TOL.min(0.1 * sep_i),
                            ))
                        };
                        let (j_near, i_near) = check_retrace(0.02)?;
                        if j_near || i_near {
                            let (j_far, i_far) = check_retrace(0.15)?;
                            if (j_near && j_far) || (i_near && i_far) {
                                return Err(Error::Construction("MakeFace: retracing edges in wire"));
                            }
                        }
                        continue;
                    }
                    // Non-adjacent edges touching at a shared vertex (e.g. two touching cubes sharing a pinch corner):
                    // allowed only if BOTH are at their endpoints and the wire does not cross itself at that vertex.
                    let at_i_endpt = at_i_start || at_i_end;
                    let at_j_endpt = at_j_start || at_j_end;
                    if at_i_endpt && at_j_endpt {
                        continue;
                    }
                    // Otherwise an edge hits the interior of another edge: self-intersection!
                    return Err(Error::Construction("MakeFace: self-intersecting wire"));
                }
            }
        }
    }
    Ok(())
}

/// Tangent-contact record between an edge of wire A and an edge of wire B.
struct ContactPoint {
    wire_a_idx: usize,
    edge_a_idx: usize,
    t_a: f64,
    edge_b_idx: usize,
    t_b: f64,
    pt2d: [f64; 2],
}

/// Split an edge at an interior parameter `t_mid` using a shared vertex `v_touch`,
/// or re-root a closed periodic edge so its seam vertex is `v_touch` at `t_mid`.
fn split_edge_at_vertex(e: &EdgeRep, t_mid: f64, v_touch: &Vertex) -> Result<Vec<Edge>> {
    let b = Builder;
    let tol_e = bt::tolerance_edge(&e.edge).max(CONF);
    let tol_v = bt::tolerance_vertex(v_touch).max(CONF);
    if e.closed && e.periodic {
        let period = e.curve.period().unwrap_or(e.last - e.first);
        // For a closed circle, rotate its local Ax2 by `t_mid` so the seam vertex `v_touch` sits at
        // canonical parameter `0.0` with range `[0.0, 2π]` (clean STEP roundtrip).
        let (curve_out, p0, p1) = if let Curve::Circle(circ) = e.curve.as_ref() {
            let mut tr = occt_gp::Trsf::new();
            tr.set_rotation(circ.axis(), t_mid);
            let mut rot_circ = circ.clone();
            if occt_geom::GeomCurve::transform(&mut rot_circ, &tr).is_ok() {
                (Arc::new(Curve::Circle(rot_circ)), 0.0, period)
            } else {
                (e.curve.clone(), t_mid, t_mid + period)
            }
        } else {
            (e.curve.clone(), t_mid, t_mid + period)
        };
        let ne = b.make_edge(Some(curve_out), tol_e);
        let mut vf = v_touch.clone();
        vf.set_orientation(Orientation::Forward);
        let mut vr = v_touch.clone();
        vr.set_orientation(Orientation::Reversed);
        b.add(ne.as_shape(), vf.as_shape())?;
        b.add(ne.as_shape(), vr.as_shape())?;
        b.update_vertex_on_edge(&vf, p0, &ne, tol_v)?;
        b.update_vertex_on_edge(&vr, p1, &ne, tol_v)?;
        b.range(&ne, p0, p1, false)?;
        let ne = ne.oriented(e.edge.orientation());
        return Ok(vec![ne]);
    }
    // Check if t_mid is already at an endpoint of `e`.
    let span = (e.last - e.first).abs();
    if (t_mid - e.first).abs() <= 1e-6 * span || (e.last - t_mid).abs() <= 1e-6 * span {
        return Ok(vec![e.edge.clone()]);
    }
    let (v_first, v_last) = top_exp::vertices(&e.edge, false);
    let make_sub = |v0: &Vertex, p0: f64, v1: &Vertex, p1: f64| -> Result<Edge> {
        let sub = b.make_edge(Some(e.curve.clone()), tol_e);
        let mut vf = v0.clone();
        vf.set_orientation(Orientation::Forward);
        let mut vr = v1.clone();
        vr.set_orientation(Orientation::Reversed);
        b.add(sub.as_shape(), vf.as_shape())?;
        b.add(sub.as_shape(), vr.as_shape())?;
        b.update_vertex_on_edge(&vf, p0, &sub, bt::tolerance_vertex(v0).max(CONF))?;
        b.update_vertex_on_edge(&vr, p1, &sub, bt::tolerance_vertex(v1).max(CONF))?;
        b.range(&sub, p0, p1, false)?;
        Ok(sub)
    };
    let e1 = make_sub(&v_first, e.first, v_touch, t_mid)?;
    let e2 = make_sub(v_touch, t_mid, &v_last, e.last)?;
    if e.reversed {
        Ok(vec![
            e2.oriented(Orientation::Reversed),
            e1.oriented(Orientation::Reversed),
        ])
    } else {
        Ok(vec![
            e1.oriented(Orientation::Forward),
            e2.oriented(Orientation::Forward),
        ])
    }
}

/// Validate a planar face when adding a closed wire `new_wire` to `face` (which already contains `existing_wires`).
///
/// Rejects self-intersecting / overlapping wires, wires that cross another wire, and inner wires
/// that lie outside the outer wire. If `new_wire` touches an existing wire tangentially at an
/// isolated point without crossing, splits the touching edge(s) to share a common vertex so
/// `BRepCheck_Analyzer` accepts the valid self-touching profile.
pub(crate) fn validate_and_insert_planar_wire(face: &mut Face, new_wire: &Wire) -> Result<bool> {
    let (Some(surf), loc) = bt::surface(face) else {
        return Ok(false);
    };
    let Surface::Plane(pln_raw) = &*surf else {
        return Ok(false);
    };
    if !bt::is_closed(new_wire.as_shape()) {
        return Ok(false);
    }
    let pln = if loc.is_identity() {
        pln_raw.clone()
    } else {
        let mut p = pln_raw.clone();
        let _ = occt_geom::GeomSurface::transform(&mut p, loc.transformation());
        p
    };

    let new_edges = extract_wire_edges(&pln, new_wire)?;
    if new_edges.is_empty() {
        return Ok(false);
    }

    // 1. Validate the new wire by itself.
    validate_single_wire(&pln, &new_edges)?;

    // Collect existing wires on the face.
    let mut existing_wires: Vec<Wire> = Vec::new();
    let mut it = TIter::of(face.as_shape());
    while it.more() {
        if it.value().shape_type() == ShapeEnum::Wire {
            existing_wires.push(Wire::from_shape_unchecked(it.value().clone()));
        }
        it.next();
    }
    if existing_wires.is_empty() {
        return Ok(false);
    }

    let mut existing_reps: Vec<Vec<EdgeRep>> = Vec::with_capacity(existing_wires.len());
    for ew in &existing_wires {
        existing_reps.push(extract_wire_edges(&pln, ew)?);
    }

    // 2. Check that `new_wire` lies inside the outer wire (existing_reps[0]) and outside any other holes.
    let outer_reps = &existing_reps[0];
    let mut tested_any = false;
    for ne in &new_edges {
        for &p in &ne.pts {
            let d_outer = point_to_wire_poly_dist(p, outer_reps);
            if d_outer > 1e-3 {
                tested_any = true;
                let wn = wire_winding(outer_reps, p);
                if wn.abs() < 0.5 {
                    return Err(Error::Construction(
                        "MakeFace: inner wire lies outside or crosses outer wire",
                    ));
                }
            }
            for hole_reps in &existing_reps[1..] {
                let d_h = point_to_wire_poly_dist(p, hole_reps);
                if d_h > 1e-3 {
                    let wn = wire_winding(hole_reps, p);
                    if wn.abs() > 0.5 {
                        return Err(Error::Construction(
                            "MakeFace: inner wire overlaps or lies inside another hole",
                        ));
                    }
                }
            }
        }
    }
    // Also check if an existing wire has points outside/crossing when `new_wire` is very small or close.
    if !tested_any {
        // Test midpoint of first edge.
        let p = new_edges[0].eval(&pln, 0.5 * (new_edges[0].first + new_edges[0].last))?;
        let d_outer = point_to_wire_poly_dist(p, outer_reps);
        if d_outer > 1e-5 && wire_winding(outer_reps, p).abs() < 0.5 {
            return Err(Error::Construction(
                "MakeFace: inner wire lies outside outer wire",
            ));
        }
    }

    // 3. Find all contacts / crossings between `new_wire` and every existing wire.
    let mut contacts: Vec<ContactPoint> = Vec::new();
    for (wi, ereps) in existing_reps.iter().enumerate() {
        for (ei_idx, ei) in ereps.iter().enumerate() {
            for (ej_idx, ej) in new_edges.iter().enumerate() {
                if !bbox_overlap(ei.bbox, ej.bbox, 1e-3) {
                    continue;
                }
                // Check for overlap (2+ interior points coinciding).
                for &(a, b) in &[(ei, ej), (ej, ei)] {
                    let mut coinc = 0usize;
                    for frac in [0.25, 0.5, 0.75] {
                        let t = a.first + frac * (a.last - a.first);
                        let q = a.eval(&pln, t)?;
                        let (d, _) = point_to_edge_dist(&pln, q, b)?;
                        if d <= CONTACT_TOL {
                            coinc += 1;
                        }
                    }
                    if coinc >= 2 {
                        return Err(Error::Construction(
                            "MakeFace: wires overlap along a segment",
                        ));
                    }
                }
                let ni = ei.pts.len() - 1;
                let nj = ej.pts.len() - 1;
                for ki in 0..ni {
                    for kj in 0..nj {
                        let (d2, u, v, _proper) =
                            seg_seg_closest(ei.pts[ki], ei.pts[ki + 1], ej.pts[kj], ej.pts[kj + 1]);
                        let seg_len =
                            dist(ei.pts[ki], ei.pts[ki + 1]).max(dist(ej.pts[kj], ej.pts[kj + 1]));
                        if d2 > (0.25 * seg_len + 1e-4).powi(2) {
                            continue;
                        }
                        let (lo1, hi1) = if ei.ts[ki] <= ei.ts[ki + 1] {
                            (ei.ts[ki], ei.ts[ki + 1])
                        } else {
                            (ei.ts[ki + 1], ei.ts[ki])
                        };
                        let (lo2, hi2) = if ej.ts[kj] <= ej.ts[kj + 1] {
                            (ej.ts[kj], ej.ts[kj + 1])
                        } else {
                            (ej.ts[kj + 1], ej.ts[kj])
                        };
                        let t1_0 = ei.ts[ki] + u * (ei.ts[ki + 1] - ei.ts[ki]);
                        let t2_0 = ej.ts[kj] + v * (ej.ts[kj + 1] - ej.ts[kj]);
                        let (t1, t2, d) = refine_pair(&pln, ei, ej, t1_0, lo1, hi1, t2_0, lo2, hi2)?;
                        if d > CONTACT_TOL {
                            continue;
                        }
                        let (p1, d1) = ei.d1(&pln, t1)?;
                        let (_, d2_vec) = ej.d1(&pln, t2)?;
                        let l1 = (d1[0] * d1[0] + d1[1] * d1[1]).sqrt();
                        let l2 = (d2_vec[0] * d2_vec[0] + d2_vec[1] * d2_vec[1]).sqrt();
                        let sin_ang = if l1 > 1e-12 && l2 > 1e-12 {
                            cross2(d1, d2_vec).abs() / (l1 * l2)
                        } else {
                            0.0
                        };
                        // Transverse intersection in interior of an edge is a crossing.
                        let span1 = (ei.last - ei.first).abs();
                        let span2 = (ej.last - ej.first).abs();
                        let i_interior =
                            (t1 - ei.first).abs() > 1e-5 * span1 && (ei.last - t1).abs() > 1e-5 * span1;
                        let j_interior =
                            (t2 - ej.first).abs() > 1e-5 * span2 && (ej.last - t2).abs() > 1e-5 * span2;
                        if sin_ang > 1e-3 && (i_interior || j_interior) {
                            return Err(Error::Construction(
                                "MakeFace: wires cross each other",
                            ));
                        }
                        // Deduplicate contact points.
                        if !contacts.iter().any(|c| dist(c.pt2d, p1) <= 1e-4) {
                            contacts.push(ContactPoint {
                                wire_a_idx: wi,
                                edge_a_idx: ei_idx,
                                t_a: t1,
                                edge_b_idx: ej_idx,
                                t_b: t2,
                                pt2d: p1,
                            });
                        }
                    }
                }
            }
        }
    }

    if contacts.is_empty() {
        return Ok(false);
    }

    // 4. Isolated tangential contact(s) without crossing: split the touching edges and share a vertex!
    // (Currently handle the common 1-contact case cleanly; multiple isolated contacts also work via per-edge lookup.)
    let b = Builder;
    let mut updated_existing: Vec<Vec<Edge>> = existing_reps
        .iter()
        .map(|reps| reps.iter().map(|r| r.edge.clone()).collect())
        .collect();
    let mut updated_new: Vec<Edge> = new_edges.iter().map(|r| r.edge.clone()).collect();

    // Only split if not already sharing a vertex at the contact point.
    let mut any_split = false;
    for c in &contacts {
        let ea = &existing_reps[c.wire_a_idx][c.edge_a_idx];
        let eb = &new_edges[c.edge_b_idx];
        let p3d = ea.curve.d0(c.t_a)?;
        // Check if ea and eb already share a vertex at p3d.
        let (va0, va1) = top_exp::vertices(&ea.edge, false);
        let (vb0, vb1) = top_exp::vertices(&eb.edge, false);
        let already_shared = [&va0, &va1].iter().any(|va| {
            !va.is_null()
                && [&vb0, &vb1].iter().any(|vb| {
                    !vb.is_null() && va.is_same(vb.as_shape()) && bt::pnt(va).distance(&p3d) <= 1e-4
                })
        });
        if already_shared {
            continue;
        }
        // Create or reuse a vertex at p3d.
        let v_touch = if !va0.is_null() && bt::pnt(&va0).distance(&p3d) <= 1e-5 {
            va0
        } else if !va1.is_null() && bt::pnt(&va1).distance(&p3d) <= 1e-5 {
            va1
        } else if !vb0.is_null() && bt::pnt(&vb0).distance(&p3d) <= 1e-5 {
            vb0
        } else if !vb1.is_null() && bt::pnt(&vb1).distance(&p3d) <= 1e-5 {
            vb1
        } else {
            b.make_vertex(&p3d, CONF)
        };

        let split_a = split_edge_at_vertex(ea, c.t_a, &v_touch)?;
        let split_b = split_edge_at_vertex(eb, c.t_b, &v_touch)?;

        // Replace in updated_existing[c.wire_a_idx] and updated_new (matching by edge identity).
        if let Some(pos) = updated_existing[c.wire_a_idx]
            .iter()
            .position(|e| e.as_shape().is_same(ea.edge.as_shape()))
        {
            updated_existing[c.wire_a_idx].splice(pos..=pos, split_a);
        }
        if let Some(pos) = updated_new
            .iter()
            .position(|e| e.as_shape().is_same(eb.edge.as_shape()))
        {
            updated_new.splice(pos..=pos, split_b);
        }
        any_split = true;
    }

    if !any_split {
        return Ok(false);
    }

    // Rebuild the face with the split wires (preserving wire orientations).
    let nf = face.empty_copied();
    for (wi, edges_list) in updated_existing.into_iter().enumerate() {
        let w = b.make_wire();
        for e in edges_list {
            b.add(w.as_shape(), e.as_shape())?;
        }
        w.set_closed(true);
        let w = w.oriented(existing_wires[wi].orientation());
        b.add(nf.as_shape(), w.as_shape())?;
    }
    let nw = b.make_wire();
    for e in updated_new {
        b.add(nw.as_shape(), e.as_shape())?;
    }
    nw.set_closed(true);
    let nw = nw.oriented(new_wire.orientation());
    b.add(nf.as_shape(), nw.as_shape())?;
    b.natural_restriction(&nf, false)?;
    *face = nf;
    Ok(true)
}

/// Validate a single closed wire on a planar face (called when the first wire is added).
pub(crate) fn validate_first_planar_wire(face: &Face, w: &Wire) -> Result<()> {
    let (Some(surf), loc) = bt::surface(face) else {
        return Ok(());
    };
    let Surface::Plane(pln_raw) = &*surf else {
        return Ok(());
    };
    if !bt::is_closed(w.as_shape()) {
        return Ok(());
    }
    let pln = if loc.is_identity() {
        pln_raw.clone()
    } else {
        let mut p = pln_raw.clone();
        let _ = occt_geom::GeomSurface::transform(&mut p, loc.transformation());
        p
    };
    let edges = extract_wire_edges(&pln, w)?;
    validate_single_wire(&pln, &edges)
}

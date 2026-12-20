//! Per-node geometry in global coordinates (the sub-shape's cumulative location applied), samples, and point
//! distances to edges and faces.
//!
//! Distances:
//! - point to edge: nearest sample point, then Newton on |C(t) - P|² within the two neighbouring sample
//!   intervals; the result is always the distance to an actual curve point (an upper bound that is exact when
//!   Newton converges to the foot), never to a chord.
//! - point to face: the foot on the surface, kept only if its (u, v) lies inside the face (even-odd test against
//!   the face's pcurves sampled in UV), and the distance to the face's boundary edges; the minimum of the two.
//!   The foot comes from occt-extrema (Extrema_ExtPS, every extremum within the face's UV box) on planes,
//!   cylinders, cones, spheres and tori, and from a Newton iteration on (S - P)·Su = (S - P)·Sv = 0 seeded from
//!   the nearest point of a 9×9 grid over the UV box on every other surface (and when ExtPS fails).

use crate::params::{self, Params};
use occt_geom::geom2d::{GeomCurve2d, HCurve2d};
use occt_geom::{GeomAdaptorSurface, GeomCurve, GeomSurface, HCurve, HSurface, Surface};
use occt_gp::Pnt;
use occt_topo::brep::tool as bt;
use occt_topo::{Edge, Explorer, Face, Orientation, Shape, ShapeEnum, Vertex};
use std::sync::Arc;

pub type P3 = [f64; 3];

#[inline]
pub fn p3(p: &Pnt) -> P3 {
    [p.x(), p.y(), p.z()]
}
#[inline]
fn sub(a: P3, b: P3) -> P3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
#[inline]
fn dot(a: P3, b: P3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
#[inline]
pub fn dist(a: P3, b: P3) -> f64 {
    dot(sub(a, b), sub(a, b)).sqrt()
}
#[inline]
fn v3(v: &occt_gp::Vec3) -> P3 {
    [v.x(), v.y(), v.z()]
}

/// How an edge is evaluated in 3D.
pub enum CurveEval {
    /// The 3D curve, moved to global coordinates.
    C3(HCurve),
    /// A pcurve on a surface (global): edges without a 3D curve.
    OnSurface(HCurve2d, HSurface),
}

impl CurveEval {
    fn d0(&self, t: f64) -> Option<P3> {
        match self {
            CurveEval::C3(c) => c.d0(t).ok().map(|p| p3(&p)),
            CurveEval::OnSurface(pc, s) => {
                let q = pc.d0(t).ok()?;
                s.d0(q.x(), q.y()).ok().map(|p| p3(&p))
            }
        }
    }
    fn d2(&self, t: f64) -> Option<(P3, P3, P3)> {
        match self {
            CurveEval::C3(c) => c.d2(t).ok().map(|r| (p3(&r.p), v3(&r.d1), v3(&r.d2))),
            CurveEval::OnSurface(pc, s) => {
                let c = pc.d2(t).ok()?;
                let r = s.d2(c.p.x(), c.p.y()).ok()?;
                let (du, dv, ddu, ddv) = (c.d1.x(), c.d1.y(), c.d2.x(), c.d2.y());
                let (su, sv, suu, svv, suv) = (v3(&r.d1u), v3(&r.d1v), v3(&r.d2u), v3(&r.d2v), v3(&r.d2uv));
                let d1 = [0, 1, 2].map(|k| su[k] * du + sv[k] * dv);
                let d2 = [0, 1, 2].map(|k| {
                    suu[k] * du * du + 2.0 * suv[k] * du * dv + svv[k] * dv * dv + su[k] * ddu + sv[k] * ddv
                });
                Some((p3(&r.p), d1, d2))
            }
        }
    }
}

pub struct VertexGeo {
    pub point: P3,
    pub tol: f64,
}

pub struct EdgeGeo {
    pub eval: Option<CurveEval>,
    /// Parameters of the 3D curve (global), if any.
    pub params: Option<Params>,
    pub range: (f64, f64),
    pub tol: f64,
    pub same_parameter: bool,
    pub same_range: bool,
    pub degenerated: bool,
    /// Continuities of the regularities stored on the edge (sorted).
    pub regularities: Vec<i32>,
    /// (parameter, point) samples, ends included.
    pub samples: Vec<(f64, P3)>,
}

pub struct PCurveInfo {
    pub edge: usize,
    pub orientation: Orientation,
    pub params: Option<Params>,
    pub range: (f64, f64),
}

pub struct FaceGeo {
    pub surf: Option<HSurface>,
    pub params: Option<Params>,
    pub adaptor: Option<GeomAdaptorSurface>,
    pub tol: f64,
    pub natural: bool,
    /// UV box of the face.
    pub uv: (f64, f64, f64, f64),
    pub u_period: Option<f64>,
    pub v_period: Option<f64>,
    /// The boundary in UV as segments (x0, y0, x1, y1), for the even-odd inside test.
    pub segs: Vec<[f64; 4]>,
    /// Whether the boundary is known (pcurves found for every edge).
    pub has_boundary: bool,
    /// Interior samples (inside the face) in 3D.
    pub interior: Vec<P3>,
    /// Newton seeds: a grid over the UV box.
    pub seeds: Vec<(f64, f64, P3)>,
    /// Boundary edge nodes.
    pub edges: Vec<usize>,
    pub pcurves: Vec<PCurveInfo>,
}

/// Sampling density.
#[derive(Clone, Copy, Debug)]
pub struct Density {
    /// Points per edge (segments).
    pub edge: usize,
    /// Grid size per face direction.
    pub face: usize,
}

pub fn vertex_geo(s: &Shape) -> VertexGeo {
    let v = Vertex::from_shape_unchecked(s.clone());
    VertexGeo { point: p3(&bt::pnt(&v)), tol: bt::tolerance_vertex(&v) }
}

fn continuity_rank(c: occt_geom::Shape) -> i32 {
    use occt_geom::Shape as S;
    match c {
        S::C0 => 0,
        S::G1 => 1,
        S::C1 => 2,
        S::G2 => 3,
        S::C2 => 4,
        S::C3 => 5,
        S::CN => 6,
    }
}

pub fn edge_geo(s: &Shape, d: Density) -> EdgeGeo {
    let e = Edge::from_shape_unchecked(s.clone());
    let te = s.tshape().unwrap().edge_data().unwrap();
    let tol = te.tolerance;
    let mut regularities: Vec<i32> =
        te.curves.iter().filter(|c| c.is_regularity()).map(|c| continuity_rank(c.continuity())).collect();
    regularities.sort_unstable();
    drop(te);
    let (c, l, f, la) = bt::curve(&e);
    let mut eval = None;
    let mut params = None;
    let mut range = (f, la);
    if let Some(c) = c {
        let g = if l.is_identity() { Some(c) } else { c.transformed(l.transformation()).ok().map(Arc::new) };
        if let Some(g) = g {
            params = Some(params::curve(&g));
            eval = Some(CurveEval::C3(g));
        }
    } else {
        let (pc, surf, sl, f, la) = bt::curve_on_surface_first(&e);
        if let (Some(pc), Some(surf)) = (pc, surf) {
            // curve_on_surface_first already includes the edge's location.
            let gs = if sl.is_identity() { Some(surf) } else { surf.transformed(sl.transformation()).ok().map(Arc::new) };
            if let Some(gs) = gs {
                eval = Some(CurveEval::OnSurface(pc, gs));
                range = (f, la);
            }
        }
    }
    let mut samples = Vec::new();
    if let Some(ev) = &eval {
        if range.0.is_finite() && range.1.is_finite() {
            let n = d.edge.max(2);
            for i in 0..=n {
                let t = if i == n { range.1 } else { range.0 + (range.1 - range.0) * i as f64 / n as f64 };
                if let Some(p) = ev.d0(t) {
                    samples.push((t, p));
                }
            }
        }
    }
    if samples.is_empty() {
        // No usable curve: the vertices stand for the edge.
        let mut ex = Explorer::find(s, ShapeEnum::Vertex);
        while ex.more() {
            let v = Vertex::from_shape_unchecked(ex.current().clone());
            samples.push((0.0, p3(&bt::pnt(&v))));
            ex.next();
        }
    }
    EdgeGeo {
        eval,
        params,
        range,
        tol,
        same_parameter: bt::same_parameter(&e),
        same_range: bt::same_range(&e),
        degenerated: bt::degenerated(&e),
        regularities,
        samples,
    }
}

fn is_elementary(s: &Surface) -> bool {
    matches!(s, Surface::Plane(_) | Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) | Surface::Torus(_))
}

/// `find_edge(shape)` maps an edge occurrence of the face to its node.
pub fn face_geo(s: &Shape, d: Density, find_edge: &dyn Fn(&Shape) -> Option<usize>) -> FaceGeo {
    let f = Face::from_shape_unchecked(s.oriented(Orientation::Forward));
    let tf = s.tshape().unwrap().face_data().unwrap();
    let (tol, natural) = (tf.tolerance, tf.natural_restriction);
    drop(tf);
    let (surf, l) = bt::surface(&f);
    let surf = surf.and_then(|x| if l.is_identity() { Some(x) } else { x.transformed(l.transformation()).ok().map(Arc::new) });
    let params = surf.as_ref().map(|x| params::surface(x));
    let mut fg = FaceGeo {
        params,
        adaptor: None,
        tol,
        natural,
        uv: (0.0, 0.0, 0.0, 0.0),
        u_period: None,
        v_period: None,
        segs: Vec::new(),
        has_boundary: true,
        interior: Vec::new(),
        seeds: Vec::new(),
        edges: Vec::new(),
        pcurves: Vec::new(),
        surf: None,
    };
    // Boundary: pcurves of every edge occurrence, sampled in UV.
    let mut bx = (f64::INFINITY, f64::NEG_INFINITY, f64::INFINITY, f64::NEG_INFINITY);
    let mut ex = Explorer::find(f.as_shape(), ShapeEnum::Edge);
    while ex.more() {
        let occ = ex.current().clone();
        ex.next();
        let node = find_edge(&occ);
        let e = Edge::from_shape_unchecked(occ.clone());
        if let Some(n) = node {
            if !fg.edges.contains(&n) {
                fg.edges.push(n);
            }
        }
        let (pc, first, last, _) = bt::curve_on_surface(&e, &f);
        let Some(pc) = pc else {
            fg.has_boundary = false;
            if let Some(n) = node {
                fg.pcurves.push(PCurveInfo { edge: n, orientation: occ.orientation(), params: None, range: (first, last) });
            }
            continue;
        };
        if let Some(n) = node {
            fg.pcurves.push(PCurveInfo {
                edge: n,
                orientation: occ.orientation(),
                params: Some(params::curve2d(&pc)),
                range: (first, last),
            });
        }
        if !(first.is_finite() && last.is_finite()) {
            fg.has_boundary = false;
            continue;
        }
        let n = d.edge.max(2) * 2;
        let mut prev: Option<(f64, f64)> = None;
        for i in 0..=n {
            let t = if i == n { last } else { first + (last - first) * i as f64 / n as f64 };
            if let Ok(q) = pc.d0(t) {
                let (x, y) = (q.x(), q.y());
                bx = (bx.0.min(x), bx.1.max(x), bx.2.min(y), bx.3.max(y));
                if let Some((px, py)) = prev {
                    fg.segs.push([px, py, x, y]);
                }
                prev = Some((x, y));
            }
        }
    }
    let Some(surf) = surf else {
        return fg;
    };
    let (su0, su1, sv0, sv1) = surf.bounds();
    if fg.segs.is_empty() {
        fg.has_boundary = false;
        bx = (su0, su1, sv0, sv1);
    }
    // Infinite surfaces without a boundary are sampled on a bounded window.
    let clampb = |x: f64| x.clamp(-1e5, 1e5);
    fg.uv = (clampb(bx.0), clampb(bx.1), clampb(bx.2), clampb(bx.3));
    if surf.is_u_periodic() {
        fg.u_period = surf.u_period().ok();
    }
    if surf.is_v_periodic() {
        fg.v_period = surf.v_period().ok();
    }
    if is_elementary(&surf) {
        let (u0, u1, v0, v1) = fg.uv;
        fg.adaptor = GeomAdaptorSurface::with_bounds(&surf, u0, u1, v0, v1, 0.0, 0.0).ok();
    }
    fg.surf = Some(surf.clone());
    // Interior grid (cell centres) kept when inside; seeds on the full grid.
    let (u0, u1, v0, v1) = fg.uv;
    let n = d.face.max(1);
    for i in 0..n {
        for j in 0..n {
            let u = u0 + (u1 - u0) * (i as f64 + 0.5) / n as f64;
            let v = v0 + (v1 - v0) * (j as f64 + 0.5) / n as f64;
            if fg.inside(u, v) {
                if let Ok(p) = surf.d0(u, v) {
                    fg.interior.push(p3(&p));
                }
            }
        }
    }
    let m = (2 * n + 1).max(9);
    for i in 0..m {
        for j in 0..m {
            let u = u0 + (u1 - u0) * i as f64 / (m - 1) as f64;
            let v = v0 + (v1 - v0) * j as f64 / (m - 1) as f64;
            if let Ok(p) = surf.d0(u, v) {
                fg.seeds.push((u, v, p3(&p)));
            }
        }
    }
    fg
}

impl FaceGeo {
    /// Even-odd test of (u, v) against the boundary (true when the boundary is unknown), after moving u and v
    /// into the face's period window.
    pub fn inside(&self, mut u: f64, mut v: f64) -> bool {
        if !self.has_boundary {
            return true;
        }
        let (u0, _, v0, _) = self.uv;
        let eps = 1e-12;
        if let Some(t) = self.u_period {
            if t > 0.0 {
                u = u0 + (u - u0 + eps).rem_euclid(t) - eps;
            }
        }
        if let Some(t) = self.v_period {
            if t > 0.0 {
                v = v0 + (v - v0 + eps).rem_euclid(t) - eps;
            }
        }
        let mut c = false;
        for s in &self.segs {
            let (x0, y0, x1, y1) = (s[0], s[1], s[2], s[3]);
            if (y0 > v) != (y1 > v) {
                let x = x0 + (v - y0) / (y1 - y0) * (x1 - x0);
                if u < x {
                    c = !c;
                }
            }
        }
        c
    }
}

/// Distance from `p` to the edge (see the module doc).
pub fn dist_point_edge(p: P3, e: &EdgeGeo) -> f64 {
    let n = e.samples.len();
    if n == 0 {
        return f64::INFINITY;
    }
    let mut bi = 0;
    let mut best = f64::INFINITY;
    for (i, s) in e.samples.iter().enumerate() {
        let d = dist(p, s.1);
        if d < best {
            best = d;
            bi = i;
        }
    }
    if best == 0.0 || n < 2 {
        return best;
    }
    let Some(ev) = &e.eval else { return best };
    let lo = e.samples[bi.saturating_sub(1)].0;
    let hi = e.samples[(bi + 1).min(n - 1)].0;
    let mut t = e.samples[bi].0;
    for _ in 0..30 {
        let Some((c, d1, d2)) = ev.d2(t) else { break };
        let r = sub(c, p);
        let f = dot(r, d1);
        let df = dot(d1, d1) + dot(r, d2);
        if df <= 0.0 || !df.is_finite() {
            break;
        }
        let nt = (t - f / df).clamp(lo.min(hi), lo.max(hi));
        let step = (nt - t).abs();
        t = nt;
        if step <= 1e-15 * (1.0 + t.abs()) {
            break;
        }
    }
    if let Some(c) = ev.d0(t) {
        best = best.min(dist(p, c));
    }
    best
}

/// Distance from `p` to the face: `edges` are the EdgeGeo of its boundary (see the module doc).
pub fn dist_point_face(p: P3, f: &FaceGeo, edges: &[&EdgeGeo]) -> f64 {
    let mut best = f64::INFINITY;
    for e in edges {
        best = best.min(dist_point_edge(p, e));
    }
    let Some(surf) = &f.surf else { return best };
    let (u0, u1, v0, v1) = f.uv;
    let mut done = false;
    if let Some(a) = &f.adaptor {
        let pp = Pnt::new(p[0], p[1], p[2]);
        if let Ok(x) = occt_extrema::ext_ps::ExtPS::with_bounds(&pp, a, u0, u1, v0, v1, 1e-9, 1e-9) {
            if x.is_done() {
                done = true;
                for i in 1..=x.nb_ext().unwrap_or(0) {
                    if let (Ok(sq), Ok(q)) = (x.square_distance(i), x.point(i)) {
                        let (u, v) = q.parameter();
                        if sq.sqrt() < best && f.inside(u, v) {
                            best = sq.sqrt();
                        }
                    }
                }
            }
        }
    }
    if !done && !f.seeds.is_empty() {
        // The three nearest seeds, each descended to a local minimum.
        let mut near = [(f64::INFINITY, 0usize); 3];
        for (i, sd) in f.seeds.iter().enumerate() {
            let d = dist(p, sd.2);
            if d < near[2].0 {
                near[2] = (d, i);
                near.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
            }
        }
        for &(d, k) in &near {
            if !d.is_finite() {
                continue;
            }
            let (u, v) = minimize_on_surface(surf, p, f.seeds[k].0, f.seeds[k].1, f);
            if f.inside(u, v) {
                if let Ok(q) = surf.d0(u, v) {
                    best = best.min(dist(p, p3(&q)));
                }
            }
        }
    }
    best
}

/// Local minimum of |S(u, v) - P|² from (u, v) within the UV box: Newton steps on the gradient when the Hessian
/// is positive definite, Gauss-Newton steps otherwise, each halved until the distance decreases.
fn minimize_on_surface(surf: &HSurface, p: P3, mut u: f64, mut v: f64, f: &FaceGeo) -> (f64, f64) {
    let (u0, u1, v0, v1) = f.uv;
    // Periodic directions wrap (the inside test brings the result back into the face's window).
    let (cu, cv) = (f.u_period.is_none(), f.v_period.is_none());
    let clu = |x: f64| if cu { x.clamp(u0, u1) } else { x };
    let clv = |x: f64| if cv { x.clamp(v0, v1) } else { x };
    let d2at = |u: f64, v: f64| surf.d0(u, v).map(|q| { let w = sub(p3(&q), p); dot(w, w) }).unwrap_or(f64::INFINITY);
    let mut cur = d2at(u, v);
    for _ in 0..60 {
        let Ok(r) = surf.d2(u, v) else { break };
        let (s0, su, sv, suu, svv, suv) = (p3(&r.p), v3(&r.d1u), v3(&r.d1v), v3(&r.d2u), v3(&r.d2v), v3(&r.d2uv));
        let w = sub(s0, p);
        let (f1, f2) = (dot(w, su), dot(w, sv));
        let (g11, g12, g22) = (dot(su, su), dot(su, sv), dot(sv, sv));
        let (a11, a12, a22) = (g11 + dot(w, suu), g12 + dot(w, suv), g22 + dot(w, svv));
        // A step, with a coordinate held at its bound when the step would leave the box there (projected
        // Newton): the other coordinate then takes its own 1D step.
        let at_u = |du: f64| cu && ((u <= u0 && du < 0.0) || (u >= u1 && du > 0.0));
        let at_v = |dv: f64| cv && ((v <= v0 && dv < 0.0) || (v >= v1 && dv > 0.0));
        let solve = |a11: f64, a12: f64, a22: f64| -> Option<(f64, f64)> {
            let det = a11 * a22 - a12 * a12;
            if !(det > 0.0 && a11 > 0.0) || !det.is_finite() {
                return None;
            }
            let (du, dv) = ((-f1 * a22 + f2 * a12) / det, (-f2 * a11 + f1 * a12) / det);
            match (at_u(du), at_v(dv)) {
                (false, false) => Some((du, dv)),
                (true, false) if a22 > 0.0 => Some((0.0, -f2 / a22)),
                (false, true) if a11 > 0.0 => Some((-f1 / a11, 0.0)),
                _ => None,
            }
        };
        let steps = [solve(a11, a12, a22), solve(g11, g12, g22)];
        let mut moved = false;
        let mut tiny = false;
        'steps: for (du, dv) in steps.into_iter().flatten() {
            let mut t = 1.0;
            for _ in 0..30 {
                let nu = clu(u + t * du);
                let nv = clv(v + t * dv);
                if (nu - u).abs() + (nv - v).abs() <= 1e-15 * (1.0 + u.abs() + v.abs()) {
                    tiny = true;
                    break 'steps;
                }
                let d = d2at(nu, nv);
                if d < cur {
                    u = nu;
                    v = nv;
                    cur = d;
                    moved = true;
                    break 'steps;
                }
                t *= 0.5;
            }
        }
        if !moved || tiny || cur == 0.0 {
            break;
        }
    }
    (u, v)
}

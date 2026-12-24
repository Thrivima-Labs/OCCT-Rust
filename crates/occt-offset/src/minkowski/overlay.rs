//! The overlay of two Gauss maps on the unit sphere: an arrangement of great-circle arcs, as a
//! half-edge structure, with each region labelled by the core point and radius of the sum.
//!
//! Directions closer than `ang` are one vertex, and arcs whose poles are closer than `ang` lie on
//! one great circle; a vertex within `2 ang` of an arc splits it. Inputs carry rounding of order
//! `1e-16`, so these snaps only ever join what is geometrically one (shared normals, parallel
//! edges); the positional effect of a snap is `ang * size`, below the model tolerance.

use std::f64::consts::TAU;

use super::input::Body;
use super::vec3::*;
use super::{MinkowskiError, MinkowskiResult};

/// One arc of the overlay, running counterclockwise about `pole` from vertex `from` to `to`.
#[derive(Debug, Clone)]
pub(super) struct OverlayArc {
    pub pole: V3,
    pub from: usize,
    pub to: usize,
    pub sweep: f64,
    /// For each body, the arc it lies on (and whether that arc's pole agrees with `pole`).
    pub src: [Option<(usize, bool)>; 2],
}

/// Half-edge `2k` runs along arc `k`, `2k + 1` against it; each half-edge has its face on its left
/// (seen from outside the sphere), so the face of `2k` is on the `+pole` side.
#[derive(Debug, Clone)]
pub(super) struct Overlay {
    pub verts: Vec<V3>,
    pub arcs: Vec<OverlayArc>,
    /// Outgoing half-edges of each vertex, counterclockwise round it.
    pub out: Vec<Vec<usize>>,
    pub next: Vec<usize>,
    pub face_of: Vec<usize>,
    /// One half-edge of each face.
    pub faces: Vec<usize>,
    /// Core point and radius of the sum on each face: a sphere of that centre and radius over the
    /// face's normals, or a sharp vertex when the radius is zero.
    pub point: Vec<V3>,
    pub radius: Vec<f64>,
}

impl Overlay {
    pub fn origin(&self, h: usize) -> usize {
        let a = &self.arcs[h / 2];
        if h.is_multiple_of(2) {
            a.from
        } else {
            a.to
        }
    }

    pub fn dest(&self, h: usize) -> usize {
        self.origin(h ^ 1)
    }

    /// The arc's start direction projected onto its great circle.
    pub fn arc_start(&self, k: usize) -> V3 {
        let a = &self.arcs[k];
        let v = self.verts[a.from];
        unit(sub(v, scale(a.pole, dot(v, a.pole)))).unwrap_or(v)
    }

    pub fn arc_point(&self, k: usize, t: f64) -> V3 {
        turn(self.arc_start(k), self.arcs[k].pole, t)
    }

    fn tangent(&self, h: usize) -> V3 {
        let a = &self.arcs[h / 2];
        if h.is_multiple_of(2) {
            cross(a.pole, self.verts[a.from])
        } else {
            scale(cross(a.pole, self.verts[a.to]), -1.0)
        }
    }

    pub fn new(a: &Body, b: &Body, ang: f64, tol: f64) -> MinkowskiResult<Overlay> {
        let bodies = [a, b];
        let mut verts: Vec<V3> = Vec::new();
        // A vertex is real when an arc ends there or two arcs cross there. The start of a whole
        // great circle (a capsule's cylinder) is not: no feature changes at its seam.
        let mut real: Vec<bool> = Vec::new();
        let mut find = |p: V3, is_real: bool| -> usize {
            if let Some(i) = verts.iter().position(|&v| dist(v, p) < ang) {
                real[i] |= is_real;
                return i;
            }
            verts.push(p);
            real.push(is_real);
            verts.len() - 1
        };
        let whole = |g: &super::input::GaussArc| g.sweep >= TAU;

        let mut ends: [Vec<(usize, usize)>; 2] = [Vec::new(), Vec::new()];
        for (bi, body) in bodies.iter().enumerate() {
            for g in &body.arcs {
                let f = find(g.start, !whole(g));
                let t = find(g.end(), !whole(g));
                if f == t && !whole(g) {
                    return Err(MinkowskiError::Construction(format!(
                        "{}: a Gauss arc is shorter than the angular tolerance",
                        body.name
                    )));
                }
                ends[bi].push((f, t));
            }
        }
        let on_arc = |g: &super::input::GaussArc, p: V3| {
            let t = angle_about(g.start, p, g.pole);
            t <= g.sweep + ang || t >= TAU - ang
        };
        for ga in &a.arcs {
            for gb in &b.arcs {
                let x = cross(ga.pole, gb.pole);
                if norm(x) < ang {
                    continue; // one great circle: overlaps split at the vertices below
                }
                let x = scale(x, 1.0 / norm(x));
                for c in [x, scale(x, -1.0)] {
                    if on_arc(ga, c) && on_arc(gb, c) {
                        find(c, true);
                    }
                }
            }
        }

        // Split every arc at the real vertices on it, and join the pieces both bodies share.
        let mut arcs: Vec<OverlayArc> = Vec::new();
        let mut mids: Vec<V3> = Vec::new();
        for (bi, body) in bodies.iter().enumerate() {
            for (gi, g) in body.arcs.iter().enumerate() {
                let (vf, vt) = ends[bi][gi];
                let mut stops: Vec<(f64, usize)> = Vec::new();
                if !whole(g) {
                    stops.push((0.0, vf));
                    stops.push((g.sweep, vt));
                }
                for (vi, &v) in verts.iter().enumerate() {
                    if !real[vi]
                        || (!whole(g) && (vi == vf || vi == vt))
                        || dot(v, g.pole).abs() > 2.0 * ang
                    {
                        continue;
                    }
                    let t = angle_about(g.start, v, g.pole);
                    if whole(g) {
                        stops.push((if t > TAU - 2.0 * ang { 0.0 } else { t }, vi));
                    } else if t > 2.0 * ang && t < g.sweep - 2.0 * ang {
                        stops.push((t, vi));
                    }
                }
                stops.sort_by(|p, q| p.0.total_cmp(&q.0));
                if whole(g) {
                    if stops.len() < 2 {
                        return Err(MinkowskiError::NotImplemented(format!(
                            "{}: a cylinder closed round its axis has a whole great circle of \
                             normals, and the other solid's Gauss arcs cross it {} times (at \
                             least two needed)",
                            body.name,
                            stops.len()
                        )));
                    }
                    stops.push((stops[0].0 + TAU, stops[0].1));
                }
                for w in stops.windows(2) {
                    let ((t0, v0), (t1, v1)) = (w[0], w[1]);
                    if v0 == v1 {
                        continue;
                    }
                    let mid = turn(g.start, g.pole, 0.5 * (t0 + t1));
                    let found = arcs.iter().zip(&mids).position(|(oa, &m)| {
                        ((oa.from == v0 && oa.to == v1) || (oa.from == v1 && oa.to == v0))
                            && dist(m, mid) < 1e-6
                    });
                    match found {
                        Some(k) => {
                            if arcs[k].src[bi].is_some() {
                                return Err(MinkowskiError::Construction(format!(
                                    "{}: two Gauss arcs overlap",
                                    body.name
                                )));
                            }
                            arcs[k].src[bi] = Some((gi, dot(arcs[k].pole, g.pole) > 0.0));
                        }
                        None => {
                            let mut src = [None, None];
                            src[bi] = Some((gi, true));
                            let pole = g.pole;
                            let vs = unit(sub(verts[v0], scale(pole, dot(verts[v0], pole))));
                            let ve = unit(sub(verts[v1], scale(pole, dot(verts[v1], pole))));
                            let (Some(vs), Some(ve)) = (vs, ve) else {
                                return Err(MinkowskiError::Construction(
                                    "a Gauss vertex is a pole of its own arc".into(),
                                ));
                            };
                            arcs.push(OverlayArc {
                                pole,
                                from: v0,
                                to: v1,
                                sweep: angle_about(vs, ve, pole),
                                src,
                            });
                            mids.push(mid);
                        }
                    }
                }
            }
        }

        // Drop the vertices no arc uses (seams of whole circles).
        let mut used = vec![usize::MAX; verts.len()];
        let mut kept: Vec<V3> = Vec::new();
        for a in &mut arcs {
            for v in [&mut a.from, &mut a.to] {
                if used[*v] == usize::MAX {
                    used[*v] = kept.len();
                    kept.push(verts[*v]);
                }
                *v = used[*v];
            }
        }
        let verts = kept;
        let nv = verts.len();
        let mut ov = Overlay {
            verts,
            arcs,
            out: vec![Vec::new(); nv],
            next: Vec::new(),
            face_of: Vec::new(),
            faces: Vec::new(),
            point: Vec::new(),
            radius: Vec::new(),
        };
        for (k, a) in ov.arcs.iter().enumerate() {
            ov.out[a.from].push(2 * k);
            ov.out[a.to].push(2 * k + 1);
        }
        let mut slot = vec![0usize; 2 * ov.arcs.len()];
        for v in 0..nv {
            let n = ov.verts[v];
            let e1 = any_ortho(n);
            let e2 = cross(n, e1);
            let mut keyed: Vec<(f64, usize)> = ov.out[v]
                .iter()
                .map(|&h| {
                    let t = ov.tangent(h);
                    (dot(t, e2).atan2(dot(t, e1)), h)
                })
                .collect();
            keyed.sort_by(|p, q| p.0.total_cmp(&q.0));
            for i in 0..keyed.len() {
                let j = (i + 1) % keyed.len();
                let gap = (keyed[j].0 - keyed[i].0).rem_euclid(TAU);
                if keyed.len() > 1 && gap < 1e-12 {
                    return Err(MinkowskiError::Construction(
                        "two Gauss arcs leave one vertex in one direction".into(),
                    ));
                }
            }
            ov.out[v] = keyed.into_iter().map(|p| p.1).collect();
            for (i, &h) in ov.out[v].iter().enumerate() {
                slot[h] = i;
            }
        }
        // The face to the left of `h` continues, at its end, along the outgoing half-edge just
        // clockwise of the way back.
        ov.next = (0..2 * ov.arcs.len())
            .map(|h| {
                let d = ov.dest(h);
                let k = ov.out[d].len();
                ov.out[d][(slot[h ^ 1] + k - 1) % k]
            })
            .collect();
        ov.face_of = vec![usize::MAX; 2 * ov.arcs.len()];
        for h0 in 0..2 * ov.arcs.len() {
            if ov.face_of[h0] != usize::MAX {
                continue;
            }
            let f = ov.faces.len();
            ov.faces.push(h0);
            let mut h = h0;
            loop {
                if ov.face_of[h] != usize::MAX {
                    return Err(MinkowskiError::Construction(
                        "the Gauss overlay is not a planar map".into(),
                    ));
                }
                ov.face_of[h] = f;
                h = ov.next[h];
                if h == h0 {
                    break;
                }
            }
        }
        let euler = nv as i64 - ov.arcs.len() as i64 + ov.faces.len() as i64;
        if euler != 2 {
            return Err(MinkowskiError::NotImplemented(format!(
                "the two Gauss maps do not form one connected network (V - E + F = {euler})"
            )));
        }

        let (pa, ra) = ov.labels(0, a, tol)?;
        let (pb, rb) = ov.labels(1, b, tol)?;
        ov.point = pa.iter().zip(&pb).map(|(&p, &q)| add(p, q)).collect();
        ov.radius = ra.iter().zip(&rb).map(|(&p, &q)| p + q).collect();
        for k in 0..ov.arcs.len() {
            let (l, r) = (ov.face_of[2 * k], ov.face_of[2 * k + 1]);
            let seg = sub(ov.point[l], ov.point[r]);
            let pole = ov.arcs[k].pole;
            if (ov.radius[l] - ov.radius[r]).abs() > tol
                || dot(seg, pole) <= tol
                || norm(cross(seg, pole)) > 10.0 * tol.max(ang * norm(seg))
            {
                return Err(MinkowskiError::Construction(
                    "the cores on the two sides of a Gauss arc do not differ by its segment".into(),
                ));
            }
        }
        Ok(ov)
    }

    /// The core point and radius of `body` on every overlay face. Faces not parted by an arc of
    /// `body` lie in one region of its Gauss map, and every arc round that region must name the
    /// same core point and radius: the end of its core segment on the region's side.
    fn labels(&self, bi: usize, body: &Body, tol: f64) -> MinkowskiResult<(Vec<V3>, Vec<f64>)> {
        let nf = self.faces.len();
        let mut parent: Vec<usize> = (0..nf).collect();
        fn root(p: &mut [usize], mut i: usize) -> usize {
            while p[i] != i {
                p[i] = p[p[i]];
                i = p[i];
            }
            i
        }
        for (k, a) in self.arcs.iter().enumerate() {
            if a.src[bi].is_none() {
                let (x, y) = (
                    root(&mut parent, self.face_of[2 * k]),
                    root(&mut parent, self.face_of[2 * k + 1]),
                );
                parent[x] = y;
            }
        }
        let mut core: Vec<Option<(V3, f64)>> = vec![None; nf];
        for (k, a) in self.arcs.iter().enumerate() {
            let Some((gi, same)) = a.src[bi] else {
                continue;
            };
            let g = &body.arcs[gi];
            let (left, right) = if same { (g.hi, g.lo) } else { (g.lo, g.hi) };
            for (h, p) in [(2 * k, left), (2 * k + 1, right)] {
                let f = root(&mut parent, self.face_of[h]);
                match core[f] {
                    None => core[f] = Some((p, g.radius)),
                    Some((p0, r0)) => {
                        if dist(p, p0) > tol || (g.radius - r0).abs() > tol {
                            return Err(MinkowskiError::InconsistentCores(format!(
                                "{}: the features round one corner name the core point \
                                 ({:.6}, {:.6}, {:.6}) with radius {} and ({:.6}, {:.6}, {:.6}) \
                                 with radius {}; round radii differ at one vertex, so it has no \
                                 single core point",
                                body.name, p0[0], p0[1], p0[2], r0, p[0], p[1], p[2], g.radius
                            )));
                        }
                    }
                }
            }
        }
        let mut pts = Vec::with_capacity(nf);
        let mut rad = Vec::with_capacity(nf);
        for f in 0..nf {
            let r = root(&mut parent, f);
            let (p, rr) = match (core[r], body.ball) {
                (Some(c), _) => c,
                (None, Some(c)) => c,
                (None, None) => {
                    return Err(MinkowskiError::Construction(format!(
                        "{}: a region of its Gauss map has no core",
                        body.name
                    )))
                }
            };
            pts.push(p);
            rad.push(rr);
        }
        Ok((pts, rad))
    }
}

//! Characteristic curves: where a face's outward normal is square to the motion's velocity.
//!
//! On face `F` with surface `S(u, v)` the contact function is `g(u, v) = n(u, v) · V(S(u, v))`,
//! `n = ±(Sᵤ × Sᵥ)` outward and `V` the motion's velocity field (the same at every instant for a
//! slide, a turn or a screw, so `g` does not depend on time). Its zero set splits the face into the
//! part that leads the motion (`g > 0`) and the part that trails it (`g < 0`).
//!
//! The zero set is found by marching squares over the face's parameter rectangle, every crossing of
//! a grid line solved to machine precision, the polylines chained (across periodic seams too) and
//! clipped to the face with each end moved onto the exact root of `g` along the boundary edge it
//! crosses. Any point of the curve can then be evaluated to machine precision: interpolate between
//! two polyline vertices and solve `g = 0` along the chord's normal ([`ContactCurve::eval`]).

use crate::motion::Frame;
use crate::tool::{uv_on, FaceGeom, Tool};
use crate::v3::*;
use occt_topo::brep::tool as bt;
use occt_topo::Edge;

/// `g = n̂ · V` (unit normal), its gradient, and the normal's length at `(u, v)`.
#[inline]
pub(crate) fn contact_g(f: &FaceGeom, fr: &Frame, u: f64, v: f64) -> (f64, V2, f64) {
    let d = f.d2(u, v);
    let s = f.sign();
    let n = mul(cross(d.su, d.sv), s);
    let nu = mul(add(cross(d.suu, d.sv), cross(d.su, d.suv)), s);
    let nv = mul(add(cross(d.suv, d.sv), cross(d.su, d.svv)), s);
    let vel = fr.velocity(d.p);
    let nn = norm(n);
    // `g = n̂ · V`, with the unit normal: the raw `n · V` also vanishes wherever the
    // parameterization degenerates (a cone's apex, a sphere's pole), a false root that would
    // pull every contact curve into the singular point.
    let g = dot(n, vel) / nn;
    let dnn = [dot(n, nu) / nn, dot(n, nv) / nn];
    let gu = (dot(nu, vel) + dot(n, fr.dvelocity(d.su)) - g * dnn[0]) / nn;
    let gv = (dot(nv, vel) + dot(n, fr.dvelocity(d.sv)) - g * dnn[1]) / nn;
    (g, [gu, gv], nn)
}

/// `n̂ · V` alone (the sign of lead or trail, scaled to be comparable across the face).
#[inline]
pub(crate) fn contact_gn(f: &FaceGeom, fr: &Frame, u: f64, v: f64) -> f64 {
    let (p, su, sv) = f.d1(u, v);
    let n = mul(cross(su, sv), f.sign());
    let nn = norm(n);
    if nn.is_nan() || nn <= 0.0 || !p[0].is_finite() {
        return f64::NAN;
    }
    dot(n, fr.velocity(p)) / nn
}

/// Solve `g(uv0 + λ m) = 0` for small `λ` (Newton, safeguarded by a bracket search).
pub(crate) fn solve_along(f: &FaceGeom, fr: &Frame, uv0: V2, m: V2, reach: f64) -> Option<V2> {
    let at = |l: f64| [uv0[0] + l * m[0], uv0[1] + l * m[1]];
    let mut l = 0.0;
    for _ in 0..40 {
        let p = at(l);
        let (g, dg, _) = contact_g(f, fr, p[0], p[1]);
        if !g.is_finite() {
            break;
        }
        let gm = dot2(dg, m);
        if gm.abs() < 1e-300 {
            break;
        }
        let step = g / gm;
        l -= step;
        if l.abs() > reach {
            break;
        }
        if step.abs() <= 1e-15 * (1.0 + l.abs()) {
            return Some(at(l));
        }
    }
    // Bracket and bisect.
    let gl = |l: f64| {
        let p = at(l);
        contact_gn(f, fr, p[0], p[1])
    };
    let g0 = gl(0.0);
    if !g0.is_finite() {
        return None;
    }
    let mut h = reach / 64.0;
    while h <= reach * 1.0001 {
        for &sg in &[1.0, -1.0] {
            let g1 = gl(sg * h);
            if g1.is_finite() && (g1 > 0.0) != (g0 > 0.0) {
                let (mut a, mut b) = (0.0, sg * h);
                let mut ga = g0;
                for _ in 0..80 {
                    let c = 0.5 * (a + b);
                    let gc = gl(c);
                    if !gc.is_finite() {
                        break;
                    }
                    if (gc > 0.0) == (ga > 0.0) {
                        a = c;
                        ga = gc;
                    } else {
                        b = c;
                    }
                }
                return Some(at(0.5 * (a + b)));
            }
        }
        h *= 2.0;
    }
    None
}

/// Where a contact curve ends on the face's boundary: an exact root of `g` along an edge.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Root {
    pub edge: usize,
    pub t: f64,
    pub uv: V2,
    pub p: V3,
}

/// One characteristic curve on one face.
#[derive(Clone, Debug)]
pub(crate) struct ContactCurve {
    pub face: usize,
    /// Vertices, each on `g = 0` to machine precision; parameters unwrapped across seams.
    pub uv: Vec<V2>,
    pub closed: bool,
    /// For a closed curve: the vertex after the last is the first plus `wrap` (whole periods).
    pub wrap: V2,
    /// The boundary roots the curve starts and ends on (open curves).
    pub ends: [Option<Root>; 2],
    /// The frame the curve is a characteristic curve of, when it is not the one it is evaluated
    /// with: a face that slides within itself at an end instant, whose curve there is the limit
    /// of its curves from inside, the characteristic curve of the twist's rate.
    pub own: Option<Frame>,
}

impl ContactCurve {
    /// Number of parameter units: the curve is parameterized by `[0, n]` over its vertices.
    pub fn span(&self) -> f64 {
        if self.closed {
            self.uv.len() as f64
        } else {
            (self.uv.len() - 1) as f64
        }
    }

    /// Vertex `i`, continuing past the end of a closed curve.
    pub fn vertex(&self, i: usize) -> V2 {
        let n = self.uv.len();
        if self.closed && i >= n {
            add2(self.uv[i % n], mul2(self.wrap, (i / n) as f64))
        } else {
            self.uv[i.min(n - 1)]
        }
    }

    /// The exact point of the curve at parameter `s` in `[0, span]`.
    pub fn eval(&self, f: &FaceGeom, fr: &Frame, s: f64) -> V2 {
        let n = self.span() as usize;
        let s = s.clamp(0.0, n as f64);
        let i = (s.floor() as usize).min(n - 1);
        let w = s - i as f64;
        let a = self.vertex(i);
        let b = self.vertex(i + 1);
        if w <= 0.0 {
            return a;
        }
        if w >= 1.0 {
            return b;
        }
        let c = sub2(b, a);
        let len = norm2(c);
        let m = [-c[1] / len, c[0] / len];
        let p0 = lerp2(a, b, w);
        solve_along(f, self.own.as_ref().unwrap_or(fr), p0, m, 0.5 * len).unwrap_or(p0)
    }

    /// The parameter of the curve's point `uv`, near the parameter `hint`: the inverse of
    /// [`ContactCurve::eval`], which moves off the chord only across it, so the point's foot on
    /// the chord is its parameter within the span. The span whose chord is nearest wins (of
    /// those equally near, the one nearest `hint`).
    pub fn param_of(&self, uv: V2, hint: f64) -> f64 {
        let n = self.span() as usize;
        let mut best = (f64::INFINITY, f64::INFINITY, hint);
        for i in 0..n {
            let a = self.vertex(i);
            let c = sub2(self.vertex(i + 1), a);
            let cc = dot2(c, c);
            if cc.is_nan() || cc <= 0.0 {
                continue;
            }
            let w = dot2(sub2(uv, a), c) / cc;
            let wc = w.clamp(0.0, 1.0);
            // off the span, by how far along the chord it is out
            let d = dist2(uv, add2(a, mul2(c, wc))) + (w - wc).abs() * cc.sqrt();
            let far = (i as f64 + wc - hint).abs();
            if d < best.0 || (d == best.0 && far < best.1) {
                best = (d, far, i as f64 + wc);
            }
        }
        best.2
    }
}

fn bisect_line(f: &FaceGeom, fr: &Frame, a: V2, b: V2, ga: f64) -> V2 {
    let (mut lo, mut hi) = (0.0f64, 1.0f64);
    let mut glo = ga;
    for _ in 0..70 {
        let m = 0.5 * (lo + hi);
        let p = lerp2(a, b, m);
        let g = contact_gn(f, fr, p[0], p[1]);
        if !g.is_finite() {
            break;
        }
        if (g > 0.0) == (glo > 0.0) {
            lo = m;
            glo = g;
        } else {
            hi = m;
        }
        if hi - lo < 1e-16 {
            break;
        }
    }
    let p = lerp2(a, b, 0.5 * (lo + hi));
    // Polish with Newton along the grid line.
    let d = sub2(b, a);
    let len = norm2(d);
    if len > 0.0 {
        if let Some(q) = solve_along(f, fr, p, [d[0] / len, d[1] / len], 1e-6 * len) {
            if dist2(q, p) <= 1e-6 * len {
                return q;
            }
        }
    }
    p
}

/// Whether edge `ei` lies in the contact set of every face beside it (`g ≡ 0` along it): a
/// smooth edge where the motion runs exactly along the surface, such as the seam of a cylinder
/// or the split line of a torus lying on its silhouette. Such an edge is a characteristic curve
/// itself, so it is a candidate for the shadow's boundary (exactly, through its own curve), and
/// the contact curves traced on the faces beside it are cut where they run along it.
pub(crate) fn contact_edge(tool: &Tool, fr: &Frame, ei: usize) -> bool {
    let e = &tool.edges[ei];
    if e.degenerate || e.sides.is_empty() {
        return false;
    }
    // beside faces that all slide within themselves (a drill's body along its slide) the edge
    // runs along the motion, and its shadow is that of the faces' other edges
    if e.sides.iter().all(|(fi, _)| inert(tool, fr, *fi)) {
        return false;
    }
    e.sides.iter().all(|(fi, pc)| {
        let f = &tool.faces[*fi];
        (0..=8).all(|k| {
            let t = e.t0 + (e.t1 - e.t0) * (0.03 + 0.94 * k as f64 / 8.0);
            let uv = uv_on(pc, t);
            let g = contact_gn(f, fr, uv[0], uv[1]);
            let vel = norm(fr.velocity(e.point(t)));
            g.is_finite() && g.abs() <= 1e-10 * vel.max(1e-300 + 1e-12 * tool.scale)
        })
    })
}

/// Whether `g ≡ 0` along edge `ei` on face `fi` (one side of the edge), the face itself not
/// sliding within itself: the face's characteristic set runs along the edge, whatever the face on
/// its other side does (a half torus cut along a meridian whose plane holds the motion's axis,
/// against the flat cut that leads or trails whole). Taken as [`contact_edge`] takes it.
pub(crate) fn contact_side(tool: &Tool, fr: &Frame, ei: usize, fi: usize) -> bool {
    let e = &tool.edges[ei];
    if e.degenerate || inert(tool, fr, fi) {
        return false;
    }
    let f = &tool.faces[fi];
    e.sides.iter().filter(|(sf, _)| *sf == fi).any(|(_, pc)| {
        (0..=8).all(|k| {
            let t = e.t0 + (e.t1 - e.t0) * (0.03 + 0.94 * k as f64 / 8.0);
            let uv = uv_on(pc, t);
            let g = contact_gn(f, fr, uv[0], uv[1]);
            let vel = norm(fr.velocity(e.point(t)));
            g.is_finite() && g.abs() <= 1e-10 * vel.max(1e-300 + 1e-12 * tool.scale)
        })
    })
}

/// The distance from point `p` to edge `e`: golden-section refinement around every one of 64
/// samples that is nearer than its neighbours, so exact to rounding for a point near the edge.
/// Every local minimum is refined, not only the nearest sample: on a closed edge the two end
/// samples are one point, and the nearest of them by rounding can lie on the far side of the
/// closure from `p`.
pub(crate) fn dist_to_edge(e: &crate::tool::EdgeGeom, p: V3) -> f64 {
    let m = 64;
    let tt = |i: usize| e.t0 + (e.t1 - e.t0) * i as f64 / m as f64;
    let d = |t: f64| norm(sub(e.point(t), p));
    let ds: Vec<f64> = (0..=m).map(|i| d(tt(i))).collect();
    let g = 0.5 * (5f64.sqrt() - 1.0);
    let mut best = ds.iter().copied().fold(f64::INFINITY, f64::min);
    for bi in 0..=m {
        let left = bi == 0 || ds[bi] <= ds[bi - 1];
        let right = bi == m || ds[bi] <= ds[bi + 1];
        if !(left && right) {
            continue;
        }
        let (mut a, mut b) = (tt(bi.saturating_sub(1)), tt((bi + 1).min(m)));
        let mut c = b - g * (b - a);
        let mut dd = a + g * (b - a);
        let (mut fc, mut fd) = (d(c), d(dd));
        for _ in 0..90 {
            if fc < fd {
                b = dd;
                dd = c;
                fd = fc;
                c = b - g * (b - a);
                fc = d(c);
            } else {
                a = c;
                c = dd;
                fc = fd;
                dd = a + g * (b - a);
                fd = d(dd);
            }
        }
        best = best.min(fc).min(fd);
    }
    best
}

/// Exact roots of `g_F` along every edge of face `fi`. On a contact edge, where `g ≡ 0`, a
/// characteristic curve leaves the edge where `g`'s derivative across the edge changes sign
/// (`g ≈ δ · ∂g/∂ν` at distance `δ` inside), so those are its roots.
pub(crate) fn boundary_roots(tool: &Tool, fr: &Frame, fi: usize) -> Vec<Root> {
    let f = &tool.faces[fi];
    let mut roots = Vec::new();
    if inert(tool, fr, fi) {
        return roots;
    }
    for (ei, e) in tool.edges.iter().enumerate() {
        if e.degenerate {
            continue;
        }
        for (sf, pc) in &e.sides {
            if *sf != fi {
                continue;
            }
            let m = 256;
            let on_contact = contact_side(tool, fr, ei, fi);
            let gt = |t: f64| {
                let uv = uv_on(pc, t);
                if on_contact {
                    let h = 1e-6 * (e.t1 - e.t0).abs();
                    let (ta, tb) = ((t - h).max(e.t0.min(e.t1)), (t + h).min(e.t0.max(e.t1)));
                    let tan = sub2(uv_on(pc, tb), uv_on(pc, ta));
                    let (_, dg, _) = contact_g(f, fr, uv[0], uv[1]);
                    cross2(tan, dg)
                } else {
                    contact_gn(f, fr, uv[0], uv[1])
                }
            };
            let mut tp = e.t0;
            let mut gp = gt(tp);
            for k in 1..=m {
                let t = e.t0 + (e.t1 - e.t0) * k as f64 / m as f64;
                let g = gt(t);
                if gp.is_finite() && g.is_finite() && (gp > 0.0) != (g > 0.0) {
                    let (mut a, mut b) = (tp, t);
                    let mut ga = gp;
                    for _ in 0..80 {
                        let c = 0.5 * (a + b);
                        let gc = gt(c);
                        if !gc.is_finite() {
                            break;
                        }
                        if (gc > 0.0) == (ga > 0.0) && gc != 0.0 {
                            a = c;
                            ga = gc;
                        } else {
                            b = c;
                        }
                    }
                    let tr = 0.5 * (a + b);
                    let uv = uv_on(pc, tr);
                    let p = e.point(tr);
                    if !roots
                        .iter()
                        .any(|r: &Root| r.edge == ei && norm(sub(r.p, p)) < 1e-9 * tool.scale)
                    {
                        roots.push(Root {
                            edge: ei,
                            t: tr,
                            uv,
                            p,
                        });
                    }
                }
                tp = t;
                gp = g;
            }
        }
    }
    roots
}

/// Whether the motion slides face `fi` within itself (`g ≡ 0`: a plane along a slide, a surface of
/// revolution about a turn's axis…): it has no characteristic curve and sweeps nothing new.
/// Taken where `|n̂·V̂|` is at most [`crate::envelope::INERT_COS`] at every sample: such a face
/// moves off itself by at most that fraction of the distance the motion carries it (1e-10 of
/// the slide), far below any tolerance; any more and it leads or trails, and its sliver is built.
pub(crate) fn inert(tool: &Tool, fr: &Frame, fi: usize) -> bool {
    let f = &tool.faces[fi];
    let [u0, u1, v0, v1] = f.ub;
    let n = 12;
    for i in 0..=n {
        for j in 0..=n {
            let u = u0 + (u1 - u0) * (0.02 + 0.96 * i as f64 / n as f64);
            let v = v0 + (v1 - v0) * (0.02 + 0.96 * j as f64 / n as f64);
            let (p, _, _) = f.d1(u, v);
            let g = contact_gn(f, fr, u, v);
            let vel = norm(fr.velocity(p)).max(1e-300);
            if g.is_finite() && g.abs() > crate::envelope::INERT_COS * vel {
                return false;
            }
        }
    }
    true
}

/// All characteristic curves of face `fi`, clipped to the face.
pub(crate) fn trace_face(tool: &Tool, fr: &Frame, fi: usize, roots: &[Root]) -> Vec<ContactCurve> {
    let f = &tool.faces[fi];
    if inert(tool, fr, fi) {
        return Vec::new();
    }
    let [u0, u1, v0, v1] = f.ub;
    let nu = 96usize;
    let nv = 96usize;
    // Grid lines at irrational offsets, so that symmetric curves (a meridian, a generator square
    // to the motion) never run along one: a whole-period direction is shifted as a whole, a bounded
    // one keeps its ends (pulled in by a hair, where a parameterization may be singular).
    const SHIFT: f64 = 0.271_828_182_845_904_5;
    let uwhole = f.uper.is_some_and(|p| (u1 - u0 - p).abs() < 1e-9);
    let vwhole = f.vper.is_some_and(|p| (v1 - v0 - p).abs() < 1e-9);
    let grid = |a: f64, b: f64, n: usize, whole: bool, i: usize| -> f64 {
        if whole {
            a + (b - a) * (i as f64 + SHIFT) / n as f64
        } else if i == 0 {
            a + 1e-9 * (b - a)
        } else if i == n {
            b - 1e-9 * (b - a)
        } else {
            a + (b - a) * (i as f64 + SHIFT) / n as f64
        }
    };
    let gu = |i: usize| grid(u0, u1, nu, uwhole, i);
    let gv = |j: usize| grid(v0, v1, nv, vwhole, j);
    let mut val = vec![0.0f64; (nu + 1) * (nv + 1)];
    let mut any_pos = false;
    let mut any_neg = false;
    for i in 0..=nu {
        for j in 0..=nv {
            let mut g = contact_gn(f, fr, gu(i), gv(j));
            if g == 0.0 {
                g = 1e-300;
            }
            if g > 0.0 {
                any_pos = true;
            } else if g < 0.0 {
                any_neg = true;
            }
            val[i * (nv + 1) + j] = g;
        }
    }
    if !(any_pos && any_neg) {
        return Vec::new();
    }
    let at = |i: usize, j: usize| val[i * (nv + 1) + j];
    // Crossings on grid edges: key (i, j, dir) -> node id.
    let mut nodes: Vec<V2> = Vec::new();
    let mut hnode = vec![usize::MAX; nu * (nv + 1)]; // edge (i,j)-(i+1,j)
    let mut vnode = vec![usize::MAX; (nu + 1) * nv]; // edge (i,j)-(i,j+1)
    for i in 0..nu {
        for j in 0..=nv {
            let (a, b) = (at(i, j), at(i + 1, j));
            if a.is_finite() && b.is_finite() && (a > 0.0) != (b > 0.0) {
                hnode[i * (nv + 1) + j] = nodes.len();
                nodes.push(bisect_line(f, fr, [gu(i), gv(j)], [gu(i + 1), gv(j)], a));
            }
        }
    }
    for i in 0..=nu {
        for j in 0..nv {
            let (a, b) = (at(i, j), at(i, j + 1));
            if a.is_finite() && b.is_finite() && (a > 0.0) != (b > 0.0) {
                vnode[i * nv + j] = nodes.len();
                nodes.push(bisect_line(f, fr, [gu(i), gv(j)], [gu(i), gv(j + 1)], a));
            }
        }
    }
    // Segments per cell.
    let mut adj: Vec<Vec<usize>> = vec![Vec::new(); nodes.len()];
    let link = |a: usize, b: usize, adj: &mut Vec<Vec<usize>>| {
        if a != usize::MAX && b != usize::MAX && a != b {
            adj[a].push(b);
            adj[b].push(a);
        }
    };
    let mut saddles: Vec<V2> = Vec::new();
    for i in 0..nu {
        for j in 0..nv {
            let bottom = hnode[i * (nv + 1) + j];
            let top = hnode[i * (nv + 1) + j + 1];
            let left = vnode[i * nv + j];
            let right = vnode[(i + 1) * nv + j];
            let ids: Vec<usize> = [bottom, right, top, left]
                .into_iter()
                .filter(|&x| x != usize::MAX)
                .collect();
            match ids.len() {
                2 => link(ids[0], ids[1], &mut adj),
                4 => {
                    // Two branches crossing at a saddle of `g` on the zero level (a torus slid
                    // square to its axis: the meridians and the top and bottom circles all touch
                    // the motion): the branches meet at the saddle, which becomes a node of the
                    // curve network, so that every curve is a smooth branch ending there.
                    let box_ = [gu(i), gu(i + 1), gv(j), gv(j + 1)];
                    if let Some(q) = zero_saddle(f, fr, box_) {
                        saddles.push(q);
                        let k = nodes.len();
                        nodes.push(q);
                        adj.push(Vec::new());
                        for &x in &ids {
                            link(x, k, &mut adj);
                        }
                        continue;
                    }
                    let c = contact_gn(f, fr, 0.5 * (gu(i) + gu(i + 1)), 0.5 * (gv(j) + gv(j + 1)));
                    // Corner (i,j) sign decides which pairs separate it.
                    let s00 = at(i, j) > 0.0;
                    if (c > 0.0) == s00 {
                        link(bottom, right, &mut adj);
                        link(top, left, &mut adj);
                    } else {
                        link(bottom, left, &mut adj);
                        link(top, right, &mut adj);
                    }
                }
                _ => {}
            }
        }
    }
    // Chain: first the branches out of every saddle node (degree 4), each ending at the next node
    // that is not an ordinary one, then everything else.
    let mut used = vec![false; nodes.len()];
    let mut polys: Vec<(Vec<V2>, bool, V2)> = Vec::new();
    let mut walked = std::collections::HashSet::new();
    for start in 0..nodes.len() {
        if adj[start].len() <= 2 {
            continue;
        }
        used[start] = true;
        for &first in &adj[start] {
            if walked.contains(&(start, first)) {
                continue;
            }
            let mut chain = vec![start, first];
            let (mut prev, mut cur) = (start, first);
            while adj[cur].len() == 2 && !used[cur] {
                used[cur] = true;
                let next = if adj[cur][0] == prev {
                    adj[cur][1]
                } else {
                    adj[cur][0]
                };
                chain.push(next);
                prev = cur;
                cur = next;
            }
            walked.insert((cur, prev));
            walked.insert((start, first));
            let pts: Vec<V2> = chain.iter().map(|&k| nodes[k]).collect();
            polys.push((pts, false, [0.0, 0.0]));
        }
    }
    for start in 0..nodes.len() {
        if used[start] || adj[start].is_empty() {
            continue;
        }
        // Walk to one end first if open.
        let mut s = start;
        let mut prev = usize::MAX;
        loop {
            let next = adj[s].iter().copied().find(|&x| x != prev);
            match next {
                Some(n) if adj[s].len() == 2 && n != start => {
                    prev = s;
                    s = n;
                }
                _ => break,
            }
            if s == start {
                break;
            }
        }
        let mut chain = vec![s];
        used[s] = true;
        let mut prev = usize::MAX;
        let mut cur = s;
        let mut closed = false;
        loop {
            let next = adj[cur]
                .iter()
                .copied()
                .find(|&x| x != prev && (!used[x] || (x == s && chain.len() > 2)));
            match next {
                Some(n) if n == s => {
                    closed = true;
                    break;
                }
                Some(n) => {
                    used[n] = true;
                    chain.push(n);
                    prev = cur;
                    cur = n;
                }
                None => break,
            }
        }
        let pts: Vec<V2> = chain.iter().map(|&k| nodes[k]).collect();
        if pts.len() >= 2 {
            polys.push((pts, closed, [0.0, 0.0]));
        }
    }
    // Join open polylines across periodic seams (ends that are the same point in space).
    join_across_seams(f, tool.scale, &saddles, &mut polys);
    // Refine: insert exact midpoints where the polyline turns.
    let mut out = Vec::new();
    for (pts, closed, wrap) in polys {
        let pts = refine(f, fr, pts, closed, wrap);
        clip(
            tool, fr, f, fi, pts, closed, wrap, roots, &saddles, &mut out,
        );
    }
    out
}

/// A saddle of `g` on its zero level inside the parameter box `[u0, u1, v0, v1]`: Newton on
/// `∇g = 0` (Hessian by central differences of the exact gradient) from the box's centre,
/// accepted where it stays in the box and `g` there is zero to rounding. Only then do two zero
/// branches cross; a saddle just off the level leaves two separate curves, which marching
/// squares pairs correctly by the centre value.
fn zero_saddle(f: &FaceGeom, fr: &Frame, b: [f64; 4]) -> Option<V2> {
    let (wu, wv) = (b[1] - b[0], b[3] - b[2]);
    let mut q = [0.5 * (b[0] + b[1]), 0.5 * (b[2] + b[3])];
    let (hu, hv) = (1e-6 * wu, 1e-6 * wv);
    for _ in 0..40 {
        let (_, g0, _) = contact_g(f, fr, q[0], q[1]);
        let (_, gpu, _) = contact_g(f, fr, q[0] + hu, q[1]);
        let (_, gmu, _) = contact_g(f, fr, q[0] - hu, q[1]);
        let (_, gpv, _) = contact_g(f, fr, q[0], q[1] + hv);
        let (_, gmv, _) = contact_g(f, fr, q[0], q[1] - hv);
        let huu = (gpu[0] - gmu[0]) / (2.0 * hu);
        let hvv = (gpv[1] - gmv[1]) / (2.0 * hv);
        let huv = 0.5 * ((gpu[1] - gmu[1]) / (2.0 * hu) + (gpv[0] - gmv[0]) / (2.0 * hv));
        let det = huu * hvv - huv * huv;
        // a saddle has a Hessian of negative determinant
        if det.is_nan() || det >= 0.0 {
            return None;
        }
        let du = -(hvv * g0[0] - huv * g0[1]) / det;
        let dv = -(huu * g0[1] - huv * g0[0]) / det;
        q = [q[0] + du, q[1] + dv];
        if q[0] < b[0] - 0.5 * wu
            || q[0] > b[1] + 0.5 * wu
            || q[1] < b[2] - 0.5 * wv
            || q[1] > b[3] + 0.5 * wv
        {
            return None;
        }
        if du.abs() <= 1e-15 * (1.0 + q[0].abs()) && dv.abs() <= 1e-15 * (1.0 + q[1].abs()) {
            break;
        }
    }
    if q[0] < b[0] || q[0] > b[1] || q[1] < b[2] || q[1] > b[3] {
        return None;
    }
    let (g, dg, _) = contact_g(f, fr, q[0], q[1]);
    let (p, su, sv) = f.d1(q[0], q[1]);
    let vel = norm(fr.velocity(p));
    // the gradient's own scale: |∇g| per unit of parameter, against g's size over the box
    let gscale = vel.max(1e-300);
    let gradn = norm2([dg[0] * wu, dg[1] * wv]);
    let _ = (su, sv);
    if g.abs() <= 1e-13 * gscale && gradn <= 1e-8 * gscale {
        Some(q)
    } else {
        None
    }
}

fn join_across_seams(f: &FaceGeom, scale: f64, stops: &[V2], polys: &mut Vec<(Vec<V2>, bool, V2)>) {
    let tol = 1e-8 * scale;
    // branches meeting at a saddle node stay apart
    let is_stop = |a: V2| {
        stops
            .iter()
            .any(|&q| dist2(unwrap_near(f, q, a), a) < 1e-12)
    };
    let shift = |a: V2, b: V2| -> Option<V2> {
        // offset that maps b onto a, if b is a's image across a period
        let pa = f.point(a[0], a[1]);
        let pb = f.point(b[0], b[1]);
        if norm(sub(pa, pb)) > tol {
            return None;
        }
        let mut d = [0.0, 0.0];
        if let Some(p) = f.uper {
            d[0] = ((a[0] - b[0]) / p).round() * p;
        }
        if let Some(p) = f.vper {
            d[1] = ((a[1] - b[1]) / p).round() * p;
        }
        // only a true seam crossing: the same parameters a whole period on (not two curves
        // meeting at a pole, where the parameters differ)
        if dist2(add2(b, d), a) > 1e-7 * (1.0 + norm2(a)) {
            return None;
        }
        Some(d)
    };
    let mut changed = true;
    while changed {
        changed = false;
        'outer: for i in 0..polys.len() {
            if polys[i].1 {
                continue;
            }
            // close on itself?
            {
                let pts = &polys[i].0;
                let (a, b) = (pts[0], *pts.last().unwrap());
                if pts.len() > 2 && dist2(a, b) > 1e-12 && !is_stop(a) {
                    if let Some(d) = shift(b, a) {
                        if d != [0.0, 0.0] {
                            // the last vertex is the first one a period on: drop it, keep the wrap
                            polys[i].0.pop();
                            polys[i].1 = true;
                            polys[i].2 = d;
                            changed = true;
                            break 'outer;
                        }
                    }
                }
            }
            // either end of `i` may be the one on the seam: run `i` both ways
            for (j, rev_i) in (0..polys.len()).flat_map(|j| [(j, false), (j, true)]) {
                if i == j || polys[j].1 {
                    continue;
                }
                if rev_i {
                    polys[i].0.reverse();
                }
                let end_i = *polys[i].0.last().unwrap();
                if is_stop(end_i) {
                    if rev_i {
                        polys[i].0.reverse();
                    }
                    continue;
                }
                for rev in [false, true] {
                    let pj = if rev {
                        let mut v = polys[j].0.clone();
                        v.reverse();
                        v
                    } else {
                        polys[j].0.clone()
                    };
                    if let Some(d) = shift(end_i, pj[0]) {
                        let mut joined = polys[i].0.clone();
                        let same = dist2(add2(pj[0], d), end_i) < 1e-12;
                        for (k, q) in pj.iter().enumerate() {
                            if k == 0 && same {
                                continue;
                            }
                            joined.push(add2(*q, d));
                        }
                        polys[i].0 = joined;
                        polys.remove(j);
                        changed = true;
                        break 'outer;
                    }
                }
                if rev_i {
                    polys[i].0.reverse();
                }
            }
        }
    }
}

fn refine(f: &FaceGeom, fr: &Frame, pts: Vec<V2>, closed: bool, wrap: V2) -> Vec<V2> {
    let mut pts = pts;
    for _ in 0..5 {
        let n = pts.len();
        let m = if closed { n } else { n - 1 };
        let at = |k: isize| -> Option<V2> {
            if k >= 0 && (k as usize) < n {
                Some(pts[k as usize])
            } else if closed {
                let kk = k.rem_euclid(n as isize) as usize;
                let w = k.div_euclid(n as isize) as f64;
                Some(add2(pts[kk], mul2(wrap, w)))
            } else {
                None
            }
        };
        let ang = |x: V2, y: V2| {
            let d = (norm2(x) * norm2(y)).max(1e-300);
            if dot2(x, y) < 0.0 {
                1.0
            } else {
                (cross2(x, y) / d).abs().min(1.0).asin()
            }
        };
        let mut out = Vec::with_capacity(n * 2);
        let mut inserted = false;
        for i in 0..m {
            let k = i as isize;
            let (p0, p1) = (at(k).unwrap(), at(k + 1).unwrap());
            out.push(p0);
            let b = sub2(p1, p0);
            let mut turn = 0.0f64;
            if let Some(pm) = at(k - 1) {
                turn = turn.max(ang(sub2(p0, pm), b));
            }
            if let Some(p2) = at(k + 2) {
                turn = turn.max(ang(b, sub2(p2, p1)));
            }
            if turn > 0.05 {
                let len = norm2(b);
                if len > 1e-12 {
                    let mdir = [-b[1] / len, b[0] / len];
                    if let Some(q) = solve_along(f, fr, lerp2(p0, p1, 0.5), mdir, 0.5 * len) {
                        out.push(q);
                        inserted = true;
                    }
                }
            }
        }
        if !closed {
            out.push(pts[n - 1]);
        }
        pts = out;
        if !inserted {
            break;
        }
    }
    pts
}

#[allow(clippy::too_many_arguments)]
fn clip(
    tool: &Tool,
    fr: &Frame,
    f: &FaceGeom,
    fi: usize,
    pts: Vec<V2>,
    closed: bool,
    wrap: V2,
    roots: &[Root],
    saddles: &[V2],
    out: &mut Vec<ContactCurve>,
) {
    // Points on a contact edge of the face are that edge's, which is a candidate in its own
    // right: the curve is cut there.
    let on_edges: Vec<usize> = (0..tool.edges.len())
        .filter(|&ei| {
            tool.edges[ei].sides.iter().any(|(sf, _)| *sf == fi) && contact_side(tool, fr, ei, fi)
        })
        .collect();
    let on_tol = 1e-9 * tool.scale;
    let inside: Vec<bool> = pts
        .iter()
        .map(|p| {
            f.inside(p[0], p[1]) && {
                let q = f.point(p[0], p[1]);
                // near the edge's ends the point may belong to whatever meets the edge there
                // (a pole, a sharp edge), so only the edge's inside counts
                !on_edges.iter().any(|&ei| {
                    let e = &tool.edges[ei];
                    dist_to_edge(e, q) <= on_tol
                        && norm(sub(e.point(e.t0), q)) > 1e3 * on_tol
                        && norm(sub(e.point(e.t1), q)) > 1e3 * on_tol
                })
            }
        })
        .collect();
    if closed && inside.iter().all(|&b| b) {
        out.push(ContactCurve {
            face: fi,
            uv: pts,
            closed: true,
            wrap,
            ends: [None, None],
            own: None,
        });
        return;
    }
    let n = pts.len();
    // Open a closed polyline at an outside vertex.
    let (pts, inside) = if closed {
        let k = inside.iter().position(|&b| !b).unwrap_or(0);
        let mut p2 = Vec::with_capacity(n + 1);
        let mut i2 = Vec::with_capacity(n + 1);
        for t in 0..=n {
            let idx = (k + t) % n;
            let w = ((k + t) / n) as f64;
            p2.push(add2(pts[idx], mul2(wrap, w)));
            i2.push(inside[idx]);
        }
        (p2, i2)
    } else {
        (pts, inside)
    };
    let n = pts.len();
    let nearest_root = |a: V2, b: V2| -> Option<Root> {
        let pa = f.point(a[0], a[1]);
        let pb = f.point(b[0], b[1]);
        let seg = sub(pb, pa);
        let l2 = dot(seg, seg).max(1e-300);
        let mut best: Option<(f64, Root)> = None;
        for r in roots {
            let t = (dot(sub(r.p, pa), seg) / l2).clamp(0.0, 1.0);
            let d = norm(sub(r.p, add(pa, mul(seg, t))));
            if best.as_ref().is_none_or(|(bd, _)| d < *bd) {
                best = Some((d, *r));
            }
        }
        let reach = 2.0 * l2.sqrt() + 1e-6 * tool.scale;
        if let Some(mut r) = best.filter(|(d, _)| *d <= reach).map(|(_, r)| r) {
            // On a seam the root has two parameter points, one per side; keep the one on the
            // polyline's side (on a periodic surface `unwrap_near` does this already).
            let e = &tool.edges[r.edge];
            if bt::is_closed_on_face(&e.edge, &f.face) {
                let other = e.edge.as_shape().reversed();
                let other = Edge::from_shape_unchecked(other);
                if let (Some(pc), _, _, _) = bt::curve_on_surface(&other, &f.face) {
                    let alt = uv_on(&pc, r.t);
                    if alt[0].is_finite() && dist2(alt, a) < dist2(r.uv, a) {
                        r.uv = alt;
                    }
                }
            }
            return Some(r);
        }
        // a singular point (a pole or an apex): the curve ends on a degenerate edge
        for (ei, e) in tool.edges.iter().enumerate() {
            if !e.degenerate {
                continue;
            }
            for (sf, pc) in &e.sides {
                if *sf != fi {
                    continue;
                }
                let pole = f.point(uv_on(pc, e.t0)[0], uv_on(pc, e.t0)[1]);
                if norm(sub(pole, pa)) > reach {
                    continue;
                }
                // Where the curve meets the degenerate edge's (straight) pcurve: start from
                // the crossing of the chord `a b` with it, then solve `n̂ · V = 0` on a line a
                // hair inside the face, since on the edge itself the normal is undefined. Every
                // point of that pcurve is the same 3D point, so only the curve's direction into
                // the singular point depends on this.
                let q0 = unwrap_near(f, uv_on(pc, e.t0), a);
                let q1 = add2(q0, sub2(uv_on(pc, e.t1), uv_on(pc, e.t0)));
                let d = sub2(q1, q0);
                let ab = sub2(b, a);
                let den = cross2(d, ab);
                let mut mu = if den.abs() > 1e-300 {
                    cross2(sub2(a, q0), ab) / den
                } else {
                    dot2(sub2(a, q0), d) / dot2(d, d)
                };
                let dl = norm2(d).max(1e-300);
                let mut nu = [-d[1] / dl, d[0] / dl];
                if dot2(nu, sub2(lerp2(a, b, 0.5), q0)) < 0.0 {
                    nu = mul2(nu, -1.0);
                }
                let off = mul2(
                    nu,
                    1e-9 * (f.ub[1] - f.ub[0]).abs().max((f.ub[3] - f.ub[2]).abs()),
                );
                let h = |m: f64| {
                    let p = add2(add2(q0, mul2(d, m)), off);
                    contact_gn(f, fr, p[0], p[1])
                };
                // the root nearest the chord's crossing: widen a bracket step by step, then
                // bisect (the line can hold the other curves' roots too)
                let g0 = h(mu);
                if g0 != 0.0 && g0.is_finite() {
                    let mut found = None;
                    let mut w = 1e-4;
                    while w < 0.5 && found.is_none() {
                        for side in [-1.0, 1.0] {
                            let m2 = mu + side * w;
                            let g2 = h(m2);
                            if g2.is_finite() && (g2 > 0.0) != (g0 > 0.0) {
                                found = Some(if side < 0.0 { (m2, mu) } else { (mu, m2) });
                                break;
                            }
                        }
                        w *= 1.5;
                    }
                    if let Some((mut lo, mut hi)) = found {
                        let glo = h(lo);
                        for _ in 0..80 {
                            let m = 0.5 * (lo + hi);
                            let gm = h(m);
                            if (gm > 0.0) == (glo > 0.0) {
                                lo = m;
                            } else {
                                hi = m;
                            }
                        }
                        mu = 0.5 * (lo + hi);
                    }
                }
                let uv = add2(q0, mul2(d, mu));
                // `q0` was moved by whole periods next to the curve: bring the parameter back
                // onto the edge, whose pcurve spans the period
                let t = e.t0
                    + (e.t1 - e.t0)
                        * if (0.0..=1.0).contains(&mu) {
                            mu
                        } else {
                            mu.rem_euclid(1.0)
                        };
                if std::env::var_os("OCCT_SWEEP_DEBUG").is_some() {
                    eprintln!(
                        "pole end: a {a:?} b {b:?} q0 {q0:?} d {d:?} mu {mu} uv {uv:?} g {}",
                        h(mu)
                    );
                }
                return Some(Root {
                    edge: ei,
                    t,
                    uv,
                    p: pole,
                });
            }
        }
        None
    };
    // A polyline that ends at a saddle node of the curve network ends there, inside the face:
    // it is no boundary crossing, however near a boundary root lies (on a thin face the root
    // across the face can be nearer than a grid step).
    let at_saddle = |p: V2| {
        saddles
            .iter()
            .any(|&q| dist2(unwrap_near(f, q, p), p) < 1e-12)
    };
    let mut i = 0;
    while i < n {
        if !inside[i] {
            i += 1;
            continue;
        }
        let a = i;
        while i < n && inside[i] {
            i += 1;
        }
        let b = i - 1;
        let mut uv: Vec<V2> = Vec::new();
        let mut ends = [None, None];
        let r0 = if a > 0 {
            nearest_root(pts[a - 1], pts[a])
        } else if at_saddle(pts[a]) {
            None
        } else {
            nearest_root(pts[a], pts[(a + 1).min(n - 1)])
        };
        if let Some(r) = r0 {
            let ruv = unwrap_near(f, r.uv, pts[a]);
            if dist2(ruv, pts[a]) > 1e-12 {
                uv.push(ruv);
            }
            ends[0] = Some(Root { uv: ruv, ..r });
        }
        uv.extend_from_slice(&pts[a..=b]);
        let r1 = if b + 1 < n {
            nearest_root(pts[b], pts[b + 1])
        } else if at_saddle(pts[b]) {
            None
        } else {
            nearest_root(pts[b], pts[b.saturating_sub(1)])
        };
        if let Some(r) = r1 {
            let ruv = unwrap_near(f, r.uv, pts[b]);
            if dist2(ruv, pts[b]) > 1e-12 {
                uv.push(ruv);
            }
            ends[1] = Some(Root { uv: ruv, ..r });
        }
        if std::env::var_os("OCCT_SWEEP_DEBUG").is_some()
            && (ends[0].is_none() || ends[1].is_none())
        {
            eprintln!(
                "clip: face {fi} ub {:?} open end: a {a} b {b} n {n} first {:?} last {:?} roots {:?}",
                f.ub,
                pts[a],
                pts[b],
                roots.iter().map(|r| (r.edge, r.uv)).collect::<Vec<_>>()
            );
        }
        // a piece lying wholly along a contact edge is that edge (a stub left where the edge
        // ends, whose ends are kept above)
        let along_edge = on_edges.iter().any(|&ei| {
            uv.iter()
                .all(|p| dist_to_edge(&tool.edges[ei], f.point(p[0], p[1])) <= on_tol)
        });
        if uv.len() >= 2 && !along_edge {
            out.push(ContactCurve {
                face: fi,
                uv,
                closed: false,
                wrap: [0.0, 0.0],
                ends,
                own: None,
            });
        }
    }
}

/// `uv` moved by whole periods to lie nearest `near`.
pub(crate) fn unwrap_near(f: &FaceGeom, uv: V2, near: V2) -> V2 {
    let mut r = uv;
    if let Some(p) = f.uper {
        r[0] += ((near[0] - r[0]) / p).round() * p;
    }
    if let Some(p) = f.vper {
        r[1] += ((near[1] - r[1]) / p).round() * p;
    }
    r
}

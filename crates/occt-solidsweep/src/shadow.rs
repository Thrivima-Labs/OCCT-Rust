//! The tool's shadow along the motion's orbits: `D = π(tool)`, a planar region in orbit
//! coordinates, found exactly.
//!
//! The boundary of `D` lies on the projections of the tool's edges and of its characteristic
//! curves (folds of the projection). Every candidate curve can be evaluated to machine precision.
//! The candidates are put into a planar arrangement (all crossings solved by Newton on the exact
//! curves), and each arc of the arrangement is kept when `D` lies on exactly one side of it, which
//! is decided by asking whether the orbit through a point just off the arc meets the tool (the
//! equation `π(S(u, v)) = q` solved on the tool's faces). The kept arcs are chained into loops with
//! `D` on their left.
//!
//! A window (a rectangle in orbit coordinates) may clip `D`: everything outside it is never needed
//! (orbits outside the window never meet the workpiece), and the clip keeps the projection away
//! from regions where it does not matter.

use crate::contact::{boundary_roots, trace_face, ContactCurve, Root};
use crate::error::{Result, SweepError};
use crate::motion::Frame;
use crate::tool::Tool;
use crate::v3::*;
use occt_classify::brep_class3d::SolidClassifier;
use occt_extrema2::int_cs::curves_face::CurvesFaceIntersector;
use occt_geom::{BSplineCurve, Curve, GeomAdaptorCurve, GeomCurve, HCurve};
use occt_gp::{Ax1, Dir, Lin};
use occt_topo::State;
use std::f64::consts::PI;

/// A curve whose shadow may bound `D`.
#[derive(Clone, Debug)]
pub(crate) enum Cand {
    /// A tool edge over `[t0, t1]`.
    Edge { edge: usize, t0: f64, t1: f64 },
    /// A characteristic curve over `[s0, s1]` of its parameter.
    Contact { curve: usize, s0: f64, s1: f64 },
    /// A straight side of the window.
    Line { a: V2, b: V2 },
    /// A meet curve of the layered sweep (`meet.rs`) over `[s0, s1]` of its parameter.
    Meet { curve: usize, s0: f64, s1: f64 },
}

impl Cand {
    /// The same candidate run the other way (its range from its end to its start).
    pub fn reversed(&self) -> Cand {
        match *self {
            Cand::Edge { edge, t0, t1 } => Cand::Edge {
                edge,
                t0: t1,
                t1: t0,
            },
            Cand::Contact { curve, s0, s1 } => Cand::Contact {
                curve,
                s0: s1,
                s1: s0,
            },
            Cand::Line { a, b } => Cand::Line { a: b, b: a },
            Cand::Meet { curve, s0, s1 } => Cand::Meet {
                curve,
                s0: s1,
                s1: s0,
            },
        }
    }

    pub fn range(&self) -> (f64, f64) {
        match *self {
            Cand::Edge { t0, t1, .. } => (t0, t1),
            Cand::Contact { s0, s1, .. } | Cand::Meet { s0, s1, .. } => (s0, s1),
            Cand::Line { .. } => (0.0, 1.0),
        }
    }
}

/// A piece of a candidate, `s` running from `s0` to `s1` (either order).
#[derive(Clone, Copy, Debug)]
pub(crate) struct Arc {
    pub cand: usize,
    pub s0: f64,
    pub s1: f64,
    pub v0: usize,
    pub v1: usize,
}

/// The shadow: loops of arcs with `D` on the left; outer loops counter-clockwise.
pub(crate) struct Shadow<'a> {
    pub tool: &'a Tool,
    pub fr: Frame,
    pub sref: f64,
    pub curves: Vec<ContactCurve>,
    pub cands: Vec<Cand>,
    pub verts: Vec<V2>,
    pub loops: Vec<Vec<Arc>>,
    pub window: [f64; 4],
    /// Every arc of the arrangement, unclassified (kept for the layered sweep).
    pub all_arcs: Vec<Arc>,
    /// The candidates' polylines (parameter, point), within `1e-4 ×` the size of the exact curves.
    pub polys: Vec<Vec<(f64, V2)>>,
    /// Arrangement of every edge (smooth ones too), arcs left unclassified.
    full: bool,
    /// For each candidate, the candidates dropped because their shadows coincide with it point
    /// for point (the two halves of a circle seen edge-on).
    pub aliases: Vec<Vec<Cand>>,
    /// For each of `all_arcs`, the arcs of other candidates over the same piece of the shadow.
    pub arc_aliases: Vec<Vec<Arc>>,
    /// The meet curves of the layered sweep, the curves of its [`Cand::Meet`] candidates.
    pub meets: Vec<crate::meet::MeetCurve>,
    seeds: Vec<Vec<(V2, V2)>>,
    /// Exact orbit–tool intersection, built on first use.
    exact: std::cell::RefCell<Option<Exact>>,
    /// The same for helical frames.
    orb: std::cell::RefCell<Option<crate::orbits::Orbits<'a>>>,
}

/// The exact test of whether an orbit meets the tool: the orbit (a line, or the circle or the
/// turn of helix in the shadow's branch, through its degree-9 B-spline interpolant, 1e-13 off the
/// exact curve) met with every face, each hit checked on the face itself, and for a circle that
/// meets no face one of its points classified.
struct Exact {
    ints: Vec<CurvesFaceIntersector>,
    cls: SolidClassifier,
    /// The tool's bounding radius about the origin.
    radius: f64,
}

impl<'a> Shadow<'a> {
    /// The 2D point of tool edge `edge` at its parameter `t`.
    pub fn eval_edge(&self, edge: usize, t: f64) -> V2 {
        self.fr.project(self.tool.edges[edge].point(t), self.sref).0
    }

    /// The 2D point of candidate `c` at `s`.
    pub fn eval(&self, c: usize, s: f64) -> V2 {
        match &self.cands[c] {
            Cand::Edge { edge, .. } => {
                self.fr
                    .project(self.tool.edges[*edge].point(s), self.sref)
                    .0
            }
            Cand::Contact { curve, .. } => {
                let cc = &self.curves[*curve];
                let f = &self.tool.faces[cc.face];
                let uv = cc.eval(f, &self.fr, s);
                self.fr.project(f.point(uv[0], uv[1]), self.sref).0
            }
            Cand::Line { a, b } => lerp2(*a, *b, s),
            Cand::Meet { curve, .. } => {
                let p = self.meets[*curve]
                    .point(self.tool, &self.fr, self.sref, s)
                    .1;
                self.fr.project(p, self.sref).0
            }
        }
    }

    fn in_window(&self, q: V2) -> bool {
        q[0] >= self.window[0]
            && q[0] <= self.window[1]
            && q[1] >= self.window[2]
            && q[1] <= self.window[3]
    }

    /// Whether the orbit through `q` meets the tool.
    pub fn covered(&self, q: V2) -> bool {
        const SHIFT_KICK: [f64; 2] = [0.7548776662466927, -0.5698402909980532];
        let tol = 1e-10 * self.tool.scale;
        // nearest seeds overall
        let mut best: Vec<(f64, usize, usize)> = Vec::new();
        for (fi, ss) in self.seeds.iter().enumerate() {
            let mut local: Vec<(f64, usize)> = ss
                .iter()
                .enumerate()
                .map(|(k, (_, p))| (dist2(*p, q), k))
                .collect();
            local.sort_by(|a, b| a.0.total_cmp(&b.0));
            for &(d, k) in local.iter().take(6) {
                best.push((d, fi, k));
            }
        }
        best.sort_by(|a, b| a.0.total_cmp(&b.0));
        for &(_, fi, k) in best.iter().take(18) {
            let f = &self.tool.faces[fi];
            let mut uv = self.seeds[fi][k].0;
            let [u0, u1, v0, v1] = f.ub;
            let mut mu = 1e-3;
            let mut kicks = 0;
            let mut r = {
                let p = f.point(uv[0], uv[1]);
                sub2(self.fr.project(p, self.sref).0, q)
            };
            for _ in 0..120 {
                if norm2(r) < tol {
                    break;
                }
                let (p, su, sv) = f.d1(uv[0], uv[1]);
                let dq = self.fr.dproject(p);
                let j = [
                    [dot(dq[0], su), dot(dq[0], sv)],
                    [dot(dq[1], su), dot(dq[1], sv)],
                ];
                // (JᵀJ + μ diag) Δ = −Jᵀ r
                let a11 = j[0][0] * j[0][0] + j[1][0] * j[1][0];
                let a12 = j[0][0] * j[0][1] + j[1][0] * j[1][1];
                let a22 = j[0][1] * j[0][1] + j[1][1] * j[1][1];
                let g1 = j[0][0] * r[0] + j[1][0] * r[1];
                let g2 = j[0][1] * r[0] + j[1][1] * r[1];
                let mut improved = false;
                for _ in 0..12 {
                    let b11 = a11 * (1.0 + mu) + 1e-300;
                    let b22 = a22 * (1.0 + mu) + 1e-300;
                    let det = b11 * b22 - a12 * a12;
                    if det.abs() < 1e-300 {
                        mu *= 10.0;
                        continue;
                    }
                    let du = -(b22 * g1 - a12 * g2) / det;
                    let dv = -(b11 * g2 - a12 * g1) / det;
                    let mut nuv = [uv[0] + du, uv[1] + dv];
                    if f.uper.is_none() {
                        nuv[0] = nuv[0].clamp(u0, u1);
                    }
                    if f.vper.is_none() {
                        nuv[1] = nuv[1].clamp(v0, v1);
                    }
                    let p = f.point(nuv[0], nuv[1]);
                    let nr = sub2(self.fr.project(p, self.sref).0, q);
                    if norm2(nr).is_finite() && norm2(nr) < norm2(r) {
                        uv = nuv;
                        r = nr;
                        mu = (mu * 0.2).max(1e-12);
                        improved = true;
                        break;
                    }
                    mu *= 8.0;
                }
                if !improved {
                    // stalled where the projection folds (its derivative across the fold is
                    // zero there): a small step along the face, and on
                    if kicks >= 3 {
                        break;
                    }
                    kicks += 1;
                    let k = kicks as f64;
                    let mut nuv = [
                        uv[0] + 1e-3 * k * (u1 - u0) * SHIFT_KICK[0],
                        uv[1] + 1e-3 * k * (v1 - v0) * SHIFT_KICK[1],
                    ];
                    if f.uper.is_none() {
                        nuv[0] = nuv[0].clamp(u0, u1);
                    }
                    if f.vper.is_none() {
                        nuv[1] = nuv[1].clamp(v0, v1);
                    }
                    uv = nuv;
                    r = sub2(self.fr.project(f.point(uv[0], uv[1]), self.sref).0, q);
                    mu = 1e-3;
                }
            }
            if norm2(r) < tol && f.inside(uv[0], uv[1]) {
                return true;
            }
        }
        // no seed reached `q` (it may be covered only by a part of the tool whose shadow folds
        // over, away from every seed): settle it exactly
        self.covered_exact(q).unwrap_or(false)
    }

    fn covered_exact(&self, q: V2) -> Option<bool> {
        if let Frame::Helical { .. } = self.fr {
            let mut slot = self.orb.borrow_mut();
            if slot.is_none() {
                *slot = Some(
                    crate::orbits::Orbits::new(self.tool, self.fr, self.sref)
                        .ok()?
                        .with_contours(&self.curves),
                );
            }
            let ob = slot.as_mut()?;
            // a path that grazes the tool touches it
            return Some(ob.hits(q).ok()?.is_none_or(|h| !h.is_empty()));
        }
        let mut slot = self.exact.borrow_mut();
        if slot.is_none() {
            let mut ints = Vec::with_capacity(self.tool.faces.len());
            for f in &self.tool.faces {
                ints.push(CurvesFaceIntersector::new(&f.face, true).ok()?);
            }
            let cls = SolidClassifier::new(&self.tool.shape).ok()?;
            let mut radius: f64 = 0.0;
            for l in [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]] {
                let (lo, hi) = self.tool.extent_along(l);
                radius += lo.abs().max(hi.abs()).powi(2);
            }
            *slot = Some(Exact {
                ints,
                cls,
                radius: radius.sqrt(),
            });
        }
        let ex = slot.as_mut()?;
        let scale = self.tool.scale;
        // A hit counts where the path's point and the face's point agree: an intersector working
        // on a polyhedron can report a path that passes a hair off a face as meeting it.
        let faces = &self.tool.faces;
        let meets = |ex: &mut Exact,
                     hit: &mut dyn FnMut(&mut CurvesFaceIntersector) -> Option<()>,
                     at: &dyn Fn(f64) -> V3| {
            for (fi, it) in ex.ints.iter_mut().enumerate() {
                hit(it)?;
                if !it.is_done() {
                    return None;
                }
                for i in 1..=it.nb_pnt() {
                    if !matches!(it.state(i), State::In | State::On) {
                        continue;
                    }
                    let on = faces[fi].point(it.u_parameter(i), it.v_parameter(i));
                    if norm(sub(on, at(it.w_parameter(i)))) <= 1e-9 * scale {
                        return Some(true);
                    }
                }
            }
            Some(false)
        };
        let line = |ex: &mut Exact, p: V3, dir: V3| -> Option<bool> {
            let reach = 2.0 * (norm(p) + ex.radius) + scale;
            let lin = Lin::new(Ax1::new(pnt(p), Dir::new(dir[0], dir[1], dir[2]).ok()?));
            meets(ex, &mut |it| it.perform(&lin, -reach, reach).ok(), &|w| {
                add(p, mul(dir, w))
            })
        };
        match self.fr {
            Frame::Linear { d, .. } => {
                let x = self.fr.lift(q, 0.0);
                line(ex, x, unit(d))
            }
            Frame::Helical { .. } => None,
            Frame::Axial { o, e1, e2, a, k } => {
                let classify = |ex: &mut Exact, y: V3| -> Option<bool> {
                    ex.cls.perform(&pnt(y), 1e-9 * scale).ok()?;
                    Some(ex.cls.state() == State::In)
                };
                if q[0] <= 1e-12 * scale {
                    // on the axis: a turn holds the point, a screw slides it along the axis
                    let x = self.fr.lift(q, self.sref);
                    if k != 0.0 && line(ex, x, a)? {
                        return Some(true);
                    }
                    return classify(ex, x);
                }
                // the shadow's branch of the orbit: angles within half a turn of the reference
                // (a whole circle for a turn; for a screw, the one turn of the helix that the
                // projection's branch holds)
                let (pa, pb) = (self.sref - PI, self.sref + PI);
                for i in 0..4 {
                    let a0 = pa + (pb - pa) * i as f64 / 4.0;
                    let a1 = pa + (pb - pa) * (i + 1) as f64 / 4.0;
                    let trig = crate::profile::trig_bspline(a0, a1);
                    let poles = (0..trig.cos.len())
                        .map(|j| {
                            pnt(add(
                                add(o, mul(a, q[1] + k * trig.phi[j])),
                                add(mul(e1, q[0] * trig.cos[j]), mul(e2, q[0] * trig.sin[j])),
                            ))
                        })
                        .collect();
                    let c =
                        BSplineCurve::new(poles, trig.knots.clone(), trig.mults.clone(), 9, false)
                            .ok()?;
                    let (lo, hi) = (c.first_parameter(), c.last_parameter());
                    let hc: HCurve = std::sync::Arc::new(Curve::BSpline(c));
                    let ad = GeomAdaptorCurve::new(&hc).ok()?;
                    let at = |w: f64| match hc.d0(w) {
                        Ok(q) => from_pnt(&q),
                        Err(_) => [f64::NAN; 3],
                    };
                    if meets(ex, &mut |it| it.perform_curve(&ad, lo, hi).ok(), &at)? {
                        return Some(true);
                    }
                }
                if k == 0.0 {
                    // a whole circle that meets no face is wholly inside the tool or outside it
                    classify(ex, self.fr.lift(q, self.sref))
                } else {
                    Some(false)
                }
            }
        }
    }

    fn inside(&self, q: V2) -> bool {
        self.in_window(q) && self.covered(q)
    }
}

/// Sample candidate `c` into a polyline (parameters and points).
fn sample(sh: &Shadow, c: usize, tol: f64, hmax: f64) -> Vec<(f64, V2)> {
    let (a, b) = sh.cands[c].range();
    let n0 = match sh.cands[c] {
        Cand::Line { .. } => 1,
        Cand::Edge { .. } => 64,
        Cand::Contact { s0, s1, .. } | Cand::Meet { s0, s1, .. } => {
            ((s1 - s0).abs().ceil() as usize).max(8)
        }
    };
    let mut pts: Vec<(f64, V2)> = (0..=n0)
        .map(|k| {
            let s = a + (b - a) * k as f64 / n0 as f64;
            (s, sh.eval(c, s))
        })
        .collect();
    if matches!(sh.cands[c], Cand::Line { .. }) {
        return pts;
    }
    for _ in 0..12 {
        let mut out = Vec::with_capacity(pts.len() * 2);
        let mut changed = false;
        for w in pts.windows(2) {
            out.push(w[0]);
            let sm = 0.5 * (w[0].0 + w[1].0);
            let pm = sh.eval(c, sm);
            let mid = lerp2(w[0].1, w[1].1, 0.5);
            if dist2(pm, mid) > tol || dist2(w[0].1, w[1].1) > hmax {
                out.push((sm, pm));
                changed = true;
            }
        }
        out.push(*pts.last().unwrap());
        pts = out;
        if !changed {
            break;
        }
    }
    pts
}

/// Solve `A(s) = B(t)` near `(s, t)`.
fn refine_crossing(
    sh: &Shadow,
    ca: usize,
    cb: usize,
    mut s: f64,
    mut t: f64,
    ra: (f64, f64),
    rb: (f64, f64),
) -> Option<(f64, f64, V2)> {
    let ha = 1e-7 * (ra.1 - ra.0).abs().max(1e-12);
    let hb = 1e-7 * (rb.1 - rb.0).abs().max(1e-12);
    let (alo, ahi) = (ra.0.min(ra.1), ra.0.max(ra.1));
    let (blo, bhi) = (rb.0.min(rb.1), rb.0.max(rb.1));
    for _ in 0..40 {
        let pa = sh.eval(ca, s);
        let pb = sh.eval(cb, t);
        let r = sub2(pa, pb);
        if norm2(r) < 1e-14 * sh.tool.scale {
            return Some((s, t, pa));
        }
        let sa = (s + ha).min(ahi);
        let sa0 = (s - ha).max(alo);
        let da = mul2(sub2(sh.eval(ca, sa), sh.eval(ca, sa0)), 1.0 / (sa - sa0));
        let tb = (t + hb).min(bhi);
        let tb0 = (t - hb).max(blo);
        let db = mul2(sub2(sh.eval(cb, tb), sh.eval(cb, tb0)), 1.0 / (tb - tb0));
        // da ds - db dt = -r
        let det = cross2(da, mul2(db, -1.0));
        if det.abs() < 1e-300 {
            return None;
        }
        let ds = cross2(mul2(r, -1.0), mul2(db, -1.0)) / det;
        let dt = cross2(da, mul2(r, -1.0)) / det;
        s = (s + ds).clamp(alo, ahi);
        t = (t + dt).clamp(blo, bhi);
    }
    let pa = sh.eval(ca, s);
    if dist2(pa, sh.eval(cb, t)) < 1e-11 * sh.tool.scale {
        Some((s, t, pa))
    } else {
        None
    }
}

/// The cusp of a contour's shadow in `[lo, hi]`: where the contour's tangent `T` runs along the
/// path, a simple root of `(T × V) · n̂` (`T = −g_v S_u + g_u S_v` for the contact function `g`),
/// found by bisection on the exact contour.
fn contour_cusp(sh: &Shadow, c: usize, lo: f64, hi: f64) -> Option<f64> {
    let Cand::Contact { curve, .. } = sh.cands[c] else {
        return None;
    };
    let cc = &sh.curves[curve];
    let f = &sh.tool.faces[cc.face];
    let h = |t: f64| -> f64 {
        let uv = cc.eval(f, &sh.fr, t);
        let (_, g, _) = crate::contact::contact_g(f, &sh.fr, uv[0], uv[1]);
        let (p, su, sv) = f.d1(uv[0], uv[1]);
        let tg = add(mul(su, -g[1]), mul(sv, g[0]));
        let n = cross(su, sv);
        dot(cross(tg, sh.fr.velocity(p)), n) / (norm(n) * norm(tg)).max(1e-300)
    };
    let (mut a, mut b) = (lo, hi);
    let (mut ha, hb) = (h(a), h(b));
    if (ha * hb).is_nan() || ha * hb >= 0.0 {
        return None;
    }
    for _ in 0..200 {
        let m = 0.5 * (a + b);
        if m <= a || m >= b {
            break;
        }
        let hm = h(m);
        if (hm < 0.0) == (ha < 0.0) {
            a = m;
            ha = hm;
        } else {
            b = m;
        }
    }
    Some(0.5 * (a + b))
}

/// Where an edge touches the motion's orbit through it at isolated points: there its shadow
/// stops and turns back on itself (a cusp), so the two sides of the point are separate
/// candidates. A circle lying in a plane that holds the velocity along a diameter (the round end
/// of a pin lying along a radius of a turn) folds there onto itself: split at the cusps, its two
/// halves coincide point for point and become one candidate, instead of crossing each other
/// numerically all along their common shadow.
///
/// `f(t) = |e' × V| / (|e'| |V|)` is zero exactly there, with a corner (both components of the
/// cross product pass through zero), so golden-section search finds it to rounding; only minima
/// that are zero to 1e-9 and stand out of a sampled bracket where `f` rises both ways count, so an
/// edge running along the motion throughout (`f ≡ 0`) splits nowhere.
fn tangent_to_the_motion(e: &crate::tool::EdgeGeom, fr: &Frame) -> Vec<f64> {
    let f = |t: f64| -> f64 {
        let (p, d) = e.d1(t);
        let v = fr.velocity(p);
        let den = norm(d) * norm(v);
        if den.is_finite() && den > 0.0 {
            norm(cross(d, v)) / den
        } else {
            f64::NAN
        }
    };
    let n = 64usize;
    let ts: Vec<f64> = (0..=n)
        .map(|k| e.t0 + (e.t1 - e.t0) * k as f64 / n as f64)
        .collect();
    let fs: Vec<f64> = ts.iter().map(|&t| f(t)).collect();
    let mut out = Vec::new();
    for k in 1..n {
        let (a, b, c) = (fs[k - 1], fs[k], fs[k + 1]);
        if !(a.is_finite() && b.is_finite() && c.is_finite()) || !(b <= a && b < c) {
            continue;
        }
        if a.min(c) < 1e-3 {
            continue;
        }
        let g = 0.5 * (5f64.sqrt() - 1.0);
        let (mut lo, mut hi) = (ts[k - 1], ts[k + 1]);
        for _ in 0..200 {
            let (x, y) = (hi - g * (hi - lo), lo + g * (hi - lo));
            if f(x) < f(y) {
                hi = y;
            } else {
                lo = x;
            }
            if hi - lo <= 1e-15 * (e.t1 - e.t0).abs().max(1.0) {
                break;
            }
        }
        let t = 0.5 * (lo + hi);
        if f(t) <= 1e-9 {
            out.push(t);
        }
    }
    out
}

/// Whether candidates `ca` and `cb` run along one another through their common point at `s`, `t`:
/// a little way along `ca` either side, the point lies on `cb` too.
fn overlapping(
    sh: &Shadow,
    ca: usize,
    cb: usize,
    s: f64,
    t: f64,
    ra: (f64, f64),
    rb: (f64, f64),
) -> bool {
    let tol = VERTEX_TOL * sh.tool.scale;
    let (alo, ahi) = (ra.0.min(ra.1), ra.0.max(ra.1));
    let (blo, bhi) = (rb.0.min(rb.1), rb.0.max(rb.1));
    let ha = 1e-3 * (ahi - alo);
    let near_b = |p: V2, t0: f64| -> bool {
        // nearest point of cb to p, by golden search about t0
        let w = 3e-3 * (bhi - blo);
        let (mut a, mut c) = ((t0 - w).max(blo), (t0 + w).min(bhi));
        let g = 0.5 * (5f64.sqrt() - 1.0);
        let d = |x: f64| dist2(p, sh.eval(cb, x));
        for _ in 0..90 {
            let (x, y) = (c - g * (c - a), a + g * (c - a));
            if d(x) < d(y) {
                c = y;
            } else {
                a = x;
            }
        }
        d(0.5 * (a + c)) < tol
    };
    let mut hits = 0;
    for sgn in [-1.0, 1.0] {
        let x = s + sgn * ha;
        if x < alo || x > ahi {
            continue;
        }
        if !near_b(sh.eval(ca, x), t) {
            return false;
        }
        hits += 1;
    }
    hits > 0
}

fn seg_cross(p1: V2, p2: V2, q1: V2, q2: V2) -> Option<(f64, f64)> {
    let r = sub2(p2, p1);
    let s = sub2(q2, q1);
    let den = cross2(r, s);
    if den.abs() < 1e-300 {
        return None;
    }
    let qp = sub2(q1, p1);
    let t = cross2(qp, s) / den;
    let u = cross2(qp, r) / den;
    let e = 1e-9;
    if (-e..=1.0 + e).contains(&t) && (-e..=1.0 + e).contains(&u) {
        Some((t, u))
    } else {
        None
    }
}

/// The reference angle and extent of the tool about an axial frame's axis.
pub(crate) fn angular_frame(tool: &Tool, fr: &Frame) -> Result<f64> {
    if !fr.is_axial() {
        return Ok(0.0);
    }
    let pts = tool.samples(12);
    let mut cx = 0.0;
    let mut cy = 0.0;
    let mut rmin = f64::INFINITY;
    for p in &pts {
        let (q, s) = fr.project(*p, 0.0);
        rmin = rmin.min(q[0]);
        cx += occt_libm::cos(s);
        cy += occt_libm::sin(s);
    }
    if rmin < 1e-6 * tool.scale {
        return Err(SweepError::Envelope(
            "the tool reaches the motion's axis, where the orbits shrink to points".into(),
        ));
    }
    let mean = cy.atan2(cx);
    let mut lo = f64::INFINITY;
    let mut hi = f64::NEG_INFINITY;
    for p in &pts {
        let (_, s) = fr.project(*p, mean);
        lo = lo.min(s);
        hi = hi.max(s);
    }
    if hi - lo > 2.0 * PI - 0.2 {
        return Err(SweepError::Envelope(
            "the tool wraps round the motion's axis".into(),
        ));
    }
    Ok(0.5 * (lo + hi))
}

/// Build the shadow of `tool` under the motion with orbit frame `fr`, clipped to `window`
/// (`[q0min, q0max, q1min, q1max]`).
pub(crate) fn build_shadow<'a>(tool: &'a Tool, fr: Frame, window: [f64; 4]) -> Result<Shadow<'a>> {
    build(tool, fr, window, false, Vec::new())
}

/// The full arrangement for the layered sweep: every edge of the tool (smooth ones and seams too,
/// across which the visible sheet passes from face to face) and every characteristic curve, split
/// at all their crossings; the arcs are left unclassified and no outline is chained.
pub(crate) fn build_arrangement<'a>(
    tool: &'a Tool,
    fr: Frame,
    window: [f64; 4],
) -> Result<Shadow<'a>> {
    build(tool, fr, window, true, Vec::new())
}

/// [`build_arrangement`] with the layered sweep's meet curves as candidates too.
pub(crate) fn build_arrangement_meets<'a>(
    tool: &'a Tool,
    fr: Frame,
    window: [f64; 4],
    meets: Vec<crate::meet::MeetCurve>,
) -> Result<Shadow<'a>> {
    build(tool, fr, window, true, meets)
}

fn build<'a>(
    tool: &'a Tool,
    fr: Frame,
    window: [f64; 4],
    full: bool,
    meets: Vec<crate::meet::MeetCurve>,
) -> Result<Shadow<'a>> {
    let sref = angular_frame(tool, &fr)?;
    let mut sh = Shadow {
        tool,
        fr,
        sref,
        curves: Vec::new(),
        cands: Vec::new(),
        verts: Vec::new(),
        loops: Vec::new(),
        window,
        all_arcs: Vec::new(),
        polys: Vec::new(),
        full,
        aliases: Vec::new(),
        arc_aliases: Vec::new(),
        meets,
        seeds: Vec::new(),
        exact: std::cell::RefCell::new(None),
        orb: std::cell::RefCell::new(None),
    };
    // Characteristic curves and the boundary roots they end on.
    let mut edge_splits: Vec<Vec<f64>> = vec![Vec::new(); tool.edges.len()];
    for fi in 0..tool.faces.len() {
        let roots: Vec<Root> = boundary_roots(tool, &fr, fi);
        for r in &roots {
            edge_splits[r.edge].push(r.t);
        }
        sh.curves.extend(trace_face(tool, &fr, fi, &roots));
    }
    // Seeds for the orbit test: a grid of the face's parameters, its inner lines shifted by
    // irrational fractions so that none lies on a fold of the projection (where the projection's
    // derivative across the fold vanishes, and a Newton step from it cannot leave it).
    const SHIFT: [f64; 2] = [0.381966011250105, 0.267949192431123];
    for f in &tool.faces {
        let [u0, u1, v0, v1] = f.ub;
        let n = 24;
        // the ends of a periodic direction are one line, and on a fold as likely as any other:
        // shifted like the inner lines
        let at = |i: usize, sh: f64, periodic: bool| -> f64 {
            if !periodic && (i == 0 || i == n) {
                i as f64 / n as f64
            } else {
                (i as f64 - 0.5 + sh) / n as f64
            }
        };
        let mut ss = Vec::new();
        let (nu, nv) = (
            if f.uper.is_some() { n - 1 } else { n },
            if f.vper.is_some() { n - 1 } else { n },
        );
        for i in 0..=nu {
            for j in 0..=nv {
                let u = u0 + (u1 - u0) * at(i, SHIFT[0], f.uper.is_some());
                let v = v0 + (v1 - v0) * at(j, SHIFT[1], f.vper.is_some());
                if f.inside(u, v) {
                    let p = f.point(u, v);
                    if p[0].is_finite() {
                        ss.push(([u, v], fr.project(p, sref).0));
                    }
                }
            }
        }
        sh.seeds.push(ss);
    }
    // Candidates.
    for (ei, e) in tool.edges.iter().enumerate() {
        if e.degenerate || (!full && e.smooth && !crate::contact::contact_edge(tool, &fr, ei)) {
            continue;
        }
        let mut ts = vec![e.t0, e.t1];
        ts.extend(edge_splits[ei].iter().copied());
        // a cusp found where the edge is already split (a characteristic curve ends there) is
        // that split: the search for the cusp is only as exact as the root of a double zero
        let near = 1e-6 * (e.t1 - e.t0).abs();
        // (the full arrangement of the layered route settles shadows running along one another
        // itself, by dropping their crossings)
        let found = if full {
            Vec::new()
        } else {
            tangent_to_the_motion(e, &fr)
        };
        let cusps: Vec<f64> = found
            .iter()
            .copied()
            .filter(|c| ts.iter().all(|t| (t - c).abs() > near))
            .collect();
        if !found.is_empty() {
            // the stretches between cusps fold onto one another: split each at the points where
            // the others' ends fall, so that they coincide piece for piece
            let mut base = ts.clone();
            base.extend(cusps.iter().copied());
            base.sort_by(|a, b| a.total_cmp(b));
            let q = |t: f64| fr.project(e.point(t), sref).0;
            let tol = 1e-9 * tool.scale;
            let mut more = Vec::new();
            // (a cusp is its own image)
            for &ts_ in ts.iter() {
                if found.iter().any(|c| (c - ts_).abs() <= near) {
                    continue;
                }
                let target = q(ts_);
                for w in base.windows(2) {
                    let (a, b) = (w[0], w[1]);
                    if ts_ >= a && ts_ <= b {
                        continue;
                    }
                    let m = 32;
                    let (mut best, mut bt) = (f64::INFINITY, a);
                    for k in 0..=m {
                        let t = a + (b - a) * k as f64 / m as f64;
                        let d = dist2(q(t), target);
                        if d < best {
                            (best, bt) = (d, t);
                        }
                    }
                    let h = (b - a) / m as f64;
                    let (mut lo, mut hi) = ((bt - h).max(a), (bt + h).min(b));
                    let g = 0.5 * (5f64.sqrt() - 1.0);
                    for _ in 0..200 {
                        let (x, y) = (hi - g * (hi - lo), lo + g * (hi - lo));
                        if dist2(q(x), target) < dist2(q(y), target) {
                            hi = y;
                        } else {
                            lo = x;
                        }
                    }
                    let t = 0.5 * (lo + hi);
                    let span = 1e-9 * (b - a);
                    if dist2(q(t), target) <= tol && t > a + span && t < b - span {
                        more.push(t);
                    }
                }
            }
            // (a mirror as near a split or cusp as a cusp's own error is that split: on a
            // closed edge whose ends sit at a cusp, the end's image is the other end)
            more.retain(|m| base.iter().all(|t| (t - m).abs() > near));
            ts.extend(cusps);
            ts.extend(more);
        }
        ts.sort_by(|a, b| a.total_cmp(b));
        ts.dedup_by(|a, b| (*a - *b).abs() < 1e-12 * (e.t1 - e.t0).abs().max(1.0));
        for w in ts.windows(2) {
            sh.cands.push(Cand::Edge {
                edge: ei,
                t0: w[0],
                t1: w[1],
            });
        }
    }
    for (ci, c) in sh.curves.iter().enumerate() {
        sh.cands.push(Cand::Contact {
            curve: ci,
            s0: 0.0,
            s1: c.span(),
        });
    }
    // A candidate whose shadow comes back over itself (a line along a screw's axis, longer than
    // the lead: its shadow in helical coordinates is a circle, gone round once per lead) is cut
    // where it does, into pieces that coincide, and so are aliases of one another below.
    let mut k = 0;
    while k < sh.cands.len() {
        let rec = recurrences(&sh, k);
        if rec.is_empty() {
            k += 1;
            continue;
        }
        let c = sh.cands[k].clone();
        let (a, b) = c.range();
        let mut ts = vec![a];
        ts.extend(rec);
        ts.push(b);
        let pieces: Vec<Cand> = ts
            .windows(2)
            .map(|w| match c {
                Cand::Edge { edge, .. } => Cand::Edge {
                    edge,
                    t0: w[0],
                    t1: w[1],
                },
                Cand::Contact { curve, .. } => Cand::Contact {
                    curve,
                    s0: w[0],
                    s1: w[1],
                },
                Cand::Line { .. } | Cand::Meet { .. } => {
                    unreachable!("lines and meets are added later")
                }
            })
            .collect();
        let np = pieces.len();
        sh.cands.splice(k..k + 1, pieces);
        k += np;
    }
    // Candidates whose shadows coincide point for point (the two rims of a drum along a slide)
    // are one: keeping both would only split each at every point of the other.
    let mut keep = vec![true; sh.cands.len()];
    let mut alias: Vec<Vec<Cand>> = vec![Vec::new(); sh.cands.len()];
    for i in 0..sh.cands.len() {
        if !keep[i] {
            continue;
        }
        let (ai, bi) = sh.cands[i].range();
        let pi: Vec<V2> = (0..=8)
            .map(|k| sh.eval(i, ai + (bi - ai) * k as f64 / 8.0))
            .collect();
        for (j, kj) in keep.iter_mut().enumerate().skip(i + 1) {
            if !*kj {
                continue;
            }
            let (aj, bj) = sh.cands[j].range();
            let pj: Vec<V2> = (0..=8)
                .map(|k| sh.eval(j, aj + (bj - aj) * k as f64 / 8.0))
                .collect();
            let near = |p: &V2, q: &V2| dist2(*p, *q) <= 1e-10 * tool.scale;
            // point for point at proportional parameters, or (the pieces of one curve whose
            // shadow goes round over itself, parameterized unevenly: a characteristic curve's
            // turns) with the same ends and each one's points on the other
            let same_source = matches!(
                (&sh.cands[i], &sh.cands[j]),
                (Cand::Edge { edge: a, .. }, Cand::Edge { edge: b, .. }) if a == b
            ) || matches!(
                (&sh.cands[i], &sh.cands[j]),
                (Cand::Contact { curve: a, .. }, Cand::Contact { curve: b, .. }) if a == b
            );
            let same_ends = same_source
                && ((near(&pi[0], &pj[0]) && near(&pi[8], &pj[8]))
                    || (near(&pi[0], &pj[8]) && near(&pi[8], &pj[0])));
            let forward = pi.iter().zip(&pj).all(|(p, q)| near(p, q));
            let backward = pi.iter().zip(pj.iter().rev()).all(|(p, q)| near(p, q));
            if forward
                || backward
                || (same_ends
                    && pj
                        .iter()
                        .all(|q| off_shadow(&sh, i, *q) <= 1e-10 * tool.scale)
                    && pi
                        .iter()
                        .all(|p| off_shadow(&sh, j, *p) <= 1e-10 * tool.scale))
            {
                *kj = false;
                // the alias runs alongside `i` (its range reversed if it runs the other way),
                // so that proportional parameters of the two are over the same shadow point;
                // which way an edge runs is the wire's business, not the shadow's
                let reversed = !forward && (backward || !near(&pi[0], &pj[0]));
                alias[i].push(if reversed {
                    sh.cands[j].reversed()
                } else {
                    sh.cands[j].clone()
                });
            }
        }
    }
    let mut k = 0;
    sh.cands.retain(|_| {
        k += 1;
        keep[k - 1]
    });
    sh.aliases = alias
        .into_iter()
        .zip(&keep)
        .filter(|(_, k)| **k)
        .map(|(a, _)| a)
        .collect();
    for (ci, m) in sh.meets.iter().enumerate() {
        sh.cands.push(Cand::Meet {
            curve: ci,
            s0: 0.0,
            s1: m.span(),
        });
    }
    let [x0, x1, y0, y1] = window;
    for (a, b) in [
        ([x0, y0], [x1, y0]),
        ([x1, y0], [x1, y1]),
        ([x1, y1], [x0, y1]),
        ([x0, y1], [x0, y0]),
    ] {
        sh.cands.push(Cand::Line { a, b });
    }
    sh.aliases.resize(sh.cands.len(), Vec::new());
    arrange(&mut sh)?;
    Ok(sh)
}

/// Points of the arrangement closer than this (relative to the tool's size) are one vertex: the
/// ends of arcs that meet are solved to ~1e-14, so this only merges features of the shadow that
/// are genuinely that close (two sides of a circle seen almost edge-on).
pub(crate) const VERTEX_TOL: f64 = 1e-8;

fn arrange(sh: &mut Shadow) -> Result<()> {
    let scale = sh.tool.scale;
    let tol_v = VERTEX_TOL * scale;
    // Polylines.
    let polys: Vec<Vec<(f64, V2)>> = (0..sh.cands.len())
        .map(|c| sample(sh, c, 1e-4 * scale, 0.02 * scale))
        .collect();
    // Split parameters per candidate: ends plus crossings.
    let mut splits: Vec<Vec<f64>> = sh
        .cands
        .iter()
        .map(|c| {
            let (a, b) = c.range();
            vec![a, b]
        })
        .collect();
    // Segment index with a uniform grid.
    let mut segs: Vec<(usize, usize)> = Vec::new();
    let mut bb = [
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::INFINITY,
        f64::NEG_INFINITY,
    ];
    for (c, p) in polys.iter().enumerate() {
        for k in 0..p.len() - 1 {
            segs.push((c, k));
            for q in [p[k].1, p[k + 1].1] {
                bb[0] = bb[0].min(q[0]);
                bb[1] = bb[1].max(q[0]);
                bb[2] = bb[2].min(q[1]);
                bb[3] = bb[3].max(q[1]);
            }
        }
    }
    let ng = 128usize;
    let cw = ((bb[1] - bb[0]) / ng as f64).max(1e-12);
    let ch = ((bb[3] - bb[2]) / ng as f64).max(1e-12);
    let cell = |q: V2| -> (usize, usize) {
        (
            (((q[0] - bb[0]) / cw) as isize).clamp(0, ng as isize - 1) as usize,
            (((q[1] - bb[2]) / ch) as isize).clamp(0, ng as isize - 1) as usize,
        )
    };
    let mut grid: Vec<Vec<usize>> = vec![Vec::new(); ng * ng];
    for (si, &(c, k)) in segs.iter().enumerate() {
        let (a, b) = (polys[c][k].1, polys[c][k + 1].1);
        let (i0, j0) = cell([a[0].min(b[0]), a[1].min(b[1])]);
        let (i1, j1) = cell([a[0].max(b[0]), a[1].max(b[1])]);
        for i in i0..=i1 {
            for j in j0..=j1 {
                grid[i * ng + j].push(si);
            }
        }
    }
    let mut seen = std::collections::HashSet::new();
    let mut crossings: Vec<(usize, f64, usize, f64)> = Vec::new();
    for g in &grid {
        for x in 0..g.len() {
            for y in x + 1..g.len() {
                let (sa, sb) = (g[x].min(g[y]), g[x].max(g[y]));
                if !seen.insert((sa, sb)) {
                    continue;
                }
                let (ca, ka) = segs[sa];
                let (cb, kb) = segs[sb];
                if ca == cb && (ka as isize - kb as isize).abs() <= 1 {
                    continue;
                }
                let (pa0, pa1) = (polys[ca][ka], polys[ca][ka + 1]);
                let (pb0, pb1) = (polys[cb][kb], polys[cb][kb + 1]);
                if let Some((u, w)) = seg_cross(pa0.1, pa1.1, pb0.1, pb1.1) {
                    let s = pa0.0 + (pa1.0 - pa0.0) * u.clamp(0.0, 1.0);
                    let t = pb0.0 + (pb1.0 - pb0.0) * w.clamp(0.0, 1.0);
                    crossings.push((ca, s, cb, t));
                }
            }
        }
    }
    if std::env::var_os("OCCT_SWEEP_DEBUG").is_some() {
        eprintln!(
            "arrange: {} crossings; self {}",
            crossings.len(),
            crossings.iter().filter(|c| c.0 == c.2).count()
        );
        for c in crossings.iter().take(6) {
            eprintln!(
                "   crossing {:?} {} / {:?} {}",
                sh.cands[c.0], c.1, sh.cands[c.2], c.3
            );
        }
    }
    let mut points: Vec<V2> = Vec::new();
    let mut refined: Vec<(usize, f64, usize, f64, V2)> = Vec::new();
    for (ca, s, cb, t) in crossings {
        let ra = sh.cands[ca].range();
        let rb = sh.cands[cb].range();
        let mut rc = refine_crossing(sh, ca, cb, s, t, ra, rb);
        if sh.full {
            // two shadows running along one another (the edges of a face made of paths, all on
            // that face's shadow) cross nowhere: their stretch in common is bounded by the ends
            // the incidences below find
            if let Some((s2, t2, _)) = rc {
                if overlapping(sh, ca, cb, s2, t2, ra, rb) {
                    rc = None;
                }
            }
        }
        if std::env::var_os("OCCT_SWEEP_DEBUG_X").is_some() {
            eprintln!(
                "   refine {:?} {s} / {:?} {t}: {rc:?} (at {:?} / {:?})",
                sh.cands[ca],
                sh.cands[cb],
                sh.eval(ca, s),
                sh.eval(cb, t)
            );
        }
        if let Some((s2, t2, p)) = rc {
            refined.push((ca, s2, cb, t2, p));
        }
    }
    // Shadows that touch tangentially (or cross twice so close that the sliver between is thinner
    // than the vertex tolerance) leave numerical crossings scattered along their stretch of
    // contact; the sliver is not resolvable, and its arcs would be walls of no width.
    if sh.full {
        // Two shadows of curvature about 1/scale stay within tol_v of one another along at most
        // this stretch about a point where they touch; a numerical crossing of a tangential touch
        // lands anywhere on it (Newton on a double root is accurate to the root of the precision),
        // so slivers are looked for that far, and the thinness test decides.
        let reach_v = (8.0 * tol_v * scale).sqrt();
        let dist_to = |c: usize, t: f64, p: V2, reach: f64| -> f64 {
            let (r0, r1) = sh.cands[c].range();
            let (rl, rh) = (r0.min(r1), r0.max(r1));
            let (mut lo, mut hi) = ((t - reach).max(rl), (t + reach).min(rh));
            let g = 0.5 * (5f64.sqrt() - 1.0);
            let d = |x: f64| dist2(sh.eval(c, x), p);
            for _ in 0..80 {
                let (x, y) = (hi - g * (hi - lo), lo + g * (hi - lo));
                if d(x) < d(y) {
                    hi = y;
                } else {
                    lo = x;
                }
            }
            d(0.5 * (lo + hi))
        };
        // A crossing next to an end of either candidate where the two shadows touch between (an
        // edge ending on a contour seen tangentially): the end is the junction, and the
        // incidences below split the other candidate there.
        let mut gone = vec![false; refined.len()];
        for (i, r) in refined.iter().enumerate() {
            for (c, s0, other, t0) in [(r.0, r.1, r.2, r.3), (r.2, r.3, r.0, r.1)] {
                let (e0, e1) = sh.cands[c].range();
                for e in [e0, e1] {
                    let pe = sh.eval(c, e);
                    if e == s0 || dist2(pe, r.4) > reach_v {
                        continue;
                    }
                    // a reach in the other's parameter wide enough to cover the stretch
                    let (o0, o1) = sh.cands[other].range();
                    let reach = 1e-3 * (o1 - o0).abs();
                    let thin = (1..=8).all(|k| {
                        let w = k as f64 / 8.0;
                        dist_to(other, t0, sh.eval(c, s0 + w * (e - s0)), reach) <= tol_v
                    });
                    if thin {
                        gone[i] = true;
                    }
                }
            }
        }
        // The rest: crossings of the same two shadows joined by thin slivers are one touching
        // point, the middle one of the cluster.
        let mut cluster: Vec<usize> = (0..refined.len()).collect();
        fn root(c: &mut [usize], mut i: usize) -> usize {
            while c[i] != i {
                c[i] = c[c[i]];
                i = c[i];
            }
            i
        }
        for i in 0..refined.len() {
            for j in i + 1..refined.len() {
                if gone[i] || gone[j] {
                    continue;
                }
                let (a, b) = (refined[i], refined[j]);
                let same = (a.0, a.2) == (b.0, b.2);
                let swapped = (a.0, a.2) == (b.2, b.0);
                if !(same || swapped) || dist2(a.4, b.4) > reach_v {
                    continue;
                }
                let (bs, bt) = if same { (b.1, b.3) } else { (b.3, b.1) };
                // the sliver's width: the gap between the two shadows along it
                let thin = (1..8).all(|k| {
                    let w = k as f64 / 8.0;
                    let pa = sh.eval(a.0, a.1 + w * (bs - a.1));
                    let pb = sh.eval(a.2, a.3 + w * (bt - a.3));
                    dist2(pa, pb) <= tol_v
                });
                if thin {
                    let (ri, rj) = (root(&mut cluster, i), root(&mut cluster, j));
                    cluster[ri] = rj;
                }
            }
        }
        let mut members: std::collections::BTreeMap<usize, Vec<usize>> = Default::default();
        for (i, &g) in gone.iter().enumerate() {
            if !g {
                let r = root(&mut cluster, i);
                members.entry(r).or_default().push(i);
            }
        }
        let mut keep = Vec::new();
        for (_, mut m) in members {
            let c0 = refined[m[0]].0;
            m.sort_by(|&x, &y| {
                let px = if refined[x].0 == c0 {
                    refined[x].1
                } else {
                    refined[x].3
                };
                let py = if refined[y].0 == c0 {
                    refined[y].1
                } else {
                    refined[y].3
                };
                px.total_cmp(&py)
            });
            keep.push(refined[m[m.len() / 2]]);
        }
        refined = keep;
    }
    for (ca, s2, cb, t2, p) in refined {
        splits[ca].push(s2);
        splits[cb].push(t2);
        points.push(p);
    }
    // Cusps: where a candidate's shadow turns back on itself (its tangent along the orbit), the
    // sides of the arc swap; the layered sweep probes each arc on its sides, so each branch must
    // be an arc of its own.
    if sh.full {
        for (c, poly) in polys.iter().enumerate() {
            if let Cand::Line { .. } = sh.cands[c] {
                continue;
            }
            for k in 1..poly.len().saturating_sub(1) {
                let d0 = sub2(poly[k].1, poly[k - 1].1);
                let d1 = sub2(poly[k + 1].1, poly[k].1);
                if dot2(d0, d1) >= 0.0 {
                    continue;
                }
                let (lo, hi) = (
                    poly[k - 1].0.min(poly[k + 1].0),
                    poly[k - 1].0.max(poly[k + 1].0),
                );
                // on a contour, exactly: where its tangent runs along the path
                if let Some(t) = contour_cusp(sh, c, lo, hi) {
                    splits[c].push(t);
                    continue;
                }
                // the projection's speed is least at the cusp
                let h = 1e-9 * (hi - lo).max(1e-300);
                let speed = |x: f64| {
                    let (a, b) = ((x - h).max(lo), (x + h).min(hi));
                    norm2(sub2(sh.eval(c, b), sh.eval(c, a))) / (b - a)
                };
                let (mut a, mut b) = (lo, hi);
                let g = 0.5 * (5f64.sqrt() - 1.0);
                for _ in 0..100 {
                    let (x, y) = (b - g * (b - a), a + g * (b - a));
                    if speed(x) < speed(y) {
                        b = y;
                    } else {
                        a = x;
                    }
                }
                splits[c].push(0.5 * (a + b));
            }
        }
    }
    // Incidences: an end of one candidate lying on another (T-junctions, and candidates that run
    // along one another, such as the two halves of a circle seen edge-on) splits it there.
    for c in 0..sh.cands.len() {
        let (a, b) = sh.cands[c].range();
        points.push(sh.eval(c, a));
        points.push(sh.eval(c, b));
    }
    let near = 1e-6 * scale;
    for c in 0..sh.cands.len() {
        let poly = &polys[c];
        for &p in &points {
            // nearest polyline segment
            let mut best = (f64::INFINITY, 0usize, 0.0f64);
            for k in 0..poly.len() - 1 {
                let (q0, q1) = (poly[k].1, poly[k + 1].1);
                let d = sub2(q1, q0);
                let l2 = dot2(d, d);
                let w = if l2 > 0.0 {
                    (dot2(sub2(p, q0), d) / l2).clamp(0.0, 1.0)
                } else {
                    0.0
                };
                let dd = dist2(p, lerp2(q0, q1, w));
                if dd < best.0 {
                    best = (dd, k, w);
                }
            }
            if best.0 > near + 2e-4 * scale {
                continue;
            }
            let (k, w) = (best.1, best.2);
            let (sa, sb) = (poly[k].0, poly[k + 1].0);
            let mut s = sa + (sb - sa) * w;
            // refine: minimize |eval(s) - p| over the segment (and its neighbours)
            let lo = poly[k.saturating_sub(1)].0;
            let hi = poly[(k + 2).min(poly.len() - 1)].0;
            let (lo, hi) = (lo.min(hi), lo.max(hi));
            let h = 1e-7 * (hi - lo).abs().max(1e-300);
            for _ in 0..30 {
                let q = sh.eval(c, s);
                let d = mul2(
                    sub2(sh.eval(c, (s + h).min(hi)), sh.eval(c, (s - h).max(lo))),
                    1.0 / (2.0 * h),
                );
                let den = dot2(d, d);
                if den <= 0.0 {
                    break;
                }
                let step = dot2(sub2(q, p), d) / den;
                s = (s - step).clamp(lo, hi);
                if step.abs() < 1e-15 * (hi - lo).abs() {
                    break;
                }
            }
            if dist2(sh.eval(c, s), p) < tol_v {
                splits[c].push(s);
            }
        }
    }
    // Arcs and vertices.
    let mut verts: Vec<V2> = Vec::new();
    let vid = |q: V2, verts: &mut Vec<V2>| -> usize {
        for (i, v) in verts.iter().enumerate() {
            if dist2(*v, q) < tol_v {
                return i;
            }
        }
        verts.push(q);
        verts.len() - 1
    };
    let mut arcs: Vec<Arc> = Vec::new();
    for (c, sp) in splits.iter_mut().enumerate() {
        let (a, b) = sh.cands[c].range();
        let sgn = if b >= a { 1.0 } else { -1.0 };
        sp.sort_by(|x, y| (sgn * x).total_cmp(&(sgn * y)));
        let span = (b - a).abs();
        sp.dedup_by(|x, y| (*x - *y).abs() < 1e-11 * span.max(1e-300));
        for w in sp.windows(2) {
            let (p0, p1) = (sh.eval(c, w[0]), sh.eval(c, w[1]));
            let v0 = vid(p0, &mut verts);
            let v1 = vid(p1, &mut verts);
            if v0 == v1 && dist2(sh.eval(c, 0.5 * (w[0] + w[1])), p0) < tol_v {
                continue;
            }
            arcs.push(Arc {
                cand: c,
                s0: w[0],
                s1: w[1],
                v0,
                v1,
            });
        }
    }
    sh.verts = verts;
    let on_arc = |b: &Arc, p: V2| -> bool {
        let (lo, hi) = (b.s0.min(b.s1), b.s0.max(b.s1));
        let poly = &polys[b.cand];
        // the nearest polyline segment (the polylines sag up to their sampling tolerance), then
        // the nearest point of the exact curve around it
        let mut best = (f64::INFINITY, lo, hi);
        for k in 0..poly.len() - 1 {
            let (q0, q1) = (poly[k], poly[k + 1]);
            if q0.0.max(q1.0) < lo || q0.0.min(q1.0) > hi {
                continue;
            }
            let d = sub2(q1.1, q0.1);
            let l2 = dot2(d, d);
            let w = if l2 > 0.0 {
                (dot2(sub2(p, q0.1), d) / l2).clamp(0.0, 1.0)
            } else {
                0.0
            };
            let dd = dist2(p, lerp2(q0.1, q1.1, w));
            if dd < best.0 {
                best = (dd, q0.0.min(q1.0).max(lo), q0.0.max(q1.0).min(hi));
            }
        }
        if best.0 > 1e-3 * scale {
            return false;
        }
        let w = (best.2 - best.1).abs();
        let (mut a, mut c) = ((best.1 - w).max(lo), (best.2 + w).min(hi));
        let g = 0.5 * (5f64.sqrt() - 1.0);
        let d = |t: f64| dist2(p, sh.eval(b.cand, t));
        for _ in 0..80 {
            let (x, y) = (c - g * (c - a), a + g * (c - a));
            if d(x) < d(y) {
                c = y;
            } else {
                a = x;
            }
        }
        d(0.5 * (a + c)) < 1e-7 * scale
    };
    if sh.full {
        // arcs of two candidates over one piece of the shadow (two halves of a circle seen
        // edge-on, each a contour) are one arc, the other kept as an alias of it
        let mut uniq: Vec<Arc> = Vec::new();
        let mut alias: Vec<Vec<Arc>> = Vec::new();
        for a in arcs {
            let dup = uniq.iter().position(|b| {
                ((b.v0 == a.v0 && b.v1 == a.v1) || (b.v0 == a.v1 && b.v1 == a.v0))
                    && (1..8)
                        .all(|k| on_arc(b, sh.eval(a.cand, a.s0 + (a.s1 - a.s0) * k as f64 / 8.0)))
            });
            match dup {
                Some(k) => alias[k].push(a),
                None => {
                    uniq.push(a);
                    alias.push(Vec::new());
                }
            }
        }
        sh.all_arcs = uniq;
        sh.arc_aliases = alias;
        sh.polys = polys;
        return Ok(());
    }

    // Keep the arcs with D on exactly one side, oriented with D on the left. The side is
    // probed a little off the arc's middle: closer than any other candidate comes to that point,
    // so that a thin part of the shadow (a circle seen almost edge-on) is not stepped across.
    let mut kept: Vec<Arc> = Vec::new();
    for arc in arcs {
        let sm = 0.5 * (arc.s0 + arc.s1);
        let h = 1e-6 * (arc.s1 - arc.s0);
        let pm = sh.eval(arc.cand, sm);
        let tg = sub2(sh.eval(arc.cand, sm + h), sh.eval(arc.cand, sm - h));
        let l = norm2(tg);
        if l.is_nan() || l <= 0.0 {
            continue;
        }
        let nl = [-tg[1] / l, tg[0] / l];
        let (alo, ahi) = (arc.s0.min(arc.s1), arc.s0.max(arc.s1));
        let mut clear = f64::INFINITY;
        for (c, poly) in polys.iter().enumerate() {
            for k in 0..poly.len() - 1 {
                let (q0, q1) = (poly[k], poly[k + 1]);
                // the arc's own stretch passes through pm
                if c == arc.cand && q0.0.max(q1.0) >= alo && q0.0.min(q1.0) <= ahi {
                    continue;
                }
                let d = sub2(q1.1, q0.1);
                let l2 = dot2(d, d);
                let w = if l2 > 0.0 {
                    (dot2(sub2(pm, q0.1), d) / l2).clamp(0.0, 1.0)
                } else {
                    0.0
                };
                clear = clear.min(dist2(pm, lerp2(q0.1, q1.1, w)));
            }
        }
        // the polylines sag up to their sampling tolerance from the exact curves
        let delta = (2e-6 * scale).min(0.25 * clear).max(1e-9 * scale);
        let left = sh.inside(add2(pm, mul2(nl, delta)));
        let right = sh.inside(sub2(pm, mul2(nl, delta)));
        if std::env::var_os("OCCT_SWEEP_DEBUG").is_some() {
            eprintln!(
                "  arc {:?} {}..{} at {:?}: left {} right {} (window {})",
                sh.cands[arc.cand],
                arc.s0,
                arc.s1,
                pm,
                left,
                right,
                sh.in_window(pm)
            );
        }
        if left != right {
            kept.push(if left {
                arc
            } else {
                Arc {
                    cand: arc.cand,
                    s0: arc.s1,
                    s1: arc.s0,
                    v0: arc.v1,
                    v1: arc.v0,
                }
            });
        }
    }
    if std::env::var_os("OCCT_SWEEP_DEBUG").is_some() {
        eprintln!(
            "shadow: {} candidates, {} contact curves, {} kept arcs",
            sh.cands.len(),
            sh.curves.len(),
            kept.len()
        );
        for (ei, e) in sh.tool.edges.iter().enumerate() {
            eprintln!(
                "  edge {ei}: sides {:?} smooth {} degenerate {} contact {} from {:?} to {:?}",
                e.sides.iter().map(|s| s.0).collect::<Vec<_>>(),
                e.smooth,
                e.degenerate,
                crate::contact::contact_edge(sh.tool, &sh.fr, ei),
                sh.fr.project(e.point(e.t0), sh.sref).0,
                sh.fr.project(e.point(e.t1), sh.sref).0
            );
        }
        for (i, f) in sh.tool.faces.iter().enumerate() {
            eprintln!("  face {i}: ub {:?}", f.ub);
        }
        for (i, c) in sh.curves.iter().enumerate() {
            eprintln!(
                "  curve {i}: face {} closed {} n {} ends {:?}",
                c.face,
                c.closed,
                c.uv.len(),
                c.ends.iter().map(|e| e.map(|r| r.edge)).collect::<Vec<_>>()
            );
            if std::env::var_os("OCCT_SWEEP_DEBUG_UV").is_some() {
                let f = &sh.tool.faces[c.face];
                for (k, p) in c.uv.iter().enumerate() {
                    let q = sh.fr.project(f.point(p[0], p[1]), sh.sref).0;
                    eprintln!("    uv {k} {p:?} -> {q:?}");
                }
            }
        }
        for a in &kept {
            eprintln!(
                "  kept {:?} {:?} -> {:?}",
                sh.cands[a.cand], sh.verts[a.v0], sh.verts[a.v1]
            );
        }
    }
    // Remove duplicates (a window side lying on an edge, two candidates on one curve).
    // Two arcs between the same vertices are one when every point of one lies on the other
    // (parameterized differently: the two halves of a circle seen edge-on cover one segment).
    let mut uniq: Vec<Arc> = Vec::new();
    for a in kept {
        let dup = uniq.iter().any(|b| {
            b.v0 == a.v0
                && b.v1 == a.v1
                && (1..8).all(|k| on_arc(b, sh.eval(a.cand, a.s0 + (a.s1 - a.s0) * k as f64 / 8.0)))
        });
        if !dup {
            uniq.push(a);
        }
    }
    // Chain.
    let tangent_out = |sh: &Shadow, a: &Arc| {
        let h = 1e-4 * (a.s1 - a.s0);
        let p = sh.eval(a.cand, a.s0);
        let q = sh.eval(a.cand, a.s0 + h);
        sub2(q, p)
    };
    let tangent_in = |sh: &Shadow, a: &Arc| {
        let h = 1e-4 * (a.s1 - a.s0);
        let p = sh.eval(a.cand, a.s1);
        let q = sh.eval(a.cand, a.s1 - h);
        sub2(p, q)
    };
    let mut used = vec![false; uniq.len()];
    let mut loops = Vec::new();
    for start in 0..uniq.len() {
        if used[start] {
            continue;
        }
        let mut lp = vec![uniq[start]];
        used[start] = true;
        let mut cur = uniq[start];
        let mut guard = 0;
        while cur.v1 != lp[0].v0 {
            guard += 1;
            if guard > uniq.len() + 2 {
                return Err(SweepError::Construction(
                    "the shadow's boundary does not close".into(),
                ));
            }
            let din = tangent_in(sh, &cur);
            let back = [-din[0], -din[1]];
            let mut best: Option<(f64, usize)> = None;
            for (k, a) in uniq.iter().enumerate() {
                if used[k] || a.v0 != cur.v1 {
                    continue;
                }
                let dout = tangent_out(sh, a);
                let mut ang = cross2(back, dout).atan2(dot2(back, dout));
                if ang <= 0.0 {
                    ang += 2.0 * PI;
                }
                if best.is_none_or(|(b, _)| ang > b) {
                    best = Some((ang, k));
                }
            }
            let Some((_, k)) = best else {
                return Err(SweepError::Construction(format!(
                    "the shadow's boundary breaks off at ({:.6}, {:.6})",
                    sh.verts[cur.v1][0], sh.verts[cur.v1][1]
                )));
            };
            used[k] = true;
            cur = uniq[k];
            lp.push(cur);
        }
        loops.push(lp);
    }
    if loops.is_empty() {
        return Err(SweepError::Envelope(
            "the tool's shadow is empty inside the region that matters".into(),
        ));
    }
    sh.loops = loops;
    Ok(())
}

/// The parameters inside candidate `c` where its shadow comes back onto its own start running
/// along itself the same way: where the shadow covers itself over again, not where it crosses.
fn recurrences(sh: &Shadow, c: usize) -> Vec<f64> {
    if let Cand::Meet { .. } = sh.cands[c] {
        return Vec::new();
    }
    let (a, b) = sh.cands[c].range();
    let scale = sh.tool.scale;
    let n = 256;
    let q0 = sh.eval(c, a);
    let g = 0.5 * (5f64.sqrt() - 1.0);
    let golden = |f: &dyn Fn(f64) -> f64, mut lo: f64, mut hi: f64| -> f64 {
        for _ in 0..200 {
            let (x, y) = (hi - g * (hi - lo), lo + g * (hi - lo));
            if f(x) < f(y) {
                hi = y;
            } else {
                lo = x;
            }
        }
        0.5 * (lo + hi)
    };
    // the distance of `p` from the shadow's first stretch, up to `w` along the candidate
    let delta = 1e-3 * (b - a);
    let off_start = |p: V2, w: f64| -> f64 {
        let d = |s: f64| dist2(sh.eval(c, s), p);
        let m = 64;
        let k = (0..=m)
            .min_by(|&i, &j| {
                d(a + w * i as f64 / m as f64).total_cmp(&d(a + w * j as f64 / m as f64))
            })
            .unwrap_or(0);
        let h = w / m as f64;
        let s0 = a + h * k as f64;
        d(golden(&d, (s0 - h).max(a), s0 + h))
    };
    let f = |t: f64| dist2(sh.eval(c, t), q0);
    let ts: Vec<f64> = (0..=n).map(|i| a + (b - a) * i as f64 / n as f64).collect();
    let fs: Vec<f64> = ts.iter().map(|&t| f(t)).collect();
    let mut out = Vec::new();
    for i in 1..n {
        if !(fs[i] <= fs[i - 1] && fs[i] <= fs[i + 1]) {
            continue;
        }
        let t = golden(&f, ts[i - 1], ts[i + 1]);
        if f(t) > 1e-9 * scale || t - a <= 4.0 * delta || b - t <= 2.0 * delta {
            continue;
        }
        // running on along its start the same way, not crossing or touching it (one arriving
        // back along its start runs on past it, off the start's stretch; a shadow that folds
        // back over itself is split at its cusps and their mirror points instead)
        let tol = 1e-8 * scale;
        let along = |w: f64| off_start(sh.eval(c, t + w), 0.5 * (t - a)) <= tol;
        if along(delta) && along(2.0 * delta) {
            out.push(t);
        }
    }
    out
}

/// The distance of `p` from the shadow of candidate `c`.
fn off_shadow(sh: &Shadow, c: usize, p: V2) -> f64 {
    let (a, b) = sh.cands[c].range();
    let d = |s: f64| dist2(sh.eval(c, s), p);
    let m = 64;
    let h = (b - a) / m as f64;
    let k = (0..=m)
        .min_by(|&i, &j| d(a + h * i as f64).total_cmp(&d(a + h * j as f64)))
        .unwrap_or(0);
    let s0 = a + h * k as f64;
    let (mut lo, mut hi) = ((s0 - h).max(a), (s0 + h).min(b));
    let g = 0.5 * (5f64.sqrt() - 1.0);
    for _ in 0..200 {
        let (x, y) = (hi - g * (hi - lo), lo + g * (hi - lo));
        if d(x) < d(y) {
            hi = y;
        } else {
            lo = x;
        }
    }
    d(0.5 * (lo + hi))
}

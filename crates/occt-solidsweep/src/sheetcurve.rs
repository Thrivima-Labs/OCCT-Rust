//! A sheet of the tool over an arc of the shadow arrangement: the curve where one face meets the
//! paths through the arc, `π(S(u, v)) = γ(τ)`, followed by pseudo-arclength continuation.
//!
//! Solving that equation for `(u, v)` at a given `τ` is ill-conditioned where the face folds over
//! along the path (where the sheet runs into the face's contour, at a vertex of the arrangement,
//! or into a cusp of the arc's shadow): two sheets meet there, the solution moves like `√τ`, and
//! Newton slides onto the neighbouring sheet. The curve itself is regular there — it is where the
//! face meets the orbit surface over the arc, and the two cross transversally — so it is followed
//! by its own length, with the arc's point as unknowns too, and each step is corrected on the
//! hyperplane normal to the curve's tangent in `(u, v)`.
//!
//! The arc's point is unknown in the arc's own smooth terms, never in the shadow's parameter `τ`
//! (a contour's `τ` runs along its traced polyline, at a speed that jumps at every vertex):
//! - over an edge's shadow, the edge's parameter `a`: unknowns `(u, v, a)` and the equations
//!   `π(S(u, v)) = π(E(a))`;
//! - over a contour's shadow, the contour's point `(a, b)` on its face `G`: unknowns
//!   `(u, v, a, b)` and the equations `π(S(u, v)) = π(S_G(a, b))`, `n̂·V(a, b) = 0`.
//!
//! Either way the curve is the null direction of a full-rank Jacobian (rank-deficient only where
//! the arc is tangent to the face's contour, which the arrangement's vertices exclude inside an
//! arc), and `τ` is read off the arc's point exactly ([`ContactCurve::param_of`]). The end where
//! `τ` reaches the arc's end is solved exactly: by Newton with the arc's point held, and at a fold
//! end (where the curve is tangent to the paths, and the arc's point alone fixes the face's point
//! only to second order) as the face's fold point over the arc's end.

use crate::contact::{contact_g, ContactCurve};
use crate::error::{Result, SweepError};
use crate::shadow::{Arc, Cand, Shadow};
use crate::tool::FaceGeom;
use crate::v3::*;

/// Unknowns: the face's `(u, v)` and the arc's point (`(a, 0)` on an edge, `(a, b)` on a contour's
/// face).
type Y = [f64; 4];

fn add4(a: Y, b: Y) -> Y {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2], a[3] + b[3]]
}
fn mul4(a: Y, s: f64) -> Y {
    [a[0] * s, a[1] * s, a[2] * s, a[3] * s]
}
fn dot4(a: Y, b: Y) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3]
}
fn norm4(a: Y) -> f64 {
    dot4(a, a).sqrt()
}

/// One traced point: the curve's parameter (3D length from the start), the point `(u, v, τ)` and
/// its derivative by 3D length, and the unknowns.
#[derive(Clone, Copy, Debug)]
struct Node {
    sig: f64,
    x: [f64; 3],
    t: [f64; 3],
    y: Y,
}

/// A sheet curve over an arc, from `τ = a` to `τ = b` (`a < b`).
pub(crate) struct SheetCurve {
    pub face: usize,
    nodes: Vec<Node>,
    cand: usize,
}

/// What the arc is the shadow of.
#[derive(Clone, Copy)]
enum Target<'s> {
    Edge(usize),
    Contact {
        g: &'s FaceGeom,
        cc: &'s ContactCurve,
    },
}

struct Ctx<'s, 'a> {
    sh: &'s Shadow<'a>,
    f: &'s FaceGeom,
    cand: usize,
    crange: (f64, f64),
    /// Step for derivatives by the arc's parameter.
    ht: f64,
    tgt: Target<'s>,
}

impl<'s, 'a> Ctx<'s, 'a> {
    fn new(sh: &'s Shadow<'a>, face: usize, cand: usize) -> Result<Ctx<'s, 'a>> {
        let r = sh.cands[cand].range();
        let crange = (r.0.min(r.1), r.0.max(r.1));
        let tgt = match &sh.cands[cand] {
            Cand::Edge { edge, .. } => Target::Edge(*edge),
            Cand::Contact { curve, .. } => {
                let cc = &sh.curves[*curve];
                Target::Contact {
                    g: &sh.tool.faces[cc.face],
                    cc,
                }
            }
            Cand::Line { .. } => {
                return Err(SweepError::Envelope(
                    "a sheet of the tool over the window's side".into(),
                ))
            }
            Cand::Meet { .. } => {
                return Err(SweepError::Construction(
                    "a sheet over a meet curve is that curve itself".into(),
                ))
            }
        };
        Ok(Ctx {
            sh,
            f: &sh.tool.faces[face],
            cand,
            crange,
            ht: 1e-6 * (crange.1 - crange.0).max(1e-300),
            tgt,
        })
    }

    /// `γ'(τ)`, by central differences inside the candidate's range.
    fn dgamma(&self, tau: f64) -> V2 {
        let (lo, hi) = self.crange;
        let a = (tau - self.ht).max(lo);
        let b = (tau + self.ht).min(hi);
        mul2(
            sub2(self.sh.eval(self.cand, b), self.sh.eval(self.cand, a)),
            1.0 / (b - a),
        )
    }

    /// The arc's point at `τ`, as the last two unknowns.
    fn target_at(&self, tau: f64) -> V2 {
        match self.tgt {
            Target::Edge(_) => [tau, 0.0],
            Target::Contact { g, cc } => cc.eval(g, &self.sh.fr, tau),
        }
    }

    /// `τ` of the arc's point in `y`, near `hint`.
    fn tau_of(&self, y: Y, hint: f64) -> f64 {
        match self.tgt {
            Target::Edge(_) => y[2],
            Target::Contact { cc, .. } => cc.param_of([y[2], y[3]], hint),
        }
    }

    /// The arc's 3D point and its derivatives by the last two unknowns.
    fn target_d1(&self, y: Y) -> (V3, V3, V3) {
        match self.tgt {
            Target::Edge(e) => {
                let ed = &self.sh.tool.edges[e];
                let (lo, hi) = self.crange;
                let (a, b) = ((y[2] - self.ht).max(lo), (y[2] + self.ht).min(hi));
                let d = mul(sub(ed.point(b), ed.point(a)), 1.0 / (b - a));
                (ed.point(y[2]), d, [0.0; 3])
            }
            Target::Contact { g, .. } => g.d1(y[2], y[3]),
        }
    }

    /// The residual (two shadow components and the arc's own equation), the Jacobian rows in
    /// the four unknowns, the face's tangent vectors `S_u`, `S_v`, and the residual's size as a
    /// distance.
    fn eval(&self, y: Y) -> ([f64; 3], [Y; 3], V3, V3, f64) {
        let fr = &self.sh.fr;
        let (p, su, sv) = self.f.d1(y[0], y[1]);
        let (pt, ta, tb) = self.target_d1(y);
        let r2 = sub2(
            fr.project(p, self.sh.sref).0,
            fr.project(pt, self.sh.sref).0,
        );
        let dq = fr.dproject(p);
        let dqt = fr.dproject(pt);
        let mut j = [
            [
                dot(dq[0], su),
                dot(dq[0], sv),
                -dot(dqt[0], ta),
                -dot(dqt[0], tb),
            ],
            [
                dot(dq[1], su),
                dot(dq[1], sv),
                -dot(dqt[1], ta),
                -dot(dqt[1], tb),
            ],
            [0.0, 0.0, 0.0, 1.0],
        ];
        let (r3, size) = match self.tgt {
            Target::Edge(_) => (y[3], norm2(r2)),
            Target::Contact { g, .. } => {
                let (gv, gd, _) = contact_g(g, fr, y[2], y[3]);
                j[2] = [0.0, 0.0, gd[0], gd[1]];
                // `g` as a distance on the contour's face: over its gradient, times the face's
                // speed in its parameters
                let gn = norm2(gd);
                let off = if gn > 0.0 {
                    gv.abs() / gn * norm(ta).max(norm(tb))
                } else {
                    gv.abs()
                };
                (gv, norm2(r2) + off)
            }
        };
        ([r2[0], r2[1], r3], j, su, sv, size)
    }

    /// The null direction of the Jacobian (its 3 × 3 minors).
    fn null(j: &[Y; 3]) -> Y {
        let minor = |skip: usize| -> f64 {
            let cols: Vec<usize> = (0..4).filter(|&c| c != skip).collect();
            let row = |r: usize| [j[r][cols[0]], j[r][cols[1]], j[r][cols[2]]];
            dot(row(0), cross(row(1), row(2)))
        };
        [minor(0), -minor(1), minor(2), -minor(3)]
    }

    /// `dτ` along the direction `t` at `y` (where `τ` is `tau`).
    fn dtau(&self, y: Y, tau: f64, t: Y) -> f64 {
        match self.tgt {
            Target::Edge(_) => t[2],
            Target::Contact { .. } => {
                let (pt, ta, tb) = self.target_d1(y);
                let dqt = self.sh.fr.dproject(pt);
                let d3 = add(mul(ta, t[2]), mul(tb, t[3]));
                let dg = [dot(dqt[0], d3), dot(dqt[1], d3)];
                let gp = self.dgamma(tau);
                let gg = dot2(gp, gp);
                if gg > 0.0 {
                    dot2(dg, gp) / gg
                } else {
                    0.0
                }
            }
        }
    }

    /// The unit tangent at `y` (by 3D length), oriented along `along` (or with `τ` increasing).
    fn tangent(&self, y: Y, tau: f64, along: Option<Y>) -> Option<Y> {
        let (_, j, su, sv, _) = self.eval(y);
        let n = Self::null(&j);
        if norm4(n).is_nan() || norm4(n) <= 0.0 {
            return None;
        }
        let speed = norm(add(mul(su, n[0]), mul(sv, n[1])));
        if !speed.is_finite() || speed <= 0.0 {
            return None;
        }
        let t = mul4(n, 1.0 / speed);
        let flip = match along {
            Some(a) => dot4(t, a) < 0.0,
            None => self.dtau(y, tau, t) < 0.0,
        };
        Some(if flip { mul4(t, -1.0) } else { t })
    }

    /// Whether the equations determine the tangent well at `y`.
    fn regular(&self, y: Y) -> bool {
        let (_, j, _, _, _) = self.eval(y);
        norm4(Self::null(&j)) > 1e-6 * norm4(j[0]) * norm4(j[1]) * norm4(j[2])
    }

    /// Newton on the equations and one more, `c · y = c · y0` (a hyperplane through `y0`): the
    /// solution and the iterations it took.
    fn correct(&self, y0: Y, c: Y, tol: f64) -> Option<(Y, usize)> {
        let mut y = y0;
        let rhs_c = dot4(c, y0);
        let mut best = f64::INFINITY;
        let mut stall = 0;
        for it in 0..100 {
            let (r, j, _, _, rn) = self.eval(y);
            if !rn.is_finite() {
                return None;
            }
            if rn <= tol && it > 0 {
                return Some((y, it));
            }
            // (near a cusp of the arc the equations degenerate and Newton converges only
            // linearly: keep going while it improves)
            if rn < 0.99 * best {
                stall = 0;
            } else {
                stall += 1;
                if stall >= 3 {
                    break;
                }
            }
            best = best.min(rn);
            let rc = dot4(c, y) - rhs_c;
            if std::env::var_os("OCCT_SWEEP_DEBUG_NEWTON").is_some() {
                eprintln!("  newton {it} y {y:?} r {rn:.3e} rc {rc:.3e}");
            }
            let dy = solve4([j[0], j[1], j[2], c], [-r[0], -r[1], -r[2], -rc])?;
            y = add4(y, dy);
        }
        let (_, _, _, _, rn) = self.eval(y);
        (rn <= 100.0 * tol).then_some((y, 100))
    }

    /// The face's point over the arc's point `ab` (held): Newton in `(u, v)` from `uv`.
    fn correct_held(&self, uv: V2, ab: V2, tol: f64) -> Option<V2> {
        let mut y = [uv[0], uv[1], ab[0], ab[1]];
        for _ in 0..100 {
            let (r, j, _, _, _) = self.eval(y);
            let rn = norm2([r[0], r[1]]);
            if !rn.is_finite() {
                return None;
            }
            if rn <= tol {
                return Some([y[0], y[1]]);
            }
            let det = j[0][0] * j[1][1] - j[0][1] * j[1][0];
            let sc = (j[0][0].abs() + j[0][1].abs()) * (j[1][0].abs() + j[1][1].abs());
            if det.is_nan() || det.abs() <= 1e-14 * sc {
                return None;
            }
            let du = -(j[1][1] * r[0] - j[0][1] * r[1]) / det;
            let dv = -(j[0][0] * r[1] - j[1][0] * r[0]) / det;
            y[0] += du;
            y[1] += dv;
        }
        let (r, _, _, _, _) = self.eval(y);
        (norm2([r[0], r[1]]) <= 100.0 * tol).then_some([y[0], y[1]])
    }

    /// The node at `y`, `τ` and the oriented tangent `t`.
    fn node(&self, sig: f64, y: Y, tau: f64, t: Y) -> Node {
        Node {
            sig,
            x: [y[0], y[1], tau],
            t: [t[0], t[1], self.dtau(y, tau, t)],
            y,
        }
    }
}

/// Solve the 4×4 system `m x = b` (rows of `m`) by Gaussian elimination with partial pivoting
/// and a conditioning check.
pub(crate) fn solve4(m: [Y; 4], b: [f64; 4]) -> Option<Y> {
    let mut a = [[0.0; 5]; 4];
    for r in 0..4 {
        let s = norm4(m[r]);
        if s.is_nan() || s <= 0.0 {
            return None;
        }
        // rows scaled to unit length, so the pivot test is relative
        for c in 0..4 {
            a[r][c] = m[r][c] / s;
        }
        a[r][4] = b[r] / s;
    }
    for c in 0..4 {
        let p = (c..4).max_by(|&x, &y| a[x][c].abs().total_cmp(&a[y][c].abs()))?;
        if a[p][c].is_nan() || a[p][c].abs() <= 1e-14 {
            return None;
        }
        a.swap(c, p);
        let pivot = a[c];
        for row in a.iter_mut().skip(c + 1) {
            let f = row[c] / pivot[c];
            for (x, p) in row.iter_mut().zip(pivot.iter()).skip(c) {
                *x -= f * p;
            }
        }
    }
    let mut x = [0.0; 4];
    for c in (0..4).rev() {
        let mut s = a[c][4];
        for k in c + 1..4 {
            s -= a[c][k] * x[k];
        }
        x[c] = s / a[c][c];
    }
    Some(x)
}

impl SheetCurve {
    /// Follow the sheet of face `face` over `arc` through the seed `(uv, τ)` (on the sheet, from
    /// the arc's probe) out to both ends of the arc.
    pub fn trace(sh: &Shadow, arc: &Arc, face: usize, uv: V2, tau: f64) -> Result<SheetCurve> {
        let f = &sh.tool.faces[face];
        let ctx = Ctx::new(sh, face, arc.cand)?;
        let (a, b) = (arc.s0.min(arc.s1), arc.s0.max(arc.s1));
        let scale = sh.tool.scale;
        let tol = 1e-14 * scale;
        let fail =
            |why: &str| SweepError::Envelope(format!("a sheet of the tool over an arc: {why}"));
        // the seed, corrected with the arc's point held
        let ab0 = ctx.target_at(tau);
        let uv0 = ctx
            .correct_held(uv, ab0, tol)
            .ok_or_else(|| fail("the seed is not on the sheet"))?;
        let y0 = [uv0[0], uv0[1], ab0[0], ab0[1]];
        let t0 = ctx
            .tangent(y0, tau, None)
            .ok_or_else(|| fail("the sheet is tangent to the arc's paths"))?;
        let mut halves: Vec<Vec<Node>> = Vec::new();
        for (dir, end) in [(-1.0, a), (1.0, b)] {
            let mut out = vec![ctx.node(0.0, y0, tau, t0)];
            let (mut y, mut tc) = (y0, tau);
            let mut t = mul4(t0, dir);
            // first step: a fraction of the chord to the end's lift-free estimate
            let mut h = {
                let q0 = sh.eval(arc.cand, tau);
                let q1 = sh.eval(arc.cand, end);
                (norm2(sub2(q1, q0)) / 16.0).clamp(1e-6 * scale, 0.05 * scale)
            };
            let hmin = 1e-10 * scale;
            let mut sig = 0.0;
            let mut steps = 0usize;
            let mut stuck = false;
            let mut last_moved = h;
            // the last step's length in the face's parameters
            let mut last_duv = f64::INFINITY;
            let p3 = |y: Y| f.point(y[0], y[1]);
            let duv = |a: Y, b: Y| norm2([b[0] - a[0], b[1] - a[1]]);
            loop {
                steps += 1;
                if steps > 20000 {
                    return Err(fail("too many steps"));
                }
                if (end - tc) * dir <= 0.0 {
                    break;
                }
                // approach the end in steps no longer than half the way left to it (at the end
                // the curve may meet another branch of the solutions: the arc's own contour at a
                // cusp, or the neighbouring sheet at a fold)
                let left = (end - tc) / ctx.dtau(y, tc, t);
                let near_end = left.is_nan() || left <= 1e-7 * scale || stuck;
                if near_end {
                    // close enough (or no longer advancing near a cusp of the arc, where the
                    // equations degenerate): the end itself, if it continues the curve
                    let reach = 4.0 * last_duv;
                    if let Some(ye) = end_point(&ctx, (y, tc), (y, tc), end, tol, scale, reach) {
                        let gap = norm(sub(p3(ye), p3(y)));
                        if gap <= (4.0 * last_moved).max(1e-6 * scale) {
                            let te = ctx.tangent(ye, end, Some(t)).unwrap_or(t);
                            sig += gap;
                            out.push(ctx.node(sig * dir, ye, end, mul4(te, dir)));
                            break;
                        }
                    }
                    if stuck {
                        return Err(fail("the curve could not be followed"));
                    }
                }
                let hs = if left > 0.0 && left.is_finite() {
                    h.min(left).max(hmin)
                } else {
                    h
                };
                let yp = add4(y, mul4(t, hs));
                let step = ctx
                    .correct(yp, [t[0], t[1], 0.0, 0.0], tol)
                    .and_then(|(yn, it)| {
                        let tn_tau = ctx.tau_of(yn, tc);
                        let tn = ctx.tangent(yn, tn_tau, Some(t))?;
                        // one sheet, smoothly: the tangent turns little and the corrector moved
                        // little
                        let d3 = |y: Y, t: Y| {
                            let (_, su, sv) = f.d1(y[0], y[1]);
                            add(mul(su, t[0]), mul(sv, t[1]))
                        };
                        let turn = dot(d3(yn, tn), d3(y, t)).clamp(-1.0, 1.0).acos();
                        let moved = norm(sub(p3(yn), p3(y)));
                        (turn < 0.15 && moved < 2.0 * hs && moved > 0.25 * hs)
                            .then_some((yn, tn_tau, tn, it, moved))
                    });
                if std::env::var_os("OCCT_SWEEP_DEBUG_TRACE").is_some() {
                    eprintln!(
                        "trace dir {dir} h {hs:.3e} y {y:?} tau {tc} t {t:?} -> ok {}",
                        step.is_some()
                    );
                }
                let Some((yn, taun, tn, it, moved)) = step else {
                    h = 0.5 * hs;
                    if h < hmin {
                        stuck = true;
                    }
                    continue;
                };
                let past = (taun - end) * dir >= 0.0;
                let back = ctx.dtau(yn, taun, tn) * dir <= 0.0;
                if past || back {
                    // the end of the arc lies between y and yn (or the curve turns back there,
                    // at a fold on the arc's end): solve it
                    let reach = 2.0 * duv(y, yn);
                    let ye = end_point(&ctx, (y, tc), (yn, taun), end, tol, scale, reach)
                        .ok_or_else(|| fail("its end on the arc's end could not be solved"))?;
                    let te = ctx.tangent(ye, end, Some(t)).unwrap_or(t);
                    sig += norm(sub(p3(ye), p3(y)));
                    out.push(ctx.node(sig * dir, ye, end, mul4(te, dir)));
                    break;
                }
                sig += moved;
                last_moved = moved;
                last_duv = duv(y, yn);
                out.push(ctx.node(sig * dir, yn, taun, mul4(tn, dir)));
                y = yn;
                tc = taun;
                t = tn;
                if it <= 3 {
                    h = (hs * 1.5).min(0.05 * scale);
                }
            }
            halves.push(out);
        }
        // nodes from the `a` end to the `b` end, the parameter starting at 0
        let mut nodes: Vec<Node> = halves[0].iter().rev().copied().collect();
        nodes.extend(halves[1].iter().skip(1).copied());
        let s0 = nodes[0].sig;
        for n in &mut nodes {
            n.sig -= s0;
        }
        // an end where the equations degenerate is a cusp of the arc's shadow, where the arc is
        // a contour of this face and the sheet runs into it: its end is the contour's own point
        // (solving for it there is ill-conditioned)
        let m = nodes.len();
        if let Target::Contact { g, cc } = ctx.tgt {
            if cc.face == face {
                for end in [0, m - 1] {
                    if !ctx.regular(nodes[end].y) {
                        let tau = nodes[end].x[2];
                        let uv = cc.eval(g, &sh.fr, tau);
                        nodes[end].x = [uv[0], uv[1], tau];
                        nodes[end].y = [uv[0], uv[1], uv[0], uv[1]];
                    }
                }
            }
        }
        // at an end where the equations degenerate, the tangent from the traced points: the
        // derivative of the cubic through the last four
        if m >= 4 {
            for end in [0, m - 1] {
                if ctx.regular(nodes[end].y) {
                    continue;
                }
                // traced points about a fiftieth of the curve apart (those nearest the end
                // crowd into it, where Newton is least well-conditioned)
                let len = nodes[m - 1].sig;
                let delta = len / 50.0;
                let order: Vec<usize> = if end == 0 {
                    (0..m).collect()
                } else {
                    (0..m).rev().collect()
                };
                let mut ids = [order[0]; 4];
                let mut got = 1;
                for &i in &order[1..] {
                    if got == 4 {
                        break;
                    }
                    if (nodes[i].sig - nodes[ids[got - 1]].sig).abs() >= delta {
                        ids[got] = i;
                        got += 1;
                    }
                }
                if got < 4 {
                    ids = if end == 0 {
                        [0, 1, 2, 3]
                    } else {
                        [m - 1, m - 2, m - 3, m - 4]
                    };
                }
                let ss: Vec<f64> = ids.iter().map(|&i| nodes[i].sig).collect();
                let xs: Vec<[f64; 3]> = ids.iter().map(|&i| nodes[i].x).collect();
                // d/dσ of the Lagrange cubic at ss[0]
                let mut d = [0.0; 3];
                for i in 0..4 {
                    let mut w = 0.0;
                    for j in 0..4 {
                        if j == i {
                            continue;
                        }
                        let mut prod = 1.0 / (ss[i] - ss[j]);
                        for k in 0..4 {
                            if k != i && k != j {
                                prod *= (ss[0] - ss[k]) / (ss[i] - ss[k]);
                            }
                        }
                        w += prod;
                    }
                    d = add(d, mul(xs[i], w));
                }
                let (_, su, sv) = f.d1(nodes[end].x[0], nodes[end].x[1]);
                let sp = norm(add(mul(su, d[0]), mul(sv, d[1])));
                if sp > 0.0 && sp.is_finite() {
                    nodes[end].t = mul(d, 1.0 / sp);
                }
            }
        }
        Ok(SheetCurve {
            face,
            nodes,
            cand: arc.cand,
        })
    }

    /// The curve's parameter range: `[0, length]`.
    pub fn length(&self) -> f64 {
        self.nodes.last().map_or(0.0, |n| n.sig)
    }

    fn ctx<'s, 'a>(&self, sh: &'s Shadow<'a>) -> Result<Ctx<'s, 'a>> {
        Ctx::new(sh, self.face, self.cand)
    }

    /// The point at parameter `w` (`(u, v)`, the 3D point and `τ`): the Hermite interpolant of the
    /// traced points, corrected onto the curve normal to the tangent.
    pub fn at(&self, sh: &Shadow, w: f64) -> Result<(V2, V3, f64)> {
        let ns = &self.nodes;
        let f = &sh.tool.faces[self.face];
        if w <= 0.0 {
            let x = ns[0].x;
            return Ok(([x[0], x[1]], f.point(x[0], x[1]), x[2]));
        }
        if w >= self.length() {
            let x = ns[ns.len() - 1].x;
            return Ok(([x[0], x[1]], f.point(x[0], x[1]), x[2]));
        }
        let ctx = self.ctx(sh)?;
        let k = ns.partition_point(|n| n.sig <= w).clamp(1, ns.len() - 1) - 1;
        let (n0, n1) = (ns[k], ns[k + 1]);
        let hseg = n1.sig - n0.sig;
        let s = ((w - n0.sig) / hseg).clamp(0.0, 1.0);
        let (h00, h10, h01, h11) = (
            2.0 * s * s * s - 3.0 * s * s + 1.0,
            s * s * s - 2.0 * s * s + s,
            -2.0 * s * s * s + 3.0 * s * s,
            s * s * s - s * s,
        );
        // Hermite in the face's parameters, which run smoothly along the curve, and the arc's
        // point between the two traced ones (it runs smoothly too, in its own terms, but its
        // tangent is lost at a cusp end); the corrector holds the point on the plane through the
        // guess normal to the curve's `(u, v)` tangent
        let xh = add(
            add(mul(n0.x, h00), mul(n0.t, h10 * hseg)),
            add(mul(n1.x, h01), mul(n1.t, h11 * hseg)),
        );
        let yp = [
            xh[0],
            xh[1],
            n0.y[2] + s * (n1.y[2] - n0.y[2]),
            n0.y[3] + s * (n1.y[3] - n0.y[3]),
        ];
        let tg = n0.x[2] + s * (n1.x[2] - n0.x[2]);
        let tm = add(mul(n0.t, 1.0 - s), mul(n1.t, s));
        let c = [tm[0], tm[1], 0.0, 0.0];
        let tol = 1e-14 * sh.tool.scale;
        let Some((y, _)) = ctx.correct(yp, c, tol) else {
            if std::env::var_os("OCCT_SWEEP_DEBUG_TRACE").is_some() {
                eprintln!(
                    "at {w} of {}: segment {k}/{} {:?} {:?} -> pred {yp:?} unsolved",
                    self.length(),
                    ns.len(),
                    n0,
                    n1
                );
            }
            return Err(SweepError::Envelope(
                "a point of a sheet curve could not be solved".into(),
            ));
        };
        // the interpolant is close to the curve; a point far from it is on another branch
        let p = f.point(y[0], y[1]);
        if norm(sub(p, f.point(yp[0], yp[1]))) > 0.1 * hseg {
            if std::env::var_os("OCCT_SWEEP_DEBUG_TRACE").is_some() {
                eprintln!(
                    "at {w} of {}: segment {k}/{} {:?} {:?} -> pred {yp:?} got {y:?}",
                    self.length(),
                    ns.len(),
                    n0,
                    n1
                );
            }
            return Err(SweepError::Envelope(
                "a point of a sheet curve fell onto another branch".into(),
            ));
        }
        Ok(([y[0], y[1]], p, ctx.tau_of(y, tg)))
    }

    /// The point where `τ` is `tau` (the curve runs monotonically in `τ`).
    pub fn at_tau(&self, sh: &Shadow, tau: f64) -> Result<(V2, V3)> {
        let ns = &self.nodes;
        let f = &sh.tool.faces[self.face];
        let k = ns.partition_point(|n| n.x[2] <= tau).clamp(1, ns.len() - 1) - 1;
        let (n0, n1) = (ns[k], ns[k + 1]);
        if tau <= ns[0].x[2] {
            let x = ns[0].x;
            return Ok(([x[0], x[1]], f.point(x[0], x[1])));
        }
        if tau >= ns[ns.len() - 1].x[2] {
            let x = ns[ns.len() - 1].x;
            return Ok(([x[0], x[1]], f.point(x[0], x[1])));
        }
        let s = ((tau - n0.x[2]) / (n1.x[2] - n0.x[2]).max(1e-300)).clamp(0.0, 1.0);
        let uv = [
            n0.x[0] + s * (n1.x[0] - n0.x[0]),
            n0.x[1] + s * (n1.x[1] - n0.x[1]),
        ];
        let ctx = self.ctx(sh)?;
        let tol = 1e-14 * sh.tool.scale;
        let uv = ctx
            .correct_held(uv, ctx.target_at(tau), tol)
            .ok_or_else(|| {
                SweepError::Envelope("a point of a sheet curve could not be solved".into())
            })?;
        Ok((uv, f.point(uv[0], uv[1])))
    }

    /// Derivatives by the parameter at the two ends, `(d(u, v), dS)`: fourth-order one-sided
    /// differences of exact points a two-hundredth of the curve apart (the equations' own tangent
    /// is lost at a cusp end, and ill-conditioned near one).
    pub fn end_tangents(&self, sh: &Shadow) -> Result<((V2, V3), (V2, V3))> {
        let len = self.length();
        let h = len / 200.0;
        let one = |at0: f64, dir: f64| -> Result<(V2, V3)> {
            let mut uv = [0.0; 2];
            let mut p = [0.0; 3];
            for (k, c) in [-25.0, 48.0, -36.0, 16.0, -3.0].iter().enumerate() {
                let (q, x, _) = self.at(sh, at0 + dir * h * k as f64)?;
                uv = [uv[0] + c * q[0], uv[1] + c * q[1]];
                p = add(p, mul(x, *c));
            }
            let f = dir / (12.0 * h);
            Ok(([uv[0] * f, uv[1] * f], mul(p, f)))
        };
        Ok((one(0.0, 1.0)?, one(len, -1.0)?))
    }
}

/// The curve's point at `τ = end`, between the traced points `x` (before the end) and `xn`
/// (past it, or turned back from it), each the unknowns and `τ`, and no farther than `reach` in
/// the face's parameters from the guess between them (a solution farther off is the same 3D point
/// in another chart of the face, past a pole or a period, or another branch).
fn end_point(
    ctx: &Ctx,
    x: (Y, f64),
    xn: (Y, f64),
    end: f64,
    tol: f64,
    scale: f64,
    reach: f64,
) -> Option<Y> {
    let w = ((end - x.1) / (xn.1 - x.1)).clamp(0.0, 1.0);
    let w = if w.is_finite() { w } else { 0.5 };
    let guess = [
        x.0[0] + w * (xn.0[0] - x.0[0]),
        x.0[1] + w * (xn.0[1] - x.0[1]),
    ];
    let ab = ctx.target_at(end);
    let within = |uv: &V2| norm2(sub2(*uv, guess)) <= reach;
    let held = ctx.correct_held(guess, ab, tol).filter(within);
    // a fold end: the face's fold point over `γ(end)`, solved exactly
    let seed = held.unwrap_or(guess);
    let at = |uv: V2| [uv[0], uv[1], ab[0], ab[1]];
    if let Some(uv) = fold_point(ctx, end, seed, scale).filter(within) {
        let near = match held {
            Some(h) => {
                let d = norm(sub(ctx.f.point(h[0], h[1]), ctx.f.point(uv[0], uv[1])));
                d <= 1e-6 * scale
            }
            None => true,
        };
        if near {
            return Some(at(uv));
        }
    }
    held.map(at)
}

/// The fold point of the face over `γ(tau)`: `π(S(u, v)) = γ(tau)` with the path tangent to the
/// face, by Levenberg–Marquardt on the three equations.
fn fold_point(ctx: &Ctx, tau: f64, seed: V2, scale: f64) -> Option<V2> {
    let fr = &ctx.sh.fr;
    let f = ctx.f;
    let q = ctx.sh.eval(ctx.cand, tau);
    let res = |uv: V2| -> [f64; 3] {
        let (p, su, sv) = f.d1(uv[0], uv[1]);
        let r = sub2(fr.project(p, ctx.sh.sref).0, q);
        let n = cross(su, sv);
        let vel = fr.velocity(p);
        let g = dot(n, vel) / (norm(n) * norm(vel)).max(1e-300);
        [r[0], r[1], g * scale]
    };
    let mut uv = seed;
    let mut r = res(uv);
    let mut mu = 1e-6;
    let h = 1e-7 * ((f.ub[1] - f.ub[0]).abs() + (f.ub[3] - f.ub[2]).abs()).max(1e-12);
    for _ in 0..200 {
        if norm(r) <= 1e-14 * scale {
            break;
        }
        let ru = res([uv[0] + h, uv[1]]);
        let rv = res([uv[0], uv[1] + h]);
        let ju = mul(sub(ru, r), 1.0 / h);
        let jv = mul(sub(rv, r), 1.0 / h);
        let (a11, a22, a12) = (dot(ju, ju), dot(jv, jv), dot(ju, jv));
        let (g1, g2) = (dot(ju, r), dot(jv, r));
        let mut improved = false;
        for _ in 0..16 {
            let b11 = a11 * (1.0 + mu) + 1e-300;
            let b22 = a22 * (1.0 + mu) + 1e-300;
            let det = b11 * b22 - a12 * a12;
            let nuv = [
                uv[0] - (b22 * g1 - a12 * g2) / det,
                uv[1] - (b11 * g2 - a12 * g1) / det,
            ];
            let nr = res(nuv);
            if norm(nr).is_finite() && norm(nr) < norm(r) {
                uv = nuv;
                r = nr;
                mu = (mu * 0.1).max(1e-15);
                improved = true;
                break;
            }
            mu *= 10.0;
        }
        if !improved {
            break;
        }
    }
    let on = (r[0] * r[0] + r[1] * r[1]).sqrt() <= 1e-12 * scale;
    (on && r[2].abs() <= 1e-8 * scale).then_some(uv)
}

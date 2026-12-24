//! A sheet of the tool over an arc of the shadow arrangement: the curve where one face meets the
//! paths through the arc, `π(S(u, v)) = γ(τ)`, followed by pseudo-arclength continuation in
//! `(u, v, τ)`.
//!
//! Solving that equation for `(u, v)` at a given `τ` is ill-conditioned where the face folds over
//! along the path (where the sheet runs into the face's contour, at a vertex of the arrangement,
//! or into a cusp of the arc's shadow): two sheets meet there, the solution moves like `√τ`, and
//! Newton slides onto the neighbouring sheet. The curve itself is regular there — it is where the
//! face meets the orbit surface over the arc, and the two cross transversally — so it is followed
//! by its own length: the unknowns are `(u, v, τ)`, the two equations `π(S(u, v)) − γ(τ) = 0`
//! (rank 2 unless the arc is tangent to the face's contour, which the arrangement's vertices
//! exclude inside an arc), and each step is corrected on the hyperplane normal to the curve's
//! tangent. The end where `τ` reaches the arc's end is solved exactly: by Newton with `τ` fixed,
//! and at a fold end (where the curve is tangent to the paths, and `τ` alone fixes the point only
//! to second order) as the face's fold point over the arc's end.

use crate::error::{Result, SweepError};
use crate::shadow::{Arc, Shadow};
use crate::tool::FaceGeom;
use crate::v3::*;

/// One traced point: the curve's parameter (3D length from the start), the point `(u, v, τ)`, and
/// the unit tangent there (derivative of `(u, v, τ)` by 3D length).
#[derive(Clone, Copy, Debug)]
struct Node {
    sig: f64,
    x: [f64; 3],
    t: [f64; 3],
}

/// A sheet curve over an arc, from `τ = a` to `τ = b` (`a < b`).
pub(crate) struct SheetCurve {
    pub face: usize,
    nodes: Vec<Node>,
    /// Range of the arc's candidate (the parameter may not leave it).
    crange: (f64, f64),
    cand: usize,
}

struct Ctx<'s, 'a> {
    sh: &'s Shadow<'a>,
    f: &'s FaceGeom,
    cand: usize,
    crange: (f64, f64),
    /// Step for the derivative of `γ`.
    ht: f64,
}

impl Ctx<'_, '_> {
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

    /// The residual `π(S(u, v)) − γ(τ)` and its Jacobian rows (in `du, dv, dτ`), with the 3D
    /// tangent vectors `S_u`, `S_v`.
    fn eval(&self, x: [f64; 3]) -> (V2, [[f64; 3]; 2], V3, V3) {
        let fr = &self.sh.fr;
        let (p, su, sv) = self.f.d1(x[0], x[1]);
        let r = sub2(fr.project(p, self.sh.sref).0, self.sh.eval(self.cand, x[2]));
        let dq = fr.dproject(p);
        let g = self.dgamma(x[2]);
        let j = [
            [dot(dq[0], su), dot(dq[0], sv), -g[0]],
            [dot(dq[1], su), dot(dq[1], sv), -g[1]],
        ];
        (r, j, su, sv)
    }

    /// The unit tangent at `x` (by 3D length), oriented along `along` (or with `τ` increasing).
    fn tangent(&self, x: [f64; 3], along: Option<[f64; 3]>) -> Option<[f64; 3]> {
        let (_, j, su, sv) = self.eval(x);
        let n = cross(j[0], j[1]);
        if norm(n).is_nan() || norm(n) <= 0.0 {
            return None;
        }
        let speed = norm(add(mul(su, n[0]), mul(sv, n[1])));
        if !speed.is_finite() || speed <= 0.0 {
            return None;
        }
        let mut t = mul(n, 1.0 / speed);
        let flip = match along {
            Some(a) => dot(t, a) < 0.0,
            None => t[2] < 0.0,
        };
        if flip {
            t = mul(t, -1.0);
        }
        Some(t)
    }

    /// Whether the equations determine the tangent well at `x`.
    fn regular(&self, x: [f64; 3]) -> bool {
        let (_, j, _, _) = self.eval(x);
        let n = cross(j[0], j[1]);
        norm(n) > 1e-6 * norm(j[0]) * norm(j[1])
    }

    /// Newton on `F = 0` and one more equation `c · x = c · x0` (a hyperplane through `x0`):
    /// the solution and the iterations it took.
    fn correct(&self, x0: [f64; 3], c: [f64; 3], tol: f64) -> Option<([f64; 3], usize)> {
        let mut x = x0;
        let rhs_c = dot(c, x0);
        let mut best = f64::INFINITY;
        let mut stall = 0;
        for it in 0..100 {
            let (r, j, _, _) = self.eval(x);
            let rn = norm2(r);
            if !rn.is_finite() {
                return None;
            }
            if rn <= tol && it > 0 {
                return Some((x, it));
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
            let rc = dot(c, x) - rhs_c;
            if std::env::var_os("OCCT_SWEEP_DEBUG_NEWTON").is_some() {
                eprintln!("  newton {it} x {x:?} r {rn:.3e} rc {rc:.3e}");
            }
            let dx = solve3([j[0], j[1], c], [-r[0], -r[1], -rc])?;
            x = add(x, dx);
        }
        let (r, _, _, _) = self.eval(x);
        (norm2(r) <= 100.0 * tol).then_some((x, 100))
    }
}

/// Solve the 3×3 system `m x = b` (rows of `m`) by Cramer's rule with a conditioning check.
fn solve3(m: [[f64; 3]; 3], b: [f64; 3]) -> Option<[f64; 3]> {
    let det = dot(m[0], cross(m[1], m[2]));
    let scale = norm(m[0]) * norm(m[1]) * norm(m[2]);
    if det.is_nan() || det.abs() <= 1e-14 * scale {
        return None;
    }
    let c0 = cross(m[1], m[2]);
    let c1 = cross(m[2], m[0]);
    let c2 = cross(m[0], m[1]);
    // x = (b0 c0 + b1 c1 + b2 c2) / det  (the inverse's columns are the cofactor rows)
    Some(mul(
        add(add(mul(c0, b[0]), mul(c1, b[1])), mul(c2, b[2])),
        1.0 / det,
    ))
}

impl SheetCurve {
    /// Follow the sheet of face `face` over `arc` through the seed `(uv, τ)` (on the sheet, from
    /// the arc's probe) out to both ends of the arc.
    pub fn trace(sh: &Shadow, arc: &Arc, face: usize, uv: V2, tau: f64) -> Result<SheetCurve> {
        let f = &sh.tool.faces[face];
        let crange = sh.cands[arc.cand].range();
        let crange = (crange.0.min(crange.1), crange.0.max(crange.1));
        let (a, b) = (arc.s0.min(arc.s1), arc.s0.max(arc.s1));
        let ctx = Ctx {
            sh,
            f,
            cand: arc.cand,
            crange,
            ht: 1e-6 * (crange.1 - crange.0).max(1e-300),
        };
        let scale = sh.tool.scale;
        let tol = 1e-14 * scale;
        let fail =
            |why: &str| SweepError::Envelope(format!("a sheet of the tool over an arc: {why}"));
        // the seed, corrected with τ held
        let (x0, _) = ctx
            .correct([uv[0], uv[1], tau], [0.0, 0.0, 1.0], tol)
            .ok_or_else(|| fail("the seed is not on the sheet"))?;
        let t0 = ctx
            .tangent(x0, None)
            .ok_or_else(|| fail("the sheet is tangent to the arc's paths"))?;
        let mut halves: Vec<Vec<Node>> = Vec::new();
        for (dir, end) in [(-1.0, a), (1.0, b)] {
            let mut out = vec![Node {
                sig: 0.0,
                x: x0,
                t: t0,
            }];
            let mut x = x0;
            let mut t = mul(t0, dir);
            // first step: a fraction of the chord to the end's lift-free estimate
            let mut h = {
                let q0 = sh.eval(arc.cand, x0[2]);
                let q1 = sh.eval(arc.cand, end);
                (norm2(sub2(q1, q0)) / 16.0).clamp(1e-6 * scale, 0.05 * scale)
            };
            let hmin = 1e-10 * scale;
            let mut sig = 0.0;
            let mut steps = 0usize;
            let mut stuck = false;
            let mut last_moved = h;
            loop {
                steps += 1;
                if steps > 20000 {
                    return Err(fail("too many steps"));
                }
                if (end - x[2]) * dir <= 0.0 {
                    break;
                }
                // approach the end in steps no longer than half the way left to it (at the end
                // the curve may meet another branch of the solutions: the arc's own contour at a
                // cusp, or the neighbouring sheet at a fold)
                let left = (end - x[2]) / t[2];
                let near_end = left.is_nan() || left <= 1e-7 * scale || stuck;
                if near_end {
                    // close enough (or no longer advancing near a cusp of the arc, where the
                    // equations degenerate): the end itself, if it continues the curve
                    if let Some(xe) = end_point(&ctx, x, x, end, tol, scale) {
                        let pe = f.point(xe[0], xe[1]);
                        let pl = f.point(x[0], x[1]);
                        let gap = norm(sub(pe, pl));
                        if gap <= (4.0 * last_moved).max(1e-6 * scale) {
                            let te = ctx.tangent(xe, Some(t)).unwrap_or(t);
                            sig += gap;
                            out.push(Node {
                                sig: sig * dir,
                                x: xe,
                                t: mul(te, dir),
                            });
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
                let xp = add(x, mul(t, hs));
                let step = ctx
                    .correct(xp, [t[0], t[1], 0.0], tol)
                    .and_then(|(xn, it)| {
                        let tn = ctx.tangent(xn, Some(t))?;
                        // one sheet, smoothly: the tangent turns little and the corrector moved little
                        // (the turn of the 3D tangent: `τ` runs at the speed of the arc's own
                        // parametrization, which need not be smooth)
                        let d3 = |x: [f64; 3], t: [f64; 3]| {
                            let (_, su, sv) = f.d1(x[0], x[1]);
                            add(mul(su, t[0]), mul(sv, t[1]))
                        };
                        let turn = dot(d3(xn, tn), d3(x, t)).clamp(-1.0, 1.0).acos();
                        let pn = f.point(xn[0], xn[1]);
                        let pp = f.point(x[0], x[1]);
                        let moved = norm(sub(pn, pp));
                        (turn < 0.15 && moved < 2.0 * hs && moved > 0.25 * hs)
                            .then_some((xn, tn, it, moved))
                    });
                if std::env::var_os("OCCT_SWEEP_DEBUG_TRACE").is_some() {
                    let raw = ctx.correct(xp, [t[0], t[1], 0.0], tol);
                    eprintln!(
                        "trace dir {dir} h {hs:.3e} x {x:?} t {t:?} -> {:?} ok {}",
                        raw,
                        step.is_some()
                    );
                }
                let Some((xn, tn, it, moved)) = step else {
                    h = 0.5 * hs;
                    if h < hmin {
                        stuck = true;
                    }
                    continue;
                };
                let past = (xn[2] - end) * dir >= 0.0;
                let back = tn[2] * dir <= 0.0;
                if past || back {
                    // the end of the arc lies between x and xn (or the curve turns back there,
                    // at a fold on the arc's end): solve it
                    let xe = end_point(&ctx, x, xn, end, tol, scale)
                        .ok_or_else(|| fail("its end on the arc's end could not be solved"))?;
                    let te = ctx.tangent(xe, Some(t)).unwrap_or(t);
                    let pe = f.point(xe[0], xe[1]);
                    let pl = f.point(x[0], x[1]);
                    sig += norm(sub(pe, pl));
                    out.push(Node {
                        sig: sig * dir,
                        x: xe,
                        t: mul(te, dir),
                    });
                    break;
                }
                sig += moved;
                last_moved = moved;
                out.push(Node {
                    sig: sig * dir,
                    x: xn,
                    t: mul(tn, dir),
                });
                x = xn;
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
        if let crate::shadow::Cand::Contact { curve, .. } = sh.cands[arc.cand] {
            let cc = &sh.curves[curve];
            if cc.face == face {
                for end in [0, m - 1] {
                    if !ctx.regular(nodes[end].x) {
                        let tau = nodes[end].x[2];
                        let uv = cc.eval(f, &sh.fr, tau);
                        nodes[end].x = [uv[0], uv[1], tau];
                    }
                }
            }
        }
        // at an end where the equations degenerate, the tangent from the traced points: the
        // derivative of the cubic through the last four
        if m >= 4 {
            for end in [0, m - 1] {
                if ctx.regular(nodes[end].x) {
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
            crange,
            cand: arc.cand,
        })
    }

    /// The curve's parameter range: `[0, length]`.
    pub fn length(&self) -> f64 {
        self.nodes.last().map_or(0.0, |n| n.sig)
    }

    fn ctx<'s, 'a>(&self, sh: &'s Shadow<'a>) -> Ctx<'s, 'a> {
        Ctx {
            sh,
            f: &sh.tool.faces[self.face],
            cand: self.cand,
            crange: self.crange,
            ht: 1e-6 * (self.crange.1 - self.crange.0).max(1e-300),
        }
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
        // Hermite in the face's parameters, which run smoothly along the curve; `τ` runs at the
        // speed of the arc's parametrization, which need not be smooth, so it is only guessed
        // and left free to the corrector, which holds the point on the plane through the guess
        // normal to the curve's `(u, v)` tangent
        let xh = add(
            add(mul(n0.x, h00), mul(n0.t, h10 * hseg)),
            add(mul(n1.x, h01), mul(n1.t, h11 * hseg)),
        );
        // `τ` of the arc's point nearest the guess's shadow, between the two traced points
        let (tlo, thi) = (n0.x[2].min(n1.x[2]), n0.x[2].max(n1.x[2]));
        let q = sh.fr.project(f.point(xh[0], xh[1]), sh.sref).0;
        let d = |t: f64| dist2(sh.eval(self.cand, t), q);
        let (mut lo, mut hi) = (tlo, thi);
        let g = 0.5 * (5f64.sqrt() - 1.0);
        for _ in 0..80 {
            let (a, b) = (hi - g * (hi - lo), lo + g * (hi - lo));
            if d(a) < d(b) {
                hi = b;
            } else {
                lo = a;
            }
        }
        let xp = [xh[0], xh[1], 0.5 * (lo + hi)];
        let tm = add(mul(n0.t, 1.0 - s), mul(n1.t, s));
        let c = [tm[0], tm[1], 0.0];
        let tol = 1e-14 * sh.tool.scale;
        let Some((x, _)) = self.ctx(sh).correct(xp, c, tol) else {
            if std::env::var_os("OCCT_SWEEP_DEBUG_TRACE").is_some() {
                eprintln!(
                    "at {w} of {}: segment {k}/{} {:?} {:?} -> pred {xp:?} unsolved",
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
        let p = f.point(x[0], x[1]);
        if norm(sub(p, f.point(xp[0], xp[1]))) > 0.1 * hseg {
            if std::env::var_os("OCCT_SWEEP_DEBUG_TRACE").is_some() {
                eprintln!(
                    "at {w} of {}: segment {k}/{} {:?} {:?} -> pred {xp:?} got {x:?}",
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
        Ok(([x[0], x[1]], p, x[2]))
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
        let xp = add(mul(n0.x, 1.0 - s), mul(n1.x, s));
        let xp = [xp[0], xp[1], tau];
        let tol = 1e-14 * sh.tool.scale;
        let (x, _) = self
            .ctx(sh)
            .correct(xp, [0.0, 0.0, 1.0], tol)
            .ok_or_else(|| {
                SweepError::Envelope("a point of a sheet curve could not be solved".into())
            })?;
        Ok(([x[0], x[1]], f.point(x[0], x[1])))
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
/// (past it, or turned back from it).
fn end_point(
    ctx: &Ctx,
    x: [f64; 3],
    xn: [f64; 3],
    end: f64,
    tol: f64,
    scale: f64,
) -> Option<[f64; 3]> {
    let w = ((end - x[2]) / (xn[2] - x[2])).clamp(0.0, 1.0);
    let w = if w.is_finite() { w } else { 0.5 };
    let guess = [x[0] + w * (xn[0] - x[0]), x[1] + w * (xn[1] - x[1]), end];
    let held = ctx.correct(guess, [0.0, 0.0, 1.0], tol).map(|r| r.0);
    // a fold end: the face's fold point over `γ(end)`, solved exactly
    let seed = held.unwrap_or(guess);
    if let Some(uv) = fold_point(ctx, end, [seed[0], seed[1]], scale) {
        let xf = [uv[0], uv[1], end];
        let near = match held {
            Some(h) => {
                let d = norm(sub(ctx.f.point(h[0], h[1]), ctx.f.point(uv[0], uv[1])));
                d <= 1e-6 * scale
            }
            None => true,
        };
        if near {
            return Some(xf);
        }
    }
    held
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

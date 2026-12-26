//! Where the raw boundary crosses itself: every curve along which two of its patches (or one
//! patch with itself) meet, traced exactly.
//!
//! Seeds come from intersecting the triangles of a fine mesh of the raw boundary (triangles
//! that share a vertex, glued ones included, are neighbours and not intersected). From each
//! seed, Newton's method finds an exact point (the patches agree to 1e-12 of the size); a march
//! along `n_a × n_b`, corrected by Newton at every step, follows the curve in the four
//! parameters of the pair until it closes or leaves a patch, where its end is solved exactly on
//! the patch's side. Seeds near a traced curve are spent. A seed that converges onto a glue
//! (both parameter points the same point of the raw boundary) is no crossing. Two patches that
//! meet at a small angle are traced like any others, but an error ε in either moves their
//! crossing by about ε / sin of the angle: there every node is solved down to the evaluation
//! noise and its place in space certified to 2e-9 of the size from the measured sensitivity, or
//! the crossing is refused (two patches tangent along a curve cannot be certified).

use crate::motion::{add, cross, dot, norm, scale, sub, unit, V3};
use crate::patch::{derivs, Glue, Mesh, RawShell, Side};
use std::collections::HashMap;

/// An exact curve along which patch `pa` (parameters `q[0..2]`) meets patch `pb` (`q[2..4]`).
#[derive(Clone, Debug)]
pub struct Traced {
    pub pa: usize,
    pub pb: usize,
    /// exact points (raw parameters), in order
    pub q: Vec<[f64; 4]>,
    /// cumulative 3D arc length at each point
    pub arc: Vec<f64>,
    pub closed: bool,
    /// per point: continued by a polynomial near a tangential end rather than solved; the
    /// curve between two such points (or one and its solved neighbour) is not refined
    pub soft: Vec<bool>,
    /// second derivatives of the guiding cubic spline at the points
    pub m2: Vec<[f64; 4]>,
    /// where the crossing goes on as another traced curve across a glue (filled by
    /// [`trace_all`]): the trace's events, not a proximity guess
    pub joins: Vec<Join>,
}

/// End `end` (0 first, 1 last) of a curve is end `other_end` of curve `curve`: the crossing left
/// one of its patches across a glue there and goes on in the patch glued beyond. `swap` when the
/// other curve's patches are in the other order (its side 0 is this curve's side 1).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Join {
    pub end: usize,
    pub curve: usize,
    pub other_end: usize,
    pub swap: bool,
}

pub(crate) struct Pair<'a> {
    pub shell: &'a RawShell<'a>,
    pub pa: usize,
    pub pb: usize,
}

impl Pair<'_> {
    /// Whether patch `b` crosses patch `a` at `q`: the signed distance from `a`'s points a
    /// little way round `q` (along both parameters, both ways) to `b`. `Some(true)` when two of
    /// them resolvably differ in sign, `Some(false)` when all resolvable ones agree (at least
    /// two), `None` when it cannot be told.
    pub fn changes_side(&self, q: &[f64; 4]) -> Option<bool> {
        let (pa, pb) = (&*self.shell.patches[self.pa], &*self.shell.patches[self.pb]);
        let (da, db) = (self.da(), self.db());
        let tol = 1e-10 * self.shell.size;
        let mut signs = Vec::new();
        for (axis, sgn) in [(0, 1.0), (0, -1.0), (1, 1.0), (1, -1.0)] {
            let mut ua = [q[0], q[1]];
            let (lo, hi) = (da[2 * axis], da[2 * axis + 1]);
            ua[axis] += sgn * 0.02 * (hi - lo);
            if ua[axis] < lo || ua[axis] > hi {
                continue;
            }
            let y = pa.eval(ua[0], ua[1]);
            // the foot on b by Gauss–Newton from b's point of the seed
            let mut ub = [q[2], q[3]];
            let mut ok = false;
            for _ in 0..40 {
                let (bu, bv) = derivs(pb, ub[0], ub[1]);
                let r = sub(y, pb.eval(ub[0], ub[1]));
                let (a, b, c) = (dot(bu, bu), dot(bu, bv), dot(bv, bv));
                let det = a * c - b * b;
                if det.is_nan() || det <= 0.0 {
                    break;
                }
                let (ru, rv) = (dot(bu, r), dot(bv, r));
                let (du, dv) = ((c * ru - b * rv) / det, (a * rv - b * ru) / det);
                ub = [ub[0] + du, ub[1] + dv];
                if (du / (db[1] - db[0])).abs() + (dv / (db[3] - db[2])).abs() < 1e-14 {
                    ok = true;
                    break;
                }
            }
            if !ok || ub[0] < db[0] || ub[0] > db[1] || ub[1] < db[2] || ub[1] > db[3] {
                continue;
            }
            let (bu, bv) = derivs(pb, ub[0], ub[1]);
            let n = cross(bu, bv);
            let ln = norm(n);
            if ln.is_nan() || ln <= 0.0 {
                continue;
            }
            let dist = dot(sub(y, pb.eval(ub[0], ub[1])), n) / ln;
            if dist.abs() > tol {
                signs.push(dist > 0.0);
            }
        }
        if signs.iter().any(|&x| x) && signs.iter().any(|&x| !x) {
            Some(true)
        } else if signs.len() >= 2 {
            Some(false)
        } else {
            None
        }
    }

    fn da(&self) -> [f64; 4] {
        self.shell.patches[self.pa].domain()
    }
    fn db(&self) -> [f64; 4] {
        self.shell.patches[self.pb].domain()
    }
    /// scale of each parameter (domain extents)
    pub fn scales(&self) -> [f64; 4] {
        let a = self.da();
        let b = self.db();
        [a[1] - a[0], a[3] - a[2], b[1] - b[0], b[3] - b[2]]
    }
    pub fn fa(&self, q: &[f64; 4]) -> V3 {
        self.shell.patches[self.pa].eval(q[0], q[1])
    }
    pub fn fb(&self, q: &[f64; 4]) -> V3 {
        self.shell.patches[self.pb].eval(q[2], q[3])
    }
    fn residual(&self, q: &[f64; 4]) -> V3 {
        sub(self.fa(q), self.fb(q))
    }
    /// 3×4 Jacobian of F_a(a) − F_b(b), columns in raw parameters.
    fn jac(&self, q: &[f64; 4]) -> [V3; 4] {
        let (au, av) = derivs(&*self.shell.patches[self.pa], q[0], q[1]);
        let (bu, bv) = derivs(&*self.shell.patches[self.pb], q[2], q[3]);
        [au, av, scale(bu, -1.0), scale(bv, -1.0)]
    }
    /// Whether `q` lies inside both domains (with a relative slack).
    fn inside(&self, q: &[f64; 4], slack: f64) -> bool {
        let a = self.da();
        let b = self.db();
        let s = self.scales();
        q[0] >= a[0] - slack * s[0]
            && q[0] <= a[1] + slack * s[0]
            && q[1] >= a[2] - slack * s[1]
            && q[1] <= a[3] + slack * s[1]
            && q[2] >= b[0] - slack * s[2]
            && q[2] <= b[1] + slack * s[2]
            && q[3] >= b[2] - slack * s[3]
            && q[3] <= b[3] + slack * s[3]
    }

    /// How far (normalised parameters) the solution of the crossing equations with the extra
    /// row `w` moves per unit of error in evaluating F_a − F_b: the norm of the inverse
    /// linearisation's first three columns.
    fn sensitivity(&self, q: &[f64; 4], w: [f64; 4]) -> f64 {
        let s = self.scales();
        let j = self.jac(q);
        let jn: [V3; 4] = [scale(j[0], s[0]), scale(j[1], s[1]), scale(j[2], s[2]), scale(j[3], s[3])];
        let mut total = 0.0;
        for e in 0..3 {
            let mut m = [[0.0; 5]; 4];
            for (i, mi) in m.iter_mut().enumerate().take(3) {
                for k in 0..4 {
                    mi[k] = jn[k][i];
                }
                mi[4] = if i == e { 1.0 } else { 0.0 };
            }
            m[3][..4].copy_from_slice(&w);
            match solve4(m) {
                Some(x) => total += x.iter().map(|v| v * v).sum::<f64>(),
                None => return f64::INFINITY,
            }
        }
        total.sqrt()
    }

    /// How far in space the solution's two images move per unit change of the residual (the
    /// larger of the two): what an error in `F_a − F_b` costs where it matters. Next to a
    /// cuspidal edge or a swallowtail's tip the parameters are ill-determined along the
    /// direction the patch's derivative nearly loses, while the point in space is not.
    fn space_sensitivity(&self, q: &[f64; 4], w: [f64; 4]) -> f64 {
        let s = self.scales();
        let j = self.jac(q);
        let jn: [V3; 4] = [scale(j[0], s[0]), scale(j[1], s[1]), scale(j[2], s[2]), scale(j[3], s[3])];
        let (mut ta, mut tb) = (0.0, 0.0);
        for e in 0..3 {
            let mut m = [[0.0; 5]; 4];
            for (i, mi) in m.iter_mut().enumerate().take(3) {
                for k in 0..4 {
                    mi[k] = jn[k][i];
                }
                mi[4] = if i == e { 1.0 } else { 0.0 };
            }
            m[3][..4].copy_from_slice(&w);
            match solve4(m) {
                Some(x) => {
                    let va = add(scale(jn[0], x[0]), scale(jn[1], x[1]));
                    let vb = add(scale(jn[2], x[2]), scale(jn[3], x[3]));
                    ta += dot(va, va);
                    tb += dot(vb, vb);
                }
                None => return f64::INFINITY,
            }
        }
        ta.max(tb).sqrt()
    }

    /// Newton with three equations F_a − F_b = 0 and a fourth `row · (q − q0) = rhs` (in
    /// normalised parameters); `row = None` takes the least-norm step instead.
    pub fn newton(&self, q0: [f64; 4], row: Option<([f64; 4], [f64; 4])>, tol: f64) -> Option<[f64; 4]> {
        let s = self.scales();
        let mut q = q0;
        for _ in 0..40 {
            let r = self.residual(&q);
            let c4 = row.map(|(w, qq)| (0..4).map(|k| w[k] * (q[k] - qq[k]) / s[k]).sum::<f64>());
            if norm(r) <= tol && c4.is_none_or(|c| c.abs() <= 1e-14) {
                return Some(q);
            }
            let j = self.jac(&q);
            // normalised Jacobian columns
            let jn: [V3; 4] = [scale(j[0], s[0]), scale(j[1], s[1]), scale(j[2], s[2]), scale(j[3], s[3])];
            let dx: [f64; 4] = match row {
                Some((w, _)) => {
                    let mut m = [[0.0; 5]; 4];
                    for (i, mi) in m.iter_mut().enumerate().take(3) {
                        for k in 0..4 {
                            mi[k] = jn[k][i];
                        }
                        mi[4] = -r[i];
                    }
                    m[3][..4].copy_from_slice(&w);
                    m[3][4] = -c4.unwrap();
                    solve4(m)?
                }
                None => {
                    // least norm: dx = Jᵀ (J Jᵀ)⁻¹ (−r)
                    let mut a = [[0.0; 3]; 3];
                    for (i, ai) in a.iter_mut().enumerate() {
                        for (k, aik) in ai.iter_mut().enumerate() {
                            *aik = (0..4).map(|c| jn[c][i] * jn[c][k]).sum();
                        }
                    }
                    let y = solve3(a, [-r[0], -r[1], -r[2]])?;
                    let mut d = [0.0; 4];
                    for (c, dc) in d.iter_mut().enumerate() {
                        *dc = (0..3).map(|i| jn[c][i] * y[i]).sum();
                    }
                    d
                }
            };
            let step: f64 = dx.iter().map(|x| x * x).sum::<f64>().sqrt();
            if !step.is_finite() || step > 0.2 {
                return None;
            }
            for k in 0..4 {
                q[k] += dx[k] * s[k];
            }
        }
        let r = self.residual(&q);
        (norm(r) <= tol * 10.0).then_some(q)
    }

    /// Newton steps on the crossing equations with the extra row `w · (q − q0) = 0` (normalised)
    /// from `q0`, for as long as they shrink the residual: the most accurate solution the
    /// evaluation allows. Returns it and its residual.
    fn polish(&self, q0: [f64; 4], w: [f64; 4]) -> ([f64; 4], f64) {
        let s = self.scales();
        let mut best = (q0, norm(self.residual(&q0)));
        let mut q = q0;
        for _ in 0..12 {
            let r = self.residual(&q);
            let c4 = (0..4).map(|k| w[k] * (q[k] - q0[k]) / s[k]).sum::<f64>();
            let j = self.jac(&q);
            let mut m = [[0.0; 5]; 4];
            for (i, mi) in m.iter_mut().enumerate().take(3) {
                for k in 0..4 {
                    mi[k] = j[k][i] * s[k];
                }
                mi[4] = -r[i];
            }
            m[3][..4].copy_from_slice(&w);
            m[3][4] = -c4;
            let Some(dx) = solve4(m) else { break };
            for k in 0..4 {
                q[k] += dx[k] * s[k];
            }
            let rn = norm(self.residual(&q));
            if rn.is_nan() || rn >= best.1 {
                break;
            }
            best = (q, rn);
        }
        best
    }

    /// The curve's tangent in normalised parameter space (unit), and the 3D tangent.
    pub fn tangent(&self, q: &[f64; 4]) -> Option<([f64; 4], V3, f64)> {
        let s = self.scales();
        let j = self.jac(q);
        // the sheets' normals, exact where the patches know them (on a cuspidal edge too)
        let line = |p: usize, u: f64, v: f64, a: V3, b: V3| {
            self.shell.patches[p].normal_line(u, v).unwrap_or_else(|| {
                let n = cross(a, b);
                scale(n, 1.0 / norm(n).max(1e-300))
            })
        };
        let na = line(self.pa, q[0], q[1], j[0], j[1]);
        let nb = line(self.pb, q[2], q[3], j[2], j[3]);
        let t3 = cross(na, nb);
        let sin = norm(t3);
        // the curve's direction in the (normalised) parameters: the null vector of the
        // normalised 3×4 Jacobian, by its signed 3×3 minors (well defined while the Jacobian has
        // rank 3, as it has where one sheet is singular and the other crosses it)
        let jn: [V3; 4] = [scale(j[0], s[0]), scale(j[1], s[1]), scale(j[2], s[2]), scale(j[3], s[3])];
        let det3 = |a: V3, b: V3, c: V3| dot(a, cross(b, c));
        let mut tq = [
            det3(jn[1], jn[2], jn[3]),
            -det3(jn[0], jn[2], jn[3]),
            det3(jn[0], jn[1], jn[3]),
            -det3(jn[0], jn[1], jn[2]),
        ];
        let l: f64 = tq.iter().map(|x| x * x).sum::<f64>().sqrt();
        let scale_j: f64 = jn.iter().map(|c| norm(*c)).fold(0.0, f64::max);
        if l <= 1e-14 * scale_j.powi(3) {
            return None;
        }
        for x in &mut tq {
            *x /= l;
        }
        // its sense: along the crossing's direction in space where the curve moves in space
        let vel = [
            (0..2).map(|k| jn[k][0] * tq[k]).sum::<f64>(),
            (0..2).map(|k| jn[k][1] * tq[k]).sum::<f64>(),
            (0..2).map(|k| jn[k][2] * tq[k]).sum::<f64>(),
        ];
        let t3u = if sin > 0.0 { scale(t3, 1.0 / sin) } else { unit(vel) };
        if dot(vel, t3u) < 0.0 {
            for x in &mut tq {
                *x = -*x;
            }
        }
        Some((tq, t3u, sin))
    }
}

fn solve3(mut a: [[f64; 3]; 3], mut b: [f64; 3]) -> Option<[f64; 3]> {
    for c in 0..3 {
        let p = (c..3).max_by(|&i, &j| a[i][c].abs().total_cmp(&a[j][c].abs()))?;
        if a[p][c].abs() < 1e-300 {
            return None;
        }
        a.swap(c, p);
        b.swap(c, p);
        for r in c + 1..3 {
            let f = a[r][c] / a[c][c];
            for k in c..3 {
                a[r][k] -= f * a[c][k];
            }
            b[r] -= f * b[c];
        }
    }
    let mut x = [0.0; 3];
    for c in (0..3).rev() {
        x[c] = (b[c] - (c + 1..3).map(|k| a[c][k] * x[k]).sum::<f64>()) / a[c][c];
    }
    Some(x)
}

fn solve4(mut m: [[f64; 5]; 4]) -> Option<[f64; 4]> {
    for c in 0..4 {
        let p = (c..4).max_by(|&i, &j| m[i][c].abs().total_cmp(&m[j][c].abs()))?;
        if m[p][c].abs() < 1e-300 {
            return None;
        }
        m.swap(c, p);
        for r in c + 1..4 {
            let f = m[r][c] / m[c][c];
            for k in c..5 {
                m[r][k] -= f * m[c][k];
            }
        }
    }
    let mut x = [0.0; 4];
    for c in (0..4).rev() {
        x[c] = (m[c][4] - (c + 1..4).map(|k| m[c][k] * x[k]).sum::<f64>()) / m[c][c];
    }
    Some(x)
}

/// Least squares `[a b] x = t`.
fn lsq2(a: V3, b: V3, t: V3) -> Option<[f64; 2]> {
    let (aa, ab, bb) = (dot(a, a), dot(a, b), dot(b, b));
    let det = aa * bb - ab * ab;
    if det.abs() < 1e-300 {
        return None;
    }
    let (at, bt) = (dot(a, t), dot(b, t));
    Some([(bb * at - ab * bt) / det, (aa * bt - ab * at) / det])
}

/// Intersection segment of two triangles, with each end's barycentric weights in both.
#[allow(clippy::type_complexity)]
fn tri_tri(p: [V3; 3], q: [V3; 3]) -> Option<([[f64; 3]; 2], [[f64; 3]; 2], [V3; 2])> {
    let np = cross(sub(p[1], p[0]), sub(p[2], p[0]));
    let nq = cross(sub(q[1], q[0]), sub(q[2], q[0]));
    let dq: Vec<f64> = q.iter().map(|x| dot(np, sub(*x, p[0]))).collect();
    let dp: Vec<f64> = p.iter().map(|x| dot(nq, sub(*x, q[0]))).collect();
    if (dq.iter().all(|&d| d > 0.0) || dq.iter().all(|&d| d < 0.0))
        || (dp.iter().all(|&d| d > 0.0) || dp.iter().all(|&d| d < 0.0))
    {
        return None;
    }
    let l = cross(np, nq);
    if norm(l) < 1e-30 {
        return None; // coplanar: no transversal crossing
    }
    // where the edges of a triangle cross the other's plane: points and barycentrics
    let crossings = |t: &[V3; 3], d: &[f64]| -> Vec<(V3, [f64; 3])> {
        let mut out = Vec::new();
        for i in 0..3 {
            let j = (i + 1) % 3;
            if (d[i] > 0.0) != (d[j] > 0.0) || d[i] == 0.0 {
                if d[i] == d[j] {
                    continue;
                }
                let s = d[i] / (d[i] - d[j]);
                if !(0.0..=1.0).contains(&s) {
                    continue;
                }
                let mut w = [0.0; 3];
                w[i] = 1.0 - s;
                w[j] = s;
                out.push((
                    [
                        t[i][0] + (t[j][0] - t[i][0]) * s,
                        t[i][1] + (t[j][1] - t[i][1]) * s,
                        t[i][2] + (t[j][2] - t[i][2]) * s,
                    ],
                    w,
                ));
            }
        }
        out
    };
    let cp = crossings(&p, &dp);
    let cq = crossings(&q, &dq);
    if cp.len() < 2 || cq.len() < 2 {
        return None;
    }
    let proj = |x: V3| dot(l, x);
    let (mut a0, mut a1) = (cp[0], cp[1]);
    if proj(a0.0) > proj(a1.0) {
        std::mem::swap(&mut a0, &mut a1);
    }
    let (mut b0, mut b1) = (cq[0], cq[1]);
    if proj(b0.0) > proj(b1.0) {
        std::mem::swap(&mut b0, &mut b1);
    }
    let lo = proj(a0.0).max(proj(b0.0));
    let hi = proj(a1.0).min(proj(b1.0));
    if lo > hi {
        return None;
    }
    let bary = |t: &[V3; 3], x: V3| -> [f64; 3] {
        let e1 = sub(t[1], t[0]);
        let e2 = sub(t[2], t[0]);
        let w = lsq2(e1, e2, sub(x, t[0])).unwrap_or([0.0, 0.0]);
        [1.0 - w[0] - w[1], w[0], w[1]]
    };
    let pick = |lo_end: bool| -> (V3, [f64; 3], [f64; 3]) {
        let (pa, pb) = if lo_end { (a0, b0) } else { (a1, b1) };
        let use_a = if lo_end { proj(pa.0) >= proj(pb.0) } else { proj(pa.0) <= proj(pb.0) };
        if use_a {
            (pa.0, pa.1, bary(&q, pa.0))
        } else {
            (pb.0, bary(&p, pb.0), pb.1)
        }
    };
    let e0 = pick(true);
    let e1 = pick(false);
    Some(([e0.1, e1.1], [e0.2, e1.2], [e0.0, e1.0]))
}

fn on_side(d: [f64; 4], u: f64, v: f64, tol: f64) -> Vec<(Side, f64)> {
    let mut s = Vec::new();
    let (su, sv) = (d[1] - d[0], d[3] - d[2]);
    if (u - d[0]).abs() <= tol * su {
        s.push((Side::U0, (v - d[2]) / sv));
    }
    if (u - d[1]).abs() <= tol * su {
        s.push((Side::U1, (v - d[2]) / sv));
    }
    if (v - d[2]).abs() <= tol * sv {
        s.push((Side::V0, (u - d[0]) / su));
    }
    if (v - d[3]).abs() <= tol * sv {
        s.push((Side::V1, (u - d[0]) / su));
    }
    s
}

/// Whether (pa, a) and (pb, b) are the same point of the raw boundary (equal, or glued).
pub(crate) fn same_point(shell: &RawShell, glue: &[Glue], pa: usize, a: [f64; 2], pb: usize, b: [f64; 2], tol: f64) -> bool {
    let da = shell.patches[pa].domain();
    let db = shell.patches[pb].domain();
    if pa == pb && ((a[0] - b[0]) / (da[1] - da[0])).abs() <= tol && ((a[1] - b[1]) / (da[3] - da[2])).abs() <= tol {
        return true;
    }
    for (sa, fa) in on_side(da, a[0], a[1], tol) {
        for (sb, fb) in on_side(db, b[0], b[1], tol) {
            for g in glue {
                let m = (g.pa == pa && g.a == sa && g.pb == pb && g.b == sb)
                    || (g.pb == pa && g.b == sa && g.pa == pb && g.a == sb);
                if m {
                    let f = if g.flip { 1.0 - fb } else { fb };
                    if (fa - f).abs() <= tol {
                        return true;
                    }
                }
            }
        }
    }
    false
}

/// How far apart (normalised parameters, through the identity or a glue) the two parameter
/// points of a crossing are as points of the raw boundary, and their common point if snapped.
pub(crate) fn fold_gap(shell: &RawShell, pa: usize, a: &[f64], pb: usize, b: &[f64]) -> (f64, [f64; 4]) {
    let da = shell.patches[pa].domain();
    let db = shell.patches[pb].domain();
    let na = [(a[0] - da[0]) / (da[1] - da[0]), (a[1] - da[2]) / (da[3] - da[2])];
    let nb = [(b[0] - db[0]) / (db[1] - db[0]), (b[1] - db[2]) / (db[3] - db[2])];
    let mut best = (f64::INFINITY, [a[0], a[1], b[0], b[1]]);
    if pa == pb {
        let g = (na[0] - nb[0]).hypot(na[1] - nb[1]);
        let m = [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])];
        best = (g, [m[0], m[1], m[0], m[1]]);
    }
    // a side in normalised terms: (fixed coordinate index, its value, running coordinate index)
    let side = |s: Side| match s {
        Side::U0 => (0usize, 0.0, 1usize),
        Side::U1 => (0, 1.0, 1),
        Side::V0 => (1, 0.0, 0),
        Side::V1 => (1, 1.0, 0),
    };
    let denorm = |d: [f64; 4], n: [f64; 2]| [d[0] + n[0] * (d[1] - d[0]), d[2] + n[1] * (d[3] - d[2])];
    for g in &shell.glue {
        for (p1, s1, p2, s2) in [(g.pa, g.a, g.pb, g.b), (g.pb, g.b, g.pa, g.a)] {
            if p1 != pa || p2 != pb {
                continue;
            }
            let (fa, va, ra) = side(s1);
            let (fb, vb, rb) = side(s2);
            let ta = na[ra];
            let tb = if g.flip { 1.0 - nb[rb] } else { nb[rb] };
            let gap = (na[fa] - va).abs() + (nb[fb] - vb).abs() + (ta - tb).abs();
            if gap < best.0 {
                let t = 0.5 * (ta + tb);
                let mut a2 = na;
                a2[fa] = va;
                a2[ra] = t;
                let mut b2 = nb;
                b2[fb] = vb;
                b2[rb] = if g.flip { 1.0 - t } else { t };
                let (x, y) = (denorm(da, a2), denorm(db, b2));
                best = (gap, [x[0], x[1], y[0], y[1]]);
            }
        }
    }
    // a corner of each at one point in space (sheets that start or end together there: an
    // edge's sweep pinched where its velocity runs along it, say), measured to both corners
    if pa != pb {
        const CORNERS: [[f64; 2]; 4] = [[0.0, 0.0], [1.0, 0.0], [0.0, 1.0], [1.0, 1.0]];
        for ca in CORNERS {
            let ga = (na[0] - ca[0]).abs() + (na[1] - ca[1]).abs();
            // only near ones matter to the callers (whose thresholds are 0.05 and below), and
            // each costs two evaluations
            if ga >= best.0.min(0.1) {
                continue;
            }
            for cb in CORNERS {
                let gap = ga + (nb[0] - cb[0]).abs() + (nb[1] - cb[1]).abs();
                if gap >= best.0.min(0.1) {
                    continue;
                }
                let (x, y) = (denorm(da, ca), denorm(db, cb));
                let (xa, xb) = (shell.patches[pa].eval(x[0], x[1]), shell.patches[pb].eval(y[0], y[1]));
                if norm(sub(xa, xb)) <= 1e-9 * shell.size {
                    best = (gap, [x[0], x[1], y[0], y[1]]);
                }
            }
        }
    }
    best
}

/// The images of patch `p`'s point `x` (raw parameters) across the glues of the sides within
/// `within` (normalised) of it: the point continued over the glue onto the patch beyond, as far
/// outside that patch's side as it is inside `p`'s (raw parameters of the patch beyond).
fn images(shell: &RawShell, p: usize, x: &[f64], within: f64) -> Vec<(usize, [f64; 2])> {
    let d = shell.patches[p].domain();
    let n = [(x[0] - d[0]) / (d[1] - d[0]), (x[1] - d[2]) / (d[3] - d[2])];
    // a side in normalised terms: (fixed coordinate index, its value, running coordinate index)
    let side = |s: Side| match s {
        Side::U0 => (0usize, 0.0, 1usize),
        Side::U1 => (0, 1.0, 1),
        Side::V0 => (1, 0.0, 0),
        Side::V1 => (1, 1.0, 0),
    };
    let mut out = Vec::new();
    for g in &shell.glue {
        for (p1, s1, p2, s2) in [(g.pa, g.a, g.pb, g.b), (g.pb, g.b, g.pa, g.a)] {
            if p1 != p {
                continue;
            }
            let (fa, va, ra) = side(s1);
            let depth = (n[fa] - va).abs();
            if depth > within {
                continue;
            }
            let (fb, vb, rb) = side(s2);
            let mut m = [0.0; 2];
            m[rb] = if g.flip { 1.0 - n[ra] } else { n[ra] };
            m[fb] = if vb == 0.0 { -depth } else { 1.0 + depth };
            let d2 = shell.patches[p2].domain();
            out.push((p2, [d2[0] + m[0] * (d2[1] - d2[0]), d2[2] + m[1] * (d2[3] - d2[2])]));
        }
    }
    out
}

/// How far apart the two parameter points of a crossing are as points of the raw boundary, as
/// [`fold_gap`] measures it but also through one more glue next to either point: a fold's end
/// can lie by a corner where three sides meet (by a periodic patch's seam, say), with the two
/// points on either side of it.
pub(crate) fn fold_near(shell: &RawShell, pa: usize, a: &[f64], pb: usize, b: &[f64]) -> f64 {
    let mut best = fold_gap(shell, pa, a, pb, b).0;
    for (p2, y) in images(shell, pa, a, 0.05) {
        best = best.min(fold_gap(shell, p2, &y, pb, b).0);
    }
    for (p2, y) in images(shell, pb, b, 0.05) {
        best = best.min(fold_gap(shell, pa, a, p2, &y).0);
    }
    best
}

/// Whether `x` lies within 1e-6 of the size, in space, of a glue between patches `pa` and `pb`
/// (or of a collapsed side of each at one point).
fn near_shared_glue(shell: &RawShell, pa: usize, pb: usize, x: V3) -> bool {
    let tol = 1e-6 * shell.size;
    let side_at = |p: usize, s: Side, f: f64| shell.patches[p].eval(side_point2(shell.patches[p].domain(), s, f)[0], side_point2(shell.patches[p].domain(), s, f)[1]);
    // the distance from x to a side: sampled, then golden section round the nearest sample
    let dist_to_side = |p: usize, s: Side| {
        let n = 64;
        let d = |f: f64| norm(sub(side_at(p, s, f), x));
        let (mut best, mut at) = (f64::INFINITY, 0.0);
        for i in 0..=n {
            let f = i as f64 / n as f64;
            if d(f) < best {
                (best, at) = (d(f), f);
            }
        }
        let (mut a, mut b) = ((at - 1.0 / n as f64).max(0.0), (at + 1.0 / n as f64).min(1.0));
        let gr = 0.5 * (5f64.sqrt() - 1.0);
        for _ in 0..60 {
            let (c, e) = (b - gr * (b - a), a + gr * (b - a));
            if d(c) < d(e) {
                b = e;
            } else {
                a = c;
            }
        }
        best.min(d(0.5 * (a + b)))
    };
    let glued = shell.glue.iter().any(|g| ((g.pa == pa && g.pb == pb) || (g.pa == pb && g.pb == pa)) && dist_to_side(g.pa, g.a) <= tol);
    if glued {
        return true;
    }
    shell.collapsed.iter().filter(|c| c.0 == pa).any(|&(p1, s1)| {
        let c1 = side_at(p1, s1, 0.5);
        norm(sub(c1, x)) <= tol && shell.collapsed.iter().any(|&(p2, s2)| p2 == pb && norm(sub(side_at(p2, s2, 0.5), c1)) <= tol)
    })
}

/// Whether patches `pa` and `pb` have a boundary point in common within `r` of `x`: a corner
/// (or a collapsed side) of each at one point, where sheets that start or end together meet.
fn near_shared_corner(shell: &RawShell, pa: usize, pb: usize, x: V3, r: f64) -> bool {
    let points = |p: usize| {
        let d = shell.patches[p].domain();
        let mut v: Vec<V3> = [[d[0], d[2]], [d[1], d[2]], [d[0], d[3]], [d[1], d[3]]].iter().map(|c| shell.patches[p].eval(c[0], c[1])).collect();
        for &(_, s) in shell.collapsed.iter().filter(|c| c.0 == p) {
            let (u, w) = match s {
                Side::U0 => (d[0], 0.5 * (d[2] + d[3])),
                Side::U1 => (d[1], 0.5 * (d[2] + d[3])),
                Side::V0 => (0.5 * (d[0] + d[1]), d[2]),
                Side::V1 => (0.5 * (d[0] + d[1]), d[3]),
            };
            v.push(shell.patches[p].eval(u, w));
        }
        v
    };
    let tol = 1e-9 * shell.size;
    let pb_points = points(pb);
    points(pa).into_iter().any(|ca| norm(sub(ca, x)) <= r && pb_points.iter().any(|&cb| norm(sub(cb, ca)) <= tol))
}

/// Whether `uv` lies on a collapsed side of patch `p` (to 1e-9 of its domain).
fn on_collapsed(shell: &RawShell, p: usize, uv: [f64; 2]) -> bool {
    let d = shell.patches[p].domain();
    on_side(d, uv[0], uv[1], 1e-9).iter().any(|(sd, _)| shell.collapsed.contains(&(p, *sd)))
}

#[cfg(test)]
thread_local! {
    /// Tests only: how many traces `trace_all` dropped on this thread as a crossing traced before.
    pub(crate) static DROPPED: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

/// The first of `curves` that is the crossing `c` again.
fn first_same(shell: &RawShell, curves: &[Traced], c: &Traced) -> Result<Option<usize>, String> {
    for (i, e) in curves.iter().enumerate() {
        if same_curve(shell, e, c)? {
            #[cfg(test)]
            DROPPED.with(|n| n.set(n.get() + 1));
            return Ok(Some(i));
        }
    }
    Ok(None)
}

/// The crossing's point on the one glued side its end `q` lies on, solved from the crossing's
/// own equations (the three of `F_a = F_b` and the side's parameter), when it is certified: the
/// one root near (Kantorovich: `β²Lr ≤ 1/4`, `β` the inverse Jacobian's norm, `L` the Jacobian's
/// Lipschitz constant measured next to it, `r` the residual and evaluation noise), placed in space
/// to `NODE_ACCURACY` (next to a swallowtail's tip the parameters are ill-determined along the
/// direction the sheet's derivative nearly loses, the point in space is not), and within 1e-6 of
/// `q` (normalised). An end on two sides, or on none glued, is left.
fn junction(pair: &Pair, q: [f64; 4]) -> Option<[f64; 4]> {
    let shell = pair.shell;
    let mut fixed: Vec<(usize, f64)> = Vec::new();
    for (off, p) in [(0, pair.pa), (2, pair.pb)] {
        let d = shell.patches[p].domain();
        for (sd, _) in on_side(d, q[off], q[off + 1], 1e-9) {
            if !shell.glue.iter().any(|g| (g.pa == p && g.a == sd) || (g.pb == p && g.b == sd)) {
                continue;
            }
            let (k, at) = match sd {
                Side::U0 => (off, d[0]),
                Side::U1 => (off, d[1]),
                Side::V0 => (off + 1, d[2]),
                Side::V1 => (off + 1, d[3]),
            };
            fixed.push((k, at));
        }
    }
    let [(k, at)] = fixed[..] else { return None };
    let mut q0 = q;
    q0[k] = at;
    let mut w = [0.0; 4];
    w[k] = 1.0;
    let tol = 1e-12 * shell.size;
    let x = pair.polish(pair.newton(q0, Some((w, q0)), tol)?, w).0;
    let sc = pair.scales();
    if (0..4).map(|c| ((x[c] - q[c]) / sc[c]).powi(2)).sum::<f64>().sqrt() > 1e-6 {
        return None;
    }
    let (beta, l) = (square_inverse_norm(pair, &x, k), jacobian_lipschitz(pair, &x));
    let r = norm(pair.residual(&x)) + 8.0 * f64::EPSILON * shell.size;
    (beta.is_finite() && l.is_finite() && beta * beta * l * r <= 0.25 && pair.space_sensitivity(&x, w) * r <= NODE_ACCURACY * shell.size).then_some(x)
}

/// ‖J⁻¹‖ (Frobenius, an upper bound of the operator norm, normalised parameters) of the square
/// system of the crossing equations and `q_k` fixed.
fn square_inverse_norm(pair: &Pair, q: &[f64; 4], k: usize) -> f64 {
    let sc = pair.scales();
    let j = pair.jac(q);
    let mut total = 0.0;
    for e in 0..4 {
        let mut m = [[0.0; 5]; 4];
        for (i, mi) in m.iter_mut().enumerate().take(3) {
            for c in 0..4 {
                mi[c] = j[c][i] * sc[c];
            }
        }
        m[3][k] = 1.0;
        m[e][4] = 1.0;
        match solve4(m) {
            Some(x) => total += x.iter().map(|v| v * v).sum::<f64>(),
            None => return f64::INFINITY,
        }
    }
    total.sqrt()
}

/// The crossing equations' Jacobian's Lipschitz constant next to `q` (normalised parameters),
/// measured over 1e-7 along each parameter both ways and doubled.
fn jacobian_lipschitz(pair: &Pair, q: &[f64; 4]) -> f64 {
    let sc = pair.scales();
    let jn = |x: &[f64; 4]| -> [V3; 4] {
        let j = pair.jac(x);
        std::array::from_fn(|k| scale(j[k], sc[k]))
    };
    let j0 = jn(q);
    let h = 1e-7;
    let mut l: f64 = 0.0;
    for c in 0..4 {
        for sgn in [1.0, -1.0] {
            let mut x = *q;
            x[c] += sgn * h * sc[c];
            let j1 = jn(&x);
            let dj = (0..4).map(|m| norm(sub(j1[m], j0[m])).powi(2)).sum::<f64>().sqrt();
            l = l.max(dj / h);
        }
    }
    2.0 * l
}

/// Every crossing curve of the raw boundary.
pub fn trace_all(shell: &RawShell, mesh: &Mesh) -> Result<Vec<Traced>, String> {
    let size = shell.size;
    // cell size from the mean triangle edge
    let ntri = mesh.tris.len();
    let mut mean = 0.0;
    for t in &mesh.tris {
        mean += norm(sub(mesh.pts[t[1]], mesh.pts[t[0]]));
    }
    mean /= ntri as f64;
    let cell = 2.0 * mean;
    let key = |x: f64| (x / cell).floor() as i64;
    let mut grid: HashMap<(i64, i64, i64), Vec<usize>> = HashMap::new();
    let mut boxes = Vec::with_capacity(ntri);
    // where the boundary is a workpiece's less a sweep, crossings farther outside the workpiece
    // than a few triangles bound nothing: their triangles seed nothing (a crossing that runs into
    // the workpiece is seeded there, where its triangles meet as anywhere else, and marched whole)
    let far_out = |t: &[usize; 3]| -> bool {
        let Some(wsd) = &shell.work_sd else { return false };
        let p = [mesh.pts[t[0]], mesh.pts[t[1]], mesh.pts[t[2]]];
        let diam = norm(sub(p[1], p[0])).max(norm(sub(p[2], p[1]))).max(norm(sub(p[0], p[2])));
        p.iter().map(|&x| wsd(x)).fold(f64::INFINITY, f64::min) - diam > 8.0 * mean
    };
    for (ti, t) in mesh.tris.iter().enumerate() {
        let mut lo = [f64::INFINITY; 3];
        let mut hi = [f64::NEG_INFINITY; 3];
        for &v in t {
            for c in 0..3 {
                lo[c] = lo[c].min(mesh.pts[v][c]);
                hi[c] = hi[c].max(mesh.pts[v][c]);
            }
        }
        boxes.push((lo, hi));
        if far_out(t) {
            continue;
        }
        for x in key(lo[0])..=key(hi[0]) {
            for y in key(lo[1])..=key(hi[1]) {
                for z in key(lo[2])..=key(hi[2]) {
                    grid.entry((x, y, z)).or_default().push(ti);
                }
            }
        }
    }
    // seeds: (pa, pb, q) with pa <= pb
    let mut seeds: Vec<(usize, usize, [f64; 4])> = Vec::new();
    for (&(cx, cy, cz), list) in &grid {
        // the cell's triangles not on the embedded surface first: no pair of two that are
        // is looked at
        let mut list = list.clone();
        list.sort_by_key(|&t| shell.embedded.contains(&mesh.tri_patch[t]));
        let free_n = list.iter().take_while(|&&t| !shell.embedded.contains(&mesh.tri_patch[t])).count();
        for i in 0..free_n {
            for j in i + 1..list.len() {
                let (ta, tb) = (list[i], list[j]);
                let (la, ha) = boxes[ta];
                let (lb, hb) = boxes[tb];
                let lo = [la[0].max(lb[0]), la[1].max(lb[1]), la[2].max(lb[2])];
                if lo[0] > ha[0].min(hb[0]) || lo[1] > ha[1].min(hb[1]) || lo[2] > ha[2].min(hb[2]) {
                    continue;
                }
                // count the pair once: in the cell holding the low corner of the overlap
                if (key(lo[0]), key(lo[1]), key(lo[2])) != (cx, cy, cz) {
                    continue;
                }
                let (va, vb) = (mesh.tris[ta], mesh.tris[tb]);
                if va.iter().any(|x| vb.contains(x)) {
                    continue;
                }
                let p = [mesh.pts[va[0]], mesh.pts[va[1]], mesh.pts[va[2]]];
                let q = [mesh.pts[vb[0]], mesh.pts[vb[1]], mesh.pts[vb[2]]];
                if let Some((wa, wb, _)) = tri_tri(p, q) {
                    let uva = mesh.tri_uv[ta];
                    let uvb = mesh.tri_uv[tb];
                    let at = |uv: &[[f64; 2]; 3], w: &[f64; 3]| {
                        [
                            uv[0][0] * w[0] + uv[1][0] * w[1] + uv[2][0] * w[2],
                            uv[0][1] * w[0] + uv[1][1] * w[1] + uv[2][1] * w[2],
                        ]
                    };
                    let a = at(&uva, &[(wa[0][0] + wa[1][0]) / 2.0, (wa[0][1] + wa[1][1]) / 2.0, (wa[0][2] + wa[1][2]) / 2.0]);
                    let b = at(&uvb, &[(wb[0][0] + wb[1][0]) / 2.0, (wb[0][1] + wb[1][1]) / 2.0, (wb[0][2] + wb[1][2]) / 2.0]);
                    let (pa, pb) = (mesh.tri_patch[ta], mesh.tri_patch[tb]);
                    if pa <= pb {
                        seeds.push((pa, pb, [a[0], a[1], b[0], b[1]]));
                    } else {
                        seeds.push((pb, pa, [b[0], b[1], a[0], a[1]]));
                    }
                }
            }
        }
    }
    seeds.sort_by(|x, y| (x.0, x.1).cmp(&(y.0, y.1)).then(x.2[0].total_cmp(&y.2[0])));
    let tol = 1e-12 * size;
    let mut curves: Vec<Traced> = Vec::new();
    // points of traced curves per patch pair, hashed in their four parameters, for spending
    // seeds (in parameters, not space: a crossing continued across a glue is another curve)
    let mut spent: std::collections::HashSet<(usize, usize, [i64; 4])> = std::collections::HashSet::new();
    let pkey = |pa: usize, pb: usize, q: &[f64; 4]| -> [i64; 4] {
        let da = shell.patches[pa].domain();
        let db = shell.patches[pb].domain();
        let (ga, gb) = (mesh.grids[pa], mesh.grids[pb]);
        [
            ((q[0] - da[0]) / (da[1] - da[0]) * ga.0 as f64 / 3.0).floor() as i64,
            ((q[1] - da[2]) / (da[3] - da[2]) * ga.1 as f64 / 3.0).floor() as i64,
            ((q[2] - db[0]) / (db[1] - db[0]) * gb.0 as f64 / 3.0).floor() as i64,
            ((q[3] - db[2]) / (db[3] - db[2]) * gb.1 as f64 / 3.0).floor() as i64,
        ]
    };
    for &(pa, pb, q0) in &seeds {
        let pair = Pair { shell, pa, pb };
        if spent.contains(&(pa, pb, pkey(pa, pb, &q0))) {
            continue;
        }
        let Some(q) = pair.newton(q0, None, tol) else { continue };
        if !pair.inside(&q, 1e-9) {
            continue;
        }
        if same_point(shell, &shell.glue, pa, [q[0], q[1]], pb, [q[2], q[3]], 1e-6) {
            continue;
        }
        // two patches that join tangentially along a glue meet everywhere near it to the
        // solver's tolerance; where a parametrisation is compressed (next to a collapsed side)
        // that region is far from the glue in parameters but not in space
        if near_shared_glue(shell, pa, pb, pair.fa(&q)) {
            continue;
        }
        if spent.contains(&(pa, pb, pkey(pa, pb, &q))) {
            continue;
        }
        let Some((tq, _, sin)) = pair.tangent(&q) else { continue };
        // near a fold's end (where the crossing's two pre-images meet and the sheets turn
        // tangent) the curve is traced from its transversal part; next to a glue, where the
        // patches join tangentially, Newton also lands on the glue's own trivial solutions
        if sin < FOLD_SIN && fold_near(shell, pa, &q[..2], pb, &q[2..]) < 0.05 {
            continue;
        }
        // sheets born (or ending) together at a point (a face's contact segment and the edge
        // pieces beside it, at a vertex) run within the solver's tolerance of each other next to it, a sliver
        // that thickens with the square of the distance: there they solve anywhere without
        // crossing. A seed next to such a point, at a small angle, is taken for a crossing only
        // if the second sheet resolvably changes sides round it
        if sin < FOLD_SIN && pair.changes_side(&q) != Some(true) && near_shared_corner(shell, pa, pb, pair.fa(&q), 1e-3 * size) {
            continue;
        }
        // anywhere else a small angle is traced like any other, from a start solved down to
        // the evaluation noise; the march certifies every node's place in space
        let q = if sin < FOLD_SIN {
            let (q, res) = pair.polish(q, tq);
            let eta = 8.0 * f64::EPSILON * size;
            if pair.space_sensitivity(&q, tq) * (res + eta) > NODE_ACCURACY * size {
                let x = pair.fa(&q);
                return Err(format!(
                    "patches {pa} and {pb} meet at too small an angle (sin {sin:.1e}) to place their crossing to {NODE_ACCURACY:.0e} of the size near ({:.4}, {:.4}, {:.4}) (parameters {:?})",
                    x[0], x[1], x[2], q
                ));
            }
            q
        } else {
            q
        };
        if std::env::var("ENVELOPE_DEBUG").is_ok() {
            eprintln!("seed {pa} {pb} {q0:?} -> {q:?} sin {sin:.3e}");
        }
        let c = march(&pair, q, mean)?;
        // spend seeds along it (and in neighbouring cells), both ways round for a patch's own;
        // along every chord between its points, which may be sparse where a degenerate end was
        // placed by continuation
        let mut along: Vec<[f64; 4]> = Vec::new();
        let span = |x: &[f64; 4], y: &[f64; 4]| {
            let (kx, ky) = (pkey(pa, pb, x), pkey(pa, pb, y));
            (0..4).map(|k| (kx[k] - ky[k]).abs()).max().unwrap_or(0)
        };
        for w in c.q.windows(2) {
            let n = span(&w[0], &w[1]).clamp(0, 10_000) as usize + 1;
            for j in 0..n {
                let f = j as f64 / n as f64;
                along.push(std::array::from_fn(|k| w[0][k] + f * (w[1][k] - w[0][k])));
            }
        }
        along.push(*c.q.last().unwrap());
        // a crossing traced before from another seed (next to a swallowtail's tip, where the
        // curve's two pre-images merge, a seed can escape the spent cells): the same curve both
        // ways round, to well within the cells, is not traced again
        if let Some(ei) = first_same(shell, &curves, &c)? {
            if std::env::var("ENVELOPE_DEBUG").is_ok() {
                eprintln!("seed {pa} {pb}: the crossing traced is curve {ei} again");
            }
            continue;
        }
        for qq in &along {
            let mut keys = vec![pkey(pa, pb, qq)];
            if pa == pb {
                keys.push(pkey(pa, pb, &[qq[2], qq[3], qq[0], qq[1]]));
            }
            for k in keys {
                for d in 0..81i64 {
                    let o = [d % 3 - 1, (d / 3) % 3 - 1, (d / 9) % 3 - 1, (d / 27) % 3 - 1];
                    spent.insert((pa, pb, [k[0] + o[0], k[1] + o[1], k[2] + o[2], k[3] + o[3]]));
                }
            }
        }
        curves.push(c);
    }
    // a crossing that leaves a patch across a glue goes on in the patch glued there: trace
    // every continuation from the exact exit (seeds can miss a short piece)
    let mut next = 0;
    while next < curves.len() {
        let ci = next;
        next += 1;
        if curves[ci].closed {
            continue;
        }
        for idx in [0, curves[ci].q.len() - 1] {
            let (pa, pb) = (curves[ci].pa, curves[ci].pb);
            let end = curves[ci].q[idx];
            if same_point(shell, &shell.glue, pa, [end[0], end[1]], pb, [end[2], end[3]], 1e-7) {
                continue; // a degenerate end: nothing goes on
            }
            // the patches glued beyond the end, on either patch's side through it
            let across = |p: usize, uv: [f64; 2]| -> Vec<(usize, [f64; 2])> {
                let d = shell.patches[p].domain();
                let mut out = Vec::new();
                for (sd, f) in on_side(d, uv[0], uv[1], 1e-9) {
                    let Some(g) = shell.glue.iter().find(|g| (g.pa == p && g.a == sd) || (g.pb == p && g.b == sd)) else {
                        continue;
                    };
                    let (p2, s2) = if g.pa == p && g.a == sd { (g.pb, g.b) } else { (g.pa, g.a) };
                    let f2 = if g.flip { 1.0 - f } else { f };
                    out.push((p2, side_point2(shell.patches[p2].domain(), s2, f2)));
                }
                out
            };
            let (beyond_a, beyond_b) = (across(pa, [end[0], end[1]]), across(pb, [end[2], end[3]]));
            let mut starts: Vec<(usize, usize, [f64; 4])> = Vec::new();
            for &(p2, uv2) in &beyond_a {
                starts.push((p2, pb, [uv2[0], uv2[1], end[2], end[3]]));
            }
            for &(p2, uv2) in &beyond_b {
                starts.push((pa, p2, [end[0], end[1], uv2[0], uv2[1]]));
            }
            // an end on a side of both (two sheets ending together at a slab's end, say) goes on
            // across both glues at once
            for &(a2, uva) in &beyond_a {
                for &(b2, uvb) in &beyond_b {
                    starts.push((a2, b2, [uva[0], uva[1], uvb[0], uvb[1]]));
                }
            }
            for (na, nb, q2) in starts {
                // already traced? Then its end and this exit are one point, solved twice: the
                // end is put on the exit exactly, so that the two curves meet on the patch they
                // share (on a sliver of a patch the two solutions differ visibly in its
                // normalised parameters)
                let m = |x: &[f64; 4], y: &[f64; 4]| (0..4).all(|k| (x[k] - y[k]).abs() <= 1e-8 * (1.0 + y[k].abs()));
                let here = if idx == 0 { 0 } else { 1 };
                let mut known = Vec::new();
                for (cj, c) in curves.iter_mut().enumerate() {
                    let last = c.q.len() - 1;
                    for (je, jdx) in [(0, 0), (1, last)] {
                        let e = c.q[jdx];
                        if c.pa == na && c.pb == nb && m(&e, &q2) {
                            c.q[jdx] = q2;
                            known.push(Join { end: here, curve: cj, other_end: je, swap: false });
                        } else if c.pa == nb && c.pb == na && m(&[e[2], e[3], e[0], e[1]], &q2) {
                            c.q[jdx] = [q2[2], q2[3], q2[0], q2[1]];
                            known.push(Join { end: here, curve: cj, other_end: je, swap: true });
                        }
                    }
                }
                if !known.is_empty() {
                    for j in known {
                        join(&mut curves, ci, j);
                    }
                    continue;
                }
                let pair = Pair { shell, pa: na, pb: nb };
                if same_point(shell, &shell.glue, na, [q2[0], q2[1]], nb, [q2[2], q2[3]], 1e-7) {
                    continue;
                }
                // at a collapsed side (one point in space) the crossing ends: every point of the
                // side solves it there, and nothing goes on along it
                if on_collapsed(shell, na, [q2[0], q2[1]]) || on_collapsed(shell, nb, [q2[2], q2[3]]) {
                    continue;
                }
                // a small angle here is certified by the march, and a fold's end next to
                // the glue is ended there by it
                let Some((_, _, sin)) = pair.tangent(&q2) else {
                    continue;
                };
                // at a corner of both where they touch (sheets pinched or born together there)
                // the crossing ends: nothing goes on
                if sin < FOLD_SIN && fold_gap(shell, na, &q2[..2], nb, &q2[2..]).0 < 1e-6 {
                    continue;
                }
                let c = march(&pair, q2, mean)?;
                if c.length() > 1e-9 {
                    // (a continuation that runs back along a crossing traced already: next to a
                    // swallowtail's tip it can come in across the glue it left by)
                    if let Some(ei) = first_same(shell, &curves, &c)? {
                        // the curve doubled ends at this exit too, placed to its own accuracy:
                        // next to a swallowtail's tip, where the equations are ill conditioned,
                        // the two placements differ visibly in the parameters. The junction is
                        // solved on the glue from the crossing's own equations, and both curves
                        // take it
                        let sc = pair.scales();
                        let d = |x: &[f64; 4], y: &[f64; 4]| (0..4).map(|k| ((x[k] - y[k]) / sc[k]).powi(2)).sum::<f64>().sqrt();
                        let last = curves[ei].q.len() - 1;
                        let j = if d(&curves[ei].q[0], &q2) <= d(&curves[ei].q[last], &q2) { 0 } else { last };
                        let gap = d(&curves[ei].q[j], &q2);
                        // the junction in this curve's patches, and carried across the glue as
                        // the exit was (the images the exit took across, the same way)
                        let carried = junction(&Pair { shell, pa, pb }, end).and_then(|x| {
                            let take = |p: usize, uv: [f64; 2], was: [f64; 2], to: usize, at: [f64; 2]| -> Option<[f64; 2]> {
                                if was == at {
                                    return Some(uv);
                                }
                                across(p, uv).into_iter().filter(|(p2, _)| *p2 == to).map(|(_, u)| u).min_by(|u, w| {
                                    let du = (u[0] - at[0]).hypot(u[1] - at[1]);
                                    let dw = (w[0] - at[0]).hypot(w[1] - at[1]);
                                    du.total_cmp(&dw)
                                })
                            };
                            let a2 = take(pa, [x[0], x[1]], [end[0], end[1]], na, [q2[0], q2[1]])?;
                            let b2 = take(pb, [x[2], x[3]], [end[2], end[3]], nb, [q2[2], q2[3]])?;
                            Some((x, [a2[0], a2[1], b2[0], b2[1]]))
                        });
                        if std::env::var("ENVELOPE_DEBUG").is_ok() {
                            eprintln!("continuation on {na} {nb}: the crossing traced is curve {ei} again; its end {j} is {gap:.1e} from the exit; junction {:?}", carried.map(|c| c.1));
                        }
                        if gap <= 1e-6 {
                            let swap = curves[ei].pa != na;
                            join(&mut curves, ci, Join { end: here, curve: ei, other_end: if j == 0 { 0 } else { 1 }, swap });
                            match carried {
                                Some((x, x2)) if d(&x2, &q2) <= 1e-6 => {
                                    curves[ci].q[idx] = x;
                                    curves[ei].q[j] = x2;
                                }
                                _ => curves[ei].q[j] = q2,
                            }
                        }
                        continue;
                    }
                    // the march starts at the exit, which ends it: the march's first half
                    // leaves the patch at once (its end may be placed again by the end fixes,
                    // so the exit is the nearer end when not the same point)
                    let cj = curves.len();
                    let sc = pair.scales();
                    let d = |x: &[f64; 4]| (0..4).map(|k| ((x[k] - q2[k]) / sc[k]).powi(2)).sum::<f64>();
                    let other_end = if c.q[0] == q2 || d(&c.q[0]) <= d(c.q.last().unwrap()) { 0 } else { 1 };
                    curves.push(c);
                    join(&mut curves, ci, Join { end: here, curve: cj, other_end, swap: false });
                }
            }
        }
    }
    snap_saddles(shell, &mut curves);
    Ok(curves)
}

/// Solves for a tangential contact (saddle) point of `pair`'s two surfaces near `q0`:
/// `P_a(u_a, v_a) = P_b(u_b, v_b)` and `n_a · P_{b,u} = n_a · P_{b,v} = 0` (5 equations in 4
/// unknowns, solved by Gauss–Newton). Returns `q*` when the two surfaces meet within
/// `1e-12 * size` with `|n_a × n_b| ≤ 1e-7`.
fn solve_saddle(pair: &Pair, mut q: [f64; 4]) -> Option<[f64; 4]> {
    let sc = pair.scales();
    let size = pair.shell.size;
    let res = |x: [f64; 4]| -> Option<[f64; 5]> {
        let pa = &*pair.shell.patches[pair.pa];
        let pb = &*pair.shell.patches[pair.pb];
        let a = pa.eval(x[0], x[1]);
        let b = pb.eval(x[2], x[3]);
        let (pau, pav) = derivs(pa, x[0], x[1]);
        let (pbu, pbv) = derivs(pb, x[2], x[3]);
        let na = cross(pau, pav);
        let lna = norm(na);
        let lbu = norm(pbu);
        let lbv = norm(pbv);
        if lna < 1e-14 * norm(pau) * norm(pav) || lbu < 1e-14 || lbv < 1e-14 {
            return None;
        }
        let na = scale(na, 1.0 / lna);
        Some([
            (a[0] - b[0]) / size,
            (a[1] - b[1]) / size,
            (a[2] - b[2]) / size,
            dot(na, scale(pbu, 1.0 / lbu)),
            dot(na, scale(pbv, 1.0 / lbv)),
        ])
    };
    let mut f = res(q)?;
    let mut err2: f64 = f.iter().map(|v| v * v).sum();
    for _ in 0..30 {
        if err2 < 1e-28 {
            break;
        }
        let mut jac = [[0.0; 4]; 5];
        for k in 0..4 {
            let h = 1e-7 * sc[k];
            let mut qp = q;
            let mut qm = q;
            qp[k] += h;
            qm[k] -= h;
            let fp = res(qp)?;
            let fm = res(qm)?;
            for r in 0..5 {
                jac[r][k] = (fp[r] - fm[r]) / (2.0 * h);
            }
        }
        let mut m = [[0.0; 5]; 4];
        for i in 0..4 {
            for j in 0..4 {
                m[i][j] = (0..5).map(|r| jac[r][i] * jac[r][j]).sum();
            }
            m[i][4] = -(0..5).map(|r| jac[r][i] * f[r]).sum::<f64>();
        }
        let dq = solve4(m)?;
        let mut step = 1.0;
        let mut moved = false;
        for _ in 0..12 {
            let nq = [q[0] + step * dq[0], q[1] + step * dq[1], q[2] + step * dq[2], q[3] + step * dq[3]];
            if let Some(nf) = res(nq) {
                let ne2: f64 = nf.iter().map(|v| v * v).sum();
                if ne2 < err2 {
                    q = nq;
                    f = nf;
                    err2 = ne2;
                    moved = true;
                    break;
                }
            }
            step *= 0.5;
        }
        if !moved {
            break;
        }
    }
    let pa = &*pair.shell.patches[pair.pa];
    let pb = &*pair.shell.patches[pair.pb];
    let da = pa.domain();
    let db = pb.domain();
    let sl = 1e-9;
    if q[0] < da[0] - sl * sc[0] || q[0] > da[1] + sl * sc[0] || q[1] < da[2] - sl * sc[1] || q[1] > da[3] + sl * sc[1]
        || q[2] < db[0] - sl * sc[2] || q[2] > db[1] + sl * sc[2] || q[3] < db[2] - sl * sc[3] || q[3] > db[3] + sl * sc[3]
    {
        return None;
    }
    let gap = norm(sub(pa.eval(q[0], q[1]), pb.eval(q[2], q[3])));
    let na = unit(cross(derivs(pa, q[0], q[1]).0, derivs(pa, q[0], q[1]).1));
    let nb = unit(cross(derivs(pb, q[2], q[3]).0, derivs(pb, q[2], q[3]).1));
    let sin = norm(cross(na, nb));
    (gap <= 1e-12 * size && sin <= 1e-7).then_some(q)
}

/// Inserts exact tangential saddle points where two traced branches of the same pair of patches
/// cross each other. At such a point `n_a × n_b = 0`, so the 4×4 crossing Newton has a quadratic
/// floor of order `√ε` in the parameters; inserting the exact root of the 5-equation tangency
/// system lets both curves share the vertex to machine precision.
fn snap_saddles(shell: &RawShell, curves: &mut [Traced]) {
    let n = curves.len();
    let mut inserts: Vec<Vec<(usize, f64, [f64; 4])>> = vec![Vec::new(); n];
    for ci in 0..n {
        for cj in (ci + 1)..n {
            let swap = if curves[ci].pa == curves[cj].pa && curves[ci].pb == curves[cj].pb {
                false
            } else if curves[ci].pa == curves[cj].pb && curves[ci].pb == curves[cj].pa {
                true
            } else {
                continue;
            };
            let pair = Pair { shell, pa: curves[ci].pa, pb: curves[cj].pb };
            let pair = if swap { Pair { shell, pa: curves[ci].pa, pb: curves[ci].pb } } else { pair };
            let sc = pair.scales();
            let qj_of = |k: usize| -> [f64; 4] {
                let q = curves[cj].q[k];
                if swap { [q[2], q[3], q[0], q[1]] } else { q }
            };
            let na = if curves[ci].closed { curves[ci].q.len() } else { curves[ci].q.len() - 1 };
            let nb = if curves[cj].closed { curves[cj].q.len() } else { curves[cj].q.len() - 1 };
            let mut found_here: Vec<[f64; 4]> = Vec::new();
            for ia in 0..na {
                let a0 = curves[ci].q[ia];
                let a1 = curves[ci].q[(ia + 1) % curves[ci].q.len()];
                let da = [(a1[0] - a0[0]) / sc[0], (a1[1] - a0[1]) / sc[1]];
                for jb in 0..nb {
                    let b0 = qj_of(jb);
                    let b1 = qj_of((jb + 1) % curves[cj].q.len());
                    let db = [(b1[0] - b0[0]) / sc[0], (b1[1] - b0[1]) / sc[1]];
                    let den = da[0] * db[1] - da[1] * db[0];
                    if den.abs() < 1e-300 {
                        continue;
                    }
                    let w = [(b0[0] - a0[0]) / sc[0], (b0[1] - a0[1]) / sc[1]];
                    let u = (w[0] * db[1] - w[1] * db[0]) / den;
                    let v = (w[0] * da[1] - w[1] * da[0]) / den;
                    if !(-1e-6..=1.0 + 1e-6).contains(&u) || !(-1e-6..=1.0 + 1e-6).contains(&v) {
                        continue;
                    }
                    let qa: [f64; 4] = std::array::from_fn(|k| a0[k] + u * (a1[k] - a0[k]));
                    let qb: [f64; 4] = std::array::from_fn(|k| b0[k] + v * (b1[k] - b0[k]));
                    if ((qa[2] - qb[2]) / sc[2]).hypot((qa[3] - qb[3]) / sc[3]) > 0.05 {
                        continue;
                    }
                    let q0: [f64; 4] = std::array::from_fn(|k| 0.5 * (qa[k] + qb[k]));
                    let Some(qs) = solve_saddle(&pair, q0) else { continue };
                    let dist4 = |x: &[f64; 4], y: &[f64; 4]| (0..4).map(|k| ((x[k] - y[k]) / sc[k]).powi(2)).sum::<f64>().sqrt();
                    if dist4(&qs, &q0) > 0.05 || found_here.iter().any(|p| dist4(p, &qs) < 1e-6) {
                        continue;
                    }
                    found_here.push(qs);
                    let qs_j = if swap { [qs[2], qs[3], qs[0], qs[1]] } else { qs };
                    if std::env::var("ENVELOPE_DEBUG").is_ok() {
                        eprintln!("saddle on {}-{} between curves {ci} and {cj}: {qs:?}", pair.pa, pair.pb);
                    }
                    inserts[ci].push((ia, u.clamp(0.0, 1.0), qs));
                    inserts[cj].push((jb, v.clamp(0.0, 1.0), qs_j));
                }
            }
        }
    }
    for (ci, mut list) in inserts.into_iter().enumerate() {
        if list.is_empty() {
            continue;
        }
        let c = &mut curves[ci];
        let pair = Pair { shell, pa: c.pa, pb: c.pb };
        let sc = pair.scales();
        let chord = |a: &[f64; 4], b: &[f64; 4]| (0..4).map(|k| ((a[k] - b[k]) / sc[k]).powi(2)).sum::<f64>().sqrt();
        // sort descending by (seg, frac) so earlier indices stay valid while inserting
        list.sort_by(|a, b| b.0.cmp(&a.0).then_with(|| b.1.total_cmp(&a.1)));
        for (seg, _, qs) in list {
            let next = (seg + 1) % c.q.len();
            if chord(&c.q[seg], &qs) < 1e-10 {
                c.q[seg] = qs;
                c.soft[seg] = true;
            } else if chord(&c.q[next], &qs) < 1e-10 {
                c.q[next] = qs;
                c.soft[next] = true;
            } else {
                c.q.insert(seg + 1, qs);
                c.soft.insert(seg + 1, true);
            }
        }
        let mut arc = vec![0.0];
        for w in c.q.windows(2) {
            arc.push(arc.last().unwrap() + chord(&w[0], &w[1]));
        }
        if c.closed {
            arc.push(arc.last().unwrap() + chord(c.q.last().unwrap(), &c.q[0]));
        }
        c.arc = arc;
        c.m2 = spline_m2(&c.q, &c.arc, c.closed);
    }
}

/// Records a join at both curves (once).
fn join(curves: &mut [Traced], ci: usize, j: Join) {
    let back = Join { end: j.other_end, curve: ci, other_end: j.end, swap: j.swap };
    if !curves[ci].joins.contains(&j) {
        curves[ci].joins.push(j);
    }
    if !curves[j.curve].joins.contains(&back) {
        curves[j.curve].joins.push(back);
    }
}

/// Second derivatives of the C2 cubic spline through `q` at parameters `arc` (periodic when
/// closed, `arc` then one longer than `q`; otherwise with parabolic run-out at the ends).
fn spline_m2(q: &[[f64; 4]], arc: &[f64], closed: bool) -> Vec<[f64; 4]> {
    let n = q.len();
    if n < 3 {
        return vec![[0.0; 4]; n];
    }
    let h: Vec<f64> = (0..if closed { n } else { n - 1 }).map(|i| (arc[i + 1] - arc[i]).max(1e-300)).collect();
    // rows: lower, diagonal, upper, right-hand sides
    let mut lo = vec![0.0; n];
    let mut di = vec![0.0; n];
    let mut up = vec![0.0; n];
    let mut rhs = vec![[0.0; 4]; n];
    for i in 0..n {
        if !closed && (i == 0 || i == n - 1) {
            di[i] = 1.0;
            if i == 0 {
                up[i] = -1.0;
            } else {
                lo[i] = -1.0;
            }
            continue;
        }
        let ip = (i + n - 1) % n;
        let inx = (i + 1) % n;
        let (hp, hn) = (h[ip], h[i]);
        lo[i] = hp;
        di[i] = 2.0 * (hp + hn);
        up[i] = hn;
        for c in 0..4 {
            rhs[i][c] = 6.0 * ((q[inx][c] - q[i][c]) / hn - (q[i][c] - q[ip][c]) / hp);
        }
    }
    if !closed {
        return thomas(&lo, &di, &up, &rhs);
    }
    // cyclic: Sherman–Morrison on the corner terms
    let gamma = -di[0];
    let mut d2 = di.clone();
    d2[0] -= gamma;
    d2[n - 1] -= lo[0] * up[n - 1] / gamma;
    let mut lo2 = lo.clone();
    let mut up2 = up.clone();
    lo2[0] = 0.0;
    up2[n - 1] = 0.0;
    let x = thomas(&lo2, &d2, &up2, &rhs);
    let mut uvec = vec![[0.0; 4]; n];
    for c in 0..4 {
        uvec[0][c] = gamma;
        uvec[n - 1][c] = up[n - 1];
    }
    let z = thomas(&lo2, &d2, &up2, &uvec);
    let mut out = x.clone();
    for c in 0..4 {
        let fact = (x[0][c] + lo[0] * x[n - 1][c] / gamma) / (1.0 + z[0][c] + lo[0] * z[n - 1][c] / gamma);
        for i in 0..n {
            out[i][c] = x[i][c] - fact * z[i][c];
        }
    }
    out
}

fn thomas(lo: &[f64], di: &[f64], up: &[f64], rhs: &[[f64; 4]]) -> Vec<[f64; 4]> {
    let n = di.len();
    let mut c = vec![0.0; n];
    let mut d = vec![[0.0; 4]; n];
    c[0] = up[0] / di[0];
    for k in 0..4 {
        d[0][k] = rhs[0][k] / di[0];
    }
    for i in 1..n {
        let m = di[i] - lo[i] * c[i - 1];
        c[i] = up[i] / m;
        for k in 0..4 {
            d[i][k] = (rhs[i][k] - lo[i] * d[i - 1][k]) / m;
        }
    }
    for i in (0..n - 1).rev() {
        for k in 0..4 {
            d[i][k] -= c[i] * d[i + 1][k];
        }
    }
    d
}

fn side_point2(d: [f64; 4], s: Side, f: f64) -> [f64; 2] {
    match s {
        Side::U0 => [d[0], d[2] + f * (d[3] - d[2])],
        Side::U1 => [d[1], d[2] + f * (d[3] - d[2])],
        Side::V0 => [d[0] + f * (d[1] - d[0]), d[2]],
        Side::V1 => [d[0] + f * (d[1] - d[0]), d[3]],
    }
}

/// Marches from the exact point `q` both ways along the crossing curve.
fn march(pair: &Pair, q: [f64; 4], mesh_step: f64) -> Result<Traced, String> {
    let size = pair.shell.size;
    let tol = 1e-12 * size;
    let hmax = mesh_step.min(size / 100.0);
    // points, closed, and a degenerate end to place once the whole curve is known
    let mut halves: Vec<(Vec<[f64; 4]>, bool, Option<EndFix>)> = Vec::new();
    for dir in [1.0, -1.0] {
        let mut pts = vec![q];
        let mut h = hmax * 0.25;
        let (mut tq, mut t3, _) = pair.tangent(&q).ok_or("no tangent at a crossing")?;
        for x in &mut tq {
            *x *= dir;
        }
        t3 = scale(t3, dir);
        let mut closed = false;
        let mut ended = false;
        let mut fix: Option<EndFix> = None;
        let mut travelled = 0.0;
        let mut travelled4 = 0.0;
        let s4 = pair.scales();
        let start3 = pair.fa(&q);
        for _ in 0..400_000 {
            let cur = *pts.last().unwrap();
            // step size in normalised parameters from the 3D step: |dx/ds| along tq
            let s = pair.scales();
            let j = pair.jac(&cur);
            let speed = norm([
                (0..2).map(|k| j[k][0] * tq[k] * s[k]).sum::<f64>(),
                (0..2).map(|k| j[k][1] * tq[k] * s[k]).sum::<f64>(),
                (0..2).map(|k| j[k][2] * tq[k] * s[k]).sum::<f64>(),
            ])
            .max(1e-300);
            let mut accepted = None;
            // the step in the normalised parameters: from the step in space, capped where the
            // curve barely moves in space (by a cuspidal edge, where it turns back in space)
            let mut dlmax = 0.02;
            for _ in 0..60 {
                let dl = (h / speed).min(dlmax);
                let mut pred = cur;
                for k in 0..4 {
                    pred[k] += tq[k] * dl * s[k];
                }
                if let Some(mut nq) = pair.newton(pred, Some((tq, pred)), tol) {
                    if let Some((ntq, nt3, sin)) = pair.tangent(&nq) {
                        // accepted on the curve's course in the parameters, which stays smooth
                        // where its course in space turns back
                        let turn = (0..4).map(|k| ntq[k] * tq[k]).sum::<f64>().abs().clamp(-1.0, 1.0).acos();
                        let d4 = (0..4).map(|k| ((nq[k] - cur[k]) / s[k]).powi(2)).sum::<f64>().sqrt();
                        let jump = norm(sub(pair.fa(&nq), pair.fa(&cur)));
                        if turn < 0.15 && d4 < 2.0 * dl && d4 > 0.2 * dl {
                            if sin < FOLD_SIN && fold_near(pair.shell, pair.pa, &nq[..2], pair.pb, &nq[2..]) >= 0.05 {
                                // two sheets at a small angle: an error in either moves their
                                // crossing by about its size over the angle's sine, so the node is
                                // solved down to the evaluation noise and its place certified in
                                // space, or the crossing is refused
                                let (pq, res) = pair.polish(nq, tq);
                                nq = pq;
                                let eta = 8.0 * f64::EPSILON * size;
                                let unc = pair.space_sensitivity(&nq, tq) * (res + eta);
                                if unc > NODE_ACCURACY * size {
                                    let x = pair.fa(&nq);
                                    return Err(format!(
                                        "patches {} and {} meet at too small an angle (sin {sin:.1e}) to place their crossing to {NODE_ACCURACY:.0e} of the size near ({:.4}, {:.4}, {:.4}) (parameters {:?})",
                                        pair.pa, pair.pb, x[0], x[1], x[2], nq
                                    ));
                                }
                            }
                            let ntq = if (0..4).map(|k| ntq[k] * tq[k]).sum::<f64>() < 0.0 { ntq.map(|x| -x) } else { ntq };
                            let nt3 = if dot(nt3, t3) < 0.0 { scale(nt3, -1.0) } else { nt3 };
                            accepted = Some((nq, ntq, nt3, turn, jump, d4));
                            break;
                        }
                    }
                }
                // where the curve barely moves in space the cap sets the step: halve both
                h *= 0.5;
                dlmax *= 0.5;
                if h < 1e-9 * size && dl < 1e-9 {
                    break;
                }
            }
            let Some((nq, ntq, nt3, turn, jump, d4)) = accepted else {
                let x = pair.fa(&cur);
                return Err(format!(
                    "lost the crossing of patches {} and {} near ({:.4}, {:.4}, {:.4}) at {:?} after {} points (sin {:.2e})",
                    pair.pa, pair.pb, x[0], x[1], x[2], cur, pts.len(), pair.tangent(&cur).map_or(0.0, |t| t.2)
                ));
            };
            // a self-crossing passing its swallowtail's tip: the two pre-images meet there and
            // swap roles, after which the march would only retrace the same curve in space with
            // the views exchanged. The pre-images' difference d runs through zero; a step that
            // reverses d close to zero (relative to the step) has stepped over the tip.
            if pair.pa == pair.pb {
                let (s, d0) = (pair.scales(), [(cur[0] - cur[2]) / pair.scales()[0], (cur[1] - cur[3]) / pair.scales()[1]]);
                let d1 = [(nq[0] - nq[2]) / s[0], (nq[1] - nq[3]) / s[1]];
                let dd = [d1[0] - d0[0], d1[1] - d0[1]];
                let l2 = dd[0] * dd[0] + dd[1] * dd[1];
                if d0[0] * d1[0] + d0[1] * d1[1] < 0.0 && l2 > 0.0 {
                    let w = (-(d0[0] * dd[0] + d0[1] * dd[1]) / l2).clamp(0.0, 1.0);
                    let closest = (d0[0] + w * dd[0]).hypot(d0[1] + w * dd[1]);
                    if closest < 0.5 * l2.sqrt() {
                        if std::env::var("ENVELOPE_DEBUG").is_ok() {
                            eprintln!("stepped over a tip {}-{}: closest {closest:.2e} step {:.2e}", pair.pa, pair.pb, l2.sqrt());
                        }
                        let (_, snap) = fold_gap(pair.shell, pair.pa, &cur[..2], pair.pb, &cur[2..]);
                        fix = Some(EndFix::Fold(snap));
                        ended = true;
                        break;
                    }
                }
            }
            // a fold's end: the two pre-images close in on one point of the raw boundary, where
            // the crossing ends (a swallowtail's tip, or where an end pose's rim turns into the
            // envelope's crease); march in on shrinking steps and end on their common point
            if let Some((_, _, sin)) = pair.tangent(&nq) {
                if sin < FOLD_SIN {
                    let (gap, snap) = fold_gap(pair.shell, pair.pa, &nq[..2], pair.pb, &nq[2..]);
                    if std::env::var("ENVELOPE_DEBUG").is_ok() {
                        eprintln!("fold {}-{}: gap {gap:.3e} sin {sin:.3e} q {nq:?}", pair.pa, pair.pb);
                    }
                    if gap < 1e-4 {
                        pts.push(nq);
                        fix = Some(EndFix::Fold(snap));
                        ended = true;
                        break;
                    }
                    h = h.min(0.25 * gap.min(fold_near(pair.shell, pair.pa, &nq[..2], pair.pb, &nq[2..])) * size);
                }
            }
            // left a domain: solve the end on the side crossed
            if !pair.inside(&nq, 0.0) {
                let end = exit_point(pair, &cur, &nq, tol)
                    .or_else(|| collapsed_end(pair, &cur, &nq, tol))
                    .or_else(|| corner_end(pair, &cur, &nq))
                    .ok_or_else(|| {
                    let x = pair.fa(&cur);
                    if std::env::var("ENVELOPE_DEBUG").is_ok() {
                        eprintln!("no end: from {cur:?} to {nq:?} domains {:?} {:?}", pair.da(), pair.db());
                    }
                    format!("cannot end the crossing of patches {} and {} on a side near ({:.4}, {:.4}, {:.4})", pair.pa, pair.pb, x[0], x[1], x[2])
                })?;
                // leaving next to a corner of both that is one point in space, where the two
                // touch (the sheets pinched or born together there): the side's solution is as
                // ill-placed as the angle is small, and the crossing ends on the corner, placed
                // like a fold's end
                if let Some((_, _, sin)) = pair.tangent(&end) {
                    if sin < FOLD_SIN && pair.pa != pair.pb {
                        let (gap, snap) = fold_gap(pair.shell, pair.pa, &end[..2], pair.pb, &end[2..]);
                        let (lo, hi) = ([pair.da()[0], pair.da()[2], pair.db()[0], pair.db()[2]], [pair.da()[1], pair.da()[3], pair.db()[1], pair.db()[3]]);
                        if gap < 0.05 && (0..4).all(|k| snap[k] == lo[k] || snap[k] == hi[k]) {
                            if norm(sub(pair.fa(&end), pair.fa(&cur))) > 1e-9 * size {
                                pts.push(end);
                            }
                            fix = Some(EndFix::Fold(snap));
                            ended = true;
                            break;
                        }
                    }
                }
                // ending on a glue between the two patches themselves: every point of the glue
                // solves the crossing's equations there, so the end is where the curve, coming
                // from its well-posed part, reaches the glue
                if same_point(pair.shell, &pair.shell.glue, pair.pa, [end[0], end[1]], pair.pb, [end[2], end[3]], 1e-7) {
                    pts.push(end);
                    fix = Some(EndFix::Glue);
                } else if norm(sub(pair.fa(&end), pair.fa(&cur))) > 1e-9 * size {
                    pts.push(end);
                } else {
                    *pts.last_mut().unwrap() = end;
                }
                ended = true;
                break;
            }
            travelled += jump;
            travelled4 += d4;
            let x = pair.fa(&nq);
            let back4 = (0..4).map(|k| ((nq[k] - q[k]) / s4[k]).powi(2)).sum::<f64>().sqrt();
            if dir > 0.0 && travelled4 > 8.0 * d4 && back4 < 0.75 * d4 {
                closed = true;
                break;
            }
            // a crossing of a patch with itself closes in space halfway round its loop of
            // parameter pairs, where the pairs have swapped (the loop is kept as that half)
            let swapped = pair.pa == pair.pb && {
                let qs = [q[2], q[3], q[0], q[1]];
                (0..4).map(|k| ((nq[k] - qs[k]) / s4[k]).powi(2)).sum::<f64>().sqrt() < 0.75 * d4
            };
            if dir > 0.0 && travelled > 4.0 * hmax && norm(sub(x, start3)) < 0.75 * jump.max(h) && swapped {
                closed = true;
                break;
            }
            pts.push(nq);
            tq = ntq;
            t3 = nt3;
            if turn < 0.05 {
                h = (h * 1.5).min(hmax);
            }
        }
        if !closed && !ended {
            return Err("a crossing curve neither closes nor ends".into());
        }
        let is_closed = closed;
        if std::env::var("ENVELOPE_DEBUG").is_ok() {
            eprintln!("half {}-{} dir {dir}: {} points, first {:?} last {:?} closed {closed} fix {}", pair.pa, pair.pb, pts.len(), pts[0], pts.last().unwrap(), fix.is_some());
        }
        halves.push((pts, closed, fix));
        if is_closed {
            break;
        }
    }
    let mut soft_pts: Vec<[u64; 4]> = Vec::new();
    let (q, closed) = if halves.len() == 1 {
        (halves.remove(0).0, true)
    } else {
        let (back, _, fix_back) = halves.remove(1);
        let (fwd, _, fix_fwd) = halves.remove(0);
        let mut all: Vec<[f64; 4]> = back.into_iter().rev().collect();
        all.extend(fwd.into_iter().skip(1));
        // place the degenerate ends on the whole curve (the march may start next to one)
        for (fix, at_end) in [(fix_fwd, true), (fix_back, false)] {
            let Some(fix) = fix else { continue };
            if !at_end {
                all.reverse();
            }
            let tip = all.pop().unwrap();
            if std::env::var("ENVELOPE_DEBUG").is_ok() {
                eprintln!("end fix {}-{} {} tip {tip:?}", pair.pa, pair.pb, matches!(fix, EndFix::Glue));
            }
            let (keep, tail) = match fix {
                EndFix::Glue => glue_end(pair, &all, &tip)?,
                EndFix::Fold(snap) => {
                    all.push(tip);
                    fold_end(pair, &all, &snap)?
                }
            };
            all.truncate(keep);
            for (p, is_soft) in tail {
                if is_soft {
                    soft_pts.push(p.map(f64::to_bits));
                }
                all.push(p);
            }
            if !at_end {
                all.reverse();
            }
        }
        (all, false)
    };
    // parametrised by chord length in the (normalised) parameters of both patches, not in
    // space: at a degenerate end (an envelope's crease, a swallowtail's tip) the curve's speed
    // in space vanishes, while its pre-images stay regular curves
    let sc = pair.scales();
    let chord = |a: &[f64; 4], b: &[f64; 4]| (0..4).map(|k| ((a[k] - b[k]) / sc[k]).powi(2)).sum::<f64>().sqrt();
    let mut arc = vec![0.0];
    for w in q.windows(2) {
        arc.push(arc.last().unwrap() + chord(&w[0], &w[1]));
    }
    if closed {
        // close the parameter through the first point again (a closed curve crosses no seam:
        // the march ends a curve on every side)
        arc.push(arc.last().unwrap() + chord(q.last().unwrap(), &q[0]));
    }
    let soft: Vec<bool> = q.iter().map(|p| soft_pts.contains(&p.map(f64::to_bits))).collect();
    let m2 = spline_m2(&q, &arc, closed);
    Ok(Traced { pa: pair.pa, pb: pair.pb, q, arc, closed, soft, m2, joins: Vec::new() })
}

/// The exact point where the curve from `inq` (inside) to `outq` (outside a domain) leaves it.
/// The end of a crossing curve on a glue the two patches share. There the patches touch (they
/// join tangentially), so the crossing's equations hold all along the glue and cannot place the
/// end, and near it they fix the curve only as well as the shrinking angle allows (with an
/// envelope sheet's crease ending there, worse: the error grows like 1/ρ² at distance ρ). The
/// curve is solved exactly at distances ρ₀·2ᵏ from the glue (along the parameter that meets it
/// transversally) where the measured sensitivity keeps the solution to 1e-10 (normalised), and
/// continued to the glue by the polynomial through those solutions. Returns how many of the
/// marched points to keep (those farther than the solved ones) and the points that replace the
/// rest, each flagged true if it comes from the polynomial (and is not to be refined).
fn glue_end(pair: &Pair, pts: &[[f64; 4]], end: &[f64; 4]) -> Result<(usize, Vec<([f64; 4], bool)>), String> {
    let s = pair.scales();
    let lo = [pair.da()[0], pair.da()[2], pair.db()[0], pair.db()[2]];
    let hi = [pair.da()[1], pair.da()[3], pair.db()[1], pair.db()[3]];
    // the curve meets the glue transversally in one patch's parameters and may touch it
    // tangentially in the other's (a polynomial in that distance would not fit): try every
    // coordinate on its bound and keep the most certain end
    let mut best: Option<(f64, (usize, Vec<([f64; 4], bool)>))> = None;
    let mut why = String::from("a crossing ends on a glue but on no side");
    let mut tries: Vec<Degenerate> = Vec::new();
    for c in 0..4 {
        for bound in [lo[c], hi[c]] {
            if ((end[c] - bound) / s[c]).abs() > 1e-9 {
                continue;
            }
            let sgn = if bound == lo[c] { 1.0 } else { -1.0 };
            tries.push(Degenerate::Glue { c, bound, sgn });
        }
    }
    // where no end is certain enough from the nodes within a twentieth of the patch, the
    // accurate ones may span too short a range to continue from (the sheets touch closely far
    // out): then from farther out, as far as an end comes out certain
    for top in [NEAR, 2.0 * NEAR, 4.0 * NEAR, 8.0 * NEAR] {
        for &kind in &tries {
            match degenerate_end(pair, pts, kind, top) {
                Ok((unc, r)) => {
                    if best.as_ref().is_none_or(|b| unc < b.0) {
                        best = Some((unc, r));
                    }
                }
                Err(e) if top == NEAR => why = e,
                Err(_) => {}
            }
        }
        if best.is_some() {
            break;
        }
    }
    best.map(|b| b.1).ok_or(why)
}

/// How far from a degenerate end (of the patch's domain) the nodes it is continued from begin.
const NEAR: f64 = 0.05;

/// How accurately (in space, of the size) a solution next to a degenerate end must be known to
/// be a node of the continuation to the end.
const NODE_ACCURACY: f64 = 2e-9;

/// Below this sine of their angle, two sheets whose crossing's pre-images are close are taken
/// to be next to a fold's end.
const FOLD_SIN: f64 = 2e-3;
/// How far apart (in space, of the size) two orders of the continuation may put a degenerate
/// end: within the edges' tolerance (the last few hundredths of the curve are continued, and
/// their distance from the faces is measured as edge tolerance).
const END_UNCERTAINTY: f64 = 1e-8;

/// An end of a marched curve on a degenerate locus, placed once the whole curve is known.
#[derive(Clone, Copy)]
enum EndFix {
    /// left the domains on a glue between the two patches (at the curve's last point)
    Glue,
    /// the pre-images closed in on one point (where they meet)
    Fold([f64; 4]),
}

/// A fold's end found by the march (the two pre-images close in on one point of the raw
/// boundary, `snap`): on the diagonal of a patch's crossing with itself, or on a glue.
fn fold_end(pair: &Pair, pts: &[[f64; 4]], snap: &[f64; 4]) -> Result<(usize, Vec<([f64; 4], bool)>), String> {
    let last = *pts.last().unwrap();
    let s = pair.scales();
    if std::env::var("ENVELOPE_DEBUG").is_ok() {
        eprintln!("fold end {}-{}: last {last:?} snap {snap:?}", pair.pa, pair.pb);
    }
    if pair.pa == pair.pb {
        let d = [(last[0] - last[2]) / s[0], (last[1] - last[3]) / s[1]];
        let diag_gap = d[0].hypot(d[1]);
        let (glue_gap, _) = fold_gap(pair.shell, pair.pa, &last[..2], pair.pb, &last[2..]);
        if diag_gap <= glue_gap * 1.001 + 1e-14 {
            let c = if d[0].abs() >= d[1].abs() { 0 } else { 1 };
            let sgn = if d[c] >= 0.0 { 1.0 } else { -1.0 };
            return degenerate_end(pair, pts, Degenerate::Diagonal { c, sgn }, NEAR).map(|x| x.1);
        }
    }
    let (keep, mut tail) = glue_end(pair, pts, snap)?;
    // at a corner of both patches that is one point in space the pre-images meet exactly there:
    // the continuation found it to its accuracy in one patch's parameters, and the end is the
    // corner itself in both
    let (lo, hi) = ([pair.da()[0], pair.da()[2], pair.db()[0], pair.db()[2]], [pair.da()[1], pair.da()[3], pair.db()[1], pair.db()[3]]);
    let corner = pair.pa != pair.pb && (0..4).all(|k| snap[k] == lo[k] || snap[k] == hi[k]);
    if corner {
        if let Some(last) = tail.last_mut() {
            let size = pair.shell.size;
            let off = norm(sub(pair.fa(&last.0), pair.fa(snap))).max(norm(sub(pair.fb(&last.0), pair.fb(snap))));
            if off > END_UNCERTAINTY * size {
                return Err(format!("the end of a crossing at a corner of both patches is uncertain ({:.1e} of the size)", off / size));
            }
            last.0 = *snap;
        }
    }
    Ok((keep, tail))
}

/// Where a crossing curve's equations hold identically: a glue between the two patches (`c`
/// is the coordinate that runs into its `bound`, from the side `sgn`), or, for a patch's
/// crossing with itself, the diagonal (both pre-images the same point: a swallowtail's tip),
/// approached along coordinate `c` of the two pre-images' difference.
#[derive(Clone, Copy, Debug)]
enum Degenerate {
    Glue { c: usize, bound: f64, sgn: f64 },
    Diagonal { c: usize, sgn: f64 },
}

/// The end of a crossing curve on a degenerate locus (see [`Degenerate`]): near it the
/// crossing's equations fix the curve only as well as the shrinking angle allows (with an
/// envelope sheet's crease ending there, the error grows like 1/ρ² at distance ρ, at a
/// swallowtail's tip like 1/ρ³). The curve is solved exactly at distances ρ₀·0.75ᵏ from the
/// locus where the measured sensitivity keeps the solution to 2e-9 (normalised), and continued to the locus by the polynomial through the
/// nearest solutions; two orders of that polynomial must agree on the end to 1e-7. Returns how
/// many of the marched points to keep and the points that replace the rest, each flagged true
/// if it comes from the polynomial (and is not to be refined).
fn degenerate_end(pair: &Pair, pts: &[[f64; 4]], kind: Degenerate, top: f64) -> Result<(f64, (usize, Vec<([f64; 4], bool)>)), String> {
    let s = pair.scales();
    let rho = |q: &[f64; 4]| match kind {
        Degenerate::Glue { c, bound, .. } => ((q[c] - bound) / s[c]).abs(),
        Degenerate::Diagonal { c, .. } => ((q[c] - q[c + 2]) / s[c]).abs(),
    };
    // only the run of points that approaches the locus steadily (the curve may come back to
    // the same side elsewhere)
    let mut run = pts.len() - 1;
    while run > 0 && rho(&pts[run - 1]) >= rho(&pts[run]) {
        run -= 1;
    }
    let pts_all = pts;
    let pts = &pts[run..];
    let reach = pts.iter().map(rho).fold(0.0, f64::max);
    let size = pair.shell.size;
    let tol = 1e-14 * size;
    // evaluation noise of F_a − F_b: a few ulps of the coordinates
    let eta = 8.0 * f64::EPSILON * size;
    let mut w = [0.0; 4];
    match kind {
        Degenerate::Glue { c, .. } => w[c] = 1.0,
        Degenerate::Diagonal { c, .. } => {
            w[c] = std::f64::consts::FRAC_1_SQRT_2;
            w[c + 2] = -std::f64::consts::FRAC_1_SQRT_2;
        }
    }
    let place = |r: f64, seed: [f64; 4]| -> [f64; 4] {
        let mut g = seed;
        match kind {
            Degenerate::Glue { c, bound, sgn } => g[c] = bound + sgn * r * s[c],
            Degenerate::Diagonal { c, sgn } => {
                let m = 0.5 * (seed[c] + seed[c + 2]);
                g[c] = m + 0.5 * sgn * r * s[c];
                g[c + 2] = m - 0.5 * sgn * r * s[c];
            }
        }
        g
    };
    // a node is a point of the crossing on the patches, or past a side of one where the
    // patch's formula carries on into the patch glued there (a periodic seam: checked at the
    // node, in space)
    let solve = |r: f64, seed: [f64; 4]| -> Option<[f64; 4]> {
        let g = place(r, seed);
        let q = pair.newton(g, Some((w, g)), tol)?;
        let on = |p: usize, uv: [f64; 2]| {
            let d = pair.shell.patches[p].domain();
            let inside = uv[0] >= d[0] - 1e-12 * (d[1] - d[0])
                && uv[0] <= d[1] + 1e-12 * (d[1] - d[0])
                && uv[1] >= d[2] - 1e-12 * (d[3] - d[2])
                && uv[1] <= d[3] + 1e-12 * (d[3] - d[2]);
            inside || carried_across(pair.shell, p, uv)
        };
        (on(pair.pa, [q[0], q[1]]) && on(pair.pb, [q[2], q[3]])).then_some(q)
    };
    // the fit's degree (checked against one less) and how far out it reaches, in multiples of
    // the nearest node's distance: over 16 times, a quartic leaves terms of the size of the
    // nodes' noise out (the tumbling torus at tube ×1.11: 5e-9 against 5e-10 for the quintic)
    const NODES: usize = 5;
    const FIT_SPAN: f64 = 16.0;
    // nodes close together: the continuation is fitted to all of them in the least-squares
    // sense, which averages their noise where the accurate range is short
    const RATIO: f64 = 0.9;
    let r_top = (0.45 * reach).min(top);
    let seed_at = |r: f64| *pts.iter().min_by(|a, b| (rho(a) - r).abs().total_cmp(&(rho(b) - r).abs())).unwrap();
    // solve from the top down while accurate: nodes r_top / 2^k
    let mut nodes: Vec<(f64, [f64; 4])> = Vec::new();
    // each node's accuracy in space (the weight of its equation in the fit)
    let mut accs: Vec<f64> = Vec::new();
    if std::env::var("ENVELOPE_DEBUG").is_ok() {
        eprintln!("  degenerate end: run {} of {} points, reach {reach:.3e}, r_top {r_top:.3e}, last {:?}", pts.len(), pts_all.len(), pts.last());
        for p in pts_all.iter().rev().take(6) {
            eprintln!("    pt {p:?} rho {:.3e} sin {:?}", rho(p), pair.tangent(p).map(|t| t.2));
        }
    }
    // first up from the top of the marched run, where the run is short (it starts on a seam
    // or a glue near the end), while the nodes go on across the seam: the farther nodes are the
    // more accurate, and a fit over a short range amplifies the nearer ones' noise
    let mut up: Vec<(f64, [f64; 4], f64)> = Vec::new();
    if r_top < NEAR {
        let mut prev: Vec<[f64; 4]> = Vec::new();
        let mut r = r_top / RATIO;
        let mut seed = seed_at(r_top);
        while r <= NEAR {
            let Some(q) = solve(r, seed) else { break };
            // the same branch: within a step of where the last two nodes point
            if let [.., p2, p1] = prev.as_slice() {
                let pred: Vec<f64> = (0..4).map(|k| p1[k] + (p1[k] - p2[k]) / RATIO).collect();
                let jump = (0..4).map(|k| ((q[k] - pred[k]) / s[k]).abs()).fold(0.0, f64::max);
                let stride = (0..4).map(|k| ((p1[k] - p2[k]) / s[k]).abs()).fold(0.0, f64::max);
                if jump > stride {
                    break;
                }
            }
            let acc = pair.space_sensitivity(&q, w) * eta;
            if acc > NODE_ACCURACY * size {
                break;
            }
            up.push((r, q, acc.max(f64::MIN_POSITIVE)));
            seed = q;
            if let Some(p1) = prev.last() {
                for k in 0..4 {
                    seed[k] = q[k] + (q[k] - p1[k]) / RATIO;
                }
            }
            prev.push(q);
            r /= RATIO;
        }
    }
    for (r, q, a) in up.iter().rev() {
        nodes.push((*r, *q));
        accs.push(*a);
    }
    let mut seed = seed_at(r_top);
    let mut r = r_top;
    while let Some(q) = solve(r, seed).or_else(|| solve(r, seed_at(r))) {
        if std::env::var("ENVELOPE_DEBUG").is_ok() {
            eprintln!(
                "  node r {r:.3e} accuracy {:.2e} in space {:.2e} sin {:?} q {q:?}",
                pair.sensitivity(&q, w) * eta,
                pair.space_sensitivity(&q, w) * eta / size,
                pair.tangent(&q).map(|t| t.2)
            );
        }
        // accurate where the point is: in space
        let acc = pair.space_sensitivity(&q, w) * eta;
        if acc > NODE_ACCURACY * size {
            break;
        }
        nodes.push((r, q));
        accs.push(acc.max(f64::MIN_POSITIVE));
        seed = q;
        if nodes.len() >= 2 {
            let p = nodes[nodes.len() - 2].1;
            for k in 0..4 {
                seed[k] = q[k] + (q[k] - p[k]) * RATIO;
            }
        }
        r *= RATIO;
        if r < 1e-9 {
            break;
        }
    }
    if nodes.len() < NODES + 1 {
        return Err(format!(
            "the degenerate end of a crossing cannot be placed: only {} accurate solutions near it",
            nodes.len()
        ));
    }
    // the continuation: polynomials in r fitted, each node weighted by its accuracy, to the
    // nodes from the nearest accurate one out to 16 times as far (farther ones only add the
    // higher terms the degree leaves out)
    let r_low = nodes.last().unwrap().0;
    let fit: Vec<(f64, [f64; 4], f64)> =
        nodes.iter().zip(&accs).filter(|(n, _)| n.0 <= FIT_SPAN * r_low * (1.0 + 1e-12)).map(|(n, a)| (n.0, n.1, *a)).collect();
    if fit.len() < NODES + 2 {
        return Err("the degenerate end of a crossing cannot be placed: too few distinct solutions near it".into());
    }
    let r_join = fit[0].0;
    let coef = |deg: usize| -> Option<Vec<[f64; 4]>> {
        let rows: Vec<Vec<f64>> = fit.iter().map(|n| (0..=deg).map(|j| (n.0 / r_join).powi(j as i32) / n.2).collect()).collect();
        let mut out = vec![[0.0; 4]; deg + 1];
        for k in 0..4 {
            let rhs: Vec<f64> = fit.iter().map(|n| n.1[k] / n.2).collect();
            let c = least_squares(&rows, &rhs)?;
            for j in 0..=deg {
                out[j][k] = c[j];
            }
        }
        Some(out)
    };
    let (Some(c_hi), Some(c_lo)) = (coef(NODES), coef(NODES - 1)) else {
        return Err("the degenerate end of a crossing cannot be placed: its continuation is singular".into());
    };
    let poly = |x: f64, c: &Vec<[f64; 4]>| -> [f64; 4] {
        let mut out = [0.0; 4];
        for k in 0..4 {
            out[k] = c.iter().rev().fold(0.0, |acc, cj| acc * (x / r_join) + cj[k]);
        }
        out
    };
    let e_hi = poly(0.0, &c_hi);
    let e_lo = poly(0.0, &c_lo);
    // how far apart in space the two orders put the end (on either patch)
    let unc = norm(sub(pair.fa(&e_hi), pair.fa(&e_lo))).max(norm(sub(pair.fb(&e_hi), pair.fb(&e_lo)))) / size;
    if std::env::var("ENVELOPE_DEBUG").is_ok() {
        eprintln!("degenerate end: nodes {} fitted {} lowest {r_low:.3e} end {e_hi:?} uncertainty {unc:.2e}", nodes.len(), fit.len());
    }
    if unc > END_UNCERTAINTY {
        return Err(format!("the degenerate end of a crossing is uncertain ({unc:.1e} of the size)"));
    }
    // keep the marched points beyond the top node, then the nodes, then the polynomial's
    let keep = run + pts.iter().position(|p| rho(p) < r_top).unwrap_or(pts.len()).max(1);
    let _ = pts_all;
    // solved points down to the polynomial's farthest node (the curve is refined by Newton
    // there), then the polynomial, densely, from that node to the locus (not refined: nearer
    // than its farthest node the solutions are noisier, and joining them would kink the curve)
    // (only nodes within the marched run: those past it lie beyond the patch's side)
    let r_tail = r_join.min(r_top);
    let mut tail: Vec<([f64; 4], bool)> = nodes.iter().filter(|n| n.0 >= r_tail && n.0 <= r_top * (1.0 + 1e-12)).map(|n| (n.1, false)).collect();
    for i in (1..48).rev() {
        let x = r_tail * i as f64 / 48.0;
        tail.push((poly(x, &c_hi), true));
    }
    let q = place(0.0, e_hi);
    let (gap, snap) = fold_gap(pair.shell, pair.pa, &q[..2], pair.pb, &q[2..]);
    if std::env::var("ENVELOPE_DEBUG").is_ok() {
        eprintln!("   end candidate: uncertainty {unc:.2e} gap {gap:.2e}");
    }
    // the continued curve must itself reach the locus: its two pre-images meet there (in the
    // parameters, or, on a patch only a sliver wide, to the edges' tolerance in space)
    let off = norm(sub(pair.fa(&q), pair.fa(&snap))).max(norm(sub(pair.fb(&q), pair.fb(&snap)))) / size;
    if gap > 1e-6 && off > END_UNCERTAINTY {
        return Err(format!("a crossing's degenerate end does not close up ({gap:.1e})"));
    }
    tail.push((snap, true));
    Ok((unc.max(gap.min(off)), (keep, tail)))
}

/// Whether `uv`, a little past a side of patch `p`, is carried on by the patch's own formula
/// into the patch glued along that side: the glued patch, at the point as far in from its side
/// as `uv` is out (in each patch's share of its domain), gives the same point in space, to
/// 1e-12 of the size (a periodic seam does; sheets that only meet along the glue do not).
fn carried_across(shell: &RawShell, p: usize, uv: [f64; 2]) -> bool {
    let d = shell.patches[p].domain();
    let (su, sv) = (d[1] - d[0], d[3] - d[2]);
    let (fu, fv) = ((uv[0] - d[0]) / su, (uv[1] - d[2]) / sv);
    // past exactly one side, by a little
    let (side, out, along) = match (fu < 0.0, fu > 1.0, fv < 0.0, fv > 1.0) {
        (true, false, false, false) => (Side::U0, -fu, fv),
        (false, true, false, false) => (Side::U1, fu - 1.0, fv),
        (false, false, true, false) => (Side::V0, -fv, fu),
        (false, false, false, true) => (Side::V1, fv - 1.0, fu),
        _ => return false,
    };
    if out > 0.25 {
        return false;
    }
    let Some(g) = shell.glue.iter().find(|g| (g.pa == p && g.a == side) || (g.pb == p && g.b == side)) else {
        return false;
    };
    let (p2, s2) = if g.pa == p && g.a == side { (g.pb, g.b) } else { (g.pa, g.a) };
    let f2 = if g.flip { 1.0 - along } else { along };
    let d2 = shell.patches[p2].domain();
    let (su2, sv2) = (d2[1] - d2[0], d2[3] - d2[2]);
    let uv2 = match s2 {
        Side::U0 => [d2[0] + out * su2, d2[2] + f2 * sv2],
        Side::U1 => [d2[1] - out * su2, d2[2] + f2 * sv2],
        Side::V0 => [d2[0] + f2 * su2, d2[2] + out * sv2],
        Side::V1 => [d2[0] + f2 * su2, d2[3] - out * sv2],
    };
    norm(sub(shell.patches[p].eval(uv[0], uv[1]), shell.patches[p2].eval(uv2[0], uv2[1]))) <= 1e-12 * shell.size
}

/// The least-squares solution of `rows · x = rhs` (Householder QR), or `None` when the columns
/// are dependent.
fn least_squares(rows: &[Vec<f64>], rhs: &[f64]) -> Option<Vec<f64>> {
    let (m, n) = (rows.len(), rows.first()?.len());
    if m < n {
        return None;
    }
    let mut a: Vec<Vec<f64>> = rows.to_vec();
    let mut b = rhs.to_vec();
    for j in 0..n {
        let norm_j = (j..m).map(|i| a[i][j] * a[i][j]).sum::<f64>().sqrt();
        let scale = (0..m).map(|i| a[i][j].abs()).fold(0.0, f64::max);
        if norm_j <= 1e-13 * scale.max(f64::MIN_POSITIVE) || norm_j == 0.0 {
            return None;
        }
        let alpha = if a[j][j] > 0.0 { -norm_j } else { norm_j };
        let mut v: Vec<f64> = (j..m).map(|i| a[i][j]).collect();
        v[0] -= alpha;
        let vv = v.iter().map(|x| x * x).sum::<f64>();
        if vv == 0.0 {
            continue;
        }
        for c in j..n {
            let d = (j..m).map(|i| v[i - j] * a[i][c]).sum::<f64>() * 2.0 / vv;
            for i in j..m {
                a[i][c] -= d * v[i - j];
            }
        }
        let d = (j..m).map(|i| v[i - j] * b[i]).sum::<f64>() * 2.0 / vv;
        for i in j..m {
            b[i] -= d * v[i - j];
        }
    }
    let mut x = vec![0.0; n];
    for j in (0..n).rev() {
        let s: f64 = (j + 1..n).map(|c| a[j][c] * x[c]).sum();
        x[j] = (b[j] - s) / a[j][j];
    }
    Some(x)
}

/// Where a crossing runs into a point at which corners of both patches meet (sheets that start
/// together at an event: there they are tangent, and no side of either solves the end): that
/// common corner, if the step that left the domain heads to within its own length of it.
/// Where a crossing runs into a collapsed side (one point in space: a sheet born at a point)
/// the side's equations are singular, and no exit is solved on it: the end is that point, at
/// the parameter along the side the chord reaches, with the other patch's point put on it by
/// Gauss–Newton. (Snapping to a corner of both instead would run the curve along the side, a
/// stretch of parameters that does not move in space.)
fn collapsed_end(pair: &Pair, inq: &[f64; 4], outq: &[f64; 4], tol: f64) -> Option<[f64; 4]> {
    let (a, b) = (pair.da(), pair.db());
    let sides = [(0, a[0], Side::U0, 0), (0, a[1], Side::U1, 0), (1, a[2], Side::V0, 0), (1, a[3], Side::V1, 0), (2, b[0], Side::U0, 1), (2, b[1], Side::U1, 1), (3, b[2], Side::V0, 1), (3, b[3], Side::V1, 1)];
    let mut best: Option<(f64, usize, f64, usize)> = None;
    for &(k, edge, sd, which) in &sides {
        let p = if which == 0 { pair.pa } else { pair.pb };
        if !pair.shell.collapsed.contains(&(p, sd)) {
            continue;
        }
        let d = outq[k] - inq[k];
        let lo_side = matches!(sd, Side::U0 | Side::V0);
        let out = if lo_side { outq[k] < edge } else { outq[k] > edge };
        if d == 0.0 || !out {
            continue;
        }
        let f = ((edge - inq[k]) / d).clamp(0.0, 1.0);
        if best.is_none_or(|bb| f < bb.0) {
            best = Some((f, k, edge, which));
        }
    }
    let (f, k, edge, which) = best?;
    let mut q = [0.0; 4];
    for i in 0..4 {
        q[i] = inq[i] + f * (outq[i] - inq[i]);
    }
    q[k] = edge;
    // the point, and the other patch's parameters on it
    let (pc, po, off) = if which == 0 { (pair.pa, pair.pb, 2) } else { (pair.pb, pair.pa, 0) };
    let own = if which == 0 { 0 } else { 2 };
    let x = pair.shell.patches[pc].eval(q[own], q[own + 1]);
    let other = &*pair.shell.patches[po];
    let mut uv = [q[off], q[off + 1]];
    for _ in 0..30 {
        let r = sub(x, other.eval(uv[0], uv[1]));
        if norm(r) <= tol {
            break;
        }
        let (pu, pv) = crate::patch::derivs(other, uv[0], uv[1]);
        let (aa, bb, cc) = (dot(pu, pu), dot(pu, pv), dot(pv, pv));
        let det = aa * cc - bb * bb;
        if det.is_nan() || det <= 0.0 {
            return None;
        }
        let (ru, rv) = (dot(pu, r), dot(pv, r));
        uv[0] += (cc * ru - bb * rv) / det;
        uv[1] += (aa * rv - bb * ru) / det;
    }
    if norm(sub(x, other.eval(uv[0], uv[1]))) > tol || !pair.inside(&{ let mut t = q; t[off] = uv[0]; t[off + 1] = uv[1]; t }, 1e-9) {
        return None;
    }
    q[off] = uv[0];
    q[off + 1] = uv[1];
    Some(q)
}

fn corner_end(pair: &Pair, inq: &[f64; 4], outq: &[f64; 4]) -> Option<[f64; 4]> {
    let (a, b) = (pair.da(), pair.db());
    let size = pair.shell.size;
    let x_in = pair.fa(inq);
    let step = norm(sub(pair.fa(outq), x_in)).max(norm(sub(pair.fb(outq), pair.fb(inq))));
    let mut best: Option<(f64, [f64; 4])> = None;
    for ca in [[a[0], a[2]], [a[1], a[2]], [a[0], a[3]], [a[1], a[3]]] {
        let xa = pair.shell.patches[pair.pa].eval(ca[0], ca[1]);
        if norm(sub(xa, x_in)) > 2.0 * step + 1e-9 * size {
            continue;
        }
        for cb in [[b[0], b[2]], [b[1], b[2]], [b[0], b[3]], [b[1], b[3]]] {
            let xb = pair.shell.patches[pair.pb].eval(cb[0], cb[1]);
            let gap = norm(sub(xa, xb));
            if gap <= 1e-9 * size && best.is_none_or(|bb| norm(sub(xa, x_in)) < bb.0) {
                best = Some((norm(sub(xa, x_in)), [ca[0], ca[1], cb[0], cb[1]]));
            }
        }
    }
    best.map(|b| b.1)
}

fn exit_point(pair: &Pair, inq: &[f64; 4], outq: &[f64; 4], tol: f64) -> Option<[f64; 4]> {
    let a = pair.da();
    let b = pair.db();
    let bounds = [(0, a[0], a[1]), (1, a[2], a[3]), (2, b[0], b[1]), (3, b[2], b[3])];
    // the first side crossed along the chord
    let mut best: Option<(f64, usize, f64)> = None;
    for &(k, lo, hi) in &bounds {
        for &edge in &[lo, hi] {
            let d = outq[k] - inq[k];
            if d == 0.0 {
                continue;
            }
            // a start a rounding beyond the side (a march begun on it) leaves at once
            let f = ((edge - inq[k]) / d).max(0.0);
            let crossing_out = (edge == lo && outq[k] < lo) || (edge == hi && outq[k] > hi);
            if crossing_out && f <= 1.0 && best.is_none_or(|bb| f < bb.0) {
                best = Some((f, k, edge));
            }
        }
    }
    let (f, k, edge) = best?;
    let mut guess = *inq;
    for c in 0..4 {
        guess[c] = inq[c] + (outq[c] - inq[c]) * f;
    }
    guess[k] = edge;
    let mut w = [0.0; 4];
    w[k] = 1.0;
    let q = pair.newton(guess, Some((w, guess)), tol)?;
    let mut q = q;
    q[k] = edge;
    pair.inside(&q, 1e-9).then_some(q)
}

/// Whether `a` and `b` are one crossing, decided from the crossing equations, not from how near
/// their polylines run: two true crossings can run as near as two traces of one (the two sides
/// of a sliver where sheets nearly touch), and dropping one loses a real edge.
///
/// Polylines that part farther than the march's chords can stray from the curve (`NEAR`: steps
/// of at most 0.02 turning under 0.15 sag under 4e-4, normalised) are different curves, or at
/// most overlapping pieces, which are kept. Otherwise, at seven of `b`'s nodes spread along its
/// length, the parameter `k` along which the crossing moves fastest is fixed, and the square
/// system (the three equations of `F_a = F_b` and `q_k = p_k`) is solved from `b`'s node and
/// from `a`'s own point on that hyperplane (its curve as [`Traced::eval`] defines it). With `β`
/// the norm of the system's inverse Jacobian, `L` its Jacobian's Lipschitz constant (measured
/// next to the root, doubled) and `r` the residuals plus the evaluation noise, each solution lies
/// within `δ = 2βr` of a root (Kantorovich, checked: `β²Lr ≤ 1/4`), and two roots lie at least
/// `2/(βL)` apart. So the two solutions are one root when `d + δ_a + δ_b < 2/(βL)` and two when
/// `d > δ_a + δ_b`, `d` their distance. A node where neither holds, the system too near singular
/// to tell (next to a swallowtail's tip, where a sheet's crossing with itself has its two
/// pre-images merge), decides nothing.
///
/// One root at a node is a regular point of the crossing set (the 3×4 Jacobian has rank 3), on
/// one smooth branch; each trace follows its branch through regular points, so two traces through
/// one regular root are one branch wherever both run. The curves are one when a node says one
/// and none says two, two when a node says two and none says one, and anything else (no node
/// decides, or the traces part) is refused.
///
/// `L` is measured by differences, not bounded, so this is strong numerical evidence rather than
/// a proof. Ends that differ by up to `NEAR` are left to the junction step ([`junction`]).
pub(crate) fn same_curve(shell: &RawShell, a: &Traced, b: &Traced) -> Result<bool, String> {
    const NEAR: f64 = 1e-3;
    if (a.pa, a.pb) != (b.pa, b.pb) || a.q.len() < 2 || b.q.len() < 2 {
        return Ok(false);
    }
    let pair = Pair { shell, pa: a.pa, pb: a.pb };
    let (da, db) = (shell.patches[a.pa].domain(), shell.patches[a.pb].domain());
    let sc = pair.scales();
    let lo = [da[0], da[2], db[0], db[2]];
    let norm4 = |q: &[f64; 4]| -> [f64; 4] { std::array::from_fn(|k| (q[k] - lo[k]) / sc[k]) };
    // the distance (normalised) from `p` to `c`'s polyline
    let dist_to = |p: [f64; 4], c: &Traced| -> f64 {
        let mut best = f64::INFINITY;
        for w in c.q.windows(2) {
            let (x, y) = (norm4(&w[0]), norm4(&w[1]));
            let e: [f64; 4] = std::array::from_fn(|k| y[k] - x[k]);
            let ee: f64 = e.iter().map(|v| v * v).sum();
            let f = if ee > 0.0 { ((0..4).map(|k| (p[k] - x[k]) * e[k]).sum::<f64>() / ee).clamp(0.0, 1.0) } else { 0.0 };
            best = best.min((0..4).map(|k| (p[k] - x[k] - f * e[k]).powi(2)).sum::<f64>().sqrt());
        }
        best
    };
    let sw = |q: &[f64; 4]| [q[2], q[3], q[0], q[1]];
    let within = |x: &Traced, y: &Traced, swap: bool| x.q.iter().all(|q| dist_to(norm4(&if swap { sw(q) } else { *q }), y) <= NEAR);
    let swap = if within(a, b, false) && within(b, a, false) {
        false
    } else if a.pa == a.pb && within(a, b, true) && within(b, a, true) {
        true
    } else {
        return Ok(false);
    };
    // b's nodes, in a's order of the patches (only starts: the roots are solved from them), seven
    // spread along its length (nodes crowd where the crossing nears a swallowtail's tip, where
    // the equations are worst conditioned)
    let nodes: Vec<[f64; 4]> = b.q.iter().map(|q| if swap { sw(q) } else { *q }).collect();
    let total = b.length();
    let mut picks: Vec<usize> = (0..7)
        .map(|i| {
            let s = total * i as f64 / 6.0;
            (0..b.arc.len()).min_by(|&x, &y| (b.arc[x] - s).abs().total_cmp(&(b.arc[y] - s).abs())).unwrap()
        })
        .collect();
    picks.dedup();
    let eta = 8.0 * f64::EPSILON * shell.size;
    let tol = 1e-12 * shell.size;
    // a's own exact point whose k-th parameter is p's: a's curve as `Traced::eval` defines it
    // (the curve every later step uses), by bisection on its arc length over the chord nearest
    // `p` that spans p's value; a point off its crossing (a guide where Newton failed) is none
    let point_of = |p: [f64; 4], k: usize| -> Option<[f64; 4]> {
        let pn = norm4(&p);
        let mut best: Option<(f64, usize)> = None;
        for i in 0..a.q.len() - 1 {
            if (a.q[i][k] - p[k]) * (a.q[i + 1][k] - p[k]) > 0.0 {
                continue;
            }
            let (u, v) = (norm4(&a.q[i]), norm4(&a.q[i + 1]));
            let dd = (0..4).map(|c| (0.5 * (u[c] + v[c]) - pn[c]).powi(2)).sum::<f64>().sqrt();
            if best.is_none_or(|b| dd < b.0) {
                best = Some((dd, i));
            }
        }
        let Some((_, i)) = best else {
            // past a's end along `k` (two traces of one crossing end on one side, each end
            // placed to its own accuracy): from the end of `a` nearest `p`
            let (e0, e1) = (a.q[0], *a.q.last().unwrap());
            let d = |e: &[f64; 4]| {
                let en = norm4(e);
                (0..4).map(|c| (en[c] - pn[c]).powi(2)).sum::<f64>().sqrt()
            };
            let e = if d(&e0) <= d(&e1) { e0 } else { e1 };
            return (d(&e) <= NEAR && norm(pair.residual(&e)) <= 1e-11 * shell.size).then_some(e);
        };
        let flo = a.q[i][k] - p[k];
        let (mut lo, mut hi) = (a.arc[i], a.arc[i + 1]);
        for _ in 0..80 {
            if hi - lo <= 1e-15 * a.length() {
                break;
            }
            let mid = 0.5 * (lo + hi);
            if ((a.eval(shell, mid)[k] - p[k]) > 0.0) == (flo > 0.0) {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let q = a.eval(shell, 0.5 * (lo + hi));
        (norm(pair.residual(&q)) <= 1e-11 * shell.size).then_some(q)
    };
    let (mut one, mut two) = (0usize, 0usize);
    for &i in &picks {
        let p = nodes[i];
        let dbg = std::env::var("ENVELOPE_DEBUG").is_ok();
        let Some((tq, _, _)) = pair.tangent(&p) else {
            if dbg {
                eprintln!("same_curve {}-{} node {i}: no tangent", a.pa, a.pb);
            }
            continue;
        };
        let k = (0..4).max_by(|&x, &y| tq[x].abs().total_cmp(&tq[y].abs())).unwrap();
        let mut w = [0.0; 4];
        w[k] = 1.0;
        let Some(sa) = point_of(p, k) else {
            if dbg {
                eprintln!("same_curve {}-{} node {i}: a has no exact point on its hyperplane", a.pa, a.pb);
            }
            continue;
        };
        let solve = |x: [f64; 4]| pair.newton(x, Some((w, p)), tol).map(|q| pair.polish(q, w).0);
        let (Some(qa), Some(qb)) = (solve(sa), solve(p)) else {
            if dbg {
                eprintln!("same_curve {}-{} node {i}: Newton fails from {:?} or {:?}", a.pa, a.pb, sa, p);
            }
            continue;
        };
        let beta = square_inverse_norm(&pair, &qb, k);
        let l = jacobian_lipschitz(&pair, &qb);
        let (ra, rb) = (norm(pair.residual(&qa)) + eta, norm(pair.residual(&qb)) + eta);
        if !(beta.is_finite() && l.is_finite()) || beta * beta * l * ra.max(rb) > 0.25 {
            if dbg {
                eprintln!("same_curve {}-{} node {i}: β {beta:.2e} L {l:.2e} r {:.2e}: too near singular", a.pa, a.pb, ra.max(rb));
            }
            continue;
        }
        let (xa, xb) = (norm4(&qa), norm4(&qb));
        let d = (0..4).map(|c| (xa[c] - xb[c]).powi(2)).sum::<f64>().sqrt();
        let (dla, dlb) = (2.0 * beta * ra, 2.0 * beta * rb);
        let unique = if l > 0.0 { 2.0 / (beta * l) } else { f64::INFINITY };
        let is_one = d + dla + dlb < unique;
        let is_two = d > dla + dlb;
        if dbg {
            eprintln!("same_curve {}-{} node {i}: d {d:.2e} δ {:.2e} unique {unique:.2e} β {beta:.2e} L {l:.2e}", a.pa, a.pb, dla + dlb);
        }
        match (is_one, is_two) {
            (true, false) => one += 1,
            (false, true) => two += 1,
            (true, true) => return Err(format!("the crossing equations of patches {} and {} contradict their own bounds near {:?}", a.pa, a.pb, p)),
            (false, false) => {}
        }
    }
    if two == 0 && one >= 1 {
        Ok(true)
    } else if one == 0 && two >= 1 {
        Ok(false)
    } else {
        if std::env::var("ENVELOPE_DEBUG").is_ok() {
            eprintln!("same_curve undecided (swap {swap}):\n  a {} nodes {:?} .. {:?}\n  b {} nodes {:?} .. {:?}", a.q.len(), a.q[0], a.q.last().unwrap(), b.q.len(), b.q[0], b.q.last().unwrap());
        }
        Err(format!(
            "two crossings of patches {} and {} run together and cannot be told one or two from their equations ({one} nodes say one, {two} say two, of {})",
            a.pa,
            a.pb,
            picks.len()
        ))
    }
}

impl Traced {
    /// The exact point at arc length `s` (clamped; wraps when closed).
    /// The guide spline's derivative at `s`: the curve's tangent in both patches' parameters.
    /// Next to a cuspidal edge the exact points are fixed across the edge only to about √ε, so a
    /// difference quotient of [`Traced::eval`] over a short step is noise there; the guide is
    /// smooth, and its tangent is the curve's to the trace's resolution (directions only: the
    /// points themselves are still the exact ones).
    pub fn guide_tangent(&self, s: f64) -> [f64; 4] {
        let n = self.q.len();
        let total = *self.arc.last().unwrap();
        let s = if self.closed { s.rem_euclid(total) } else { s.clamp(0.0, total) };
        let k = match self.arc.binary_search_by(|x| x.total_cmp(&s)) {
            Ok(i) => i.min(self.arc.len() - 2),
            Err(i) => i - 1,
        };
        let (s0, s1) = (self.arc[k], self.arc[k + 1]);
        let h = (s1 - s0).max(1e-300);
        let (q0, q1) = (self.q[k % n], self.q[(k + 1) % n]);
        let (m0, m1) = (self.m2[k % n], self.m2[(k + 1) % n]);
        let a = (s1 - s) / h;
        let b = 1.0 - a;
        std::array::from_fn(|c| (q1[c] - q0[c]) / h - (3.0 * a * a - 1.0) / 6.0 * h * m0[c] + (3.0 * b * b - 1.0) / 6.0 * h * m1[c])
    }

    pub fn eval(&self, shell: &RawShell, s: f64) -> [f64; 4] {
        let n = self.q.len();
        let total = *self.arc.last().unwrap();
        let mut s = s;
        if self.closed {
            s = s.rem_euclid(total);
        } else {
            s = s.clamp(0.0, total);
        }
        let pt = |i: usize| -> [f64; 4] { self.q[i % n] };
        // segment
        let k = match self.arc.binary_search_by(|x| x.total_cmp(&s)) {
            Ok(i) => {
                if i < n {
                    return self.q[i];
                }
                return self.q[0];
            }
            Err(i) => i - 1,
        };
        // a C2 cubic spline through the traced points guides the exact point: the hyperplane
        // it is solved on moves smoothly with s, so the curve's parametrisation is smooth too
        // (a C1 guide would leave jumps in its second derivative that fits cannot follow)
        let (s0, s1) = (self.arc[k], self.arc[k + 1]);
        let h = (s1 - s0).max(1e-300);
        let (q0, q1) = (pt(k), pt(k + 1));
        let (m0, m1) = (self.m2[k], self.m2[(k + 1) % n]);
        let a = (s1 - s) / h;
        let b = 1.0 - a;
        let mut g = [0.0; 4];
        let mut t = [0.0; 4];
        for c in 0..4 {
            g[c] = a * q0[c] + b * q1[c] + ((a * a * a - a) * m0[c] + (b * b * b - b) * m1[c]) * h * h / 6.0;
            t[c] = (q1[c] - q0[c]) / h - (3.0 * a * a - 1.0) / 6.0 * h * m0[c] + (3.0 * b * b - 1.0) / 6.0 * h * m1[c];
        }
        let pair = Pair { shell, pa: self.pa, pb: self.pb };
        let sc = pair.scales();
        let mut w = [t[0] * sc[0], t[1] * sc[1], t[2] * sc[2], t[3] * sc[3]];
        let l: f64 = w.iter().map(|x| x * x).sum::<f64>().sqrt();
        for x in &mut w {
            *x /= l.max(1e-300);
        }
        if self.soft[k] || self.soft[(k + 1) % n] {
            // next to a degenerate end the traced points are extrapolated, and the guide through
            // them is only as good as they are; the exact crossing on the guide's hyperplane is
            // still well defined in space (its position along the sheets' common tangent is
            // what is ill-conditioned, and in space that costs the rounding over the sheets'
            // angle), so it is taken where Newton settles near the guide
            // (on a sheet's crossing with itself the swapped pair is a solution too, and next to
            // the tip, where the two pre-images meet, it is near: the point must stay nearer the
            // guide than a quarter of the pre-images' distance)
            let apart = if self.pa == self.pb { ((g[0] - g[2]) / sc[0]).hypot((g[1] - g[3]) / sc[1]) } else { f64::INFINITY };
            return match pair.newton(g, Some((w, g)), 1e-13 * shell.size) {
                Some(q) if (0..4).map(|c| ((q[c] - g[c]) / sc[c]).powi(2)).sum::<f64>().sqrt() < (1e-4f64).min(0.25 * apart) => q,
                _ => g,
            };
        }
        match pair.newton(g, Some((w, g)), 1e-13 * shell.size) {
            Some(q) => q,
            None => {
                if std::env::var("ENVELOPE_DEBUG").is_ok() {
                    eprintln!(
                        "eval: newton failed at s {s} of {total} on curve {}-{}, sin {:?}",
                        self.pa,
                        self.pb,
                        pair.tangent(&g).map(|t| t.2)
                    );
                }
                g
            }
        }
    }

    pub fn length(&self) -> f64 {
        *self.arc.last().unwrap()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::patch::Patch;

    struct Plane;
    impl Patch for Plane {
        fn eval(&self, u: f64, v: f64) -> V3 {
            [u, v, 0.0]
        }
        fn domain(&self) -> [f64; 4] {
            [0.0, 1.0, 0.0, 1.0]
        }
    }
    /// z = k (u − c0)(u − c1): crosses the plane z = 0 along u = c0 and u = c1.
    struct Trough {
        k: f64,
        c0: f64,
        c1: f64,
    }
    impl Patch for Trough {
        fn eval(&self, u: f64, v: f64) -> V3 {
            [u, v, self.k * (u - self.c0) * (u - self.c1)]
        }
        fn domain(&self) -> [f64; 4] {
            [0.0, 1.0, 0.0, 1.0]
        }
        fn derivs(&self, u: f64, _v: f64) -> Option<(V3, V3)> {
            Some(([1.0, 0.0, self.k * (2.0 * u - self.c0 - self.c1)], [0.0, 1.0, 0.0]))
        }
    }
    fn shell(c0: f64, c1: f64) -> RawShell<'static> {
        RawShell {
            patches: vec![Box::new(Plane), Box::new(Trough { k: 4.0, c0, c1 })],
            glue: Vec::new(),
            inside: Box::new(|_| 1.0),
            size: 1.0,
            free: Vec::new(),
            collapsed: Vec::new(),
            work_sd: None,
            embedded: 0..0,
        }
    }
    /// The crossing u = c of the plane (patch 0) and the trough (patch 1), as traced: exact nodes
    /// along v, offset by `jitter` (a second trace of one crossing lands within the solver's
    /// tolerance of the first, not on it).
    fn line(c: f64, jitter: f64, n: usize) -> Traced {
        let q: Vec<[f64; 4]> = (0..=n).map(|i| {
            let v = i as f64 / n as f64;
            [c + jitter, v, c + jitter, v + jitter]
        }).collect();
        let arc = (0..=n).map(|i| i as f64 / n as f64).collect();
        Traced { pa: 0, pb: 1, m2: vec![[0.0; 4]; q.len()], soft: vec![false; q.len()], q, arc, closed: false, joins: Vec::new() }
    }

    /// Two true crossings 1e-5 apart (closer, in normalised parameters, than the 1e-4 the
    /// polylines' distance used to call one) both survive: from each one's nodes Newton settles
    /// on its own root, and the roots are far apart against their certified errors.
    #[test]
    fn two_crossings_1e_5_apart_are_two() {
        let (c0, c1) = (0.5, 0.5 + 1e-5);
        let sh = shell(c0, c1);
        assert_eq!(same_curve(&sh, &line(c0, 0.0, 10), &line(c1, 0.0, 10)), Ok(false));
        assert_eq!(same_curve(&sh, &line(c1, 0.0, 10), &line(c0, 0.0, 13)), Ok(false));
    }

    /// One crossing traced twice, the second within the solver's tolerance of the first and with
    /// other nodes, is one.
    #[test]
    fn one_crossing_traced_twice_is_one() {
        let (c0, c1) = (0.5, 0.5 + 1e-5);
        let sh = shell(c0, c1);
        assert_eq!(same_curve(&sh, &line(c0, 0.0, 10), &line(c0, 3e-14, 13)), Ok(true));
        assert_eq!(same_curve(&sh, &line(c1, 2e-14, 7), &line(c1, 0.0, 10)), Ok(true));
    }

    /// Where the sheets are too near tangent for the equations to tell the roots apart (the
    /// trough's two crossings 1e-12 apart, at an angle of 4e-12), the question is refused.
    #[test]
    fn crossings_too_near_tangent_to_tell_are_refused() {
        let (c0, c1) = (0.5, 0.5 + 1e-12);
        let sh = shell(c0, c1);
        assert!(same_curve(&sh, &line(c0, 0.0, 10), &line(c1, 0.0, 10)).is_err());
    }
}

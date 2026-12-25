//! Meet curves of the layered sweep: where the tool's place at the start meets its place at the
//! end.
//!
//! Along the path through `q` the motion from `t0` to `t1` (length `L`) sweeps the tool's
//! intervals `[aᵢ, bᵢ]` shifted, and two consecutive intervals merge into one group where the gap
//! between them is at most `L`. Where the gap is exactly `L` the exit `bᵢ` carried to the end and
//! the next entry `aᵢ₊₁` at the start are one point: the place where the end placement's leading
//! face meets the start placement's trailing face (the two halves of a ring's hole, slid by less
//! than its width, walling the lens it keeps). Its shadow is no shadow of an edge or of a
//! characteristic curve, but the groups, so the sheets and walls, change across it; it is an arc
//! of the arrangement like theirs.
//!
//! A meet curve is a pair of points `P_a = S_a(u_a, v_a)` on the trailing face and
//! `P_b = S_b(u_b, v_b)` on the leading face with `P_a = M(P_b)`, `M` the motion over `L` (a rigid
//! map): three equations in four unknowns, a regular curve wherever the two surfaces cross
//! transversally, followed by continuation on its own 3D length and solved exactly (Newton, to
//! rounding) at any point. It ends where `P_a` stops trailing or `P_b` stops leading (there it
//! runs into a characteristic curve, whose shadow it touches) or where either leaves its face (an
//! edge). Its shadow `q(P_a) = q(P_b)` is the arc.

use crate::error::{Result, SweepError};
use crate::motion::Frame;
use crate::sheetcurve::solve4;
use crate::tool::Tool;
use crate::v3::*;

/// The unknowns: `(u_a, v_a, u_b, v_b)`.
pub(crate) type Y4 = [f64; 4];

/// The rigid map of the motion over its length: `x ↦ R x + c`.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Rigid {
    rows: [V3; 3],
    c: V3,
}

impl Rigid {
    pub fn of_trsf(t: &occt_gp::Trsf) -> Rigid {
        let at = |x: V3| from_pnt(&pnt(x).transformed(t));
        let c = at([0.0; 3]);
        let cols = [
            sub(at([1.0, 0.0, 0.0]), c),
            sub(at([0.0, 1.0, 0.0]), c),
            sub(at([0.0, 0.0, 1.0]), c),
        ];
        let rows = [
            [cols[0][0], cols[1][0], cols[2][0]],
            [cols[0][1], cols[1][1], cols[2][1]],
            [cols[0][2], cols[1][2], cols[2][2]],
        ];
        Rigid { rows, c }
    }

    /// The inverse map.
    pub fn inverse(&self) -> Rigid {
        let r = &self.rows;
        let rows = [
            [r[0][0], r[1][0], r[2][0]],
            [r[0][1], r[1][1], r[2][1]],
            [r[0][2], r[1][2], r[2][2]],
        ];
        let t = Rigid { rows, c: [0.0; 3] };
        let c = mul(t.rot(self.c), -1.0);
        Rigid { rows, c }
    }

    /// A box holding the map's image of the box `b` (`[x0, y0, z0, x1, y1, z1]`): the box of
    /// its corners' images, which hold the image of the whole box (a rigid map takes the box's
    /// convex hull to theirs).
    pub fn box_image(&self, b: [f64; 6]) -> [f64; 6] {
        let mut out = [
            f64::INFINITY,
            f64::INFINITY,
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::NEG_INFINITY,
            f64::NEG_INFINITY,
        ];
        for k in 0..8 {
            let x = [
                b[3 * (k & 1)],
                b[1 + 3 * ((k >> 1) & 1)],
                b[2 + 3 * ((k >> 2) & 1)],
            ];
            let y = self.apply(x);
            for a in 0..3 {
                out[a] = out[a].min(y[a]);
                out[3 + a] = out[3 + a].max(y[a]);
            }
        }
        out
    }

    fn rot(&self, v: V3) -> V3 {
        [
            dot(self.rows[0], v),
            dot(self.rows[1], v),
            dot(self.rows[2], v),
        ]
    }

    fn apply(&self, x: V3) -> V3 {
        add(self.rot(x), self.c)
    }
}

/// A traced meet curve: the faces, and its nodes in order (each exact) with their shadows.
#[derive(Clone, Debug)]
pub(crate) struct MeetCurve {
    pub fa: usize,
    pub fb: usize,
    pub nodes: Vec<Y4>,
    pub qs: Vec<V2>,
    pub map: Rigid,
}

/// The residual `P_a − M(P_b)`, its Jacobian rows, and `P_a` with its tangents.
#[allow(clippy::type_complexity)]
fn eval(tl: &Tool, fa: usize, fb: usize, map: &Rigid, y: Y4) -> (V3, [Y4; 3], V3, V3, V3) {
    let (pa, au, av) = tl.faces[fa].d1(y[0], y[1]);
    let (pb, bu, bv) = tl.faces[fb].d1(y[2], y[3]);
    let r = sub(pa, map.apply(pb));
    let (rbu, rbv) = (map.rot(bu), map.rot(bv));
    let mut j = [[0.0; 4]; 3];
    for (k, row) in j.iter_mut().enumerate() {
        *row = [au[k], av[k], -rbu[k], -rbv[k]];
    }
    (r, j, pa, au, av)
}

/// The null direction of a 3 × 4 Jacobian (its 3 × 3 minors).
fn null(j: &[Y4; 3]) -> Y4 {
    let minor = |skip: usize| -> f64 {
        let cols: Vec<usize> = (0..4).filter(|&c| c != skip).collect();
        let row = |r: usize| [j[r][cols[0]], j[r][cols[1]], j[r][cols[2]]];
        dot(row(0), cross(row(1), row(2)))
    };
    [minor(0), -minor(1), minor(2), -minor(3)]
}

fn add4(a: Y4, b: Y4) -> Y4 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2], a[3] + b[3]]
}

fn mul4(a: Y4, s: f64) -> Y4 {
    [a[0] * s, a[1] * s, a[2] * s, a[3] * s]
}

fn dot4(a: Y4, b: Y4) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3]
}

/// Newton on the three equations and a fourth, `c · y = c · y0 + rc`, to `tol` in 3D.
fn correct(
    tl: &Tool,
    fa: usize,
    fb: usize,
    map: &Rigid,
    y0: Y4,
    extra: &dyn Fn(Y4) -> (f64, Y4),
    tol: f64,
) -> Option<Y4> {
    let mut y = y0;
    let mut best = f64::INFINITY;
    let mut stall = 0;
    for _ in 0..60 {
        let (r, j, _, _, _) = eval(tl, fa, fb, map, y);
        let (re, je) = extra(y);
        let rn = norm(r) + re.abs();
        if !rn.is_finite() {
            return None;
        }
        if rn <= tol {
            return Some(y);
        }
        if rn < 0.5 * best {
            stall = 0;
        } else {
            stall += 1;
            if stall > 4 {
                return None;
            }
        }
        best = best.min(rn);
        let dy = solve4([j[0], j[1], j[2], je], [-r[0], -r[1], -r[2], -re])?;
        y = add4(y, dy);
    }
    None
}

impl MeetCurve {
    /// The parameter range: `[0, n − 1]` over the nodes.
    pub fn span(&self) -> f64 {
        (self.nodes.len() - 1) as f64
    }

    /// The exact point at `s`: between nodes, where the curve crosses the line through the
    /// chord's point square to the chord in the shadow.
    pub fn point(&self, tl: &Tool, fr: &Frame, sref: f64, s: f64) -> (Y4, V3) {
        let n = self.nodes.len() - 1;
        let s = s.clamp(0.0, n as f64);
        let i = (s.floor() as usize).min(n - 1);
        let w = s - i as f64;
        let at = |y: Y4| tl.faces[self.fa].point(y[0], y[1]);
        if w <= 0.0 {
            return (self.nodes[i], at(self.nodes[i]));
        }
        if w >= 1.0 {
            return (self.nodes[i + 1], at(self.nodes[i + 1]));
        }
        let y0 = add4(mul4(self.nodes[i], 1.0 - w), mul4(self.nodes[i + 1], w));
        let (q0, q1) = (self.qs[i], self.qs[i + 1]);
        let ch = sub2(q1, q0);
        let len = norm2(ch);
        if len <= 0.0 {
            return (y0, at(y0));
        }
        let cu = mul2(ch, 1.0 / len);
        let qt = lerp2(q0, q1, w);
        let fa = &tl.faces[self.fa];
        let extra = |y: Y4| -> (f64, Y4) {
            let (p, su, sv) = fa.d1(y[0], y[1]);
            let dq = fr.dproject(p);
            let q = fr.project(p, sref).0;
            let g = |d: V3| dot2([dot(dq[0], d), dot(dq[1], d)], cu);
            (dot2(sub2(q, qt), cu), [g(su), g(sv), 0.0, 0.0])
        };
        let tol = 1e-14 * tl.scale;
        match correct(tl, self.fa, self.fb, &self.map, y0, &extra, tol) {
            Some(y) => (y, at(y)),
            None => (y0, at(y0)),
        }
    }
}

/// Follow the meet curve through the solution near `seed` both ways until it ends (see the
/// module docs). `None` when the seed does not converge onto a regular point of the curve.
pub(crate) fn trace(
    tl: &Tool,
    fr: &Frame,
    sref: f64,
    map: Rigid,
    fa: usize,
    fb: usize,
    seed: Y4,
) -> Result<Option<MeetCurve>> {
    let scale = tl.scale;
    let tol = 1e-13 * scale;
    // the seed onto the curve, held across it by the minimal step (the fourth row: the
    // seed's own null direction)
    let (_, j0, _, _, _) = eval(tl, fa, fb, &map, seed);
    let n0 = null(&j0);
    let hold = |c: Y4, y0: Y4| move |y: Y4| (dot4(c, y) - dot4(c, y0), c);
    let Some(start) = correct(tl, fa, fb, &map, seed, &hold(n0, seed), tol) else {
        return Ok(None);
    };
    // the unit tangent by 3D length of `P_a`, oriented along `along`
    let tangent = |y: Y4, along: Y4| -> Option<Y4> {
        let (_, j, _, au, av) = eval(tl, fa, fb, &map, y);
        let n = null(&j);
        let sp = norm(add(mul(au, n[0]), mul(av, n[1])));
        if !sp.is_finite() || sp <= 0.0 {
            return None;
        }
        let t = mul4(n, 1.0 / sp);
        Some(if dot4(t, along) < 0.0 {
            mul4(t, -1.0)
        } else {
            t
        })
    };
    // still a meet: both points on their faces, the start's trailing and the end's leading
    let alive = |y: Y4| -> bool {
        let (ga, gb) = (&tl.faces[fa], &tl.faces[fb]);
        if !ga.inside(y[0], y[1]) || !gb.inside(y[2], y[3]) {
            return false;
        }
        let (pa, pb) = (ga.point(y[0], y[1]), gb.point(y[2], y[3]));
        dot(ga.normal(y[0], y[1]), fr.velocity(pa)) < 0.0
            && dot(gb.normal(y[2], y[3]), fr.velocity(pb)) > 0.0
    };
    if !alive(start) {
        return Ok(None);
    }
    let t_start = tangent(start, n0).ok_or_else(|| {
        SweepError::Envelope("the tool's start and end places meet tangentially".into())
    })?;
    let hmax = 0.05 * scale;
    let hmin = 1e-7 * scale;
    let mut halves: Vec<Vec<Y4>> = Vec::new();
    for dir in [1.0, -1.0] {
        let mut out: Vec<Y4> = Vec::new();
        let mut y = start;
        let mut t = mul4(t_start, dir);
        let mut h = 0.01 * scale;
        let p_start = tl.faces[fa].point(start[0], start[1]);
        let step = |y: Y4, t: Y4, h: f64| -> Option<Y4> {
            let yp = add4(y, mul4(t, h));
            correct(tl, fa, fb, &map, yp, &hold(t, yp), tol)
        };
        loop {
            if out.len() > 20_000 {
                return Err(SweepError::Envelope(
                    "a curve where the tool's start and end places meet does not end".into(),
                ));
            }
            let Some(yn) = step(y, t, h) else {
                h *= 0.5;
                if h < hmin {
                    return Err(SweepError::Envelope(
                        "a curve where the tool's start and end places meet could not be followed"
                            .into(),
                    ));
                }
                continue;
            };
            let Some(tn) = tangent(yn, t) else {
                return Err(SweepError::Envelope(
                    "the tool's start and end places meet tangentially".into(),
                ));
            };
            // turning too fast for the step: halve it
            if dot4(tn, t) / (dot4(t, t).sqrt() * dot4(tn, tn).sqrt()) < 0.995 && h > hmin {
                h *= 0.5;
                continue;
            }
            if !alive(yn) {
                // the end, between y (alive) and the step h (not): bisect the step
                let (mut lo, mut hi) = (0.0, h);
                let mut last = y;
                for _ in 0..60 {
                    let m = 0.5 * (lo + hi);
                    match step(y, t, m) {
                        Some(ym) if alive(ym) => {
                            lo = m;
                            last = ym;
                        }
                        Some(_) => hi = m,
                        None => break,
                    }
                    if hi - lo <= 1e-15 * scale {
                        break;
                    }
                }
                out.push(last);
                break;
            }
            // back at the start: a closed curve
            let pn = tl.faces[fa].point(yn[0], yn[1]);
            if out.len() > 4 && norm(sub(pn, p_start)) < 0.5 * h {
                return Err(SweepError::Envelope(
                    "the tool's start and end places meet along a closed curve, which the layered sweep does not take yet".into(),
                ));
            }
            out.push(yn);
            y = yn;
            t = tn;
            h = (1.5 * h).min(hmax);
        }
        halves.push(out);
    }
    let mut nodes: Vec<Y4> = halves[1].iter().rev().copied().collect();
    nodes.push(start);
    nodes.extend(halves[0].iter().copied());
    // drop nodes closer than rounding to their neighbour (an end found on the last step)
    nodes.dedup_by(|a, b| {
        let (pa, pb) = (
            tl.faces[fa].point(a[0], a[1]),
            tl.faces[fa].point(b[0], b[1]),
        );
        norm(sub(pa, pb)) <= 1e-12 * scale
    });
    if nodes.len() < 2 {
        return Ok(None);
    }
    let qs = nodes
        .iter()
        .map(|y| fr.project(tl.faces[fa].point(y[0], y[1]), sref).0)
        .collect();
    Ok(Some(MeetCurve {
        fa,
        fb,
        nodes,
        qs,
        map,
    }))
}

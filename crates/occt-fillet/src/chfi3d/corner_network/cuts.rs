// Copyright (c) 2026 occt-rs contributors
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Where rounds end: against each other at a corner, against a wall, at a ball resting on three
//! faces. Every curve is solved for on the surfaces it lies on, then fitted.

use super::canal::{Path, RoundSurface, Support};
use super::fit::*;
use crate::error::{Error, Result};

/// How far a fitted curve may be off the surfaces it runs on: aimed at, and refused past.
const CURVE_TOL: (f64, f64) = (1e-9, 1e-7);
/// Residual at which a point counts as lying on two surfaces.
const ON_BOTH: f64 = 1e-9;
/// The least sine of the angle at which two rounds, or a round and a wall, may cross where they
/// meet on a common face. Below it their crossing is not located well enough to be certified.
const MIN_CROSSING: f64 = 1e-2;

/// One round as seen from a corner: `t` runs from its contact with the corner's common face (0) to
/// its other contact (1).
#[derive(Clone, Copy)]
pub(super) struct Arm<'a> {
    pub path: &'a Path,
    pub surf: &'a RoundSurface,
    /// The common face is the round's second support.
    pub flip: bool,
    /// The corner is at this end (0 or 1) of the round.
    pub end: usize,
}

impl Arm<'_> {
    fn at(&self, a: f64, t: f64) -> Option<(V3, V3, V3)> {
        let (p, pa, ps) = self.surf.d1(a, if self.flip { 1.0 - t } else { t })?;
        Some((p, pa, if self.flip { mul(ps, -1.0) } else { ps }))
    }
    /// The sign of `a` going away from the corner, along the part of the round that is kept.
    pub(super) fn out(&self) -> f64 {
        if self.end == 0 {
            1.0
        } else {
            -1.0
        }
    }
    /// Which of the round's supports the common face is.
    fn near(&self) -> usize {
        usize::from(self.flip)
    }
    /// The round's `t` at the parameter `q` of its arc as a rational quadratic.
    fn t_at(&self, x: &[f64; 4], q: f64) -> Option<f64> {
        let n = |i: usize| {
            self.path.sup[i]
                .normal(x[2 * i], x[2 * i + 1])
                .map(|n| mul(n, -1.0))
        };
        Some(self.surf.s_at(q, n(self.near())?, n(1 - self.near())?))
    }
    /// The ball at the contacts `x`, and the point `q` along its arc from the common face.
    fn ball(&self, x: &[f64], q: f64) -> Option<Ball> {
        let r = self.path.r;
        let (n, f) = (self.near(), 1 - self.near());
        let a = self.path.sup[n].offset(x[2 * n], x[2 * n + 1], r)?;
        let b = self.path.sup[f].offset(x[2 * f], x[2 * f + 1], r)?;
        let (e0, e1) = (mul(a.n, -1.0), mul(b.n, -1.0));
        let s = add(e0, e1);
        let l = norm(s);
        if l < 1e-3 {
            return None;
        }
        let m = mul(s, 1.0 / l);
        // The arc's control vectors are e0, m and e1 (the middle one with its weight taken in).
        let (b0, b1, b2) = ((1.0 - q) * (1.0 - q), 2.0 * q * (1.0 - q), q * q);
        let v = add(add(mul(e0, b0), mul(m, b1)), mul(e1, b2));
        let k = norm(v);
        let d = mul(v, 1.0 / k);
        let flat = |w: V3, d: V3| sub(w, mul(d, dot(w, d)));
        let turn = |de0: V3, de1: V3| {
            let dm = mul(flat(add(de0, de1), m), 1.0 / l);
            mul(
                flat(add(add(mul(de0, b0), mul(dm, b1)), mul(de1, b2)), d),
                r / k,
            )
        };
        let o = [0.0; 3];
        let dv = add(
            add(mul(e0, -2.0 * (1.0 - q)), mul(m, 2.0 - 4.0 * q)),
            mul(e1, 2.0 * q),
        );
        let mut out = Ball {
            p: add(a.c, mul(d, r)),
            gap: sub(a.c, b.c),
            d_gap: [o; 4],
            d_p: [o; 4],
            d_q: mul(flat(dv, d), r / k),
        };
        out.d_gap[2 * n] = a.cu;
        out.d_gap[2 * n + 1] = a.cv;
        out.d_gap[2 * f] = mul(b.cu, -1.0);
        out.d_gap[2 * f + 1] = mul(b.cv, -1.0);
        out.d_p[2 * n] = add(a.cu, turn(mul(a.nu, -1.0), o));
        out.d_p[2 * n + 1] = add(a.cv, turn(mul(a.nv, -1.0), o));
        out.d_p[2 * f] = turn(o, mul(b.nu, -1.0));
        out.d_p[2 * f + 1] = turn(o, mul(b.nv, -1.0));
        Some(out)
    }
    fn start(&self) -> f64 {
        self.path.at_vertex[self.end]
    }
}

/// A point of a round as a function of its ball's contacts: it is one when `gap` closes.
struct Ball {
    p: V3,
    gap: V3,
    /// By the contacts' four parameters.
    d_gap: [V3; 4],
    d_p: [V3; 4],
    /// Of `p` by the arc's parameter.
    d_q: V3,
}

/// Two rounds cut by each other at a corner (ChFi3d_Builder::PerformTwoCornerbyInter): beyond a convex
/// crease each runs on until it meets the other, at an `inner` corner, whose crease is concave, until
/// the other covers it.
///
/// `lead` is the round whose far contact the crossing reaches first. There (`f1`) its own far face,
/// carried on past the corner's crease, takes over as what bounds the other round, up to the crease
/// (`k2`), unless the crossing reaches both far contacts at once.
pub(super) struct TwoCut {
    /// The leading round is the second one given.
    pub swapped: bool,
    /// `[p; 3], a of the leading round, a and t of the other, t of the leading round` over the last.
    pub crossing: Fitted,
    /// `[p; 3], a and t of the other round, u, v on the leading round's far face`, over [0, 1].
    pub beyond: Option<Fitted>,
    pub h: V3,
    pub f1: V3,
    pub k2: V3,
    /// `a` of the leading round at its contacts with the common and its far face.
    pub lead_a: [f64; 2],
    pub other_a: [f64; 2],
}

pub(super) fn two_cut(x: Arm, y: Arm, fx: &Support, fy: &Support, inner: bool) -> Result<TwoCut> {
    if let Some(c) = two_cut_led_by(x, y, fx, inner)? {
        return Ok(c);
    }
    if let Some(mut c) = two_cut_led_by(y, x, fy, inner)? {
        c.swapped = true;
        return Ok(c);
    }
    Err(Error::NotDone(
        "two rounds of a corner do not cross between their faces",
    ))
}

fn too_flat() -> Error {
    Error::NotImplemented("two rounds of a corner run into each other nearly in line")
}

/// `None` when the crossing leaves `y` over its far contact before it does `x`.
fn two_cut_led_by(x: Arm, y: Arm, far: &Support, inner: bool) -> Result<Option<TwoCut>> {
    let r = x.path.r;
    let lost = || Error::NotDone("the crossing of two rounds at a corner could not be followed");
    let short = || Error::NotDone("two rounds of a corner do not reach each other");

    // Where the two contact lines on the common face cross: there the two balls are one.
    let (mut ax, mut ay) = (x.start(), y.start());
    let mut gap = f64::INFINITY;
    let mut both = (x.path.at(ax)?, y.path.at(ay)?);
    for _ in 0..60 {
        let (_, pa, _) = x.at(ax, 0.0).ok_or_else(short)?;
        let (_, qa, _) = y.at(ay, 0.0).ok_or_else(short)?;
        let d = sub(both.0.p[x.near()], both.1.p[y.near()]);
        gap = norm(d);
        let (pp, pq, qq) = (dot(pa, pa), dot(pa, qa), dot(qa, qa));
        let s = solve([[pp, -pq], [-pq, qq]], [-dot(d, pa), dot(d, qa)]).ok_or_else(too_flat)?;
        let l = (s[0].abs() * pp.sqrt()).max(s[1].abs() * qq.sqrt());
        let k = if l > r { r / l } else { 1.0 };
        ax += k * s[0];
        ay += k * s[1];
        both = (x.path.at(ax)?, y.path.at(ay)?);
        if l < 1e-13 * (1.0 + norm(both.0.c)) {
            break;
        }
    }
    if gap > ON_BOTH {
        return Err(short());
    }
    let (_, pa, _) = x.at(ax, 0.0).ok_or_else(short)?;
    let (_, qa, _) = y.at(ay, 0.0).ok_or_else(short)?;
    let h = mul(add(both.0.p[x.near()], both.1.p[y.near()]), 0.5);
    let dx = mul(unit(pa).ok_or_else(lost)?, x.out());
    let dy = mul(unit(qa).ok_or_else(lost)?, y.out());
    if norm(cross(dx, dy)) < MIN_CROSSING {
        return Err(too_flat());
    }

    // Two round bars of one radius whose axes cross meet in the plane that halves their angle:
    // near `h` the crossing runs along it, and it is where each point is first looked for.
    let c = both.0.c;
    let m = unit(sub(dx, dy)).ok_or_else(too_flat)?;
    let on_mitre = |arm: Arm, a0: f64, t: f64| -> Option<f64> {
        let mut a = a0;
        for _ in 0..20 {
            let (p, pa, _) = arm.at(a, t)?;
            let s = -dot(sub(p, c), m) / dot(pa, m);
            a += s.clamp(-r, r);
            if s.abs() < 1e-9 * r {
                break;
            }
        }
        Some(a)
    };
    // On the fitted surfaces, a first estimate.
    let meet = |t: f64, g: [f64; 3]| -> Option<[f64; 3]> {
        newton(
            g,
            10.0 * ON_BOTH,
            r,
            |v| {
                let (p, pa, _) = x.at(v[0], t)?;
                let (q, qa, qt) = y.at(v[1], v[2])?;
                Some((sub(p, q), [0, 1, 2].map(|k| [pa[k], -qa[k], -qt[k]])))
            },
            |dx, j| {
                (0..3)
                    .map(|k| dx[k].abs() * norm([j[0][k], j[1][k], j[2][k]]))
                    .fold(0.0, f64::max)
            },
        )
    };
    // The two balls that leave one point, `q` along the arc of the leading one. The rounds touch
    // the common face at `h`, and so each other: the least error of a fitted surface moves their
    // crossing there by any amount, so it is solved for on the balls' own faces.
    let touch = |q: f64, g: [f64; 9]| -> Option<[f64; 9]> {
        newton(
            g,
            0.1 * ON_BOTH,
            r,
            |z| {
                let (u, w) = (x.ball(&z[0..4], q)?, y.ball(&z[4..8], z[8])?);
                let mut f = [0.0; 9];
                let mut j = [[0.0; 9]; 9];
                for k in 0..3 {
                    f[k] = u.gap[k];
                    f[3 + k] = w.gap[k];
                    f[6 + k] = u.p[k] - w.p[k];
                    for i in 0..4 {
                        j[k][i] = u.d_gap[i][k];
                        j[3 + k][4 + i] = w.d_gap[i][k];
                        j[6 + k][i] = u.d_p[i][k];
                        j[6 + k][4 + i] = -w.d_p[i][k];
                    }
                    j[6 + k][8] = -w.d_q[k];
                }
                Some((f, j))
            },
            |dx, j| {
                let size = |i: usize| (0..9).map(|k| j[k][i].abs()).fold(0.0, f64::max);
                (0..9).map(|i| dx[i].abs() * size(i)).fold(0.0, f64::max)
            },
        )
    };
    // Per step: the balls' contacts and the other round's `q`; then both `a`, both `t`.
    const N: usize = 32;
    let mut table: Vec<([f64; 9], [f64; 4])> = Vec::with_capacity(N + 1);
    let mut z0 = [0.0; 9];
    z0[..4].copy_from_slice(&both.0.x);
    z0[4..8].copy_from_slice(&both.1.x);
    table.push((z0, [ax, ay, 0.0, 0.0]));
    let places = |z: &[f64; 9], q: f64| -> Option<[f64; 4]> {
        let (zx, zy): ([f64; 4], [f64; 4]) = (z[..4].try_into().ok()?, z[4..8].try_into().ok()?);
        Some([
            x.path.locate(&zx)?,
            y.path.locate(&zy)?,
            x.t_at(&zx, q)?,
            y.t_at(&zy, z[8])?,
        ])
    };
    for i in 1..=N {
        let q = i as f64 / N as f64;
        let n = table.len();
        let ahead = (n >= 3).then(|| {
            let mut z = [0.0; 9];
            for (k, z) in z.iter_mut().enumerate() {
                *z = 3.0 * (table[n - 1].0[k] - table[n - 2].0[k]) + table[n - 3].0[k];
            }
            z
        });
        let mitre = || -> Option<[f64; 9]> {
            let e = both.0.spokes(r);
            let t = x.surf.s_at(q, e[x.near()], e[1 - x.near()]);
            let last = table[n - 1].1;
            let v = meet(t, [on_mitre(x, last[0], t)?, on_mitre(y, last[1], t)?, t])?;
            let (sx, sy) = (x.path.at(v[0]).ok()?, y.path.at(v[1]).ok()?);
            let mut z = [0.0; 9];
            z[..4].copy_from_slice(&sx.x);
            z[4..8].copy_from_slice(&sy.x);
            let e = sy.spokes(r);
            z[8] = y.surf.q_at(v[2], e[y.near()], e[1 - y.near()]);
            Some(z)
        };
        // On the kept side of each round its surface runs out of the other's ball, at an inner corner into it.
        let kept = |z: &[f64; 9]| -> bool {
            let Some(v) = places(z, q) else { return false };
            let (Some((p, pa, _)), Some((_, qa, _))) = (x.at(v[0], v[2]), y.at(v[1], v[3])) else {
                return false;
            };
            let (Ok(cx), Ok(cy)) = (x.path.at(v[0]), y.path.at(v[1])) else {
                return false;
            };
            let way = if inner { -1.0 } else { 1.0 };
            way * dot(sub(p, cy.c), pa) * x.out() > 0.0 && way * dot(sub(p, cx.c), qa) * y.out() > 0.0
        };
        let found = ahead
            .and_then(|g| touch(q, g))
            .filter(kept)
            .or_else(|| mitre().and_then(|g| touch(q, g)).filter(kept));
        let Some(z) = found else {
            // Past y's far contact the two surfaces may part.
            if n >= 2 && table[n - 1].0[8] > 0.8 {
                return Ok(None);
            }
            return Err(lost());
        };
        if z[8] > 1.0 + 1e-9 {
            return Ok(None);
        }
        let v = places(&z, q).ok_or_else(lost)?;
        // A step along the arc, and no farther than the corner lets the two part.
        if (v[0] - table[n - 1].1[0]).abs() > r || (v[1] - table[n - 1].1[1]).abs() > r {
            return Err(lost());
        }
        table.push((z, v));
    }
    let guess = |q: f64| {
        // The parabola through the three nearest steps.
        let i = ((q * N as f64).round() as usize).clamp(1, N - 1);
        let w = q * N as f64 - i as f64;
        let l = [0.5 * w * (w - 1.0), 1.0 - w * w, 0.5 * w * (w + 1.0)];
        let mut z = [0.0; 9];
        for (k, z) in z.iter_mut().enumerate() {
            *z = (0..3).map(|j| l[j] * table[i + j - 1].0[k]).sum();
        }
        z
    };
    let (crossing, _) = fit(
        (0.0, 1.0),
        (8, 1024),
        CURVE_TOL,
        |q| {
            if q == 0.0 {
                return Ok(vec![h[0], h[1], h[2], ax, ay, 0.0, 0.0]);
            }
            let z = touch(q, guess(q)).ok_or_else(lost)?;
            let p = x.ball(&z[..4], q).ok_or_else(lost)?.p;
            let v = places(&z, q).ok_or_else(lost)?;
            Ok(vec![p[0], p[1], p[2], v[0], v[1], v[3], v[2]])
        },
        |e, f| {
            let t = r * (e[5] - f[5]).abs().max((e[6] - f[6]).abs());
            (0..5).map(|k| (e[k] - f[k]).abs()).fold(t, f64::max)
        },
    )?;
    let v = table[N].1;
    let end = [v[0], v[1], v[3]];
    let (f1, _, _) = x.at(end[0], 1.0).ok_or_else(lost)?;
    let (_, _, qt) = y.at(end[1], end[2]).ok_or_else(lost)?;
    let mut out = TwoCut {
        swapped: false,
        crossing,
        beyond: None,
        h,
        f1,
        k2: f1,
        lead_a: [ax, end[0]],
        other_a: [ay, end[1]],
    };
    if (1.0 - end[2]) * norm(qt) > 1e-6 {
        // The other round against the leading one's far face, up to its own far contact.
        let t0 = end[2];
        let f = along_face(far, |a, w| y.at(a, t0 + (1.0 - t0) * w), end[1], r)?;
        let last = f.poles.last().ok_or_else(lost)?;
        out.k2 = [last[0], last[1], last[2]];
        out.other_a[1] = last[3];
        // Component 4 becomes the other round's `t`.
        let mut f = f;
        for p in &mut f.poles {
            p[4] = t0 + (1.0 - t0) * p[4];
        }
        out.beyond = Some(f);
    }
    Ok(Some(out))
}

/// The curve in which a round meets a face: `at(a, w)` on the face for each `w` in [0, 1], from
/// near `a0`. Gives `[p; 3], a, w, u, v`.
fn along_face(
    face: &Support,
    at: impl Fn(f64, f64) -> Option<(V3, V3, V3)>,
    a0: f64,
    r: f64,
) -> Result<Fitted> {
    let lost = || Error::NotDone("a round's end on a face could not be followed");
    let meet = |w: f64, g: [f64; 3]| -> Option<[f64; 3]> {
        newton(
            g,
            ON_BOTH * 0.1,
            r,
            |v| {
                let (p, pa, _) = at(v[0], w)?;
                let (q, qu, qv) = face.d1(v[1], v[2])?;
                Some((sub(p, q), [0, 1, 2].map(|k| [pa[k], -qu[k], -qv[k]])))
            },
            |dx, j| {
                (0..3)
                    .map(|k| dx[k].abs() * norm([j[0][k], j[1][k], j[2][k]]))
                    .fold(0.0, f64::max)
            },
        )
    };
    const N: usize = 32;
    let mut table: Vec<[f64; 3]> = Vec::with_capacity(N + 1);
    for i in 0..=N {
        let w = i as f64 / N as f64;
        let g = match table.len() {
            0 => {
                let (p, _, _) = at(a0, w).ok_or_else(lost)?;
                let (u, v) = face.project(p).ok_or_else(lost)?;
                [a0, u, v]
            }
            1 => table[0],
            n => [0, 1, 2].map(|k| 2.0 * table[n - 1][k] - table[n - 2][k]),
        };
        let v = meet(w, g).ok_or_else(lost)?;
        let (p, pa, _) = at(v[0], w).ok_or_else(lost)?;
        let n = face.normal(v[1], v[2]).ok_or_else(lost)?;
        if dot(pa, n).abs() < MIN_CROSSING * norm(pa) {
            return Err(Error::NotImplemented(
                "a round ends on a face it runs along",
            ));
        }
        if let Some(q) = table.last().and_then(|q| at(q[0], w - 1.0 / N as f64)) {
            if dist(p, q.0) > r {
                return Err(lost());
            }
        }
        table.push(v);
    }
    let guess = |w: f64| {
        let u = (w * N as f64).clamp(0.0, N as f64);
        let i = (u.floor() as usize).min(N - 1);
        let f = u - i as f64;
        [0, 1, 2].map(|k| (1.0 - f) * table[i][k] + f * table[i + 1][k])
    };
    let on_face = |u: f64, v: f64| face.d1(u, v).map(|d| d.0);
    let (f, _) = fit(
        (0.0, 1.0),
        (8, 1024),
        CURVE_TOL,
        |w| {
            let v = meet(w, guess(w)).ok_or_else(lost)?;
            let (p, _, _) = at(v[0], w).ok_or_else(lost)?;
            Ok(vec![p[0], p[1], p[2], v[0], w, v[1], v[2]])
        },
        |e, f| {
            let d = match (on_face(e[5], e[6]), on_face(f[5], f[6])) {
                (Some(p), Some(q)) => dist(p, q),
                _ => f64::INFINITY,
            };
            (0..4).map(|k| (e[k] - f[k]).abs()).fold(d, f64::max)
        },
    )?;
    Ok(f)
}

/// A round cut by the wall it runs into: `[p; 3], a, s, u, v` over the round's own `s`
/// (ChFi3d_Builder::PerformIntersectionAtEnd).
pub(super) fn wall_cut(
    path: &Path,
    surf: &RoundSurface,
    end: usize,
    wall: &Support,
) -> Result<Fitted> {
    along_face(wall, |a, s| surf.d1(a, s), path.at_vertex[end], path.r).map_err(|_| {
        Error::NotImplemented("a round next to a corner ends where no face cuts across it")
    })
}

/// Where a round's ball also comes to rest on a third face: `a` and the ball's centre.
pub(super) fn rest_on(path: &Path, end: usize, third: &Support) -> Result<(f64, V3)> {
    let lost = || Error::NotDone("no ball rests on the three faces of a corner");
    let r = path.r;
    let mut a = path.at_vertex[end] + if end == 0 { r } else { -r };
    let mut s = path.at(a)?;
    let (mut u, mut v) = third.project(s.c).ok_or_else(lost)?;
    let scale = 1.0 + norm(s.c);
    for _ in 0..60 {
        let o = third.offset(u, v, r).ok_or_else(lost)?;
        let f = sub(s.c, o.c);
        if norm(f) < 2e-13 * scale {
            break;
        }
        let j = [0, 1, 2].map(|k| [s.t[k], -o.cu[k], -o.cv[k]]);
        let d = solve(j, mul(f, -1.0)).ok_or_else(lost)?;
        let l = d[0]
            .abs()
            .max(d[1].abs() * norm(o.cu))
            .max(d[2].abs() * norm(o.cv));
        let k = if l > r { r / l } else { 1.0 };
        a += k * d[0];
        u += k * d[1];
        v += k * d[2];
        s = path.at(a)?;
        if l < 1e-13 * scale {
            break;
        }
    }
    let o = third.offset(u, v, r).ok_or_else(lost)?;
    if dist(s.c, o.c) > ON_BOTH {
        return Err(lost());
    }
    Ok((a, s.c))
}

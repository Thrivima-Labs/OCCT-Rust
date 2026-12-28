// Copyright (c) 2026 occt-rs contributors
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! A concave constant-radius round as the canal surface it is: the path of its ball's centre (the
//! intersection of the two faces' offsets) by arc length, and the surface the ball leaves.

use std::sync::Arc;

use occt_geom::{
    BSplineSurface, Curve, CylindricalSurface, GeomCurve, GeomSurface, HCurve, HSurface, Surface,
    ToroidalSurface,
};
use occt_gp::Ax3;
use occt_topo::Face;

use super::fit::*;
use crate::chfi3d::rolling_ball::project_pnt_on_surface;
use crate::error::{Error, Result};

/// How far a round's surface may be off its ball's envelope: aimed at, and refused past.
const SKIN_TOL: (f64, f64) = (1e-9, 1e-7);

/// The parameters a surface has points for, and enough past its ends to settle on them.
pub(super) fn natural(surf: &Surface) -> ((f64, f64), (f64, f64)) {
    let (u0, u1, v0, v1) = surf.bounds();
    let open = |per: bool, a: f64, b: f64| {
        if per || (a < -1e6 && b > 1e6) {
            (f64::NEG_INFINITY, f64::INFINITY)
        } else {
            let e = 1e-6 * (b - a);
            (a - e, b + e)
        }
    };
    (
        open(surf.is_u_periodic(), u0, u1),
        open(surf.is_v_periodic(), v0, v1),
    )
}

/// A face a round rests on, carried on past its edges as its surface goes on.
#[derive(Clone)]
pub(super) struct Support {
    pub face: Face,
    pub surf: HSurface,
    /// `sign * (Su x Sv)` points out of the part.
    pub sign: f64,
    lo: [f64; 2],
    hi: [f64; 2],
}

/// The offset point `c = p + r n` of a support, with its derivatives.
pub(super) struct Offset {
    pub p: V3,
    pub n: V3,
    pub c: V3,
    pub cu: V3,
    pub cv: V3,
    pub nu: V3,
    pub nv: V3,
}

impl Support {
    pub(super) fn new(face: Face, surf: HSurface, sign: f64) -> Support {
        let ((lu, hu), (lv, hv)) = natural(&surf);
        Support {
            face,
            surf,
            sign,
            lo: [lu, lv],
            hi: [hu, hv],
        }
    }

    /// Carry a spline that ends on past its ends by `reach` (at most half its range), its end spans'
    /// polynomials going on. A ball whose contact leans past the wall its round ends on, or a wall
    /// the face stops at, still finds where it rests; OCCT walks on the extended surface there.
    pub(super) fn carry_on(&mut self, reach: f64) -> Result<()> {
        let ends = match self.surf.as_ref() {
            Surface::BSpline(_) => true,
            Surface::LinearExtrusion(e) => matches!(e.basis_curve().as_ref(), Curve::BSpline(_)),
            _ => false,
        };
        if !ends {
            return Ok(());
        }
        // How fast it goes at most each way. (A surface's resolution is a bound from its poles: far
        // too short a way for a rational one.)
        const N: usize = 8;
        let mut fast = [0.0_f64; 2];
        for i in 0..=N * N + 2 * N {
            let [u, v] = [(0, i % (N + 1)), (1, i / (N + 1))]
                .map(|(k, j)| self.lo[k] + (self.hi[k] - self.lo[k]) * j as f64 / N as f64);
            let d = self.surf.d1(u, v)?;
            fast = [
                fast[0].max(d.d1u.magnitude()),
                fast[1].max(d.d1v.magnitude()),
            ];
        }
        for (k, fast) in fast.into_iter().enumerate() {
            let more = (reach / fast).min(0.5 * (self.hi[k] - self.lo[k]));
            if more.is_finite() {
                self.lo[k] -= more;
                self.hi[k] += more;
            }
        }
        Ok(())
    }

    fn inside(&self, u: f64, v: f64) -> bool {
        u >= self.lo[0] && u <= self.hi[0] && v >= self.lo[1] && v <= self.hi[1]
    }

    /// The point and its derivatives; `None` off the surface.
    pub(super) fn d1(&self, u: f64, v: f64) -> Option<(V3, V3, V3)> {
        if !self.inside(u, v) {
            return None;
        }
        let d = self.surf.d1(u, v).ok()?;
        Some((from_pnt(&d.p), from_vec(&d.d1u), from_vec(&d.d1v)))
    }

    /// The outward unit normal.
    pub(super) fn normal(&self, u: f64, v: f64) -> Option<V3> {
        let (_, su, sv) = self.d1(u, v)?;
        Some(mul(unit(cross(su, sv))?, self.sign))
    }

    pub(super) fn offset(&self, u: f64, v: f64, r: f64) -> Option<Offset> {
        if !self.inside(u, v) {
            return None;
        }
        let d = self.surf.d2(u, v).ok()?;
        let (su, sv) = (from_vec(&d.d1u), from_vec(&d.d1v));
        let (suu, suv, svv) = (from_vec(&d.d2u), from_vec(&d.d2uv), from_vec(&d.d2v));
        let w = cross(su, sv);
        let l = norm(w);
        if l <= 1e-12 * norm(su) * norm(sv) || l == 0.0 {
            return None;
        }
        let n = mul(w, self.sign / l);
        let dn = |dw: V3| {
            let q = mul(dw, self.sign / l);
            sub(q, mul(n, dot(n, q)))
        };
        let nu = dn(add(cross(suu, sv), cross(su, suv)));
        let nv = dn(add(cross(suv, sv), cross(su, svv)));
        let p = from_pnt(&d.p);
        Some(Offset {
            p,
            n,
            c: add(p, mul(n, r)),
            cu: add(su, mul(nu, r)),
            cv: add(sv, mul(nv, r)),
            nu,
            nv,
        })
    }

    /// The foot of `q`, about `r` off the surface, near the parameters `guess`: exact, where a search over
    /// the whole surface stops as soon as the distance hardly changes any more.
    fn foot(&self, q: V3, r: f64, guess: [f64; 2]) -> Option<[f64; 2]> {
        let mut x = [guess[0], guess[1], 0.0];
        for _ in 0..20 {
            let o = self.offset(x[0], x[1], r)?;
            // From the foot it is `r` and x[2] more along the normal to `q`.
            let off = sub(q, add(o.c, mul(o.n, x[2])));
            let (a, b) = (add(o.cu, mul(o.nu, x[2])), add(o.cv, mul(o.nv, x[2])));
            let step = solve([0, 1, 2].map(|i| [a[i], b[i], o.n[i]]), off)?;
            for (x, s) in x.iter_mut().zip(step) {
                *x += s;
            }
            if norm(add(mul(a, step[0]), mul(b, step[1]))) < 1e-13 * (1.0 + norm(q)) {
                return Some([x[0], x[1]]);
            }
        }
        None
    }

    pub(super) fn project(&self, q: V3) -> Option<(f64, f64)> {
        let (u, v) = project_pnt_on_surface(self.surf.as_ref(), None, None, None, &pnt(q))?;
        self.inside(u, v).then_some((u, v))
    }
}

/// The ball at one place: resting on both supports.
#[derive(Clone, Copy, Debug)]
pub(super) struct Station {
    /// Arc length of the centre's path from the edge's middle.
    pub a: f64,
    /// The contacts' parameters on the supports.
    pub x: [f64; 4],
    pub c: V3,
    /// The path's unit tangent, along the edge.
    pub t: V3,
    pub p: [V3; 2],
}

impl Station {
    /// The directions from the centre to the contacts.
    pub(super) fn spokes(&self, r: f64) -> [V3; 2] {
        [
            mul(sub(self.p[0], self.c), 1.0 / r),
            mul(sub(self.p[1], self.c), 1.0 / r),
        ]
    }
}

/// The way the crossing of two surfaces goes at a point where they are tangent, near the direction
/// `along`: the one in which both bend alike. The direction of an edge there is known badly.
fn line_of_contact(a: &Offset, b: &Offset, along: V3) -> Option<V3> {
    let across = cross(a.n, along);
    // How much the surface bends from `w` towards `z`.
    let bend = |s: &Offset, w: V3, z: V3| -> Option<f64> {
        let (e, f, g) = (dot(s.cu, s.cu), dot(s.cu, s.cv), dot(s.cv, s.cv));
        let det = e * g - f * f;
        let (x, y) = (dot(s.cu, w), dot(s.cv, w));
        let (u, v) = ((g * x - f * y) / det, (e * y - f * x) / det);
        (det > 1e-20 * e * g).then(|| dot(add(mul(s.nu, u), mul(s.nv, v)), z))
    };
    let differ = |w: V3, z: V3| Some(bend(a, w, z)? - bend(b, w, z)?);
    let (d0, d1, d2) = (differ(along, along)?, differ(along, across)?, differ(across, across)?);
    // d0 + 2 d1 x + d2 x² = 0, the smaller x.
    let root = d1 * d1 - d0 * d2;
    if root <= 1e-6 * (d0 * d0 + d1 * d1 + d2 * d2) {
        return None;
    }
    let x = -d0 / (d1 + root.sqrt().copysign(d1));
    (x.abs() < 0.05).then(|| unit(add(along, mul(across, x))))?
}

/// The path of the centre of a ball of radius `r` rolling on two supports, solved station by
/// station; between the stations it is solved again, never interpolated.
#[derive(Clone)]
pub(super) struct Path {
    pub sup: [Support; 2],
    /// 0 for a point: the path is then the line in which the two supports meet.
    pub r: f64,
    /// About how far apart to keep the stations.
    pace: f64,
    dir: f64,
    /// In order of `a`.
    st: Vec<Station>,
    /// Where the plane square to the path passes the edge's first and last vertices.
    pub at_vertex: [f64; 2],
    /// Where the round fades out: the last ball before that is found soundly, and the one there.
    faded: Vec<(Station, Station)>,
}

/// 5-point Gauss-Legendre on [0, 1].
const GAUSS5: [(f64, f64); 5] = [
    (0.046_910_077_030_668_004, 0.118_463_442_528_094_54),
    (0.230_765_344_947_158_45, 0.239_314_335_249_683_23),
    (0.5, 0.284_444_444_444_444_44),
    (0.769_234_655_052_841_5, 0.239_314_335_249_683_23),
    (0.953_089_922_969_332, 0.118_463_442_528_094_54),
];

/// The cosine of the most the path may bend between two stations.
const LITTLE: f64 = 0.97;

impl Path {
    /// The ball whose centre lies `w` along `d` from `o`.
    fn station(&self, guess: [f64; 4], o: V3, d: V3, w: f64) -> Option<Station> {
        let r = self.r;
        let scale = 1.0 + norm(o) + r;
        let x = newton(
            guess,
            2e-12 * scale,
            2.0 * self.pace,
            |x: &[f64; 4]| {
                let a = self.sup[0].offset(x[0], x[1], r)?;
                let b = self.sup[1].offset(x[2], x[3], r)?;
                let e = sub(a.c, b.c);
                let m = mul(add(a.c, b.c), 0.5);
                let f = [e[0], e[1], e[2], dot(sub(m, o), d) - w];
                let mut j = [[0.0; 4]; 4];
                for (k, row) in j.iter_mut().take(3).enumerate() {
                    *row = [a.cu[k], a.cv[k], -b.cu[k], -b.cv[k]];
                }
                j[3] = [
                    0.5 * dot(a.cu, d),
                    0.5 * dot(a.cv, d),
                    0.5 * dot(b.cu, d),
                    0.5 * dot(b.cv, d),
                ];
                Some((f, j))
            },
            |dx, j| {
                let col = |k: usize| norm([j[0][k], j[1][k], j[2][k]]);
                (0..4).map(|k| dx[k].abs() * col(k)).fold(0.0, f64::max)
            },
        )?;
        let a = self.sup[0].offset(x[0], x[1], r)?;
        let b = self.sup[1].offset(x[2], x[3], r)?;
        let t = mul(unit(cross(a.n, b.n))?, self.dir);
        Some(Station {
            a: 0.0,
            x,
            c: mul(add(a.c, b.c), 0.5),
            t,
            p: [a.p, b.p],
        })
    }

    /// The ball `h` on from `from` along its tangent, and its arc length.
    fn walk(&self, from: &Station, h: f64) -> Option<Station> {
        let mut len = 0.0;
        let mut g = from.x;
        for (x, w) in GAUSS5 {
            let s = self.station(g, from.c, from.t, x * h)?;
            g = s.x;
            let k = dot(s.t, from.t);
            if k < 0.2 {
                return None;
            }
            len += w * h / k;
        }
        let mut s = self.station(g, from.c, from.t, h)?;
        s.a = from.a + len;
        Some(s)
    }

    /// The ball `h` on from `from`, or `None` where the path bends too much on the way for its length to
    /// be right: past the small bend that a ball only just smaller than a round makes inside it, the
    /// lengths found from two stations would not fit together.
    fn pass(&self, from: &Station, h: f64) -> Option<Station> {
        self.walk(from, h).filter(|s| dot(s.t, from.t) > LITTLE)
    }

    /// The ball at arc length `a`.
    pub(super) fn at(&self, a: f64) -> Result<Station> {
        let lost = || Error::NotDone("a corner's round could not be followed along its faces");
        let k = self.st.partition_point(|s| s.a < a);
        // From the station on the side of the path's start, as the next one was found: the lengths
        // found from two stations differ a little where a face is less smooth between them.
        let near = match (k.checked_sub(1), self.st.get(k)) {
            (Some(i), Some(s)) if a > 0.0 && s.a > a => &self.st[i],
            (_, Some(s)) => s,
            (Some(i), None) => &self.st[i],
            (None, None) => return Err(lost()),
        };
        let w = a - near.a;
        if w == 0.0 {
            return Ok(*near);
        }
        // Round a bend far sharper than the ball the contacts run far on a short way: what the length is
        // off by counts that much more.
        let fine = (self.sharpest_bend() / (1.0 + self.r)).min(1.0);
        // Where a round fades out there is no finding the ball again.
        if let Some(s) = self.st.get(k.saturating_sub(1)..).and_then(|s| {
            let close = |s: &&Station| (s.a - a).abs() <= 1e-13 * fine * (1.0 + a.abs());
            s.iter().take(2).find(close)
        }) {
            return Ok(*s);
        }
        if let Some(s) = self.before_the_end(a) {
            return Ok(s);
        }
        let near_enough = |e: f64| e.abs() <= 1e-13 * fine * (1.0 + a.abs() + self.r);
        let straight = || -> Option<Station> {
            let mut w = w;
            let mut s = self.pass(near, w)?;
            for _ in 0..8 {
                let e = s.a - a;
                if near_enough(e) {
                    break;
                }
                w -= e * dot(s.t, near.t);
                s = self.pass(near, w)?;
            }
            Some(s)
        };
        // Round a bend sharper than the ball's stations stand apart it takes several steps.
        let in_steps = || -> Option<Station> {
            let mut s = *near;
            for _ in 0..200 {
                let mut h = a - s.a;
                if near_enough(h) {
                    return Some(s);
                }
                s = loop {
                    match self.pass(&s, h) {
                        Some(next) => break next,
                        None if h.abs() > 1e-15 => h *= 0.5,
                        None => return None,
                    }
                };
            }
            None
        };
        let mut s = straight().or_else(in_steps).ok_or_else(lost)?;
        s.a = a;
        Ok(s)
    }

    /// The ball at `a`, on the last bit before a point in which the round fades out. The supports are all
    /// but tangent there, and what the solver leaves of an error grows without bound: the path is
    /// carried on from the last sound ball to the end, whose places and directions are known.
    fn before_the_end(&self, a: f64) -> Option<Station> {
        let (near, end) = self.faded.iter().find(|(n, e)| (a - n.a) * (e.a - a) >= 0.0)?;
        let h = end.a - near.a;
        let x = (a - near.a) / h;
        let (y, by) = (1.0 - x, [near.t, end.t].map(|t| mul(t, h)));
        let mix = |w: [f64; 4]| {
            add(add(mul(near.c, w[0]), mul(by[0], w[1])), add(mul(by[1], w[2]), mul(end.c, w[3])))
        };
        let c = mix([y * y * (1.0 + 2.0 * x), y * y * x, -x * x * y, x * x * (1.0 + 2.0 * y)]);
        let t = unit(mix([-6.0 * x * y, y * (1.0 - 3.0 * x), x * (3.0 * x - 2.0), 6.0 * x * y]))?;
        let g: [f64; 4] = std::array::from_fn(|i| y * near.x[i] + x * end.x[i]);
        let [u, v] = self.sup[0].foot(c, self.r, [g[0], g[1]])?;
        let [w, z] = self.sup[1].foot(c, self.r, [g[2], g[3]])?;
        let (p, q) = (self.sup[0].d1(u, v)?.0, self.sup[1].d1(w, z)?.0);
        Some(Station { a, x: [u, v, w, z], c, t, p: [p, q] })
    }

    /// Finds the last sound ball before the end `side` of the path, at which the round fades out.
    fn settle_the_end(&mut self, side: usize) {
        let n = self.st.len();
        let (end, next) = if side == 0 { (0, 1) } else { (n - 1, n.wrapping_sub(2)) };
        let (Some(&last), Some(&before)) = (self.st.get(end), self.st.get(next)) else { return };
        let gap = (before.a - last.a).abs();
        // Over a turn of a fiftieth a cubic is off by a billionth of the bend's radius.
        let turn = norm(sub(before.t, last.t));
        let back = gap * (0.02 / turn).min(0.25);
        let Ok(near) = self.at(last.a + back.copysign(before.a - last.a)) else { return };
        let Some(last) = self.walk_to(&near, &last) else { return };
        self.st[end] = last;
        self.st.insert(end.max(next), near);
        self.faded.push((near, last));
    }

    /// The arc length at which the ball rests on the supports at `x`.
    pub(super) fn locate(&self, x: &[f64; 4]) -> Option<f64> {
        let c = self.sup[0].offset(x[0], x[1], self.r)?.c;
        let near = self
            .st
            .iter()
            .min_by(|s, t| dist(s.c, c).total_cmp(&dist(t.c, c)))?;
        Some(self.walk(near, dot(sub(c, near.c), near.t))?.a)
    }

    pub(super) fn range(&self) -> (f64, f64) {
        (self.st[0].a, self.st[self.st.len() - 1].a)
    }

    /// The arc length at which `q`, a point of the path, is passed.
    pub(super) fn passing(&self, q: V3) -> Option<f64> {
        let near = self
            .st
            .iter()
            .min_by(|s, t| dist(s.c, q).total_cmp(&dist(t.c, q)))?;
        let s = self.walk(near, dot(sub(q, near.c), near.t))?;
        (dist(s.c, q) < 1e-6).then_some(s.a)
    }

    /// The ball where the round fades out next to the point `v`, touching both supports in one point
    /// with one normal, when the path's tangent there is `t`.
    ///
    /// The edge between the supports is known the worse at such an end the less they still cross, and
    /// with it `v`: the point is found on the supports.
    fn faded(&self, v: V3, t: V3) -> Option<Station> {
        let r = self.r;
        let (p, q) = (self.sup[0].project(v)?, self.sup[1].project(v)?);
        let n = self.sup[0].normal(p.0, p.1)?;
        let x = unit(sub(t, mul(n, dot(t, n))))?;
        let y = cross(n, x);
        let x = newton(
            [p.0, p.1, q.0, q.1],
            1e-9,
            r,
            |z| {
                let a = self.sup[0].offset(z[0], z[1], r)?;
                let b = self.sup[1].offset(z[2], z[3], r)?;
                let (d, m) = (sub(a.c, b.c), sub(a.n, b.n));
                let row = |w: V3, k: f64| {
                    [
                        dot(w, a.cu) * (1.0 - k) + dot(w, a.nu) * k,
                        dot(w, a.cv) * (1.0 - k) + dot(w, a.nv) * k,
                        -dot(w, b.cu) * (1.0 - k) - dot(w, b.nu) * k,
                        -dot(w, b.cv) * (1.0 - k) - dot(w, b.nv) * k,
                    ]
                };
                Some((
                    [dot(d, x), dot(d, y), dot(m, x), dot(m, y)],
                    [row(x, 0.0), row(y, 0.0), row(x, 1.0), row(y, 1.0)],
                ))
            },
            |dz, j| {
                let col = |k: usize| j[0][k].hypot(j[1][k]);
                (0..4).map(|k| dz[k].abs() * col(k)).fold(0.0, f64::max)
            },
        )?;
        let a = self.sup[0].offset(x[0], x[1], r)?;
        let b = self.sup[1].offset(x[2], x[3], r)?;
        (dist(a.c, b.c) < 1e-7 && dist(a.p, v) < 1e-4).then_some(())?;
        let p = mul(add(a.p, b.p), 0.5);
        let along = unit(sub(t, mul(a.n, dot(t, a.n))))?;
        Some(Station {
            a: 0.0,
            x,
            c: mul(add(a.c, b.c), 0.5),
            t: line_of_contact(&a, &b, along).unwrap_or(along),
            p: [p, p],
        })
    }

    /// The last ball `to` of a round that fades out, its arc length from the ball `from`: solved up
    /// to just before it, where the supports are not yet tangent.
    fn walk_to(&self, from: &Station, to: &Station) -> Option<Station> {
        let h = dot(sub(to.c, from.c), from.t);
        let (mut g, mut len) = (from.x, 0.0);
        for (x, w) in GAUSS5 {
            let s = self.station(g, from.c, from.t, x * h)?;
            g = s.x;
            let k = dot(s.t, from.t);
            if k < 0.2 {
                return None;
            }
            len += w * h / k;
        }
        Some(Station {
            a: from.a + len,
            x: self.same_turn(to.x, &g),
            ..*to
        })
    }

    /// The contact parameters `x`, found by themselves, on the turn round closed supports that `near`
    /// is on: a path that starts or ends on a seam stays on its side of it.
    fn same_turn(&self, x: [f64; 4], near: &[f64; 4]) -> [f64; 4] {
        let (a, b) = (
            super::branch(&self.sup[0].surf, (x[0], x[1]), (near[0], near[1])),
            super::branch(&self.sup[1].surf, (x[2], x[3]), (near[2], near[3])),
        );
        [x[0] + a.0, x[1] + a.1, x[2] + b.0, x[3] + b.1]
    }

    /// The ball in the plane square to the edge at its point `e`, where the edge goes along `te`: the
    /// path starts there and goes the edge's way.
    fn placed(&mut self, r: f64, e: V3, te: V3) -> Option<Station> {
        // Grow the ball into the corner of the two faces if it does not find its place at once.
        let mut start = None;
        for steps in [1usize, 4, 16] {
            let mut g: Option<[f64; 4]> = None;
            for k in 1..=steps {
                self.r = r * k as f64 / steps as f64;
                g = self
                    .first_guess(e, te, g)
                    .and_then(|g| self.station(g, e, te, 0.0))
                    .map(|s| s.x);
                if g.is_none() {
                    break;
                }
            }
            if g.is_some() {
                start = g;
                break;
            }
        }
        self.r = r;
        self.dir = 1.0;
        let first = self.station(start?, e, te, 0.0)?;
        if dot(first.t, te) < 0.0 {
            self.dir = -1.0;
        }
        self.station(first.x, e, te, 0.0)
    }

    /// A ball that rests on both supports somewhere near the edge's point `e`, wherever it settles
    /// first from its place in the corner of their tangent planes there.
    fn settled(&mut self, e: V3, te: V3) -> Option<Station> {
        let mut x = self.first_guess(e, te, None)?;
        for _ in 0..60 {
            let a = self.sup[0].offset(x[0], x[1], self.r)?;
            let b = self.sup[1].offset(x[2], x[3], self.r)?;
            let gap = sub(b.c, a.c);
            // The four ways to move the two centres, each by the length its contact moves.
            let ways = [a.cu, a.cv, mul(b.cu, -1.0), mul(b.cv, -1.0)];
            let (au, av) = (add(a.cu, mul(a.nu, -self.r)), add(a.cv, mul(a.nv, -self.r)));
            let (bu, bv) = (add(b.cu, mul(b.nu, -self.r)), add(b.cv, mul(b.nv, -self.r)));
            let len = [au, av, bu, bv].map(norm);
            if len.contains(&0.0) {
                return None;
            }
            let mut j = [[0.0; 3]; 3];
            for (w, l) in ways.iter().zip(len) {
                let w = mul(*w, 1.0 / l);
                for (k, row) in j.iter_mut().enumerate() {
                    for (m, cell) in row.iter_mut().enumerate() {
                        *cell += w[k] * w[m];
                    }
                }
            }
            // The shortest step that closes the gap.
            let y = solve(j, gap)?;
            let step: [f64; 4] = std::array::from_fn(|i| dot(ways[i], y) / (len[i] * len[i]));
            let far = (0..4).map(|i| (step[i] * len[i]).abs()).fold(0.0, f64::max);
            let part = (0.5 * self.r / far).min(1.0);
            for i in 0..4 {
                x[i] += part * step[i];
            }
            if far < 1e-9 * self.r {
                self.dir = 1.0;
                let c = self.sup[0].offset(x[0], x[1], self.r)?;
                let d = self.sup[1].offset(x[2], x[3], self.r)?;
                if dot(cross(c.n, d.n), te) < 0.0 {
                    self.dir = -1.0;
                }
                let t = mul(unit(cross(c.n, d.n))?, self.dir);
                return self.station(x, c.c, t, 0.0);
            }
        }
        None
    }

    /// The ball whose plane square to its path passes the edge at `um`, rolled there from a place
    /// nearer to one of the edge's ends where it is found.
    fn rolled_to(&mut self, um: f64, r: f64, curve: &HCurve, (u0, u1): (f64, f64)) -> Option<Station> {
        let to = from_pnt(&curve.d0(um).ok()?);
        for part in [0.5, 0.25, 0.75, 0.0, 1.0] {
            let d = curve.d1(u0 + (u1 - u0) * part).ok()?;
            let te = unit(from_vec(&d.d1))?;
            let e = from_pnt(&d.p);
            let Some(mut ball) = self.placed(r, e, te).or_else(|| self.settled(e, te)) else {
                continue;
            };
            if dot(ball.t, te) < 0.2 {
                continue;
            }
            // How far the ball still is from the middle, by its own plane.
            for _ in 0..200 {
                let left = dot(sub(to, ball.c), ball.t);
                // The middle is only where the lengths count from.
                if left.abs() < 1e-7 * self.pace {
                    return Some(Station { a: 0.0, ..ball });
                }
                let mut step = left.clamp(-0.25 * self.pace, 0.25 * self.pace);
                ball = loop {
                    // Past the middle the way back is shorter.
                    match self.walk(&ball, step) {
                        Some(next) if dot(sub(to, next.c), next.t).abs() < left.abs() => break next,
                        _ if step.abs() > 1e-15 => step *= 0.5,
                        _ => return None,
                    }
                };
            }
        }
        None
    }

    /// Follow the ball along the whole of an edge (its curve on `[u0, u1]`). At the ends where it
    /// `fades` the round ends in a point.
    pub(super) fn along_edge(
        sup: [Support; 2],
        r: f64,
        curve: &HCurve,
        (u0, u1): (f64, f64),
        fades: [bool; 2],
    ) -> Result<Path> {
        let lost = || Error::NotDone("a corner's round could not be started on its edge");
        let um = 0.5 * (u0 + u1);
        let d = curve.d1(um)?;
        let (e, te) = (from_pnt(&d.p), unit(from_vec(&d.d1)).ok_or_else(lost)?);
        let mut len = 0.0;
        let mut prev = curve.d0(u0)?;
        for k in 1..=32 {
            let q = curve.d0(u0 + (u1 - u0) * k as f64 / 32.0)?;
            len += prev.distance(&q);
            prev = q;
        }
        let pace = if r > 0.0 { r } else { len / 16.0 };
        let mut path = Path {
            sup,
            r,
            pace,
            dir: 1.0,
            st: Vec::new(),
            at_vertex: [0.0; 2],
            faded: Vec::new(),
        };
        // Across a strongly bent edge there may be no ball in the plane square to it: then the ball is
        // found somewhere else on the edge and rolled to the middle.
        let first = match path.placed(r, e, te) {
            Some(first) => first,
            None => path.rolled_to(um, r, curve, (u0, u1)).ok_or_else(lost)?,
        };
        if dot(first.t, te) < 0.2 {
            return Err(lost());
        }
        // March to both ends, following the foot of the ball's plane on the edge.
        // Where the path is at an angle to the edge the ball comes to its end only some way further
        // on, however short the edge.
        let h = (len / 16.0).clamp(pace / 16.0, pace);
        let max_steps = 64 + 4 * (len / h).ceil() as usize;
        let mut both: [Vec<Station>; 2] = [Vec::new(), Vec::new()];
        for (side, sgn) in [(0usize, -1.0), (1usize, 1.0)] {
            let u_end = if side == 0 { u0 } else { u1 };
            let v = from_pnt(&curve.d0(u_end)?);
            let mut cur = first;
            let mut u = um;
            let mut step = h;
            let mut done = false;
            let end = if fades[side] {
                let t = unit(from_vec(&curve.d1(u_end)?.d1)).ok_or_else(lost)?;
                Some(path.faded(v, t).ok_or_else(lost)?)
            } else {
                None
            };
            for _ in 0..max_steps {
                if let Some(end) = &end {
                    let left = sgn * dot(sub(end.c, cur.c), cur.t);
                    if left <= 0.0 {
                        // The round has faded out before the ball's place in the edge's middle.
                        return Err(lost());
                    }
                    if left < 1.5 * step {
                        let little = dot(end.t, cur.t) > LITTLE;
                        if let Some(end) = path.walk_to(&cur, end).filter(|_| little) {
                            both[side].push(end);
                            cur = end;
                            done = true;
                            break;
                        }
                        step = 0.5 * left;
                    }
                }
                // A face whose surface ends with it lets the ball go only so far.
                let Some(next) = path.pass(&cur, sgn * step) else {
                    step *= 0.5;
                    if step < 1e-7 * h {
                        break;
                    }
                    continue;
                };
                for _ in 0..12 {
                    let d = curve.d1(u)?;
                    let g = dot(sub(from_pnt(&d.p), next.c), next.t);
                    let g1 = dot(from_vec(&d.d1), next.t);
                    if g1 <= 0.0 {
                        return Err(lost());
                    }
                    u = (u - g / g1).clamp(u0, u1);
                    if g.abs() < 1e-9 || u == u_end {
                        break;
                    }
                }
                both[side].push(next);
                cur = next;
                if u == u_end {
                    done = true;
                    break;
                }
            }
            if !done {
                // Short of the edge's end by less than the ball: where it goes over to the next face
                // has to be found on the way there.
                if step >= 1e-7 * h || dist(v, cur.c) > 2.0 * r {
                    return Err(lost());
                }
                path.at_vertex[side] = cur.a;
                continue;
            }
            if end.is_some() {
                path.at_vertex[side] = cur.a;
                continue;
            }
            let mut s = cur;
            let mut a = cur.a;
            path.st = both[side].clone();
            path.st.push(first);
            path.st.sort_by(|p, q| p.a.total_cmp(&q.a));
            // Where the path bends about as sharply as the ball is large, its plane goes past the
            // vertex faster than the ball moves on.
            let past = |s: &Station| dot(sub(v, s.c), s.t);
            let scale = h.min(path.sharpest_bend());
            let little = -sgn * 1e-4 * scale;
            let mut slope = path.walk(&s, little).map_or(1.0, |q| ((past(&s) - past(&q)) / little).max(1.0));
            let mut before = f64::INFINITY;
            for _ in 0..200 {
                let e = past(&s);
                // As near as it gets: what is left counts for more the sharper the path bends here.
                if e.abs() < 1e-12 * (1.0 + norm(v)) && e.abs() > 0.5 * before || e == 0.0 {
                    break;
                }
                before = e.abs();
                let da = (e / slope).clamp(-scale, scale);
                let next = path.at(a + da)?;
                slope = ((e - past(&next)) / da).clamp(0.5 * slope, 4.0 * slope);
                a += da;
                s = next;
            }
            path.at_vertex[side] = a;
        }
        let [mut back, on] = both;
        back.reverse();
        back.push(first);
        back.extend(on);
        path.st = back;
        for side in 0..2 {
            if fades[side] {
                path.settle_the_end(side);
                path.at_vertex[side] = if side == 0 { path.range().0 } else { path.range().1 };
            }
        }
        Ok(path)
    }

    /// The path from the ball `from` of another path on, arc length 0 there, onwards the way of
    /// that path (`way` 1) or back (-1). At `side` the ball has come to another support.
    pub(super) fn from_ball(
        sup: [Support; 2],
        r: f64,
        from: &Station,
        moves: [bool; 2],
        way: f64,
    ) -> Result<Path> {
        let lost = || Error::NotDone("a round could not be followed on to the next face");
        let mut path = Path {
            sup,
            r,
            pace: r,
            dir: 1.0,
            st: Vec::new(),
            at_vertex: [0.0; 2],
            faded: Vec::new(),
        };
        let mut x = from.x;
        for side in (0..2).filter(|&s| moves[s]) {
            (x[2 * side], x[2 * side + 1]) =
                path.sup[side].project(from.p[side]).ok_or_else(lost)?;
        }
        let t = mul(from.t, way);
        let first = path.station(x, from.c, t, 0.0).ok_or_else(lost)?;
        if dot(first.t, t) < 0.0 {
            path.dir = -1.0;
        }
        path.st
            .push(path.station(first.x, from.c, t, 0.0).ok_or_else(lost)?);
        Ok(path)
    }

    /// Leave of the path what is between its start and `a`.
    pub(super) fn cut_to(&mut self, a: f64) -> Result<()> {
        let last = self.at(a)?;
        let bit = 1e-9 * a.min(1.0);
        self.st.retain(|s| s.a >= 0.0 && s.a < a - bit);
        self.st.push(last);
        self.at_vertex = [0.0, a];
        Ok(())
    }

    /// Leave of the path what is between `lo` and `hi`, its edge's vertices at `ends`.
    pub(super) fn keep(&mut self, (lo, hi): (f64, f64), ends: [f64; 2]) -> Result<()> {
        if lo >= hi {
            return Err(Error::NotDone("the corners at both ends of a round leave nothing of it"));
        }
        let (first, last) = (self.at(lo)?, self.at(hi)?);
        let bit = 1e-9 * (hi - lo).min(1.0);
        self.st.retain(|s| s.a > lo + bit && s.a < hi - bit);
        self.st.insert(0, first);
        self.st.push(last);
        self.at_vertex = ends;
        Ok(())
    }

    /// Contact parameters near the point `e` of the edge (tangent `t`), from the ball in the
    /// corner of the faces' tangent planes there, or from the last ball `prev`.
    fn first_guess(&self, e: V3, t: V3, prev: Option<[f64; 4]>) -> Option<[f64; 4]> {
        if prev.is_some() {
            return prev;
        }
        let (u1, v1) = self.sup[0].project(e)?;
        let (u2, v2) = self.sup[1].project(e)?;
        let square = |n: V3| unit(sub(n, mul(t, dot(n, t))));
        let n1 = square(self.sup[0].normal(u1, v1)?)?;
        let n2 = square(self.sup[1].normal(u2, v2)?)?;
        let k = 1.0 + dot(n1, n2);
        if k < 1e-4 {
            return None;
        }
        let c = add(e, mul(add(n1, n2), self.r / k));
        let (u1, v1) = self.sup[0].project(sub(c, mul(n1, self.r)))?;
        let (u2, v2) = self.sup[1].project(sub(c, mul(n2, self.r)))?;
        Some([u1, v1, u2, v2])
    }

    /// Carry the path on until it covers `[a0, a1]`, or as far as its faces let it go.
    pub(super) fn extend(&mut self, a0: f64, a1: f64) {
        let h = 0.5 * self.pace;
        // Shorter steps where a face's surface ends.
        let short = 1e-3 * h.min(self.sharpest_bend());
        let mut step = h;
        while self.range().1 < a1 && step > short {
            let last = self.st[self.st.len() - 1];
            match self.pass(&last, step) {
                Some(s) => self.st.push(s),
                None => step *= 0.5,
            }
        }
        let mut front = Vec::new();
        let mut first = self.st[0];
        let mut step = h;
        while first.a > a0 && step > short {
            match self.pass(&first, -step) {
                Some(s) => {
                    front.push(s);
                    first = s;
                }
                None => step *= 0.5,
            }
        }
        front.reverse();
        front.append(&mut self.st);
        self.st = front;
    }

    /// Carry the path on to `a`, up to the very end of a face's surface.
    pub(super) fn reach(&mut self, a: f64) -> Result<()> {
        self.extend(a, a);
        let (lo, hi) = self.range();
        if a > hi {
            self.st.push(self.at(a)?);
        } else if a < lo {
            self.st.insert(0, self.at(a)?);
        }
        Ok(())
    }

    /// The radius of the sharpest bend between the path's stations.
    pub(super) fn sharpest_bend(&self) -> f64 {
        let radius = |w: &[Station]| (w[1].a - w[0].a).abs() / norm(sub(w[1].t, w[0].t));
        self.st.windows(2).map(radius).filter(|r| *r > 0.0).fold(f64::INFINITY, f64::min)
    }

    /// How far the ball's contacts are apart at `a` and `b`. Round a sharp bend that is much more than
    /// the length between.
    pub(super) fn apart(&self, a: f64, b: f64) -> Result<f64> {
        let (s, t) = (self.at(a)?, self.at(b)?);
        Ok(dist(s.p[0], t.p[0]).max(dist(s.p[1], t.p[1])))
    }

    pub(super) fn stations(&self) -> &[Station] {
        &self.st
    }
}

/// A round's surface over `(a, s)`: `a` the arc length of its ball's path, `s` from the contact with
/// its first support (0) to that with its second (1). `u` and `v` are affine in `a` and `s`.
#[derive(Clone)]
pub(super) struct RoundSurface {
    pub surf: HSurface,
    /// `u = m[0] + m[1] a + m[2] s`, `v = m[3] + m[4] a + m[5] s`.
    m: [f64; 6],
    pub range: (f64, f64),
    /// `s` divides the section's angle evenly; otherwise it is the parameter of a rational
    /// quadratic arc.
    even: bool,
}

impl RoundSurface {
    pub(super) fn uv(&self, a: f64, s: f64) -> (f64, f64) {
        let m = &self.m;
        (m[0] + m[1] * a + m[2] * s, m[3] + m[4] * a + m[5] * s)
    }
    /// `s` where the rational quadratic arc between contacts seen from the centre in the directions
    /// `e0` and `e1` has the parameter `q`.
    pub(super) fn s_at(&self, q: f64, e0: V3, e1: V3) -> f64 {
        if !self.even {
            return q;
        }
        let phi = norm(cross(e0, e1)).atan2(dot(e0, e1));
        0.5 + 2.0 * ((2.0 * q - 1.0) * (0.25 * phi).tan()).atan() / phi
    }
    /// The parameter `q` of [`Self::s_at`] at `s`.
    pub(super) fn q_at(&self, s: f64, e0: V3, e1: V3) -> f64 {
        if !self.even {
            return s;
        }
        let phi = norm(cross(e0, e1)).atan2(dot(e0, e1));
        0.5 + 0.5 * (0.5 * phi * (s - 0.5)).tan() / (0.25 * phi).tan()
    }
    /// The turn of `(u, v)` against `(a, s)`.
    pub(super) fn direct(&self) -> bool {
        self.m[1] * self.m[5] - self.m[2] * self.m[4] > 0.0
    }
    /// The point and its derivatives by `a` and `s`; `None` outside the surface's range of `a`.
    pub(super) fn d1(&self, a: f64, s: f64) -> Option<(V3, V3, V3)> {
        let e = 1e-9 * (self.range.1 - self.range.0).min(1.0);
        if a < self.range.0 - e || a > self.range.1 + e {
            return None;
        }
        let (u, v) = self.uv(a, s);
        let d = self.surf.d1(u, v).ok()?;
        let (su, sv) = (from_vec(&d.d1u), from_vec(&d.d1v));
        let m = &self.m;
        Some((
            from_pnt(&d.p),
            add(mul(su, m[1]), mul(sv, m[4])),
            add(mul(su, m[2]), mul(sv, m[5])),
        ))
    }
    /// The curve `a` constant and its parameters at `s` 0 and 1.
    pub(super) fn section(&self, a: f64) -> Result<(HCurve, f64, f64)> {
        let (u, v) = self.uv(a, 0.0);
        Ok(if self.m[5] != 0.0 {
            (Arc::new(self.surf.u_iso(u)?), v, v + self.m[5])
        } else {
            (Arc::new(self.surf.v_iso(v)?), u, u + self.m[2])
        })
    }
    /// The curve `s` constant and its parameter at `a`.
    pub(super) fn contact(&self, s: f64) -> Result<(HCurve, impl Fn(f64) -> f64)> {
        let (u, v) = self.uv(0.0, s);
        let along_u = self.m[1] != 0.0;
        let c = if along_u {
            self.surf.v_iso(v)?
        } else {
            self.surf.u_iso(u)?
        };
        let (k0, k1) = if along_u {
            (u, self.m[1])
        } else {
            (v, self.m[4])
        };
        Ok((Arc::new(c), move |a: f64| k0 + k1 * a))
    }

    /// The surface of a path's ball over the path's whole range: the cylinder or torus it is where
    /// the path is a line or a circle, or else a rational B-spline whose sections are exact arcs.
    pub(super) fn of(path: &Path) -> Result<RoundSurface> {
        if let Some(s) = cylinder_of(path)? {
            return Ok(s);
        }
        if let Some(s) = torus_of(path)? {
            return Ok(s);
        }
        skin_of(path)
    }
}

/// Deviation allowed between a path and the line or circle it is taken for.
const ANALYTIC_TOL: f64 = 1e-9;

fn cylinder_of(path: &Path) -> Result<Option<RoundSurface>> {
    let (st, r) = (path.stations(), path.r);
    let (first, last) = (st[0], st[st.len() - 1]);
    let Some(z) = unit(sub(last.c, first.c)) else {
        return Ok(None);
    };
    let e = first.spokes(r);
    for s in st {
        let d = sub(s.c, first.c);
        let f = s.spokes(r);
        if norm(sub(d, mul(z, dot(d, z)))) > ANALYTIC_TOL
            || r * dist(e[0], f[0]).max(dist(e[1], f[1])) > ANALYTIC_TOL
        {
            return Ok(None);
        }
    }
    let o = sub(first.c, mul(z, first.a));
    let Some(x) = unit(mul(add(e[0], e[1]), -1.0)) else {
        return Ok(None);
    };
    let pos = Ax3::new(pnt(o), dir(z)?, dir(x)?)?;
    let (x, y) = (from_dir(pos.x_direction()), from_dir(pos.y_direction()));
    let ang = |e: V3| dot(e, y).atan2(dot(e, x)).rem_euclid(std::f64::consts::TAU);
    let (u0, u1) = (ang(e[0]), ang(e[1]));
    let surf = Arc::new(Surface::Cylinder(CylindricalSurface::new(pos, r)?));
    Ok(Some(RoundSurface {
        surf,
        m: [u0, 0.0, u1 - u0, 0.0, 1.0, 0.0],
        range: path.range(),
        even: true,
    }))
}

/// The axis of a surface that turns about one.
fn axis_of(s: &Surface) -> Option<(V3, V3)> {
    let ax = match s {
        Surface::Cylinder(c) => c.position().axis(),
        Surface::Cone(c) => c.position().axis(),
        Surface::Torus(t) => t.position().axis(),
        _ => return None,
    };
    Some((from_pnt(ax.location()), from_dir(ax.direction())))
}

/// The axis of the circle through three points; `None` when they are nearly in line.
fn axis_through(a: V3, b: V3, c: V3) -> Option<(V3, V3)> {
    let (u, v) = (sub(b, a), sub(c, a));
    let w = cross(u, v);
    let w2 = dot(w, w);
    if w2.sqrt() < 1e-4 * norm(u) * norm(v) {
        return None;
    }
    let o = add(
        a,
        mul(
            add(mul(cross(w, u), dot(v, v)), mul(cross(v, w), dot(u, u))),
            0.5 / w2,
        ),
    );
    Some((o, unit(w)?))
}

fn torus_of(path: &Path) -> Result<Option<RoundSurface>> {
    let (st, r) = (path.stations(), path.r);
    let mid = path.at(0.5 * (path.range().0 + path.range().1))?;
    let axes = [
        axis_of(&path.sup[0].surf),
        axis_of(&path.sup[1].surf),
        axis_through(st[0].c, mid.c, st[st.len() - 1].c),
    ];
    'axes: for (o, mut z) in axes.into_iter().flatten() {
        // Coordinates of a station about the axis: height, distance, and its contacts' directions
        // in the meridian plane.
        let about = |s: &Station, z: V3| -> Option<[f64; 7]> {
            let d = sub(s.c, o);
            let h = dot(d, z);
            let q = sub(d, mul(z, h));
            let rho = unit(q)?;
            let e = s.spokes(r);
            let m = |e: V3| (dot(e, rho), dot(e, z));
            let off = dot(e[0], cross(z, rho))
                .abs()
                .max(dot(e[1], cross(z, rho)).abs());
            let ((a, b), (c, d)) = (m(e[0]), m(e[1]));
            Some([h, norm(q), a, b, c, d, off])
        };
        let Some(m0) = about(&mid, z) else { continue };
        for s in st {
            let Some(m) = about(s, z) else { continue 'axes };
            let bad = (m[0] - m0[0]).abs().max((m[1] - m0[1]).abs()).max(r * m[6]);
            let turn = (2..6).map(|k| r * (m[k] - m0[k]).abs()).fold(0.0, f64::max);
            if bad.max(turn) > ANALYTIC_TOL {
                continue 'axes;
            }
        }
        let big = m0[1];
        if big <= 1.0001 * r {
            // The tube reaches its own axis.
            return Ok(None);
        }
        let mut c = add(o, mul(z, m0[0]));
        let rho = unit(sub(mid.c, c)).unwrap_or([1.0, 0.0, 0.0]);
        if dot(mid.t, cross(z, rho)) < 0.0 {
            z = mul(z, -1.0);
            c = add(o, mul(z, dot(sub(mid.c, o), z)));
        }
        let pos = Ax3::new(pnt(c), dir(z)?, dir(mul(rho, -1.0))?)?;
        let e = mid.spokes(r);
        let ang = |e: V3| dot(e, z).atan2(dot(e, rho));
        let vm = ang(add(e[0], e[1]));
        let near = |e: V3| {
            let d = (ang(e) - vm + std::f64::consts::PI).rem_euclid(std::f64::consts::TAU)
                - std::f64::consts::PI;
            vm + d
        };
        let (mut v0, mut v1) = (near(e[0]), near(e[1]));
        if v0.min(v1) < 0.0 {
            v0 += std::f64::consts::TAU;
            v1 += std::f64::consts::TAU;
        }
        let surf = Arc::new(Surface::Torus(ToroidalSurface::new(pos, big, r)?));
        let u0 = std::f64::consts::PI - mid.a / big;
        return Ok(Some(RoundSurface {
            surf,
            m: [u0, 1.0 / big, 0.0, v0, 0.0, v1 - v0],
            range: path.range(),
            even: true,
        }));
    }
    Ok(None)
}

/// Control points of the arc between a station's contacts: the ends and `(w m, w)` in between.
fn arc_row(s: &Station, r: f64) -> Result<Vec<f64>> {
    let e = s.spokes(r);
    let wide = || {
        Error::NotImplemented(
            "a round between faces that nearly fold back on each other at a corner",
        )
    };
    let b = unit(add(e[0], e[1])).ok_or_else(wide)?;
    let w = dot(b, e[0]);
    if w < 0.05 {
        return Err(wide());
    }
    let m = add(s.c, mul(b, r / w));
    let (p, q) = (s.p[0], s.p[1]);
    Ok(vec![
        p[0],
        p[1],
        p[2],
        w * m[0],
        w * m[1],
        w * m[2],
        w,
        q[0],
        q[1],
        q[2],
    ])
}

fn arc_point(row: &[f64], s: f64) -> V3 {
    let (b0, b1, b2) = ((1.0 - s) * (1.0 - s), 2.0 * s * (1.0 - s), s * s);
    let w = b0 + b1 * row[6] + b2;
    [0, 1, 2].map(|k| (b0 * row[k] + b1 * row[3 + k] + b2 * row[7 + k]) / w)
}

fn skin_of(path: &Path) -> Result<RoundSurface> {
    let range = path.range();
    // Where the ball all but turns on the spot its contacts run far on a short way of its centre. The
    // surface's parameter then goes with them, or a small step of it would be a long one in space.
    let far = |k: usize| path.st.windows(2).map(|w| dist(w[0].p[k], w[1].p[k])).sum::<f64>();
    let run = far(0).max(far(1)) / (range.1 - range.0);
    let k = if run > 10.0 { run } else { 1.0 };
    // The contacts are only as sure as the last digits of the centre times that.
    let noise = 1e-15 * (1.0 + norm(path.st[0].c)) * k;
    let (f, _) = fit(
        (k * range.0, k * range.1),
        (8, 1024),
        (SKIN_TOL.0.max(noise), SKIN_TOL.1),
        |u| arc_row(&path.at((u / k).clamp(range.0, range.1))?, path.r),
        |x, y| {
            [0.0, 0.25, 0.5, 0.75, 1.0]
                .iter()
                .map(|&s| dist(arc_point(x, s), arc_point(y, s)))
                .fold(0.0, f64::max)
        },
    )?;
    let mut poles = Vec::with_capacity(3 * f.poles.len());
    let mut weights = Vec::with_capacity(3 * f.poles.len());
    for p in &f.poles {
        if p[6] <= 1e-3 {
            return Err(Error::NotDone("a corner's round has no regular surface"));
        }
        poles.push(pnt([p[0], p[1], p[2]]));
        poles.push(pnt([p[3] / p[6], p[4] / p[6], p[5] / p[6]]));
        poles.push(pnt([p[7], p[8], p[9]]));
        weights.extend([1.0, p[6], 1.0]);
    }
    let surf = BSplineSurface::new_rational(
        &poles,
        &weights,
        3,
        &f.knots,
        &[0.0, 1.0],
        &f.mults(),
        &[3, 3],
        3,
        2,
        false,
        false,
    )?;
    let out = RoundSurface {
        surf: Arc::new(Surface::BSpline(surf)),
        m: [0.0, k, 0.0, 0.0, 0.0, 1.0],
        range,
        even: false,
    };
    // The ball must not turn back on itself: the envelope folds where its path bends inside the arc.
    for s in path.stations() {
        // Where it fades out the arc is a point and goes no way.
        let arc = dist(s.p[0], s.p[1]) > 1e-7;
        for k in 0..=4 {
            let (p, pa, ps) = out
                .d1(s.a, k as f64 / 4.0)
                .ok_or(Error::NotDone("a corner's round has no regular surface"))?;
            if arc && dot(cross(pa, ps), sub(p, s.c)).abs() < 1e-3 * path.r * norm(ps)
                || dot(pa, s.t) < 1e-3
            {
                return Err(Error::RadiusTooBig(
                    "the round folds back on itself next to a corner",
                ));
            }
        }
    }
    Ok(out)
}

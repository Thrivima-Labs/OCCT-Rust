//! Exact orbit–tool intersection: where the path of one point of space under the motion meets
//! the tool, every crossing in order along the path.
//!
//! The path through `q` is a line (a slide), a helix (helical coordinates) or a circle (a turn,
//! within the branch of angles the tool's shadow uses). Lines are met with each face as lines,
//! circles as circles (exactly with a quadric), in quarter-turn pieces; helices through their
//! degree-9 B-spline interpolant (1e-13 off the exact curve). Every crossing is checked on the face itself (the face's point and the
//! path's point agree to `1e-9 ×` the tool's size), crossings on an edge shared by two faces are
//! one, and the crossings must alternate between entering the tool (`n̂ · V < 0`) and leaving it.
//! A path that grazes the tool (a tangency, a crossing through a vertex) does not alternate and is
//! reported as degenerate, so that the caller can step off it.

use crate::contact::{contact_gn, ContactCurve};
use crate::error::{cons, Result, SweepError};
use crate::motion::Frame;
use crate::profile::trig_bspline;
use crate::tool::Tool;
use crate::v3::*;
use occt_extrema2::int_cs::curves_face::CurvesFaceIntersector;
use occt_geom::{BSplineCurve, Curve, GeomAdaptorCurve, GeomCurve, HCurve};
use occt_gp::{Ax1, Dir, Lin};
use occt_topo::State;
use std::f64::consts::{FRAC_PI_2, PI};

/// One crossing of a path with the tool's boundary.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Hit {
    pub face: usize,
    pub uv: V2,
    /// The orbit parameter of the crossing (the motion's time to it from `s = 0`).
    pub s: f64,
    pub p: V3,
}

/// Paths of the motion against the tool.
pub(crate) struct Orbits<'a> {
    tl: &'a Tool,
    pub fr: Frame,
    pub sref: f64,
    ints: Vec<CurvesFaceIntersector>,
    /// Each face's box (from its surface's poles and its tolerance, so holding the whole face),
    /// a little enlarged: a piece of path whose poles' box misses it cannot meet the face.
    boxes: Vec<Option<[f64; 6]>>,
    /// Faces made of paths (`n̂ · V ≡ 0`, the walls of a swept solid): a path never crosses one,
    /// it can only lie in it, which no path the callers probe does.
    made_of_paths: Vec<bool>,
    /// Range of the orbit parameter over which a path can meet the tool (helical frames), or of
    /// the length along a line (slides).
    lo: f64,
    hi: f64,
    /// The tool's contours, by face: their vertices' face parameters and shadows.
    contours: Vec<(usize, Vec<V2>, Vec<V2>)>,
}

impl<'a> Orbits<'a> {
    pub fn new(tl: &'a Tool, fr: Frame, sref: f64) -> Result<Orbits<'a>> {
        let mut ints = Vec::with_capacity(tl.faces.len());
        let mut boxes = Vec::with_capacity(tl.faces.len());
        for f in &tl.faces {
            ints.push(CurvesFaceIntersector::new(&f.face, true).map_err(cons("path intersector"))?);
            let mut b = occt_bnd::bnd_box::BndBox::new();
            boxes.push(
                occt_bnd::brep_bnd_lib::add(f.face.as_shape(), &mut b, false)
                    .ok()
                    .and_then(|_| b.get().ok())
                    .map(|(x0, y0, z0, x1, y1, z1)| {
                        let g = 1e-6 * tl.scale;
                        [x0 - g, y0 - g, z0 - g, x1 + g, y1 + g, z1 + g]
                    }),
            );
        }
        let margin = 0.01 * tl.scale;
        let (lo, hi) = match fr {
            Frame::Linear { d, .. } => {
                let (a, b) = tl.extent_along(unit(d));
                (a - margin, b + margin)
            }
            Frame::Helical { o, a, k, .. } => {
                let (zl, zh) = tl.extent_along(a);
                let z0 = dot(o, a);
                let (s0, s1) = ((zl - z0 - margin) / k, (zh - z0 + margin) / k);
                (s0.min(s1), s0.max(s1))
            }
            Frame::Axial { .. } => (sref - PI, sref + PI),
        };
        Ok(Orbits {
            tl,
            fr,
            sref,
            ints,
            boxes,
            made_of_paths: (0..tl.faces.len())
                .map(|fi| crate::contact::inert(tl, &fr, fi))
                .collect(),
            lo,
            hi,
            contours: Vec::new(),
        })
    }

    /// With the tool's contours, so that paths passing close beside one are met reliably there.
    pub fn with_contours(mut self, curves: &[ContactCurve]) -> Self {
        self.contours = curves
            .iter()
            .map(|cc| {
                let f = &self.tl.faces[cc.face];
                let n = cc.span() as usize;
                let uv: Vec<V2> = (0..=n).map(|i| cc.vertex(i)).collect();
                let q = uv
                    .iter()
                    .map(|p| self.fr.project(f.point(p[0], p[1]), self.sref).0)
                    .collect();
                (cc.face, uv, q)
            })
            .collect();
        self
    }

    /// Every crossing of the path through `q` with the tool, in order of `s`; `None` when the
    /// path grazes the tool (the crossings do not alternate in and out).
    pub fn hits(&mut self, q: V2) -> Result<Option<Vec<Hit>>> {
        let fr = self.fr;
        let hits = self.crossings(q)?;
        // the crossings alternate in and out
        for (i, h) in hits.iter().enumerate() {
            let g = contact_gn(&self.tl.faces[h.face], &fr, h.uv[0], h.uv[1]);
            let want_in = i % 2 == 0;
            if !g.is_finite() || g.abs() < 1e-9 || (g < 0.0) != want_in {
                return Ok(None);
            }
        }
        if hits.len() % 2 == 1 {
            return Ok(None);
        }
        Ok(Some(hits))
    }

    /// The crossings of the path through `q` with every face, in order of `s`, one per point
    /// where the path passes through an edge or a seam; not checked to alternate.
    fn crossings(&mut self, q: V2) -> Result<Vec<Hit>> {
        let scale = self.tl.scale;
        let fr = self.fr;
        let mut raw: Vec<Hit> = Vec::new();
        match fr {
            Frame::Linear { d, .. } => {
                let x = fr.lift(q, 0.0);
                let dh = unit(d);
                let lin = Lin::new(Ax1::new(
                    pnt(x),
                    Dir::new(dh[0], dh[1], dh[2]).map_err(cons("path"))?,
                ));
                for (fi, it) in self.ints.iter_mut().enumerate() {
                    if self.made_of_paths[fi] {
                        continue;
                    }
                    it.perform(&lin, self.lo, self.hi)
                        .map_err(cons("path intersection"))?;
                    collect(it, fi, self.tl, &mut raw, |w| add(x, mul(dh, w)))?;
                }
            }
            Frame::Helical { .. } | Frame::Axial { .. } => {
                // a turn's path is a circle: met with each face as one (exactly with a quadric,
                // and cheaper to sample against any other surface than its interpolant)
                let turn = matches!(fr, Frame::Axial { k, .. } if k == 0.0);
                let n = (((self.hi - self.lo) / FRAC_PI_2).ceil() as usize).max(1);
                for i in 0..n {
                    let a0 = self.lo + (self.hi - self.lo) * i as f64 / n as f64;
                    let a1 = self.lo + (self.hi - self.lo) * (i + 1) as f64 / n as f64;
                    let trig = trig_bspline(a0, a1);
                    let poles: Vec<occt_gp::Pnt> = (0..trig.cos.len())
                        .map(|j| pnt(lift_trig(&fr, q, trig.cos[j], trig.sin[j], trig.phi[j])))
                        .collect();
                    let pb = poles.iter().fold(
                        [
                            f64::INFINITY,
                            f64::INFINITY,
                            f64::INFINITY,
                            f64::NEG_INFINITY,
                            f64::NEG_INFINITY,
                            f64::NEG_INFINITY,
                        ],
                        |b: [f64; 6], p: &occt_gp::Pnt| {
                            [
                                b[0].min(p.x()),
                                b[1].min(p.y()),
                                b[2].min(p.z()),
                                b[3].max(p.x()),
                                b[4].max(p.y()),
                                b[5].max(p.z()),
                            ]
                        },
                    );
                    // (the circle starts where the piece does: its parameter runs from 0)
                    let circle = if turn { self.turn_circle(q, a0)? } else { None };
                    let (hc, lo, hi): (HCurve, f64, f64) = match circle {
                        Some(hc) => (hc, 0.0, a1 - a0),
                        None => {
                            let c = BSplineCurve::new(
                                poles,
                                trig.knots.clone(),
                                trig.mults.clone(),
                                9,
                                false,
                            )
                            .map_err(cons("path"))?;
                            let (lo, hi) = (c.first_parameter(), c.last_parameter());
                            (std::sync::Arc::new(Curve::BSpline(c)), lo, hi)
                        }
                    };
                    let ad = GeomAdaptorCurve::new(&hc).map_err(cons("path"))?;
                    for (fi, it) in self.ints.iter_mut().enumerate() {
                        if self.made_of_paths[fi] {
                            continue;
                        }
                        // (the piece lies in its poles' hull)
                        if let Some(fb) = self.boxes[fi] {
                            if (0..3).any(|k| pb[k] > fb[k + 3] || pb[k + 3] < fb[k]) {
                                continue;
                            }
                        }
                        it.perform_curve(&ad, lo, hi)
                            .map_err(cons("path intersection"))?;
                        collect(it, fi, self.tl, &mut raw, |w| match hc.d0(w) {
                            Ok(p) => from_pnt(&p),
                            Err(_) => [f64::NAN; 3],
                        })?;
                    }
                }
            }
        }
        // An intersector's crossing lies on the path only to its tolerance across the path; where
        // the path meets the face at a grazing angle (beside a contour) its place along the path
        // is off by far more, enough to stand apart from the same crossing found exactly below.
        // Each is solved exactly from where it was found (`π(S(u, v)) = q`), so that one
        // crossing found twice is one point.
        for h in &mut raw {
            if let Some(uv) = self.solve_on(h.face, h.uv, q) {
                if self.tl.faces[h.face].inside(uv[0], uv[1]) {
                    h.uv = uv;
                    h.p = self.tl.faces[h.face].point(uv[0], uv[1]);
                }
            }
        }
        // A path passing close beside a contour crosses its face twice close together, where
        // sampled intersection can miss the pair: it is solved from the contour's nearest point
        // (every run of the contour's shadow within reach of `q`).
        let reach = 0.01 * scale;
        for (face, uv, qs) in &self.contours {
            let mut best: Option<(f64, V2)> = None;
            let flush = |best: &mut Option<(f64, V2)>, raw: &mut Vec<Hit>| {
                if let Some((_, uv_c)) = best.take() {
                    if let Some(pair) = self.fold_pair(*face, uv_c, q) {
                        raw.extend(pair);
                    }
                }
            };
            for i in 0..qs.len().saturating_sub(1) {
                let d = sub2(qs[i + 1], qs[i]);
                let l2 = dot2(d, d);
                let w = if l2 > 0.0 {
                    (dot2(sub2(q, qs[i]), d) / l2).clamp(0.0, 1.0)
                } else {
                    0.0
                };
                let dist = dist2(q, lerp2(qs[i], qs[i + 1], w));
                if dist <= reach {
                    if best.is_none_or(|b| dist < b.0) {
                        best = Some((dist, lerp2(uv[i], uv[i + 1], w)));
                    }
                } else {
                    flush(&mut best, &mut raw);
                }
            }
            flush(&mut best, &mut raw);
        }
        // the orbit parameter of each crossing, from its point
        for h in &mut raw {
            h.s = fr.project(h.p, self.sref).1;
        }
        raw.sort_by(|a, b| a.s.total_cmp(&b.s));
        // one crossing where a path passes through an edge (two faces) or a seam (one face twice)
        let speed = |p: V3| norm(fr.velocity(p)).max(1e-300);
        let mut hits: Vec<Hit> = Vec::new();
        for h in raw {
            if let Some(last) = hits.last() {
                if (h.s - last.s).abs() * speed(h.p) <= 1e-9 * scale
                    || norm(sub(h.p, last.p)) <= 1e-9 * scale
                {
                    continue;
                }
            }
            hits.push(h);
        }
        Ok(hits)
    }

    /// The path through `q` of a turn, as a circle whose parameter is the turn's angle from `s0`;
    /// `None` for a screw, or a point on the axis.
    fn turn_circle(&self, q: V2, s0: f64) -> Result<Option<HCurve>> {
        let Frame::Axial { o, a, k: 0.0, .. } = self.fr else {
            return Ok(None);
        };
        let scale = self.tl.scale;
        if q[0].abs() <= 1e-9 * scale {
            return Ok(None);
        }
        let ctr = add(o, mul(a, q[1]));
        let x0 = sub(self.fr.lift(q, s0), ctr);
        let r = norm(x0);
        let xd = mul(x0, 1.0 / r);
        let ax = occt_gp::Ax2::new(
            pnt(ctr),
            Dir::new(a[0], a[1], a[2]).map_err(cons("path"))?,
            Dir::new(xd[0], xd[1], xd[2]).map_err(cons("path"))?,
        )
        .map_err(cons("path"))?;
        let c = occt_geom::Circle::new(ax, r).map_err(cons("path"))?;
        let hc: HCurve = std::sync::Arc::new(Curve::Circle(c));
        // the circle's parameter must be the turn's angle
        for s in [0.0, 0.5, 1.5] {
            let p = hc.d0(s).map_err(cons("path"))?;
            if norm(sub(from_pnt(&p), self.fr.lift(q, s0 + s))) > 1e-12 * scale {
                return Ok(None);
            }
        }
        Ok(Some(hc))
    }

    /// The crossings of the path through `q`, stepping a little off it (along `off`) if it grazes
    /// the tool there.
    pub fn hits_near(&mut self, q: V2, off: V2) -> Result<Vec<Hit>> {
        for k in 0..6 {
            let w = [0.0, 0.37, -0.61, 1.13, -1.71, 2.39][k];
            let qq = add2(q, mul2(off, w));
            if let Some(h) = self.hits(qq)? {
                return Ok(h);
            }
        }
        Err(SweepError::Envelope(
            "a path of the motion grazes the tool wherever it is probed".into(),
        ))
    }

    /// The point of face `face` on the path through `q` (`π(S(u, v)) = q`), by Newton's method
    /// from `uv`, to rounding; `None` where it does not converge.
    fn solve_on(&self, face: usize, mut uv: V2, q: V2) -> Option<V2> {
        let f = &self.tl.faces[face];
        let fr = &self.fr;
        let scale = self.tl.scale;
        for _ in 0..40 {
            let (p, su, sv) = f.d1(uv[0], uv[1]);
            let dq = fr.dproject(p);
            let j = [
                [dot(dq[0], su), dot(dq[0], sv)],
                [dot(dq[1], su), dot(dq[1], sv)],
            ];
            let r = sub2(fr.project(p, self.sref).0, q);
            if norm2(r) <= 1e-13 * scale {
                return Some(uv);
            }
            let det = j[0][0] * j[1][1] - j[0][1] * j[1][0];
            if det.is_nan() || det == 0.0 {
                return None;
            }
            uv = [
                uv[0] - (j[1][1] * r[0] - j[0][1] * r[1]) / det,
                uv[1] - (j[0][0] * r[1] - j[1][0] * r[0]) / det,
            ];
        }
        None
    }

    /// The two crossings of the path through `q` with face `face` next to the point `uv_c` of
    /// one of its contours (where the path is tangent to the face), when the path passes on the
    /// face's side of the contour: exact solutions of `π(S(u, v)) = q`, both on the face.
    ///
    /// They lie `O(√d)` apart along the path for a path `d` off the contour, so an intersector
    /// that samples the path can miss them; they are found from the contour's point, a step
    /// either way along the direction the projection folds over.
    pub fn fold_pair(&self, face: usize, uv_c: V2, q: V2) -> Option<[Hit; 2]> {
        let f = &self.tl.faces[face];
        let fr = &self.fr;
        let jac = |uv: V2| {
            let (p, su, sv) = f.d1(uv[0], uv[1]);
            let dq = fr.dproject(p);
            (
                p,
                [
                    [dot(dq[0], su), dot(dq[0], sv)],
                    [dot(dq[1], su), dot(dq[1], sv)],
                ],
            )
        };
        // the fold direction: the near-null direction of the projection's Jacobian
        let (_, j) = jac(uv_c);
        let (a, b, c) = (
            j[0][0] * j[0][0] + j[1][0] * j[1][0],
            j[0][0] * j[0][1] + j[1][0] * j[1][1],
            j[0][1] * j[0][1] + j[1][1] * j[1][1],
        );
        let lmin = 0.5 * (a + c) - (0.25 * (a - c) * (a - c) + b * b).sqrt();
        let k = if b.abs() > 1e-300 {
            [b, lmin - a]
        } else if a <= c {
            [1.0, 0.0]
        } else {
            [0.0, 1.0]
        };
        let kn = norm2(k);
        if kn.is_nan() || kn <= 0.0 {
            return None;
        }
        let k = mul2(k, 1.0 / kn);
        let newton = |uv: V2| self.solve_on(face, uv, q);
        let span = ((f.ub[1] - f.ub[0]).abs() + (f.ub[3] - f.ub[2]).abs()).max(1e-300);
        let mut eps = 0.05 * span;
        for _ in 0..16 {
            let sols: Vec<V2> = [1.0, -1.0]
                .iter()
                .filter_map(|&sg| newton(add2(uv_c, mul2(k, sg * eps))))
                .filter(|uv| dist2(*uv, uv_c) <= 4.0 * eps)
                .collect();
            if sols.len() == 2 && dist2(sols[0], sols[1]) > 1e-9 * span {
                let hit = |uv: V2| -> Option<Hit> {
                    if !f.inside(uv[0], uv[1]) {
                        return None;
                    }
                    let p = f.point(uv[0], uv[1]);
                    let s = fr.project(p, self.sref).1;
                    Some(Hit { face, uv, s, p })
                };
                let (h0, h1) = (hit(sols[0])?, hit(sols[1])?);
                return Some(if h0.s <= h1.s { [h0, h1] } else { [h1, h0] });
            }
            eps *= 0.25;
        }
        None
    }
}

/// The point of the path through `q` from the B-spline coefficients of `cos φ`, `sin φ` and `φ`
/// (the path is affine in them, so their poles map to the path's poles).
fn lift_trig(fr: &Frame, q: V2, c: f64, s: f64, phi: f64) -> V3 {
    match *fr {
        Frame::Helical { o, e1, e2, a, k } => add(
            o,
            add(
                add(mul(e1, q[0] * c - q[1] * s), mul(e2, q[0] * s + q[1] * c)),
                mul(a, k * phi),
            ),
        ),
        Frame::Axial { o, e1, e2, a, k } => add(
            add(o, mul(a, q[1] + k * phi)),
            add(mul(e1, q[0] * c), mul(e2, q[0] * s)),
        ),
        Frame::Linear { .. } => [f64::NAN; 3],
    }
}

fn collect(
    it: &CurvesFaceIntersector,
    fi: usize,
    tl: &Tool,
    out: &mut Vec<Hit>,
    at: impl Fn(f64) -> V3,
) -> Result<()> {
    if !it.is_done() {
        return Err(SweepError::Construction(
            "a path of the motion could not be met with the tool".into(),
        ));
    }
    for i in 1..=it.nb_pnt() {
        if !matches!(it.state(i), State::In | State::On) {
            continue;
        }
        let uv = [it.u_parameter(i), it.v_parameter(i)];
        let on = tl.faces[fi].point(uv[0], uv[1]);
        if norm(sub(on, at(it.w_parameter(i)))) <= 1e-9 * tl.scale {
            out.push(Hit {
                face: fi,
                uv,
                s: 0.0,
                p: on,
            });
        }
    }
    Ok(())
}

/// The groups the motion from `t0` to `t1` makes of a path's intervals: consecutive intervals
/// `[aᵢ, bᵢ]` whose sweeps `[aᵢ + t0, bᵢ + t1]` overlap are one group. Returned as the indices of
/// each group's first entry and last exit into `hits`.
pub(crate) fn groups(hits: &[Hit], len: f64) -> Vec<(usize, usize)> {
    let mut out: Vec<(usize, usize)> = Vec::new();
    let mut i = 0;
    while i + 1 < hits.len() {
        match out.last_mut() {
            Some(g) if hits[i].s - hits[g.1].s <= len => g.1 = i + 1,
            _ => out.push((i, i + 1)),
        }
        i += 2;
    }
    out
}

//! Exact orbit–tool intersection: where the path of one point of space under the motion meets
//! the tool, every crossing in order along the path.
//!
//! The path through `q` is a line (a slide), a helix (helical coordinates) or a circle (a turn,
//! within the branch of angles the tool's shadow uses). Lines are met with each face as lines;
//! helices and circles through their degree-9 B-spline interpolant (1e-13 off the exact curve) in
//! quarter-turn pieces. Every crossing is checked on the face itself (the face's point and the
//! path's point agree to `1e-9 ×` the tool's size), crossings on an edge shared by two faces are
//! one, and the crossings must alternate between entering the tool (`n̂ · V < 0`) and leaving it.
//! A path that grazes the tool (a tangency, a crossing through a vertex) does not alternate and is
//! reported as degenerate, so that the caller can step off it.

use crate::contact::contact_gn;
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
    /// Range of the orbit parameter over which a path can meet the tool (helical frames), or of
    /// the length along a line (slides).
    lo: f64,
    hi: f64,
}

impl<'a> Orbits<'a> {
    pub fn new(tl: &'a Tool, fr: Frame, sref: f64) -> Result<Orbits<'a>> {
        let mut ints = Vec::with_capacity(tl.faces.len());
        for f in &tl.faces {
            ints.push(CurvesFaceIntersector::new(&f.face, true).map_err(cons("path intersector"))?);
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
            lo,
            hi,
        })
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
                    it.perform(&lin, self.lo, self.hi)
                        .map_err(cons("path intersection"))?;
                    collect(it, fi, self.tl, &mut raw, |w| add(x, mul(dh, w)))?;
                }
            }
            Frame::Helical { .. } | Frame::Axial { .. } => {
                let n = (((self.hi - self.lo) / FRAC_PI_2).ceil() as usize).max(1);
                for i in 0..n {
                    let a0 = self.lo + (self.hi - self.lo) * i as f64 / n as f64;
                    let a1 = self.lo + (self.hi - self.lo) * (i + 1) as f64 / n as f64;
                    let trig = trig_bspline(a0, a1);
                    let poles = (0..trig.cos.len())
                        .map(|j| pnt(lift_trig(&fr, q, trig.cos[j], trig.sin[j], trig.phi[j])))
                        .collect();
                    let c =
                        BSplineCurve::new(poles, trig.knots.clone(), trig.mults.clone(), 9, false)
                            .map_err(cons("path"))?;
                    let (lo, hi) = (c.first_parameter(), c.last_parameter());
                    let hc: HCurve = std::sync::Arc::new(Curve::BSpline(c));
                    let ad = GeomAdaptorCurve::new(&hc).map_err(cons("path"))?;
                    for (fi, it) in self.ints.iter_mut().enumerate() {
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

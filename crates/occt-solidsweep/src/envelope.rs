//! The swept solid of a partial motion, assembled face by face from its envelope.
//!
//! For a slide, a turn or a screw every face of the tool splits along its characteristic curves
//! into a part that trails the motion (`n̂ · V < 0`) and a part that leads it (`n̂ · V > 0`). When
//! every orbit that meets the tool meets it in one interval (the tool is *orbit-convex*), the
//! swept solid along that orbit is `[α + t0, β + t1]`, and its boundary is
//!
//! - the trailing faces at the start placement (they are where each orbit enters),
//! - the leading faces at the end placement (where each orbit leaves),
//! - and the walls: every characteristic curve, and every sharp edge between a trailing and a
//!   leading face, carried along the motion from `t0` to `t1` (an extrusion, a revolution or a
//!   helicoid of the curve, built exactly from its B-spline form).
//!
//! The faces are split exactly with `BOPAlgo_BuilderFace` along fitted characteristic edges
//! (pcurve and 3D curve checked against the exact curve), sewn, and the solid is then
//! *certified*: its volume must equal `vol(tool) + (t1 − t0) ∫_D J` (the shadow's measure in orbit
//! coordinates), which holds exactly when no orbit meets the tool twice and the envelope does not
//! fold through itself. A tool that fails the certificate is refused, never returned.

use crate::contact::{boundary_roots, contact_gn, trace_face, ContactCurve, Root};
use crate::error::{cons, Result, SweepError};
use crate::motion::{Frame, Motion};
use crate::profile::{trig_bspline, Trig};
use crate::tool::{FaceGeom, Tool};
use crate::v3::*;
use occt_approx::interpolate::Interpolator;
use occt_bop::bopalgo::BuilderFace;
use occt_bopds::boptools::AlgoTools;
use occt_brepbuilder::{MakeEdge, MakeFace, MakeVertex};
use occt_classify::fclass2d::FClass2d;
use occt_geom::geom2d::{BSplineCurve2d, Curve2d, GeomCurve2d, HCurve2d};
use occt_geom::{
    BSplineCurve, BSplineSurface, Curve, GeomCurve, HCurve, HSurface, Surface, TrimmedCurve,
};
use occt_gp::Pnt2d;
use occt_topo::brep::tool as bt;
use occt_topo::top_exp::Explorer;
use occt_topo::{
    Builder, Edge, Face, IndexedMapOfShape, Location, Orientation, Shape, ShapeEnum, Shell, Vertex,
};
use std::sync::Arc as Rc;

/// One piece of a characteristic curve inside its face's parameter domain.
pub(crate) struct Piece {
    pub face: usize,
    pub curve: usize,
    pub sa: f64,
    pub sb: f64,
    /// Added to the curve's (unwrapped) parameters to bring this piece into the face's domain.
    pub shift: V2,
    /// Where each end lies on a tool edge (edge, parameter, point); `None` for the start and end
    /// of a closed curve that crosses no seam.
    pub ends: [Option<(usize, f64, V3)>; 2],
}

/// Vertices on the tool's edges, shared by the edges' pieces and the curves ending there.
struct Verts {
    on_edge: Vec<Vec<(f64, Vertex, V3)>>,
    /// Where curves end on a degenerate edge (a pole or an apex): one 3D point, many parameters.
    on_degenerate: Vec<Vec<f64>>,
    tol: f64,
}

impl Verts {
    fn get(&mut self, tl: &Tool, edge: usize, t: f64, p: V3) -> Vertex {
        let eg = &tl.edges[edge];
        if eg.degenerate {
            let cuts = &mut self.on_degenerate[edge];
            if !cuts
                .iter()
                .any(|c| (c - t).abs() <= 1e-9 * (eg.t1 - eg.t0).abs())
            {
                cuts.push(t);
            }
            return occt_topo::top_exp::first_vertex(&eg.edge, false);
        }
        for (_, v, q) in &self.on_edge[edge] {
            if norm(sub(*q, p)) < self.tol {
                return v.clone();
            }
        }
        // the edge's own end vertices
        let e = &tl.edges[edge].edge;
        for v in edge_vertices(e) {
            let q = from_pnt(&bt::pnt(&v));
            if norm(sub(q, p)) < self.tol {
                self.on_edge[edge].push((t, v.clone(), q));
                return v;
            }
        }
        let v: Vertex = MakeVertex::new(&pnt(p));
        self.on_edge[edge].push((t, v.clone(), p));
        v
    }
}

fn edge_vertices(e: &Edge) -> Vec<Vertex> {
    let mut out = Vec::new();
    let mut ex = Explorer::find(e.as_shape(), ShapeEnum::Vertex);
    while ex.more() {
        out.push(Vertex::from_shape_unchecked(ex.current().clone()));
        ex.next();
    }
    out
}

/// Split the characteristic curves at the seams of their faces.
pub(crate) fn pieces(tl: &Tool, fr: &Frame, curves: &[ContactCurve]) -> Result<Vec<Piece>> {
    let mut out = Vec::new();
    for (ci, c) in curves.iter().enumerate() {
        let f = &tl.faces[c.face];
        let span = c.span();
        let n = (span as usize).max(1);
        let [u0, u1, v0, v1] = f.ub;
        // which period cell each point is in. Only a face that spans a whole period has a seam
        // inside it to cross; on one that spans less, the curve stays in the copy of the period
        // nearest the face's middle, whichever side of the range's end its ends round to (a curve
        // ending on the face's boundary edge lands a rounding off it either way).
        let index = |x: f64, lo: f64, hi: f64, per: Option<f64>| -> i64 {
            match per {
                Some(p) if hi - lo >= p * (1.0 - 1e-12) => ((x - lo) / p).floor() as i64,
                Some(p) => ((x - 0.5 * (lo + hi)) / p).round() as i64,
                None => 0,
            }
        };
        let cell =
            |uv: V2| -> (i64, i64) { (index(uv[0], u0, u1, f.uper), index(uv[1], v0, v1, f.vper)) };
        // crossings: parameters where the curve passes from one cell to the next
        let mut cuts: Vec<(f64, (i64, i64))> = Vec::new();
        let mut prev = cell(c.eval(f, fr, 0.0));
        for i in 1..=n {
            let s = i as f64;
            let cur = cell(c.eval(f, fr, s));
            if cur != prev {
                // bisect for the exact crossing
                let (mut lo, mut hi) = (s - 1.0, s);
                for _ in 0..80 {
                    let m = 0.5 * (lo + hi);
                    if cell(c.eval(f, fr, m)) == prev {
                        lo = m;
                    } else {
                        hi = m;
                    }
                }
                cuts.push((0.5 * (lo + hi), cur));
                prev = cur;
            }
        }
        let shift_of = |k: (i64, i64)| -> V2 {
            [
                -(k.0 as f64) * f.uper.unwrap_or(0.0),
                -(k.1 as f64) * f.vper.unwrap_or(0.0),
            ]
        };
        let seam_end = |s: f64| -> Result<(usize, f64, V3)> {
            let uv = c.eval(f, fr, s);
            let p = f.point(uv[0], uv[1]);
            seam_point(tl, c.face, p).ok_or_else(|| {
                SweepError::Construction(
                    "a characteristic curve crosses a seam no edge lies on".into(),
                )
            })
        };
        let end_of = |r: &Option<Root>| r.map(|r| (r.edge, r.t, r.p));
        if cuts.is_empty() {
            out.push(Piece {
                face: c.face,
                curve: ci,
                sa: 0.0,
                sb: span,
                shift: shift_of(cell(c.eval(f, fr, 0.5 * span))),
                ends: if c.closed {
                    [None, None]
                } else {
                    [end_of(&c.ends[0]), end_of(&c.ends[1])]
                },
            });
            continue;
        }
        if c.closed {
            // pieces between consecutive crossings, the last wrapping round to the first
            for k in 0..cuts.len() {
                let (sa, cell_a) = cuts[k];
                let sb = if k + 1 < cuts.len() {
                    cuts[k + 1].0
                } else {
                    cuts[0].0 + span
                };
                let mid = 0.5 * (sa + sb);
                let mid_uv = c.eval(f, fr, mid.rem_euclid(span));
                let wrapped = if mid >= span {
                    add2(mid_uv, c.wrap)
                } else {
                    mid_uv
                };
                let _ = cell_a;
                let shift = shift_of(cell(wrapped));
                out.push(Piece {
                    face: c.face,
                    curve: ci,
                    sa,
                    sb,
                    shift,
                    ends: [
                        Some(seam_end(sa.rem_euclid(span))?),
                        Some(seam_end(sb.rem_euclid(span))?),
                    ],
                });
            }
        } else {
            let mut sa = 0.0;
            let mut ea = end_of(&c.ends[0]);
            for &(s, _) in &cuts {
                let shift = shift_of(cell(c.eval(f, fr, 0.5 * (sa + s))));
                let es = Some(seam_end(s)?);
                out.push(Piece {
                    face: c.face,
                    curve: ci,
                    sa,
                    sb: s,
                    shift,
                    ends: [ea, es],
                });
                sa = s;
                ea = es;
            }
            let shift = shift_of(cell(c.eval(f, fr, 0.5 * (sa + span))));
            out.push(Piece {
                face: c.face,
                curve: ci,
                sa,
                sb: span,
                shift,
                ends: [ea, end_of(&c.ends[1])],
            });
        }
    }
    Ok(out)
}

/// The point of edge `e` nearest `p`: (distance, parameter).
fn nearest_on_edge(e: &crate::tool::EdgeGeom, p: V3) -> (f64, f64) {
    let m = 256;
    let mut best = (f64::INFINITY, e.t0);
    for k in 0..=m {
        let t = e.t0 + (e.t1 - e.t0) * k as f64 / m as f64;
        let d = norm(sub(e.point(t), p));
        if d < best.0 {
            best = (d, t);
        }
    }
    let h = ((e.t1 - e.t0) / m as f64).abs();
    let (lo0, hi0) = (e.t0.min(e.t1), e.t0.max(e.t1));
    let (mut lo, mut hi) = ((best.1 - h).max(lo0), (best.1 + h).min(hi0));
    let gr = 0.618_033_988_749_894_9;
    for _ in 0..100 {
        let a = hi - gr * (hi - lo);
        let b = lo + gr * (hi - lo);
        if norm(sub(e.point(a), p)) < norm(sub(e.point(b), p)) {
            hi = b;
        } else {
            lo = a;
        }
    }
    let t = 0.5 * (lo + hi);
    (norm(sub(e.point(t), p)), t)
}

/// The seam edge of face `fi` through `p`, and the parameter of `p` on it.
fn seam_point(tl: &Tool, fi: usize, p: V3) -> Option<(usize, f64, V3)> {
    let f = &tl.faces[fi];
    let mut best: Option<(f64, usize, f64)> = None;
    for (ei, e) in tl.edges.iter().enumerate() {
        if e.degenerate || !bt::is_closed_on_face(&e.edge, &f.face) {
            continue;
        }
        let (d, t) = nearest_on_edge(e, p);
        if best.as_ref().is_none_or(|b| d < b.0) {
            best = Some((d, ei, t));
        }
    }
    let (d, ei, t) = best?;
    if d > 1e-6 * tl.scale {
        return None;
    }
    Some((ei, t, tl.edges[ei].point(t)))
}

/// Whether a piece of a characteristic curve runs along an edge of its face: such a curve is
/// already an edge, and is carried along as a wall when it parts a trailing from a leading face.
pub(crate) fn on_an_edge(tl: &Tool, fr: &Frame, curves: &[ContactCurve], pc: &Piece) -> bool {
    let c = &curves[pc.curve];
    let f = &tl.faces[pc.face];
    let span = c.span();
    let pts: Vec<V3> = [0.25, 0.5, 0.75]
        .iter()
        .map(|w| {
            let s = pc.sa + (pc.sb - pc.sa) * w;
            let uv = c.eval(f, fr, if s > span { s - span } else { s });
            f.point(uv[0], uv[1])
        })
        .collect();
    tl.edges.iter().any(|e| {
        !e.degenerate
            && e.sides.iter().any(|(sf, _)| *sf == pc.face)
            && pts
                .iter()
                .all(|p| nearest_on_edge(e, *p).0 <= 1e-7 * tl.scale)
    })
}

/// A fitted characteristic edge: its 3D curve, its pcurve on the face, and the measured gap
/// between them and the exact curve.
struct Fitted {
    c3: BSplineCurve,
    c2: BSplineCurve2d,
    len: f64,
    err: f64,
}

fn fit_piece(tl: &Tool, fr: &Frame, curves: &[ContactCurve], pc: &Piece) -> Result<Fitted> {
    let c = &curves[pc.curve];
    let f = &tl.faces[pc.face];
    let span = c.span();
    let at = |s: f64| -> V2 {
        let (s2, extra) = if c.closed && s > span {
            (s - span, c.wrap)
        } else {
            (s, [0.0, 0.0])
        };
        add2(add2(c.eval(f, fr, s2.min(span)), extra), pc.shift)
    };
    let tol = 1e-7 * tl.scale;
    // The fit is a cubic spline in arc length, clamped to the exact tangents at both ends (a
    // spline left free at its ends converges only as h²). Arc length comes from the chords with
    // Richardson's correction (the midpoints, which also check the fit, halve every chord), so
    // the parameter is the curve's own to O(h⁴) and the spline converges as h⁴.
    let end_tangent = |s: f64, inward: f64| -> Option<(V2, V3)> {
        let d = 1e-5 * (pc.sb - pc.sa) * inward;
        let (u0, u1, u2) = (at(s), at(s + d), at(s + 2.0 * d));
        let duv = [
            (-3.0 * u0[0] + 4.0 * u1[0] - u2[0]) / (2.0 * d),
            (-3.0 * u0[1] + 4.0 * u1[1] - u2[1]) / (2.0 * d),
        ];
        let (p0, p1, p2) = (
            f.point(u0[0], u0[1]),
            f.point(u1[0], u1[1]),
            f.point(u2[0], u2[1]),
        );
        let dp = mul(
            add(add(mul(p0, -3.0), mul(p1, 4.0)), mul(p2, -1.0)),
            1.0 / (2.0 * d),
        );
        let sp = norm(dp);
        if sp.is_nan()
            || sp <= 1e-12 * tl.scale / (pc.sb - pc.sa)
            || !duv[0].is_finite()
            || !duv[1].is_finite()
        {
            return None;
        }
        Some((mul2(duv, 1.0 / sp), mul(dp, 1.0 / sp)))
    };
    let (ta, tb) = (end_tangent(pc.sa, 1.0), end_tangent(pc.sb, -1.0));
    if std::env::var_os("OCCT_SWEEP_DEBUG_FIT").is_some() {
        eprintln!(
            "piece s {}..{} span {span} closed {} ta {ta:?} tb {tb:?} uva {:?} uvb {:?}",
            pc.sa,
            pc.sb,
            c.closed,
            at(pc.sa),
            at(pc.sb)
        );
    }
    let mut n = 8usize;
    loop {
        let ss: Vec<f64> = (0..=2 * n)
            .map(|k| pc.sa + (pc.sb - pc.sa) * k as f64 / (2 * n) as f64)
            .collect();
        let uv_all: Vec<V2> = ss.iter().map(|&s| at(s)).collect();
        let p_all: Vec<V3> = uv_all.iter().map(|uv| f.point(uv[0], uv[1])).collect();
        let mut par = vec![0.0; n + 1];
        let mut mid = vec![0.0; n];
        for k in 0..n {
            let (a, m, b) = (p_all[2 * k], p_all[2 * k + 1], p_all[2 * k + 2]);
            let l1 = norm(sub(b, a));
            let (h1, h2) = (norm(sub(m, a)), norm(sub(b, m)));
            let l = ((4.0 * (h1 + h2) - l1) / 3.0).max(1e-12 * tl.scale);
            par[k + 1] = par[k] + l;
            mid[k] = par[k] + l * h1 / (h1 + h2).max(1e-300);
        }
        let len = par[n];
        let parn: Vec<f64> = par.iter().map(|p| p / len).collect();
        let ps: Vec<V3> = (0..=n).map(|k| p_all[2 * k]).collect();
        let uvs: Vec<V2> = (0..=n).map(|k| uv_all[2 * k]).collect();
        let fit3 = Interpolator::<3>::with_parameters(&ps, &parn, false, 1e-14 * tl.scale)
            .ok()
            .and_then(|mut it| {
                if let (Some(a), Some(b)) = (ta, tb) {
                    it.load_ends(mul(a.1, len), mul(b.1, len), false).ok()?;
                }
                it.perform().ok()?;
                it.result().cloned()
            });
        let fit2 = Interpolator::<2>::with_parameters(&uvs, &parn, false, 1e-14)
            .ok()
            .and_then(|mut it| {
                if let (Some(a), Some(b)) = (ta, tb) {
                    it.load_ends(mul2(a.0, len), mul2(b.0, len), false).ok()?;
                }
                it.perform().ok()?;
                it.result().cloned()
            });
        if let (Some(r3), Some(r2)) = (fit3, fit2) {
            let k3: Vec<f64> = r3.knots.iter().map(|k| k * len).collect();
            let k2: Vec<f64> = r2.knots.iter().map(|k| k * len).collect();
            let c3 = BSplineCurve::new(
                r3.poles.iter().map(|p| pnt(*p)).collect(),
                k3,
                r3.mults.clone(),
                r3.degree,
                false,
            )
            .map_err(cons("characteristic edge"))?;
            let c2 = BSplineCurve2d::new(
                r2.poles.iter().map(|p| Pnt2d::new(p[0], p[1])).collect(),
                k2,
                r2.mults.clone(),
                r2.degree,
                false,
            )
            .map_err(cons("characteristic pcurve"))?;
            // measured at the midpoints: the 3D fit against the exact point, and the surface
            // along the pcurve against the exact point
            let mut err = 0.0f64;
            for k in 0..n {
                let (uvm, pm) = (uv_all[2 * k + 1], p_all[2 * k + 1]);
                let q3 = from_pnt(&c3.value(mid[k]).map_err(cons("characteristic edge"))?);
                let q2 = c2.value(mid[k]).map_err(cons("characteristic pcurve"))?;
                let qs = f.point(q2.x(), q2.y());
                let e = norm(sub(q3, pm)).max(norm(sub(qs, pm)));
                if std::env::var_os("OCCT_SWEEP_DEBUG_FIT").is_some() && e > tol {
                    eprintln!(
                        "   k {k} gap3 {:.2e} gap2 {:.2e} uv {uvm:?}",
                        norm(sub(q3, pm)),
                        norm(sub(qs, pm))
                    );
                }
                err = err.max(e);
            }
            if std::env::var_os("OCCT_SWEEP_DEBUG").is_some() {
                eprintln!(
                    "fit piece: n {n} err {err:.2e} clamped {}",
                    ta.is_some() && tb.is_some()
                );
            }
            if err <= tol {
                return Ok(Fitted { c3, c2, len, err });
            }
        }
        if n >= 4096 {
            return Err(SweepError::Accuracy(
                "a characteristic curve could not be fitted within 1e-7 of the tool's size".into(),
            ));
        }
        n *= 2;
    }
}

/// Five exact points inside a piece of a characteristic curve.
fn exact_samples(tl: &Tool, fr: &Frame, curves: &[ContactCurve], pc: &Piece) -> Vec<V3> {
    let c = &curves[pc.curve];
    let f = &tl.faces[pc.face];
    let span = c.span();
    (1..=5)
        .map(|k| {
            let s = pc.sa + (pc.sb - pc.sa) * k as f64 / 6.0;
            let uv = c.eval(f, fr, if s > span { s - span } else { s });
            f.point(uv[0], uv[1])
        })
        .collect()
}

/// `n̂ · V̂` below which, at every sample, a face slides within itself ([`crate::contact::inert`])
/// and above which, at some sample, it leads or trails ([`classify`]): the one bound, so no face
/// is neither.
pub(crate) const INERT_COS: f64 = 1e-10;

/// Sign of `n̂ · V` over a face (taken at an interior point where it is clearly non-zero).
fn classify(fg: &FaceGeom, fr: &Frame, face: &Face) -> Result<f64> {
    let cls = FClass2d::new(face, 1e-9).map_err(cons("classifier"))?;
    let (u0, u1, v0, v1) = occt_bnd::brep_bnd_lib::uv_bounds(face).map_err(cons("face bounds"))?;
    let mut best = (0.0f64, 0.0f64);
    for n in [7usize, 17, 41] {
        for i in 0..n {
            for j in 0..n {
                let u = u0 + (u1 - u0) * (i as f64 + 0.5) / n as f64;
                let v = v0 + (v1 - v0) * (j as f64 + 0.5) / n as f64;
                if !matches!(
                    cls.perform(&Pnt2d::new(u, v), true),
                    Ok(occt_topo::State::In)
                ) {
                    continue;
                }
                let g = contact_gn(fg, fr, u, v);
                let vel = norm(fr.velocity(fg.point(u, v)));
                if g.is_finite() && vel > 0.0 && g.abs() / vel > best.0.abs() {
                    best = (g / vel, g.signum());
                }
            }
        }
        if best.0.abs() > INERT_COS {
            return Ok(best.1);
        }
    }
    Err(SweepError::Envelope(
        "a piece of the tool's surface neither leads nor trails the motion".into(),
    ))
}

/// The surface a curve sweeps under the motion from `t0` to `t1` (second parameter = time).
pub(crate) fn wall_surface(
    fr: &Frame,
    c: &BSplineCurve,
    t0: f64,
    t1: f64,
) -> Result<(HSurface, Option<f64>)> {
    let poles = c.poles();
    let w: Vec<f64> = c.weights().to_vec();
    let nu = poles.len();
    match *fr {
        Frame::Linear { d, .. } => {
            let mut pp = Vec::with_capacity(nu * 2);
            let mut ww = Vec::with_capacity(nu * 2);
            for (i, p) in poles.iter().enumerate() {
                let x = from_pnt(p);
                pp.push(pnt(add(x, mul(d, t0))));
                pp.push(pnt(add(x, mul(d, t1))));
                ww.push(w[i]);
                ww.push(w[i]);
            }
            let s = BSplineSurface::new_rational(
                &pp,
                &ww,
                2,
                c.knots(),
                &[t0, t1],
                c.multiplicities(),
                &[2, 2],
                c.degree(),
                1,
                false,
                false,
            )
            .map_err(cons("wall"))?;
            Ok((Rc::new(Surface::BSpline(s)), None))
        }
        Frame::Axial { o, a, k, .. } | Frame::Helical { o, a, k, .. } => {
            // split the turn into quarter turns at most is left to the caller
            let trig: Trig = trig_bspline(t0, t1);
            let nv = trig.cos.len();
            let mut pp = Vec::with_capacity(nu * nv);
            let mut ww = Vec::with_capacity(nu * nv);
            for (i, p) in poles.iter().enumerate() {
                let x = sub(from_pnt(p), o);
                let h = dot(x, a);
                let xp = sub(x, mul(a, h));
                let xq = cross(a, xp);
                for j in 0..nv {
                    let q = add(
                        o,
                        add(
                            add(mul(xp, trig.cos[j]), mul(xq, trig.sin[j])),
                            mul(a, h + k * trig.phi[j]),
                        ),
                    );
                    pp.push(pnt(q));
                    ww.push(w[i]);
                }
            }
            let s = BSplineSurface::new_rational(
                &pp,
                &ww,
                nv,
                c.knots(),
                &trig.knots,
                c.multiplicities(),
                &trig.mults,
                c.degree(),
                9,
                false,
                false,
            )
            .map_err(cons("wall"))?;
            Ok((Rc::new(Surface::BSpline(s)), Some(trig.err)))
        }
    }
}

/// A tool edge (or a piece of one) whose 3D curve is a line or a circle: that curve (the edge's location
/// applied) over the edge's range.
fn exact_edge(e: &Edge) -> Result<Option<(HCurve, f64, f64)>> {
    let (c, a, b) = bt::curve_transformed(e).map_err(cons("edge curve"))?;
    let Some(c) = c else {
        return Ok(None);
    };
    Ok(match &*c {
        Curve::Circle(_) | Curve::Line(_) => Some((c.clone(), a.min(b), a.max(b))),
        _ => None,
    })
}

/// The fitted or exact form of a characteristic piece.
enum Fit {
    Spline(Fitted),
    Exact(crate::exact::ExactPiece),
}

/// The parameters on its face of a characteristic piece at `s` (past the end of a closed curve,
/// continued by its wrap), shifted into the face's domain.
fn piece_uv(tl: &Tool, fr: &Frame, curves: &[ContactCurve], pc: &Piece, s: f64) -> V2 {
    let c = &curves[pc.curve];
    let f = &tl.faces[pc.face];
    let span = c.span();
    let (s2, extra) = if c.closed && s > span {
        (s - span, c.wrap)
    } else {
        (s, [0.0, 0.0])
    };
    add2(add2(c.eval(f, fr, s2.min(span)), extra), pc.shift)
}

/// An edge's 3D curve as a B-spline over its own range.
fn edge_bspline(e: &Edge) -> Result<BSplineCurve> {
    let (c, a, b) = bt::curve_transformed(e).map_err(cons("edge curve"))?;
    let c = c.ok_or_else(|| SweepError::Construction("an edge of the tool has no curve".into()))?;
    if let Curve::BSpline(b0) = &*c {
        if (b0.first_parameter() - a).abs() < 1e-15 && (b0.last_parameter() - b).abs() < 1e-15 {
            return Ok(b0.clone());
        }
    }
    let tc = TrimmedCurve::new(c.clone(), a, b, true, true).map_err(cons("edge curve"))?;
    occt_convert::geom_convert::curve_to_bspline_curve(
        &Curve::Trimmed(tc),
        occt_convert::ParameterisationType::TgtThetaOver2,
    )
    .map_err(cons("edge curve"))
}

/// A curve the motion carries along as a wall: in B-spline form, or exact (a line or a circle)
/// over its range, whose wall may be an elementary surface ([`crate::exact::exact_wall`]).
pub(crate) enum WallCurve {
    Spline(BSplineCurve),
    Exact(HCurve, f64, f64),
}

impl WallCurve {
    /// The curve as a B-spline over its own range.
    pub fn spline(&self) -> Result<BSplineCurve> {
        match self {
            WallCurve::Spline(c) => Ok(c.clone()),
            WallCurve::Exact(c, a, b) => {
                let tc =
                    TrimmedCurve::new(c.clone(), *a, *b, true, true).map_err(cons("wall curve"))?;
                occt_convert::geom_convert::curve_to_bspline_curve(
                    &Curve::Trimmed(tc),
                    occt_convert::ParameterisationType::TgtThetaOver2,
                )
                .map_err(cons("wall curve"))
            }
        }
    }
}

/// The tool's faces split along their characteristic curves into trailing and leading pieces,
/// and the curves the motion carries along as walls (characteristic edges, and sharp edges
/// between a trailing and a leading piece).
pub(crate) struct Split {
    pub trailing: Vec<(Face, usize)>,
    pub leading: Vec<(Face, usize)>,
    pub walls_from: Vec<WallCurve>,
    /// Exact points on each wall's curve.
    pub wall_samples: Vec<Vec<V3>>,
    /// Largest tolerance of the fitted edges.
    pub max_tol: f64,
}

/// Split the tool's faces along their characteristic curves (see [`Split`]). Faces that slide
/// within themselves (made of paths of the motion) are refused, or left out when `allow_inert`
/// (the layered sweep builds them as walls).
pub(crate) fn split_tool(tl: &Tool, fr: &Frame, allow_inert: bool) -> Result<Split> {
    split_tool_over(tl, fr, allow_inert, &[])
}

/// [`split_tool`], face `fi` split by the characteristic curves of `over[fi]` where that is given
/// (a face sliding within itself at an end instant, split by the curves of the twist's rate).
pub(crate) fn split_tool_over(
    tl: &Tool,
    fr: &Frame,
    allow_inert: bool,
    over: &[Option<Frame>],
) -> Result<Split> {
    let scale = tl.scale;
    let frame_of = |fi: usize| -> &Frame { over.get(fi).and_then(|o| o.as_ref()).unwrap_or(fr) };
    let inert: Vec<bool> = (0..tl.faces.len())
        .map(|fi| crate::contact::inert(tl, frame_of(fi), fi))
        .collect();
    // 1. characteristic curves
    let mut curves = Vec::new();
    for (fi, &inert_face) in inert.iter().enumerate() {
        if inert_face && allow_inert {
            continue;
        }
        if inert_face {
            return Err(SweepError::Envelope(
                "a face of the tool slides within itself under the motion; such faces are not swept yet".into(),
            ));
        }
        let ff = frame_of(fi);
        let roots = boundary_roots(tl, ff, fi);
        let own = over.get(fi).copied().flatten();
        curves.extend(trace_face(tl, ff, fi, &roots).into_iter().map(|mut c| {
            c.own = own;
            c
        }));
    }
    crate::timing::mark("envelope: characteristic curves traced");
    let pcs: Vec<Piece> = pieces(tl, fr, &curves)?
        .into_iter()
        .filter(|pc| !on_an_edge(tl, fr, &curves, pc))
        .collect();
    let mut verts = Verts {
        on_edge: vec![Vec::new(); tl.edges.len()],
        on_degenerate: vec![Vec::new(); tl.edges.len()],
        tol: 1e-7 * scale,
    };

    // 2. characteristic edges
    let bld = Builder;
    let mut contact_edges: Vec<Vec<Edge>> = vec![Vec::new(); tl.faces.len()];
    let mut walls_from: Vec<WallCurve> = Vec::new();
    // exact points on each wall's curve, for the occlusion test (the fit is 1e-7 off the
    // surface, and a line through a point that far inside crosses it twice, ~1e-3 away)
    let mut wall_samples: Vec<Vec<V3>> = Vec::new();
    let mut max_tol = 1e-7 * scale;
    let mut inner: Vec<(V3, Vertex)> = Vec::new();
    for pc in &pcs {
        let whole_closed = curves[pc.curve].closed && pc.ends[0].is_none() && pc.ends[1].is_none();
        let samples = exact_samples(tl, fr, &curves, pc);
        let exact =
            if curves[pc.curve].own.is_none() && over.get(pc.face).is_none_or(|o| o.is_none()) {
                let at = |s: f64| piece_uv(tl, fr, &curves, pc, s);
                crate::exact::exact_piece(
                    &tl.faces[pc.face],
                    fr,
                    &at,
                    pc.sa,
                    pc.sb,
                    whole_closed,
                    &samples,
                    scale,
                )
            } else {
                None
            };
        let fit = match exact {
            Some(x) => Fit::Exact(x),
            None => Fit::Spline(fit_piece(tl, fr, &curves, pc)?),
        };
        // an end inside the face (a saddle of the contact function, where curves cross) is one
        // vertex for every curve through it
        let mut inner_vertex = |p: V3| -> Vertex {
            if let Some((_, v)) = inner.iter().find(|(q, _)| norm(sub(*q, p)) < 1e-7 * scale) {
                return v.clone();
            }
            let v: Vertex = MakeVertex::new(&pnt(p));
            inner.push((p, v.clone()));
            v
        };
        let (c3, c2, ra, rb, err): (HCurve, HCurve2d, f64, f64, f64) = match &fit {
            Fit::Spline(f) => (
                Rc::new(Curve::BSpline(f.c3.clone())),
                Rc::new(Curve2d::BSpline(f.c2.clone())),
                0.0,
                f.len,
                f.err,
            ),
            Fit::Exact(x) => (
                x.c3.clone(),
                Rc::new(Curve2d::BSpline(x.c2.clone())),
                x.a,
                x.b,
                x.err,
            ),
        };
        let v0 = match pc.ends[0] {
            Some((e, t, p)) => verts.get(tl, e, t, p),
            None => inner_vertex(from_pnt(&c3.value(ra).map_err(cons("vertex"))?)),
        };
        let v1 = match pc.ends[1] {
            Some((e, t, p)) => verts.get(tl, e, t, p),
            None if whole_closed => v0.clone(),
            None => inner_vertex(from_pnt(&c3.value(rb).map_err(cons("vertex"))?)),
        };
        if std::env::var_os("OCCT_SWEEP_DEBUG").is_some() {
            eprintln!(
                "char edge: face {} curve {} s {}..{} ends {:?} range {ra}..{rb} exact {} v0 {:?} v1 {:?}",
                pc.face,
                pc.curve,
                pc.sa,
                pc.sb,
                pc.ends.map(|e| e.map(|x| x.0)),
                matches!(fit, Fit::Exact(_)),
                bt::pnt(&v0),
                bt::pnt(&v1)
            );
        }
        let me = MakeEdge::curve_vertices_params(&c3, &v0, &v1, ra, rb)
            .map_err(cons("characteristic edge"))?;
        let e = me.edge().map_err(cons("characteristic edge"))?.clone();
        let tol = (2.0 * err).max(1e-7 * scale);
        max_tol = max_tol.max(tol);
        bld.update_edge_pcurve_face(&e, Some(c2), &tl.faces[pc.face].face, tol)
            .map_err(cons("characteristic pcurve"))?;
        bld.update_edge_tol(&e, tol)
            .map_err(cons("characteristic edge"))?;
        bld.range_face(&e, &tl.faces[pc.face].face, ra, rb)
            .map_err(cons("characteristic pcurve"))?;
        contact_edges[pc.face].push(e);
        walls_from.push(match fit {
            Fit::Spline(f) => WallCurve::Spline(f.c3),
            Fit::Exact(x) => WallCurve::Exact(x.c3, x.a, x.b),
        });
        wall_samples.push(samples);
    }

    crate::timing::mark("envelope: characteristic edges");
    // 3. the tool's edges, split where characteristic curves end on them
    let mut sub_edges: Vec<Vec<Edge>> = Vec::with_capacity(tl.edges.len());
    for (ei, eg) in tl.edges.iter().enumerate() {
        if eg.degenerate {
            let (a, b) = (eg.t0.min(eg.t1), eg.t0.max(eg.t1));
            let mut ts: Vec<f64> = verts.on_degenerate[ei]
                .iter()
                .copied()
                .filter(|t| *t > a + 1e-9 * (b - a) && *t < b - 1e-9 * (b - a))
                .collect();
            if ts.is_empty() {
                sub_edges.push(vec![eg.edge.clone()]);
                continue;
            }
            ts.sort_by(f64::total_cmp);
            let mut fwd = eg.edge.clone();
            fwd.set_orientation(Orientation::Forward);
            let v = occt_topo::top_exp::first_vertex(&fwd, false);
            let mut bounds = vec![a];
            bounds.extend(ts);
            bounds.push(b);
            let mut subs = Vec::new();
            for w in bounds.windows(2) {
                subs.push(
                    AlgoTools::make_split_edge(&fwd, Some(&v), w[0], Some(&v), w[1])
                        .map_err(cons("split edge"))?,
                );
            }
            sub_edges.push(subs);
            continue;
        }
        let list = &verts.on_edge[ei];
        let mut cut: Vec<(f64, Vertex)> = list
            .iter()
            .filter(|(t, _, _)| {
                *t > eg.t0 + 1e-12 * (eg.t1 - eg.t0).abs()
                    && *t < eg.t1 - 1e-12 * (eg.t1 - eg.t0).abs()
            })
            .map(|(t, v, _)| (*t, v.clone()))
            .collect();
        // a vertex that is one of the edge's own ends is no cut
        let own = edge_vertices(&eg.edge);
        cut.retain(|(_, v)| !own.iter().any(|o| o.as_shape().is_same(v.as_shape())));
        if cut.is_empty() {
            sub_edges.push(vec![eg.edge.clone()]);
            continue;
        }
        cut.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut fwd = eg.edge.clone();
        fwd.set_orientation(Orientation::Forward);
        let first = Some(occt_topo::top_exp::first_vertex(&fwd, false));
        let last = Some(occt_topo::top_exp::last_vertex(&fwd, false));
        let (a, b) = bt::range(&fwd);
        let mut pts: Vec<(f64, Option<Vertex>)> = vec![(a, first)];
        pts.extend(cut.into_iter().map(|(t, v)| (t, Some(v))));
        pts.push((b, last));
        let mut subs = Vec::new();
        for w in pts.windows(2) {
            let se =
                AlgoTools::make_split_edge(&fwd, w[0].1.as_ref(), w[0].0, w[1].1.as_ref(), w[1].0)
                    .map_err(cons("split edge"))?;
            subs.push(se);
        }
        sub_edges.push(subs);
    }

    // 4. the tool's faces, split along the characteristic edges and sorted into trailing and
    //    leading pieces
    let mut emap = IndexedMapOfShape::new();
    for eg in &tl.edges {
        emap.add(eg.edge.as_shape());
    }
    let mut trailing: Vec<(Face, usize)> = Vec::new();
    let mut leading: Vec<(Face, usize)> = Vec::new();
    // sub-edge → (trails, leads) counts of the pieces it bounds
    let mut sides = IndexedMapOfShape::new();
    let mut side_class: Vec<(u32, u32)> = Vec::new();
    for (fi, fg) in tl.faces.iter().enumerate() {
        if inert[fi] {
            continue;
        }
        let face = &fg.face;
        let ff = Face::from_shape_unchecked(face.as_shape().oriented(Orientation::Forward));
        let mut shapes: Vec<Shape> = Vec::new();
        let mut changed = !contact_edges[fi].is_empty();
        let mut ex = Explorer::find(ff.as_shape(), ShapeEnum::Edge);
        while ex.more() {
            let e = Edge::from_shape_unchecked(ex.current().clone());
            let k = emap.find_index(e.as_shape());
            let subs = &sub_edges[k - 1];
            if subs.len() > 1 {
                changed = true;
            }
            for s in subs {
                shapes.push(s.as_shape().oriented(e.as_shape().orientation()));
            }
            ex.next();
        }
        for e in &contact_edges[fi] {
            shapes.push(e.as_shape().oriented(Orientation::Forward));
            shapes.push(e.as_shape().oriented(Orientation::Reversed));
        }
        let parts: Vec<Face> = if changed {
            let mut bf = BuilderFace::new();
            bf.set_face(&ff);
            bf.set_shapes(shapes);
            bf.perform();
            if bf.has_errors() {
                return Err(SweepError::Construction(
                    "a face of the tool could not be split along its characteristic curves".into(),
                ));
            }
            bf.areas()
                .iter()
                .map(|s| Face::from_shape_unchecked(s.clone()))
                .collect()
        } else {
            vec![ff.clone()]
        };
        if parts.is_empty() {
            return Err(SweepError::Construction(
                "splitting a face of the tool left nothing".into(),
            ));
        }
        for p in parts {
            let p =
                Face::from_shape_unchecked(p.as_shape().oriented(face.as_shape().orientation()));
            let g = classify(fg, frame_of(fi), &p)?;
            let mut ex = Explorer::find(p.as_shape(), ShapeEnum::Edge);
            while ex.more() {
                let k = sides.find_index(ex.current());
                let k = if k == 0 {
                    sides.add(ex.current());
                    side_class.push((0, 0));
                    side_class.len() - 1
                } else {
                    k - 1
                };
                if g < 0.0 {
                    side_class[k].0 += 1;
                } else {
                    side_class[k].1 += 1;
                }
                ex.next();
            }
            if g < 0.0 {
                trailing.push((p, fi));
            } else {
                leading.push((p, fi));
            }
        }
    }

    crate::timing::mark("envelope: faces split");
    // 5. walls: characteristic edges, and sharp edges between a trailing and a leading piece
    for (ei, subs) in sub_edges.iter().enumerate() {
        if tl.edges[ei].degenerate {
            continue;
        }
        for s in subs {
            let k = sides.find_index(s.as_shape());
            if k == 0 {
                continue;
            }
            let (tr, ld) = side_class[k - 1];
            if tr == 1 && ld == 1 {
                if let Some(w) = exact_edge(s)? {
                    let (c, a, b) = (&w.0, w.1, w.2);
                    let mut pts = Vec::new();
                    for k in 1..=5 {
                        pts.push(from_pnt(
                            &c.value(a + (b - a) * k as f64 / 6.0)
                                .map_err(cons("wall curve"))?,
                        ));
                    }
                    walls_from.push(WallCurve::Exact(w.0, a, b));
                    wall_samples.push(pts);
                    continue;
                }
                let c = edge_bspline(s)?;
                let (a, b) = (c.first_parameter(), c.last_parameter());
                let mut pts = Vec::new();
                for k in 1..=5 {
                    pts.push(from_pnt(
                        &c.value(a + (b - a) * k as f64 / 6.0)
                            .map_err(cons("wall curve"))?,
                    ));
                }
                walls_from.push(WallCurve::Spline(c));
                wall_samples.push(pts);
            }
        }
    }
    Ok(Split {
        trailing,
        leading,
        walls_from,
        wall_samples,
        max_tol,
    })
}

/// The solid `tool` fills under `motion` from `t0` to `t1`, by its envelope.
pub(crate) fn envelope_solid(
    tl: &Tool,
    motion: &Motion,
    fr: &Frame,
    t0: f64,
    t1: f64,
    expect_extra: f64,
    tool_volume: f64,
) -> Result<Shape> {
    let _ = motion;
    let scale = tl.scale;
    let Split {
        trailing,
        leading,
        walls_from,
        wall_samples,
        max_tol,
    } = split_tool(tl, fr, true)?;

    // faces sliding within themselves: their swept regions in their own planes
    let flat = crate::inert::swept_inert_faces(tl, fr, t0, t1)?;
    crate::timing::mark("envelope: inert faces");
    // 5b. a slide whose paths meet the tool more than once: some piece is hidden behind
    //     another part of the tool, and its sweep is not on the boundary (the certificate below
    //     would refuse it too; this says why, before the work of building it)
    if let Frame::Linear { d, .. } = *fr {
        let mut rays = crate::occlusion::Rays::new(tl, d)?;
        for (pieces, sign, what) in [
            (&trailing, -1.0, "a face that trails the slide"),
            (&leading, 1.0, "a face that leads the slide"),
        ] {
            for (f, fi) in pieces {
                let mut flags = Vec::new();
                for uv in crate::occlusion::interior_points(f, 5)? {
                    flags.push(rays.covered(tl.faces[*fi].point(uv[0], uv[1]), sign)?);
                }
                crate::occlusion::refuse_hidden(&flags, what)?;
            }
        }
        for pts in &wall_samples {
            let mut flags = Vec::new();
            for p in pts {
                flags.push(rays.covered(*p, 1.0)? || rays.covered(*p, -1.0)?);
            }
            crate::occlusion::refuse_hidden(&flags, "a curve the slide carries")?;
        }
    }
    // pieces of one face on one side split only by its seam, as one face (after the test
    // above, which reads the pieces in the tool face's own parameters)
    let trailing = crate::exact::merge_across_seams(trailing, &tl.faces)?;
    let leading = crate::exact::merge_across_seams(leading, &tl.faces)?;
    let mut faces: Vec<Shape> = Vec::new();
    let loc0 = Location::new(&motion_trsf(fr, t0));
    let loc1 = Location::new(&motion_trsf(fr, t1));
    for (f, _) in &trailing {
        faces.push(f.as_shape().moved(&loc0));
    }
    for (f, _) in &leading {
        faces.push(f.as_shape().moved(&loc1));
    }
    faces.extend(flat);
    // turns and screws: walls in quarter turns, as the steady solids
    let cuts: Vec<f64> = match fr {
        Frame::Linear { .. } => vec![t0, t1],
        Frame::Axial { .. } | Frame::Helical { .. } => {
            let n = (((t1 - t0) / std::f64::consts::FRAC_PI_2).ceil() as usize).max(1);
            (0..=n)
                .map(|i| {
                    if i == n {
                        t1
                    } else {
                        t0 + (t1 - t0) * i as f64 / n as f64
                    }
                })
                .collect()
        }
    };
    for wc in &crate::exact::merge_circles(walls_from, scale) {
        if let WallCurve::Exact(c3, a, b) = wc {
            if let Some(f) = crate::exact::exact_wall(fr, c3, *a, *b, t0, t1)? {
                faces.push(f);
                continue;
            }
        }
        let c = &wc.spline()?;
        for w in cuts.windows(2) {
            let (s, err) = wall_surface(fr, c, w[0], w[1])?;
            if err.is_some_and(|e| e > 1e-13) {
                return Err(SweepError::Accuracy(
                    "the motion's rotation could not be represented exactly enough".into(),
                ));
            }
            let (u0, u1) = (c.first_parameter(), c.last_parameter());
            let mf = MakeFace::surface_bounds(&s, u0, u1, w[0], w[1], 1e-9)
                .map_err(cons("wall face"))?;
            faces.push(
                mf.face_result()
                    .map_err(cons("wall face"))?
                    .as_shape()
                    .clone(),
            );
        }
    }

    crate::timing::mark("envelope: walls");
    // 6. sew, close, certify
    let solid = sew_solid(&faces, max_tol, scale)?;
    crate::timing::mark("envelope: sewn");
    let expect = tool_volume + expect_extra;
    if let Some(v) = crate::envelope::volume_far_off(&solid, expect) {
        return Err(SweepError::Envelope(format!(
            "the envelope does not bound the swept volume (it has about {v:.6}, the motion sweeps {expect:.9}): some path of the motion meets the tool twice, or the envelope folds through itself"
        )));
    }
    let v = crate::volume::volume(&solid, fr, 1e-9)?;
    crate::timing::mark("envelope: volume certified");
    if std::env::var_os("OCCT_SWEEP_DEBUG").is_some() {
        eprintln!(
            "envelope: volume {v} expected {expect} ({:.2e})",
            (v - expect).abs() / expect.abs()
        );
    }
    if v.is_nan() || (v - expect).abs() > 1e-6 * expect.abs() {
        return Err(SweepError::Envelope(format!(
            "the envelope does not bound the swept volume (it has {v:.9}, the motion sweeps {expect:.9}): some path of the motion meets the tool twice, or the envelope folds through itself"
        )));
    }
    Ok(solid)
}

/// Sew faces into one closed shell and make the solid, its normals outward.
pub(crate) fn sew_solid(faces: &[Shape], max_tol: f64, scale: f64) -> Result<Shape> {
    let mut sewing =
        occt_sewing::Sewing::new((10.0 * max_tol).max(1e-6 * scale), true, true, true, false);
    for f in faces {
        sewing.add(f).map_err(cons("sewing"))?;
    }
    sewing.perform().map_err(cons("sewing"))?;
    let sewn = sewing.sewed_shape().clone();
    let mut shells = Vec::new();
    let mut ex = Explorer::find(&sewn, ShapeEnum::Shell);
    while ex.more() {
        shells.push(Shell::from_shape_unchecked(ex.current().clone()));
        ex.next();
    }
    if std::env::var_os("OCCT_SWEEP_DEBUG").is_some() {
        eprintln!(
            "sew: {} faces, {} shells, closed {:?}",
            faces.len(),
            shells.len(),
            shells
                .iter()
                .map(|s| bt::is_closed(s.as_shape()))
                .collect::<Vec<_>>()
        );
    }
    if std::env::var_os("OCCT_SWEEP_DEBUG").is_some() {
        // free edges: on one face only
        let mut map = IndexedMapOfShape::new();
        let mut count: Vec<u32> = Vec::new();
        let mut fx = Explorer::find(&sewn, ShapeEnum::Face);
        while fx.more() {
            let mut ex = Explorer::find(fx.current(), ShapeEnum::Edge);
            while ex.more() {
                let k = map.find_index(ex.current());
                if k == 0 {
                    map.add(ex.current());
                    count.push(1);
                } else {
                    count[k - 1] += 1;
                }
                ex.next();
            }
            fx.next();
        }
        for (i, c) in count.iter().enumerate() {
            if *c == 1 {
                let e = Edge::from_shape_unchecked(map.find_key(i + 1).clone());
                if bt::degenerated(&e) {
                    continue;
                }
                let (va, vb) = (
                    occt_topo::top_exp::first_vertex(&e, false),
                    occt_topo::top_exp::last_vertex(&e, false),
                );
                eprintln!("  free edge {:?} -> {:?}", bt::pnt(&va), bt::pnt(&vb));
            }
        }
    }
    if shells.len() != 1 || !bt::is_closed(shells[0].as_shape()) {
        return Err(SweepError::Envelope(
            "the envelope did not close into one shell (it may fold through itself)".into(),
        ));
    }
    let ms = occt_brepbuilder::MakeSolid::from_shells(&shells).map_err(cons("solid"))?;
    let solid = crate::profile::outward(ms.solid().clone().into_shape());
    Ok(solid)
}

pub(crate) fn motion_trsf(fr: &Frame, t: f64) -> occt_gp::Trsf {
    let mut tr = occt_gp::Trsf::new();
    match *fr {
        Frame::Linear { d, .. } => tr.set_translation(&vec(mul(d, t))),
        Frame::Axial { o, a, k, .. } | Frame::Helical { o, a, k, .. } => {
            let axis = occt_gp::Ax1::new(
                pnt(o),
                occt_gp::Dir::new(a[0], a[1], a[2]).unwrap_or(occt_gp::Dir::DZ),
            );
            let mut rot = occt_gp::Trsf::new();
            rot.set_rotation(&axis, t);
            tr.set_translation(&vec(mul(a, k * t)));
            tr = tr.multiplied(&rot);
        }
    }
    tr
}

/// The solid's volume, when a coarse integral (Gauss–Kronrod to 1e-4, a few milliseconds where the
/// certifying one to 1e-9 takes hundreds) already puts it ten times its error estimate (the
/// Kronrod estimate, itself far above the error it bounds), and at least 1e-3, away from
/// `expect`: a certificate that would certainly fail, refused without the fine integral.
/// Otherwise `None`, and the fine integral decides; so the screen can only refuse a route early,
/// never pass a solid.
pub(crate) fn volume_far_off(solid: &Shape, expect: f64) -> Option<f64> {
    let (p, rel) =
        occt_gprop::volume_properties_gk(solid, 1e-4, false, false, false, false, false).ok()?;
    let v = p.mass();
    let off = (v - expect).abs();
    (v.is_finite()
        && rel.is_finite()
        && off > 1e-3 * expect.abs()
        && off > 10.0 * rel * v.abs().max(expect.abs()))
    .then_some(v)
}

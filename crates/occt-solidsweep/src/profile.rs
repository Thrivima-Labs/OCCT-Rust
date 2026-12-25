//! From the shadow to B-rep: each boundary arc fitted by a B-spline to a measured bound, the
//! loops made into a planar face in orbit coordinates, and that face swept along the motion's
//! orbits into an exact prism, revolution or helicoid.
//!
//! Exactness: a slide sweeps the profile into surfaces of linear extrusion and a turn into surfaces
//! of revolution, both exact over the fitted profile. A screw has no rational form, so the
//! rotation is represented by a degree-9 B-spline interpolant of `(cos φ, sin φ)` on spans of at
//! most 10°, whose error is measured after the fit (about 1e-15 per unit radius); the rise `kφ`
//! is exact (a B-spline reproduces linear functions from its Greville abscissae). The profile
//! itself is fitted by interpolating cubic B-splines through points evaluated to machine precision
//! on the exact boundary curves, refined until the distance from every exact midpoint to the fitted
//! curve is under `FIT_TOL × scale`.

use crate::error::{cons, Result, SweepError};
use crate::motion::Frame;
use crate::shadow::{Arc, Cand, Shadow};
use crate::v3::*;
use occt_approx::interpolate::Interpolator;
use occt_brepbuilder::{MakeEdge, MakeFace, MakeVertex, MakeWire};
use occt_geom::{BSplineCurve, BSplineSurface, Curve, GeomCurve, HCurve, HSurface, Plane, Surface};
use occt_gp::{Ax3, Dir};
use occt_topo::{Edge, Face, Shape, Shell, Vertex};
use std::sync::Arc as Rc;

/// Bound on the distance between a fitted profile arc and the exact shadow boundary, relative to
/// the tool's size.
pub const FIT_TOL: f64 = 1e-9;

/// A fitted planar B-spline (non-rational) in orbit coordinates.
#[derive(Clone, Debug)]
pub(crate) struct Fit2 {
    pub poles: Vec<V2>,
    pub knots: Vec<f64>,
    pub mults: Vec<i32>,
    pub degree: i32,
    /// Rational weights, for a tool edge's exact projection (a slide's).
    pub weights: Option<Vec<f64>>,
}

/// The profile: loops of fitted pieces, `D` on their left. Vertices are shared exactly.
pub(crate) struct Profile {
    pub loops: Vec<Vec<Fit2>>,
}

fn curve2(f: &Fit2) -> Option<BSplineCurve> {
    let pts: Vec<occt_gp::Pnt> = f
        .poles
        .iter()
        .map(|p| occt_gp::Pnt::new(p[0], p[1], 0.0))
        .collect();
    match &f.weights {
        Some(w) => BSplineCurve::new_rational(
            pts,
            w.clone(),
            f.knots.clone(),
            f.mults.clone(),
            f.degree,
            false,
            true,
        )
        .ok(),
        None => BSplineCurve::new(pts, f.knots.clone(), f.mults.clone(), f.degree, false).ok(),
    }
}

/// A tool edge's arc projected exactly. A slide projects linearly, so the B-spline form of the
/// edge's curve (exact for lines, conics and B-splines) projects pole by pole, weights unchanged,
/// onto the exact shadow arc: no fit, however thin the arc (a circle seen almost edge-on). The
/// ends are put on the profile's shared vertices when they are within the fit's bound of them.
fn exact_edge_arc(sh: &Shadow, edge: usize, s0: f64, s1: f64, p0: V2, p1: V2) -> Option<Fit2> {
    let Frame::Linear { e1, e2, .. } = sh.fr else {
        return None;
    };
    let eg = &sh.tool.edges[edge];
    let (Some(c), loc, _, _) = occt_topo::brep::tool::curve(&eg.edge) else {
        return None;
    };
    let (a, b) = (s0.min(s1), s0.max(s1));
    let tc = occt_geom::TrimmedCurve::new(c, a, b, true, false).ok()?;
    let bs = occt_convert::geom_convert::curve_to_bspline_curve(
        &Curve::Trimmed(tc),
        occt_convert::ParameterisationType::TgtThetaOver2,
    )
    .ok()?;
    let tr = loc.transformation();
    let mut poles: Vec<V2> = bs
        .poles()
        .iter()
        .map(|p| {
            let mut p = *p;
            if !loc.is_identity() {
                p.transform(tr);
            }
            let x = from_pnt(&p);
            [dot(x, e1), dot(x, e2)]
        })
        .collect();
    let mut weights = bs.weights_opt().map(|w| w.to_vec());
    let mut knots = bs.knots().to_vec();
    let mut mults = bs.multiplicities().to_vec();
    if s0 > s1 {
        poles.reverse();
        if let Some(w) = weights.as_mut() {
            w.reverse();
        }
        let (k0, k1) = (knots[0], *knots.last()?);
        knots = knots.iter().rev().map(|k| k0 + k1 - k).collect();
        mults.reverse();
    }
    let tol = FIT_TOL * sh.tool.scale;
    let n = poles.len();
    // ends on vertices merged from features closer than the vertex tolerance move by as much
    let snap = crate::shadow::VERTEX_TOL * sh.tool.scale;
    if dist2(poles[0], p0) > snap || dist2(poles[n - 1], p1) > snap {
        return None;
    }
    poles[0] = p0;
    poles[n - 1] = p1;
    let f = Fit2 {
        poles,
        knots,
        mults,
        degree: bs.degree(),
        weights,
    };
    // the projection agrees with the shadow's own evaluation of the edge, and is regular (a
    // circle seen exactly edge-on projects onto a segment run with zero speed at its ends)
    let c2 = curve2(&f)?;
    let (k0, k1) = (f.knots[0], *f.knots.last()?);
    let chord = dist2(p0, p1).max(tol);
    for i in 0..=16 {
        let u = k0 + (k1 - k0) * i as f64 / 16.0;
        let (_, d) = bspline_eval(&c2, u);
        let speed = norm2(d) * (k1 - k0);
        if speed.is_nan() || speed <= 1e-6 * chord {
            return None;
        }
    }
    for i in 1..8 {
        let u = k0 + (k1 - k0) * i as f64 / 8.0;
        let (q, _) = bspline_eval(&c2, u);
        // the nearest point of the exact arc: best of 64 samples, then golden section
        let d = |t: f64| dist2(q, sh.eval_edge(edge, t));
        let tt = |j: usize| s0 + (s1 - s0) * j as f64 / 64.0;
        let jb = (0..=64).min_by(|&a, &b| d(tt(a)).total_cmp(&d(tt(b))))?;
        let (mut a, mut b) = (tt(jb.saturating_sub(1)), tt((jb + 1).min(64)));
        let g = 0.5 * (5f64.sqrt() - 1.0);
        for _ in 0..90 {
            let (c, e) = (b - g * (b - a), a + g * (b - a));
            if d(c) < d(e) {
                b = e;
            } else {
                a = c;
            }
        }
        let best = d(0.5 * (a + b));
        if best.is_nan() || best > 10.0 * tol {
            return None;
        }
    }
    Some(f)
}

fn bspline_eval(c: &BSplineCurve, u: f64) -> (V2, V2) {
    match c.d1(u) {
        Ok(d) => ([d.p.x(), d.p.y()], [d.d1.x(), d.d1.y()]),
        Err(_) => ([f64::NAN; 2], [f64::NAN; 2]),
    }
}

/// Fit one arc of the shadow; splits it where one cubic cannot meet the bound (cusps).
#[allow(clippy::too_many_arguments)]
fn fit_arc(
    sh: &Shadow,
    cand: usize,
    s0: f64,
    s1: f64,
    p0: V2,
    p1: V2,
    depth: usize,
    out: &mut Vec<Fit2>,
) -> Result<()> {
    let tol = FIT_TOL * sh.tool.scale;
    if let Cand::Line { .. } = sh.cands[cand] {
        out.push(Fit2 {
            poles: vec![p0, p1],
            knots: vec![0.0, 1.0],
            mults: vec![2, 2],
            degree: 1,
            weights: None,
        });
        return Ok(());
    }
    if let Cand::Edge { edge, .. } = sh.cands[cand] {
        if let Some(f) = exact_edge_arc(sh, edge, s0, s1, p0, p1) {
            out.push(f);
            return Ok(());
        }
    }
    let mut n = 24usize;
    loop {
        let ss: Vec<f64> = (0..=n)
            .map(|k| s0 + (s1 - s0) * k as f64 / n as f64)
            .collect();
        let mut pts: Vec<[f64; 2]> = ss.iter().map(|&s| sh.eval(cand, s)).collect();
        pts[0] = p0;
        pts[n] = p1;
        // chord-length parameters
        let mut par = vec![0.0; n + 1];
        for k in 1..=n {
            par[k] = par[k - 1] + dist2(pts[k], pts[k - 1]).max(1e-300);
        }
        let total = par[n];
        for p in par.iter_mut() {
            *p /= total;
        }
        let fit = (|| {
            let mut it =
                Interpolator::<2>::with_parameters(&pts, &par, false, 1e-14 * sh.tool.scale)
                    .ok()?;
            it.perform().ok()?;
            let r = it.result()?.clone();
            Some(Fit2 {
                poles: r.poles.clone(),
                knots: r.knots.clone(),
                mults: r.mults.clone(),
                degree: r.degree,
                weights: None,
            })
        })();
        let mut err = f64::INFINITY;
        if let Some(c) = fit.as_ref().and_then(curve2) {
            let fit = &c;
            err = 0.0;
            for k in 0..n {
                let pm = sh.eval(cand, 0.5 * (ss[k] + ss[k + 1]));
                // project onto the fitted curve from the middle parameter
                let mut u = 0.5 * (par[k] + par[k + 1]);
                for _ in 0..8 {
                    let (q, dq) = bspline_eval(fit, u);
                    let d = sub2(q, pm);
                    let den = dot2(dq, dq);
                    if den <= 0.0 {
                        break;
                    }
                    u = (u - dot2(d, dq) / den).clamp(par[k], par[k + 1]);
                }
                let (q, _) = bspline_eval(fit, u);
                err = err.max(dist2(q, pm));
                if err > tol {
                    break;
                }
            }
        }
        if err <= tol {
            out.push(fit.unwrap());
            return Ok(());
        }
        if n >= 1536 {
            if depth >= 12 {
                if std::env::var_os("OCCT_SWEEP_DEBUG").is_some() {
                    eprintln!(
                        "fit failed: {:?} s {s0}..{s1} p0 {p0:?} eval {:?} p1 {p1:?} eval {:?} err {err:e}",
                        sh.cands[cand],
                        sh.eval(cand, s0),
                        sh.eval(cand, s1)
                    );
                }
                return Err(SweepError::Accuracy(format!(
                    "a boundary curve of the tool's shadow could not be fitted within {tol:.1e} (left {err:.1e})"
                )));
            }
            let sm = 0.5 * (s0 + s1);
            let pm = sh.eval(cand, sm);
            fit_arc(sh, cand, s0, sm, p0, pm, depth + 1, out)?;
            return fit_arc(sh, cand, sm, s1, pm, p1, depth + 1, out);
        }
        n *= 2;
    }
}

pub(crate) fn fit_profile(sh: &Shadow) -> Result<Profile> {
    if std::env::var_os("OCCT_SWEEP_DEBUG").is_some() {
        for (i, lp) in sh.loops.iter().enumerate() {
            for a in lp {
                eprintln!(
                    "  loop {i}: {:?} s {}..{} from {:?} to {:?}",
                    sh.cands[a.cand], a.s0, a.s1, sh.verts[a.v0], sh.verts[a.v1]
                );
            }
        }
    }
    let mut loops = Vec::new();
    for lp in &sh.loops {
        let mut pieces = Vec::new();
        for a in lp {
            let Arc {
                cand,
                s0,
                s1,
                v0,
                v1,
            } = *a;
            if lp.len() == 1 || v0 == v1 {
                // a closed curve is made of two edges, so that no face of the sweep closes on itself
                let sm = 0.5 * (s0 + s1);
                let pm = sh.eval(cand, sm);
                fit_arc(sh, cand, s0, sm, sh.verts[v0], pm, 0, &mut pieces)?;
                fit_arc(sh, cand, sm, s1, pm, sh.verts[v1], 0, &mut pieces)?;
            } else {
                fit_arc(sh, cand, s0, s1, sh.verts[v0], sh.verts[v1], 0, &mut pieces)?;
            }
        }
        drop_slivers(&mut pieces);
        loops.push(pieces);
    }
    Ok(Profile { loops })
}

/// Below this length (ten times OCCT's `Precision::Confusion`) a curve cannot be an edge of its
/// own: its two vertices would be one.
const SLIVER: f64 = 1e-6;

/// Takes out of a loop the pieces too short to be edges (crossings of curves lying on one
/// another leave such slivers between arrangement vertices), joining their neighbours across
/// them: the next piece starts where the sliver did, or, for the loop's last piece, the one before
/// ends where it did. Each piece's control polygon bounds its length, so only pieces certainly
/// shorter than [`SLIVER`] go, and the loop moves by less than that.
fn drop_slivers(pieces: &mut Vec<Fit2>) {
    let poly = |f: &Fit2| f.poles.windows(2).map(|w| dist2(w[0], w[1])).sum::<f64>();
    let mut i = 0;
    while pieces.len() > 2 && i < pieces.len() {
        if poly(&pieces[i]) >= SLIVER {
            i += 1;
            continue;
        }
        let gone = pieces.remove(i);
        if i < pieces.len() {
            pieces[i].poles[0] = gone.poles[0];
        } else {
            let last = pieces.last_mut().unwrap();
            *last.poles.last_mut().unwrap() = *gone.poles.last().unwrap();
        }
    }
}

impl Profile {
    /// ∫ x dA over the profile (the first moment about the second coordinate axis).
    pub fn moment(&self) -> f64 {
        // ∮ x²/2 dy
        self.integrate(|p, d| 0.5 * p[0] * p[0] * d[1])
    }

    /// Signed area of the profile (Green's theorem on the fitted curves).
    pub fn area(&self) -> f64 {
        self.integrate(|p, d| 0.5 * (p[0] * d[1] - p[1] * d[0]))
    }

    /// `∮ h(p, p')` over the profile's curves, by Gauss–Legendre on every knot span: exact for
    /// the polynomial integrands of `area` and `moment` on cubic curves (degree ≤ 8 in the
    /// parameter, eight points integrate degree 15 exactly).
    fn integrate(&self, h: impl Fn(V2, V2) -> f64) -> f64 {
        let mut total = 0.0;
        for lp in &self.loops {
            for f in lp {
                let Some(c) = curve2(f) else { continue };
                for w in f.knots.windows(2) {
                    let (mid, half) = (0.5 * (w[0] + w[1]), 0.5 * (w[1] - w[0]));
                    for (x, wt) in GAUSS8 {
                        let (p, d) = bspline_eval(&c, mid + half * x);
                        total += wt * half * h(p, d);
                    }
                }
            }
        }
        total
    }
}

/// Eight-point Gauss–Legendre nodes and weights on [−1, 1].
const GAUSS8: [(f64, f64); 8] = [
    (-0.960_289_856_497_536_2, 0.101_228_536_290_376_26),
    (-0.796_666_477_413_626_7, 0.222_381_034_453_374_47),
    (-0.525_532_409_916_329, 0.313_706_645_877_887_3),
    (-0.183_434_642_495_649_8, 0.362_683_783_378_362),
    (0.183_434_642_495_649_8, 0.362_683_783_378_362),
    (0.525_532_409_916_329, 0.313_706_645_877_887_3),
    (0.796_666_477_413_626_7, 0.222_381_034_453_374_47),
    (0.960_289_856_497_536_2, 0.101_228_536_290_376_26),
];

fn lift_curve(fr: &Frame, f: &Fit2, s: f64) -> Result<HCurve> {
    let poles: Vec<occt_gp::Pnt> = f.poles.iter().map(|q| pnt(fr.lift(*q, s))).collect();
    // a slide lifts linearly (plus a translation), so the weights carry over
    let c = match (&f.weights, fr) {
        (Some(w), Frame::Linear { .. }) => BSplineCurve::new_rational(
            poles,
            w.clone(),
            f.knots.clone(),
            f.mults.clone(),
            f.degree,
            false,
            true,
        ),
        (Some(_), _) => {
            return Err(SweepError::Construction(
                "a rational profile curve lifted onto a turn".into(),
            ))
        }
        (None, _) => BSplineCurve::new(poles, f.knots.clone(), f.mults.clone(), f.degree, false),
    }
    .map_err(cons("profile curve"))?;
    Ok(Rc::new(Curve::BSpline(c)))
}

/// The profile as a planar face at orbit parameter `s` (and its edges, loop by loop).
pub(crate) fn profile_face(fr: &Frame, prof: &Profile, s: f64) -> Result<(Face, Vec<Vec<Edge>>)> {
    let o = fr.lift([0.0, 0.0], s);
    let xd = sub(fr.lift([1.0, 0.0], s), o);
    let yd = sub(fr.lift([0.0, 1.0], s), o);
    let n = cross(xd, yd);
    let ax = Ax3::new(
        pnt(o),
        Dir::new(n[0], n[1], n[2]).map_err(cons("profile plane"))?,
        Dir::new(xd[0], xd[1], xd[2]).map_err(cons("profile plane"))?,
    )
    .map_err(cons("profile plane"))?;
    let pl: HSurface = Rc::new(Surface::Plane(Plane::new(ax)));
    // outer loops first (positive area)
    let mut order: Vec<(f64, usize)> = prof
        .loops
        .iter()
        .enumerate()
        .map(|(i, lp)| {
            (
                Profile {
                    loops: vec![lp.clone()],
                }
                .area(),
                i,
            )
        })
        .collect();
    order.sort_by(|a, b| b.0.total_cmp(&a.0));
    if order.iter().filter(|(a, _)| *a > 0.0).count() != 1 {
        return Err(SweepError::Construction(format!(
            "the tool's shadow has {} separate regions; only one is supported",
            order.iter().filter(|(a, _)| *a > 0.0).count()
        )));
    }
    let mut wires = Vec::new();
    let mut all_edges = Vec::new();
    for &(_, i) in &order {
        let lp = &prof.loops[i];
        let first = fr.lift(lp[0].poles[0], s);
        let mut v_first: Vertex = MakeVertex::new(&pnt(first));
        let v_start = v_first.clone();
        let mut edges = Vec::new();
        for (k, f) in lp.iter().enumerate() {
            let c = lift_curve(fr, f, s)?;
            let end = fr.lift(*f.poles.last().unwrap(), s);
            let v_end = if k + 1 == lp.len() {
                v_start.clone()
            } else {
                MakeVertex::new(&pnt(end))
            };
            let (u0, u1) = (f.knots[0], *f.knots.last().unwrap());
            let e = MakeEdge::curve_vertices_params(&c, &v_first, &v_end, u0, u1).map_err(|e| {
                if std::env::var_os("OCCT_SWEEP_DEBUG").is_some() {
                    eprintln!(
                        "profile edge {k} of {}: poles {:?} knots {:?} start {:?} end {:?}",
                        lp.len(),
                        f.poles,
                        f.knots,
                        fr.lift(f.poles[0], s),
                        end
                    );
                }
                SweepError::Construction(format!("profile edge: {e:?}"))
            })?;
            let e = match e.edge() {
                Ok(e) => e.clone(),
                Err(err) => {
                    if std::env::var_os("OCCT_SWEEP_DEBUG").is_some() {
                        eprintln!(
                            "profile edge {k} of {}: poles {:?} knots {:?} start {:?} end {:?} curve end {:?}",
                            lp.len(),
                            f.poles,
                            f.knots,
                            fr.lift(f.poles[0], s),
                            end,
                            c.value(u1).ok()
                        );
                    }
                    return Err(SweepError::Construction(format!("profile edge: {err:?}")));
                }
            };
            edges.push(e);
            v_first = v_end;
        }
        let w = MakeWire::from_edges(&edges).map_err(cons("profile wire"))?;
        wires.push(w.wire().map_err(cons("profile wire"))?.clone());
        all_edges.push(edges);
    }
    let mut mf = MakeFace::surface_wire(&pl, &wires[0], true).map_err(cons("profile face"))?;
    for w in &wires[1..] {
        mf.add(w).map_err(cons("profile face"))?;
    }
    let face = mf.face_result().map_err(cons("profile face"))?.clone();
    Ok((face, all_edges))
}

/// `cos φ`, `sin φ` and `φ` on `[a, b]` as degree-9 B-splines on one knot vector.
pub(crate) struct Trig {
    pub knots: Vec<f64>,
    pub mults: Vec<i32>,
    pub cos: Vec<f64>,
    pub sin: Vec<f64>,
    /// Coefficients of `φ` itself (the Greville abscissae: exact for a linear function).
    pub phi: Vec<f64>,
    /// Largest error of `cos` and `sin` measured over every span.
    pub err: f64,
}

/// Degree-9 B-spline interpolants of `cos φ` and `sin φ` on `[a, b]` (spans ≤ 10°) at the
/// Greville abscissae, with the error measured on 17 points per span.
pub(crate) fn trig_bspline(a: f64, b: f64) -> Trig {
    let p = 9usize;
    let spans = (((b - a).abs() / 10f64.to_radians()).ceil() as usize).max(1);
    let nk = spans + 1;
    let knots: Vec<f64> = (0..nk)
        .map(|i| a + (b - a) * i as f64 / spans as f64)
        .collect();
    let mut mults = vec![1i32; nk];
    mults[0] = (p + 1) as i32;
    mults[nk - 1] = (p + 1) as i32;
    let mut flat = Vec::new();
    for (k, m) in knots.iter().zip(&mults) {
        for _ in 0..*m {
            flat.push(*k);
        }
    }
    let np = spans + p;
    let grev: Vec<f64> = (0..np)
        .map(|j| flat[j + 1..j + 1 + p].iter().sum::<f64>() / p as f64)
        .collect();
    // collocation matrix
    let mut m = vec![vec![0.0f64; np]; np];
    for (i, &x) in grev.iter().enumerate() {
        let row = basis_all(&flat, p, np, x);
        m[i] = row;
    }
    let cosv: Vec<f64> = grev.iter().map(|x| x.cos()).collect();
    let sinv: Vec<f64> = grev.iter().map(|x| x.sin()).collect();
    let (c, s) = solve2(m, cosv, sinv);
    let mut err = 0.0f64;
    for i in 0..spans {
        for k in 0..=16 {
            let x = knots[i] + (knots[i + 1] - knots[i]) * k as f64 / 16.0;
            let bv = basis_all(&flat, p, np, x);
            let cc: f64 = bv.iter().zip(&c).map(|(b, c)| b * c).sum();
            let ss: f64 = bv.iter().zip(&s).map(|(b, c)| b * c).sum();
            err = err.max((cc - x.cos()).abs()).max((ss - x.sin()).abs());
        }
    }
    Trig {
        knots,
        mults,
        cos: c,
        sin: s,
        phi: grev,
        err,
    }
}

/// All `np` B-spline basis functions of degree `p` at `x` (Cox–de Boor).
fn basis_all(flat: &[f64], p: usize, np: usize, x: f64) -> Vec<f64> {
    let last = flat[flat.len() - 1];
    let mut span = p;
    while span + 1 < np && flat[span + 1] <= x {
        span += 1;
    }
    if x >= last {
        span = np - 1;
    }
    let mut nb = vec![0.0f64; p + 1];
    nb[0] = 1.0;
    let mut left = vec![0.0; p + 1];
    let mut right = vec![0.0; p + 1];
    for j in 1..=p {
        left[j] = x - flat[span + 1 - j];
        right[j] = flat[span + j] - x;
        let mut saved = 0.0;
        for r in 0..j {
            let tmp = nb[r] / (right[r + 1] + left[j - r]);
            nb[r] = saved + right[r + 1] * tmp;
            saved = left[j - r] * tmp;
        }
        nb[j] = saved;
    }
    let mut row = vec![0.0; np];
    for (j, v) in nb.into_iter().enumerate() {
        row[span - p + j] = v;
    }
    row
}

fn solve2(mut m: Vec<Vec<f64>>, mut b1: Vec<f64>, mut b2: Vec<f64>) -> (Vec<f64>, Vec<f64>) {
    let n = b1.len();
    for col in 0..n {
        let piv = (col..n)
            .max_by(|&i, &j| m[i][col].abs().total_cmp(&m[j][col].abs()))
            .unwrap();
        m.swap(col, piv);
        b1.swap(col, piv);
        b2.swap(col, piv);
        let d = m[col][col];
        for r in col + 1..n {
            let f = m[r][col] / d;
            if f == 0.0 {
                continue;
            }
            let (top, rest) = m.split_at_mut(r);
            for (x, y) in rest[0][col..].iter_mut().zip(&top[col][col..]) {
                *x -= f * y;
            }
            b1[r] -= f * b1[col];
            b2[r] -= f * b2[col];
        }
    }
    let mut x1 = vec![0.0; n];
    let mut x2 = vec![0.0; n];
    for r in (0..n).rev() {
        let mut s1 = b1[r];
        let mut s2 = b2[r];
        for c in r + 1..n {
            s1 -= m[r][c] * x1[c];
            s2 -= m[r][c] * x2[c];
        }
        x1[r] = s1 / m[r][r];
        x2[r] = s2 / m[r][r];
    }
    (x1, x2)
}

/// The helicoid traced by a profile curve under the screw from `a` to `b`.
fn helicoid(fr: &Frame, f: &Fit2, trig: &Trig) -> Result<HSurface> {
    let Frame::Axial { o, e1, e2, a, k } = *fr else {
        return Err(SweepError::Construction(
            "helicoid on a linear frame".into(),
        ));
    };
    let (vk, vm, c, s, g) = (&trig.knots, &trig.mults, &trig.cos, &trig.sin, &trig.phi);
    let nv = c.len();
    let mut poles = Vec::with_capacity(f.poles.len() * nv);
    for q in &f.poles {
        for j in 0..nv {
            let p = add(
                o,
                add(
                    add(mul(e1, q[0] * c[j]), mul(e2, q[0] * s[j])),
                    mul(a, q[1] + k * g[j]),
                ),
            );
            poles.push(pnt(p));
        }
    }
    let surf = BSplineSurface::new(
        &poles, nv, &f.knots, vk, &f.mults, vm, f.degree, 9, false, false,
    )
    .map_err(cons("helicoid"))?;
    Ok(Rc::new(Surface::BSpline(surf)))
}

/// The profile swept along the orbits from `a` to `b` (orbit parameter), as a closed solid.
pub(crate) fn steady_solid(fr: &Frame, prof: &Profile, a: f64, b: f64) -> Result<Shape> {
    let (face, _) = profile_face(fr, prof, a)?;
    let solid = match *fr {
        Frame::Linear { d, .. } => {
            let v = mul(d, b - a);
            let p = occt_prim::prism::MakePrism::new(face.as_shape(), &vec(v), false, true)
                .map_err(cons("prism"))?;
            p.shape.clone()
        }
        Frame::Axial {
            o, a: ax, k: 0.0, ..
        } => {
            let axis =
                occt_gp::Ax1::new(pnt(o), Dir::new(ax[0], ax[1], ax[2]).map_err(cons("axis"))?);
            let r = occt_prim::MakeRevol::new(face.as_shape(), &axis, b - a, true)
                .map_err(cons("revolution"))?;
            r.shape().clone()
        }
        Frame::Axial { .. } => screw_solid(fr, prof, a, b)?,
        Frame::Helical { .. } => {
            return Err(SweepError::Construction(
                "the steady sweep of a profile is built in axial coordinates, not helical ones"
                    .into(),
            ))
        }
    };
    Ok(outward(solid))
}

/// Longest turn one helicoid face spans. A face over many turns is a valid surface, but a plane
/// across the axis then cuts it in many separate curves; quarter turns keep every intersection
/// with a workpiece face simple, as OCCT's own sweeps do.
const FACE_TURN: f64 = std::f64::consts::FRAC_PI_2;

fn screw_solid(fr: &Frame, prof: &Profile, a: f64, b: f64) -> Result<Shape> {
    let pieces = (((b - a).abs() / FACE_TURN).ceil() as usize).max(1);
    let cuts: Vec<f64> = (0..=pieces)
        .map(|i| {
            if i == pieces {
                b
            } else {
                a + (b - a) * i as f64 / pieces as f64
            }
        })
        .collect();
    let trigs: Vec<_> = cuts.windows(2).map(|w| trig_bspline(w[0], w[1])).collect();
    let worst = trigs.iter().map(|t| t.err).fold(0.0, f64::max);
    if worst > 1e-13 {
        return Err(SweepError::Accuracy(format!(
            "the screw's rotation was fitted only to {worst:.1e}"
        )));
    }
    let (f0, _) = profile_face(fr, prof, a)?;
    let (f1, _) = profile_face(fr, prof, b)?;
    let mut sewing = occt_sewing::Sewing::new(1e-7, true, true, true, false);
    sewing.add(f0.as_shape()).map_err(cons("sewing"))?;
    sewing.add(f1.as_shape()).map_err(cons("sewing"))?;
    for lp in &prof.loops {
        for f in lp {
            for (w, trig) in cuts.windows(2).zip(&trigs) {
                let s = helicoid(fr, f, trig)?;
                let (u0, u1) = (f.knots[0], *f.knots.last().unwrap());
                let mf = MakeFace::surface_bounds(&s, u0, u1, w[0], w[1], 1e-9)
                    .map_err(cons("helicoid face"))?;
                sewing
                    .add(mf.face_result().map_err(cons("helicoid face"))?.as_shape())
                    .map_err(cons("sewing"))?;
            }
        }
    }
    sewing.perform().map_err(cons("sewing"))?;
    let sewn = sewing.sewed_shape().clone();
    let mut shells = Vec::new();
    let mut ex = occt_topo::top_exp::Explorer::find(&sewn, occt_topo::ShapeEnum::Shell);
    while ex.more() {
        shells.push(Shell::from_shape_unchecked(ex.current().clone()));
        ex.next();
    }
    if shells.len() != 1 || !occt_topo::brep::tool::is_closed(shells[0].as_shape()) {
        return Err(SweepError::Construction(
            "the screwed profile did not sew into one closed shell".into(),
        ));
    }
    let ms = occt_brepbuilder::MakeSolid::from_shells(&shells).map_err(cons("solid"))?;
    Ok(ms.solid().clone().into_shape())
}

pub(crate) fn outward(s: Shape) -> Shape {
    match occt_gprop::volume_properties(&s, false, false) {
        Ok(vp) if vp.mass() < 0.0 => s.reversed(),
        _ => s,
    }
}

#[allow(dead_code)]
pub(crate) fn curve_len(c: &HCurve) -> f64 {
    let (a, b) = (c.first_parameter(), c.last_parameter());
    let mut l = 0.0;
    let mut prev = c.d0(a).unwrap();
    for k in 1..=200 {
        let p = c.d0(a + (b - a) * k as f64 / 200.0).unwrap();
        l += p.distance(&prev);
        prev = p;
    }
    l
}

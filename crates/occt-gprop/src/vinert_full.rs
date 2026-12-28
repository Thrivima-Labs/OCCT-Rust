//! The volume, centre of mass and matrix of inertia of a face's cone (or the area, centre and
//! inertia of the face) in one adaptive Gauss–Kronrod integration (not a port: a deliberate
//! departure from `BRepGProp_VinertGK` and `BRepGProp_Sinert`).
//!
//! `BRepGProp_VinertGK` integrates each of the ten values separately: a full adaptive outer
//! integral along the face's boundary over a full adaptive inner integral across it, every one
//! stopping on an error relative to its own value. The first moments and the products of inertia
//! of a face's cone, seen from the rough barycentre, are near zero by construction (they cancel
//! across the face, and exactly on a symmetric one). Their relative error can never pass, so every
//! span runs to the iteration limit, inner integrals inside outer ones. OCCT 8.0.2 itself takes 57 s
//! for the centre and inertia of a block with a slot cut by a sliding ball, against 47 ms for its
//! volume alone (the port, faithfully, 35 s against 36 ms).
//!
//! Here all ten values come from the same nodes (one surface evaluation for all of them), and the
//! error of each is measured against the scale it lives on, not against its value:
//! - the volume against `∫|(P − P0)·N|`, the face's unsigned cone;
//! - the first moments against that times the body's length scale `l`;
//! - the inertia against that times `l²`.
//!
//! A value that cancels then converges as soon as it is known to that absolute accuracy, which is
//! what the body's centre and inertia need.
//!
//! More departures, for accuracy and speed:
//! - The outer integral is also split where the boundary crosses a low-continuity V knot of the
//!   surface. At a C0 knot the integrand jumps, and OCCT's rule, not knowing where, converges on a
//!   wrong value with a small error estimate: 1e-3 off on some natural B-spline faces of the gprop
//!   goldens, at any tolerance.
//! - The integrals are split only at knots of continuity C2 or less, not at every knot as OCCT
//!   does; between them the integrand is smooth and the spans follow the tolerance. A fitted
//!   envelope face with 569 × 277 simple knots of degree 7 took 15 s split at every knot.
//! - Each piece gets 15 to 21 Kronrod points, not as few as 5 (see `MIN_POINTS`).
//! - Every face's error may be its share of the body's (`Budget`), however small its own scale:
//!   a sliver face whose cone is nearly flat otherwise asks for an error below what its integrand
//!   can show, and runs every span to the iteration limit.
//! - A B-spline surface is evaluated on its own spans, not through the adaptor's one-span cache,
//!   which integration nodes across hundreds of knots rebuild at almost every point.
//!
//! The same integration gives a shell's surface properties (`Kind::Surface`: the area element
//! `|N|` in place of the cone's).

use std::collections::HashMap;

use occt_gp::{precision, Mat, Pnt, Pnt2d, XYZ};
use occt_math::integration::{kronrod_points_and_weights, ordered_gauss_points_and_weights};
use occt_math::vector::Vector;

use occt_topo::top_abs::Orientation;
use occt_topo::topods::Vertex;
use occt_topo::{brep::tool as bt, top_exp};

use crate::domain::Domain;
use crate::face::{GFace, IsoType};
use crate::{Error, Result};

/// Mass, three first moments, six second moments, and the unsigned mass: the scale the errors
/// are measured on, which needs no accuracy of its own (its integrand has kinks wherever the cone
/// changes side, and converging it would cost more than all the rest).
const N: usize = 11;

type V = [f64; N];

/// Kronrod points per span. OCCT takes as few as 5 (a 2-point Gauss rule inside) when a face has
/// many knots; but every span here lies within one knot span, where the integrand is smooth, so a
/// higher order converges in a split or two where the 5-point rule needs hundreds (on the gprop
/// goldens: 1.8 s with 5 to 15 points, 0.08 s with 15 to 21, the same values).
const MIN_POINTS: i32 = 15;
const MAX_POINTS: i32 = 21;

/// Power of the length scale each value's error is measured against.
const POWER: [i32; N] = [0, 1, 1, 1, 2, 2, 2, 2, 2, 2, 0];

/// One Gauss–Kronrod rule's tables.
struct Rule {
    kp: Vector,
    kw: Vector,
    gw: Vector,
}

impl Rule {
    fn new(nb_pnts: i32) -> Option<Rule> {
        let nk = if nb_pnts % 2 == 0 {
            nb_pnts + 1
        } else {
            nb_pnts
        };
        let ng = nk / 2;
        let mut kp = Vector::new(1, nk);
        let mut kw = Vector::new(1, nk);
        let mut gp = Vector::new(1, ng);
        let mut gw = Vector::new(1, ng);
        if !kronrod_points_and_weights(nk, &mut kp, &mut kw)
            || !ordered_gauss_points_and_weights(ng, &mut gp, &mut gw)
        {
            return None;
        }
        Some(Rule { kp, kw, gw })
    }

    /// The Kronrod estimate of `∫ f` over `[a, b]` and, per value, the QUADPACK-style error
    /// (`math_KronrodSingleIntegration`'s GKRule, on every value at once).
    fn apply(&self, f: &mut dyn FnMut(f64) -> Result<V>, a: f64, b: f64) -> Result<(V, V)> {
        let nk = self.kp.length();
        let np2 = (nk + 1) / 2;
        let xm = 0.5 * (a + b);
        let xr = 0.5 * (b - a);
        let mut kron = [0.0; N];
        let mut gauss = [0.0; N];
        let mut samples: Vec<(V, V, f64)> = Vec::with_capacity(np2 as usize);
        let mut i = 1;
        while i < np2 {
            let dx = xr * self.kp.value(i);
            let (f1, f2) = (f(xm + dx)?, f(xm - dx)?);
            let kw = self.kw.value(i);
            for k in 0..N {
                kron[k] += (f1[k] + f2[k]) * kw;
            }
            if i % 2 == 0 {
                let gw = self.gw.value(i / 2);
                for k in 0..N {
                    gauss[k] += (f1[k] + f2[k]) * gw;
                }
            }
            samples.push((f1, f2, kw));
            i += 1;
        }
        let fc = f(xm)?;
        let kwc = self.kw.value(np2);
        for k in 0..N {
            kron[k] += fc[k] * kwc;
        }
        if np2 % 2 == 0 {
            let gw = self.gw.value(np2 / 2);
            for k in 0..N {
                gauss[k] += fc[k] * gw;
            }
        }
        let mut err = [0.0; N];
        for k in 0..N {
            let mean = 0.5 * kron[k];
            let mut asc = (fc[k] - mean).abs() * kwc;
            for (f1, f2, kw) in &samples {
                asc += kw * ((f1[k] - mean).abs() + (f2[k] - mean).abs());
            }
            asc *= xr;
            kron[k] *= xr;
            gauss[k] *= xr;
            let mut e = (kron[k] - gauss[k]).abs();
            if asc != 0. && e != 0. {
                let scale = (200. * e / asc).powf(1.5);
                if scale < 1. {
                    e = e.min(asc * scale);
                }
            }
            err[k] = e;
        }
        Ok((kron, err))
    }
}

/// One span of an adaptive integration: its bounds, values, the rule's error estimate per value,
/// and the largest error the integrand reported at its nodes (an inner integral's), times its
/// length.
struct Span {
    a: f64,
    b: f64,
    value: V,
    error: V,
    carried: V,
}

/// Adaptive integration of every value over `[a, b]`: the span whose worst value is farthest over
/// the target is halved until every value's rule error is within
/// `max(tol · |∫ unsigned mass|, floor) · l^POWER[k]`: relative to the span's own scale, but
/// never finer than `floor`, its share of the body's error budget. Without the floor a face whose
/// cone is nearly flat (a sliver, a face in line with the reference point) asks for an error far
/// below what its few-ulp integrand can show, and every span runs to the iteration limit.
///
/// The error the integrand reports (an inner integral's, controlled by its own tolerance) is
/// added to the result's error but does not drive the splitting: halving the outer spans cannot
/// reduce it, and letting it count would run every span to the iteration limit (OCCT's
/// `BRepGProp_VinertGK` keeps it out of the test too).
#[allow(clippy::too_many_arguments)]
fn adaptive(
    f: &mut dyn FnMut(f64) -> Result<(V, V)>,
    a: f64,
    b: f64,
    rule: &Rule,
    tol: f64,
    l: f64,
    max_iter: usize,
    seed: usize,
    floor: f64,
) -> Result<(V, V)> {
    let mut span = |x0: f64, x1: f64| -> Result<Span> {
        let mut inner: V = [0.0; N];
        let mut g = |x: f64| -> Result<V> {
            let (v, e) = f(x)?;
            for k in 0..N {
                inner[k] = inner[k].max(e[k]);
            }
            Ok(v)
        };
        let (value, error) = rule.apply(&mut g, x0, x1)?;
        let carried = inner.map(|e| e * (x1 - x0).abs());
        Ok(Span {
            a: x0,
            b: x1,
            value,
            error,
            carried,
        })
    };
    let sums = |spans: &[Span]| -> (V, V, V) {
        let (mut v, mut e, mut c) = ([0.0; N], [0.0; N], [0.0; N]);
        for s in spans {
            for k in 0..N {
                v[k] += s.value[k];
                e[k] += s.error[k];
                c[k] += s.carried[k];
            }
        }
        (v, e, c)
    };
    let seed = seed.max(1);
    let mut spans = Vec::with_capacity(seed);
    for i in 0..seed {
        let x0 = a + (b - a) * i as f64 / seed as f64;
        let x1 = if i + 1 == seed {
            b
        } else {
            a + (b - a) * (i + 1) as f64 / seed as f64
        };
        spans.push(span(x0, x1)?);
    }
    for _ in 0..max_iter {
        let (total, errs, _) = sums(&spans);
        let scale = total[N - 1].abs().max(f64::MIN_POSITIVE);
        let target: V = std::array::from_fn(|k| {
            ((tol * scale).max(floor) * l.powi(POWER[k])).max(f64::MIN_POSITIVE)
        });
        if (0..N - 1).all(|k| errs[k] <= target[k]) {
            break;
        }
        let ratio = |s: &Span| {
            (0..N - 1)
                .map(|k| s.error[k] / target[k])
                .fold(0.0, f64::max)
        };
        let worst = (0..spans.len())
            .max_by(|&i, &j| ratio(&spans[i]).total_cmp(&ratio(&spans[j])))
            .unwrap_or(0);
        let (x0, x1) = (spans[worst].a, spans[worst].b);
        let xm = 0.5 * (x0 + x1);
        if !(xm > x0 && xm < x1) {
            break;
        }
        let (left, right) = (span(x0, xm)?, span(xm, x1)?);
        spans[worst] = left;
        spans.insert(worst + 1, right);
    }
    let (total, errs, carried) = sums(&spans);
    Ok((total, std::array::from_fn(|k| errs[k] + carried[k])))
}

/// What a face contributes: the cone from the reference point over it (a solid's volume
/// properties), or the face itself (a shell's surface properties).
#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum Kind {
    Volume,
    Surface,
}

/// The ten values' integrands at the surface point `(u, v)`, seen from `p0`: by volume the cone
/// from `p0` over the face, before the outer coefficients 1/3, 1/4, 1/5; by surface the area
/// element `|N|` and its moments.
fn integrands(kind: Kind, surf: &GFace, p0: Pnt, u: f64, v: f64) -> Result<V> {
    let (p, n) = surf.normal_spanwise(u, v)?;
    let r = p.xyz() - p0.xyz();
    let f = match kind {
        Kind::Volume => r.dot(n.xyz()),
        // The boundary of a face with U and V exchanged runs the other way round; the normal makes up
        // for it above, its length cannot.
        Kind::Surface if surf.is_exchanged() => -n.magnitude(),
        Kind::Surface => n.magnitude(),
    };
    let (x, y, z) = (r.x, r.y, r.z);
    Ok([
        f,
        f * x,
        f * y,
        f * z,
        f * (y * y + z * z),
        f * (x * x + z * z),
        f * (x * x + y * y),
        -f * x * y,
        -f * x * z,
        -f * y * z,
        f.abs(),
    ])
}

/// A face's share of the body's error budget (see [`adaptive`]), from [`face_estimate`].
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct Budget {
    /// The absolute error of the face's unscaled mass integral it may have, whatever its own
    /// scale.
    pub floor: f64,
    /// Its outer pieces, over all its boundary edges.
    pub pieces: usize,
    /// `∫|dv/dt| dt` along its boundary: what an inner integral's error is multiplied by.
    pub v_variation: f64,
}

/// A rough `∫|integrand|` over the face (its unsigned mass, unscaled), its outer pieces, and
/// `∫|dv/dt| dt` along its boundary: one 7-point Kronrod rule per piece, nothing adaptive. Only
/// the scale matters, to share the body's error budget among its faces.
pub(crate) fn face_estimate(
    kind: Kind,
    surf: &mut GFace,
    mut dom: Option<&mut Domain>,
    p0: Pnt,
) -> Result<(f64, f64, Budget)> {
    let rule = Rule::new(7).ok_or(Error::NotDone("Gauss-Kronrod tables"))?;
    let (u_min, _, _, _) = surf.bounds();
    let (mut unsigned, mut signed, mut budget) = (0.0, 0.0, Budget::default());
    let mut more = match &mut dom {
        None => true,
        Some(d) => {
            d.init();
            d.more()
        }
    };
    while more {
        match &mut dom {
            None => surf.load_iso(false, IsoType::IsoU),
            Some(d) => {
                let _ = surf.load_edge(&d.value());
            }
        }
        let (t_min, t_max) = (surf.first_parameter(), surf.last_parameter());
        let t_pieces = surf.t_pieces(t_min, t_max);
        budget.pieces += t_pieces.len() + surf.v_knot_crossings(t_min, t_max)?.len();
        let surf_ref: &GFace = surf;
        let mut outer = |t: f64| -> Result<V> {
            let (p2d, v2d) = surf_ref.d12d(t)?;
            let (u_max, coeff_s) = (p2d.x(), v2d.y());
            let coeff = coeff_s.abs();
            let mut out = [0.0; N];
            out[1] = coeff;
            if u_max - u_min < 1e-9 || coeff <= precision::angular() {
                return Ok(out);
            }
            let mut inner = |u: f64| -> Result<V> {
                let f = integrands(kind, surf_ref, p0, u, p2d.y())?;
                Ok(std::array::from_fn(|k| match k {
                    0 => f[N - 1],
                    2 => f[0],
                    _ => 0.,
                }))
            };
            for (a, b, _) in surf_ref.u_pieces(u_min, u_max)? {
                let iv = rule.apply(&mut inner, a, b)?.0;
                out[0] += coeff * iv[0].abs();
                out[2] += coeff_s * iv[2];
            }
            Ok(out)
        };
        for (a, b, _) in t_pieces {
            let (v, _) = rule.apply(&mut outer, a, b)?;
            unsigned += v[0].abs();
            signed += v[2];
            budget.v_variation += v[1].abs();
        }
        more = match &mut dom {
            None => false,
            Some(d) => {
                d.next();
                d.more()
            }
        };
    }
    Ok((unsigned, signed, budget))
}

/// Knot spans an adaptive integration starts from over a piece: as many as the piece covers, up
/// to this, along the boundary (`SEED`) and across the face (`SEED_INNER`, at every node of the
/// outer rule, so kept low). One Kronrod rule across a long piece of a densely knotted surface
/// could agree with its Gauss rule by chance; a few starting spans make that unlikely, at a fixed
/// cost.
const SEED: usize = 4;
const SEED_INNER: usize = 2;

/// Raw additive face moments about the common reference point `p0`, summed across all faces
/// before dividing by total mass so cancelling partial sums never lose first-moment vectors.
pub(crate) struct RawFaceProps {
    pub dim: f64,
    pub first: XYZ,
    pub inertia: Mat,
    pub error: f64,
}

/// The integrals across a face from its first U to the boundary.
struct Across<'a> {
    kind: Kind,
    surf: &'a GFace,
    p0: Pnt,
    tol: f64,
    l: f64,
    floor: f64,
}

impl Across<'_> {
    /// The integral at `v` up to the boundary at `u_max`, times `coeff`, and its error.
    fn integral(&self, u_max: f64, v: f64, coeff: f64) -> Result<(V, V)> {
        const MAX_ITER: usize = 1000;
        let u_tol = 1.0e-9;
        let (kind, surf, p0) = (self.kind, self.surf, self.p0);
        let (u_min, _, _, _) = surf.bounds();
        if u_max - u_min < u_tol || coeff.abs() <= precision::angular() {
            return Ok(([0.0; N], [0.0; N]));
        }
        let u_pieces = surf.u_pieces(u_min, u_max)?;
        let nb_u = (surf.u_integration_order() / (u_pieces.len() as i32).max(1) + 1)
            .clamp(MIN_POINTS, MAX_POINTS);
        let u_rule = Rule::new(nb_u).ok_or(Error::NotDone("Gauss-Kronrod tables"))?;
        let mut inner = |u: f64| -> Result<(V, V)> {
            Ok((integrands(kind, surf, p0, u, v)?, [0.0; N]))
        };
        let mut val = [0.0; N];
        let mut err = [0.0; N];
        for &(a, b, n) in &u_pieces {
            if b - a < u_tol {
                continue;
            }
            let seed = n.min(SEED_INNER);
            let floor = self.floor / u_pieces.len() as f64;
            let (iv, ie) = adaptive(
                &mut inner,
                a,
                b,
                &u_rule,
                self.tol,
                self.l,
                MAX_ITER,
                seed,
                floor,
            )?;
            for k in 0..N {
                val[k] += iv[k];
                err[k] += ie[k];
            }
        }
        for k in 0..N {
            val[k] *= coeff;
            err[k] *= coeff.abs();
        }
        Ok((val, err))
    }
}

/// The gaps between the pcurves of the face's boundary where two edges meet in a vertex: from
/// the end of the one to the start of the other.
///
/// The integral along the boundary is Green's theorem, which holds for a closed boundary only. The
/// pcurves of two edges close within the vertex's tolerance, not exactly, and what is missing is the
/// gap times the whole width of the face: two edges that meet in a vertex of tolerance 1e-4, at the
/// neck of a plane that nearly touches a torus from inside, left the volume 4e-3 mm³ off. A jump
/// across the period of a closed surface is not a gap: halfway the surface is far from the vertex.
fn gaps(surf: &mut GFace, dom: &mut Domain) -> Result<Vec<(Pnt2d, Pnt2d)>> {
    struct End {
        vertex: Vertex,
        at: Pnt2d,
    }
    let (mut ends, mut starts) = (Vec::new(), Vec::new());
    dom.init();
    while dom.more() {
        let e = dom.value();
        if matches!(e.orientation(), Orientation::Forward | Orientation::Reversed) && surf.load_edge(&e) {
            let (first, last) = top_exp::vertices(&e, true);
            let (a, b) = (surf.first_parameter(), surf.last_parameter());
            if !(precision::is_infinite(a) || precision::is_infinite(b)) {
                starts.push(End { vertex: first, at: surf.d12d(a)?.0 });
                ends.push(End { vertex: last, at: surf.d12d(b)?.0 });
            }
        }
        dom.next();
    }
    let mut pairs = Vec::new();
    let mut by_vertex: HashMap<usize, Vec<usize>> = HashMap::new();
    for (j, s) in starts.iter().enumerate() {
        if !s.vertex.is_null() {
            by_vertex.entry(s.vertex.tshape_addr()).or_default().push(j);
        }
    }
    for (i, e) in ends.iter().enumerate() {
        if e.vertex.is_null() {
            continue;
        }
        for &j in by_vertex.get(&e.vertex.tshape_addr()).into_iter().flatten() {
            if e.vertex.is_same(&starts[j].vertex) {
                pairs.push((e.at.distance(&starts[j].at), i, j));
            }
        }
    }
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
    let (mut used_end, mut used_start) = (vec![false; ends.len()], vec![false; starts.len()]);
    let mut out = Vec::new();
    for (_, i, j) in pairs {
        if used_end[i] || used_start[j] {
            continue;
        }
        (used_end[i], used_start[j]) = (true, true);
        let (a, b) = (ends[i].at, starts[j].at);
        if (b.y() - a.y()).abs() <= precision::angular() {
            continue;
        }
        let tol = 2. * bt::tolerance_vertex(&ends[i].vertex) + precision::confusion();
        let mid = Pnt2d::new(0.5 * (a.x() + b.x()), 0.5 * (a.y() + b.y()));
        let p = surf.surface().d0(a.x(), a.y())?;
        if p.distance(&surf.surface().d0(b.x(), b.y())?) <= tol
            && p.distance(&surf.surface().d0(mid.x(), mid.y())?) <= tol
        {
            out.push((a, b));
        }
    }
    Ok(out)
}

/// The mass properties of the face `surf` (bounded by `dom`, or natural) by `kind`, about `p0`,
/// and the largest absolute error of the mass. `l` is the body's length scale.
///
/// The integrals are split only where the integrand is not smooth: the knots of continuity C2 or
/// less of the surface and of the boundary's pcurves, and where the boundary crosses such a V
/// knot. Elsewhere the spans follow the integrand's smoothness and the tolerance, not the knot
/// count: a fitted surface with 569 × 277 simple knots of degree 7 took 15 s split at every knot.
#[allow(clippy::too_many_arguments)]
pub(crate) fn face_props(
    kind: Kind,
    surf: &mut GFace,
    mut dom: Option<&mut Domain>,
    p0: Pnt,
    tol: f64,
    l: f64,
    budget: &Budget,
) -> Result<RawFaceProps> {
    const MAX_ITER: usize = 1000;
    // The face's share of the body's error, split over its outer pieces, and the part of it the
    // inner integrals may spend: an inner error e at every node costs at most e · ∫|dv/dt| dt.
    let outer_floor = 0.9 * budget.floor / budget.pieces.max(1) as f64;
    let inner_floor = if budget.v_variation > 0. {
        0.1 * budget.floor / budget.v_variation
    } else {
        0.
    };
    let t_tol = 1.0e-9;
    let mut value = [0.0; N];
    let mut error = [0.0; N];
    let mut more = match &mut dom {
        None => true,
        Some(d) => {
            d.init();
            d.more()
        }
    };
    while more {
        match &mut dom {
            None => surf.load_iso(false, IsoType::IsoU),
            Some(d) => {
                // as OCCT, a boundary edge without a pcurve is skipped by Load's result
                let _ = surf.load_edge(&d.value());
            }
        }
        let (t_min, t_max) = (surf.first_parameter(), surf.last_parameter());
        let mut t_pieces = surf.t_pieces(t_min, t_max);
        let nb_spans = (t_pieces.len() as i32).max(1);
        for c in surf.v_knot_crossings(t_min, t_max)? {
            if let Some(i) = t_pieces.iter().position(|&(a, b, _)| a < c && c < b) {
                let (a, b, n) = t_pieces[i];
                let n0 = ((n as f64 * (c - a) / (b - a)).round() as usize).clamp(1, n.max(2) - 1);
                t_pieces[i] = (a, c, n0);
                t_pieces.insert(i + 1, (c, b, n.saturating_sub(n0).max(1)));
            }
        }
        let surf_ref: &GFace = surf;
        let nb_t = (surf_ref.integration_order() / nb_spans + 1).clamp(MIN_POINTS, MAX_POINTS);
        let t_rule = Rule::new(nb_t).ok_or(Error::NotDone("Gauss-Kronrod tables"))?;
        let across = Across { kind, surf: surf_ref, p0, tol: 0.1 * tol, l, floor: inner_floor };
        let mut outer = |t: f64| -> Result<(V, V)> {
            let (p2d, v2d) = surf_ref.d12d(t)?;
            across.integral(p2d.x(), p2d.y(), v2d.y())
        };
        for &(a, b, n) in &t_pieces {
            if b - a < t_tol {
                continue;
            }
            let seed = n.min(SEED);
            let (v, e) = adaptive(
                &mut outer,
                a,
                b,
                &t_rule,
                0.9 * tol,
                l,
                MAX_ITER,
                seed,
                outer_floor,
            )?;
            for k in 0..N {
                value[k] += v[k];
                error[k] += e[k];
            }
        }
        more = match &mut dom {
            None => false,
            Some(d) => {
                d.next();
                d.more()
            }
        };
    }
    if let Some(d) = &mut dom {
        let open = gaps(surf, d)?;
        let across = Across { kind, surf, p0, tol: 0.1 * tol, l, floor: inner_floor };
        for (a, b) in open {
            // Gauss's rule of three points: a gap is short.
            for (x, w) in [(-0.6f64.sqrt(), 5. / 18.), (0., 8. / 18.), (0.6f64.sqrt(), 5. / 18.)] {
                let t = 0.5 * (1. + x);
                let (v, e) = across.integral(
                    a.x() + t * (b.x() - a.x()),
                    a.y() + t * (b.y() - a.y()),
                    w * (b.y() - a.y()),
                )?;
                for k in 0..N {
                    value[k] += v[k];
                    error[k] += e[k];
                }
            }
        }
    }
    // The cone's outer coefficients; a surface has none.
    let (c_mass, c_first, c_second) = match kind {
        Kind::Volume => (1. / 3., 0.25, 0.2),
        Kind::Surface => (1., 1., 1.),
    };
    let dim = value[0] * c_mass;
    let first = XYZ::new(value[1], value[2], value[3]).multiplied(c_first);
    let i = |k: usize| value[k] * c_second;
    let inertia = Mat::from_cols(
        XYZ::new(i(4), i(7), i(8)),
        XYZ::new(i(7), i(5), i(9)),
        XYZ::new(i(8), i(9), i(6)),
    );
    Ok(RawFaceProps {
        dim,
        first,
        inertia,
        error: error[0] * c_mass,
    })
}

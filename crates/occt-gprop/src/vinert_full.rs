//! The volume, centre of mass and matrix of inertia of a face's cone in one adaptive
//! Gauss–Kronrod integration (not a port: a deliberate departure from `BRepGProp_VinertGK`).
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
//! Two more departures, both for accuracy and speed:
//! - The outer integral is also split where the boundary crosses a V knot of the surface. At a C0
//!   knot the integrand jumps, and OCCT's rule, not knowing where, converges on a wrong value with
//!   a small error estimate: 1e-3 off on some natural B-spline faces of the gprop goldens, at any
//!   tolerance.
//! - Each knot span gets 15 to 21 Kronrod points, not as few as 5 (see `MIN_POINTS`).

use occt_gp::{precision, Mat, Pnt, XYZ};
use occt_math::integration::{kronrod_points_and_weights, ordered_gauss_points_and_weights};
use occt_math::vector::Vector;

use crate::domain::Domain;
use crate::face::{GFace, IsoType};
use crate::gprops::GProps;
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
/// the target is halved until every value's rule error is within `tol · scale_k`,
/// `scale_k = |∫ unsigned mass| · l^POWER[k]`.
///
/// The error the integrand reports (an inner integral's, controlled by its own tolerance) is
/// added to the result's error but does not drive the splitting: halving the outer spans cannot
/// reduce it, and letting it count would run every span to the iteration limit (OCCT's
/// `BRepGProp_VinertGK` keeps it out of the test too).
fn adaptive(
    f: &mut dyn FnMut(f64) -> Result<(V, V)>,
    a: f64,
    b: f64,
    rule: &Rule,
    tol: f64,
    l: f64,
    max_iter: usize,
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
    let mut spans = vec![span(a, b)?];
    for _ in 0..max_iter {
        let (total, errs, _) = sums(&spans);
        let scale = total[N - 1].abs().max(f64::MIN_POSITIVE);
        let target: V =
            std::array::from_fn(|k| (tol * scale * l.powi(POWER[k])).max(f64::MIN_POSITIVE));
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

/// The ten values' integrands at the surface point `(u, v)`, seen from `p0` (by point: the cone
/// from `p0` over the face), before the outer coefficients 1/3, 1/4, 1/5.
fn integrands(surf: &GFace, p0: Pnt, u: f64, v: f64) -> Result<V> {
    let (p, n) = surf.normal(u, v)?;
    let r = p.xyz() - p0.xyz();
    let f = r.dot(n.xyz());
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

/// The cone from `p0` over the face `surf` (bounded by `dom`, or natural): its mass properties
/// about `p0` (the centre relative to it, as `GProps` keeps it) and the largest absolute error of
/// its volume. `l` is the body's length scale.
pub(crate) fn face_full(
    surf: &mut GFace,
    mut dom: Option<&mut Domain>,
    p0: Pnt,
    tol: f64,
    l: f64,
) -> Result<(GProps, f64)> {
    const MAX_ITER: usize = 1000;
    let t_tol = 1.0e-9;
    let u_tol = 1.0e-9;
    let (u_min, _, _, _) = surf.bounds();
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
        let mut t_knots = surf.get_t_knots(t_min, t_max);
        let nb_spans = (t_knots.len() as i32 - 1).max(1);
        let crossings = surf.v_knot_crossings(t_min, t_max)?;
        if !crossings.is_empty() {
            t_knots.extend(crossings);
            t_knots.sort_by(f64::total_cmp);
        }
        let surf_ref: &GFace = surf;
        let nb_t = (surf_ref.integration_order() / nb_spans + 1).clamp(MIN_POINTS, MAX_POINTS);
        let t_rule = Rule::new(nb_t).ok_or(Error::NotDone("Gauss-Kronrod tables"))?;
        let mut outer = |t: f64| -> Result<(V, V)> {
            let (p2d, v2d) = surf_ref.d12d(t)?;
            let u_max = p2d.x();
            let coeff = v2d.y();
            if u_max - u_min < u_tol || coeff.abs() <= precision::angular() {
                return Ok(([0.0; N], [0.0; N]));
            }
            let vv = p2d.y();
            let u_knots = surf_ref.get_u_knots(u_min, u_max)?;
            let nb_u = (surf_ref.u_integration_order() / (u_knots.len() as i32 - 1).max(1) + 1)
                .clamp(MIN_POINTS, MAX_POINTS);
            let u_rule = Rule::new(nb_u).ok_or(Error::NotDone("Gauss-Kronrod tables"))?;
            let mut inner =
                |u: f64| -> Result<(V, V)> { Ok((integrands(surf_ref, p0, u, vv)?, [0.0; N])) };
            let mut val = [0.0; N];
            let mut err = [0.0; N];
            for w in u_knots.windows(2) {
                if w[1] - w[0] < u_tol {
                    continue;
                }
                let (iv, ie) = adaptive(&mut inner, w[0], w[1], &u_rule, 0.1 * tol, l, MAX_ITER)?;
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
        };
        for w in t_knots.windows(2) {
            if w[1] - w[0] < t_tol {
                continue;
            }
            let (v, e) = adaptive(&mut outer, w[0], w[1], &t_rule, 0.9 * tol, l, MAX_ITER)?;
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
    let dim = value[0] / 3.;
    let first = XYZ::new(value[1], value[2], value[3]).multiplied(0.25);
    let g = if dim.abs() > f64::MIN_POSITIVE {
        Pnt(first.multiplied(1. / dim))
    } else {
        Pnt::new(0., 0., 0.)
    };
    let i = |k: usize| value[k] * 0.2;
    let inertia = Mat::from_cols(
        XYZ::new(i(4), i(7), i(8)),
        XYZ::new(i(7), i(5), i(9)),
        XYZ::new(i(8), i(9), i(6)),
    );
    Ok((GProps::from_parts(g, p0, dim, inertia), error[0] / 3.))
}

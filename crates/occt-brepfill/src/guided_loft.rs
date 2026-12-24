//! Loft through sections whose shape between the sections is set by guide curves.
//!
//! SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0
//!
//! OCCT 8.0.2 has no such operation. `BRepOffsetAPI_ThruSections` ignores guides and
//! `BRepOffsetAPI_MakePipeShell` follows one guide but keeps the section's shape. This module
//! builds every lateral face as a Boolean-sum (Gordon) surface of the section curves and the two
//! guides that bound the face:
//!
//! `S(s, t) = Σ_k C_k(s) φ_k(t) + (1 − s) G_a(t) + s G_b(t) − Σ_k [(1 − s) C_k(0) + s C_k(1)] φ_k(t)`
//!
//! where `C_k` is the section side between the guides at section `k`, `G_a`, `G_b` the guides
//! (reparametrized so that section `k` sits at the common parameter `t_k`) and `φ_k` the cardinal
//! functions of B-spline interpolation at the `t_k`. With two sections `φ_0 = 1 − t`, `φ_1 = t`
//! and `S` is the bilinearly blended Coons patch; when the section sides are straight it is the
//! ruled surface `(1 − s) G_a(t) + s G_b(t)`. Every term is a polynomial tensor-product B-spline,
//! so the sum is exact: no approximation is involved for polynomial inputs.
//!
//! The Coons patch here is the classical bilinearly blended one, not `GeomFill_Coons`: OCCT's
//! `GeomFill_BSplineCurves` with `CoonsStyle` blends the boundary poles with the cubic Hermite
//! weights `1 − 3x² + 2x³`, `3x² − 2x³`, which does not reproduce a ruled surface from straight
//! section sides.

use std::sync::Arc;

use occt_brepadaptor::wire_explorer::WireExplorer;
use occt_brepbuilder::make_face::MakeFace;
use occt_brepbuilder2::brep_lib::same_parameter::same_parameter_edge_ext;
use occt_brepbuilder2::find_surface::find_plane;
use occt_convert::conic::ParameterisationType;
use occt_convert::geom_convert::curve_to_bspline_curve;
use occt_geom::geom2d::{Curve2d, HCurve2d, Line2d};
use occt_geom::{
    BSplineCurve, BSplineSurface, Curve, GeomCurve, HCurve, HSurface, Shape as GeomShape, Surface,
    TrimmedCurve,
};
use occt_gp::precision::{confusion, p_confusion};
use occt_gp::{Dir2d, Pnt, Pnt2d};
use occt_topo::brep::tool;
use occt_topo::top_abs::{Orientation, ShapeEnum};
use occt_topo::top_exp::{self, Explorer};
use occt_topo::top_tools::IndexedDataMapOfShapeListOfShape;
use occt_topo::topods::{self, Builder, Edge, Face, Shape, Shell, Vertex, Wire};

use crate::helpers::{orient_closed_solid_shell, GeomConvertApproxCurve};
use crate::{Error, Result};

/// One section of a guided loft.
#[derive(Clone, Debug)]
pub enum LoftSection {
    /// A closed wire.
    Wire(Wire),
    /// A point: a degenerate first or last section where every guide ends.
    Vertex(Vertex),
}

/// Result of [`loft_with_guides`].
#[derive(Clone, Debug, Default)]
pub struct GuidedLoft {
    /// The solid (when asked for and capped) or the shell of lateral faces.
    pub shape: Shape,
    /// Lateral faces; face `i` lies between guide `order[i]` and guide `order[i + 1]`.
    pub lateral_faces: Vec<Face>,
    /// Guide indices (as given) in the cyclic order of the faces.
    pub guide_order: Vec<usize>,
    /// Cap on the first section, when it is a wire and a solid was asked for.
    pub first_face: Option<Face>,
    /// Cap on the last section, when it is a wire and a solid was asked for.
    pub last_face: Option<Face>,
}

// ---------------------------------------------------------------------------
// Small vector helpers on points.
// ---------------------------------------------------------------------------

#[inline]
fn xyz(p: &Pnt) -> [f64; 3] {
    [p.x(), p.y(), p.z()]
}

#[inline]
fn pnt(a: [f64; 3]) -> Pnt {
    Pnt::new(a[0], a[1], a[2])
}

#[inline]
fn lin_comb(terms: &[(f64, &Pnt)]) -> Pnt {
    let mut a = [0.0; 3];
    for (w, p) in terms {
        a[0] += w * p.x();
        a[1] += w * p.y();
        a[2] += w * p.z();
    }
    pnt(a)
}

fn mid(a: &Pnt, b: &Pnt) -> Pnt {
    lin_comb(&[(0.5, a), (0.5, b)])
}

// ---------------------------------------------------------------------------
// Curves: exact polynomial B-splines on [0, 1].
// ---------------------------------------------------------------------------

/// Maps the knots of `c` affinely onto `[0, 1]`, with exact end values.
fn normalize(c: &mut BSplineCurve) -> Result<()> {
    let k = c.knots().to_vec();
    let (a, b) = (k[0], k[k.len() - 1]);
    if b - a <= 0.0 {
        return Err(Error::Construction(
            "LoftWithGuides: curve with an empty parameter range",
        ));
    }
    let n = k.len();
    let nk: Vec<f64> = k
        .iter()
        .enumerate()
        .map(|(i, &x)| {
            if i == 0 {
                0.0
            } else if i + 1 == n {
                1.0
            } else {
                (x - a) / (b - a)
            }
        })
        .collect();
    c.set_knots(&nk)?;
    Ok(())
}

/// Polynomial B-spline of the curve `c` on `[first, last]`.
///
/// Lines, Bézier and polynomial B-spline curves convert exactly. A curve whose exact form is
/// rational (conics, rational splines) has no polynomial form; it is approximated within `tol`
/// by `GeomConvert_ApproxCurve`, as OCCT's `EdgeToBSpline` (ThruSections, NSections) does for
/// every section edge. The Boolean sum below needs polynomial terms to stay exact.
fn curve_to_polynomial(c: &HCurve, first: f64, last: f64, tol: f64) -> Result<BSplineCurve> {
    let trimmed: HCurve = Arc::new(Curve::Trimmed(TrimmedCurve::new(
        c.clone(),
        first,
        last,
        true,
        false,
    )?));
    let exact = curve_to_bspline_curve(&trimmed, ParameterisationType::TgtThetaOver2).ok();
    if let Some(b) = exact {
        if !b.is_rational() {
            return Ok(b);
        }
        let w = b.weights();
        let w0 = w[0];
        if w.iter().all(|&x| (x - w0).abs() <= 1e-14 * w0.abs()) {
            // Equal weights cancel: the curve is polynomial with the same poles.
            return Ok(BSplineCurve::new(
                b.poles().to_vec(),
                b.knots().to_vec(),
                b.multiplicities().to_vec(),
                b.degree(),
                false,
            )?);
        }
    }
    let appr = GeomConvertApproxCurve::new(&trimmed, tol.min(confusion()), GeomShape::C2, 64, 14)?;
    match appr.curve() {
        Some(b) if appr.has_result() && appr.max_error() <= tol => Ok(b.clone()),
        _ => Err(Error::NotDone(
            "LoftWithGuides: no polynomial approximation of a rational curve within tolerance",
        )),
    }
}

/// The edge's curve as a polynomial B-spline on `[0, 1]`, running along the edge's orientation.
fn edge_curve(edge: &Edge, tol: f64) -> Result<BSplineCurve> {
    let (c, loc, first, last) = tool::curve(edge);
    let c = c.ok_or(Error::NullObject("LoftWithGuides: edge without a 3D curve"))?;
    let mut b = curve_to_polynomial(&c, first, last, tol)?;
    if !loc.is_identity() {
        b.transform(loc.transformation())?;
    }
    if edge.as_shape().orientation() == Orientation::Reversed {
        b.reverse();
    }
    normalize(&mut b)?;
    Ok(b)
}

/// Approximate arc length, used only to share a guide's parameter range among its edges.
fn approx_length(c: &BSplineCurve) -> Result<f64> {
    let n = 64;
    let mut len = 0.0;
    let mut prev = c.d0(0.0)?;
    for i in 1..=n {
        let p = c.d0(i as f64 / n as f64)?;
        len += prev.distance(&p);
        prev = p;
    }
    Ok(len)
}

/// Joins curves end to start into one B-spline on `[0, 1]`; piece `r` gets the parameter span
/// proportional to `spans[r]`. The joints get multiplicity `degree`, so every piece keeps its own
/// geometry and (affinely mapped) parametrization exactly.
fn concat(pieces: &[BSplineCurve], spans: &[f64], tol: f64) -> Result<BSplineCurve> {
    if pieces.len() == 1 {
        return Ok(pieces[0].clone());
    }
    let deg = pieces.iter().map(|c| c.degree()).max().unwrap_or(1);
    let total: f64 = spans.iter().sum();
    let mut poles: Vec<Pnt> = Vec::new();
    let mut knots: Vec<f64> = Vec::new();
    let mut mults: Vec<i32> = Vec::new();
    let mut offset = 0.0;
    for (r, piece) in pieces.iter().enumerate() {
        let mut c = piece.clone();
        c.increase_degree(deg)?;
        let span = spans[r] / total;
        let ck = c.knots();
        let cm = c.multiplicities();
        let cp = c.poles();
        if r == 0 {
            poles.extend_from_slice(cp);
            knots.push(0.0);
            mults.push(cm[0]);
        } else {
            let last = poles.len() - 1;
            if poles[last].distance(&cp[0]) > tol {
                return Err(Error::Construction(
                    "LoftWithGuides: wire edges do not join",
                ));
            }
            poles[last] = mid(&poles[last], &cp[0]);
            poles.extend_from_slice(&cp[1..]);
            mults.push(deg);
        }
        for i in 1..ck.len() - 1 {
            knots.push(offset + ck[i] * span);
            mults.push(cm[i]);
        }
        offset += span;
        if r + 1 == pieces.len() {
            knots.push(1.0);
            mults.push(cm[cm.len() - 1]);
        } else {
            knots.push(offset);
        }
    }
    Ok(BSplineCurve::new(poles, knots, mults, deg, false)?)
}

/// Gives `curves` one degree and one knot vector (all on `[0, 1]`), by degree elevation and knot
/// insertion; the geometry and parametrization of each curve are unchanged.
fn make_compatible(curves: &mut [BSplineCurve]) -> Result<()> {
    let deg = curves.iter().map(|c| c.degree()).max().unwrap_or(1);
    for c in curves.iter_mut() {
        c.increase_degree(deg)?;
    }
    let (uk, um) = knot_union(curves.iter().map(|c| (c.knots(), c.multiplicities())));
    for c in curves.iter_mut() {
        c.insert_knots(&uk, &um, p_confusion(), false)?;
    }
    let n = curves[0].nb_poles();
    if curves.iter().any(|c| c.nb_poles() != n) {
        return Err(Error::Construction(
            "LoftWithGuides: curves could not be made compatible",
        ));
    }
    Ok(())
}

/// Union of knot vectors, keeping for each distinct knot its largest multiplicity.
fn knot_union<'a>(sets: impl Iterator<Item = (&'a [f64], &'a [i32])>) -> (Vec<f64>, Vec<i32>) {
    let mut all: Vec<(f64, i32)> = Vec::new();
    for (k, m) in sets {
        for (x, &mu) in k.iter().zip(m) {
            all.push((*x, mu));
        }
    }
    all.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut uk: Vec<f64> = Vec::new();
    let mut um: Vec<i32> = Vec::new();
    for (x, mu) in all {
        match uk.last() {
            Some(&l) if (x - l).abs() <= p_confusion() => {
                let n = um.len() - 1;
                um[n] = um[n].max(mu);
            }
            _ => {
                uk.push(x);
                um.push(mu);
            }
        }
    }
    (uk, um)
}

/// Closest point of `c` to `p`: dense sampling, then Newton on `(C(u) − P)·C'(u)`.
fn project(c: &BSplineCurve, p: &Pnt) -> Result<(f64, f64)> {
    let n = (8 * c.nb_poles() as usize).max(64);
    let mut best = (0.0, f64::INFINITY);
    for i in 0..=n {
        let u = i as f64 / n as f64;
        let d = c.d0(u)?.distance(p);
        if d < best.1 {
            best = (u, d);
        }
    }
    let mut u = best.0;
    for _ in 0..60 {
        let r = c.d2(u)?;
        let w = [r.p.x() - p.x(), r.p.y() - p.y(), r.p.z() - p.z()];
        let d1 = [r.d1.x(), r.d1.y(), r.d1.z()];
        let d2 = [r.d2.x(), r.d2.y(), r.d2.z()];
        let f = w[0] * d1[0] + w[1] * d1[1] + w[2] * d1[2];
        let fp = d1[0] * d1[0]
            + d1[1] * d1[1]
            + d1[2] * d1[2]
            + w[0] * d2[0]
            + w[1] * d2[1]
            + w[2] * d2[2];
        if fp.abs() < 1e-300 {
            break;
        }
        let nu = (u - f / fp).clamp(0.0, 1.0);
        let step = (nu - u).abs();
        u = nu;
        if step <= 1e-16 {
            break;
        }
    }
    let d = c.d0(u)?.distance(p);
    Ok(if d <= best.1 { (u, d) } else { best })
}

/// Reparametrizes `c` (on `[0, 1]`) so that its parameters `p[k]` become `t[k]`, by splitting it
/// at the interior `p[k]` (knots of multiplicity `degree`) and mapping each piece's knots affinely.
/// The geometry is unchanged; the parametrization is only C0 at the split points.
fn reparametrize_piecewise(c: &mut BSplineCurve, p: &[f64], t: &[f64]) -> Result<()> {
    let deg = c.degree();
    let mut p = p.to_vec();
    for k in 1..p.len() - 1 {
        c.insert_knot(p[k], deg, p_confusion(), false)?;
        // An existing knot within tolerance takes the insertion: the split is where it is.
        let ks = c.knots();
        let mut nearest = ks[0];
        for &x in ks {
            if (x - p[k]).abs() < (nearest - p[k]).abs() {
                nearest = x;
            }
        }
        p[k] = nearest;
    }
    let map = |x: f64| -> f64 {
        let mut k = 0;
        while k + 2 < p.len() && x > p[k + 1] {
            k += 1;
        }
        t[k] + (x - p[k]) * (t[k + 1] - t[k]) / (p[k + 1] - p[k])
    };
    let ks = c.knots().to_vec();
    let n = ks.len();
    let nk: Vec<f64> = ks
        .iter()
        .enumerate()
        .map(|(i, &x)| {
            if i == 0 {
                t[0]
            } else if i + 1 == n {
                t[t.len() - 1]
            } else {
                map(x)
            }
        })
        .collect();
    c.set_knots(&nk)?;
    Ok(())
}

// ---------------------------------------------------------------------------
// Interpolation in the section direction.
// ---------------------------------------------------------------------------

/// Cardinal B-spline interpolation at the section parameters `t_k`: degree `min(3, m − 1)`,
/// interior knots by averaging (Piegl & Tiller eq. 9.8, which satisfies Schoenberg–Whitney), and
/// the inverse collocation matrix, so that `φ_k = Σ_l inv[l][k] N_l`.
struct InterpBasis {
    deg: i32,
    knots: Vec<f64>,
    mults: Vec<i32>,
    inv: Vec<Vec<f64>>,
}

fn basis_values(flat: &[f64], deg: usize, n: usize, u: f64) -> Vec<f64> {
    // Span search (Piegl & Tiller A2.1); u at the end belongs to the last span.
    let mut span = deg;
    if u >= flat[n] {
        span = n - 1;
    } else {
        while span < n - 1 && u >= flat[span + 1] {
            span += 1;
        }
    }
    // Basis functions (A2.2).
    let mut nb = vec![0.0; deg + 1];
    let mut left = vec![0.0; deg + 1];
    let mut right = vec![0.0; deg + 1];
    nb[0] = 1.0;
    for j in 1..=deg {
        left[j] = u - flat[span + 1 - j];
        right[j] = flat[span + j] - u;
        let mut saved = 0.0;
        for r in 0..j {
            let tmp = nb[r] / (right[r + 1] + left[j - r]);
            nb[r] = saved + right[r + 1] * tmp;
            saved = left[j - r] * tmp;
        }
        nb[j] = saved;
    }
    let mut out = vec![0.0; n];
    for j in 0..=deg {
        out[span - deg + j] = nb[j];
    }
    out
}

fn invert(mut a: Vec<Vec<f64>>) -> Result<Vec<Vec<f64>>> {
    let n = a.len();
    let mut inv: Vec<Vec<f64>> = (0..n)
        .map(|i| (0..n).map(|j| if i == j { 1.0 } else { 0.0 }).collect())
        .collect();
    for col in 0..n {
        let piv = (col..n)
            .max_by(|&i, &j| a[i][col].abs().total_cmp(&a[j][col].abs()))
            .unwrap_or(col);
        if a[piv][col].abs() < 1e-12 {
            return Err(Error::Construction(
                "LoftWithGuides: singular section interpolation",
            ));
        }
        a.swap(col, piv);
        inv.swap(col, piv);
        let d = a[col][col];
        for j in 0..n {
            a[col][j] /= d;
            inv[col][j] /= d;
        }
        for i in 0..n {
            if i != col {
                let f = a[i][col];
                if f != 0.0 {
                    for j in 0..n {
                        a[i][j] -= f * a[col][j];
                        inv[i][j] -= f * inv[col][j];
                    }
                }
            }
        }
    }
    Ok(inv)
}

fn interp_basis(t: &[f64]) -> Result<InterpBasis> {
    let m = t.len();
    let q = (m - 1).min(3);
    let mut flat = vec![t[0]; q + 1];
    for j in 1..m - q {
        flat.push(t[j..j + q].iter().sum::<f64>() / q as f64);
    }
    flat.extend(std::iter::repeat_n(t[m - 1], q + 1));
    let colloc: Vec<Vec<f64>> = t.iter().map(|&tk| basis_values(&flat, q, m, tk)).collect();
    let inv = invert(colloc)?;
    let mut knots = Vec::new();
    let mut mults = Vec::new();
    for &x in &flat {
        if knots.last() == Some(&x) {
            *mults.last_mut().unwrap() += 1;
        } else {
            knots.push(x);
            mults.push(1);
        }
    }
    Ok(InterpBasis {
        deg: q as i32,
        knots,
        mults,
        inv,
    })
}

// ---------------------------------------------------------------------------
// Surfaces.
// ---------------------------------------------------------------------------

/// Raises the surfaces to one bidegree and one pair of knot vectors.
fn make_surfaces_compatible(surfs: &mut [BSplineSurface]) -> Result<()> {
    let ud = surfs.iter().map(|s| s.u_degree()).max().unwrap_or(1);
    let vd = surfs.iter().map(|s| s.v_degree()).max().unwrap_or(1);
    for s in surfs.iter_mut() {
        s.increase_degree(ud, vd)?;
    }
    let (uk, um) = knot_union(surfs.iter().map(|s| (s.u_knots(), s.u_multiplicities())));
    let (vk, vm) = knot_union(surfs.iter().map(|s| (s.v_knots(), s.v_multiplicities())));
    for s in surfs.iter_mut() {
        s.insert_u_knots(&uk, &um, p_confusion(), false)?;
        s.insert_v_knots(&vk, &vm, p_confusion(), false)?;
    }
    let (nu, nv) = (surfs[0].nb_u_poles(), surfs[0].nb_v_poles());
    if surfs
        .iter()
        .any(|s| s.nb_u_poles() != nu || s.nb_v_poles() != nv)
    {
        return Err(Error::Construction(
            "LoftWithGuides: surfaces could not be made compatible",
        ));
    }
    Ok(())
}

/// The Boolean-sum surface of one lateral face, `u = s` across (section direction) and
/// `v = t` along the guides. `sections` and the guides must each be compatible, on `[0, 1]`.
fn gordon_surface(
    sections: &[BSplineCurve],
    ga: &BSplineCurve,
    gb: &BSplineCurve,
    basis: &InterpBasis,
) -> Result<BSplineSurface> {
    let m = sections.len();
    let ns = sections[0].nb_poles() as usize;
    let interp = |l: usize, get: &dyn Fn(usize) -> Pnt| -> Pnt {
        let pts: Vec<Pnt> = (0..m).map(get).collect();
        let terms: Vec<(f64, &Pnt)> = (0..m).map(|k| (basis.inv[l][k], &pts[k])).collect();
        lin_comb(&terms)
    };
    // L_sections: the sections interpolated along t.
    let mut p1 = Vec::with_capacity(ns * m);
    for a in 0..ns {
        for l in 0..m {
            p1.push(interp(l, &|k| sections[k].poles()[a]));
        }
    }
    let s1 = BSplineSurface::new(
        &p1,
        m,
        sections[0].knots(),
        &basis.knots,
        sections[0].multiplicities(),
        &basis.mults,
        sections[0].degree(),
        basis.deg,
        false,
        false,
    )?;
    // T: the corners interpolated along t, linear across. Computed with the same expression as
    // the first and last rows of L_sections, so they cancel exactly and the face contains the guides.
    let mut p3 = Vec::with_capacity(2 * m);
    for l in 0..m {
        p3.push(interp(l, &|k| sections[k].poles()[0]));
    }
    for l in 0..m {
        p3.push(interp(l, &|k| sections[k].poles()[ns - 1]));
    }
    let s3 = BSplineSurface::new(
        &p3,
        m,
        &[0.0, 1.0],
        &basis.knots,
        &[2, 2],
        &basis.mults,
        1,
        basis.deg,
        false,
        false,
    )?;
    // L_guides: linear across between the two guides.
    let ng = ga.nb_poles() as usize;
    let mut p2 = Vec::with_capacity(2 * ng);
    p2.extend_from_slice(ga.poles());
    p2.extend_from_slice(gb.poles());
    let s2 = BSplineSurface::new(
        &p2,
        ng,
        &[0.0, 1.0],
        ga.knots(),
        &[2, 2],
        ga.multiplicities(),
        1,
        ga.degree(),
        false,
        false,
    )?;
    let mut surfs = [s1, s2, s3];
    make_surfaces_compatible(&mut surfs)?;
    let poles: Vec<Pnt> = surfs[0]
        .poles()
        .iter()
        .zip(surfs[1].poles())
        .zip(surfs[2].poles())
        .map(|((a, b), c)| lin_comb(&[(1.0, a), (1.0, b), (-1.0, c)]))
        .collect();
    let s = &surfs[0];
    Ok(BSplineSurface::new(
        &poles,
        s.nb_v_poles() as usize,
        s.u_knots(),
        s.v_knots(),
        s.u_multiplicities(),
        s.v_multiplicities(),
        s.u_degree(),
        s.v_degree(),
        false,
        false,
    )?)
}

// ---------------------------------------------------------------------------
// Input analysis.
// ---------------------------------------------------------------------------

/// A closed section: `curves[a]` runs from `verts[a]` to `verts[(a + 1) % n]` on `[0, 1]`.
#[derive(Clone)]
struct Loop {
    verts: Vec<Pnt>,
    vtol: Vec<f64>,
    curves: Vec<BSplineCurve>,
}

impl Loop {
    fn reversed(&self) -> Result<Loop> {
        let n = self.verts.len();
        let verts = (0..n).map(|b| self.verts[(n - b) % n]).collect();
        let vtol = (0..n).map(|b| self.vtol[(n - b) % n]).collect();
        let curves = (0..n)
            .map(|b| {
                let mut c = self.curves[n - 1 - b].clone();
                c.reverse();
                normalize(&mut c).map(|_| c)
            })
            .collect::<Result<Vec<_>>>()?;
        Ok(Loop {
            verts,
            vtol,
            curves,
        })
    }

    /// Area vector (Newell) of a dense polygon on the loop.
    fn area_vector(&self) -> Result<[f64; 3]> {
        let mut pts = Vec::new();
        for c in &self.curves {
            for i in 0..16 {
                pts.push(xyz(&c.d0(i as f64 / 16.0)?));
            }
        }
        let mut a = [0.0; 3];
        for i in 0..pts.len() {
            let p = pts[i];
            let q = pts[(i + 1) % pts.len()];
            a[0] += (p[1] - q[1]) * (p[2] + q[2]);
            a[1] += (p[2] - q[2]) * (p[0] + q[0]);
            a[2] += (p[0] - q[0]) * (p[1] + q[1]);
        }
        Ok([a[0] * 0.5, a[1] * 0.5, a[2] * 0.5])
    }
}

enum Sec {
    Point(Pnt, f64),
    Loop(Loop),
}

fn read_wire(w: &Wire, tol: f64) -> Result<Sec> {
    let mut verts = Vec::new();
    let mut vtol = Vec::new();
    let mut curves = Vec::new();
    let mut degenerate_only = true;
    let mut first_vertex: Option<Vertex> = None;
    let mut exp = WireExplorer::new(w)?;
    while exp.more() {
        let e = exp.current().clone();
        let v = exp.current_vertex().clone();
        if first_vertex.is_none() {
            first_vertex = Some(v.clone());
        }
        if tool::degenerated(&e) {
            exp.next()?;
            continue;
        }
        degenerate_only = false;
        let c = edge_curve(&e, tol)?;
        let p = tool::pnt(&v);
        let vt = tool::tolerance_vertex(&v).max(tol);
        if c.start_point().distance(&p) > vt {
            return Err(Error::Construction(
                "LoftWithGuides: section edge does not start at its vertex",
            ));
        }
        verts.push(p);
        vtol.push(vt);
        curves.push(c);
        exp.next()?;
    }
    if degenerate_only {
        let v = first_vertex.ok_or(Error::NullObject("LoftWithGuides: empty section wire"))?;
        return Ok(Sec::Point(
            tool::pnt(&v),
            tool::tolerance_vertex(&v).max(tol),
        ));
    }
    let n = curves.len();
    let end = curves[n - 1].end_point();
    if end.distance(&verts[0]) > vtol[0] {
        return Err(Error::Construction(
            "LoftWithGuides: section wire is not closed",
        ));
    }
    for a in 0..n - 1 {
        if curves[a].end_point().distance(&verts[a + 1]) > vtol[a + 1] {
            return Err(Error::Construction(
                "LoftWithGuides: section edges do not join",
            ));
        }
    }
    Ok(Sec::Loop(Loop {
        verts,
        vtol,
        curves,
    }))
}

fn read_guide(g: &Shape, tol: f64) -> Result<BSplineCurve> {
    match g.shape_type() {
        ShapeEnum::Edge => edge_curve(&topods::edge(g)?, tol),
        ShapeEnum::Wire => {
            let w = topods::wire(g)?;
            let mut pieces = Vec::new();
            let mut exp = WireExplorer::new(&w)?;
            while exp.more() {
                let e = exp.current().clone();
                if !tool::degenerated(&e) {
                    pieces.push(edge_curve(&e, tol)?);
                }
                exp.next()?;
            }
            if pieces.is_empty() {
                return Err(Error::Construction("LoftWithGuides: empty guide wire"));
            }
            // A guide has no counterpart to pair its edges with, so its edges share the range by
            // length; the sections then fix the parametrization where it matters.
            let spans = pieces
                .iter()
                .map(approx_length)
                .collect::<Result<Vec<_>>>()?;
            let spans: Vec<f64> = spans.iter().map(|&l| l.max(1e-12)).collect();
            concat(&pieces, &spans, tol)
        }
        _ => Err(Error::TypeMismatch(
            "LoftWithGuides: a guide must be an edge or a wire",
        )),
    }
}

/// Where a guide meets a section: the vertex index (0 for a point section) and the guide parameter.
fn locate_on_section(
    g: &BSplineCurve,
    sec: &Sec,
    end: Option<f64>,
) -> Result<Option<(usize, f64)>> {
    match sec {
        Sec::Point(p, vt) => {
            let (u, d) = match end {
                Some(u) => (u, g.d0(u)?.distance(p)),
                None => project(g, p)?,
            };
            Ok((d <= *vt).then_some((0, u)))
        }
        Sec::Loop(lp) => {
            let mut best: Option<(usize, f64, f64)> = None;
            for (a, v) in lp.verts.iter().enumerate() {
                let (u, d) = match end {
                    Some(u) => (u, g.d0(u)?.distance(v)),
                    None => project(g, v)?,
                };
                if d <= lp.vtol[a] && best.is_none_or(|b| d < b.2) {
                    best = Some((a, u, d));
                }
            }
            Ok(best.map(|(a, u, _)| (a, u)))
        }
    }
}

/// Sum over a cyclic index sequence of forward steps; equals `n` when it winds once forward.
fn forward_winding(idx: &[usize], n: usize) -> usize {
    (0..idx.len())
        .map(|i| (idx[(i + 1) % idx.len()] + n - idx[i]) % n)
        .sum()
}

// ---------------------------------------------------------------------------
// Topology.
// ---------------------------------------------------------------------------

fn line2d(p: Pnt2d, d: Dir2d) -> HCurve2d {
    Arc::new(Curve2d::Line(Line2d::from_pnt_dir(p, d)))
}

fn new_edge(c: HCurve, v1: &Vertex, v2: &Vertex, f: f64, l: f64) -> Result<Edge> {
    let bb = Builder;
    let e = bb.make_edge(Some(c), confusion());
    bb.add(e.as_shape(), v1.oriented(Orientation::Forward).as_shape())?;
    bb.add(e.as_shape(), v2.oriented(Orientation::Reversed).as_shape())?;
    bb.range(&e, f, l, false)?;
    Ok(e)
}

fn degenerate_edge(v: &Vertex) -> Result<Edge> {
    let bb = Builder;
    let e = bb.make_edge_empty();
    bb.add(e.as_shape(), v.oriented(Orientation::Forward).as_shape())?;
    bb.add(e.as_shape(), v.oriented(Orientation::Reversed).as_shape())?;
    bb.degenerated(&e, true)?;
    Ok(e)
}

/// `IsSameOriented` (BRepOffsetAPI_ThruSections.cxx): does the face run its first edge against
/// the face of the shell that shares it?
fn is_same_oriented(face: &Face, shell: &Shell) -> bool {
    let explo = Explorer::new(face.as_shape(), ShapeEnum::Edge, ShapeEnum::Shape);
    if !explo.more() {
        return true;
    }
    let edge = explo.current().clone();
    let or1 = edge.orientation();
    let mut ef = IndexedDataMapOfShapeListOfShape::new();
    top_exp::map_shapes_and_ancestors(shell.as_shape(), ShapeEnum::Edge, ShapeEnum::Face, &mut ef);
    let idx = ef.find_index(&edge);
    if idx == 0 {
        return true;
    }
    if let Some(adj) = ef.find_from_index(idx).first() {
        let mut ex = Explorer::new(adj, ShapeEnum::Edge, ShapeEnum::Shape);
        while ex.more() {
            if ex.current().is_same(&edge) {
                return or1 != ex.current().orientation();
            }
            ex.next();
        }
    }
    true
}

fn planar_cap(w: &Wire, tol: f64) -> Result<Face> {
    let pl = find_plane(w.as_shape(), tol)?.ok_or(Error::NotImplemented(
        "LoftWithGuides: cannot cap a non-planar end section; build a shell (solid = false)",
    ))?;
    let hs: HSurface = Arc::new(Surface::Plane(pl));
    let mf = MakeFace::surface_wire(&hs, w, true)?;
    if !mf.is_done() {
        return Err(Error::NotDone("LoftWithGuides: planar cap"));
    }
    Ok(mf.face_result()?.clone())
}

// ---------------------------------------------------------------------------
// The loft.
// ---------------------------------------------------------------------------

/// Lofts through `sections` (closed wires, or vertices at the ends) along `guides` (edges or
/// wires). Every guide must run from the first section to the last through one vertex of each
/// section, within `tol` (or the vertex tolerance when larger); the guides cut each section
/// into the sides of the lateral faces. With two sections each lateral face is a bilinear Coons
/// patch; with more it is a Gordon surface through all sections.
pub fn loft_with_guides(
    sections: &[LoftSection],
    guides: &[Shape],
    solid: bool,
    tol: f64,
) -> Result<GuidedLoft> {
    let m = sections.len();
    if m < 2 {
        return Err(Error::Construction(
            "LoftWithGuides: at least two sections are needed",
        ));
    }
    let ng = guides.len();
    if ng < 2 {
        return Err(Error::Construction(
            "LoftWithGuides: at least two guides are needed",
        ));
    }
    let tol = tol.max(confusion());

    // Sections.
    let mut secs: Vec<Sec> = Vec::with_capacity(m);
    for s in sections {
        secs.push(match s {
            LoftSection::Wire(w) => read_wire(w, tol)?,
            LoftSection::Vertex(v) => Sec::Point(tool::pnt(v), tool::tolerance_vertex(v).max(tol)),
        });
    }
    for (k, s) in secs.iter().enumerate() {
        if matches!(s, Sec::Point(..)) && k != 0 && k + 1 != m {
            return Err(Error::Construction(
                "LoftWithGuides: only the first or last section may be a vertex",
            ));
        }
    }
    let ref_k = secs
        .iter()
        .position(|s| matches!(s, Sec::Loop(_)))
        .ok_or(Error::Construction(
            "LoftWithGuides: at least one section must be a wire",
        ))?;
    let n_edges = match &secs[ref_k] {
        Sec::Loop(l) => l.curves.len(),
        Sec::Point(..) => unreachable!(),
    };
    for s in &secs {
        if let Sec::Loop(l) = s {
            if l.curves.len() != n_edges {
                return Err(Error::Construction(
                    "LoftWithGuides: all sections must have the same number of edges",
                ));
            }
        }
    }
    if ng > n_edges {
        return Err(Error::Construction(
            "LoftWithGuides: more guides than section vertices",
        ));
    }

    // Guides, oriented first section to last.
    let mut gcurves = Vec::with_capacity(ng);
    for g in guides {
        let mut c = read_guide(g, tol)?;
        let fwd = locate_on_section(&c, &secs[0], Some(0.0))?.is_some()
            && locate_on_section(&c, &secs[m - 1], Some(1.0))?.is_some();
        if !fwd {
            c.reverse();
            normalize(&mut c)?;
            let ok = locate_on_section(&c, &secs[0], Some(0.0))?.is_some()
                && locate_on_section(&c, &secs[m - 1], Some(1.0))?.is_some();
            if !ok {
                return Err(Error::Construction(
                    "LoftWithGuides: a guide does not run from a vertex of the first section to a vertex of the last",
                ));
            }
        }
        gcurves.push(c);
    }

    // Where each guide meets each section: hit[j][k] = (vertex index, guide parameter).
    let mut hit = vec![vec![(0usize, 0.0f64); m]; ng];
    for (j, g) in gcurves.iter().enumerate() {
        for k in 0..m {
            let end = if k == 0 {
                Some(0.0)
            } else if k + 1 == m {
                Some(1.0)
            } else {
                None
            };
            hit[j][k] = locate_on_section(g, &secs[k], end)?.ok_or(Error::Construction(
                "LoftWithGuides: a guide misses the vertices of a section",
            ))?;
        }
        for k in 1..m {
            if hit[j][k].1 <= hit[j][k - 1].1 {
                return Err(Error::Construction(
                    "LoftWithGuides: a guide must meet the sections in order",
                ));
            }
        }
    }

    // Cyclic order of the guides on the reference section.
    let mut order: Vec<usize> = (0..ng).collect();
    order.sort_by_key(|&j| hit[j][ref_k].0);
    for w in order.windows(2) {
        if hit[w[0]][ref_k].0 == hit[w[1]][ref_k].0 {
            return Err(Error::Construction(
                "LoftWithGuides: two guides pass through the same vertex",
            ));
        }
    }

    // Orient each section like the reference one, relative to the guides' direction.
    let mean_tangent = |k: usize| -> Result<[f64; 3]> {
        let mut t = [0.0; 3];
        for (j, g) in gcurves.iter().enumerate() {
            let d = g.d1(hit[j][k].1)?.d1;
            let len = d.magnitude().max(1e-300);
            t[0] += d.x() / len;
            t[1] += d.y() / len;
            t[2] += d.z() / len;
        }
        Ok(t)
    };
    let side = |lp: &Loop, k: usize| -> Result<f64> {
        let a = lp.area_vector()?;
        let t = mean_tangent(k)?;
        Ok(a[0] * t[0] + a[1] * t[1] + a[2] * t[2])
    };
    let ref_side = match &secs[ref_k] {
        Sec::Loop(l) => side(l, ref_k)?,
        Sec::Point(..) => unreachable!(),
    };
    let mut flips = vec![false; m];
    for k in 0..m {
        if k == ref_k {
            continue;
        }
        flips[k] = if let Sec::Loop(lp) = &secs[k] {
            let idx: Vec<usize> = order.iter().map(|&j| hit[j][k].0).collect();
            let mut distinct = idx.clone();
            distinct.sort_unstable();
            distinct.dedup();
            if distinct.len() != ng {
                return Err(Error::Construction(
                    "LoftWithGuides: two guides pass through the same vertex",
                ));
            }
            if ng >= 3 {
                if forward_winding(&idx, n_edges) == n_edges {
                    false
                } else {
                    let rev: Vec<usize> = idx.iter().map(|&a| (n_edges - a) % n_edges).collect();
                    if forward_winding(&rev, n_edges) != n_edges {
                        return Err(Error::Construction(
                            "LoftWithGuides: the guides meet the sections in different orders",
                        ));
                    }
                    true
                }
            } else {
                // Two guides are in cyclic order either way: the section's sense about the
                // guides' direction decides.
                (side(lp, k)? * ref_side) < 0.0
            }
        } else {
            false
        };
    }
    for k in 0..m {
        if flips[k] {
            if let Sec::Loop(lp) = &secs[k] {
                let n = lp.verts.len();
                let r = lp.reversed()?;
                for row in hit.iter_mut() {
                    row[k].0 = (n - row[k].0) % n;
                }
                secs[k] = Sec::Loop(r);
            }
        }
    }

    // Common section parameters t_k and guides reparametrized to meet section k at t_k.
    let mut t = vec![0.0; m];
    for k in 0..m {
        t[k] = hit.iter().map(|row| row[k].1).sum::<f64>() / ng as f64;
    }
    t[0] = 0.0;
    t[m - 1] = 1.0;
    for (j, g) in gcurves.iter_mut().enumerate() {
        let p: Vec<f64> = hit[j].iter().map(|h| h.1).collect();
        let mut consistent = true;
        for k in 1..m - 1 {
            let target = match &secs[k] {
                Sec::Loop(lp) => (lp.verts[hit[j][k].0], lp.vtol[hit[j][k].0]),
                Sec::Point(pt, vt) => (*pt, *vt),
            };
            if g.d0(t[k])?.distance(&target.0) > 0.1 * target.1 {
                consistent = false;
            }
        }
        if !consistent {
            reparametrize_piecewise(g, &p, &t)?;
        }
    }
    let basis = interp_basis(&t)?;

    // Faces.
    let bb = Builder;
    let mut verts_first: Vec<Vertex> = Vec::new();
    let mut verts_last: Vec<Vertex> = Vec::new();
    for (k, store) in [(0usize, &mut verts_first), (m - 1, &mut verts_last)] {
        match &secs[k] {
            Sec::Point(p, _) => {
                let mut vtol = confusion();
                for g in &gcurves {
                    let e = if k == 0 {
                        g.start_point()
                    } else {
                        g.end_point()
                    };
                    vtol = vtol.max(e.distance(p) * 1.01);
                }
                let v = bb.make_vertex(p, vtol);
                store.extend(std::iter::repeat_n(v, ng));
            }
            Sec::Loop(_) => {
                for &j in &order {
                    let g = &gcurves[j];
                    let e = if k == 0 {
                        g.start_point()
                    } else {
                        g.end_point()
                    };
                    store.push(bb.make_vertex(&e, confusion()));
                }
            }
        }
    }

    let guide_edges = order
        .iter()
        .enumerate()
        .map(|(i, &j)| {
            let c: HCurve = Arc::new(Curve::BSpline(gcurves[j].clone()));
            new_edge(c, &verts_first[i], &verts_last[i], 0.0, 1.0)
        })
        .collect::<Result<Vec<_>>>()?;

    let dx = Dir2d::new(1.0, 0.0)?;
    let dy = Dir2d::new(0.0, 1.0)?;
    let shell = bb.make_shell();
    let wire_first = bb.make_wire();
    let wire_last = bb.make_wire();
    let mut lateral = Vec::with_capacity(ng);
    for i in 0..ng {
        let i1 = (i + 1) % ng;
        let (ja, jb) = (order[i], order[i1]);
        // Section sides between the two guides.
        let mut sides = Vec::with_capacity(m);
        for (k, sec) in secs.iter().enumerate() {
            sides.push(match sec {
                Sec::Point(p, _) => {
                    BSplineCurve::new(vec![*p, *p], vec![0.0, 1.0], vec![2, 2], 1, false)?
                }
                Sec::Loop(lp) => {
                    let n = lp.curves.len();
                    let (a0, a1) = (hit[ja][k].0, hit[jb][k].0);
                    let count = (a1 + n - a0) % n;
                    let count = if count == 0 { n } else { count };
                    let chain: Vec<BSplineCurve> = (0..count)
                        .map(|r| lp.curves[(a0 + r) % n].clone())
                        .collect();
                    // Uniform spans keep edge-to-edge correspondence between sections whose
                    // sides have the same number of edges.
                    concat(&chain, &vec![1.0; count], tol)?
                }
            });
        }
        make_compatible(&mut sides)?;
        let mut pair = [gcurves[ja].clone(), gcurves[jb].clone()];
        make_compatible(&mut pair)?;
        let surf = gordon_surface(&sides, &pair[0], &pair[1], &basis)?;
        let hs: HSurface = Arc::new(Surface::BSpline(surf.clone()));
        let face = bb.make_face(Some(hs), confusion());

        let end_edge = |k: usize, vs: &[Vertex]| -> Result<Edge> {
            let tv = if k == 0 { 0.0 } else { 1.0 };
            if matches!(secs[k], Sec::Point(..)) {
                degenerate_edge(&vs[i])
            } else {
                let c: HCurve = Arc::new(surf.v_iso_check(tv, true)?);
                new_edge(c, &vs[i], &vs[i1], 0.0, 1.0)
            }
        };
        let bottom = end_edge(0, &verts_first)?;
        let top = end_edge(m - 1, &verts_last)?;
        let left = &guide_edges[i];
        let right = &guide_edges[i1];

        let w = bb.make_wire();
        bb.add(w.as_shape(), bottom.as_shape())?;
        bb.add(w.as_shape(), right.as_shape())?;
        bb.add(w.as_shape(), top.reversed().as_shape())?;
        bb.add(w.as_shape(), left.reversed().as_shape())?;

        bb.update_edge_pcurve_face(
            &bottom,
            Some(line2d(Pnt2d::new(0.0, 0.0), dx)),
            &face,
            confusion(),
        )?;
        bb.range_face(&bottom, &face, 0.0, 1.0)?;
        bb.update_edge_pcurve_face(
            &top,
            Some(line2d(Pnt2d::new(0.0, 1.0), dx)),
            &face,
            confusion(),
        )?;
        bb.range_face(&top, &face, 0.0, 1.0)?;
        bb.update_edge_pcurve_face(
            left,
            Some(line2d(Pnt2d::new(0.0, 0.0), dy)),
            &face,
            confusion(),
        )?;
        bb.range_face(left, &face, 0.0, 1.0)?;
        bb.update_edge_pcurve_face(
            right,
            Some(line2d(Pnt2d::new(1.0, 0.0), dy)),
            &face,
            confusion(),
        )?;
        bb.range_face(right, &face, 0.0, 1.0)?;
        if tool::degenerated(&bottom) {
            bb.range(&bottom, 0.0, 1.0, false)?;
        }
        if tool::degenerated(&top) {
            bb.range(&top, 0.0, 1.0, false)?;
        }

        bb.add(face.as_shape(), w.as_shape())?;
        bb.add(shell.as_shape(), face.as_shape())?;
        if !tool::degenerated(&bottom) {
            bb.add(wire_first.as_shape(), bottom.as_shape())?;
        }
        if !tool::degenerated(&top) {
            bb.add(wire_last.as_shape(), top.as_shape())?;
        }
        lateral.push(face);
    }

    // Recompute edge tolerances against the faces (BRepLib::SameParameter), as ThruSections does.
    let mut explo = Explorer::new(shell.as_shape(), ShapeEnum::Edge, ShapeEnum::Shape);
    while explo.more() {
        let e = topods::edge(explo.current())?;
        if !tool::degenerated(&e) {
            bb.same_range(&e, false)?;
            bb.same_parameter(&e, false)?;
            let tol_e = tool::tolerance_edge(&e);
            same_parameter_edge_ext(&e, tol_e, true)?;
        }
        explo.next();
    }

    let first_is_loop = matches!(secs[0], Sec::Loop(_));
    let last_is_loop = matches!(secs[m - 1], Sec::Loop(_));
    let mut result = GuidedLoft {
        guide_order: order,
        lateral_faces: lateral,
        ..Default::default()
    };
    if !solid {
        result.shape = shell.into_shape();
        return Ok(result);
    }
    for (is_loop, w, slot) in [
        (first_is_loop, &wire_first, &mut result.first_face),
        (last_is_loop, &wire_last, &mut result.last_face),
    ] {
        if !is_loop {
            continue;
        }
        w.as_shape().set_closed(true);
        let mut cap = planar_cap(w, tol)?;
        if !is_same_oriented(&cap, &shell) {
            cap = cap.reversed();
        }
        *slot = Some(cap);
    }
    for f in [&result.first_face, &result.last_face]
        .into_iter()
        .flatten()
    {
        bb.add(shell.as_shape(), f.as_shape())?;
    }
    shell.as_shape().set_closed(true);
    result.shape = orient_closed_solid_shell(shell.as_shape())?;
    Ok(result)
}

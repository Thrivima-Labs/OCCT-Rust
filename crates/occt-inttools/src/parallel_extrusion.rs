//! Exact analytic intersection for two `SurfaceOfExtrusion` faces with parallel extrusion directions.
//!
//! Two surfaces `S1(u1, v1) = C1(u1) + v1 * D1` and `S2(u2, v2) = C2(u2) + v2 * D2` with `D1 || D2`
//! intersect along exact straight lines parallel to `D1` through the 2D crossings of the projected
//! cross-section curves `proj(C1)` and `proj(C2)`. Standard `IntPatch` / `IntPolyh` mesh walking
//! misses crossings when the cross-sections are closely offset (e.g. `1e-6..1e-2` mm) or cross many
//! times. Computing the 2D crossings directly with chord-bounded subdivision + damped 2x2 Newton
//! produces exact 3D lines and exact iso-parametric UV pcurves.

use std::sync::Arc;

use occt_geom::geom2d::{Curve2d, HCurve2d, Line2d, TrimmedCurve2d};
use occt_geom::{
    Curve, GeomAdaptorSurface, GeomCurve, GeomSurface, HCurve, Line, Surface as GeomSurf,
    SurfaceType, TrimmedCurve,
};
use occt_gp::{precision, Ax1, Ax2d, Dir, Dir2d, Pnt, Pnt2d};

use crate::curve::Curve3d;
use crate::error::Result;

type V3 = [f64; 3];
type V2 = [f64; 2];

#[inline]
fn v3(p: (f64, f64, f64)) -> V3 {
    [p.0, p.1, p.2]
}
#[inline]
fn sub3(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
#[inline]
fn add3(a: V3, b: V3) -> V3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}
#[inline]
fn scale3(a: V3, s: f64) -> V3 {
    [a[0] * s, a[1] * s, a[2] * s]
}
#[inline]
fn dot3(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
#[inline]
fn cross3(a: V3, b: V3) -> V3 {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
#[inline]
fn norm3(a: V3) -> f64 {
    dot3(a, a).sqrt()
}

struct ProjFrame {
    o: V3,
    x: V3,
    y: V3,
    z: V3,
}

impl ProjFrame {
    fn new(o: V3, z: V3) -> Self {
        let ref_v = if z[0].abs() < 0.9 {
            [1.0, 0.0, 0.0]
        } else {
            [0.0, 1.0, 0.0]
        };
        let x_raw = cross3(z, ref_v);
        let x = scale3(x_raw, 1.0 / norm3(x_raw));
        let y = cross3(z, x);
        Self { o, x, y, z }
    }

    #[inline]
    fn proj(&self, p: V3) -> V2 {
        let d = sub3(p, self.o);
        [dot3(d, self.x), dot3(d, self.y)]
    }

    #[inline]
    fn proj_vec(&self, v: V3) -> V2 {
        [dot3(v, self.x), dot3(v, self.y)]
    }

    #[inline]
    fn height(&self, p: V3) -> f64 {
        dot3(sub3(p, self.o), self.z)
    }

    #[inline]
    fn unproj(&self, uv: V2, h: f64) -> Pnt {
        let p = add3(
            add3(self.o, scale3(self.x, uv[0])),
            add3(scale3(self.y, uv[1]), scale3(self.z, h)),
        );
        Pnt::new(p[0], p[1], p[2])
    }
}

#[derive(Clone, Copy)]
struct Seg2d {
    u0: f64,
    u1: f64,
    p0: V2,
    p1: V2,
    min_x: f64,
    max_x: f64,
    min_y: f64,
    max_y: f64,
    sag: f64,
}

fn eval_2d(c: &HCurve, frame: &ProjFrame, u: f64) -> Result<V2> {
    Ok(frame.proj(v3(c.value(u)?.coord())))
}

fn eval_d1_2d(c: &HCurve, frame: &ProjFrame, u: f64) -> Result<(V2, V2)> {
    let d = c.d1(u)?;
    Ok((frame.proj(v3(d.p.coord())), frame.proj_vec(v3(d.d1.coord()))))
}

fn sample_curve_2d(c: &HCurve, frame: &ProjFrame, uf: f64, ul: f64) -> Result<Vec<Seg2d>> {
    let mut breaks = vec![uf];
    if let Curve::BSpline(bs) = c.as_ref() {
        for &k in bs.knots() {
            if k > uf + 1e-12 && k < ul - 1e-12 {
                breaks.push(k);
            }
        }
    }
    breaks.push(ul);

    let target_segs = (breaks.len().saturating_sub(1) * 32).max(256);
    let total_du = ul - uf;
    let mut params = Vec::with_capacity(target_segs + 1);
    for w in breaks.windows(2) {
        let n = ((target_segs as f64) * (w[1] - w[0]) / total_du)
            .ceil()
            .max(4.0) as usize;
        for i in 0..n {
            params.push(w[0] + (w[1] - w[0]) * (i as f64) / (n as f64));
        }
    }
    params.push(ul);

    let mut segs = Vec::with_capacity(params.len());
    for w in params.windows(2) {
        let (u0, u1) = (w[0], w[1]);
        let p0 = eval_2d(c, frame, u0)?;
        let p1 = eval_2d(c, frame, u1)?;
        let pm = eval_2d(c, frame, 0.5 * (u0 + u1))?;
        let mid_chord = [0.5 * (p0[0] + p1[0]), 0.5 * (p0[1] + p1[1])];
        let sag = ((pm[0] - mid_chord[0]).hypot(pm[1] - mid_chord[1])) * 4.0 + 1e-9;
        let min_x = p0[0].min(p1[0]).min(pm[0]) - sag;
        let max_x = p0[0].max(p1[0]).max(pm[0]) + sag;
        let min_y = p0[1].min(p1[1]).min(pm[1]) - sag;
        let max_y = p0[1].max(p1[1]).max(pm[1]) + sag;
        segs.push(Seg2d {
            u0,
            u1,
            p0,
            p1,
            min_x,
            max_x,
            min_y,
            max_y,
            sag,
        });
    }
    Ok(segs)
}

fn seg_seg_seed(a: &Seg2d, b: &Seg2d, tol: f64) -> Option<(f64, f64)> {
    let rx = a.p1[0] - a.p0[0];
    let ry = a.p1[1] - a.p0[1];
    let sx = b.p1[0] - b.p0[0];
    let sy = b.p1[1] - b.p0[1];
    let qpx = b.p0[0] - a.p0[0];
    let qpy = b.p0[1] - a.p0[1];
    let den = rx * sy - ry * sx;
    if den.abs() > 1e-18 {
        let t = (qpx * sy - qpy * sx) / den;
        let u = (qpx * ry - qpy * rx) / den;
        if (-0.05..=1.05).contains(&t) && (-0.05..=1.05).contains(&u) {
            let tc = t.clamp(0.0, 1.0);
            let uc = u.clamp(0.0, 1.0);
            return Some((a.u0 + tc * (a.u1 - a.u0), b.u0 + uc * (b.u1 - b.u0)));
        }
    }
    // Closest point between segments a and b
    let rr = rx * rx + ry * ry;
    let ss = sx * sx + sy * sy;
    let rs = rx * sx + ry * sy;
    let r_qp = rx * qpx + ry * qpy;
    let s_qp = sx * qpx + sy * qpy;
    let d_mat = rr * ss - rs * rs;
    let (mut t, mut u) = if d_mat > 1e-24 {
        let t0 = (ss * r_qp - rs * s_qp) / d_mat;
        let u0 = (rs * r_qp - rr * s_qp) / d_mat;
        (t0.clamp(0.0, 1.0), u0.clamp(0.0, 1.0))
    } else {
        (0.5, 0.5)
    };
    // One alternating projection step to get exact clamped closest pair
    if ss > 1e-24 {
        let px = a.p0[0] + t * rx - b.p0[0];
        let py = a.p0[1] + t * ry - b.p0[1];
        u = ((px * sx + py * sy) / ss).clamp(0.0, 1.0);
    }
    if rr > 1e-24 {
        let qx = b.p0[0] + u * sx - a.p0[0];
        let qy = b.p0[1] + u * sy - a.p0[1];
        t = ((qx * rx + qy * ry) / rr).clamp(0.0, 1.0);
    }
    let dx = (a.p0[0] + t * rx) - (b.p0[0] + u * sx);
    let dy = (a.p0[1] + t * ry) - (b.p0[1] + u * sy);
    if dx.hypot(dy) <= a.sag + b.sag + tol {
        Some((a.u0 + t * (a.u1 - a.u0), b.u0 + u * (b.u1 - b.u0)))
    } else {
        None
    }
}

fn wrap_param(u: f64, lo: f64, hi: f64, period: Option<f64>) -> f64 {
    if let Some(p) = period {
        if p > 0.0 {
            let mut r = lo + (u - lo).rem_euclid(p);
            if r > hi {
                r -= p;
            }
            return r;
        }
    }
    u
}

fn param_dist(a: f64, b: f64, period: Option<f64>) -> f64 {
    let mut d = (a - b).abs();
    if let Some(p) = period {
        if p > 0.0 {
            d = d.rem_euclid(p);
            if d > 0.5 * p {
                d = p - d;
            }
        }
    }
    d
}

#[allow(clippy::too_many_arguments)]
fn refine_crossing(
    c1: &HCurve,
    c2: &HCurve,
    frame: &ProjFrame,
    mut u1: f64,
    mut u2: f64,
    u1f: f64,
    u1l: f64,
    u2f: f64,
    u2l: f64,
    p1: Option<f64>,
    p2: Option<f64>,
    max_step1: f64,
    max_step2: f64,
) -> Result<Option<(f64, f64, f64)>> {
    let eps_u1 = 1e-9 * (u1l - u1f).max(1.0);
    let eps_u2 = 1e-9 * (u2l - u2f).max(1.0);
    let mut best_err = f64::MAX;

    for _ in 0..40 {
        let (pt1, d1) = eval_d1_2d(c1, frame, u1)?;
        let (pt2, d2) = eval_d1_2d(c2, frame, u2)?;
        let fx = pt1[0] - pt2[0];
        let fy = pt1[1] - pt2[1];
        let err = fx.hypot(fy);
        best_err = err;
        // Solve [d1, -d2] * [du1, du2]^T = -[fx, fy]^T
        let det = -d1[0] * d2[1] + d1[1] * d2[0];
        let scale = d1[0].hypot(d1[1]) * d2[0].hypot(d2[1]);
        if scale <= 1e-24 || det.abs() <= 1e-14 * scale {
            break;
        }
        let mut du1 = (fx * d2[1] - fy * d2[0]) / det;
        let mut du2 = (-d1[0] * fy + d1[1] * fx) / det;
        if err <= 1e-13 && du1.abs() <= 1e-11 && du2.abs() <= 1e-11 {
            break;
        }
        let r1 = du1.abs() / max_step1;
        let r2 = du2.abs() / max_step2;
        let r_max = r1.max(r2);
        if r_max > 1.0 {
            du1 /= r_max;
            du2 /= r_max;
        }

        let mut alpha = 1.0;
        let mut accepted = false;
        for _ in 0..12 {
            let nu1 = wrap_param(u1 + alpha * du1, u1f, u1l, p1);
            let nu2 = wrap_param(u2 + alpha * du2, u2f, u2l, p2);
            if p1.is_none() && (nu1 < u1f - eps_u1 || nu1 > u1l + eps_u1) {
                alpha *= 0.5;
                continue;
            }
            if p2.is_none() && (nu2 < u2f - eps_u2 || nu2 > u2l + eps_u2) {
                alpha *= 0.5;
                continue;
            }
            let npt1 = eval_2d(c1, frame, nu1.clamp(u1f, u1l))?;
            let npt2 = eval_2d(c2, frame, nu2.clamp(u2f, u2l))?;
            let nerr = (npt1[0] - npt2[0]).hypot(npt1[1] - npt2[1]);
            if nerr < err || nerr <= 1e-13 {
                u1 = nu1;
                u2 = nu2;
                best_err = nerr;
                accepted = true;
                break;
            }
            alpha *= 0.5;
        }
        if !accepted {
            break;
        }
    }

    if best_err > 1e-11 {
        return Ok(None);
    }
    u1 = wrap_param(u1, u1f, u1l, p1);
    u2 = wrap_param(u2, u2f, u2l, p2);
    if u1 < u1f - eps_u1 || u1 > u1l + eps_u1 || u2 < u2f - eps_u2 || u2 > u2l + eps_u2 {
        return Ok(None);
    }
    let u1 = u1.clamp(u1f, u1l);
    let u2 = u2.clamp(u2f, u2l);
    let (_, d1) = eval_d1_2d(c1, frame, u1)?;
    let (_, d2) = eval_d1_2d(c2, frame, u2)?;
    let sin_th = (d1[0] * d2[1] - d1[1] * d2[0]).abs()
        / (d1[0].hypot(d1[1]) * d2[0].hypot(d2[1])).max(1e-30);
    Ok(Some((u1, u2, sin_th)))
}

/// Closest point distance from 2D point `pt` to curve `c` near parameter `u_guess`.
fn dist_to_curve_near(
    c: &HCurve,
    frame: &ProjFrame,
    pt: V2,
    mut u: f64,
    lo: f64,
    hi: f64,
    period: Option<f64>,
) -> Result<f64> {
    for _ in 0..8 {
        let (p, d) = eval_d1_2d(c, frame, u)?;
        let dd = d[0] * d[0] + d[1] * d[1];
        if dd <= 1e-24 {
            break;
        }
        let du = ((pt[0] - p[0]) * d[0] + (pt[1] - p[1]) * d[1]) / dd;
        let nu = wrap_param(u + du, lo, hi, period);
        u = if period.is_some() {
            nu
        } else {
            nu.clamp(lo, hi)
        };
        if du.abs() < 1e-12 {
            break;
        }
    }
    let p = eval_2d(c, frame, u.clamp(lo, hi))?;
    Ok((pt[0] - p[0]).hypot(pt[1] - p[1]))
}

pub(crate) fn applies(t1: SurfaceType, t2: SurfaceType) -> bool {
    t1 == SurfaceType::SurfaceOfExtrusion && t2 == SurfaceType::SurfaceOfExtrusion
}

/// Computes exact straight-line sections between two parallel `SurfaceOfExtrusion` faces.
/// Returns `Ok(None)` if the extrusion directions are not parallel or if the cross-sections
/// coincide over an interval (falling back to general `FaceFace`).
#[allow(clippy::too_many_arguments)]
pub(crate) fn intersect(
    hs1: &GeomAdaptorSurface,
    b1: (f64, f64, f64, f64),
    hs2: &GeomAdaptorSurface,
    b2: (f64, f64, f64, f64),
    tol: f64,
    approx1: bool,
    approx2: bool,
) -> Result<Option<Vec<Curve3d>>> {
    let (Some(gs1), Some(gs2)) = (hs1.surface(), hs2.surface()) else {
        return Ok(None);
    };
    let (GeomSurf::LinearExtrusion(ext1), GeomSurf::LinearExtrusion(ext2)) =
        (gs1.as_ref(), gs2.as_ref())
    else {
        return Ok(None);
    };

    let d1 = v3(ext1.direction().coord());
    let d2 = v3(ext2.direction().coord());
    if norm3(cross3(d1, d2)) > precision::angular() {
        return Ok(None);
    }
    let sg = if dot3(d1, d2) >= 0.0 { 1.0 } else { -1.0 };

    let (u1f, u1l, v1f, v1l) = b1;
    let (u2f, u2l, v2f, v2l) = b2;
    if !(u1f.is_finite()
        && u1l.is_finite()
        && v1f.is_finite()
        && v1l.is_finite()
        && u2f.is_finite()
        && u2l.is_finite()
        && v2f.is_finite()
        && v2l.is_finite())
    {
        return Ok(None);
    }
    if u1l <= u1f || u2l <= u2f {
        return Ok(None);
    }

    let c1 = ext1.basis_curve();
    let c2 = ext2.basis_curve();
    let p1 = if c1.is_periodic() {
        c1.period().ok()
    } else {
        None
    };
    let p2 = if c2.is_periodic() {
        c2.period().ok()
    } else {
        None
    };

    let o = v3(c1.value(0.5 * (u1f + u1l))?.coord());
    let frame = ProjFrame::new(o, d1);

    let segs1 = sample_curve_2d(c1, &frame, u1f, u1l)?;
    let segs2 = sample_curve_2d(c2, &frame, u2f, u2l)?;

    // Sweep-and-prune along X to find candidate segment pairs.
    let mut order2: Vec<usize> = (0..segs2.len()).collect();
    order2.sort_by(|&i, &j| segs2[i].min_x.total_cmp(&segs2[j].min_x));

    let pad = tol.max(1e-7);
    let mut roots: Vec<(f64, f64, f64)> = Vec::new();
    let mut max_step_du1 = 0.0f64;
    let mut max_step_du2 = 0.0f64;
    for s in &segs1 {
        max_step_du1 = max_step_du1.max(s.u1 - s.u0);
    }
    for s in &segs2 {
        max_step_du2 = max_step_du2.max(s.u1 - s.u0);
    }

    // Check if the entire curve1 lies within `tol` of curve2 (coincident faces -> fall back).
    let mut all_coincident = true;
    let check_step = (segs1.len() / 32).max(1);
    for (idx, s1) in segs1.iter().enumerate().step_by(check_step) {
        let _ = idx;
        let pt = s1.p0;
        let mut best = f64::MAX;
        for s2 in &segs2 {
            if pt[0] < s2.min_x - pad
                || pt[0] > s2.max_x + pad
                || pt[1] < s2.min_y - pad
                || pt[1] > s2.max_y + pad
            {
                continue;
            }
            let d = dist_to_curve_near(c2, &frame, pt, 0.5 * (s2.u0 + s2.u1), u2f, u2l, p2)?;
            best = best.min(d);
            if best <= tol {
                break;
            }
        }
        if best > tol {
            all_coincident = false;
            break;
        }
    }
    if all_coincident {
        return Ok(None);
    }

    for s1 in &segs1 {
        let a_min_x = s1.min_x - pad;
        let a_max_x = s1.max_x + pad;
        let a_min_y = s1.min_y - pad;
        let a_max_y = s1.max_y + pad;
        for &j in &order2 {
            let s2 = &segs2[j];
            if s2.min_x > a_max_x {
                break;
            }
            if s2.max_x < a_min_x || s2.max_y < a_min_y || s2.min_y > a_max_y {
                continue;
            }
            let Some((u1_seed, u2_seed)) = seg_seg_seed(s1, s2, pad) else {
                continue;
            };
            if let Some((u1_r, u2_r, sin_th)) = refine_crossing(
                c1,
                c2,
                &frame,
                u1_seed,
                u2_seed,
                u1f,
                u1l,
                u2f,
                u2l,
                p1,
                p2,
                (s1.u1 - s1.u0).max(max_step_du1) * 2.0,
                (s2.u1 - s2.u0).max(max_step_du2) * 2.0,
            )? {
                let dup_tol1 = 1e-5 * (u1l - u1f).max(1.0);
                let dup_tol2 = 1e-5 * (u2l - u2f).max(1.0);
                let is_dup = roots.iter().any(|&(ru1, ru2, _)| {
                    param_dist(ru1, u1_r, p1) < dup_tol1 && param_dist(ru2, u2_r, p2) < dup_tol2
                });
                if !is_dup {
                    roots.push((u1_r, u2_r, sin_th));
                }
            }
        }
    }

    // Verify no root is inside a partial coincident overlap (fall back if so).
    let probe_step1 = 1e-2 * (u1l - u1f) / (segs1.len().max(16) as f64) * 16.0;
    for &(u1_r, u2_r, sin_th) in &roots {
        if sin_th < 1e-10 {
            let mut both_close = true;
            for sgn in [-1.0, 1.0] {
                let up = wrap_param(u1_r + sgn * probe_step1, u1f, u1l, p1);
                if p1.is_none() && (up < u1f || up > u1l) {
                    both_close = false;
                    break;
                }
                let pt = eval_2d(c1, &frame, up.clamp(u1f, u1l))?;
                let d = dist_to_curve_near(c2, &frame, pt, u2_r, u2f, u2l, p2)?;
                if d > tol {
                    both_close = false;
                    break;
                }
            }
            if both_close {
                return Ok(None);
            }
        }
    }

    let z_dir = Dir::new(d1[0], d1[1], d1[2])?;
    let mut curves = Vec::with_capacity(roots.len());
    for (u1_r, u2_r, _) in roots {
        let pt1 = v3(c1.value(u1_r)?.coord());
        let pt2 = v3(c2.value(u2_r)?.coord());
        let uv1 = frame.proj(pt1);
        let uv2 = frame.proj(pt2);
        let uv_mid = [0.5 * (uv1[0] + uv2[0]), 0.5 * (uv1[1] + uv2[1])];
        let h1 = frame.height(pt1);
        let h2 = frame.height(pt2);

        let t1_lo = h1 + v1f.min(v1l);
        let t1_hi = h1 + v1f.max(v1l);
        let t2_a = h2 + sg * v2f;
        let t2_b = h2 + sg * v2l;
        let t2_lo = t2_a.min(t2_b);
        let t2_hi = t2_a.max(t2_b);

        let t_lo = t1_lo.max(t2_lo);
        let t_hi = t1_hi.min(t2_hi);
        let len = t_hi - t_lo;
        if len <= tol {
            continue;
        }

        let p0 = frame.unproj(uv_mid, t_lo);
        let line3d: HCurve = Arc::new(Curve::Line(Line::new(Ax1::new(p0, z_dir))));
        let c3d: HCurve = Arc::new(Curve::Trimmed(TrimmedCurve::new(
            line3d, 0.0, len, true, true,
        )?));

        let pc1: Option<HCurve2d> = if approx1 {
            let l2d: HCurve2d = Arc::new(Curve2d::Line(Line2d::new(Ax2d::new(
                Pnt2d::new(u1_r, t_lo - h1),
                Dir2d::new(0.0, 1.0)?,
            ))));
            Some(Arc::new(Curve2d::Trimmed(TrimmedCurve2d::new(
                l2d, 0.0, len, true, true,
            )?)))
        } else {
            None
        };

        let pc2: Option<HCurve2d> = if approx2 {
            let l2d: HCurve2d = Arc::new(Curve2d::Line(Line2d::new(Ax2d::new(
                Pnt2d::new(u2_r, sg * (t_lo - h2)),
                Dir2d::new(0.0, sg)?,
            ))));
            Some(Arc::new(Curve2d::Trimmed(TrimmedCurve2d::new(
                l2d, 0.0, len, true, true,
            )?)))
        } else {
            None
        };

        curves.push(Curve3d::new(Some(c3d), pc1, pc2, 0.0, 0.0));
    }

    Ok(Some(curves))
}

/// Exact 2D-projected intersection of a curve (e.g. a BSpline/Bezier edge) against a
/// `Surface::LinearExtrusion` face.
///
/// Any 3D point `C_e(t)` lies on `S(u, v) = C_s(u) + v * D` iff `proj_D(C_e(t)) == proj_D(C_s(u))`
/// and `v = height_D(C_e(t)) - height_D(C_s(u))` lies within the face's UV domain. Solving the 2D
/// crossing with the same 1e-13 Newton solver as `parallel_extrusion::intersect` guarantees that
/// Edge-Face vertices agree with Face-Face parallel-extrusion curves to 1e-12 even at very shallow
/// (`1e-5` rad) crossing angles.
///
/// Returns `Ok(None)` when the curve is parallel to `D`, coincident/partially-coincident with the
/// extrusion profile, or passes within `10 * tol` without a clean crossing (so the caller falls
/// back to general `BeanFaceIntersector`).
#[allow(clippy::too_many_arguments)]
pub(crate) fn intersect_edge_extrusion(
    c_edge: &HCurve,
    t_range: (f64, f64),
    face: &occt_topo::Face,
    hs: &GeomAdaptorSurface,
    b_surf: (f64, f64, f64, f64),
    tol: f64,
    ctx: &mut crate::context::Context,
) -> Result<Option<Vec<f64>>> {
    let Some(gs) = hs.surface() else {
        return Ok(None);
    };
    let GeomSurf::LinearExtrusion(ext) = gs.as_ref() else {
        return Ok(None);
    };

    let (tf, tl) = t_range;
    let (uf, ul, vf, vl) = b_surf;
    if !(tf.is_finite()
        && tl.is_finite()
        && uf.is_finite()
        && ul.is_finite()
        && vf.is_finite()
        && vl.is_finite())
        || tl <= tf
        || ul <= uf
    {
        return Ok(None);
    }

    let d_extr = v3(ext.direction().coord());
    let c_surf = ext.basis_curve();
    let pe = if c_edge.is_periodic() {
        c_edge.period().ok()
    } else {
        None
    };
    let ps = if c_surf.is_periodic() {
        c_surf.period().ok()
    } else {
        None
    };

    let o = v3(c_surf.value(0.5 * (uf + ul))?.coord());
    let frame = ProjFrame::new(o, d_extr);

    let segs_e = sample_curve_2d(c_edge, &frame, tf, tl)?;
    let segs_s = sample_curve_2d(c_surf, &frame, uf, ul)?;

    // Reject if the projected edge is degenerate (edge parallel to extrusion direction).
    let mut e_span = 0.0f64;
    for s in &segs_e {
        e_span += (s.p1[0] - s.p0[0]).hypot(s.p1[1] - s.p0[1]);
    }
    if e_span <= 10.0 * tol {
        return Ok(None);
    }

    let pad = tol.max(1e-7);

    // Check if the entire edge projects onto the extrusion profile (coincident -> fallback).
    let mut all_coincident = true;
    let check_step = (segs_e.len() / 32).max(1);
    for se in segs_e.iter().step_by(check_step) {
        let pt = se.p0;
        let mut best = f64::MAX;
        for ss in &segs_s {
            if pt[0] < ss.min_x - pad
                || pt[0] > ss.max_x + pad
                || pt[1] < ss.min_y - pad
                || pt[1] > ss.max_y + pad
            {
                continue;
            }
            let d = dist_to_curve_near(c_surf, &frame, pt, 0.5 * (ss.u0 + ss.u1), uf, ul, ps)?;
            best = best.min(d);
            if best <= tol {
                break;
            }
        }
        if best > tol {
            all_coincident = false;
            break;
        }
    }
    if all_coincident {
        return Ok(None);
    }

    let mut order_s: Vec<usize> = (0..segs_s.len()).collect();
    order_s.sort_by(|&i, &j| segs_s[i].min_x.total_cmp(&segs_s[j].min_x));

    let mut max_step_e = 0.0f64;
    let mut max_step_s = 0.0f64;
    for s in &segs_e {
        max_step_e = max_step_e.max(s.u1 - s.u0);
    }
    for s in &segs_s {
        max_step_s = max_step_s.max(s.u1 - s.u0);
    }

    let mut roots: Vec<(f64, f64, f64)> = Vec::new();
    let mut had_close_unsolved = false;

    for se in &segs_e {
        let a_min_x = se.min_x - pad;
        let a_max_x = se.max_x + pad;
        let a_min_y = se.min_y - pad;
        let a_max_y = se.max_y + pad;
        for &j in &order_s {
            let ss = &segs_s[j];
            if ss.min_x > a_max_x {
                break;
            }
            if ss.max_x < a_min_x || ss.max_y < a_min_y || ss.min_y > a_max_y {
                continue;
            }
            let Some((ue_seed, us_seed)) = seg_seg_seed(se, ss, pad) else {
                continue;
            };
            if let Some((ue_r, us_r, sin_th)) = refine_crossing(
                c_edge,
                c_surf,
                &frame,
                ue_seed,
                us_seed,
                tf,
                tl,
                uf,
                ul,
                pe,
                ps,
                (se.u1 - se.u0).max(max_step_e) * 2.0,
                (ss.u1 - ss.u0).max(max_step_s) * 2.0,
            )? {
                let dup_tol_e = 1e-5 * (tl - tf).max(1.0);
                let dup_tol_s = 1e-5 * (ul - uf).max(1.0);
                let is_dup = roots.iter().any(|&(re, rs, _)| {
                    param_dist(re, ue_r, pe) < dup_tol_e && param_dist(rs, us_r, ps) < dup_tol_s
                });
                if !is_dup {
                    roots.push((ue_r, us_r, sin_th));
                }
            } else {
                // Check if this pair actually touches within tolerance without crossing (tangent graze).
                let p_e = eval_2d(c_edge, &frame, ue_seed.clamp(tf, tl))?;
                let d_near = dist_to_curve_near(c_surf, &frame, p_e, us_seed, uf, ul, ps)?;
                if d_near <= 2.0 * tol {
                    had_close_unsolved = true;
                }
            }
        }
    }

    if roots.is_empty() {
        if had_close_unsolved {
            return Ok(None);
        }
        return Ok(Some(Vec::new()));
    }

    // Reject partial coincidence along an interval.
    let probe_step = 1e-2 * (tl - tf) / (segs_e.len().max(16) as f64) * 16.0;
    for &(ue_r, us_r, sin_th) in &roots {
        if sin_th < 1e-10 {
            let mut both_close = true;
            for sgn in [-1.0, 1.0] {
                let up = wrap_param(ue_r + sgn * probe_step, tf, tl, pe);
                if pe.is_none() && (up < tf || up > tl) {
                    both_close = false;
                    break;
                }
                let pt = eval_2d(c_edge, &frame, up.clamp(tf, tl))?;
                let d = dist_to_curve_near(c_surf, &frame, pt, us_r, uf, ul, ps)?;
                if d > tol {
                    both_close = false;
                    break;
                }
            }
            if both_close {
                return Ok(None);
            }
        }
    }

    // Filter roots to those whose 3D point lies in/on the face.
    let mut out = Vec::with_capacity(roots.len());
    for (ue_r, us_r, _) in roots {
        let pt_e = v3(c_edge.value(ue_r)?.coord());
        let pt_s = v3(c_surf.value(us_r)?.coord());
        let v_s = frame.height(pt_e) - frame.height(pt_s);
        let v_lo = vf.min(vl) - tol;
        let v_hi = vf.max(vl) + tol;
        if v_s < v_lo || v_s > v_hi {
            continue;
        }
        let v_clamped = v_s.clamp(vf.min(vl), vf.max(vl));
        let p_surf = ext.value(us_r, v_clamped)?;
        let p_edge = c_edge.value(ue_r)?;
        if p_edge.distance(&p_surf) > tol.max(1e-6) {
            continue;
        }
        if ctx.is_point_in_on_face(face, &Pnt2d::new(us_r, v_clamped))? {
            out.push(ue_r);
        }
    }
    out.sort_by(|a, b| a.total_cmp(b));
    Ok(Some(out))
}

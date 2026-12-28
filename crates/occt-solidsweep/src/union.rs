//! Stage 3: the union of two swept cells sharing faces (as built by `general_cells`), assembled
//! by selecting the exterior faces of each solid and splitting only the faces that genuinely cross
//! the other solid along exact traced surface–surface intersection curves, then certified against
//! the independent slice quadrature of [`crate::slice`].

use crate::error::{cons, Result, SweepError};
use crate::sheetcurve::solve4;
use crate::tool::{FaceGeom, Tool};
use crate::v3::*;
use occt_approx::Interpolator;
use occt_bopds::boptools::AlgoTools;
use occt_bop::BuilderFace;
use occt_classify::brep_class3d::SolidClassifier;
use occt_classify::fclass2d::FClass2d;
use occt_geom::geom2d::{BSplineCurve2d, Curve2d, GeomCurve2d, HCurve2d};
use occt_geom::{BSplineCurve, Curve, GeomCurve, HCurve};
use occt_gp::{Pnt, Pnt2d};
use occt_topo::brep::tool as bt;
use occt_topo::top_exp::{first_vertex, last_vertex, Explorer};
use occt_topo::{Builder, Edge, Face, IndexedMapOfShape, Orientation, Shape, ShapeEnum, State, Vertex};
use std::sync::Arc;

pub(crate) type Y4 = [f64; 4];

fn add4(a: Y4, b: Y4) -> Y4 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2], a[3] + b[3]]
}

fn mul4(a: Y4, s: f64) -> Y4 {
    [a[0] * s, a[1] * s, a[2] * s, a[3] * s]
}

fn dot4(a: Y4, b: Y4) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3]
}

pub(crate) fn eval_ss(ga: &FaceGeom, gb: &FaceGeom, y: Y4) -> (V3, [Y4; 3], V3, V3, V3) {
    let (pa, au, av) = ga.d1(y[0], y[1]);
    let (pb, bu, bv) = gb.d1(y[2], y[3]);
    let r = sub(pa, pb);
    let mut j = [[0.0; 4]; 3];
    for (k, row) in j.iter_mut().enumerate() {
        *row = [au[k], av[k], -bu[k], -bv[k]];
    }
    (r, j, pa, au, av)
}

pub(crate) fn null4(j: &[Y4; 3]) -> Y4 {
    let minor = |skip: usize| -> f64 {
        let cols: Vec<usize> = (0..4).filter(|&c| c != skip).collect();
        let row = |r: usize| [j[r][cols[0]], j[r][cols[1]], j[r][cols[2]]];
        dot(row(0), cross(row(1), row(2)))
    };
    [minor(0), -minor(1), minor(2), -minor(3)]
}

pub(crate) fn correct_ss(
    ga: &FaceGeom,
    gb: &FaceGeom,
    y0: Y4,
    extra: &dyn Fn(Y4) -> (f64, Y4),
    tol: f64,
) -> Option<Y4> {
    let mut y = y0;
    let mut best = f64::INFINITY;
    let mut stall = 0;
    for _ in 0..60 {
        let (r, j, _, _, _) = eval_ss(ga, gb, y);
        let (re, je) = extra(y);
        let rn = norm(r) + re.abs();
        if !rn.is_finite() {
            return None;
        }
        if rn <= tol {
            return Some(y);
        }
        if rn < 0.5 * best {
            stall = 0;
        } else {
            stall += 1;
            if stall > 6 {
                return None;
            }
        }
        best = best.min(rn);
        let dy = solve4([j[0], j[1], j[2], je], [-r[0], -r[1], -r[2], -re])?;
        y = add4(y, dy);
    }
    None
}

fn in_face(fg: &FaceGeom, u: f64, v: f64) -> bool {
    let [u0, u1, v0, v1] = fg.ub;
    let m = 1e-9 * ((u1 - u0).abs() + (v1 - v0).abs());
    u >= u0 - m && u <= u1 + m && v >= v0 - m && v <= v1 + m && fg.inside(u, v)
}

/// Closest point on `fg` to `p`, started from a coarse UV grid, refined by damped 2D Newton.
pub(crate) fn project_on_face(fg: &FaceGeom, p: V3) -> Option<([f64; 2], f64)> {
    let [u0, u1, v0, v1] = fg.ub;
    let n = 16;
    let mut best = (f64::INFINITY, [0.5 * (u0 + u1), 0.5 * (v0 + v1)]);
    for i in 0..=n {
        let u = u0 + (u1 - u0) * i as f64 / n as f64;
        for j in 0..=n {
            let v = v0 + (v1 - v0) * j as f64 / n as f64;
            let q = fg.point(u, v);
            let d = norm(sub(q, p));
            if d < best.0 {
                best = (d, [u, v]);
            }
        }
    }
    let mut uv = best.1;
    for _ in 0..40 {
        let d2 = fg.d2(uv[0], uv[1]);
        let r = sub(d2.p, p);
        let g0 = dot(r, d2.su);
        let g1 = dot(r, d2.sv);
        let h00 = dot(d2.su, d2.su) + dot(r, d2.suu);
        let h01 = dot(d2.su, d2.sv) + dot(r, d2.suv);
        let h11 = dot(d2.sv, d2.sv) + dot(r, d2.svv);
        let det = h00 * h11 - h01 * h01;
        if !det.is_finite() || det.abs() < 1e-300 {
            break;
        }
        let du = -(h11 * g0 - h01 * g1) / det;
        let dv = -(-h01 * g0 + h00 * g1) / det;
        let cur_d = norm(r);
        let mut alpha = 1.0;
        let mut moved = false;
        for _ in 0..10 {
            let nu = (uv[0] + alpha * du).clamp(u0, u1);
            let nv = (uv[1] + alpha * dv).clamp(v0, v1);
            let nd = norm(sub(fg.point(nu, nv), p));
            if nd < cur_d {
                uv = [nu, nv];
                moved = true;
                break;
            }
            alpha *= 0.5;
        }
        if !moved || du.hypot(dv) <= 1e-14 * (1.0 + uv[0].abs() + uv[1].abs()) {
            break;
        }
    }
    let d = norm(sub(fg.point(uv[0], uv[1]), p));
    d.is_finite().then_some((uv, d))
}

/// A traced surface–surface intersection curve between `fa` (in body 0) and `fb` (in body 1).
pub(crate) struct SSCurve {
    pub(crate) fa: usize,
    pub(crate) fb: usize,
    pub(crate) nodes: Vec<Y4>,
    pub(crate) arc_len: Vec<f64>,
    pub(crate) closed: bool,
}

impl SSCurve {
    pub(crate) fn total_len(&self) -> f64 {
        *self.arc_len.last().unwrap_or(&0.0)
    }
}

/// Trace the intersection curve of `ga` and `gb` through `seed` both ways until it leaves either
/// face or closes into a loop.
fn trace_ss(
    ga: &FaceGeom,
    gb: &FaceGeom,
    fa: usize,
    fb: usize,
    seed: Y4,
    scale: f64,
) -> Result<Option<SSCurve>> {
    trace_ss_guarded(ga, gb, fa, fb, seed, scale, &|_| true, &|_| true)
}

/// Trace the intersection curve of `ga` and `gb` through `seed` both ways while both face points
/// stay inside their faces and satisfy `ok_a` / `ok_b`.
#[allow(clippy::too_many_arguments)]
pub(crate) fn trace_ss_guarded(
    ga: &FaceGeom,
    gb: &FaceGeom,
    fa: usize,
    fb: usize,
    seed: Y4,
    scale: f64,
    ok_a: &dyn Fn([f64; 2]) -> bool,
    ok_b: &dyn Fn([f64; 2]) -> bool,
) -> Result<Option<SSCurve>> {
    let tol = 1e-12 * scale;
    let (_, j0, _, _, _) = eval_ss(ga, gb, seed);
    let n0 = null4(&j0);
    let hold = |c: Y4, y0: Y4| move |y: Y4| (dot4(c, y) - dot4(c, y0), c);
    let Some(start) = correct_ss(ga, gb, seed, &hold(n0, seed), tol) else {
        return Ok(None);
    };
    if !in_face(ga, start[0], start[1])
        || !in_face(gb, start[2], start[3])
        || !ok_a([start[0], start[1]])
        || !ok_b([start[2], start[3]])
    {
        return Ok(None);
    }
    let tangent = |y: Y4, along: Y4| -> Option<Y4> {
        let (_, j, _, au, av) = eval_ss(ga, gb, y);
        let n = null4(&j);
        let sp = norm(add(mul(au, n[0]), mul(av, n[1])));
        if !sp.is_finite() || sp <= 0.0 {
            return None;
        }
        let t = mul4(n, 1.0 / sp);
        Some(if dot4(t, along) < 0.0 {
            mul4(t, -1.0)
        } else {
            t
        })
    };
    let Some(t_start) = tangent(start, n0) else {
        return Ok(None);
    };
    let alive = |y: Y4| {
        in_face(ga, y[0], y[1])
            && in_face(gb, y[2], y[3])
            && ok_a([y[0], y[1]])
            && ok_b([y[2], y[3]])
    };
    let hmax = 0.02 * scale;
    let hmin = 1e-9 * scale;
    let p_start = ga.point(start[0], start[1]);
    let mut halves: Vec<Vec<Y4>> = Vec::new();
    let mut closed = false;
    for dir in [1.0, -1.0] {
        let mut out: Vec<Y4> = Vec::new();
        let mut y = start;
        let mut t = mul4(t_start, dir);
        let mut h = 0.005 * scale;
        let step = |y: Y4, t: Y4, h: f64| -> Option<Y4> {
            let yp = add4(y, mul4(t, h));
            correct_ss(ga, gb, yp, &hold(t, yp), tol)
        };
        loop {
            if out.len() > 20_000 {
                return Err(SweepError::Envelope(
                    "a surface intersection curve between swept cells does not end".into(),
                ));
            }
            let Some(yn) = step(y, t, h) else {
                h *= 0.5;
                if h < hmin {
                    // stopped at a tangent singularity or boundary limit
                    break;
                }
                continue;
            };
            let Some(tn) = tangent(yn, t) else {
                h *= 0.5;
                if h < hmin {
                    break;
                }
                continue;
            };
            let p_cur = ga.point(y[0], y[1]);
            let p_nxt = ga.point(yn[0], yn[1]);
            let d3 = norm(sub(p_nxt, p_cur));
            let (_, _, _, au0, av0) = eval_ss(ga, gb, y);
            let (_, _, _, au1, av1) = eval_ss(ga, gb, yn);
            let v0 = unit(add(mul(au0, t[0]), mul(av0, t[1])));
            let v1 = unit(add(mul(au1, tn[0]), mul(av1, tn[1])));
            if (dot(v0, v1) < occt_libm::cos(0.05f64) || d3 > 1.5 * h) && h > hmin {
                h *= 0.5;
                continue;
            }
            if !alive(yn) {
                let (mut lo, mut hi) = (0.0, h);
                let mut last = y;
                for _ in 0..60 {
                    let m = 0.5 * (lo + hi);
                    match step(y, t, m) {
                        Some(ym) if alive(ym) => {
                            lo = m;
                            last = ym;
                        }
                        Some(_) => hi = m,
                        None => hi = m,
                    }
                    if hi - lo <= 1e-14 * scale {
                        break;
                    }
                }
                out.push(last);
                break;
            }
            if out.len() > 4 && norm(sub(p_nxt, p_start)) < 0.5 * h {
                closed = true;
                out.push(start);
                break;
            }
            out.push(yn);
            y = yn;
            t = tn;
            h = (1.5 * h).min(hmax);
        }
        halves.push(out);
        if closed {
            break;
        }
    }
    let mut nodes: Vec<Y4> = if closed {
        let mut v = vec![start];
        v.extend(halves[0].iter().copied());
        v
    } else {
        let mut v: Vec<Y4> = halves[1].iter().rev().copied().collect();
        v.push(start);
        v.extend(halves[0].iter().copied());
        v
    };
    nodes.dedup_by(|a, b| {
        norm(sub(ga.point(a[0], a[1]), ga.point(b[0], b[1]))) <= 1e-12 * scale
    });
    if nodes.len() < 2 {
        return Ok(None);
    }
    let mut arc_len = vec![0.0];
    for w in nodes.windows(2) {
        let d = norm(sub(
            ga.point(w[0][0], w[0][1]),
            ga.point(w[1][0], w[1][1]),
        ));
        arc_len.push(*arc_len.last().unwrap() + d);
    }
    if *arc_len.last().unwrap() <= 1e-9 * scale {
        return Ok(None);
    }
    Ok(Some(SSCurve {
        fa,
        fb,
        nodes,
        arc_len,
        closed,
    }))
}

pub(crate) struct FittedSS {
    pub(crate) c3: BSplineCurve,
    pub(crate) c2_a: BSplineCurve2d,
    pub(crate) c2_b: BSplineCurve2d,
    pub(crate) len: f64,
    pub(crate) err: f64,
}

/// Fit `c` directly from its traced exact nodes, inserting exact midpoints only on spans whose
/// midpoint error exceeds `tol`.
pub(crate) fn fit_ss(
    ga: &FaceGeom,
    gb: &FaceGeom,
    c: &SSCurve,
    scale: f64,
    end_uv_a: [Option<[f64; 2]>; 2],
    end_uv_b: [Option<[f64; 2]>; 2],
) -> Result<FittedSS> {
    let tol = 1e-7 * scale;
    let mut pts: Vec<Y4> = c.nodes.clone();
    for _round in 0..8 {
        let mut s = vec![0.0];
        for w in pts.windows(2) {
            let d = norm(sub(
                ga.point(w[0][0], w[0][1]),
                ga.point(w[1][0], w[1][1]),
            ));
            s.push(*s.last().unwrap() + d);
        }
        let len = *s.last().unwrap();
        let p3: Vec<V3> = pts.iter().map(|y| ga.point(y[0], y[1])).collect();
        let uva: Vec<[f64; 2]> = pts.iter().map(|y| [y[0], y[1]]).collect();
        let uvb: Vec<[f64; 2]> = pts.iter().map(|y| [y[2], y[3]]).collect();
        let r3 = Interpolator::<3>::with_parameters(&p3, &s, c.closed, 1e-15)
            .ok()
            .and_then(|mut it| {
                it.perform().ok()?;
                it.result().cloned()
            })
            .ok_or_else(|| SweepError::Construction("3D intersection spline".into()))?;
        let ra = Interpolator::<2>::with_parameters(&uva, &s, false, 1e-15)
            .ok()
            .and_then(|mut it| {
                it.perform().ok()?;
                it.result().cloned()
            })
            .ok_or_else(|| SweepError::Construction("2D intersection spline A".into()))?;
        let rb = Interpolator::<2>::with_parameters(&uvb, &s, false, 1e-15)
            .ok()
            .and_then(|mut it| {
                it.perform().ok()?;
                it.result().cloned()
            })
            .ok_or_else(|| SweepError::Construction("2D intersection spline B".into()))?;
        let c3 = BSplineCurve::new(
            r3.poles.iter().map(|p| Pnt::new(p[0], p[1], p[2])).collect(),
            r3.knots.clone(),
            r3.mults.clone(),
            r3.degree,
            c.closed,
        )
        .map_err(cons("cell intersection curve"))?;
        let c2_a = BSplineCurve2d::new(
            ra.poles.iter().map(|p| Pnt2d::new(p[0], p[1])).collect(),
            ra.knots.clone(),
            ra.mults.clone(),
            ra.degree,
            false,
        )
        .map_err(cons("cell intersection pcurve"))?;
        let c2_b = BSplineCurve2d::new(
            rb.poles.iter().map(|p| Pnt2d::new(p[0], p[1])).collect(),
            rb.knots.clone(),
            rb.mults.clone(),
            rb.degree,
            false,
        )
        .map_err(cons("cell intersection pcurve"))?;
        let mut err = 0.0f64;
        let mut refined = Vec::with_capacity(pts.len() * 2);
        refined.push(pts[0]);
        for k in 0..pts.len() - 1 {
            let sm = 0.5 * (s[k] + s[k + 1]);
            let y0 = mul4(add4(pts[k], pts[k + 1]), 0.5);
            let p0 = ga.point(pts[k][0], pts[k][1]);
            let p1 = ga.point(pts[k + 1][0], pts[k + 1][1]);
            let ch = sub(p1, p0);
            let chlen = norm(ch);
            let ym = if chlen > 0.0 {
                let cu = mul(ch, 1.0 / chlen);
                let pt = mul(add(p0, p1), 0.5);
                let extra = |y: Y4| -> (f64, Y4) {
                    let (p, su, sv) = ga.d1(y[0], y[1]);
                    (dot(sub(p, pt), cu), [dot(su, cu), dot(sv, cu), 0.0, 0.0])
                };
                correct_ss(ga, gb, y0, &extra, 1e-13 * scale).unwrap_or(y0)
            } else {
                y0
            };
            let pm = ga.point(ym[0], ym[1]);
            let q3 = from_pnt(&c3.value(sm).map_err(cons("cell intersection curve"))?);
            let q2a = c2_a.value(sm).map_err(cons("cell intersection pcurve"))?;
            let q2b = c2_b.value(sm).map_err(cons("cell intersection pcurve"))?;
            let qa = ga.point(q2a.x(), q2a.y());
            let qb = gb.point(q2b.x(), q2b.y());
            let e = norm(sub(q3, pm))
                .max(norm(sub(qa, pm)))
                .max(norm(sub(qb, pm)));
            err = err.max(e);
            if e > tol && chlen > 1e-11 * scale {
                refined.push(ym);
            }
            refined.push(pts[k + 1]);
        }
        if std::env::var_os("OCCT_SWEEP_DEBUG").is_some() {
            eprintln!(
                "  fit_ss A F{} x B F{}: pts={} err={err:.2e} tol={tol:.2e}",
                c.fa,
                c.fb,
                pts.len()
            );
        }
        if err.is_finite() && err <= tol {
            // Pin 2D pcurve ends onto exact boundary-edge UVs when the endpoint was snapped onto
            // a face boundary edge, smoothly blending the small UV offset over a short end margin
            // so the 2D wire of each split face closes to machine precision.
            let blend_pcurve = |orig_uv: &[[f64; 2]],
                                orig_c2: BSplineCurve2d,
                                g: &FaceGeom,
                                ends: [Option<[f64; 2]>; 2],
                                err_out: &mut f64|
             -> Result<BSplineCurve2d> {
                let d0 = ends[0].map(|t| [t[0] - orig_uv[0][0], t[1] - orig_uv[0][1]]);
                let d1 = ends[1].map(|t| {
                    let last = *orig_uv.last().unwrap();
                    [t[0] - last[0], t[1] - last[1]]
                });
                let need0 = d0.is_some_and(|d| d[0].hypot(d[1]) > 1e-12);
                let need1 = d1.is_some_and(|d| d[0].hypot(d[1]) > 1e-12);
                if !need0 && !need1 {
                    return Ok(orig_c2);
                }
                let blend = (0.002 * len).max(1e-9 * scale);
                let mut uv_pin: Vec<[f64; 2]> = Vec::with_capacity(orig_uv.len());
                for (k, &uv) in orig_uv.iter().enumerate() {
                    let mut p = uv;
                    if let Some(d) = d0.filter(|_| need0) {
                        let sk = s[k];
                        if sk < blend {
                            let w = 1.0 - sk / blend;
                            let w2 = w * w;
                            p[0] += d[0] * w2;
                            p[1] += d[1] * w2;
                        }
                    }
                    if let Some(d) = d1.filter(|_| need1) {
                        let sk = len - s[k];
                        if sk < blend {
                            let w = 1.0 - sk / blend;
                            let w2 = w * w;
                            p[0] += d[0] * w2;
                            p[1] += d[1] * w2;
                        }
                    }
                    uv_pin.push(p);
                }
                if let Some(t) = ends[0] {
                    uv_pin[0] = t;
                }
                if let Some(t) = ends[1] {
                    *uv_pin.last_mut().unwrap() = t;
                }
                let r = Interpolator::<2>::with_parameters(&uv_pin, &s, false, 1e-15)
                    .ok()
                    .and_then(|mut it| {
                        it.perform().ok()?;
                        it.result().cloned()
                    })
                    .ok_or_else(|| SweepError::Construction("pinned 2D intersection spline".into()))?;
                let c2 = BSplineCurve2d::new(
                    r.poles.iter().map(|p| Pnt2d::new(p[0], p[1])).collect(),
                    r.knots.clone(),
                    r.mults.clone(),
                    r.degree,
                    false,
                )
                .map_err(cons("pinned intersection pcurve"))?;
                // Re-measure max 3D discrepancy between c3 and g(c2).
                for k in 0..s.len() {
                    let mut check_s = |sk: f64| -> Result<()> {
                        let q3 = from_pnt(&c3.value(sk).map_err(cons("cell intersection curve"))?);
                        let q2 = c2.value(sk).map_err(cons("pinned intersection pcurve"))?;
                        let qg = g.point(q2.x(), q2.y());
                        *err_out = (*err_out).max(norm(sub(q3, qg)));
                        Ok(())
                    };
                    check_s(s[k])?;
                    if k + 1 < s.len() {
                        check_s(0.5 * (s[k] + s[k + 1]))?;
                    }
                }
                Ok(c2)
            };
            let mut final_err = err;
            let c2_a = blend_pcurve(&uva, c2_a, ga, end_uv_a, &mut final_err)?;
            let c2_b = blend_pcurve(&uvb, c2_b, gb, end_uv_b, &mut final_err)?;
            return Ok(FittedSS {
                c3,
                c2_a,
                c2_b,
                len,
                err: final_err,
            });
        }
        if refined.len() == pts.len() || refined.len() > 8192 {
            break;
        }
        pts = refined;
    }
    Err(SweepError::Accuracy(
        "a surface intersection curve between cells could not be fitted within tolerance".into(),
    ))
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum FaceRole {
    SharedSame,
    SharedOpposite,
    Out,
    In,
    Partial,
}

fn face_bbox(fg: &FaceGeom) -> [f64; 6] {
    let [u0, u1, v0, v1] = fg.ub;
    let mut b = [
        f64::INFINITY,
        f64::INFINITY,
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::NEG_INFINITY,
        f64::NEG_INFINITY,
    ];
    let n = 12;
    for i in 0..=n {
        let u = u0 + (u1 - u0) * i as f64 / n as f64;
        for j in 0..=n {
            let v = v0 + (v1 - v0) * j as f64 / n as f64;
            let p = fg.point(u, v);
            for k in 0..3 {
                b[k] = b[k].min(p[k]);
                b[3 + k] = b[3 + k].max(p[k]);
            }
        }
    }
    b
}

fn bboxes_overlap(a: [f64; 6], b: [f64; 6], pad: f64) -> bool {
    (0..3).all(|k| a[k] <= b[3 + k] + pad && b[k] <= a[3 + k] + pad)
}

/// Closest parameter `t` on edge `ei` of `tl` to point `p`, and the distance.
pub(crate) fn project_on_edge(tl: &Tool, ei: usize, p: V3) -> (f64, f64) {
    let eg = &tl.edges[ei];
    let n = 64;
    let mut best_t = eg.t0;
    let mut best_d = f64::INFINITY;
    for k in 0..=n {
        let t = eg.t0 + (eg.t1 - eg.t0) * k as f64 / n as f64;
        let d = norm(sub(eg.point(t), p));
        if d < best_d {
            best_d = d;
            best_t = t;
        }
    }
    let (lo, hi) = (eg.t0.min(eg.t1), eg.t0.max(eg.t1));
    let mut t = best_t;
    for _ in 0..40 {
        let (q, dq) = eg.d1(t);
        let den = dot(dq, dq);
        if den <= 0.0 || !den.is_finite() {
            break;
        }
        let step = dot(sub(p, q), dq) / den;
        let nt = (t + step).clamp(lo, hi);
        if norm(sub(eg.point(nt), p)) < norm(sub(q, p)) {
            t = nt;
        } else {
            break;
        }
        if step.abs() <= 1e-14 * (1.0 + t.abs()) {
            break;
        }
    }
    (t, norm(sub(eg.point(t), p)))
}

/// Classify a face against solid `cls` using interior points; returns `Some(true)` if outside,
/// `Some(false)` if inside, `None` if no clear interior point was found.
fn face_is_outside(fg: &FaceGeom, face: &Face, cls: &mut SolidClassifier, scale: f64) -> Result<Option<bool>> {
    let fcls = FClass2d::new(face, 1e-9).map_err(cons("face classifier"))?;
    let (u0, u1, v0, v1) = occt_bnd::brep_bnd_lib::uv_bounds(face).map_err(cons("face bounds"))?;
    let mut n_in = 0usize;
    let mut n_out = 0usize;
    for n in [7usize, 17, 35] {
        for i in 0..n {
            let u = u0 + (u1 - u0) * (i as f64 + 0.5) / n as f64;
            for j in 0..n {
                let v = v0 + (v1 - v0) * (j as f64 + 0.5) / n as f64;
                if !matches!(fcls.perform(&Pnt2d::new(u, v), true), Ok(State::In)) {
                    continue;
                }
                let p = fg.point(u, v);
                cls.perform(&pnt(p), 1e-7 * scale)
                    .map_err(cons("classifier"))?;
                match cls.state() {
                    State::In => n_in += 1,
                    State::Out => n_out += 1,
                    _ => {}
                }
            }
        }
        if n_in + n_out >= 3 {
            break;
        }
    }
    if n_out > 0 && n_in == 0 {
        Ok(Some(true))
    } else if n_in > 0 && n_out == 0 {
        Ok(Some(false))
    } else if n_out > n_in && n_out >= 3 {
        Ok(Some(true))
    } else if n_in > n_out && n_in >= 3 {
        Ok(Some(false))
    } else {
        Ok(None)
    }
}

/// Unite two valid closed solids `a` and `b` (built by `general_cells`, sharing cut sheets) by
/// selecting their exterior faces and splitting only the crossing faces along exact traced
/// intersection curves; certified independently by slice quadrature along `slice_dir`.
pub(crate) fn union_cells(a: &Shape, b: &Shape, slice_dir: V3) -> Result<Shape> {
    let tl_a = Tool::new(a)?;
    let tl_b = Tool::new(b)?;
    let scale = tl_a.scale.max(tl_b.scale);
    let mut cls_a = SolidClassifier::new(a).map_err(cons("classifier"))?;
    let mut cls_b = SolidClassifier::new(b).map_err(cons("classifier"))?;

    // 1. Classify every face of A and B.
    let mut map_a = IndexedMapOfShape::new();
    for fg in &tl_a.faces {
        map_a.add(fg.face.as_shape());
    }
    let mut map_b = IndexedMapOfShape::new();
    for fg in &tl_b.faces {
        map_b.add(fg.face.as_shape());
    }

    type FaceGrid = Vec<([f64; 2], State)>;
    let classify_all = |tl: &Tool,
                        other_map: &IndexedMapOfShape,
                        other_cls: &mut SolidClassifier|
     -> Result<(Vec<FaceRole>, Vec<FaceGrid>)> {
        let mut roles = Vec::with_capacity(tl.faces.len());
        let mut grids = Vec::with_capacity(tl.faces.len());
        let g = 16usize;
        for fg in &tl.faces {
            let k = other_map.find_index(fg.face.as_shape());
            if k > 0 {
                let role = if other_map.find_key(k).orientation() == fg.face.as_shape().orientation()
                {
                    FaceRole::SharedSame
                } else {
                    FaceRole::SharedOpposite
                };
                roles.push(role);
                grids.push(Vec::new());
                continue;
            }
            let [u0, u1, v0, v1] = fg.ub;
            let mut states = Vec::with_capacity(g * g);
            let (mut n_in, mut n_out) = (0usize, 0usize);
            for i in 0..g {
                let u = u0 + (u1 - u0) * (i as f64 + 0.5) / g as f64;
                for j in 0..g {
                    let v = v0 + (v1 - v0) * (j as f64 + 0.5) / g as f64;
                    let st = if fg.inside(u, v) {
                        let p = fg.point(u, v);
                        other_cls
                            .perform(&pnt(p), 1e-7 * scale)
                            .map_err(cons("classifier"))?;
                        match other_cls.state() {
                            State::In => {
                                n_in += 1;
                                State::In
                            }
                            State::Out => {
                                n_out += 1;
                                State::Out
                            }
                            s => s,
                        }
                    } else {
                        State::Unknown
                    };
                    states.push(([u, v], st));
                }
            }
            let role = match (n_in > 0, n_out > 0) {
                (true, true) => FaceRole::Partial,
                (false, true) => FaceRole::Out,
                (true, false) => FaceRole::In,
                (false, false) => {
                    return Err(SweepError::Envelope(
                        "a face of a swept cell could not be classified against its neighbour"
                            .into(),
                    ))
                }
            };
            roles.push(role);
            grids.push(states);
        }
        Ok((roles, grids))
    };

    let (roles_a, grids_a) = classify_all(&tl_a, &map_b, &mut cls_b)?;
    let (roles_b, _grids_b) = classify_all(&tl_b, &map_a, &mut cls_a)?;

    let debug = std::env::var_os("OCCT_SWEEP_DEBUG").is_some();
    if debug {
        eprintln!("union_cells: roles_a = {roles_a:?}");
        eprintln!("union_cells: roles_b = {roles_b:?}");
    }

    let bboxes_a: Vec<[f64; 6]> = tl_a.faces.iter().map(face_bbox).collect();
    let bboxes_b: Vec<[f64; 6]> = tl_b.faces.iter().map(face_bbox).collect();

    // 2. Trace intersection curves between Partial faces of A and Partial faces of B.
    let g = 16usize;
    let mut curves: Vec<SSCurve> = Vec::new();
    for fa in 0..tl_a.faces.len() {
        if roles_a[fa] != FaceRole::Partial {
            continue;
        }
        let ga = &tl_a.faces[fa];
        let grid = &grids_a[fa];
        // find boundary crossing points on fa where cls_b transitions between In and Out
        let mut xpts: Vec<([f64; 2], V3)> = Vec::new();
        for i in 0..g {
            for j in 0..g {
                let (uv0, s0) = grid[i * g + j];
                if !matches!(s0, State::In | State::Out) {
                    continue;
                }
                for (ni, nj) in [(i + 1, j), (i, j + 1)] {
                    if ni >= g || nj >= g {
                        continue;
                    }
                    let (uv1, s1) = grid[ni * g + nj];
                    if !matches!(s1, State::In | State::Out) || s0 == s1 {
                        continue;
                    }
                    let (mut a0, mut a1) = (uv0, uv1);
                    for _ in 0..24 {
                        let m = [0.5 * (a0[0] + a1[0]), 0.5 * (a0[1] + a1[1])];
                        let p = ga.point(m[0], m[1]);
                        cls_b
                            .perform(&pnt(p), 1e-8 * scale)
                            .map_err(cons("classifier"))?;
                        if cls_b.state() == s0 {
                            a0 = m;
                        } else {
                            a1 = m;
                        }
                    }
                    let uv = [0.5 * (a0[0] + a1[0]), 0.5 * (a0[1] + a1[1])];
                    xpts.push((uv, ga.point(uv[0], uv[1])));
                }
            }
        }
        for fb in 0..tl_b.faces.len() {
            if roles_b[fb] != FaceRole::Partial {
                continue;
            }
            if !bboxes_overlap(bboxes_a[fa], bboxes_b[fb], 1e-3 * scale) {
                continue;
            }
            let gb = &tl_b.faces[fb];
            for &(uva, pa) in &xpts {
                // skip if already covered by a traced curve on (fa, fb)
                let covered = curves.iter().any(|c| {
                    c.fa == fa
                        && c.fb == fb
                        && c.nodes
                            .iter()
                            .any(|y| norm(sub(ga.point(y[0], y[1]), pa)) <= 0.02 * scale)
                });
                if covered {
                    continue;
                }
                let Some((uvb, d)) = project_on_face(gb, pa) else {
                    continue;
                };
                if d > 1e-2 * scale || !in_face(gb, uvb[0], uvb[1]) {
                    continue;
                }
                let seed = [uva[0], uva[1], uvb[0], uvb[1]];
                if let Some(c) = trace_ss(ga, gb, fa, fb, seed, scale)? {
                    if debug {
                        let y0 = c.nodes[0];
                        let y1 = *c.nodes.last().unwrap();
                        let p0 = ga.point(y0[0], y0[1]);
                        let p1 = ga.point(y1[0], y1[1]);
                        eprintln!(
                            "union_cells: traced A F{fa} x B F{fb}: {} nodes, len {:.4}, closed {}, y0 {y0:?} y1 {y1:?}, p0 {p0:?} p1 {p1:?}",
                            c.nodes.len(),
                            c.total_len(),
                            c.closed
                        );
                    }
                    curves.push(c);
                }
            }
        }
    }

    if curves.is_empty()
        && (roles_a.contains(&FaceRole::Partial) || roles_b.contains(&FaceRole::Partial))
    {
        return Err(SweepError::Envelope(
            "could not trace the intersection curve between crossing faces of the swept cells"
                .into(),
        ));
    }

    // 3. Build shared intersection edges + split boundary edges where curves terminate.
    let bld = Builder;
    let mut emap_a = IndexedMapOfShape::new();
    for eg in &tl_a.edges {
        emap_a.add(eg.edge.as_shape());
    }
    let mut emap_b = IndexedMapOfShape::new();
    for eg in &tl_b.edges {
        emap_b.add(eg.edge.as_shape());
    }
    // existing vertices of A and B (to reuse when an intersection curve ends at one)
    let mut existing_verts: Vec<(V3, Vertex)> = Vec::new();
    for sh in [a, b] {
        let mut vx = Explorer::find(sh, ShapeEnum::Vertex);
        while vx.more() {
            let v = Vertex::from_shape_unchecked(vx.current().clone());
            let p = from_pnt(&bt::pnt(&v));
            if !existing_verts
                .iter()
                .any(|(_, ev)| ev.as_shape().is_same(v.as_shape()))
            {
                existing_verts.push((p, v));
            }
            vx.next();
        }
    }
    let mut cuts_a: Vec<Vec<(f64, Vertex)>> = vec![Vec::new(); tl_a.edges.len()];
    let mut cuts_b: Vec<Vec<(f64, Vertex)>> = vec![Vec::new(); tl_b.edges.len()];
    let mut edges_on_a: Vec<Vec<Edge>> = vec![Vec::new(); tl_a.faces.len()];
    let mut edges_on_b: Vec<Vec<Edge>> = vec![Vec::new(); tl_b.faces.len()];
    let mut max_tol = 1e-6 * scale;
    let v_snap = 1e-4 * scale;

    // Collect edges belonging to each face so we know which edges can be cut by a curve endpoint.
    let face_edges = |tl: &Tool, emap: &IndexedMapOfShape| -> Vec<Vec<usize>> {
        tl.faces
            .iter()
            .map(|fg| {
                let mut list = Vec::new();
                let mut ex = Explorer::find(fg.face.as_shape(), ShapeEnum::Edge);
                while ex.more() {
                    let k = emap.find_index(ex.current());
                    if k > 0 && !tl.edges[k - 1].degenerate && !list.contains(&(k - 1)) {
                        list.push(k - 1);
                    }
                    ex.next();
                }
                list
            })
            .collect()
    };
    let fe_a = face_edges(&tl_a, &emap_a);
    let fe_b = face_edges(&tl_b, &emap_b);

    let edge_uv_on_face = |e: &Edge, f: &Face, t: f64| -> Option<[f64; 2]> {
        let f_fwd = Face::from_shape_unchecked(f.as_shape().oriented(Orientation::Forward));
        let (pc_opt, _, _, _) = bt::curve_on_surface(e, &f_fwd);
        let c2 = pc_opt?;
        let p = c2.value(t).ok()?;
        Some([p.x(), p.y()])
    };

    let vert_uv_on_face = |tl: &Tool, fi: usize, v: &Vertex, hint: [f64; 2]| -> Option<[f64; 2]> {
        let f = &tl.faces[fi].face;
        let mut best: Option<(f64, [f64; 2])> = None;
        let mut ex = Explorer::find(f.as_shape(), ShapeEnum::Edge);
        while ex.more() {
            let e = Edge::from_shape_unchecked(ex.current().clone());
            let mut e_fwd = e.clone();
            e_fwd.set_orientation(Orientation::Forward);
            let va = first_vertex(&e_fwd, false);
            let vz = last_vertex(&e_fwd, false);
            let (ta, tb) = bt::range(&e_fwd);
            for (vv, t) in [(&va, ta), (&vz, tb)] {
                if vv.as_shape().is_same(v.as_shape()) {
                    if let Some(uv) = edge_uv_on_face(&e_fwd, f, t) {
                        let d = (uv[0] - hint[0]).hypot(uv[1] - hint[1]);
                        if best.is_none_or(|b| d < b.0) {
                            best = Some((d, uv));
                        }
                    }
                }
            }
            ex.next();
        }
        best.map(|b| b.1)
    };

    type ResolvedEnd = (Vertex, Option<[f64; 2]>, Option<[f64; 2]>);
    let mut resolve_end = |p: V3,
                           fa: usize,
                           fb: usize,
                           hint_a: [f64; 2],
                           hint_b: [f64; 2],
                           tol: &mut f64|
     -> Result<ResolvedEnd> {
        // First check if it lands on an existing vertex of fa or fb.
        let mut best_v: Option<(f64, Vertex)> = None;
        for (vp, v) in &existing_verts {
            let d = norm(sub(*vp, p));
            if d <= v_snap && best_v.as_ref().is_none_or(|b| d < b.0) {
                best_v = Some((d, v.clone()));
            }
        }
        let snapped = best_v.is_some();
        let v = if let Some((d, v)) = best_v {
            if debug {
                eprintln!("  end {p:?} snapped to existing vertex (d={d:.2e})");
            }
            *tol = (*tol).max(2.0 * d);
            v
        } else {
            let v: Vertex = occt_brepbuilder::MakeVertex::new(&pnt(p));
            existing_verts.push((p, v.clone()));
            v
        };
        let mut uv_a: Option<[f64; 2]> = if snapped {
            vert_uv_on_face(&tl_a, fa, &v, hint_a)
        } else {
            None
        };
        let mut uv_b: Option<[f64; 2]> = if snapped {
            vert_uv_on_face(&tl_b, fb, &v, hint_b)
        } else {
            None
        };
        // Record split on any boundary edge of fa or fb that passes through `p` strictly inside.
        let vp = from_pnt(&bt::pnt(&v));
        for &ei in &fe_a[fa] {
            let (t, d) = project_on_edge(&tl_a, ei, vp);
            let eg = &tl_a.edges[ei];
            let span = (eg.t1 - eg.t0).abs();
            if d <= v_snap && t > eg.t0 + 1e-6 * span && t < eg.t1 - 1e-6 * span {
                cuts_a[ei].push((t, v.clone()));
                *tol = (*tol).max(2.0 * d);
                if uv_a.is_none() {
                    let mut e_fwd = eg.edge.clone();
                    e_fwd.set_orientation(Orientation::Forward);
                    uv_a = edge_uv_on_face(&e_fwd, &tl_a.faces[fa].face, t);
                }
                if debug {
                    eprintln!("  cut A edge {ei} at t={t:.6} (d={d:.2e}) uv_a={uv_a:?}");
                }
            }
        }
        for &ei in &fe_b[fb] {
            let (t, d) = project_on_edge(&tl_b, ei, vp);
            let eg = &tl_b.edges[ei];
            let span = (eg.t1 - eg.t0).abs();
            if d <= v_snap && t > eg.t0 + 1e-6 * span && t < eg.t1 - 1e-6 * span {
                cuts_b[ei].push((t, v.clone()));
                *tol = (*tol).max(2.0 * d);
                if uv_b.is_none() {
                    let mut e_fwd = eg.edge.clone();
                    e_fwd.set_orientation(Orientation::Forward);
                    uv_b = edge_uv_on_face(&e_fwd, &tl_b.faces[fb].face, t);
                }
                if debug {
                    eprintln!("  cut B edge {ei} at t={t:.6} (d={d:.2e}) uv_b={uv_b:?}");
                }
            }
        }
        Ok((v, uv_a, uv_b))
    };

    for c in &curves {
        let ga = &tl_a.faces[c.fa];
        let gb = &tl_b.faces[c.fb];
        let mut etol = 1e-7 * scale;
        let y0 = c.nodes[0];
        let y1 = *c.nodes.last().unwrap();
        let p0 = ga.point(y0[0], y0[1]);
        let p1 = ga.point(y1[0], y1[1]);
        let (v0, uva0, uvb0) = resolve_end(p0, c.fa, c.fb, [y0[0], y0[1]], [y0[2], y0[3]], &mut etol)?;
        let (v1, uva1, uvb1) = if c.closed {
            (v0.clone(), uva0, uvb0)
        } else {
            resolve_end(p1, c.fa, c.fb, [y1[0], y1[1]], [y1[2], y1[3]], &mut etol)?
        };
        let fit = fit_ss(ga, gb, c, scale, [uva0, uva1], [uvb0, uvb1])?;
        etol = etol.max(2.0 * fit.err);
        let hc3: HCurve = Arc::new(Curve::BSpline(fit.c3));
        let hc2a: HCurve2d = Arc::new(Curve2d::BSpline(fit.c2_a));
        let hc2b: HCurve2d = Arc::new(Curve2d::BSpline(fit.c2_b));
        let me = occt_brepbuilder::MakeEdge::curve_vertices_params(&hc3, &v0, &v1, 0.0, fit.len)
            .map_err(cons("intersection edge"))?;
        let e = me.edge().map_err(cons("intersection edge"))?.clone();
        bld.update_edge_tol(&e, etol)
            .map_err(cons("intersection edge"))?;
        let fa_fwd = Face::from_shape_unchecked(ga.face.as_shape().oriented(Orientation::Forward));
        let fb_fwd = Face::from_shape_unchecked(gb.face.as_shape().oriented(Orientation::Forward));
        bld.update_edge_pcurve_face(&e, Some(hc2a), &fa_fwd, etol)
            .map_err(cons("intersection pcurve A"))?;
        bld.range_face(&e, &fa_fwd, 0.0, fit.len)
            .map_err(cons("intersection pcurve A"))?;
        bld.update_edge_pcurve_face(&e, Some(hc2b), &fb_fwd, etol)
            .map_err(cons("intersection pcurve B"))?;
        bld.range_face(&e, &fb_fwd, 0.0, fit.len)
            .map_err(cons("intersection pcurve B"))?;
        max_tol = max_tol.max(etol);
        edges_on_a[c.fa].push(e.clone());
        edges_on_b[c.fb].push(e);
    }

    // 4. Split any cut boundary edges of A and B.
    let split_all_edges = |tl: &Tool, cuts: &[Vec<(f64, Vertex)>]| -> Result<Vec<Vec<Edge>>> {
        let mut out = Vec::with_capacity(tl.edges.len());
        for (ei, eg) in tl.edges.iter().enumerate() {
            let mut list: Vec<(f64, Vertex)> = cuts[ei].clone();
            if list.is_empty() || eg.degenerate {
                out.push(vec![eg.edge.clone()]);
                continue;
            }
            list.sort_by(|x, y| x.0.total_cmp(&y.0));
            list.dedup_by(|x, y| (x.0 - y.0).abs() <= 1e-9 * (eg.t1 - eg.t0).abs());
            let mut fwd = eg.edge.clone();
            fwd.set_orientation(Orientation::Forward);
            let va = first_vertex(&fwd, false);
            let vz = last_vertex(&fwd, false);
            let (ta, tb) = bt::range(&fwd);
            let mut pts: Vec<(f64, Option<Vertex>)> = vec![(ta, Some(va))];
            pts.extend(list.into_iter().map(|(t, v)| (t, Some(v))));
            pts.push((tb, Some(vz)));
            let mut subs = Vec::new();
            for w in pts.windows(2) {
                subs.push(
                    AlgoTools::make_split_edge(&fwd, w[0].1.as_ref(), w[0].0, w[1].1.as_ref(), w[1].0)
                        .map_err(cons("split cell edge"))?,
                );
            }
            out.push(subs);
        }
        Ok(out)
    };
    let sub_a = split_all_edges(&tl_a, &cuts_a)?;
    let sub_b = split_all_edges(&tl_b, &cuts_b)?;

    // 5. Assemble kept faces: Out whole faces, SharedSame once (from A), and Out sub-faces of Partial faces.
    let mut kept: Vec<Shape> = Vec::new();
    let collect_body = |body: usize,
                        tl: &Tool,
                        roles: &[FaceRole],
                        emap: &IndexedMapOfShape,
                        sub_edges: &[Vec<Edge>],
                        cut_edges: &[Vec<Edge>],
                        other_cls: &mut SolidClassifier,
                        kept: &mut Vec<Shape>|
     -> Result<()> {
        for (fi, fg) in tl.faces.iter().enumerate() {
            match roles[fi] {
                FaceRole::In | FaceRole::SharedOpposite => continue,
                FaceRole::SharedSame => {
                    if body == 0 {
                        kept.push(fg.face.as_shape().clone());
                    }
                    continue;
                }
                FaceRole::Out => {
                    // Check if any boundary edge was split; if so, rebuild the face on split edges.
                    let ff = Face::from_shape_unchecked(
                        fg.face.as_shape().oriented(Orientation::Forward),
                    );
                    let mut split_any = false;
                    let mut shapes: Vec<Shape> = Vec::new();
                    let mut ex = Explorer::find(ff.as_shape(), ShapeEnum::Edge);
                    while ex.more() {
                        let e = Edge::from_shape_unchecked(ex.current().clone());
                        let k = emap.find_index(e.as_shape());
                        let subs = &sub_edges[k - 1];
                        if subs.len() > 1 {
                            split_any = true;
                        }
                        for s in subs {
                            shapes.push(s.as_shape().oriented(e.as_shape().orientation()));
                        }
                        ex.next();
                    }
                    if !split_any {
                        kept.push(fg.face.as_shape().clone());
                    } else {
                        let mut bf = BuilderFace::new();
                        bf.set_face(&ff);
                        bf.set_shapes(shapes);
                        bf.perform();
                        if bf.has_errors() || bf.areas().is_empty() {
                            return Err(SweepError::Construction(
                                "could not rebuild a face on split boundary edges".into(),
                            ));
                        }
                        for area in bf.areas() {
                            kept.push(area.oriented(fg.face.as_shape().orientation()));
                        }
                    }
                }
                FaceRole::Partial => {
                    let ff = Face::from_shape_unchecked(
                        fg.face.as_shape().oriented(Orientation::Forward),
                    );
                    let mut shapes: Vec<Shape> = Vec::new();
                    let mut ex = Explorer::find(ff.as_shape(), ShapeEnum::Edge);
                    while ex.more() {
                        let e = Edge::from_shape_unchecked(ex.current().clone());
                        let k = emap.find_index(e.as_shape());
                        for s in &sub_edges[k - 1] {
                            shapes.push(s.as_shape().oriented(e.as_shape().orientation()));
                        }
                        ex.next();
                    }
                    for e in &cut_edges[fi] {
                        shapes.push(e.as_shape().oriented(Orientation::Forward));
                        shapes.push(e.as_shape().oriented(Orientation::Reversed));
                    }
                    let mut bf = BuilderFace::new();
                    bf.set_face(&ff);
                    bf.set_shapes(shapes);
                    bf.perform();
                    if bf.has_errors() || bf.areas().is_empty() {
                        return Err(SweepError::Construction(format!(
                            "could not split crossing face {fi} of cell {body}"
                        )));
                    }
                    for s in bf.areas() {
                        let area = occt_gprop::surface_properties_eps(s, 1e-6, false)
                            .map(|r| r.0.mass().abs())
                            .unwrap_or(0.0);
                        if area <= 1e-10 * scale * scale {
                            continue;
                        }
                        let fsub = Face::from_shape_unchecked(
                            s.oriented(fg.face.as_shape().orientation()),
                        );
                        let out = face_is_outside(fg, &fsub, other_cls, scale)?;
                        if debug {
                            eprintln!(
                                "  B{body} F{fi} subface area={area:.4} outside={out:?}"
                            );
                        }
                        if out == Some(true) {
                            kept.push(fsub.as_shape().clone());
                        }
                    }
                }
            }
        }
        Ok(())
    };

    collect_body(
        0,
        &tl_a,
        &roles_a,
        &emap_a,
        &sub_a,
        &edges_on_a,
        &mut cls_b,
        &mut kept,
    )?;
    collect_body(
        1,
        &tl_b,
        &roles_b,
        &emap_b,
        &sub_b,
        &edges_on_b,
        &mut cls_a,
        &mut kept,
    )?;

    if debug {
        eprintln!("union_cells: sewing {} kept faces (max_tol {max_tol:.2e})", kept.len());
    }

    // 6. Sew into a closed solid, fix tolerances, validate, and certify against independent slice quadrature.
    let solid = crate::envelope::sew_solid(&kept, max_tol, scale)?;
    crate::tolerance::honest(&solid)?;
    crate::valid::check(&solid, "the union of the swept cells")?;

    let va = occt_gprop::volume_properties_eps(a, 1e-9, false, false)
        .map_err(cons("cell volume"))?
        .0
        .mass()
        .abs();
    let vb = occt_gprop::volume_properties_eps(b, 1e-9, false, false)
        .map_err(cons("cell volume"))?
        .0
        .mass()
        .abs();
    let vu = occt_gprop::volume_properties_eps(&solid, 1e-9, false, false)
        .map_err(cons("union volume"))?
        .0
        .mass()
        .abs();

    let target = 1e-7 * (va + vb);
    let sv = crate::slice::union_by_slices(a, b, slice_dir, target)?;
    if debug {
        eprintln!(
            "union_cells: solid vol {vu:.9} vs slices {:.9} ({:.2e}), own {:?} vs ({va:.9}, {vb:.9}), slice err {:.2e}",
            sv.union,
            (vu - sv.union).abs() / sv.union,
            sv.own,
            sv.error
        );
    }
    if (sv.own[0] - va).abs() > 1e-6 * va || (sv.own[1] - vb).abs() > 1e-6 * vb {
        return Err(SweepError::Accuracy(format!(
            "slice check self-test disagreed with cell volumes ({:.9}, {:.9} vs {va:.9}, {vb:.9})",
            sv.own[0], sv.own[1]
        )));
    }
    if (vu - sv.union).abs() > 1e-6 * sv.union {
        return Err(SweepError::Accuracy(format!(
            "the union of the swept cells does not match independent slice quadrature ({vu:.9} vs {:.9})",
            sv.union
        )));
    }
    Ok(solid)
}

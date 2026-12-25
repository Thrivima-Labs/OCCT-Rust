//! Characteristic curves and walls in closed form, where the face's surface and the motion give
//! them: a slide over a sphere touches it along the great circle square to the slide, and a
//! circle square to a slide sweeps a circular cylinder.
//!
//! The surface is recognised from its own data (its type, centre, radius) and the curve derived
//! from it and the motion, never from the traced points; those only check that the traced piece
//! is the curve derived (a piece that is not is fitted as before). The 3D curve is then the exact
//! circle; the parameter curve on the sphere is the exact image of that circle in the sphere's
//! parameters, interpolated in the circle's own angle and measured in space (exactly affine, and
//! taken as a degree-one curve, when the circle is a meridian or the equator). The walls built
//! from such curves are elementary surfaces, which a Boolean then intersects in closed form
//! rather than by marching, and on which neighbouring sweeps meet along exact curves.

use crate::band::Elem;
use crate::envelope::motion_trsf;
use crate::error::{cons, Result};
use crate::motion::Frame;
use crate::tool::FaceGeom;
use crate::v3::*;
use occt_approx::interpolate::Interpolator;
use occt_brepbuilder::MakeFace;
use occt_geom::geom2d::{BSplineCurve2d, GeomCurve2d};
use occt_geom::{Circle, Curve, GeomCurve, HCurve, HSurface, Surface};
use occt_gp::{Ax2, Ax3, Dir, Pnt2d};
use occt_topo::Shape;
use std::f64::consts::PI;
use std::sync::Arc as Rc;

/// A characteristic piece in closed form: the 3D curve over `[a, b]` and its parameter curve on
/// the face over the same range, `err` apart in space at most.
pub(crate) struct ExactPiece {
    pub c3: HCurve,
    pub a: f64,
    pub b: f64,
    pub c2: BSplineCurve2d,
    pub err: f64,
}

/// The piece of a characteristic curve on face `f` traced as `at(s)` (its parameters on the face,
/// `s` from `sa` to `sb`, `whole` when it is a closed curve crossing no seam), in closed form
/// where `f` and the motion give one; `None` otherwise. `samples` are exact points inside the
/// traced piece, which must lie on the curve derived.
#[allow(clippy::too_many_arguments)]
pub(crate) fn exact_piece(
    f: &FaceGeom,
    fr: &Frame,
    at: &dyn Fn(f64) -> V2,
    sa: f64,
    sb: f64,
    whole: bool,
    samples: &[V3],
    scale: f64,
) -> Option<ExactPiece> {
    let Frame::Linear { d, .. } = *fr else {
        return None;
    };
    match Elem::of_face(&f.face)? {
        Elem::Sphere(sp) => sphere_piece(f, d, &sp, at, sa, sb, whole, samples, scale),
        _ => None,
    }
}

/// A slide along `d` touches a sphere where its normal is square to `d`: the great circle in the
/// plane through the centre square to `d`.
#[allow(clippy::too_many_arguments)]
fn sphere_piece(
    f: &FaceGeom,
    d: V3,
    sp: &occt_gp::sphere::Sphere,
    at: &dyn Fn(f64) -> V2,
    sa: f64,
    sb: f64,
    whole: bool,
    samples: &[V3],
    scale: f64,
) -> Option<ExactPiece> {
    let c = from_pnt(sp.location());
    let r = sp.radius();
    let n = unit(d);
    let on_circle = |p: V3| {
        let q = sub(p, c);
        (norm(q) - r).abs().max(dot(q, n).abs()) <= 1e-7 * scale
    };
    let point = |s: f64| {
        let uv = at(s);
        f.point(uv[0], uv[1])
    };
    let (pa, pb) = (point(sa), point(sb));
    if !samples.iter().chain([&pa, &pb]).all(|p| on_circle(*p)) {
        return None;
    }
    // the circle starts at the piece's start and turns the way the piece goes
    let qa = sub(pa, c);
    let x = unit(sub(qa, mul(n, dot(qa, n))));
    let closes = whole || norm(sub(pa, pb)) <= 1e-9 * scale;
    let angle = |p: V3, y: V3| {
        let q = sub(p, c);
        let a = dot(q, y).atan2(dot(q, x));
        if a < 0.0 {
            a + 2.0 * PI
        } else {
            a
        }
    };
    let probe = point(sa + 0.25 * (sb - sa));
    let mut nn = n;
    if angle(probe, cross(nn, x)) > if closes { PI } else { angle(pb, cross(nn, x)) } {
        nn = mul(n, -1.0);
    }
    let y = cross(nn, x);
    let b = if closes { 2.0 * PI } else { angle(pb, y) };
    if b <= 1e-9 || angle(probe, y) >= b {
        return None;
    }
    let ax = Ax2::new(
        pnt(c),
        Dir::new(nn[0], nn[1], nn[2]).ok()?,
        Dir::new(x[0], x[1], x[2]).ok()?,
    )
    .ok()?;
    let circle = Circle::new(ax, r).ok()?;
    let c3: HCurve = Rc::new(Curve::Circle(circle));
    let el = Elem::Sphere(*sp);
    let c2 = pcurve(f, &el, &c3, 0.0, b, at(sa), at(sb), scale)?;
    Some(ExactPiece {
        c3,
        a: 0.0,
        b,
        c2: c2.0,
        err: c2.1,
    })
}

/// The parameter curve on face `f` (surface `el`) of the 3D curve `c3` over `[a, b]`, starting
/// at `uva` and ending at `uvb` (the traced ends, in the face's domain: at a pole their `u` is
/// the limit along the curve): the surface's exact inverse at points along the curve, unwound,
/// interpolated in the curve's own parameter and measured in space between the points. Exactly
/// affine (a degree-one curve) when the inverse is.
#[allow(clippy::too_many_arguments)]
fn pcurve(
    f: &FaceGeom,
    el: &Elem,
    c3: &HCurve,
    a: f64,
    b: f64,
    uva: V2,
    uvb: V2,
    scale: f64,
) -> Option<(BSplineCurve2d, f64)> {
    // the edge takes twice the error, at least 1e-7 of the size: closer buys nothing
    let tol = 2.5e-8 * scale;
    let p3 = |t: f64| c3.value(t).ok().map(|p| from_pnt(&p));
    let tangent = |t: f64, uv: V2| -> Option<V2> {
        let dc = c3.d1(t).ok()?.d1;
        let dc = [dc.x(), dc.y(), dc.z()];
        let (_, su, sv) = f.d1(uv[0], uv[1]);
        let (gu, gv, guv) = (dot(su, su), dot(sv, sv), dot(su, sv));
        let det = gu * gv - guv * guv;
        if det <= 1e-12 * (gu * gv).max(1e-300) || gu * gv == 0.0 {
            return None;
        }
        let (bu, bv) = (dot(dc, su), dot(dc, sv));
        Some([(gv * bu - guv * bv) / det, (gu * bv - guv * bu) / det])
    };
    // a dense table of the inverse along the curve, unwound from the start: where the curve
    // passes near a pole `u` turns fast, and the interpolation points are spread evenly in the
    // length of the parameter curve (with the curve's own parameter), not in that parameter
    let m = 1024usize;
    let mut tab_t: Vec<f64> = Vec::with_capacity(m + 1);
    let mut tab_uv: Vec<V2> = Vec::with_capacity(m + 1);
    for k in 0..=m {
        let t = a + (b - a) * k as f64 / m as f64;
        let uv = if k == 0 {
            uva
        } else if k == m {
            uvb
        } else {
            let q = el.params(p3(t)?);
            let prev = tab_uv[k - 1];
            [
                q[0] + 2.0 * PI * ((prev[0] - q[0]) / (2.0 * PI)).round(),
                q[1],
            ]
        };
        tab_t.push(t);
        tab_uv.push(uv);
    }
    // the last stretch must arrive where the traced piece ends
    if (tab_uv[m - 1][0] - uvb[0]).abs() > 0.5 * PI {
        return None;
    }
    let mut len = vec![0.0f64; m + 1];
    for k in 1..=m {
        len[k] = len[k - 1] + norm2(sub2(tab_uv[k], tab_uv[k - 1])).hypot(tab_t[k] - tab_t[k - 1]);
    }
    let total = len[m];
    let t_at = |x: f64| -> f64 {
        let j = len.partition_point(|l| *l < x).clamp(1, m);
        let w = (x - len[j - 1]) / (len[j] - len[j - 1]).max(1e-300);
        tab_t[j - 1] + w * (tab_t[j] - tab_t[j - 1])
    };
    let uv_at = |t: f64| -> Option<V2> {
        if t <= a {
            return Some(uva);
        }
        if t >= b {
            return Some(uvb);
        }
        let j = (((t - a) / (b - a) * m as f64).round() as usize).min(m);
        let near = tab_uv[j];
        let q = el.params(p3(t)?);
        Some([
            q[0] + 2.0 * PI * ((near[0] - q[0]) / (2.0 * PI)).round(),
            q[1],
        ])
    };
    let mut n = 8usize;
    loop {
        let ts: Vec<f64> = (0..=2 * n)
            .map(|k| {
                if k == 0 {
                    a
                } else if k == 2 * n {
                    b
                } else {
                    t_at(total * k as f64 / (2 * n) as f64)
                }
            })
            .collect();
        let uvs: Vec<V2> = ts.iter().map(|&t| uv_at(t)).collect::<Option<_>>()?;
        // affine in the curve's parameter: a straight parameter line, exactly
        let lerp = |t: f64| add2(uva, mul2(sub2(uvb, uva), (t - a) / (b - a)));
        let affine = ts
            .iter()
            .zip(&uvs)
            .all(|(&t, uv)| norm2(sub2(*uv, lerp(t))) <= 1e-12 * (1.0 + norm2(uva)));
        let c2 = if affine {
            BSplineCurve2d::new(
                vec![Pnt2d::new(uva[0], uva[1]), Pnt2d::new(uvb[0], uvb[1])],
                vec![a, b],
                vec![2, 2],
                1,
                false,
            )
            .ok()?
        } else {
            let even: Vec<V2> = (0..=n).map(|k| uvs[2 * k]).collect();
            let par: Vec<f64> = (0..=n).map(|k| (ts[2 * k] - a) / (b - a)).collect();
            let mut it = Interpolator::<2>::with_parameters(&even, &par, false, 1e-14).ok()?;
            // clamped to the exact tangents where the surface is regular (a spline left free at
            // its ends converges only as h²): the curve's tangent through the inverse Jacobian
            if let (Some(ta), Some(tb)) = (tangent(a, uva), tangent(b, uvb)) {
                it.load_ends(mul2(ta, b - a), mul2(tb, b - a), false).ok()?;
            }
            it.perform().ok()?;
            let r = it.result()?.clone();
            BSplineCurve2d::new(
                r.poles.iter().map(|p| Pnt2d::new(p[0], p[1])).collect(),
                r.knots.iter().map(|k| a + (b - a) * k).collect(),
                r.mults.clone(),
                r.degree,
                false,
            )
            .ok()?
        };
        // measured between the points: the surface along the curve against the circle
        let mut err = 0.0f64;
        for k in 0..n {
            for t in [ts[2 * k + 1], 0.5 * (ts[2 * k] + ts[2 * k + 1])] {
                let q = c2.value(t).ok()?;
                err = err.max(norm(sub(f.point(q.x(), q.y()), p3(t)?)));
            }
        }
        if std::env::var_os("OCCT_SWEEP_DEBUG").is_some() {
            eprintln!("exact pcurve: n {n} affine {affine} err {err:.2e}");
        }
        if affine || err <= tol {
            return Some((c2, err));
        }
        if n >= 1024 {
            return (err <= 1e-7 * scale).then_some((c2, err));
        }
        n *= 2;
    }
}

/// The wall that curve `c3` over `[a, b]` sweeps from `t0` to `t1`, as a face of an elementary
/// surface where it is one: a circle square to a slide sweeps a stretch of a circular cylinder,
/// its angle the circle's own parameter and its height the distance slid. `None` where the wall
/// is not elementary (built from the curve's B-spline form instead).
pub(crate) fn exact_wall(
    fr: &Frame,
    c3: &HCurve,
    a: f64,
    b: f64,
    t0: f64,
    t1: f64,
) -> Result<Option<Shape>> {
    let Frame::Linear { d, .. } = *fr else {
        return Ok(None);
    };
    let Curve::Circle(circ) = &**c3 else {
        return Ok(None);
    };
    let pos = circ.position();
    let nn = from_dir(pos.direction());
    if norm(cross(nn, unit(d))) > 1e-12 {
        return Ok(None);
    }
    let ax =
        Ax3::new(*pos.location(), *pos.direction(), *pos.x_direction()).map_err(cons("wall"))?;
    let cyl =
        occt_geom::elementary::CylindricalSurface::new(ax, circ.radius()).map_err(cons("wall"))?;
    let s: HSurface = Rc::new(Surface::Cylinder(cyl));
    // the height along the cylinder's axis of the circle slid to t: its slide along the axis
    let o = from_pnt(pos.location());
    let h = |t: f64| {
        dot(
            sub(from_pnt(&pnt(o).transformed(&motion_trsf(fr, t))), o),
            nn,
        )
    };
    let (v0, v1) = (h(t0).min(h(t1)), h(t0).max(h(t1)));
    let mf = MakeFace::surface_bounds(&s, a, b, v0, v1, 1e-9).map_err(cons("wall face"))?;
    Ok(Some(
        mf.face_result()
            .map_err(cons("wall face"))?
            .as_shape()
            .clone(),
    ))
}

/// Walls on one circle whose ranges meet end to start (a characteristic circle cut where it
/// crosses a seam or a pole of its face) made one, so the wall is one face: its edges at the
/// start and the end then run past the vertex where the pieces met, and sewing cuts them there.
pub(crate) fn merge_circles(
    walls: Vec<crate::envelope::WallCurve>,
    scale: f64,
) -> Vec<crate::envelope::WallCurve> {
    use crate::envelope::WallCurve;
    let mut out: Vec<WallCurve> = Vec::new();
    let mut circles: Vec<(occt_geom::Circle, f64, f64)> = Vec::new();
    for w in walls {
        match w {
            WallCurve::Exact(c3, a, b) => match &*c3 {
                Curve::Circle(c) => circles.push((*c, a, b)),
                _ => out.push(WallCurve::Exact(c3, a, b)),
            },
            w => out.push(w),
        }
    }
    let same = |p: &occt_geom::Circle, q: &occt_geom::Circle| {
        let (np, nq) = (
            from_dir(p.position().direction()),
            from_dir(q.position().direction()),
        );
        norm(sub(
            from_pnt(p.position().location()),
            from_pnt(q.position().location()),
        )) <= 1e-9 * scale
            && (p.radius() - q.radius()).abs() <= 1e-9 * scale
            && norm(cross(np, nq)) <= 1e-12
    };
    // the same arc run the other way round: the circle's normal reversed, from its far end
    let flipped =
        |c: &occt_geom::Circle, a: f64, b: f64| -> Option<(occt_geom::Circle, f64, f64)> {
            let pos = c.position();
            let o = from_pnt(pos.location());
            let x = unit(sub(c.value(b).ok().map(|p| from_pnt(&p))?, o));
            let n = mul(from_dir(pos.direction()), -1.0);
            let ax = Ax2::new(
                *pos.location(),
                Dir::new(n[0], n[1], n[2]).ok()?,
                Dir::new(x[0], x[1], x[2]).ok()?,
            )
            .ok()?;
            Some((Circle::new(ax, c.radius()).ok()?, 0.0, b - a))
        };
    let at = |c: &occt_geom::Circle, t: f64| c.value(t).map(|p| from_pnt(&p)).ok();
    loop {
        let mut merged = false;
        'pairs: for i in 0..circles.len() {
            for j in 0..circles.len() {
                if i == j || !same(&circles[i].0, &circles[j].0) {
                    continue;
                }
                let (ci, ai, bi) = circles[i];
                let (cj, aj, bj) = circles[j];
                let along = dot(
                    from_dir(ci.position().direction()),
                    from_dir(cj.position().direction()),
                ) > 0.0;
                let Some((cj, aj, bj)) = (if along {
                    Some((cj, aj, bj))
                } else {
                    flipped(&cj, aj, bj)
                }) else {
                    continue;
                };
                let (Some(end_i), Some(start_j)) = (at(&ci, bi), at(&cj, aj)) else {
                    continue;
                };
                let total = (bi - ai) + (bj - aj);
                if norm(sub(end_i, start_j)) <= 1e-9 * scale && total <= 2.0 * PI + 1e-12 {
                    circles[i] = (ci, ai, ai + total.min(2.0 * PI));
                    circles.remove(j);
                    merged = true;
                    break 'pairs;
                }
            }
        }
        if !merged {
            break;
        }
    }
    out.extend(
        circles
            .into_iter()
            .map(|(c, a, b)| WallCurve::Exact(Rc::new(Curve::Circle(c)), a, b)),
    );
    out
}

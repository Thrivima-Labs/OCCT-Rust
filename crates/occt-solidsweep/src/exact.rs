//! Characteristic curves and walls in closed form, where the face's surface and the motion give
//! them: a slide over a sphere touches it along the great circle square to the slide, over a
//! cylinder or a cone along generators; a circle square to a slide sweeps a circular cylinder,
//! any other circle its extrusion, a segment a parallelogram of a plane. A turn touches a sphere
//! along the great circle whose plane holds the turn's axis, a cylinder, cone or torus whose own
//! axis shares a plane with the turn's along the generators or the tube circles in that plane, and
//! a plane along a line; such a circle sweeps a stretch of a torus (a sphere, when it is centred on
//! the axis), such a line a stretch of a plane, a cylinder or a cone, and any other circle or line
//! its surface of revolution.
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
use occt_geom::{Circle, Curve, GeomCurve, GeomSurface, HCurve, HSurface, Surface};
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
    let tr = Traced {
        at,
        sa,
        sb,
        whole,
        samples,
        scale,
    };
    let el = Elem::of_face(&f.face);
    match *fr {
        Frame::Linear { d, .. } => match el? {
            Elem::Sphere(sp) => sphere_piece(f, d, &sp, &tr),
            Elem::Cyl(c) => generator_piece(d, c.position(), c.radius(), 0.0, &tr),
            Elem::Cone(c) => {
                generator_piece(d, c.position(), c.ref_radius(), c.semi_angle(), &tr)
            }
            Elem::Torus(_) => None,
        },
        Frame::Axial { o, a, k: 0.0, .. } => match el {
            // n · (a × (p − o)) = 0 with p = c + r n: n square to the velocity of the centre
            Some(Elem::Sphere(sp)) => {
                let v = cross(a, sub(from_pnt(sp.location()), o));
                if norm(v) <= 1e-9 * scale {
                    return None;
                }
                sphere_piece(f, v, &sp, &tr)
            }
            Some(Elem::Cyl(c)) => {
                let m = common_plane(o, a, c.position(), scale)?;
                generator_piece(m, c.position(), c.radius(), 0.0, &tr)
            }
            Some(Elem::Cone(c)) => {
                let m = common_plane(o, a, c.position(), scale)?;
                generator_piece(m, c.position(), c.ref_radius(), c.semi_angle(), &tr)
            }
            Some(Elem::Torus(t)) => {
                let m = common_plane(o, a, t.position(), scale)?;
                torus_piece(f, m, &t, &tr)
            }
            None => plane_piece(f, o, a, &tr),
        },
        _ => None,
    }
}

/// A characteristic piece as traced: its parameters on the face over `[sa, sb]`, whether it is a
/// whole closed curve crossing no seam, exact points inside it, and the tool's size.
struct Traced<'a> {
    at: &'a dyn Fn(f64) -> V2,
    sa: f64,
    sb: f64,
    whole: bool,
    samples: &'a [V3],
    scale: f64,
}

/// The unit normal of the plane that holds both the turn's axis (through `o` along `a`) and a
/// surface's own axis, when the two share one and are not the same line. The surface is its own
/// mirror image in that plane and the turn's velocity is square to it all over it, so the turn
/// touches the surface wherever the plane cuts it.
fn common_plane(o: V3, a: V3, pos: &Ax3, scale: f64) -> Option<V3> {
    let (p, e) = (from_pnt(pos.location()), from_dir(pos.direction()));
    let across = cross(a, e);
    if norm(across) > 1e-12 {
        let m = unit(across);
        return (dot(sub(p, o), m).abs() <= 1e-12 * scale).then_some(m);
    }
    let v = cross(a, sub(p, o));
    (norm(v) > 1e-9 * scale).then(|| unit(v))
}

/// A slide along `d` touches a sphere where its normal is square to `d`: the great circle in the
/// plane through the centre square to `d`. (So does a turn, `d` the velocity of the centre.)
fn sphere_piece(
    f: &FaceGeom,
    d: V3,
    sp: &occt_gp::sphere::Sphere,
    tr: &Traced,
) -> Option<ExactPiece> {
    let c = from_pnt(sp.location());
    circle_piece(f, &Elem::Sphere(*sp), c, sp.radius(), unit(d), tr)
}

/// The plane through a torus's axis square to `m` cuts it in two of its tube circles; the piece
/// is the one its samples lie on.
fn torus_piece(f: &FaceGeom, m: V3, t: &occt_gp::torus::Torus, tr: &Traced) -> Option<ExactPiece> {
    let (c, e) = (
        from_pnt(t.position().location()),
        from_dir(t.position().direction()),
    );
    let x = unit(cross(m, e));
    let q = sub(*tr.samples.first()?, c);
    let side = if dot(q, x) >= 0.0 { 1.0 } else { -1.0 };
    let centre = add(c, mul(x, side * t.major_radius()));
    circle_piece(f, &Elem::Torus(*t), centre, t.minor_radius(), m, tr)
}

/// A turn about the axis through `o` along `a` touches a plane face of normal `n` where
/// `n · (a × (p − o)) = 0`: a line of the plane, straight in the face's parameters too.
fn plane_piece(f: &FaceGeom, o: V3, a: V3, tr: &Traced) -> Option<ExactPiece> {
    use occt_geom::SurfaceType;
    let sa = occt_brepadaptor::BRepAdaptorSurface::new(&f.face, true).ok()?;
    if sa.get_type() != SurfaceType::Plane {
        return None;
    }
    let (uva, uvb) = ((tr.at)(tr.sa), (tr.at)(tr.sb));
    let (pa, pb) = (f.point(uva[0], uva[1]), f.point(uvb[0], uvb[1]));
    let m = cross(unit(f.normal(uva[0], uva[1])), a);
    let len = norm(sub(pb, pa));
    if norm(m) <= 1e-9 || len <= 1e-9 * tr.scale {
        return None;
    }
    let (m, g) = (unit(m), unit(sub(pb, pa)));
    let on_line = |p: V3| {
        norm(cross(sub(p, pa), g)).max(dot(sub(p, o), m).abs()) <= 1e-7 * tr.scale
    };
    if !tr.samples.iter().chain([&pa, &pb]).all(|p| on_line(*p)) {
        return None;
    }
    let line = occt_geom::Line::new(occt_gp::Ax1::new(
        pnt(pa),
        Dir::new(g[0], g[1], g[2]).ok()?,
    ));
    let c2 = BSplineCurve2d::new(
        vec![Pnt2d::new(uva[0], uva[1]), Pnt2d::new(uvb[0], uvb[1])],
        vec![0.0, len],
        vec![2, 2],
        1,
        false,
    )
    .ok()?;
    Some(ExactPiece {
        c3: Rc::new(Curve::Line(line)),
        a: 0.0,
        b: len,
        c2,
        err: 0.0,
    })
}

/// The piece as an arc of the circle about `c` of radius `r` square to `n`, which lies on the
/// face (surface `el`): its ends and samples must be on that circle.
fn circle_piece(
    f: &FaceGeom,
    el: &Elem,
    c: V3,
    r: f64,
    n: V3,
    tr: &Traced,
) -> Option<ExactPiece> {
    let Traced {
        at,
        sa,
        sb,
        whole,
        samples,
        scale,
    } = *tr;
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
    let c2 = pcurve(f, el, &c3, 0.0, b, at(sa), at(sb), scale)?;
    Some(ExactPiece {
        c3,
        a: 0.0,
        b,
        c2: c2.0,
        err: c2.1,
    })
}

/// A slide along `d` touches a cylinder (or a cone, half-angle `alpha`) along the generators
/// where its normal is square to `d`: on a cylinder of frame `pos` the two where the radial
/// direction is square to `d`, on a cone those where `cos α (r(u)·d) = sin α (a·d)`. Each is a
/// line of the surface at a fixed `u`, its height `v` the line's own length, so the edge is that
/// line and its parameter curve the straight line `u = u*` on the face, both exact. (A turn whose
/// axis shares a plane with the surface's touches it along the generators in that plane: the same
/// with `d` the plane's normal, square to `a`.)
fn generator_piece(
    d: V3,
    pos: &Ax3,
    radius: f64,
    alpha: f64,
    tr: &Traced,
) -> Option<ExactPiece> {
    let Traced {
        at,
        sa,
        sb,
        samples,
        scale,
        ..
    } = *tr;
    let (o, x, y, a) = (
        from_pnt(pos.location()),
        from_dir(pos.x_direction()),
        from_dir(pos.y_direction()),
        from_dir(pos.direction()),
    );
    let (uva, uvb) = (at(sa), at(sb));
    // the generators: A cos u + B sin u = C
    let (ca, cb, cc) = (
        occt_libm::cos(alpha) * dot(d, x),
        occt_libm::cos(alpha) * dot(d, y),
        occt_libm::sin(alpha) * dot(d, a),
    );
    let rho = ca.hypot(cb);
    if rho <= 1e-12 * norm(d) || cc.abs() > rho {
        return None;
    }
    let base = cb.atan2(ca);
    let off = (cc / rho).clamp(-1.0, 1.0).acos();
    // the root nearest the traced piece, in the face's own period
    let near = |u: f64| u + 2.0 * PI * ((uva[0] - u) / (2.0 * PI)).round();
    let u = [near(base + off), near(base - off)]
        .into_iter()
        .min_by(|p, q| (p - uva[0]).abs().total_cmp(&(q - uva[0]).abs()))?;
    if (u - uva[0]).abs() > 1e-6 || (u - uvb[0]).abs() > 1e-6 {
        return None;
    }
    let r = add(mul(x, occt_libm::cos(u)), mul(y, occt_libm::sin(u)));
    let g = add(mul(r, occt_libm::sin(alpha)), mul(a, occt_libm::cos(alpha)));
    let p0 = add(o, mul(r, radius));
    let on_line = |p: V3| norm(cross(sub(p, p0), g)) <= 1e-7 * scale;
    if !samples.iter().all(|p| on_line(*p)) {
        return None;
    }
    // the ends' heights: the traced ends' own (they lie on the tool's edges)
    let (va, vb) = (uva[1], uvb[1]);
    if (vb - va).abs() <= 1e-12 * scale {
        return None;
    }
    let sg = (vb - va).signum();
    let dir = mul(g, sg);
    let line = occt_geom::Line::new(occt_gp::Ax1::new(
        pnt(p0),
        Dir::new(dir[0], dir[1], dir[2]).ok()?,
    ));
    let c2 = BSplineCurve2d::new(
        vec![Pnt2d::new(u, va), Pnt2d::new(u, vb)],
        vec![sg * va, sg * vb],
        vec![2, 2],
        1,
        false,
    )
    .ok()?;
    Some(ExactPiece {
        c3: Rc::new(Curve::Line(line)),
        a: sg * va,
        b: sg * vb,
        c2,
        err: 0.0,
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
        // at a pole su vanishes while guv is zero too, so det == gu * gv is not caught by
        // comparing det against gu * gv alone
        let s2 = scale * scale;
        if gu <= 1e-12 * (gv + s2)
            || gv <= 1e-12 * (gu + s2)
            || det <= 1e-12 * (gu * gv).max(1e-300)
        {
            return None;
        }
        let (bu, bv) = (dot(dc, su), dot(dc, sv));
        Some([(gv * bu - guv * bv) / det, (gu * bv - guv * bu) / det])
    };
    let v_periodic = matches!(el, Elem::Torus(_));
    let unwind_v = |v: f64, near: f64| {
        if v_periodic {
            v + 2.0 * PI * ((near - v) / (2.0 * PI)).round()
        } else {
            v
        }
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
                unwind_v(q[1], prev[1]),
            ]
        };
        tab_t.push(t);
        tab_uv.push(uv);
    }
    // the last stretch must arrive where the traced piece ends
    if (tab_uv[m - 1][0] - uvb[0]).abs() > 0.5 * PI
        || (v_periodic && (tab_uv[m - 1][1] - uvb[1]).abs() > 0.5 * PI)
    {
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
            unwind_v(q[1], near[1]),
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
        // affine in the curve's parameter: a straight parameter line, exactly (also when a pole
        // end's `u` carries tracing rounding that vanishes in space)
        let lerp = |t: f64| add2(uva, mul2(sub2(uvb, uva), (t - a) / (b - a)));
        let affine = ts.iter().zip(&uvs).all(|(&t, uv)| {
            let l = lerp(t);
            norm2(sub2(*uv, l)) <= 1e-12 * (1.0 + norm2(uva))
                || norm(sub(f.point(l[0], l[1]), f.point(uv[0], uv[1]))) <= 0.5 * tol
        });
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
        if err <= tol {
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
/// its angle the circle's own parameter and its height the distance slid (for a turn, see
/// [`turn_wall`]). `None` where the wall is not elementary (built from the curve's B-spline form
/// instead).
pub(crate) fn exact_wall(
    fr: &Frame,
    c3: &HCurve,
    a: f64,
    b: f64,
    t0: f64,
    t1: f64,
) -> Result<Option<Shape>> {
    if let Frame::Axial { o, a: w, k: 0.0, .. } = *fr {
        return turn_wall(o, w, c3, a, b, t0, t1);
    }
    let Frame::Linear { d, .. } = *fr else {
        return Ok(None);
    };
    if let Curve::Line(_) = &**c3 {
        return line_wall(fr, c3, a, b, t0, t1);
    }
    let Curve::Circle(circ) = &**c3 else {
        return Ok(None);
    };
    let pos = circ.position();
    let nn = from_dir(pos.direction());
    if norm(cross(nn, unit(d))) > 1e-12 {
        return extrusion_wall(fr, c3, a, b, t0, t1);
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
                let (Some(start_i), Some(end_i), Some(start_j), Some(end_j)) =
                    (at(&ci, ai), at(&ci, bi), at(&cj, aj), at(&cj, bj))
                else {
                    continue;
                };
                let total = (bi - ai) + (bj - aj);
                if total > 2.0 * PI + 1e-12 {
                    continue;
                }
                // i then j, or j then i, both now turning the same way
                let joined = if norm(sub(end_i, start_j)) <= 1e-9 * scale {
                    Some((ci, ai, ai + total.min(2.0 * PI)))
                } else if norm(sub(end_j, start_i)) <= 1e-9 * scale {
                    Some((cj, aj, aj + total.min(2.0 * PI)))
                } else {
                    None
                };
                if let Some(c) = joined {
                    circles[i] = c;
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

/// The wall a circle sweeps under a slide neither square to its plane nor in it: the circle
/// extruded along the slide (an elliptic cylinder), exactly; its first parameter the circle's
/// own, its second the distance slid.
fn extrusion_wall(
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
    let du = unit(d);
    if dot(from_dir(circ.position().direction()), du).abs() <= 1e-9 {
        return Ok(None);
    }
    let o = from_pnt(circ.position().location());
    let h = |t: f64| {
        dot(
            sub(from_pnt(&pnt(o).transformed(&motion_trsf(fr, t))), o),
            du,
        )
    };
    let (v0, v1) = (h(t0).min(h(t1)), h(t0).max(h(t1)));
    let ext = occt_geom::SurfaceOfLinearExtrusion::new(
        c3.clone(),
        Dir::new(du[0], du[1], du[2]).map_err(cons("wall"))?,
    );
    let s: HSurface = Rc::new(Surface::LinearExtrusion(ext));
    let mf = MakeFace::surface_bounds(&s, a, b, v0, v1, 1e-9).map_err(cons("wall face"))?;
    Ok(Some(
        mf.face_result()
            .map_err(cons("wall face"))?
            .as_shape()
            .clone(),
    ))
}

/// The wall a straight segment sweeps under a slide not along it: a parallelogram of a plane,
/// bounded by the segment at the start and the end and the paths of its ends.
fn line_wall(fr: &Frame, c3: &HCurve, a: f64, b: f64, t0: f64, t1: f64) -> Result<Option<Shape>> {
    use occt_brepbuilder::{MakeEdge, MakeWire};
    let place = |t: f64, s: f64| -> Result<V3> {
        let p = c3.value(s).map_err(cons("wall"))?;
        Ok(from_pnt(&p.transformed(&motion_trsf(fr, t))))
    };
    let (p00, p01, p11, p10) = (place(t0, a)?, place(t0, b)?, place(t1, b)?, place(t1, a)?);
    let (e, m) = (sub(p01, p00), sub(p10, p00));
    let nrm = cross(e, m);
    if norm(nrm) <= 1e-12 * norm(e) * norm(m) {
        return Ok(None);
    }
    let (nu, xu) = (unit(nrm), unit(e));
    let pl = occt_geom::Plane::new(
        Ax3::new(
            pnt(p00),
            Dir::new(nu[0], nu[1], nu[2]).map_err(cons("wall"))?,
            Dir::new(xu[0], xu[1], xu[2]).map_err(cons("wall"))?,
        )
        .map_err(cons("wall"))?,
    );
    let s: HSurface = Rc::new(Surface::Plane(pl));
    let vs: Vec<occt_topo::Vertex> = [p00, p01, p11, p10]
        .iter()
        .map(|p| occt_brepbuilder::MakeVertex::new(&pnt(*p)))
        .collect();
    let mut edges = Vec::new();
    for k in 0..4 {
        let me = MakeEdge::from_vertices(&vs[k], &vs[(k + 1) % 4]).map_err(cons("wall"))?;
        edges.push(me.edge().map_err(cons("wall"))?.clone());
    }
    let w = MakeWire::from_edges(&edges).map_err(cons("wall"))?;
    let mf = MakeFace::surface_wire(&s, w.wire().map_err(cons("wall"))?, true)
        .map_err(cons("wall face"))?;
    Ok(Some(
        mf.face_result()
            .map_err(cons("wall face"))?
            .as_shape()
            .clone(),
    ))
}

/// The wall that a line or a circle over `[a, b]` sweeps turning about the axis through `o` along
/// `w` from `t0` to `t1`, on the surface of revolution it is:
/// - a circle whose plane holds the axis: a torus, or a sphere when it is centred on the axis;
/// - a line sharing a plane with the axis: a cylinder (parallel to it), a plane (square to it) or a
///   cone;
/// - any other: the curve's surface of revolution, exact but not elementary.
///
/// The first parameter is the angle turned (on a plane, the sector is bounded by its arcs), the
/// second runs along the curve. `None` for what is none of these (a torus that meets its own
/// axis, a curve that slides within itself).
fn turn_wall(
    o: V3,
    w: V3,
    c3: &HCurve,
    a: f64,
    b: f64,
    t0: f64,
    t1: f64,
) -> Result<Option<Shape>> {
    use occt_geom::elementary::{
        ConicalSurface, CylindricalSurface, SphericalSurface, ToroidalSurface,
    };
    let point = |t: f64| -> Result<V3> {
        c3.value(t)
            .map(|p| from_pnt(&p))
            .map_err(cons("wall curve"))
    };
    let (pa, pb) = (point(a)?, point(b)?);
    // the part of `p − o` square to the axis
    let radial = |p: V3| {
        let q = sub(p, o);
        sub(q, mul(w, dot(q, w)))
    };
    let foot = |p: V3| add(o, mul(w, dot(sub(p, o), w)));
    let size = norm(sub(pa, o)).max(norm(sub(pb, o)));
    let frame = |at: V3, x: V3| -> Result<Ax3> {
        Ax3::new(
            pnt(at),
            Dir::new(w[0], w[1], w[2]).map_err(cons("wall"))?,
            Dir::new(x[0], x[1], x[2]).map_err(cons("wall"))?,
        )
        .map_err(cons("wall"))
    };
    let bounded = |s: Surface, v0: f64, v1: f64| -> Result<Option<Shape>> {
        let s: HSurface = Rc::new(s);
        let mf = MakeFace::surface_bounds(&s, t0, t1, v0, v1, 1e-9).map_err(cons("wall face"))?;
        Ok(Some(
            mf.face_result()
                .map_err(cons("wall face"))?
                .as_shape()
                .clone(),
        ))
    };
    let revolved = || -> Result<Option<Shape>> {
        let ax = occt_gp::Ax1::new(pnt(o), Dir::new(w[0], w[1], w[2]).map_err(cons("wall"))?);
        bounded(
            Surface::Revolution(occt_geom::SurfaceOfRevolution::new(c3.clone(), &ax)),
            a,
            b,
        )
    };
    match &**c3 {
        Curve::Circle(circ) => {
            let c = from_pnt(circ.position().location());
            let n = from_dir(circ.position().direction());
            let (r, across) = (circ.radius(), radial(c));
            let big = norm(across);
            if norm(cross(n, w)) <= 1e-12 && big <= 1e-12 * size {
                return Ok(None);
            }
            if dot(n, w).abs() > 1e-12 || dot(sub(c, o), n).abs() > 1e-12 * size {
                return revolved();
            }
            let x = if big > 1e-12 * size {
                unit(across)
            } else {
                // centred on the axis: the side of the axis the arc is on
                let m = radial(point(0.5 * (a + b))?);
                if norm(m) <= 1e-9 * size {
                    return Ok(None);
                }
                unit(m)
            };
            if big > 1e-12 * size && big <= r {
                return revolved();
            }
            // the tube angle: the circle's own, from another start and maybe the other way round
            let angle = |p: V3| {
                let q = sub(p, c);
                dot(q, w).atan2(dot(q, x))
            };
            let va = angle(pa);
            let sg = if dot(cross(n, x), w) > 0.0 { 1.0 } else { -1.0 };
            let vb = va + sg * (b - a);
            let (v0, v1) = (va.min(vb), va.max(vb));
            if big > 1e-12 * size {
                let t = ToroidalSurface::new(frame(foot(c), x)?, big, r).map_err(cons("wall"))?;
                if (v1 - v0) >= 2.0 * PI - 1e-9 {
                    return bounded(Surface::Torus(t), 0.0, 2.0 * PI);
                }
                let shift = 2.0 * PI * (v0 / (2.0 * PI)).floor();
                return bounded(Surface::Torus(t), v0 - shift, v1 - shift);
            }
            if v0 < -0.5 * PI - 1e-12 || v1 > 0.5 * PI + 1e-12 {
                return Ok(None);
            }
            let t = SphericalSurface::new(frame(foot(c), x)?, r).map_err(cons("wall"))?;
            bounded(
                Surface::Sphere(t),
                v0.max(-0.5 * PI),
                v1.min(0.5 * PI),
            )
        }
        Curve::Line(_) => {
            let e = unit(sub(pb, pa));
            let (ra, rb) = (radial(pa), radial(pb));
            let (na, nb) = (norm(ra), norm(rb));
            if na.max(nb) <= 1e-12 * size {
                return Ok(None);
            }
            // the segment's plane with the axis, and the side of the axis it is on
            let x = unit(if na >= nb { ra } else { rb });
            let m = cross(w, x);
            if dot(ra, m).abs().max(dot(rb, m).abs()) > 1e-12 * size {
                return revolved();
            }
            if dot(ra, x) < -1e-12 * size || dot(rb, x) < -1e-12 * size {
                return Ok(None);
            }
            let (ha, hb) = (dot(sub(pa, o), w), dot(sub(pb, o), w));
            let along = dot(e, w);
            if norm(cross(e, w)) <= 1e-12 {
                let s = CylindricalSurface::new(frame(o, x)?, dot(ra, x)).map_err(cons("wall"))?;
                return bounded(Surface::Cylinder(s), ha.min(hb), ha.max(hb));
            }
            if along.abs() <= 1e-12 {
                return sector(foot(pa), w, x, dot(ra, x), dot(rb, x), t0, t1);
            }
            // a cone: its reference circle through the end farther from the axis, its generators
            // run away from the axis along `w` or against it, `v` their length
            let (e, p0, r0) = if na >= nb { (e, pa, na) } else { (mul(e, -1.0), pb, nb) };
            let e = if dot(e, w) >= 0.0 { e } else { mul(e, -1.0) };
            let alpha = dot(e, x).atan2(dot(e, w));
            let s = ConicalSurface::new(frame(foot(p0), x)?, alpha, r0).map_err(cons("wall"))?;
            let (va, vb) = (dot(sub(pa, p0), e), dot(sub(pb, p0), e));
            bounded(Surface::Cone(s), va.min(vb), va.max(vb))
        }
        _ => Ok(None),
    }
}

/// The sector of a ring that a segment on a line through the axis and square to it sweeps, as a
/// face of the plane square to `w` through `c`: from radius `r0` to `r1` along `x` turned by
/// `t0` to `t1`.
fn sector(c: V3, w: V3, x: V3, r0: f64, r1: f64, t0: f64, t1: f64) -> Result<Option<Shape>> {
    use occt_brepbuilder::{MakeEdge, MakeVertex, MakeWire};
    let (lo, hi) = (r0.min(r1), r0.max(r1));
    if hi <= 1e-12 {
        return Ok(None);
    }
    let ax = Ax2::new(
        pnt(c),
        Dir::new(w[0], w[1], w[2]).map_err(cons("wall"))?,
        Dir::new(x[0], x[1], x[2]).map_err(cons("wall"))?,
    )
    .map_err(cons("wall"))?;
    let y = cross(w, x);
    let at = |r: f64, t: f64| add(c, add(mul(x, r * occt_libm::cos(t)), mul(y, r * occt_libm::sin(t))));
    let arc = |r: f64, p: &occt_topo::Vertex, q: &occt_topo::Vertex| -> Result<occt_topo::Edge> {
        let circle: HCurve = Rc::new(Curve::Circle(Circle::new(ax, r).map_err(cons("wall"))?));
        let me = MakeEdge::curve_vertices_params(&circle, p, q, t0, t1).map_err(cons("wall"))?;
        Ok(me.edge().map_err(cons("wall"))?.clone())
    };
    let seg = |p: &occt_topo::Vertex, q: &occt_topo::Vertex| -> Result<occt_topo::Edge> {
        let me = MakeEdge::from_vertices(p, q).map_err(cons("wall"))?;
        Ok(me.edge().map_err(cons("wall"))?.clone())
    };
    let edges = if lo <= 1e-12 * hi {
        let vc = MakeVertex::new(&pnt(c));
        let v1 = MakeVertex::new(&pnt(at(hi, t0)));
        let v2 = MakeVertex::new(&pnt(at(hi, t1)));
        vec![seg(&vc, &v1)?, arc(hi, &v1, &v2)?, seg(&v2, &vc)?]
    } else {
        let v: Vec<occt_topo::Vertex> = [(lo, t0), (hi, t0), (hi, t1), (lo, t1)]
            .iter()
            .map(|&(r, t)| MakeVertex::new(&pnt(at(r, t))))
            .collect();
        vec![
            seg(&v[0], &v[1])?,
            arc(hi, &v[1], &v[2])?,
            seg(&v[2], &v[3])?,
            arc(lo, &v[0], &v[3])?,
        ]
    };
    let wire = MakeWire::from_edges(&edges).map_err(cons("wall"))?;
    let pl = occt_geom::Plane::new(
        Ax3::new(
            pnt(c),
            Dir::new(w[0], w[1], w[2]).map_err(cons("wall"))?,
            Dir::new(x[0], x[1], x[2]).map_err(cons("wall"))?,
        )
        .map_err(cons("wall"))?,
    );
    let s: HSurface = Rc::new(Surface::Plane(pl));
    let mf = MakeFace::surface_wire(&s, wire.wire().map_err(cons("wall"))?, true)
        .map_err(cons("wall face"))?;
    Ok(Some(
        mf.face_result()
            .map_err(cons("wall face"))?
            .as_shape()
            .clone(),
    ))
}

/// Pieces of one tool face of revolution (a cylinder, cone, sphere or torus) on the same side,
/// split from each other only by a stretch of the face's seam, made one face: built on the same
/// surface turned about its axis so that its seam falls outside the merged region, every edge
/// kept with its parameter curve moved by the turn (and the second piece's by the period it was
/// across the seam). The merged face must have the two pieces' area; a pair that does not is
/// left as it was (two faces, which is valid, only less simple).
pub(crate) fn merge_across_seams(
    pieces: Vec<(occt_topo::Face, usize)>,
    faces: &[FaceGeom],
) -> Result<Vec<(occt_topo::Face, usize)>> {
    let mut list = pieces;
    'again: loop {
        for i in 0..list.len() {
            for j in 0..list.len() {
                if i == j || list[i].1 != list[j].1 {
                    continue;
                }
                if let Some(f) = merged_pair(&list[i].0, &list[j].0, &faces[list[i].1].face)? {
                    let fi = list[i].1;
                    list.remove(i.max(j));
                    list.remove(i.min(j));
                    list.push((f, fi));
                    continue 'again;
                }
            }
        }
        return Ok(list);
    }
}

/// [`merge_across_seams`] for one pair: the merged face, or `None`.
fn merged_pair(
    p: &occt_topo::Face,
    q: &occt_topo::Face,
    tool_face: &occt_topo::Face,
) -> Result<Option<occt_topo::Face>> {
    use occt_topo::brep::tool as bt;
    use occt_topo::{Builder, Edge, Face, Orientation, ShapeEnum};
    let (Some(hs), loc) = bt::surface(tool_face) else {
        return Ok(None);
    };
    let axis = match &*hs {
        Surface::Cylinder(c) => *c.axis(),
        Surface::Cone(c) => *c.axis(),
        Surface::Sphere(c) => *c.axis(),
        Surface::Torus(c) => *c.axis(),
        _ => return Ok(None),
    };
    // the same sense: both pieces face the way the tool face does
    if p.as_shape().orientation() != q.as_shape().orientation()
        || p.as_shape().orientation() != tool_face.as_shape().orientation()
    {
        return Ok(None);
    }
    let pf = Face::from_shape_unchecked(p.as_shape().oriented(Orientation::Forward));
    let qf = Face::from_shape_unchecked(q.as_shape().oriented(Orientation::Forward));
    for f in [&pf, &qf] {
        match bt::surface(f) {
            (Some(s), _) if Rc::ptr_eq(&s, &hs) => {}
            _ => return Ok(None),
        }
    }
    // each face's loops in order, the outer first, each edge as the loop runs it
    let loops = |f: &Face| -> Result<Vec<Vec<Edge>>> {
        let outer = occt_brepbuilder::tools::outer_wire(f).map_err(cons("outer wire"))?;
        let mut ws = vec![outer.clone()];
        let mut ex = occt_topo::top_exp::Explorer::find(f.as_shape(), ShapeEnum::Wire);
        while ex.more() {
            let w = occt_topo::Wire::from_shape_unchecked(ex.current().clone());
            if !w.as_shape().is_same(outer.as_shape()) {
                ws.push(w);
            }
            ex.next();
        }
        let mut out = Vec::new();
        for w in ws {
            let mut l = Vec::new();
            let mut we = occt_brepadaptor::WireExplorer::with_face(&w, f).map_err(cons("wire"))?;
            while we.more() {
                l.push(we.current().clone());
                we.next().map_err(cons("wire"))?;
            }
            out.push(l);
        }
        Ok(out)
    };
    let (lp, lq) = (loops(&pf)?, loops(&qf)?);
    // the one stretch of seam the outer loops share
    let shared: Vec<(usize, usize)> = (0..lp[0].len())
        .flat_map(|i| (0..lq[0].len()).map(move |j| (i, j)))
        .filter(|&(i, j)| lp[0][i].as_shape().is_same(lq[0][j].as_shape()))
        .collect();
    let [(ip, iq)] = shared[..] else {
        return Ok(None);
    };
    let seam = &lp[0][ip];
    // the loops run the seam opposite ways (the pieces lie on either side of it, each with its
    // material on the same side of its own loop)
    if seam.as_shape().orientation() == lq[0][iq].as_shape().orientation()
        || !bt::is_closed_on_surface(seam, Some(&hs), &loc)
    {
        return Ok(None);
    }
    let pc_mid = |e: &Edge, f: &Face| -> Option<V2> {
        let (Some(c), a, b, _) = bt::curve_on_surface(e, f) else {
            return None;
        };
        c.value(0.5 * (a + b)).ok().map(|p| [p.x(), p.y()])
    };
    let (Some(up), Some(uq)) = (pc_mid(seam, &pf), pc_mid(&lq[0][iq], &qf)) else {
        return Ok(None);
    };
    let delta = up[0] - uq[0];
    if (delta.abs() - 2.0 * PI).abs() > 1e-9 || (up[1] - uq[1]).abs() > 1e-9 {
        return Ok(None);
    }
    // the merged region's spread in u
    let (mut umin, mut umax) = (f64::INFINITY, f64::NEG_INFINITY);
    for (ls, f, du) in [(&lp, &pf, 0.0), (&lq, &qf, delta)] {
        for e in ls.iter().flatten() {
            if e.as_shape().is_same(seam.as_shape()) {
                continue;
            }
            let (Some(c), a, b, _) = bt::curve_on_surface(e, f) else {
                return Ok(None);
            };
            for k in 0..=8 {
                let Ok(q2) = c.value(a + (b - a) * k as f64 / 8.0) else {
                    return Ok(None);
                };
                umin = umin.min(q2.x() + du);
                umax = umax.max(q2.x() + du);
            }
        }
    }
    if umax - umin >= 2.0 * PI - 1e-9 {
        return Ok(None);
    }
    // the surface turned so that u + s on it is u on the face's own (s centring the region)
    let s = PI - 0.5 * (umin + umax);
    let probe = [0.5 * (umin + umax), up[1]];
    let p0 = hs.value(probe[0], probe[1]).map_err(cons("seam merge"))?;
    let mut turned: Option<HSurface> = None;
    for ang in [-s, s] {
        let mut rot = occt_gp::Trsf::new();
        rot.set_rotation(&axis, ang);
        let t = Rc::new(hs.transformed(&rot).map_err(cons("seam merge"))?);
        let p1 = t
            .value(probe[0] + s, probe[1])
            .map_err(cons("seam merge"))?;
        if p0.distance(&p1) <= 1e-12 * (1.0 + from_pnt(&p0).iter().map(|x| x.abs()).sum::<f64>()) {
            turned = Some(t);
            break;
        }
    }
    let Some(ns) = turned else {
        return Ok(None);
    };
    // the merged loops: p's outer loop with the seam replaced by the rest of q's, then holes
    let n_p = lp[0].len();
    let n_q = lq[0].len();
    let mut outer: Vec<(Edge, &Face, f64)> = Vec::new();
    // q's loop from just after the seam round to just before it, then p's
    outer.extend((1..n_q).map(|k| (lq[0][(iq + k) % n_q].clone(), &qf, s + delta)));
    outer.extend((1..n_p).map(|k| (lp[0][(ip + k) % n_p].clone(), &pf, s)));
    let mut all: Vec<Vec<(Edge, &Face, f64)>> = vec![outer];
    all.extend(
        lp[1..]
            .iter()
            .map(|l| l.iter().map(|e| (e.clone(), &pf, s)).collect()),
    );
    all.extend(
        lq[1..]
            .iter()
            .map(|l| l.iter().map(|e| (e.clone(), &qf, s + delta)).collect()),
    );
    let bld = Builder;
    let nf = bld.make_face_loc(Some(ns.clone()), &loc, bt::tolerance_face(tool_face));
    for l in &all {
        let w = bld.make_wire();
        for (e, f, du) in l {
            let (Some(c), a, b, _) = bt::curve_on_surface(e, f) else {
                return Ok(None);
            };
            let mut sh = occt_gp::Trsf2d::new();
            sh.set_translation(&occt_gp::Vec2d::new(*du, 0.0));
            let c2 = c.transformed(&sh).map_err(cons("seam merge"))?;
            let tol = bt::tolerance_edge(e);
            bld.update_edge_pcurve(e, Some(Rc::new(c2)), Some(&ns), &loc, tol)
                .map_err(cons("seam merge"))?;
            bld.range_on_surface(e, Some(&ns), &loc, a, b)
                .map_err(cons("seam merge"))?;
            bld.add(w.as_shape(), e.as_shape())
                .map_err(cons("seam merge"))?;
        }
        bld.add(nf.as_shape(), w.as_shape())
            .map_err(cons("seam merge"))?;
    }
    let area = |f: &Face| {
        occt_gprop::surface_properties_eps(f.as_shape(), 1e-9, false)
            .map(|r| r.0.mass())
            .unwrap_or(f64::NAN)
    };
    let (a0, a1) = (area(&pf) + area(&qf), area(&nf));
    if (a1 - a0).abs().is_nan() || (a1 - a0).abs() > 1e-9 * a0.abs() {
        return Ok(None);
    }
    Ok(Some(Face::from_shape_unchecked(
        nf.as_shape().oriented(p.as_shape().orientation()),
    )))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The half of a ball through which the sphere's seam runs comes from the split in two pieces;
    /// they merge, but not once one of them faces the other way.
    #[test]
    fn seam_pieces_merge_only_with_the_same_sense() {
        let ball =
            occt_prim::api::MakeOneAxis::sphere_center(occt_gp::Pnt::new(0.0, 0.0, 0.0), 2.5)
                .solid()
                .unwrap()
                .into_shape();
        let tl = crate::tool::Tool::new(&ball).unwrap();
        let d = [0.6, -0.8, 0.0];
        let e1 = crate::v3::perpendicular(d);
        let fr = crate::motion::Frame::Linear {
            e1,
            e2: crate::v3::cross(d, e1),
            d,
            inv_d2: 1.0,
        };
        let split = crate::envelope::split_tool(&tl, &fr, true).unwrap();
        // the seam runs through one half only
        let two: Vec<_> = [&split.trailing, &split.leading]
            .into_iter()
            .filter(|s| s.len() == 2)
            .collect();
        assert_eq!(two.len(), 1, "the seam splits one half in two");
        for side in two {
            let (p, q) = (&side[0].0, &side[1].0);
            let tf = &tl.faces[side[0].1].face;
            assert!(merged_pair(p, q, tf).unwrap().is_some());
            let flipped = occt_topo::Face::from_shape_unchecked(q.as_shape().reversed());
            assert!(merged_pair(p, &flipped, tf).unwrap().is_none());
            let both = occt_topo::Face::from_shape_unchecked(p.as_shape().reversed());
            assert!(merged_pair(&both, &flipped, tf).unwrap().is_none());
        }
    }
}

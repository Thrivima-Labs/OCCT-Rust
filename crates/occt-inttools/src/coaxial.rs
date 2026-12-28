//! Faces whose surfaces turn about one axis meet along parallels: the circles through the points where
//! their meridians cross. Not in OCCT, which walks such a pair like any two free-form surfaces (see
//! docs/STATUS.md, "Deliberate departures"). The walk starts from sampled points and follows the tangent of
//! the section; where the two surfaces agree to high order along the crossing (equal curvature, a cubic
//! crossing) both are lost, and the faces come back unsplit. On the meridians the problem is a plane
//! curve / curve intersection, solved by `Geom2dInt_GInter`, and the section is exact: a circle, with
//! iso-parametric pcurves on the surfaces of revolution.
//!
//! The surfaces taken: a surface of revolution with a plane meridian (line, conic, Bezier or B-spline
//! basis curve, trimmed or not), and coaxial planes (normal along the axis), cylinders, cones, spheres and
//! tori. At least one of the two must be a surface of revolution; pairs of quadrics keep their analytic
//! path.
//!
//! A surface of revolution whose basis curve leaves the meridian plane (the seam circle of a ball-end
//! cutter swung about an axis across it, say) still has a meridian: each point of the basis curve turns
//! on the circle of its distance from the axis, at its height, so the meridian is the image of the basis
//! curve under p -> (|radial(p)|, h(p)), with the same parameter. It has no closed form; it is fitted by a
//! C1 piecewise cubic Hermite B-spline through exact values and derivatives, each span checked against
//! the exact image to a thousandth of the tolerance, and the crossings found on it are refined by Newton's
//! method on the exact images. The circles are placed through the exact image, and their pcurves on such
//! a surface are still exact: the iso-line v = w, whose u origin is the angle of the basis point at w.
//!
//! Where the meridians cross at high order the 2D intersector reports a cluster of roots, all within
//! tolerance of both curves. A cluster is one contact, and the signed distance between the meridians on
//! either side of it says what the contact is: a change of sign is a crossing, put where the sign changes
//! (bisection); no change is a touch, which splits nothing and is left out. A tangent zone (the meridians
//! coincide over an interval, so do the faces) is not handled here: the caller falls back to the general
//! intersection.

use std::f64::consts::TAU;
use std::sync::Arc;

use occt_geom::geom2d::{
    BSplineCurve2d, BezierCurve2d, Circle2d, Curve2d, Ellipse2d, GeomCurve2d, HCurve2d, Line2d,
    TrimmedCurve2d,
};
use occt_geom::{Curve, GeomAdaptorSurface, GeomCurve, HCurve, SurfaceType};
use occt_gp::{precision, Ax1, Ax22d, Dir2d, Pnt, Pnt2d};
use occt_int2d::ginter::InterCurveCurve;

use crate::error::Result;

type V3 = [f64; 3];

fn v(p: (f64, f64, f64)) -> V3 {
    [p.0, p.1, p.2]
}
fn sub(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn cross(a: V3, b: V3) -> V3 {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn scale(a: V3, s: f64) -> V3 {
    [a[0] * s, a[1] * s, a[2] * s]
}
fn norm(a: V3) -> f64 {
    dot(a, a).sqrt()
}

/// The common axis: origin `o`, unit direction `z`.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Axis {
    o: V3,
    z: V3,
}

impl Axis {
    fn from_ax1(a: &Ax1) -> Axis {
        Axis {
            o: v(a.location().coord()),
            z: v(a.direction().coord()),
        }
    }
    /// The signed height of `p` along the axis.
    fn h(&self, p: V3) -> f64 {
        dot(sub(p, self.o), self.z)
    }
    /// The radial part of `p` (from the axis to `p`).
    fn radial(&self, p: V3) -> V3 {
        let d = sub(p, self.o);
        sub(d, scale(self.z, dot(d, self.z)))
    }
    /// Is the line (p, d) this axis, within `tol` (distance) and the angular precision?
    fn same_line(&self, p: V3, d: V3, tol: f64) -> bool {
        norm(cross(d, self.z)) <= precision::angular() && norm(self.radial(p)) <= tol
    }
}

/// A meridian: the 2D curve (rho, h) of a face, trimmed to the face, and how a parallel maps to the face's
/// UV space when the surface is a surface of revolution (`rev`: its radial direction at u = 0 and the sense
/// of its axis against the common one).
struct Meridian {
    curve: HCurve2d,
    rev: Option<(V3, f64)>,
    /// The basis curve, when `curve` is only a fit of its image (it leaves the meridian plane).
    image_of: Option<HCurve>,
}

impl Meridian {
    /// The meridian's point and derivative at `s`: from the basis curve when the 2D curve is a fit.
    fn d1(&self, a: &Axis, s: f64, tol: f64) -> Option<(Pnt2d, (f64, f64))> {
        match &self.image_of {
            Some(c) => image_d1(c, a, s, tol).ok().flatten(),
            None => self.curve.d1(s).ok().map(|d| (d.p, (d.d1.x(), d.d1.y()))),
        }
    }
    /// The unit radial direction of the basis point at `s`, when it varies along the meridian.
    fn radial_at(&self, a: &Axis, s: f64) -> Option<V3> {
        let c = self.image_of.as_ref()?;
        let r = a.radial(v(c.value(s).ok()?.coord()));
        let n = norm(r);
        (n > 0.0).then(|| scale(r, 1.0 / n))
    }
}

/// The image of basis point `t` in the meridian half-plane (rho, h) and its derivative; None on the axis.
fn image_d1(c: &HCurve, a: &Axis, t: f64, tol: f64) -> Result<Option<(Pnt2d, (f64, f64))>> {
    let d = c.d1(t)?;
    let p = v(d.p.coord());
    let r = a.radial(p);
    let rho = norm(r);
    if rho <= tol {
        return Ok(None);
    }
    let dp = v(d.d1.coord());
    Ok(Some((
        Pnt2d::new(rho, a.h(p)),
        (dot(r, dp) / rho, dot(dp, a.z)),
    )))
}

/// The meridian of a basis curve that leaves the meridian plane, on [lo, hi]: a C1 cubic Hermite fit of
/// its image (a cubic B-spline with double knots), each span checked against the exact image at interior
/// points to `tol` / 1000 (spans halved until they pass). None if the curve comes within `tol` of the axis
/// (the image has a corner there) or the fit needs more than 4096 spans.
fn image_meridian(c: &HCurve, a: &Axis, lo: f64, hi: f64, tol: f64) -> Result<Option<Curve2d>> {
    const MAX_SPANS: usize = 4096;
    const CHECKS: usize = 7;
    let eps = tol * 1.0e-3;
    // Start from the basis curve's own pieces (a B-spline's knots), at least eight spans.
    let mut breaks: Vec<f64> = vec![lo];
    if let Curve::BSpline(bs) = c.as_ref() {
        breaks.extend(bs.knots().iter().copied().filter(|&k| k > lo && k < hi));
    }
    breaks.push(hi);
    let mut start: Vec<f64> = Vec::new();
    for w in breaks.windows(2) {
        let n = (8.0 * (w[1] - w[0]) / (hi - lo)).ceil().max(1.0) as usize;
        for i in 0..n {
            start.push(w[0] + (w[1] - w[0]) * i as f64 / n as f64);
        }
    }
    start.push(hi);

    let hermite =
        |t0: f64, m0: (Pnt2d, (f64, f64)), t1: f64, m1: (Pnt2d, (f64, f64))| -> [Pnt2d; 4] {
            let k = (t1 - t0) / 3.0;
            [
                m0.0,
                Pnt2d::new(m0.0.x() + k * m0.1 .0, m0.0.y() + k * m0.1 .1),
                Pnt2d::new(m1.0.x() - k * m1.1 .0, m1.0.y() - k * m1.1 .1),
                m1.0,
            ]
        };
    let bezier = |b: &[Pnt2d; 4], u: f64| -> (f64, f64) {
        let w = 1.0 - u;
        let c = [w * w * w, 3.0 * w * w * u, 3.0 * w * u * u, u * u * u];
        (
            (0..4).map(|i| c[i] * b[i].x()).sum(),
            (0..4).map(|i| c[i] * b[i].y()).sum(),
        )
    };

    let mut knots = vec![lo];
    let mut poles: Vec<Pnt2d> = Vec::new();
    let Some(mut m_lo) = image_d1(c, a, lo, tol)? else {
        return Ok(None);
    };
    // Spans still to fit, last first, so they come off the stack in order.
    let mut todo: Vec<(f64, f64)> = start.windows(2).rev().map(|w| (w[0], w[1])).collect();
    let mut spans = 0usize;
    let mut t_lo = lo;
    while let Some((t0, t1)) = todo.pop() {
        debug_assert!(t0 == t_lo);
        let Some(m1) = image_d1(c, a, t1, tol)? else {
            return Ok(None);
        };
        let b = hermite(t0, m_lo, t1, m1);
        let mut fits = true;
        for i in 1..=CHECKS {
            let u = i as f64 / (CHECKS + 1) as f64;
            let Some((e, _)) = image_d1(c, a, t0 + (t1 - t0) * u, tol)? else {
                return Ok(None);
            };
            let (x, y) = bezier(&b, u);
            if (x - e.x()).hypot(y - e.y()) > eps {
                fits = false;
                break;
            }
        }
        if !fits {
            let mid = 0.5 * (t0 + t1);
            if !(mid > t0 && mid < t1) || todo.len() + spans >= MAX_SPANS {
                return Ok(None);
            }
            todo.push((mid, t1));
            todo.push((t0, mid));
            continue;
        }
        spans += 1;
        if spans > MAX_SPANS {
            return Ok(None);
        }
        // A C1 join: the pole on the knot is the weighted mean of its neighbours, so it drops out with
        // the knot's multiplicity lowered to 2 (one C1 interval for the 2D intersector, not one per span).
        if poles.is_empty() {
            poles.push(b[0]);
        }
        poles.extend_from_slice(&b[1..3]);
        knots.push(t1);
        m_lo = m1;
        t_lo = t1;
    }
    let Some(m_hi) = image_d1(c, a, hi, tol)? else {
        return Ok(None);
    };
    poles.push(m_hi.0);
    let mut mults = vec![2; knots.len()];
    mults[0] = 4;
    *mults.last_mut().unwrap() = 4;
    Ok(Some(Curve2d::BSpline(BSplineCurve2d::new(
        poles, knots, mults, 3, false,
    )?)))
}

/// The common axis of two surfaces when one is a surface of revolution and the other turns about the same
/// axis.
pub(crate) fn common_axis(
    s1: &GeomAdaptorSurface,
    s2: &GeomAdaptorSurface,
    tol: f64,
) -> Option<Axis> {
    let t1 = s1.get_type();
    let t2 = s2.get_type();
    let axis = if t1 == SurfaceType::SurfaceOfRevolution {
        Axis::from_ax1(&s1.axe_of_revolution().ok()?)
    } else if t2 == SurfaceType::SurfaceOfRevolution {
        Axis::from_ax1(&s2.axe_of_revolution().ok()?)
    } else {
        return None;
    };
    (turns_about(s1, &axis, tol) && turns_about(s2, &axis, tol)).then_some(axis)
}

fn turns_about(s: &GeomAdaptorSurface, a: &Axis, tol: f64) -> bool {
    let line = |ax: &Ax1| a.same_line(v(ax.location().coord()), v(ax.direction().coord()), tol);
    match s.get_type() {
        SurfaceType::SurfaceOfRevolution => s.axe_of_revolution().is_ok_and(|ax| line(&ax)),
        SurfaceType::Plane => s.plane().is_ok_and(|p| {
            norm(cross(v(p.axis().direction().coord()), a.z)) <= precision::angular()
        }),
        SurfaceType::Cylinder => s.cylinder().is_ok_and(|c| line(c.axis())),
        SurfaceType::Cone => s.cone().is_ok_and(|c| line(c.axis())),
        SurfaceType::Torus => s.torus().is_ok_and(|c| line(c.axis())),
        SurfaceType::Sphere => s
            .sphere()
            .is_ok_and(|c| norm(a.radial(v(c.location().coord()))) <= tol),
        _ => false,
    }
}

/// The meridian of a face on `s` with UV bounds `b` (u1, u2, v1, v2), or None when it has no exact plane
/// form here (a basis curve off its meridian plane, or of a kind not converted).
fn meridian(
    s: &GeomAdaptorSurface,
    b: (f64, f64, f64, f64),
    a: &Axis,
    tol: f64,
) -> Result<Option<Meridian>> {
    let (u1, u2, v1, v2) = b;
    let trimmed = |c: Curve2d, lo: f64, hi: f64| -> Result<Option<Meridian>> {
        if !(hi > lo) || precision::is_infinite(lo) || precision::is_infinite(hi) {
            return Ok(None);
        }
        let t = TrimmedCurve2d::new(Arc::new(c), lo, hi, true, true)?;
        Ok(Some(Meridian {
            curve: Arc::new(Curve2d::Trimmed(t)),
            rev: None,
            image_of: None,
        }))
    };
    // The sense of a quadric's axis along the common one.
    let sense = |d: V3| if dot(d, a.z) < 0.0 { -1.0 } else { 1.0 };
    match s.get_type() {
        SurfaceType::Plane => {
            let p = s.plane()?;
            let h = a.h(v(p.location().coord()));
            let mut rmax: f64 = 0.0;
            for (u, w) in [(u1, v1), (u1, v2), (u2, v1), (u2, v2)] {
                if precision::is_infinite(u) || precision::is_infinite(w) {
                    return Ok(None);
                }
                rmax = rmax.max(norm(a.radial(v(s.value(u, w)?.coord()))));
            }
            let l = Line2d::from_pnt_dir(Pnt2d::new(0.0, h), Dir2d::new(1.0, 0.0)?);
            trimmed(Curve2d::Line(l), 0.0, rmax + tol)
        }
        SurfaceType::Cylinder => {
            let c = s.cylinder()?;
            let sg = sense(v(c.axis().direction().coord()));
            let h0 = a.h(v(c.location().coord()));
            let l = Line2d::from_pnt_dir(Pnt2d::new(c.radius(), h0), Dir2d::new(0.0, sg)?);
            trimmed(Curve2d::Line(l), v1, v2)
        }
        SurfaceType::Cone => {
            let c = s.cone()?;
            let sg = sense(v(c.axis().direction().coord()));
            let h0 = a.h(v(c.location().coord()));
            let ang = c.semi_angle();
            // A cone face may lie past the apex, where its radius R + v·sin(ang) is negative: its points
            // are then |R + v·sin(ang)| from the axis on the far side, and the meridian in (rho, h) is
            // the mirror image. A face across the apex has no one-sided meridian: walk it.
            let (r1, r2) = (c.ref_radius() + v1 * occt_libm::sin(ang), c.ref_radius() + v2 * occt_libm::sin(ang));
            let m = if r1 >= -tol && r2 >= -tol {
                1.0
            } else if r1 <= tol && r2 <= tol {
                -1.0
            } else {
                return Ok(None);
            };
            let l = Line2d::from_pnt_dir(
                Pnt2d::new(m * c.ref_radius(), h0),
                Dir2d::new(m * occt_libm::sin(ang), sg * occt_libm::cos(ang))?,
            );
            trimmed(Curve2d::Line(l), v1, v2)
        }
        SurfaceType::Sphere => {
            let c = s.sphere()?;
            let sg = sense(v(c.position().direction().coord()));
            let h0 = a.h(v(c.location().coord()));
            let ax = Ax22d::new(
                Pnt2d::new(0.0, h0),
                Dir2d::new(1.0, 0.0)?,
                Dir2d::new(0.0, sg)?,
            );
            trimmed(
                Curve2d::Circle(Circle2d::from_ax22d(ax, c.radius())?),
                v1,
                v2,
            )
        }
        SurfaceType::Torus => {
            let c = s.torus()?;
            if c.major_radius() < c.minor_radius() {
                return Ok(None);
            }
            let sg = sense(v(c.position().direction().coord()));
            let h0 = a.h(v(c.location().coord()));
            let ax = Ax22d::new(
                Pnt2d::new(c.major_radius(), h0),
                Dir2d::new(1.0, 0.0)?,
                Dir2d::new(0.0, sg)?,
            );
            trimmed(
                Curve2d::Circle(Circle2d::from_ax22d(ax, c.minor_radius())?),
                v1,
                v2,
            )
        }
        SurfaceType::SurfaceOfRevolution => {
            let ax = s.axe_of_revolution()?;
            let sg = sense(v(ax.direction().coord()));
            let basis = s.basis_curve()?;
            let Some(c) = basis.curve() else {
                return Ok(None);
            };
            // The meridian plane: the axis and the point of the basis curve farthest from it.
            let mut x = [0.0; 3];
            let n = 16;
            let (f, l) = (c.first_parameter().max(v1), c.last_parameter().min(v2));
            if !(l > f) || precision::is_infinite(f) || precision::is_infinite(l) {
                return Ok(None);
            }
            for i in 0..=n {
                let r = a.radial(v(c.value(f + (l - f) * i as f64 / n as f64)?.coord()));
                if norm(r) > norm(x) {
                    x = r;
                }
            }
            if norm(x) <= tol {
                return Ok(None);
            }
            let x = scale(x, 1.0 / norm(x));
            let Some(m) = plane_curve(c, a, x, tol)? else {
                // Off the meridian plane: the meridian is the image of the basis curve, fitted.
                let (lo, hi) = if c.is_periodic() { (v1, v2) } else { (f, l) };
                if !(hi > lo) {
                    return Ok(None);
                }
                return Ok(image_meridian(c, a, lo, hi, tol)?.map(|m| Meridian {
                    curve: Arc::new(m),
                    rev: Some((x, sg)),
                    image_of: Some(c.clone()),
                }));
            };
            // Its points stay on one side of the axis, or a parallel could be missed (found at -rho).
            let Some(mut me) = trimmed(m, v1, v2)? else {
                return Ok(None);
            };
            for i in 0..=n {
                if me.curve.value(v1 + (v2 - v1) * i as f64 / n as f64)?.x() < -tol {
                    return Ok(None);
                }
            }
            me.rev = Some((x, sg));
            Ok(Some(me))
        }
        _ => Ok(None),
    }
}

/// A 3D curve lying in the meridian plane (axis `a`, radial direction `x`) as the same curve in (rho, h),
/// with the same parameter; None if it leaves the plane or is of a kind not converted.
fn plane_curve(c: &HCurve, a: &Axis, x: V3, tol: f64) -> Result<Option<Curve2d>> {
    let off_plane = cross(a.z, x);
    let map = |p: &Pnt| -> Option<Pnt2d> {
        let d = sub(v(p.coord()), a.o);
        (dot(d, off_plane).abs() <= tol).then(|| Pnt2d::new(dot(d, x), dot(d, a.z)))
    };
    let map_dir = |d: V3| -> Option<Dir2d> {
        (dot(d, off_plane).abs() <= precision::angular())
            .then(|| Dir2d::new(dot(d, x), dot(d, a.z)).ok())
            .flatten()
    };
    Ok(match c.as_ref() {
        Curve::Line(l) => {
            let lin = l.lin();
            match (map(lin.location()), map_dir(v(lin.direction().coord()))) {
                (Some(p), Some(d)) => Some(Curve2d::Line(Line2d::from_pnt_dir(p, d))),
                _ => None,
            }
        }
        Curve::Circle(ci) => {
            let g = ci.circ();
            let pos = g.position();
            match (
                map(g.location()),
                map_dir(v(pos.x_direction().coord())),
                map_dir(v(pos.y_direction().coord())),
            ) {
                (Some(p), Some(dx), Some(dy)) => Some(Curve2d::Circle(Circle2d::from_ax22d(
                    Ax22d::new(p, dx, dy),
                    g.radius(),
                )?)),
                _ => None,
            }
        }
        Curve::Ellipse(e) => {
            let g = e.elips()?;
            let pos = g.position();
            match (
                map(g.location()),
                map_dir(v(pos.x_direction().coord())),
                map_dir(v(pos.y_direction().coord())),
            ) {
                (Some(p), Some(dx), Some(dy)) => Some(Curve2d::Ellipse(Ellipse2d::from_ax22d(
                    Ax22d::new(p, dx, dy),
                    g.major_radius(),
                    g.minor_radius(),
                )?)),
                _ => None,
            }
        }
        Curve::Bezier(bz) => {
            let poles: Option<Vec<Pnt2d>> = bz.poles().iter().map(map).collect();
            match (poles, bz.weights_opt()) {
                (Some(p), None) => Some(Curve2d::Bezier(BezierCurve2d::new(p)?)),
                (Some(p), Some(w)) => Some(Curve2d::Bezier(BezierCurve2d::new_rational(p, w)?)),
                _ => None,
            }
        }
        Curve::BSpline(bs) => {
            let poles: Option<Vec<Pnt2d>> = bs.poles().iter().map(map).collect();
            let Some(p) = poles else { return Ok(None) };
            let (k, m) = (bs.knots().to_vec(), bs.multiplicities().to_vec());
            Some(Curve2d::BSpline(match bs.weights_opt() {
                None => BSplineCurve2d::new(p, k, m, bs.degree(), bs.is_periodic())?,
                Some(w) => BSplineCurve2d::new_rational(
                    p,
                    w.to_vec(),
                    k,
                    m,
                    bs.degree(),
                    bs.is_periodic(),
                )?,
            }))
        }
        Curve::Trimmed(t) => {
            let Some(b) = plane_curve(t.basis_curve(), a, x, tol)? else {
                return Ok(None);
            };
            Some(Curve2d::Trimmed(TrimmedCurve2d::new(
                Arc::new(b),
                t.first_parameter(),
                t.last_parameter(),
                true,
                false,
            )?))
        }
        _ => None,
    })
}

/// A parallel where the two faces meet: its height and radius on the axis, and the meridian parameters
/// (on the first face, on the second) of the crossing.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Parallel {
    pub h: f64,
    pub rho: f64,
    pub s1: f64,
    pub s2: f64,
    /// On a surface of revolution whose basis curve leaves the meridian plane: the radial direction of the
    /// basis point at the crossing (the u origin of the parallel's iso-line), per face.
    pub xr: [Option<V3>; 2],
}

/// The signed distance from `p` to meridian `c` near parameter `t0` (Newton projection, on `c`'s range),
/// with the foot's parameter. None when the foot runs off the end of `c` (the distance there is no longer
/// across the curve).
fn signed_distance(c: &HCurve2d, p: Pnt2d, t0: f64) -> Option<(f64, f64)> {
    let (f, l) = (c.first_parameter(), c.last_parameter());
    let mut t = t0.clamp(f, l);
    for _ in 0..50 {
        let d = c.d2(t).ok()?;
        let r = (d.p.x() - p.x(), d.p.y() - p.y());
        let g = r.0 * d.d1.x() + r.1 * d.d1.y();
        let h = d.d1.x() * d.d1.x() + d.d1.y() * d.d1.y() + r.0 * d.d2.x() + r.1 * d.d2.y();
        if h <= 0.0 {
            break;
        }
        let nt = (t - g / h).clamp(f, l);
        let done = (nt - t).abs() <= 1e-15 * (1.0 + t.abs());
        t = nt;
        if done {
            break;
        }
    }
    let span = l - f;
    if t <= f + 1e-12 * span || t >= l - 1e-12 * span {
        return None;
    }
    let d = c.d1(t).ok()?;
    let len = (d.d1.x() * d.d1.x() + d.d1.y() * d.d1.y()).sqrt();
    if len == 0.0 {
        return None;
    }
    // Left of the tangent is positive.
    let s = ((p.x() - d.p.x()) * -d.d1.y() + (p.y() - d.p.y()) * d.d1.x()) / len;
    Some((s, t))
}

/// Do the meridians run within `tol` of each other along some stretch? Two consecutive samples of `c1` (of
/// 17) and the point between them within `tol` of `c2` (projected from the nearest of 65 samples of `c2`).
fn run_together(c1: &HCurve2d, c2: &HCurve2d, tol: f64) -> bool {
    const N1: usize = 16;
    const N2: usize = 64;
    let (f1, l1) = (c1.first_parameter(), c1.last_parameter());
    let (f2, l2) = (c2.first_parameter(), c2.last_parameter());
    let samples: Vec<(f64, Pnt2d)> = (0..=N2)
        .filter_map(|j| {
            let t = f2 + (l2 - f2) * j as f64 / N2 as f64;
            c2.value(t).ok().map(|p| (t, p))
        })
        .collect();
    let near = |s: f64| -> bool {
        let Ok(p) = c1.value(s) else {
            return false;
        };
        let Some(&(t0, _)) = samples
            .iter()
            .min_by(|a, b| a.1.square_distance(&p).total_cmp(&b.1.square_distance(&p)))
        else {
            return false;
        };
        signed_distance(c2, p, t0).is_some_and(|(d, _)| d.abs() <= tol)
    };
    let mut prev: Option<f64> = None;
    for i in 0..=N1 {
        let s = f1 + (l1 - f1) * i as f64 / N1 as f64;
        if near(s) {
            if let Some(sp) = prev {
                if near(0.5 * (sp + s)) {
                    return true;
                }
            }
            prev = Some(s);
        } else {
            prev = None;
        }
    }
    false
}

/// The parallels along which the faces (surfaces `s1`, `s2`, UV bounds `b1`, `b2`) meet, or None when this
/// path does not apply (no common axis, a meridian not converted, the meridians coincide over an interval).
pub(crate) fn parallels(
    s1: &GeomAdaptorSurface,
    b1: (f64, f64, f64, f64),
    s2: &GeomAdaptorSurface,
    b2: (f64, f64, f64, f64),
    tol: f64,
) -> Result<Option<(Axis, Vec<Parallel>, [Option<(V3, f64)>; 2])>> {
    let Some(a) = common_axis(s1, s2, tol) else {
        return Ok(None);
    };
    let (Some(m1), Some(m2)) = (meridian(s1, b1, &a, tol)?, meridian(s2, b2, &a, tol)?) else {
        return Ok(None);
    };
    // A tangent zone goes to the walk; with a fitted meridian, find it on samples first, as the 2D
    // intersector takes long to find two long fitted curves coincident.
    if (m1.image_of.is_some() || m2.image_of.is_some()) && run_together(&m1.curve, &m2.curve, tol) {
        return Ok(None);
    }
    let inter = InterCurveCurve::new(&m1.curve, &m2.curve, tol)?;
    if !inter.is_done() || inter.nb_segments() > 0 {
        return Ok(None);
    }
    let gi = inter.intersector();
    let mut roots: Vec<(f64, f64)> = gi
        .points()
        .iter()
        .map(|p| (p.param_on_first(), p.param_on_second()))
        .collect();
    roots.sort_by(|x, y| x.0.total_cmp(&y.0));

    let (c1, c2) = (&m1.curve, &m2.curve);
    let (f1, l1) = (c1.first_parameter(), c1.last_parameter());
    let g = |s: f64, t0: f64| -> Option<(f64, f64)> { signed_distance(c2, c1.value(s).ok()?, t0) };

    // Clusters: consecutive roots between which the meridians stay within tolerance.
    let mut clusters: Vec<Vec<(f64, f64)>> = Vec::new();
    for r in roots {
        if let Some(last) = clusters.last_mut().and_then(|c| c.last().copied()) {
            let together = (1..4).all(|k| {
                let w = k as f64 / 4.0;
                let s = last.0 + (r.0 - last.0) * w;
                let t = last.1 + (r.1 - last.1) * w;
                g(s, t).is_some_and(|(d, _)| d.abs() <= tol)
            });
            if together {
                clusters.last_mut().unwrap().push(r);
                continue;
            }
        }
        clusters.push(vec![r]);
    }

    let mut out = Vec::new();
    for cl in clusters {
        let (sa, ta) = cl[0];
        let (sb, tb) = *cl.last().unwrap();
        // The sign of the separation just outside the cluster, stepping out until it exceeds the tolerance.
        let side = |s0: f64, t0: f64, dir: f64| -> Option<(f64, f64, f64)> {
            let mut step = ((sb - sa).abs()).max(1e-9 * (l1 - f1));
            loop {
                let s = s0 + dir * step;
                if s <= f1 || s >= l1 {
                    return None;
                }
                let (d, t) = g(s, t0)?;
                if d.abs() > 2.0 * tol {
                    return Some((s, t, d));
                }
                step *= 2.0;
            }
        };
        let before = side(sa, ta, -1.0);
        let after = side(sb, tb, 1.0);
        let (s, t) = match (before, after) {
            (Some((s_lo, t_lo, d_lo)), Some((s_hi, _, d_hi))) => {
                if d_lo.signum() == d_hi.signum() {
                    // A touch: the faces stay on their sides, nothing to split.
                    continue;
                }
                // A crossing: where the separation changes sign.
                let (mut lo, mut hi, mut t) = (s_lo, s_hi, t_lo);
                for _ in 0..200 {
                    let mid = 0.5 * (lo + hi);
                    if mid <= lo || mid >= hi {
                        break;
                    }
                    match g(mid, t) {
                        Some((d, tm)) => {
                            t = tm;
                            if d.signum() == d_lo.signum() {
                                lo = mid;
                            } else {
                                hi = mid;
                            }
                        }
                        None => break,
                    }
                }
                (0.5 * (lo + hi), t)
            }
            // At the end of a meridian: the root itself.
            _ => cl[cl.len() / 2],
        };
        // A fitted meridian: refine the crossing on the exact images, and place the circle through them.
        let fitted = m1.image_of.is_some() || m2.image_of.is_some();
        let (s, t) = if fitted {
            refine(&m1, &m2, &a, s, t, tol)
        } else {
            (s, t)
        };
        let p = if fitted {
            match m1.d1(&a, s, tol) {
                Some((p, _)) => p,
                None => continue,
            }
        } else {
            c1.value(s)?
        };
        if p.x() <= tol {
            // On the axis: a point, not a circle.
            continue;
        }
        out.push(Parallel {
            h: p.y(),
            rho: p.x(),
            s1: s,
            s2: t,
            xr: [m1.radial_at(&a, s), m2.radial_at(&a, t)],
        });
    }
    Ok(Some((a, out, [m1.rev, m2.rev])))
}

/// Newton's method on the exact meridians for the crossing near (s, t): M1(s) = M2(t). Kept only where it
/// converges to a smaller gap inside both ranges; at a near-tangent crossing (the Jacobian nearly singular)
/// the bisected crossing stands.
fn refine(m1: &Meridian, m2: &Meridian, a: &Axis, s: f64, t: f64, tol: f64) -> (f64, f64) {
    let gap = |s: f64, t: f64| -> Option<(f64, f64, (f64, f64), (f64, f64))> {
        let (p1, d1) = m1.d1(a, s, tol)?;
        let (p2, d2) = m2.d1(a, t, tol)?;
        Some((p1.x() - p2.x(), p1.y() - p2.y(), d1, d2))
    };
    let (r1, l1) = (m1.curve.first_parameter(), m1.curve.last_parameter());
    let (r2, l2) = (m2.curve.first_parameter(), m2.curve.last_parameter());
    let Some((gx, gy, ..)) = gap(s, t) else {
        return (s, t);
    };
    let g0 = gx.hypot(gy);
    let (mut cs, mut ct) = (s, t);
    for _ in 0..20 {
        let Some((fx, fy, d1, d2)) = gap(cs, ct) else {
            return (s, t);
        };
        if fx.hypot(fy) == 0.0 {
            break;
        }
        // [d1 | -d2] (ds, dt) = -(fx, fy)
        let det = -d1.0 * d2.1 + d2.0 * d1.1;
        if det.abs() <= 1.0e-6 * d1.0.hypot(d1.1) * d2.0.hypot(d2.1) {
            return (s, t);
        }
        let ds = (fx * d2.1 - fy * d2.0) / det;
        let dt = (fx * d1.1 - fy * d1.0) / det;
        let (ns, nt) = (cs + ds, ct + dt);
        if !(ns >= r1 && ns <= l1 && nt >= r2 && nt <= l2) {
            return (s, t);
        }
        let done = ds.abs() <= 1.0e-15 * (1.0 + cs.abs()) && dt.abs() <= 1.0e-15 * (1.0 + ct.abs());
        cs = ns;
        ct = nt;
        if done {
            break;
        }
    }
    match gap(cs, ct) {
        Some((fx, fy, ..)) if fx.hypot(fy) < g0 => (cs, ct),
        _ => (s, t),
    }
}

/// The circle of parallel `p` about axis `a`, its x direction `x` (perpendicular to the axis).
pub(crate) fn circle(a: &Axis, p: &Parallel, x: V3) -> Result<HCurve> {
    let c = [
        a.o[0] + a.z[0] * p.h,
        a.o[1] + a.z[1] * p.h,
        a.o[2] + a.z[2] * p.h,
    ];
    let ax = occt_gp::Ax2::new(
        Pnt::new(c[0], c[1], c[2]),
        occt_gp::Dir::new(a.z[0], a.z[1], a.z[2])?,
        occt_gp::Dir::new(x[0], x[1], x[2])?,
    )?;
    let circ = occt_gp::Circ::new(ax, p.rho)?;
    Ok(Arc::new(Curve::Circle(occt_geom::Circle::from_circ(&circ))))
}

/// The x direction for the circles: the first surface of revolution's radial direction at u = 0.
pub(crate) fn x_direction(a: &Axis, rev: &[Option<(V3, f64)>; 2]) -> V3 {
    if let Some((x, _)) = rev[0].or(rev[1]) {
        return x;
    }
    let t = if a.z[0].abs() < 0.9 {
        [1.0, 0.0, 0.0]
    } else {
        [0.0, 1.0, 0.0]
    };
    let x = cross(cross(a.z, t), a.z);
    scale(x, 1.0 / norm(x))
}

/// The pcurve of a parallel (circle with x direction `x`, parameter = angle) on a surface of revolution
/// whose radial direction at u = 0 is `xr` and whose axis has sense `sg` along the common axis, at meridian
/// parameter `w`: the iso-line v = w.
pub(crate) fn iso_pcurve(a: &Axis, x: V3, xr: V3, sg: f64, w: f64) -> Result<HCurve2d> {
    // The angle of x from xr, turning about the surface's own axis.
    let zs = scale(a.z, sg);
    let u0 = dot(cross(xr, x), zs).atan2(dot(xr, x));
    let u0 = if u0 < -1e-12 { u0 + TAU } else { u0.max(0.0) };
    let l = Line2d::from_pnt_dir(Pnt2d::new(u0, w), Dir2d::new(sg, 0.0)?);
    Ok(Arc::new(Curve2d::Trimmed(TrimmedCurve2d::new(
        Arc::new(Curve2d::Line(l)),
        0.0,
        TAU,
        true,
        true,
    )?)))
}

/// Is the face's surface one this path may take over from the general intersection?
pub(crate) fn applies(t1: SurfaceType, t2: SurfaceType) -> bool {
    t1 == SurfaceType::SurfaceOfRevolution || t2 == SurfaceType::SurfaceOfRevolution
}

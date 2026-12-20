//! GeomBndLib 2D curves (ModelingData/TKGeomBase/GeomBndLib, OCCT 8.0.2), which BndLib_Add2dCurve::Add delegates
//! to: GeomBndLib_Curve2d (adaptor constructor), Line2d, Circle2d, Ellipse2d, Hyperbola2d, Parabola2d,
//! BezierCurve2d, BSplineCurve2d (poles of the segmented copy), OffsetCurve2d (line and circle shortcuts, else
//! GeomBndLib_OtherCurve2d::Box: 67 samples enlarged by 1.5 times the largest midpoint deflection).
//! BoxOptimal (math_PSO + math_BrentMinimum) is ported for the analytic curves only, where it is Box.

use crate::bndlib::{open_max_2d, open_min_2d, open_min_max_2d};
use crate::error::{Error, Result};
use crate::util::mx;
use crate::BndBox2d;
use occt_bspl::epsilon;
use occt_geom::geom2d::{BSplineCurve2d, BezierCurve2d, Curve2d, GeomCurve2d, OffsetCurve2d};
use occt_geom::{CurveType, Geom2dAdaptorCurve};
use occt_gp::precision::{confusion, is_negative_infinite as neg_inf, is_positive_infinite as pos_inf, p_confusion, square_confusion};
use occt_gp::{elclib, sin_cos, Circ2d, Elips2d, Hypr2d, Lin2d, Parab2d, Pnt2d, Vec2d, XY};
use std::f64::consts::PI;

fn geom_err(_: occt_geom::Error) -> Error {
    Error::Failure("GeomBndLib: geometry evaluation failed")
}
fn gp_err(_: occt_gp::Error) -> Error {
    Error::Failure("GeomBndLib: gp construction failed")
}
#[inline]
fn c2(v: &XY, k: usize) -> f64 {
    if k == 0 { v.x } else { v.y }
}

/// GeomBndLib_Line2d::Box(gp_Lin2d, U1, U2, Tol).
pub fn line2d_box(l: &Lin2d, u1: f64, u2: f64, tol: f64) -> Result<BndBox2d> {
    let mut b = BndBox2d::new();
    let d = *l.direction();
    if neg_inf(u1) {
        if neg_inf(u2) {
            return Err(Error::Failure("GeomBndLib_Line2d::Box - bad parameter"));
        } else if pos_inf(u2) {
            open_min_max_2d(&d, &mut b);
            b.add_pnt(&elclib::value_lin2d(0., l));
        } else {
            open_min_2d(&d, &mut b);
            b.add_pnt(&elclib::value_lin2d(u2, l));
        }
    } else if pos_inf(u1) {
        if neg_inf(u2) {
            open_min_max_2d(&d, &mut b);
            b.add_pnt(&elclib::value_lin2d(0., l));
        } else if pos_inf(u2) {
            return Err(Error::Failure("GeomBndLib_Line2d::Box - bad parameter"));
        } else {
            open_max_2d(&d, &mut b);
            b.add_pnt(&elclib::value_lin2d(u2, l));
        }
    } else {
        b.add_pnt(&elclib::value_lin2d(u1, l));
        if neg_inf(u2) {
            open_min_2d(&d, &mut b);
        } else if pos_inf(u2) {
            open_max_2d(&d, &mut b);
        } else {
            b.add_pnt(&elclib::value_lin2d(u2, l));
        }
    }
    b.enlarge(tol);
    Ok(b)
}

fn conic2d_full(ra: f64, rb: f64, o: &XY, xd: &XY, yd: &XY, tol: f64) -> BndBox2d {
    let mut b = BndBox2d::new();
    let mut mnv = [0.; 2];
    let mut mxv = [0.; 2];
    for k in 0..2 {
        let (xk, yk) = (c2(xd, k), c2(yd, k));
        let amp = (ra * ra * xk * xk + rb * rb * yk * yk).sqrt();
        mnv[k] = c2(o, k) - amp;
        mxv[k] = c2(o, k) + amp;
    }
    b.update(mnv[0], mnv[1], mxv[0], mxv[1]);
    b.enlarge(tol);
    b
}

#[allow(clippy::too_many_arguments)]
fn conic2d_arc(ra: f64, rb: f64, o: &XY, xd: &XY, yd: &XY, u1: f64, u2: f64, tol: f64, circle: bool) -> BndBox2d {
    if u2 - u1 >= 2. * PI - p_confusion() {
        return conic2d_full(ra, rb, o, xd, yd, tol);
    }
    let eval = |t: f64| {
        let (s, c) = sin_cos(t);
        let (a, bb) = (ra * c, rb * s);
        Pnt2d::new(o.x + a * xd.x + bb * yd.x, o.y + a * xd.y + bb * yd.y)
    };
    let mut b = BndBox2d::new();
    b.add_pnt(&eval(u1));
    b.add_pnt(&eval(u2));
    for k in 0..2 {
        let (xk, yk) = (c2(xd, k), c2(yd, k));
        let tmin = if xk.abs() > occt_gp::gp::resolution() {
            let t = if circle { (yk / xk).atan() } else { ((rb * yk) / (ra * xk)).atan() };
            elclib::in_period(t, 0., 2. * PI)
        } else {
            PI / 2.
        };
        let tmax = if tmin <= PI { tmin + PI } else { tmin - PI };
        let tk = elclib::in_period(tmin, u1, u1 + 2. * PI);
        if tk >= u1 && tk <= u2 {
            b.add_pnt(&eval(tmin));
        }
        let tk = elclib::in_period(tmax, u1, u1 + 2. * PI);
        if tk >= u1 && tk <= u2 {
            b.add_pnt(&eval(tmax));
        }
    }
    b.enlarge(tol);
    b
}

/// GeomBndLib_Circle2d::Box(gp_Circ2d, U1, U2, Tol).
pub fn circle2d_box(c: &Circ2d, u1: f64, u2: f64, tol: f64) -> BndBox2d {
    let p = c.position();
    conic2d_arc(c.radius(), c.radius(), &c.location().0, &p.x_direction().xy(), &p.y_direction().xy(), u1, u2, tol, true)
}
/// GeomBndLib_Ellipse2d::Box(gp_Elips2d, U1, U2, Tol).
pub fn ellipse2d_box(e: &Elips2d, u1: f64, u2: f64, tol: f64) -> BndBox2d {
    let p = e.position();
    conic2d_arc(e.major_radius(), e.minor_radius(), &e.location().0, &p.x_direction().xy(), &p.y_direction().xy(), u1, u2, tol, false)
}

fn open2d_box(u1: f64, u2: f64, tol: f64, name: &'static str, value: impl Fn(f64) -> Pnt2d, finite: impl FnOnce(&mut BndBox2d)) -> Result<BndBox2d> {
    let mut b = BndBox2d::new();
    let all_min = |b: &mut BndBox2d| {
        b.open_x_min();
        b.open_y_min();
    };
    let all_max = |b: &mut BndBox2d| {
        b.open_x_max();
        b.open_y_max();
    };
    if neg_inf(u1) {
        if neg_inf(u2) {
            return Err(Error::Failure(name));
        } else if pos_inf(u2) {
            all_max(&mut b);
        } else {
            b.add_pnt(&value(u2));
        }
        all_min(&mut b);
    } else if pos_inf(u1) {
        if neg_inf(u2) {
            all_min(&mut b);
        } else if pos_inf(u2) {
            return Err(Error::Failure(name));
        } else {
            b.add_pnt(&value(u2));
        }
        all_max(&mut b);
    } else {
        b.add_pnt(&value(u1));
        if neg_inf(u2) {
            all_min(&mut b);
        } else if pos_inf(u2) {
            all_max(&mut b);
        } else {
            finite(&mut b);
        }
    }
    b.enlarge(tol);
    Ok(b)
}

/// GeomBndLib_Hyperbola2d::Box(gp_Hypr2d, U1, U2, Tol).
pub fn hyperbola2d_box(h: &Hypr2d, u1: f64, u2: f64, tol: f64) -> Result<BndBox2d> {
    open2d_box(u1, u2, tol, "GeomBndLib_Hyperbola2d::Box - bad parameter", |u| elclib::value_hypr2d(u, h), |b| {
        b.add_pnt(&elclib::value_hypr2d(u1, h));
        b.add_pnt(&elclib::value_hypr2d(u2, h));
        if u1 * u2 < 0. {
            b.add_pnt(&elclib::value_hypr2d(0., h));
        }
        let pos = h.axis();
        let xd = pos.x_direction().xy();
        let yd = pos.y_direction().xy();
        let (rmaj, rmin) = (h.major_radius(), h.minor_radius());
        let eps = epsilon(1.);
        for i in 0..2 {
            let a = rmin * c2(&yd, i);
            let bb = rmaj * c2(&xd, i);
            let abp = (a + bb).abs();
            let bam = (bb - a).abs();
            if abp < eps || bam < eps {
                continue;
            }
            let t3 = 0.5 * (bam / abp).ln();
            if t3 < u1 || t3 > u2 {
                continue;
            }
            b.add_pnt(&elclib::value_hypr2d(t3, h));
        }
    })
}
/// GeomBndLib_Parabola2d::Box(gp_Parab2d, U1, U2, Tol).
pub fn parabola2d_box(p: &Parab2d, u1: f64, u2: f64, tol: f64) -> Result<BndBox2d> {
    open2d_box(u1, u2, tol, "GeomBndLib_Parabola2d::Box - bad parameter", |u| elclib::value_parab2d(u, p), |b| {
        b.add_pnt(&elclib::value_parab2d(u2, p));
        if u1 * u2 < 0. {
            b.add_pnt(&elclib::value_parab2d(0., p));
        }
    })
}

/// GeomBndLib_BezierCurve2d::Box(U1, U2, Tol): the poles of the segmented copy.
pub fn bezier2d_box(bz: &BezierCurve2d, u1: f64, u2: f64, tol: f64) -> Result<BndBox2d> {
    let (f, l) = (bz.first_parameter(), bz.last_parameter());
    let t1 = mx(u1, f);
    let t2 = crate::util::mn(u2, l);
    let seg;
    let c = if (f - t1).abs() > p_confusion() || (l - t2).abs() > p_confusion() {
        let mut s = bz.clone();
        s.segment(t1, t2).map_err(geom_err)?;
        seg = s;
        &seg
    } else {
        bz
    };
    let mut b = BndBox2d::new();
    for p in c.poles_xy() {
        b.add_pnt(&Pnt2d::new(p[0], p[1]));
    }
    b.enlarge(tol);
    Ok(b)
}

/// GeomBndLib_BSplineCurve2d::Box(U1, U2, Tol): the poles of the segmented copy.
/// For periodic curves, parameter ranges crossing past a period boundary are adjusted into the period
/// without clipping off the wrapped portion, and ranges spanning at least one full period use all poles.
pub fn bspline2d_box(bs: &BSplineCurve2d, u1: f64, u2: f64, tol: f64) -> Result<BndBox2d> {
    let (f, l) = (bs.first_parameter(), bs.last_parameter());
    let mut b = BndBox2d::new();
    if bs.is_periodic() && (u1 < f - p_confusion() || u2 > l + p_confusion()) {
        let period = l - f;
        if u2 < u1 || (u2 - u1) >= period - p_confusion() {
            for p in bs.poles_xy() {
                b.add_pnt(&Pnt2d::new(p[0], p[1]));
            }
        } else if (u2 - u1) <= p_confusion() {
            b.add_pnt(&bs.d0(u1).map_err(geom_err)?);
            b.add_pnt(&bs.d0(u2).map_err(geom_err)?);
        } else {
            let (t1, t2) = elclib::adjust_periodic(f, l, p_confusion(), u1, u2);
            let span = t2 - t1;
            if span >= period - p_confusion() {
                for p in bs.poles_xy() {
                    b.add_pnt(&Pnt2d::new(p[0], p[1]));
                }
            } else {
                let mut seg_tol = p_confusion();
                let cross1 = (t2 - period - t1).abs();
                let cross2 = (t1 - period - t2).abs();
                let min_diff = crate::util::mn(span.abs(), crate::util::mn(cross1, cross2));
                if min_diff < seg_tol {
                    seg_tol = min_diff * 0.01;
                }
                let mut s = bs.clone();
                s.segment(t1, t2, seg_tol).map_err(geom_err)?;
                for p in s.poles_xy() {
                    b.add_pnt(&Pnt2d::new(p[0], p[1]));
                }
            }
        }
        b.enlarge(tol);
        return Ok(b);
    }
    let mut t1 = mx(u1, f);
    let mut t2 = crate::util::mn(u2, l);
    if t2 < t1 {
        t1 = f;
        t2 = l;
    }
    let seg;
    let c = if (f - t1).abs() > p_confusion() || (l - t2).abs() > p_confusion() {
        let mut s = bs.clone();
        s.segment(t1, t2, p_confusion()).map_err(geom_err)?;
        seg = s;
        &seg
    } else {
        bs
    };
    for p in c.poles_xy() {
        b.add_pnt(&Pnt2d::new(p[0], p[1]));
    }
    b.enlarge(tol);
    Ok(b)
}

/// GeomBndLib_OtherCurve2d::Box(U1, U2, Tol) (FillBox2d with N = 33, weakness 1.5).
fn other2d_box(c: &Geom2dAdaptorCurve, u1: f64, u2: f64, tol: f64) -> Result<BndBox2d> {
    let d0 = |u: f64| c.d0(u).map_err(geom_err);
    let n = 33;
    let mut b1 = BndBox2d::new();
    let mut p1 = d0(u1)?;
    b1.add_pnt(&p1);
    let mut p = u1;
    let mut dp = u2 - u1;
    let mut t = 0.0f64;
    if dp.abs() > p_confusion() {
        dp /= (2 * n) as f64;
        for _ in 1..=n {
            p += dp;
            let p2 = d0(p)?;
            b1.add_pnt(&p2);
            p += dp;
            let p3 = d0(p)?;
            b1.add_pnt(&p3);
            let pc = Pnt2d::new((p1.0.x + p3.0.x) / 2.0, (p1.0.y + p3.0.y) / 2.0);
            t = mx(t, pc.distance(&p2));
            p1 = p3;
        }
    } else {
        b1.add_pnt(&d0(u1)?);
        b1.add_pnt(&d0(u2)?);
    }
    b1.enlarge(1.5 * t);
    let (x, y, xx, yy) = b1.get()?;
    let mut b = BndBox2d::new();
    b.update(x, y, xx, yy);
    b.enlarge(tol);
    Ok(b)
}

fn try_offset_line2d(basis: &Curve2d, off: &OffsetCurve2d, u1: f64, u2: f64, tol: f64) -> Result<BndBox2d> {
    let Curve2d::Line(line) = basis else { return Ok(BndBox2d::new()) };
    let bl = line.lin2d();
    let d = bl.direction();
    let mut n = Vec2d::new(d.y(), -d.x());
    if n.square_magnitude() <= square_confusion() {
        return Ok(BndBox2d::new());
    }
    n.normalize().map_err(gp_err)?;
    n.multiply(off.offset());
    let loc = bl.location().translated(&n);
    let mut b = line2d_box(&Lin2d::new(loc, *d), u1, u2, 0.)?;
    b.enlarge(tol);
    Ok(b)
}

fn try_offset_circle2d(basis: &Curve2d, off: &OffsetCurve2d, u1: f64, u2: f64, tol: f64) -> Result<BndBox2d> {
    let Curve2d::Circle(circle) = basis else { return Ok(BndBox2d::new()) };
    let bc = circle.circ2d();
    let umid = 0.5 * (u1 + u2);
    let (p, v1) = elclib::d1_circ2d(umid, &bc);
    if v1.square_magnitude() <= square_confusion() {
        return Ok(BndBox2d::new());
    }
    let mut n = Vec2d::new(v1.y(), -v1.x());
    if n.square_magnitude() <= square_confusion() {
        return Ok(BndBox2d::new());
    }
    n.normalize().map_err(gp_err)?;
    let mut radial = Vec2d::from_points(bc.location(), &p);
    if radial.square_magnitude() <= square_confusion() {
        return Ok(BndBox2d::new());
    }
    radial.normalize().map_err(gp_err)?;
    let sign = n.dot(&radial);
    if (sign.abs() - 1.0).abs() > 1e-9 {
        return Ok(BndBox2d::new());
    }
    let new_radius = bc.radius() + off.offset() * sign;
    let mut b = BndBox2d::new();
    if new_radius > confusion() {
        let mut oc = bc;
        oc.set_radius(new_radius).map_err(gp_err)?;
        b = circle2d_box(&oc, u1, u2, 0.);
    } else if new_radius.abs() <= confusion() {
        b.add_pnt(bc.location());
    } else {
        return Ok(BndBox2d::new());
    }
    b.enlarge(tol);
    Ok(b)
}

/// GeomBndLib_OffsetCurve2d::Box(U1, U2, Tol).
fn offset2d_box(c: &Geom2dAdaptorCurve, off: &OffsetCurve2d, u1: f64, u2: f64, tol: f64) -> Result<BndBox2d> {
    let basis = off.basis_curve();
    let b = try_offset_line2d(basis, off, u1, u2, tol)?;
    if !b.is_void() {
        return Ok(b);
    }
    let b = try_offset_circle2d(basis, off, u1, u2, tol)?;
    if !b.is_void() {
        return Ok(b);
    }
    // Geom2dAdaptor_Curve(myGeom): the offset curve on its own bounds; only D0 is used, which does not depend on
    // the bounds, so the caller's adaptor serves.
    other2d_box(c, u1, u2, tol)
}

/// GeomBndLib_Curve2d(adaptor).Box(U1, U2, Tol).
pub fn curve2d_box(c: &Geom2dAdaptorCurve, u1: f64, u2: f64, tol: f64) -> Result<BndBox2d> {
    let none = || Error::Failure("Geom2dAdaptor_Curve: no such curve");
    match c.get_type() {
        CurveType::Line => line2d_box(&c.line().map_err(geom_err)?, u1, u2, tol),
        CurveType::Circle => Ok(circle2d_box(&c.circle().map_err(geom_err)?, u1, u2, tol)),
        CurveType::Ellipse => Ok(ellipse2d_box(&c.ellipse().map_err(geom_err)?, u1, u2, tol)),
        CurveType::Hyperbola => hyperbola2d_box(&c.hyperbola().map_err(geom_err)?, u1, u2, tol),
        CurveType::Parabola => parabola2d_box(&c.parabola().map_err(geom_err)?, u1, u2, tol),
        CurveType::BezierCurve => bezier2d_box(c.bezier().ok_or_else(none)?, u1, u2, tol),
        CurveType::BSplineCurve => bspline2d_box(c.bspline().ok_or_else(none)?, u1, u2, tol),
        CurveType::OffsetCurve => offset2d_box(c, c.offset_curve().ok_or_else(none)?, u1, u2, tol),
        CurveType::OtherCurve => other2d_box(c, u1, u2, tol),
    }
}

/// BndLib_Add2dCurve::Add(C, U1, U2, Tol, B).
pub fn add_curve2d_range(c: &Geom2dAdaptorCurve, u1: f64, u2: f64, tol: f64, b: &mut BndBox2d) -> Result<()> {
    let r = curve2d_box(c, u1, u2, tol)?;
    b.add(&r);
    Ok(())
}
/// BndLib_Add2dCurve::Add(C, Tol, B).
pub fn add_curve2d(c: &Geom2dAdaptorCurve, tol: f64, b: &mut BndBox2d) -> Result<()> {
    add_curve2d_range(c, c.first_parameter(), c.last_parameter(), tol, b)
}
/// BndLib_Add2dCurve::AddOptimal(C, U1, U2, Tol, B) (analytic curves only).
pub fn add_curve2d_optimal_range(c: &Geom2dAdaptorCurve, u1: f64, u2: f64, tol: f64, b: &mut BndBox2d) -> Result<()> {
    match c.get_type() {
        CurveType::Line | CurveType::Circle | CurveType::Ellipse | CurveType::Hyperbola | CurveType::Parabola => add_curve2d_range(c, u1, u2, tol, b),
        _ => Err(Error::Failure("GeomBndLib: BoxOptimal of free-form 2D curves (math_PSO/Brent) is not ported")),
    }
}
/// BndLib_Add2dCurve::AddOptimal(C, Tol, B) (analytic curves only).
pub fn add_curve2d_optimal(c: &Geom2dAdaptorCurve, tol: f64, b: &mut BndBox2d) -> Result<()> {
    add_curve2d_optimal_range(c, c.first_parameter(), c.last_parameter(), tol, b)
}

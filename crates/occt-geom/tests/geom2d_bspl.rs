//! Geom2d Bezier and B-spline curves against OCCT 8.0.2 goldens (oracle/geom2d_bspl.cpp).

mod common;
mod geom2d_common;

use common::{run, In, Out, Put, R, UNKNOWN};
use geom2d_common::{curve_op, eval, ov, shape, In2d};
use occt_bspl::bsplclib::BSplKnotDistribution;
use occt_geom::geom2d::*;
use occt_gp::precision;

fn bspl(i: &mut In) -> occt_geom::Result<BSplineCurve2d> {
    match i.curve2d()? {
        Curve2d::BSpline(b) => Ok(b),
        c => panic!("not a B-spline: {}", c.type_name()),
    }
}
fn bez(i: &mut In) -> occt_geom::Result<BezierCurve2d> {
    match i.curve2d()? {
        Curve2d::Bezier(b) => Ok(b),
        c => panic!("not a Bezier: {}", c.type_name()),
    }
}

fn dump(b: &BSplineCurve2d) -> R {
    let mut o = Out::default();
    for x in [b.degree() as f64, b.is_periodic() as i32 as f64, b.is_rational() as i32 as f64, b.nb_poles() as f64, b.nb_knots() as f64] {
        x.put(&mut o);
    }
    for k in 1..=b.nb_poles() {
        b.pole(k)?.put(&mut o);
        b.weight(k)?.put(&mut o);
    }
    for k in 1..=b.nb_knots() {
        b.knot(k)?.put(&mut o);
        b.multiplicity(k)?.put(&mut o);
    }
    for x in [b.first_parameter(), b.last_parameter(), shape(b.continuity()), b.is_closed() as i32 as f64] {
        x.put(&mut o);
    }
    Ok(o.0)
}
fn dumpz(b: &BezierCurve2d) -> R {
    let mut o = Out::default();
    for x in [b.degree() as f64, b.is_rational() as i32 as f64, b.is_closed() as i32 as f64] {
        x.put(&mut o);
    }
    for k in 1..=b.nb_poles() {
        b.pole(k)?.put(&mut o);
        b.weight(k)?.put(&mut o);
    }
    Ok(o.0)
}

fn distribution(d: BSplKnotDistribution) -> f64 {
    match d {
        BSplKnotDistribution::NonUniform => 0.0,
        BSplKnotDistribution::Uniform => 1.0,
        BSplKnotDistribution::QuasiUniform => 2.0,
        BSplKnotDistribution::PiecewiseBezier => 3.0,
    }
}

fn ops(op: &str, i: &mut In) -> R {
    if let Some(r) = curve_op(op, i) {
        return r;
    }
    match op {
        "bs_mod" => {
            let c = bspl(i);
            let (code, i1, i2, m) = (i.int(), i.int(), i.int(), i.int());
            let (x1, x2, wt, p, u) = (i.f(), i.f(), i.f(), i.pnt2d(), i.f());
            let mut d = c?;
            let deg = d.degree();
            let mut res = 0.0;
            match code {
                0 => d.increase_degree((deg + m.abs()).min(25) + if m < 0 { 30 } else { 0 })?,
                1 => d.increase_multiplicity(i1, m)?,
                2 => d.increase_multiplicity_range(i1.min(i2), i1.max(i2), m)?,
                3 => d.increment_multiplicity(i1.min(i2), i1.max(i2), m)?,
                4 => d.insert_knot(x1, m, if i2 % 2 != 0 { 0.0 } else { 1e-3 })?,
                5 => d.insert_knots(&[x1.min(x2), x1.max(x2)], &[m, i2 % 3], if i1 % 2 != 0 { 0.0 } else { 1e-3 }, i2 % 2 == 0)?,
                6 => d.insert_pole_after(i1, p, wt)?,
                7 => d.remove_pole(i1)?,
                8 => d.segment(x1, x2, if i2 % 2 != 0 { precision::p_confusion() } else { 1e-3 })?,
                9 => d.set_knot(i1, x1)?,
                10 => d.set_periodic(),
                11 => d.set_origin(i1)?,
                12 => d.set_not_periodic(),
                13 => d.set_pole_weight(i1, p, wt)?,
                14 => d.set_weight(i1, wt)?,
                _ => res = if d.remove_knot(i1, m, if i2 % 2 != 0 { 1e-3 } else { 1e3 })? { 1.0 } else { 0.0 },
            }
            let mut o = vec![res];
            o.extend(dump(&d)?);
            o.extend(eval(&Curve2d::BSpline(d), u)?);
            Ok(o)
        }
        "bs_locate" => {
            let c = bspl(i);
            let (u, tol) = (i.f(), i.f());
            let c = c?;
            let (k1, k2) = c.locate_u(u, tol, false);
            let (f1, f2) = c.locate_u(u, tol, true);
            out!(
                k1,
                k2,
                f1,
                f2,
                c.periodic_normalization(u),
                c.first_u_knot_index(),
                c.last_u_knot_index(),
                distribution(c.knot_distribution()),
                c.start_point(),
                c.end_point()
            )
        }
        "bs_resolution" => {
            let c = bspl(i);
            let t = i.f();
            out!(c?.resolution(t))
        }
        "bs_local" => {
            let c = bspl(i);
            let (u, k1, k2, n) = (i.f(), i.int(), i.int(), i.int());
            let c = c?;
            ov(out!(
                c.local_d0(u, k1, k2)?,
                c.local_d1(u, k1, k2)?,
                c.local_d2(u, k1, k2)?,
                c.local_d3(u, k1, k2)?,
                c.local_dn(u, k1, k2, n)?
            ))
        }
        "bs_isg1" => {
            let c = bspl(i);
            let (a, b, t) = (i.f(), i.f(), i.f());
            out!(c?.is_g1(a, b, t)?)
        }
        "bz_mod" => {
            let c = bez(i);
            let (code, i1, dg) = (i.int(), i.int(), i.int());
            let (x1, x2, wt, p, u) = (i.f(), i.f(), i.f(), i.pnt2d(), i.f());
            let mut d = c?;
            match code {
                0 => d.increase(dg)?,
                1 => d.insert_pole_after(i1, p, wt)?,
                2 => d.remove_pole(i1)?,
                3 => d.segment(x1, x2)?,
                4 => d.set_pole(i1, p)?,
                5 => d.set_weight(i1, wt)?,
                6 => d.reverse(),
                _ => return out!(d.resolution(x1 * 0.5 + 1e-9)),
            }
            let mut o = dumpz(&d)?;
            o.extend(eval(&Curve2d::Bezier(d), u)?);
            Ok(o)
        }
        _ => Err(UNKNOWN),
    }
}

#[test]
fn geom2d_bezier_and_bspline() {
    run("geom2d_bspl", ops, |_| 0);
}

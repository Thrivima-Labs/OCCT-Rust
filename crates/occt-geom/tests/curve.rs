//! 3D curves (Line, conics, TrimmedCurve, BezierCurve, BSplineCurve) against OCCT 8.0.2
//! (goldens/geom_curve.json from oracle/geom_curve.cpp).

mod common;

use std::sync::Arc;

use common::{run, In, Out, Put, R, UNKNOWN};
use occt_geom::*;

fn bspline(i: &mut In) -> Result<BSplineCurve> {
    let deg = i.int();
    let periodic = i.bool();
    let nk = i.int() as usize;
    let knots = i.fs(nk);
    let mults = i.ints(nk);
    let np = i.int() as usize;
    let poles = i.pnts(np);
    if i.bool() {
        let w = i.fs(np);
        BSplineCurve::new_rational(poles, w, knots, mults, deg, periodic, true)
    } else {
        BSplineCurve::new(poles, knots, mults, deg, periodic)
    }
}

fn bezier(i: &mut In) -> Result<BezierCurve> {
    let np = i.int() as usize;
    let poles = i.pnts(np);
    if i.bool() {
        let w = i.fs(np);
        BezierCurve::new_rational(poles, w)
    } else {
        BezierCurve::new(poles)
    }
}

fn curve(i: &mut In) -> Result<Curve> {
    Ok(match i.int() {
        0 => Line::new(i.ax1()).into(),
        1 => {
            let a = i.ax2();
            Circle::new(a, i.f())?.into()
        }
        2 => {
            let a = i.ax2();
            let (r1, r2) = (i.f(), i.f());
            Ellipse::new(a, r1, r2)?.into()
        }
        3 => {
            let a = i.ax2();
            let (r1, r2) = (i.f(), i.f());
            Hyperbola::new(a, r1, r2)?.into()
        }
        4 => {
            let a = i.ax2();
            Parabola::new(a, i.f())?.into()
        }
        5 => bezier(i)?.into(),
        6 => bspline(i)?.into(),
        7 => {
            let (u1, u2) = (i.f(), i.f());
            let b = curve(i)?;
            // The stored trims are written: rebuild them as-is (sense true, no periodic adjustment).
            TrimmedCurve::new(Arc::new(b), u1, u2, true, false)?.into()
        }
        k => panic!("curve kind {k}"),
    })
}

fn put_bs(o: &mut Out, c: &BSplineCurve) {
    (c.degree(), c.is_periodic(), c.nb_knots()).put3(o);
    c.knots().to_vec().put(o);
    for m in c.multiplicities() {
        m.put(o);
    }
    c.nb_poles().put(o);
    for p in c.poles() {
        p.put(o);
    }
    c.is_rational().put(o);
    if c.is_rational() {
        c.weights().put(o);
    }
}
fn put_bz(o: &mut Out, c: &BezierCurve) {
    c.nb_poles().put(o);
    for p in c.poles() {
        p.put(o);
    }
    c.is_rational().put(o);
    if c.is_rational() {
        c.weights().put(o);
    }
}
fn put_curve(o: &mut Out, c: &Curve) {
    match c {
        Curve::Line(l) => {
            0.0.put(o);
            l.position().put(o);
        }
        Curve::Circle(c) => {
            1.0.put(o);
            c.position().put(o);
            c.radius().put(o);
        }
        Curve::Ellipse(c) => {
            2.0.put(o);
            c.position().put(o);
            c.major_radius().put(o);
            c.minor_radius().put(o);
        }
        Curve::Hyperbola(c) => {
            3.0.put(o);
            c.position().put(o);
            c.major_radius().put(o);
            c.minor_radius().put(o);
        }
        Curve::Parabola(c) => {
            4.0.put(o);
            c.position().put(o);
            c.focal().put(o);
        }
        Curve::Bezier(c) => {
            5.0.put(o);
            put_bz(o, c);
        }
        Curve::BSpline(c) => {
            6.0.put(o);
            put_bs(o, c);
        }
        Curve::Trimmed(t) => {
            7.0.put(o);
            t.first_parameter().put(o);
            t.last_parameter().put(o);
            put_curve(o, t.basis_curve());
        }
        Curve::Offset(_) => panic!("offset curves are not in this golden"),
    }
}

trait Put3 {
    fn put3(&self, o: &mut Out);
}
impl Put3 for (i32, bool, i32) {
    fn put3(&self, o: &mut Out) {
        self.0.put(o);
        self.1.put(o);
        self.2.put(o);
    }
}

fn eval_all(o: &mut Out, c: &Curve, u: f64) -> Result<()> {
    c.d0(u)?.put(o);
    c.d1(u)?.put(o);
    c.d2(u)?.put(o);
    c.d3(u)?.put(o);
    for n in 1..=4 {
        c.dn(u, n)?.put(o);
    }
    Ok(())
}

fn ops(op: &str, i: &mut In) -> R {
    let mut o = Out::default();
    match op {
        "eval" => {
            let c = curve(i)?;
            for _ in 0..4 {
                eval_all(&mut o, &c, i.f())?;
            }
        }
        "dn_bad" => {
            let c = curve(i)?;
            let (u, n) = (i.f(), i.int());
            c.dn(u, n)?.put(&mut o);
        }
        "props" => {
            let c = curve(i)?;
            let u = i.f();
            c.first_parameter().put(&mut o);
            c.last_parameter().put(&mut o);
            c.is_closed().put(&mut o);
            c.is_periodic().put(&mut o);
            (if c.is_periodic() { c.period()? } else { 0.0 }).put(&mut o);
            c.continuity().as_i32().put(&mut o);
            for n in 0..=5 {
                c.is_cn(n)?.put(&mut o);
            }
            c.reversed_parameter(u).put(&mut o);
        }
        "reverse" => {
            let c = curve(i)?;
            let u = i.f();
            let rc = c.reversed();
            let ru = c.reversed_parameter(u);
            rc.first_parameter().put(&mut o);
            rc.last_parameter().put(&mut o);
            ru.put(&mut o);
            eval_all(&mut o, &rc, ru)?;
        }
        "transform" => {
            let c = curve(i)?;
            let u = i.f();
            let t = i.trsf();
            let tu = c.transformed_parameter(u, &t);
            let pt = c.parametric_transformation(&t);
            let tc = c.transformed(&t)?;
            tu.put(&mut o);
            pt.put(&mut o);
            tc.first_parameter().put(&mut o);
            tc.last_parameter().put(&mut o);
            eval_all(&mut o, &tc, tu)?;
            put_curve(&mut o, &tc);
        }
        "trim_new" => {
            let b = curve(i)?;
            let (u1, u2, sense, adj) = (i.f(), i.f(), i.bool(), i.bool());
            let t = TrimmedCurve::new(Arc::new(b), u1, u2, sense, adj)?;
            t.first_parameter().put(&mut o);
            t.last_parameter().put(&mut o);
            t.is_closed().put(&mut o);
            t.is_periodic().put(&mut o);
            t.start_point()?.put(&mut o);
            t.end_point()?.put(&mut o);
            put_curve(&mut o, t.basis_curve());
        }
        "bs_new" => {
            let deg = i.int();
            let periodic = i.bool();
            let nk = i.int() as usize;
            let knots = i.fs(nk);
            let mults = i.ints(nk);
            let np = i.int() as usize;
            let poles = i.pnts(np);
            let (rat, check) = (i.bool(), i.bool());
            let w = i.fs(np);
            let n = if rat {
                BSplineCurve::new_rational(poles, w, knots, mults, deg, periodic, check)?
            } else {
                BSplineCurve::new(poles, knots, mults, deg, periodic)?
            };
            put_bs(&mut o, &n);
            n.first_parameter().put(&mut o);
            n.last_parameter().put(&mut o);
            n.continuity().as_i32().put(&mut o);
            (n.knot_distribution() as i32).put(&mut o);
            n.knot_sequence().to_vec().put(&mut o);
            n.start_point().put(&mut o);
            n.end_point().put(&mut o);
            n.is_closed().put(&mut o);
            n.first_u_knot_index().put(&mut o);
            n.last_u_knot_index().put(&mut o);
        }
        op if op.starts_with("bs_") => {
            let c = bspline(i)?;
            let (f, l) = (c.first_parameter(), c.last_parameter());
            let (x1, x2, tol, i1, m, ip) = (i.f(), i.f(), i.f(), i.int(), i.int(), i.int());
            let us = [i.f(), f, l];
            let tail = |o: &mut Out, n: &BSplineCurve| -> Result<()> {
                put_bs(o, n);
                n.first_parameter().put(o);
                n.last_parameter().put(o);
                n.continuity().as_i32().put(o);
                for u in us {
                    let uu = n.first_parameter().max(n.last_parameter().min(u));
                    uu.put(o);
                    n.d0(uu)?.put(o);
                    n.d1(uu)?.d1.put(o);
                }
                Ok(())
            };
            let mut n = c.clone();
            match op {
                "bs_insert_knot" => {
                    let d = n.degree();
                    n.insert_knot(x1, 1 + m % d, tol, ip % 2 == 0)?;
                    tail(&mut o, &n)?;
                }
                "bs_remove_knot" => {
                    let d = n.degree();
                    let ok = n.remove_knot(i1, m % (d + 1), tol * 1e3)?;
                    ok.put(&mut o);
                    tail(&mut o, &n)?;
                }
                "bs_increase_degree" => {
                    let d = 25.min(n.degree() + m);
                    n.increase_degree(d)?;
                    tail(&mut o, &n)?;
                }
                "bs_segment" => {
                    let (mut a1, mut a2) = (x1.min(x2), x1.max(x2));
                    let stol = tol.min((l - f) * 1e-6);
                    if a2 - a1 < (l - f) * 1e-3 {
                        a1 = f + (l - f) * 0.25;
                        a2 = f + (l - f) * 0.75;
                    }
                    if n.is_periodic() && ip % 2 != 0 {
                        a1 = x1 - (l - f) * 0.7;
                        a2 = a1 + (l - f) * 0.5;
                    }
                    n.segment(a1, a2, stol)?;
                    tail(&mut o, &n)?;
                }
                "bs_set_periodic" => {
                    n.set_periodic();
                    tail(&mut o, &n)?;
                }
                "bs_set_not_periodic" => {
                    n.set_not_periodic();
                    tail(&mut o, &n)?;
                }
                "bs_set_origin" => {
                    n.set_origin(i1)?;
                    tail(&mut o, &n)?;
                }
                "bs_set_origin_u" => {
                    n.set_origin_param(x1 + (ip % 3) as f64 * (l - f), tol)?;
                    tail(&mut o, &n)?;
                }
                "bs_set_knot" => {
                    let k = n.knot(i1)? + (x2 - x1) * 0.01;
                    n.set_knot(i1, k)?;
                    tail(&mut o, &n)?;
                }
                "bs_set_weight" => {
                    let w = if m % 3 == 0 { 1.0 } else { 0.5 + x2 - x2.floor() };
                    n.set_weight(ip, w)?;
                    tail(&mut o, &n)?;
                }
                "bs_increase_mult" => {
                    let mm = n.degree().min(n.multiplicity(i1)? + m % 3);
                    n.increase_multiplicity(i1, mm)?;
                    tail(&mut o, &n)?;
                }
                "bs_resolution" => n.resolution(tol).put(&mut o),
                "bs_locate_u" => {
                    for rep in [false, true] {
                        let (a1, a2) = n.locate_u(x1, tol, rep);
                        a1.put(&mut o);
                        a2.put(&mut o);
                        let (b1, b2) = n.locate_u(n.knot(i1)?, tol, rep);
                        b1.put(&mut o);
                        b2.put(&mut o);
                    }
                }
                "bs_local_d" => {
                    let k1 = 1.max(i1 - 1);
                    let k2 = n.nb_knots().min(k1 + 1 + m % 3);
                    n.local_d0(x1, k1, k2)?.put(&mut o);
                    n.local_d1(x1, k1, k2)?.put(&mut o);
                    n.local_d2(x1, k1, k2)?.put(&mut o);
                    n.local_d3(x1, k1, k2)?.put(&mut o);
                    n.local_dn(x1, k1, k2, 1 + m % 3)?.put(&mut o);
                    k1.put(&mut o);
                    k2.put(&mut o);
                }
                "bs_is_g1" => {
                    n.is_g1(x1, x2, tol * 1e3)?.put(&mut o);
                    n.is_g1(f, l, 1e-3)?.put(&mut o);
                }
                "bs_set_pole" => {
                    n.set_pole(ip, occt_gp::Pnt::new(x1, x2, tol))?;
                    tail(&mut o, &n)?;
                }
                _ => return Err(UNKNOWN),
            }
        }
        op if op.starts_with("bz_") => {
            let c = bezier(i)?;
            let (x1, x2, ip, m, wt) = (i.f(), i.f(), i.int(), i.int(), i.f());
            let p = i.pnt();
            let tail = |o: &mut Out, n: &BezierCurve| -> Result<()> {
                put_bz(o, n);
                n.is_closed().put(o);
                for u in [0.0, 0.3, 1.0] {
                    n.d0(u)?.put(o);
                }
                Ok(())
            };
            let mut n = c.clone();
            match op {
                "bz_increase" => n.increase(26.min(n.degree() + m))?,
                "bz_insert_after" => n.insert_pole_after(ip, p, wt)?,
                "bz_insert_before" => n.insert_pole_before(ip, p, wt)?,
                "bz_remove" => n.remove_pole(ip)?,
                "bz_segment" => n.segment(x1, x2)?,
                "bz_set_weight" => n.set_weight(ip, if m == 0 { 0.0 } else { wt })?,
                "bz_set_pole" => n.set_pole_weight(ip, p, wt)?,
                "bz_resolution" => {
                    n.resolution(x2).put(&mut o);
                    return Ok(o.0);
                }
                _ => return Err(UNKNOWN),
            }
            tail(&mut o, &n)?;
        }
        _ => return Err(UNKNOWN),
    }
    Ok(o.0)
}

#[test]
fn geom_curve() {
    run("geom_curve", ops, |_| 0);
}

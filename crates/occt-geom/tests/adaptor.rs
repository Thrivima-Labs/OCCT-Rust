//! GeomAdaptor_Curve against OCCT 8.0.2 (goldens/geom_adaptor.json from oracle/geom_adaptor.cpp): properties,
//! intervals, accessors and sequences of evaluations on one adaptor (span cache rebuilds, reloads, end points).

mod common;

use std::sync::Arc;

use common::{run, In, R};
use occt_geom::*;
use occt_gp::{Ax1, Ax2, Pnt, Vec3};

/// The curve encoding of oracle/geom_adaptor.cpp (the codes of geom_swept_common.hxx).
fn build_curve(i: &mut In) -> Result<Curve> {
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
        5 => {
            let (u1, u2, s, adj) = (i.f(), i.f(), i.bool(), i.bool());
            let b = build_curve(i)?;
            TrimmedCurve::new(Arc::new(b), u1, u2, s, adj)?.into()
        }
        6 => {
            let (off, d, nc) = (i.f(), i.dir(), i.bool());
            let b = build_curve(i)?;
            OffsetCurve::new(Arc::new(b), off, d, nc)?.into()
        }
        7 => {
            let (deg, per, rat, nk) = (i.int(), i.bool(), i.bool(), i.int() as usize);
            let knots = i.fs(nk);
            let mults = i.ints(nk);
            let np = i.int() as usize;
            let poles = i.pnts(np);
            if rat {
                let w = i.fs(np);
                BSplineCurve::new_rational(poles, w, knots, mults, deg, per, true)?.into()
            } else {
                BSplineCurve::new(poles, knots, mults, deg, per)?.into()
            }
        }
        8 => {
            let (np, rat) = (i.int() as usize, i.bool());
            let poles = i.pnts(np);
            if rat {
                let w = i.fs(np);
                BezierCurve::new_rational(poles, w)?.into()
            } else {
                BezierCurve::new(poles)?.into()
            }
        }
        k => panic!("curve code {k}"),
    })
}

fn p3(o: &mut Vec<f64>, p: Pnt) {
    o.extend([p.x(), p.y(), p.z()]);
}
fn v3(o: &mut Vec<f64>, v: Vec3) {
    o.extend([v.x(), v.y(), v.z()]);
}
fn ax1(o: &mut Vec<f64>, a: &Ax1) {
    p3(o, *a.location());
    o.extend([a.direction().x(), a.direction().y(), a.direction().z()]);
}
fn ax2(o: &mut Vec<f64>, a: &Ax2) {
    p3(o, *a.location());
    for d in [a.direction(), a.x_direction(), a.y_direction()] {
        o.extend([d.x(), d.y(), d.z()]);
    }
}
fn b(x: bool) -> f64 {
    if x {
        1.0
    } else {
        0.0
    }
}

/// The oracle's `item`: 1 and the values, or 0 when the call failed.
fn item(o: &mut Vec<f64>, f: impl FnOnce(&mut Vec<f64>) -> Result<()>) {
    let mut t = Vec::new();
    match f(&mut t) {
        Ok(()) => {
            o.push(1.0);
            o.extend(t);
        }
        Err(_) => o.push(0.0),
    }
}

const SHAPES: [Shape; 7] = [Shape::C0, Shape::G1, Shape::C1, Shape::G2, Shape::C2, Shape::C3, Shape::CN];

fn props(o: &mut Vec<f64>, a: &GeomAdaptorCurve) -> Result<()> {
    o.extend([a.get_type().as_i32() as f64, a.first_parameter(), a.last_parameter(), b(a.is_periodic()?), a.period()?]);
    item(o, |t| {
        t.push(a.continuity()?.as_i32() as f64);
        Ok(())
    });
    for s in SHAPES {
        item(o, |t| {
            t.push(a.nb_intervals(s)? as f64);
            Ok(())
        });
        item(o, |t| {
            let n = a.nb_intervals(s)?;
            let iv = a.intervals(s)?;
            assert_eq!(iv.len() as i32, n + 1, "Intervals length");
            t.push(iv.len() as f64);
            t.extend(iv);
            Ok(())
        });
    }
    o.extend([a.resolution(1e-7), a.resolution(0.37)]);
    item(o, |t| {
        t.push(a.degree()? as f64);
        Ok(())
    });
    o.push(b(a.is_rational()));
    item(o, |t| {
        t.push(a.nb_poles()? as f64);
        Ok(())
    });
    item(o, |t| {
        t.push(a.nb_knots()? as f64);
        Ok(())
    });
    item(o, |t| {
        ax1(t, a.line()?.position());
        Ok(())
    });
    item(o, |t| {
        let c = a.circle()?;
        ax2(t, c.position());
        t.push(c.radius());
        Ok(())
    });
    item(o, |t| {
        let c = a.ellipse()?;
        ax2(t, c.position());
        t.extend([c.major_radius(), c.minor_radius()]);
        Ok(())
    });
    item(o, |t| {
        let c = a.hyperbola()?;
        ax2(t, c.position());
        t.extend([c.major_radius(), c.minor_radius()]);
        Ok(())
    });
    item(o, |t| {
        let c = a.parabola()?;
        ax2(t, c.position());
        t.push(c.focal());
        Ok(())
    });
    item(o, |t| {
        t.push(a.bezier()?.nb_poles() as f64);
        Ok(())
    });
    item(o, |t| {
        t.push(a.bspline()?.nb_knots() as f64);
        Ok(())
    });
    item(o, |t| {
        t.push(a.offset_curve()?.offset());
        Ok(())
    });
    Ok(())
}

fn seq(_op: &str, i: &mut In) -> R {
    let mode = i.int();
    let (bf, bl) = (i.f(), i.f());
    let nev = i.int() as usize;
    let evals: Vec<(i32, f64, i32)> = (0..nev).map(|_| (i.int(), i.f(), i.int())).collect();
    let c: HCurve = Arc::new(build_curve(i)?);
    let mut ad = match mode {
        0 => GeomAdaptorCurve::new(&c)?,
        1 => GeomAdaptorCurve::with_bounds(&c, bf, bl)?,
        _ => GeomAdaptorCurve::new(&c)?.trim(bf, bl, 1e-9)?,
    };
    let mut o = Vec::new();
    props(&mut o, &ad)?;
    for (kind, u, n) in evals {
        match kind {
            0 => item(&mut o, |t| {
                p3(t, ad.value(u)?);
                Ok(())
            }),
            1 => item(&mut o, |t| {
                let d = ad.d1(u)?;
                p3(t, d.p);
                v3(t, d.d1);
                Ok(())
            }),
            2 => item(&mut o, |t| {
                let d = ad.d2(u)?;
                p3(t, d.p);
                v3(t, d.d1);
                v3(t, d.d2);
                Ok(())
            }),
            3 => item(&mut o, |t| {
                let d = ad.d3(u)?;
                p3(t, d.p);
                v3(t, d.d1);
                v3(t, d.d2);
                v3(t, d.d3);
                Ok(())
            }),
            4 => item(&mut o, |t| {
                v3(t, ad.dn(u, n)?);
                Ok(())
            }),
            5 => {
                let r = match mode {
                    1 => ad.load_with_bounds(&c, bf, bl),
                    0 => ad.load(&c),
                    _ => {
                        let cur = ad.curve().expect("loaded").clone();
                        ad.load_with_bounds(&cur, bf, bl)
                    }
                };
                item(&mut o, |_| r);
            }
            _ => item(&mut o, |t| {
                t.push(b(ad.is_closed()?));
                Ok(())
            }),
        }
    }
    Ok(o)
}

#[test]
fn geom_adaptor() {
    run("geom_adaptor", seq, |_| 0);
}

/// The adaptor is a per-thread evaluation object: `Send`, and `Clone` (ShallowCopy) starts with an empty cache.
#[test]
fn adaptor_send_and_clone() {
    fn is_send<T: Send>(_: &T) {}
    let c: HCurve = Arc::new(
        BSplineCurve::new(
            vec![Pnt::new(0., 0., 0.), Pnt::new(1., 2., 0.), Pnt::new(3., 1., 1.), Pnt::new(4., 0., 0.)],
            vec![0., 1., 2.],
            vec![3, 1, 3],
            2,
            false,
        )
        .unwrap()
        .into(),
    );
    let a = GeomAdaptorCurve::new(&c).unwrap();
    is_send(&a);
    let p = a.value(0.3).unwrap();
    let b = a.clone();
    let h = std::thread::spawn(move || b.value(0.3).unwrap());
    assert_eq!(h.join().unwrap(), p);
}

/// Debug aid: `ADAPTOR_CASE=<i>` prints the Rust outputs of golden case `i`.
#[test]
fn dump_case() {
    let Ok(ci) = std::env::var("ADAPTOR_CASE") else { return };
    let cases = occt_testkit::golden("geom_adaptor");
    let c = &cases[ci.parse::<usize>().unwrap()];
    let a: Vec<f64> = c["a"].as_array().unwrap().iter().map(occt_testkit::f).collect();
    let r = seq(c["op"].as_str().unwrap(), &mut In { a: &a, i: 0 });
    println!("RUST {:?}", r.map(|v| v.iter().map(|x| format!("{x:e}")).collect::<Vec<_>>().join(" ")));
}

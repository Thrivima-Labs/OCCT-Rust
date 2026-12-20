//! Geom2dAdaptor_Curve against OCCT 8.0.2 (goldens/adaptor2d.json from oracle/adaptor2d.cpp): properties,
//! intervals, accessors, NbSamples, Geom2dAdaptor::MakeCurve and sequences of evaluations on one adaptor (span cache
//! rebuilds, reloads, end points, Trim, ShallowCopy, offset curves through their basis adaptor).

mod common;
mod geom2d_common;

use std::sync::Arc;

use common::{run, In, R};
use geom2d_common::In2d;
use occt_geom::adaptor2d::make_curve;
use occt_geom::geom2d::*;
use occt_geom::{CurveType, Geom2dAdaptorCurve, Result, Shape};
use occt_gp::{Ax22d, Ax2d, Pnt2d, Vec2d};

fn p2(o: &mut Vec<f64>, p: Pnt2d) {
    o.extend([p.x(), p.y()]);
}
fn v2(o: &mut Vec<f64>, v: Vec2d) {
    o.extend([v.x(), v.y()]);
}
fn ax2d(o: &mut Vec<f64>, a: &Ax2d) {
    p2(o, *a.location());
    o.extend([a.direction().x(), a.direction().y()]);
}
fn ax22d(o: &mut Vec<f64>, a: &Ax22d) {
    p2(o, *a.location());
    o.extend([a.x_direction().x(), a.x_direction().y(), a.y_direction().x(), a.y_direction().y()]);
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

/// The oracle's kindCode (the description codes of geom2d_common.hxx).
fn kind_code(c: &Curve2d) -> f64 {
    match c {
        Curve2d::Line(_) => 0.,
        Curve2d::Circle(_) => 1.,
        Curve2d::Ellipse(_) => 2.,
        Curve2d::Hyperbola(_) => 3.,
        Curve2d::Parabola(_) => 4.,
        Curve2d::Bezier(_) => 5.,
        Curve2d::BSpline(_) => 6.,
        Curve2d::Trimmed(_) => 7.,
        Curve2d::Offset(_) => 8.,
    }
}

fn fin(x: f64, d: f64) -> f64 {
    if occt_gp::precision::is_infinite(x) {
        d
    } else {
        x
    }
}

fn props(o: &mut Vec<f64>, a: &Geom2dAdaptorCurve) -> Result<()> {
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
    o.extend([a.resolution(1e-7), a.resolution(0.37), a.resolution(1e-3)]);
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
    o.push(a.nb_samples()? as f64);
    item(o, |t| {
        ax2d(t, a.line()?.position());
        Ok(())
    });
    item(o, |t| {
        let c = a.circle()?;
        ax22d(t, c.axis());
        t.push(c.radius());
        Ok(())
    });
    item(o, |t| {
        let c = a.ellipse()?;
        ax22d(t, c.axis());
        t.extend([c.major_radius(), c.minor_radius()]);
        Ok(())
    });
    item(o, |t| {
        let c = a.hyperbola()?;
        ax22d(t, c.axis());
        t.extend([c.major_radius(), c.minor_radius()]);
        Ok(())
    });
    item(o, |t| {
        let c = a.parabola()?;
        ax22d(t, c.axis());
        t.push(c.focal());
        Ok(())
    });
    match a.bezier() {
        Some(bz) => o.extend([1.0, bz.nb_poles() as f64]),
        None => o.push(0.0),
    }
    match a.bspline() {
        Some(bs) => o.extend([1.0, bs.nb_knots() as f64]),
        None => o.push(0.0),
    }
    match a.offset_curve() {
        Some(oc) => o.extend([1.0, oc.offset()]),
        None => o.push(0.0),
    }
    item(o, |t| {
        let c = make_curve(a)?;
        let same = |x: &HCurve2d| b(a.curve().is_some_and(|y| Arc::ptr_eq(x, y)));
        t.extend([kind_code(&c), c.first_parameter(), c.last_parameter(), b(c.is_periodic()), same(&c)]);
        match &*c {
            Curve2d::Trimmed(tc) => t.push(kind_code(tc.basis_curve())),
            _ => t.push(-1.0),
        }
        let (f, l) = (fin(c.first_parameter(), -10.), fin(c.last_parameter(), 10.));
        for s in [0.0, 0.3, 1.0] {
            let u = f + s * (l - f);
            item(t, |q| {
                p2(q, c.value(u)?);
                Ok(())
            });
        }
        Ok(())
    });
    Ok(())
}

fn seq(_op: &str, i: &mut In) -> R {
    let mode = i.int();
    let (bf, bl) = (i.f(), i.f());
    let nev = i.int() as usize;
    let evals: Vec<(i32, f64, i32)> = (0..nev).map(|_| (i.int(), i.f(), i.int())).collect();
    let c: HCurve2d = Arc::new(i.curve2d()?);
    let mut ad = match mode {
        0 => Geom2dAdaptorCurve::new(&c)?,
        1 => Geom2dAdaptorCurve::with_bounds(&c, bf, bl)?,
        _ => Geom2dAdaptorCurve::new(&c)?.trim(bf, bl, 1e-9)?,
    };
    let mut o = Vec::new();
    props(&mut o, &ad)?;
    for (kind, u, n) in evals {
        match kind {
            0 => item(&mut o, |t| {
                p2(t, ad.value(u)?);
                Ok(())
            }),
            1 => item(&mut o, |t| {
                let d = ad.d1(u)?;
                p2(t, d.p);
                v2(t, d.d1);
                Ok(())
            }),
            2 => item(&mut o, |t| {
                let d = ad.d2(u)?;
                p2(t, d.p);
                v2(t, d.d1);
                v2(t, d.d2);
                Ok(())
            }),
            3 => item(&mut o, |t| {
                let d = ad.d3(u)?;
                p2(t, d.p);
                v2(t, d.d1);
                v2(t, d.d2);
                v2(t, d.d3);
                Ok(())
            }),
            4 => item(&mut o, |t| {
                v2(t, ad.dn(u, n)?);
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
            6 => item(&mut o, |t| {
                t.push(b(ad.is_closed()?));
                Ok(())
            }),
            7 => item(&mut o, |t| {
                let tr = ad.trim(u, ad.last_parameter(), 1e-9)?;
                let d = tr.d1(u)?;
                t.extend([tr.first_parameter(), tr.last_parameter()]);
                p2(t, d.p);
                v2(t, d.d1);
                Ok(())
            }),
            _ => item(&mut o, |t| {
                let cp = ad.clone();
                let d = cp.d2(u)?;
                p2(t, d.p);
                v2(t, d.d1);
                v2(t, d.d2);
                Ok(())
            }),
        }
    }
    Ok(o)
}

#[test]
fn adaptor2d() {
    run("adaptor2d", seq, |_| 0);
}

/// The adaptor is a per-thread evaluation object: `Send`, and `Clone` (ShallowCopy) starts with an empty cache.
#[test]
fn adaptor2d_send_clone_and_errors() {
    fn is_send<T: Send>(_: &T) {}
    let c: HCurve2d = Arc::new(
        BSplineCurve2d::new(
            vec![Pnt2d::new(0., 0.), Pnt2d::new(1., 2.), Pnt2d::new(3., 1.), Pnt2d::new(4., 0.)],
            vec![0., 1., 2.],
            vec![3, 1, 3],
            2,
            false,
        )
        .unwrap()
        .into(),
    );
    let a = Geom2dAdaptorCurve::new(&c).unwrap();
    assert_eq!(a.get_type(), CurveType::BSplineCurve);
    is_send(&a);
    let p = a.value(0.3).unwrap();
    let b = a.clone();
    let h = std::thread::spawn(move || b.value(0.3).unwrap());
    assert_eq!(h.join().unwrap(), p);
    // Load's check: First > Last + Confusion.
    assert!(Geom2dAdaptorCurve::with_bounds(&c, 1.0, 0.5).is_err());
    assert!(Geom2dAdaptorCurve::with_bounds(&c, 1.0 + 1e-8, 1.0).is_ok());
    // Not a conic: the gp accessors fail; Bezier() is null.
    assert!(a.line().is_err() && a.circle().is_err() && a.bezier().is_none());
    // An unloaded adaptor.
    let e = Geom2dAdaptorCurve::default();
    assert!(!e.is_initialized() && e.continuity().is_err() && make_curve(&e).is_err());
}

/// Debug aid: `ADAPTOR2D_CASE=<i>` prints the Rust outputs of golden case `i`.
#[test]
fn dump_case() {
    let Ok(ci) = std::env::var("ADAPTOR2D_CASE") else { return };
    let cases = occt_testkit::golden("adaptor2d");
    let c = &cases[ci.parse::<usize>().unwrap()];
    let a: Vec<f64> = c["a"].as_array().unwrap().iter().map(occt_testkit::f).collect();
    let r = seq(c["op"].as_str().unwrap(), &mut In { a: &a, i: 0 });
    println!("RUST {:?}", r.map(|v| v.iter().map(|x| format!("{x:e}")).collect::<Vec<_>>().join(" ")));
}

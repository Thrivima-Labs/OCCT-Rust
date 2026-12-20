//! GeomAdaptor_Surface against OCCT 8.0.2 (goldens/adaptor_surf.json from oracle/adaptor_surf.cpp): properties,
//! intervals, resolutions, accessors and sequences of evaluations on one adaptor (patch cache rebuilds, local
//! evaluation at the bounds, reloads that keep the evaluation data, ShallowCopy).

mod common;
mod swept_common;

use std::sync::Arc;

use common::{run, In, R};
use occt_geom::*;
use occt_gp::{Ax1, Ax3, Pnt, Vec3};
use swept_common::build_surface;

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
fn ax3(o: &mut Vec<f64>, a: &Ax3) {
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

fn props(o: &mut Vec<f64>, a: &GeomAdaptorSurface) -> Result<()> {
    o.extend([
        a.get_type().as_i32() as f64,
        a.first_u_parameter(),
        a.last_u_parameter(),
        a.first_v_parameter(),
        a.last_v_parameter(),
    ]);
    o.extend([a.tolerance_u(), a.tolerance_v()]);
    o.extend([b(a.is_u_periodic()), b(a.is_v_periodic()), b(a.is_u_closed()), b(a.is_v_closed())]);
    o.push(if a.is_u_periodic() { a.u_period()? } else { 0.0 });
    o.push(if a.is_v_periodic() { a.v_period()? } else { 0.0 });
    item(o, |t| {
        t.push(a.u_continuity()?.as_i32() as f64);
        Ok(())
    });
    item(o, |t| {
        t.push(a.v_continuity()?.as_i32() as f64);
        Ok(())
    });
    for s in SHAPES {
        item(o, |t| {
            t.push(a.nb_u_intervals(s)? as f64);
            Ok(())
        });
        item(o, |t| {
            let n = a.nb_u_intervals(s)?;
            let iv = a.u_intervals(s)?;
            assert_eq!(iv.len() as i32, n + 1, "UIntervals length");
            t.push(iv.len() as f64);
            t.extend(iv);
            Ok(())
        });
        item(o, |t| {
            t.push(a.nb_v_intervals(s)? as f64);
            Ok(())
        });
        item(o, |t| {
            let n = a.nb_v_intervals(s)?;
            let iv = a.v_intervals(s)?;
            assert_eq!(iv.len() as i32, n + 1, "VIntervals length");
            t.push(iv.len() as f64);
            t.extend(iv);
            Ok(())
        });
    }
    for r3 in [1e-7, 0.37, 80.0] {
        o.extend([a.u_resolution(r3), a.v_resolution(r3)]);
    }
    let ints: [&dyn Fn() -> Result<i32>; 6] = [
        &|| a.u_degree(),
        &|| a.v_degree(),
        &|| a.nb_u_poles(),
        &|| a.nb_v_poles(),
        &|| a.nb_u_knots(),
        &|| a.nb_v_knots(),
    ];
    for f in ints {
        item(o, |t| {
            t.push(f()? as f64);
            Ok(())
        });
    }
    o.extend([b(a.is_u_rational()), b(a.is_v_rational())]);
    item(o, |t| {
        ax3(t, a.plane()?.position());
        Ok(())
    });
    item(o, |t| {
        let c = a.cylinder()?;
        ax3(t, c.position());
        t.push(c.radius());
        Ok(())
    });
    item(o, |t| {
        let c = a.cone()?;
        ax3(t, c.position());
        t.extend([c.ref_radius(), c.semi_angle()]);
        Ok(())
    });
    item(o, |t| {
        let c = a.sphere()?;
        ax3(t, c.position());
        t.push(c.radius());
        Ok(())
    });
    item(o, |t| {
        let c = a.torus()?;
        ax3(t, c.position());
        t.extend([c.major_radius(), c.minor_radius()]);
        Ok(())
    });
    item(o, |t| {
        t.push(a.bezier()?.nb_u_poles() as f64);
        Ok(())
    });
    item(o, |t| {
        t.push(a.bspline()?.nb_u_knots() as f64);
        Ok(())
    });
    item(o, |t| {
        ax1(t, &a.axe_of_revolution()?);
        Ok(())
    });
    item(o, |t| {
        let d = a.direction()?;
        t.extend([d.x(), d.y(), d.z()]);
        Ok(())
    });
    item(o, |t| {
        let c = a.basis_curve()?;
        t.extend([c.get_type().as_i32() as f64, c.first_parameter(), c.last_parameter()]);
        Ok(())
    });
    item(o, |t| {
        let s = a.basis_surface()?;
        t.extend([
            s.get_type().as_i32() as f64,
            s.first_u_parameter(),
            s.last_u_parameter(),
            s.first_v_parameter(),
            s.last_v_parameter(),
        ]);
        Ok(())
    });
    item(o, |t| {
        t.push(a.offset_value()?);
        Ok(())
    });
    Ok(())
}

fn d3_out(t: &mut Vec<f64>, d: &SurfD3) {
    p3(t, d.p);
    for v in [d.d1u, d.d1v, d.d2u, d.d2v, d.d2uv, d.d3u, d.d3v, d.d3uuv, d.d3uvv] {
        v3(t, v);
    }
}

fn seq(_op: &str, i: &mut In) -> R {
    let mode = i.int();
    let (u1, u2, v1, v2, tu, tv) = (i.f(), i.f(), i.f(), i.f(), i.f(), i.f());
    let (ru1, ru2, rv1, rv2) = (i.f(), i.f(), i.f(), i.f());
    let nev = i.int() as usize;
    let evals: Vec<(i32, f64, f64, i32, i32)> = (0..nev).map(|_| (i.int(), i.f(), i.f(), i.int(), i.int())).collect();
    let s: HSurface = Arc::new(build_surface(i)?);
    let mut ad = match mode {
        0 => GeomAdaptorSurface::new(&s)?,
        1 => GeomAdaptorSurface::with_bounds(&s, u1, u2, v1, v2, tu, tv)?,
        2 => GeomAdaptorSurface::new(&s)?.u_trim(u1, u2, tu)?,
        _ => GeomAdaptorSurface::new(&s)?.v_trim(v1, v2, tv)?,
    };
    let mut o = Vec::new();
    props(&mut o, &ad)?;
    for (kind, u, v, nu, nv) in evals {
        match kind {
            0 => item(&mut o, |t| {
                p3(t, ad.value(u, v)?);
                Ok(())
            }),
            1 => item(&mut o, |t| {
                let d = ad.d1(u, v)?;
                p3(t, d.p);
                v3(t, d.d1u);
                v3(t, d.d1v);
                Ok(())
            }),
            2 => item(&mut o, |t| {
                let d = ad.d2(u, v)?;
                p3(t, d.p);
                for x in [d.d1u, d.d1v, d.d2u, d.d2v, d.d2uv] {
                    v3(t, x);
                }
                Ok(())
            }),
            3 => item(&mut o, |t| {
                d3_out(t, &ad.d3(u, v)?);
                Ok(())
            }),
            4 => item(&mut o, |t| {
                v3(t, ad.dn(u, v, nu, nv)?);
                Ok(())
            }),
            5 => {
                let cur = ad.surface().expect("loaded").clone();
                let r = ad.load_with_bounds(&cur, ru1, ru2, rv1, rv2, tu, tv);
                item(&mut o, |_| r);
            }
            6 => {
                let r = ad.load(&s);
                item(&mut o, |_| r);
            }
            7 => props(&mut o, &ad)?,
            _ => ad = ad.clone(),
        }
    }
    Ok(o)
}

#[test]
fn adaptor_surf() {
    run("adaptor_surf", seq, |_| 0);
}

/// The adaptor is a per-thread evaluation object: `Send`, and `Clone` (ShallowCopy) starts with an empty cache.
#[test]
fn adaptor_surf_send_and_clone() {
    fn is_send<T: Send>(_: &T) {}
    let poles: Vec<Pnt> = (0..9).map(|k| Pnt::new((k / 3) as f64, (k % 3) as f64, ((k * 7) % 5) as f64)).collect();
    let s: HSurface = Arc::new(
        BSplineSurface::new(&poles, 3, &[0., 1.], &[0., 1.], &[3, 3], &[3, 3], 2, 2, false, false).unwrap().into(),
    );
    let a = GeomAdaptorSurface::new(&s).unwrap();
    is_send(&a);
    let p = a.value(0.3, 0.6).unwrap();
    let c = a.clone();
    let h = std::thread::spawn(move || c.value(0.3, 0.6).unwrap());
    assert_eq!(h.join().unwrap(), p);
}

/// Debug aid: `ADAPTOR_SURF_CASE=<i>` prints the Rust outputs of golden case `i`.
#[test]
fn dump_case() {
    let Ok(ci) = std::env::var("ADAPTOR_SURF_CASE") else { return };
    let cases = occt_testkit::golden("adaptor_surf");
    let c = &cases[ci.parse::<usize>().unwrap()];
    let a: Vec<f64> = c["a"].as_array().unwrap().iter().map(occt_testkit::f).collect();
    let r = seq(c["op"].as_str().unwrap(), &mut In { a: &a, i: 0 });
    println!("RUST {:?}", r.map(|v| v.iter().map(|x| format!("{x:e}")).collect::<Vec<_>>().join(" ")));
}

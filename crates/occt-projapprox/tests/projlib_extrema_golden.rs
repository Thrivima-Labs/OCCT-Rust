//! occt-extrema's ProjLib golden (goldens/extrema_projlib.json, oracle/extrema_projlib.cpp) re-run through this
//! crate's GeomProjLib: every case, including those occt-extrema skips because OCCT approximates them
//! (ProjLib_ComputeApprox, ProjLib_ProjectOnPlane::PerformApprox / BuildByApprox / by apex).

#[path = "../../occt-extrema/tests/common/mod.rs"]
mod common;

use std::sync::Arc;

use common::{build_curve, p3, run, In, Res};
use occt_projapprox::geom_proj_lib;
use occt_geom::geom2d::{Curve2d, GeomCurve2d};
use occt_geom::*;
use occt_gp::precision;

fn clamp_inf(x: f64) -> f64 {
    if precision::is_infinite(x) {
        if x > 0.0 {
            20.0
        } else {
            -20.0
        }
    } else {
        x
    }
}
fn kind2d(c: &Curve2d) -> f64 {
    match c {
        Curve2d::Line(_) => 0.,
        Curve2d::Circle(_) => 1.,
        Curve2d::Ellipse(_) => 2.,
        Curve2d::Hyperbola(_) => 3.,
        Curve2d::Parabola(_) => 4.,
        Curve2d::Trimmed(_) => 5.,
        Curve2d::Offset(_) => 6.,
        Curve2d::BSpline(_) => 7.,
        Curve2d::Bezier(_) => 8.,
    }
}
fn kind3d(c: &Curve) -> f64 {
    match c {
        Curve::Line(_) => 0.,
        Curve::Circle(_) => 1.,
        Curve::Ellipse(_) => 2.,
        Curve::Hyperbola(_) => 3.,
        Curve::Parabola(_) => 4.,
        Curve::Trimmed(_) => 5.,
        Curve::Offset(_) => 6.,
        Curve::BSpline(_) => 7.,
        Curve::Bezier(_) => 8.,
    }
}

fn eval(op: &str, i: &mut In) -> occt_projapprox::Result<Vec<f64>> {
    let mut o = vec![];
    if op.starts_with("c2d_") {
        let k = i.int();
        let a = i.ax3();
        let (r1, r2) = (i.f(), i.f());
        let trim = i.bool();
        let (t1, t2) = (i.f(), i.f());
        let mut c: HCurve = Arc::new(build_curve(i)?);
        if trim {
            c = Arc::new(TrimmedCurve::new(c, t1, t2, true, true)?.into());
        }
        let s: HSurface = Arc::new(match k {
            0 => Plane::new(a).into(),
            1 => CylindricalSurface::new(a, r1)?.into(),
            2 => ConicalSurface::new(a, r2, r1)?.into(),
            3 => SphericalSurface::new(a, r1)?.into(),
            _ => ToroidalSurface::new(a, r1, r2)?.into(),
        });
        let p = geom_proj_lib::curve2d(&c, &s)?;
        o.push(if p.is_none() { 1.0 } else { 0.0 });
        if let Some(p) = p {
            o.extend([kind2d(&p), p.first_parameter(), p.last_parameter()]);
            let (f, l) = (clamp_inf(p.first_parameter()), clamp_inf(p.last_parameter()));
            for j in 0..=4 {
                let u = f + (l - f) * j as f64 / 4.0;
                match p.d1(u) {
                    Ok(d) => o.extend([1.0, d.p.x(), d.p.y(), d.d1.x(), d.d1.y()]),
                    Err(_) => o.push(0.0),
                }
            }
        }
    } else {
        let a = i.ax3();
        let d = i.dir();
        let keep = i.bool();
        let c: HCurve = Arc::new(build_curve(i)?);
        let p = geom_proj_lib::project_on_plane(&c, &a, &d, keep)?;
        o.push(if p.is_none() { 1.0 } else { 0.0 });
        if let Some(p) = p {
            o.extend([kind3d(&p), p.first_parameter(), p.last_parameter()]);
            let (f, l) = (clamp_inf(p.first_parameter()), clamp_inf(p.last_parameter()));
            for j in 0..=4 {
                let u = f + (l - f) * j as f64 / 4.0;
                match p.d1(u) {
                    Ok(dd) => {
                        o.push(1.0);
                        p3(&mut o, dd.p);
                        o.extend([dd.d1.x(), dd.d1.y(), dd.d1.z()]);
                    }
                    Err(_) => o.push(0.0),
                }
            }
        }
    }
    Ok(o)
}

#[test]
fn projlib_matches_occt() {
    let (stats, skips) = run(
        "extrema_projlib",
        |op, i| match eval(op, i) {
            Ok(v) => Res::Vals(v),
            Err(e) if e.is_not_implemented() => Res::Skip("not ported"),
            Err(e) => Res::Err(e.to_string()),
        },
        |_| 0,
    );
    let compared: u64 = stats.values().map(|s| s.compared).sum();
    eprintln!("projlib: {compared} values, skipped {skips:?}");
    assert!(compared > 80_000, "only {compared} values compared");
    assert!(skips.is_empty(), "skipped {skips:?}");
}

/// Lists the cases whose outputs differ from OCCT's (debug aid: `cargo test -- --ignored list_diffs`).
#[test]
#[ignore]
fn list_diffs() {
    let cases = occt_testkit::golden("extrema_projlib");
    for (ci, c) in cases.iter().enumerate() {
        let op = c["op"].as_str().unwrap();
        let a: Vec<f64> = c["a"].as_array().unwrap().iter().map(occt_testkit::f).collect();
        let mut inp = In { a: &a, i: 0 };
        let r = eval(op, &mut inp);
        let Some(o) = c.get("r") else { continue };
        let o: Vec<f64> = o.as_array().unwrap().iter().map(occt_testkit::f).collect();
        match r {
            Ok(r) if r.len() == o.len() && r.iter().zip(&o).all(|(x, y)| x.to_bits() == y.to_bits()) => {}
            Ok(r) => eprintln!("case {ci} {op} curve {} trim {} first {:?}/{:?}", a[19], a[17], r.get(2), o.get(2)),
            Err(e) => eprintln!("case {ci} {op} err {e:?}"),
        }
    }
}

//! Extrema_ExtPS on elementary surfaces and GeomAPI_ProjectPointOnSurf against OCCT 8.0.2 (goldens/extrema_ps.json
//! from oracle/extrema_ps.cpp): IsDone, the number and order of the extrema, every square distance, (U, V) and
//! point; the GeomAPI nearest projection. Hard cases: points on the axis, at the apex, the poles, the torus centre.

mod common;

use std::sync::Arc;

use common::{p3, run, In, Res};
use occt_extrema::{ExtPS, ProjectPointOnSurf};
use occt_geom::*;

fn eval(i: &mut In) -> occt_extrema::Result<Vec<f64>> {
    let k = i.int();
    let a = i.ax3();
    let (r1, r2) = (i.f(), i.f());
    let mode = i.int();
    let (u1, u2, v1, v2) = (i.f(), i.f(), i.f(), i.f());
    let tol = i.f();
    let p = i.pnt();
    let s: HSurface = Arc::new(match k {
        0 => Plane::new(a).into(),
        1 => CylindricalSurface::new(a, r1)?.into(),
        2 => ConicalSurface::new(a, r2, r1)?.into(),
        3 => SphericalSurface::new(a, r1)?.into(),
        _ => ToroidalSurface::new(a, r1, r2)?.into(),
    });
    let ad = if mode == 0 { GeomAdaptorSurface::new(&s)? } else { GeomAdaptorSurface::with_bounds(&s, u1, u2, v1, v2, 0.0, 0.0)? };
    let e = ExtPS::new(&p, &ad, tol, tol)?;
    let mut o = vec![if e.is_done() { 1.0 } else { 0.0 }];
    if e.is_done() {
        let n = e.nb_ext()?;
        o.push(n as f64);
        for j in 1..=n {
            let pt = e.point(j)?;
            let (u, v) = pt.parameter();
            o.extend([e.square_distance(j)?, u, v]);
            p3(&mut o, pt.value());
        }
    }
    let api = if mode == 0 { ProjectPointOnSurf::new(&p, &s)? } else { ProjectPointOnSurf::with_bounds_tol(&p, &s, u1, u2, v1, v2, tol)? };
    o.push(api.nb_points() as f64);
    if api.nb_points() > 0 {
        let (u, v) = api.lower_distance_parameters()?;
        o.extend([api.lower_distance()?, u, v]);
        p3(&mut o, api.nearest_point()?);
    }
    Ok(o)
}

#[test]
fn extrema_ps_matches_occt() {
    let (stats, _) = run(
        "extrema_ps",
        |_op, i| match eval(i) {
            Ok(v) => Res::Vals(v),
            Err(e) => Res::Err(e.to_string()),
        },
        |_| 0,
    );
    let compared: u64 = stats.values().map(|s| s.compared).sum();
    assert!(compared > 30_000, "only {compared} values compared");
}

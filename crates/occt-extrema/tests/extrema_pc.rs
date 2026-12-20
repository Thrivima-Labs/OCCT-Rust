//! Extrema_ExtPC and GeomAPI_ProjectPointOnCurve against OCCT 8.0.2 (goldens/extrema_pc.json from
//! oracle/extrema_pc.cpp): IsDone, the number of extrema, their order, and every square distance, IsMin flag,
//! parameter and point; the trimmed end distances; the GeomAPI nearest projection.

mod common;

use std::sync::Arc;

use common::{b, build_curve, p3, run, In, Res};
use occt_extrema::{ExtPC, ProjectPointOnCurve};
use occt_geom::{GeomAdaptorCurve, HCurve};

fn put_ext(o: &mut Vec<f64>, e: &ExtPC<GeomAdaptorCurve>) -> occt_extrema::Result<()> {
    o.push(b(e.is_done()));
    if e.is_done() {
        let n = e.nb_ext()?;
        o.push(n as f64);
        for i in 1..=n {
            let p = e.point(i)?;
            o.extend([e.square_distance(i)?, b(e.is_min(i)?), p.parameter()]);
            p3(o, p.value());
        }
    }
    let (d1, d2, p1, p2) = e.trimmed_square_distances();
    o.extend([d1, d2]);
    p3(o, p1);
    p3(o, p2);
    Ok(())
}

fn eval(i: &mut In) -> occt_extrema::Result<Option<Vec<f64>>> {
    let mode = i.int();
    let (a, bb) = (i.f(), i.f());
    let p = i.pnt();
    let gcpnts = i.bool();
    let c: HCurve = Arc::new(build_curve(i)?);
    if gcpnts {
        return Ok(None);
    }
    let mut o = Vec::new();
    let ad = if mode == 1 { GeomAdaptorCurve::with_bounds(&c, a, bb)? } else { GeomAdaptorCurve::new(&c)? };
    if mode == 2 {
        let e = ExtPC::with_range(&p, &ad, a, bb, 1.0e-10)?;
        put_ext(&mut o, &e)?;
    } else {
        let e = ExtPC::new(&p, &ad, 1.0e-10)?;
        put_ext(&mut o, &e)?;
        let api = if mode == 0 { ProjectPointOnCurve::new(&p, &c)? } else { ProjectPointOnCurve::with_range(&p, &c, a, bb)? };
        o.push(api.nb_points() as f64);
        if api.nb_points() > 0 {
            o.extend([api.lower_distance()?, api.lower_distance_parameter()?]);
            p3(&mut o, api.nearest_point()?);
        }
    }
    Ok(Some(o))
}

#[test]
fn extrema_pc_matches_occt() {
    let (stats, skips) = run(
        "extrema_pc",
        |_op, i| match eval(i) {
            Ok(Some(v)) => Res::Vals(v),
            Ok(None) => Res::Skip("GCPnts_TangentialDeflection (not ported)"),
            Err(e) => Res::Err(e.to_string()),
        },
        |_| 0,
    );
    let compared: u64 = stats.values().map(|s| s.compared).sum();
    assert!(compared > 70_000, "only {compared} values compared");
    assert!(skips.values().sum::<u64>() < 300);
}

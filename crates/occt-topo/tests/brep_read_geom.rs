//! brep_tools::read on 2D parabola / Bezier / B-spline / offset pcurves and rectangular trimmed / offset surfaces,
//! against OCCT 8.0.2 reading the same text (goldens/extrema_brepread.json from oracle/extrema_brepread.cpp): surface
//! kind and values, pcurve kind, range and D1, IsClosed and UVPoints (through IsPlane and the trimmed plane).

use occt_geom::geom2d::{Curve2d, GeomCurve2d};
use occt_geom::{GeomSurface, Surface};
use occt_testkit::{f, golden, Agreement};
use occt_topo::brep::tool as bt;
use occt_topo::top_exp::Explorer;
use occt_topo::{brep_tools, topods, ShapeEnum};

fn kind2d(c: Option<&Curve2d>) -> f64 {
    match c {
        None => -1.,
        Some(Curve2d::Line(_)) => 0.,
        Some(Curve2d::Circle(_)) => 1.,
        Some(Curve2d::Parabola(_)) => 4.,
        Some(Curve2d::Trimmed(_)) => 5.,
        Some(Curve2d::Offset(_)) => 6.,
        Some(Curve2d::BSpline(_)) => 7.,
        Some(Curve2d::Bezier(_)) => 8.,
        Some(_) => 9.,
    }
}
fn kind_s(s: &Surface) -> f64 {
    match s {
        Surface::Plane(_) => 0.,
        Surface::Cylinder(_) => 1.,
        Surface::Sphere(_) => 3.,
        Surface::RectangularTrimmed(_) => 10.,
        Surface::Offset(_) => 11.,
        _ => 9.,
    }
}

fn describe(text: &str) -> Vec<f64> {
    let rr = brep_tools::read(text).expect("read");
    let mut o = vec![];
    let mut ef = Explorer::find(&rr.shape, ShapeEnum::Face);
    while ef.more() {
        let fa = topods::face(ef.current()).unwrap();
        let s = bt::surface_transformed(&fa).unwrap().expect("surface");
        o.push(kind_s(&s));
        let (u1, u2, v1, v2) = s.bounds();
        let inf = occt_gp::precision::is_infinite;
        for t in [0.1, 0.4, 0.8] {
            let u = if inf(u1) || inf(u2) { t } else { u1 + t * (u2 - u1) };
            let v = if inf(v1) || inf(v2) { -t } else { v1 + t * (v2 - v1) };
            match s.d0(u, v) {
                Ok(p) => o.extend([1.0, p.x(), p.y(), p.z()]),
                Err(_) => o.push(0.0),
            }
        }
        let mut ee = Explorer::find(&fa, ShapeEnum::Edge);
        while ee.more() {
            let e = topods::edge(ee.current()).unwrap();
            let (pc, a, b, _) = bt::curve_on_surface(&e, &fa);
            o.extend([kind2d(pc.as_deref()), a, b, if bt::is_closed_on_face(&e, &fa) { 1. } else { 0. }]);
            let (p, q) = bt::uv_points_face(&e, &fa);
            o.extend([p.x(), p.y(), q.x(), q.y()]);
            if let Some(pc) = pc {
                for i in 0..=3 {
                    let u = a + (b - a) * i as f64 / 3.0;
                    match pc.d1(u) {
                        Ok(d) => o.extend([1.0, d.p.x(), d.p.y(), d.d1.x(), d.d1.y()]),
                        Err(_) => o.push(0.0),
                    }
                }
            }
            ee.next();
        }
        ef.next();
    }
    o
}

#[test]
fn brep_read_new_geometry_kinds() {
    let cases = golden("extrema_brepread");
    let mut ag = Agreement::default();
    for (ci, c) in cases.iter().enumerate() {
        let got = describe(c["brep"].as_str().unwrap());
        let want: Vec<f64> = c["r"].as_array().unwrap().iter().map(f).collect();
        assert_eq!(got.len(), want.len(), "case {ci}: length\n rust {got:?}\n occt {want:?}");
        for (k, (x, y)) in got.iter().zip(&want).enumerate() {
            ag.check(|| format!("case {ci}[{k}]"), *x, *y);
        }
    }
    ag.assert_within("extrema_brepread", 0);
    assert!(ag.compared > 15_000);
}

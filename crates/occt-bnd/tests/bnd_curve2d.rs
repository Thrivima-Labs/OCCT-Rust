//! BndLib_Add2dCurve::Add / AddOptimal (GeomBndLib_Curve2d) against goldens/bnd_curve2d.json (oracle/bnd_curve2d.cpp).
mod common;
use common::*;
use occt_bnd::geom_bnd_lib2d as g;
use occt_geom::geom2d::GeomCurve2d;
use occt_geom::Geom2dAdaptorCurve;
use occt_gp::precision::p_confusion;
use std::sync::Arc;

#[test]
fn bnd_curve2d() {
    let cases = golden("bnd_curve2d");
    let mut table = Table::default();
    let mut occt_1915_improved = 0usize;
    for (i, case) in cases.iter().enumerate() {
        let op = case["op"].as_str().unwrap();
        let a = fs(&case["a"]);
        let mut rd = Rd::new(&a);
        let mut b = rd.box2();
        let (mode, u1, u2, t) = (rd.n(), rd.n(), rd.n(), rd.n());
        let c = Arc::new(build_curve2d(&mut rd).expect("oracle built this curve"));
        let ga = Geom2dAdaptorCurve::new(&c).expect("oracle loaded this curve");
        let (q1, q2) = if mode == 0.0 { (ga.first_parameter(), ga.last_parameter()) } else { (u1, u2) };
        let is_periodic_bspline_wrap = op == "add"
            && ga.bspline().is_some_and(|bs| {
                bs.is_periodic() && (q1 < bs.first_parameter() - p_confusion() || q2 > bs.last_parameter() + p_confusion())
            });
        let r = match (op, mode == 0.0) {
            ("add", true) => g::add_curve2d(&ga, t, &mut b),
            ("add", false) => g::add_curve2d_range(&ga, u1, u2, t, &mut b),
            ("addopt", _) => g::add_curve2d_optimal_range(&ga, u1, u2, t, &mut b),
            (o, _) => panic!("{o}"),
        };
        if case.get("e").is_some() {
            assert!(r.is_err(), "{op} case {i}: OCCT threw, Rust succeeded");
            table.errors += 1;
            continue;
        }
        r.unwrap_or_else(|e| panic!("{op} case {i}: Rust failed ({e:?})"));
        if is_periodic_bspline_wrap {
            // OCCT #1915: OCCT 8.0.2 silently clipped periodic 2D B-spline ranges to [first, last],
            // dropping the wrapped portion. Verify our box strictly contains all points on [q1, q2].
            occt_1915_improved += 1;
            let (xmin, ymin, xmax, ymax) = b.get().expect("non-void box");
            let eps = 1e-6 * (xmax - xmin).abs().max((ymax - ymin).abs()).max(1.0);
            let bs = ga.bspline().unwrap();
            let (s1, s2) = if q2 < q1
                || (q2 - q1) >= (bs.last_parameter() - bs.first_parameter())
                || occt_gp::precision::is_infinite(q1)
                || occt_gp::precision::is_infinite(q2)
            {
                (bs.first_parameter(), bs.last_parameter())
            } else {
                (q1, q2)
            };
            for k in 0..=64 {
                let u = s1 + (s2 - s1) * (k as f64 / 64.0);
                let p = bs.d0(u).expect("eval");
                assert!(
                    p.x() >= xmin - eps && p.x() <= xmax + eps && p.y() >= ymin - eps && p.y() <= ymax + eps,
                    "case {i}: point ({}, {}) at u={u} outside box ({xmin}, {ymin}, {xmax}, {ymax})",
                    p.x(),
                    p.y()
                );
            }
            continue;
        }
        let mut v = Vec::new();
        raw2(&mut v, &b);
        table.check(op, i, &v, &fs(&case["r"]));
    }
    assert!(occt_1915_improved > 0, "expected OCCT #1915 periodic wrap cases in golden");
    table.finish("bnd_curve2d", 0);
}

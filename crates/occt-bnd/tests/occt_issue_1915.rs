//! Regression tests for OCCT #1915: bounding box of a periodic 2D B-spline curve over a
//! sub-range `[u1, u2]` crossing a period boundary or spanning full/multiple periods must
//! include the full wrapped portion and never silently clip/drop it.

use std::sync::Arc;

use occt_bnd::geom_bnd_lib2d::{add_curve2d, add_curve2d_range, bspline2d_box};
use occt_bnd::BndBox2d;
use occt_geom::geom2d::{BSplineCurve2d, Curve2d, GeomCurve2d, TrimmedCurve2d};
use occt_geom::Geom2dAdaptorCurve;
use occt_gp::Pnt2d;

fn asymmetric_periodic_bspline2d() -> BSplineCurve2d {
    // 4-span periodic quadratic 2D B-spline on [0, 4]:
    // pole 1 dominates u in [0, 1] (i.e. wrapped [4, 5]), while pole 3 dominates u in [2, 3].
    let poles = vec![
        Pnt2d::new(5.0, 2.0),
        Pnt2d::new(100.0, 80.0),
        Pnt2d::new(2.0, -3.0),
        Pnt2d::new(-50.0, -40.0),
    ];
    let knots = vec![0.0, 1.0, 2.0, 3.0, 4.0];
    let mults = vec![1, 1, 1, 1, 1];
    BSplineCurve2d::new(poles, knots, mults, 2, true).expect("periodic 2D bspline")
}

fn assert_box_contains_curve_range(bs: &BSplineCurve2d, b: &BndBox2d, u1: f64, u2: f64, samples: usize) {
    let (xmin, ymin, xmax, ymax) = b.get().expect("non-void box");
    let eps = 1e-9;
    for k in 0..=samples {
        let u = u1 + (u2 - u1) * (k as f64 / samples as f64);
        let p = bs.d0(u).expect("eval");
        assert!(
            p.x() >= xmin - eps && p.x() <= xmax + eps && p.y() >= ymin - eps && p.y() <= ymax + eps,
            "point ({}, {}) at u={u} outside box ({xmin}, {ymin}, {xmax}, {ymax})",
            p.x(),
            p.y()
        );
    }
}

#[test]
fn occt_issue_1915_periodic_bspline2d_range_crossing_period_end() {
    let bs = asymmetric_periodic_bspline2d();
    let c = Arc::new(Curve2d::BSpline(bs.clone()));
    let ga = Geom2dAdaptorCurve::new(&c).unwrap();

    // [3.0, 5.0] crosses past l = 4.0 and wraps into [0.0, 1.0] (where the (100, 80) spike lives).
    let b = bspline2d_box(&bs, 3.0, 5.0, 0.0).unwrap();
    assert_box_contains_curve_range(&bs, &b, 3.0, 5.0, 200);
    let (xmin, ymin, xmax, ymax) = b.get().unwrap();
    // Wrapped portion [4.0, 5.0] reaches > 50 in x and > 40 in y; buggy clipping to [3.0, 4.0] misses it.
    let p_wrapped = bs.d0(4.5).unwrap();
    assert!(p_wrapped.x() > 20.0 && xmax >= p_wrapped.x() - 1e-9);
    assert!(p_wrapped.y() > 15.0 && ymax >= p_wrapped.y() - 1e-9);
    // And the box must exclude the opposite-side (-50, -40) pole around u = 2.0.
    assert!(xmin > -40.0 && ymin > -30.0, "expected tight wrapped box, got ({xmin}, {ymin}, {xmax}, {ymax})");

    // Verify through add_curve2d_range and add_curve2d on a TrimmedCurve2d.
    let mut b2 = BndBox2d::new();
    add_curve2d_range(&ga, 3.0, 5.0, 0.0, &mut b2).unwrap();
    assert_eq!(b2.get().unwrap(), (xmin, ymin, xmax, ymax));

    let tc = Arc::new(Curve2d::Trimmed(
        TrimmedCurve2d::new(c.clone(), 3.0, 5.0, true, false).unwrap(),
    ));
    let ga_t = Geom2dAdaptorCurve::new(&tc).unwrap();
    let mut b3 = BndBox2d::new();
    add_curve2d(&ga_t, 0.0, &mut b3).unwrap();
    assert_box_contains_curve_range(&bs, &b3, 3.0, 5.0, 200);
}

#[test]
fn occt_issue_1915_periodic_bspline2d_before_start_shifted_and_multiperiod() {
    let bs = asymmetric_periodic_bspline2d();
    let c = Arc::new(Curve2d::BSpline(bs.clone()));
    let ga = Geom2dAdaptorCurve::new(&c).unwrap();

    // Crossing before start of period: [-1.0, 1.0].
    let mut b_neg = BndBox2d::new();
    add_curve2d_range(&ga, -1.0, 1.0, 0.0, &mut b_neg).unwrap();
    assert_box_contains_curve_range(&bs, &b_neg, -1.0, 1.0, 200);

    // Entirely shifted past end of period: [4.2, 5.2].
    let mut b_shifted = BndBox2d::new();
    add_curve2d_range(&ga, 4.2, 5.2, 0.0, &mut b_shifted).unwrap();
    assert_box_contains_curve_range(&bs, &b_shifted, 4.2, 5.2, 200);

    // Full period shifted: [1.5, 5.5].
    let mut b_full = BndBox2d::new();
    add_curve2d_range(&ga, 1.5, 5.5, 0.0, &mut b_full).unwrap();
    assert_box_contains_curve_range(&bs, &b_full, 0.0, 4.0, 200);

    // Multi-period span: [0.5, 10.5].
    let mut b_multi = BndBox2d::new();
    add_curve2d_range(&ga, 0.5, 10.5, 0.0, &mut b_multi).unwrap();
    assert_box_contains_curve_range(&bs, &b_multi, 0.0, 4.0, 200);
}

#[test]
fn occt_issue_1915_rational_periodic_bspline2d_wrap() {
    let poles = vec![
        Pnt2d::new(60.0, 10.0),
        Pnt2d::new(0.0, 40.0),
        Pnt2d::new(-20.0, 0.0),
        Pnt2d::new(0.0, -10.0),
    ];
    let weights = vec![3.0, 1.0, 2.0, 1.0];
    let knots = vec![0.0, 1.0, 2.0, 3.0, 4.0];
    let mults = vec![1, 1, 1, 1, 1];
    let bs = BSplineCurve2d::new_rational(poles, weights, knots, mults, 2, true).unwrap();

    let b = bspline2d_box(&bs, 3.2, 4.8, 0.0).unwrap();
    assert_box_contains_curve_range(&bs, &b, 3.2, 4.8, 200);
}

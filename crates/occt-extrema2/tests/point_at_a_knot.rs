//! The distance from a point to a curve that is nearest at one of its knots, where it is only C1.

use std::sync::Arc;

use occt_brepbuilder::{MakeEdge, MakeVertex};
use occt_extrema2::brep_extrema::DistShapeShape;
use occt_extrema2::gen_ext_ps::{ExtAlgo, ExtFlag};
use occt_geom::{BSplineCurve, Curve, GeomCurve, HCurve};
use occt_gp::Pnt;

/// Heights 3, 3, 3, 7, 7, 7 over a line: its curvature jumps at the double knot in the middle.
fn wave(mid: f64) -> HCurve {
    let heights = [3., 3., 3., 7., 7., 7.];
    // Greville points, so that the first coordinate runs evenly.
    let knots = [0., 0., 0., 0., mid, mid, 1., 1., 1., 1.];
    let poles = (0..6).map(|i| Pnt::new(20. * (knots[i + 1] + knots[i + 2] + knots[i + 3]) / 3., 10., heights[i])).collect();
    Arc::new(Curve::BSpline(BSplineCurve::new(poles, vec![0., mid, 1.], vec![4, 2, 4], 3, false).unwrap()))
}

#[test]
fn a_point_on_or_over_a_knot() {
    for mid in [0.5, 0.3, 0.7000000001] {
        let c = wave(mid);
        let edge = MakeEdge::curve(&c).unwrap().edge().unwrap().clone();
        let d = c.d1(mid).unwrap();
        let along = d.d1.normalized().unwrap();
        for t in [mid, 0.2, 0.61, 0.9999] {
            for off in [0., 1e-6, 0.5, -0.5] {
                // Square to the curve and level: every such point is nearest at its foot.
                let foot = c.value(t).unwrap();
                let p = Pnt::new(foot.x(), foot.y() + off, foot.z());
                let v = MakeVertex::new(&p).into_shape();
                for (a, b) in [(edge.as_shape(), &v), (&v, edge.as_shape())] {
                    let got = DistShapeShape::new(a, b, ExtFlag::Min, ExtAlgo::Grad, 1).unwrap().value().unwrap();
                    assert!((got - off.abs()).abs() < 1e-9, "knot {mid}, foot {t}, {off} off (tangent {along:?}): {got}");
                }
            }
        }
    }
}

//! Regression tests for OCCT #1872: TrimmedCurve and TrimmedCurve2d must reject non-finite
//! (NaN / ±inf) trim parameters on both periodic and non-periodic basis curves without
//! hanging, panicking, or accepting NaN bounds.

use std::sync::Arc;

use occt_geom::geom2d::{
    BSplineCurve2d, BezierCurve2d, Circle2d, Curve2d, GeomCurve2d, Line2d, TrimmedCurve2d,
};
use occt_geom::{
    BSplineCurve, BezierCurve, Circle, Curve, GeomCurve, Line, TrimmedCurve,
};
use occt_gp::{Ax1, Ax2, Ax22d, Dir, Dir2d, Pnt, Pnt2d};

const NON_FINITE_PAIRS: [(f64, f64); 9] = [
    (f64::NAN, 1.0),
    (0.0, f64::NAN),
    (f64::NAN, f64::NAN),
    (f64::INFINITY, 1.0),
    (0.0, f64::INFINITY),
    (f64::NEG_INFINITY, 1.0),
    (0.0, f64::NEG_INFINITY),
    (f64::NEG_INFINITY, f64::INFINITY),
    (f64::INFINITY, f64::NEG_INFINITY),
];

fn periodic_bspline_3d() -> Arc<Curve> {
    let poles = vec![
        Pnt::new(1.0, 0.0, 0.0),
        Pnt::new(0.0, 1.0, 0.0),
        Pnt::new(-1.0, 0.0, 0.0),
        Pnt::new(0.0, -1.0, 0.0),
    ];
    let knots = vec![0.0, 1.0, 2.0, 3.0, 4.0];
    let mults = vec![1, 1, 1, 1, 1];
    Arc::new(Curve::BSpline(
        BSplineCurve::new(poles, knots, mults, 2, true).expect("periodic bspline 3d"),
    ))
}

fn periodic_bspline_2d() -> Arc<Curve2d> {
    let poles = vec![
        Pnt2d::new(1.0, 0.0),
        Pnt2d::new(0.0, 1.0),
        Pnt2d::new(-1.0, 0.0),
        Pnt2d::new(0.0, -1.0),
    ];
    let knots = vec![0.0, 1.0, 2.0, 3.0, 4.0];
    let mults = vec![1, 1, 1, 1, 1];
    Arc::new(Curve2d::BSpline(
        BSplineCurve2d::new(poles, knots, mults, 2, true).expect("periodic bspline 2d"),
    ))
}

#[test]
fn occt_issue_1872_trimmed_curve_3d_rejects_non_finite() {
    let line: Arc<Curve> = Arc::new(Curve::Line(Line::new(Ax1::new(
        Pnt::new(0.0, 0.0, 0.0),
        Dir::DX,
    ))));
    let bezier: Arc<Curve> = Arc::new(Curve::Bezier(
        BezierCurve::new(vec![
            Pnt::new(0.0, 0.0, 0.0),
            Pnt::new(1.0, 2.0, 0.0),
            Pnt::new(2.0, 0.0, 0.0),
        ])
        .unwrap(),
    ));
    let circle: Arc<Curve> = Arc::new(Curve::Circle(
        Circle::new(Ax2::new(Pnt::new(0.0, 0.0, 0.0), Dir::DZ, Dir::DX).unwrap(), 5.0).unwrap(),
    ));
    let pbs = periodic_bspline_3d();

    for basis in [&line, &bezier, &circle, &pbs] {
        for &(u1, u2) in &NON_FINITE_PAIRS {
            for &adjust in &[true, false] {
                for &sense in &[true, false] {
                    assert!(
                        TrimmedCurve::new(basis.clone(), u1, u2, sense, adjust).is_err(),
                        "TrimmedCurve::new should reject ({u1}, {u2}) (periodic={}, adjust={adjust}, sense={sense})",
                        basis.is_periodic()
                    );
                }
            }
            assert!(TrimmedCurve::with_defaults(basis.clone(), u1, u2).is_err());
        }

        // set_trim on an existing valid TrimmedCurve must fail and preserve original bounds.
        let mut tc = TrimmedCurve::with_defaults(basis.clone(), 0.2, 0.8).expect("valid trim");
        let (orig_f, orig_l) = (tc.first_parameter(), tc.last_parameter());
        for &(u1, u2) in &NON_FINITE_PAIRS {
            assert!(tc.set_trim(u1, u2, true, true).is_err());
            assert!(tc.set_trim(u1, u2, true, false).is_err());
            assert_eq!(tc.first_parameter(), orig_f);
            assert_eq!(tc.last_parameter(), orig_l);
        }
    }
}

#[test]
fn occt_issue_1872_trimmed_curve_2d_rejects_non_finite() {
    let line: Arc<Curve2d> = Arc::new(Curve2d::Line(Line2d::new(occt_gp::Ax2d::new(
        Pnt2d::new(0.0, 0.0),
        Dir2d::DX,
    ))));
    let bezier: Arc<Curve2d> = Arc::new(Curve2d::Bezier(
        BezierCurve2d::new(vec![
            Pnt2d::new(0.0, 0.0),
            Pnt2d::new(1.0, 2.0),
            Pnt2d::new(2.0, 0.0),
        ])
        .unwrap(),
    ));
    let circle: Arc<Curve2d> = Arc::new(Curve2d::Circle(
        Circle2d::from_ax22d(Ax22d::new(Pnt2d::new(0.0, 0.0), Dir2d::DX, Dir2d::DY), 5.0)
            .unwrap(),
    ));
    let pbs = periodic_bspline_2d();

    for basis in [&line, &bezier, &circle, &pbs] {
        for &(u1, u2) in &NON_FINITE_PAIRS {
            for &adjust in &[true, false] {
                for &sense in &[true, false] {
                    assert!(
                        TrimmedCurve2d::new(basis.clone(), u1, u2, sense, adjust).is_err(),
                        "TrimmedCurve2d::new should reject ({u1}, {u2}) (periodic={}, adjust={adjust}, sense={sense})",
                        basis.is_periodic()
                    );
                }
            }
            assert!(TrimmedCurve2d::with_defaults(basis.clone(), u1, u2).is_err());
        }

        // set_trim on an existing valid TrimmedCurve2d must fail and preserve original bounds.
        let mut tc = TrimmedCurve2d::with_defaults(basis.clone(), 0.2, 0.8).expect("valid trim");
        let (orig_f, orig_l) = (tc.first_parameter(), tc.last_parameter());
        for &(u1, u2) in &NON_FINITE_PAIRS {
            assert!(tc.set_trim(u1, u2, true, true).is_err());
            assert!(tc.set_trim(u1, u2, true, false).is_err());
            assert_eq!(tc.first_parameter(), orig_f);
            assert_eq!(tc.last_parameter(), orig_l);
        }
    }
}

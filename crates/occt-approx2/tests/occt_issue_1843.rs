//! Regression tests for OCCT #1843: SameParameter tolerance computation must check all samples
//! including exact `first` and `last` endpoints, and must explicitly guard `is_finite()` on 3D
//! points, 2D UV points, and surface evaluations so NaN / Inf is never silently ignored by `max`.

use std::sync::Arc;

use occt_approx2::approx_same_parameter::{compute_tol_reached, SameParameter};
use occt_brepadaptor::{Curve2dAdaptor, CurveAdaptor, CurveOnSurface, SurfaceAdaptor};
use occt_geom::geom2d::{BezierCurve2d, Curve2d, Line2d};
use occt_geom::{
    BezierCurve, BezierSurface, Curve, Geom2dAdaptorCurve, GeomAdaptorCurve, GeomAdaptorSurface,
    Line, Plane, Surface,
};
use occt_gp::{precision, Ax1, Ax2d, Ax3, Dir, Dir2d, Pnt, Pnt2d};

fn xy_plane() -> Arc<Surface> {
    Arc::new(Surface::Plane(Plane::new(Ax3::default())))
}

#[test]
fn occt_issue_1843_exact_endpoints_checked() {
    // 3D curve and 2D pcurve on XY plane agree at u = 0, deviate sharply by 10.0 at u = 1.
    let c3d = Arc::new(Curve::Bezier(
        BezierCurve::new(vec![
            Pnt::new(0.0, 0.0, 0.0),
            Pnt::new(0.5, 0.0, 0.0),
            Pnt::new(1.0, 0.0, 10.0),
        ])
        .unwrap(),
    ));
    let c2d = Arc::new(Curve2d::Line(Line2d::new(Ax2d::new(
        Pnt2d::new(0.0, 0.0),
        Dir2d::DX,
    ))));
    let surf = xy_plane();

    let a3 = CurveAdaptor::Geom(GeomAdaptorCurve::with_bounds(&c3d, 0.0, 1.0).unwrap());
    let a2 = Curve2dAdaptor::Geom(Geom2dAdaptorCurve::with_bounds(&c2d, 0.0, 1.0).unwrap());
    let asurf = SurfaceAdaptor::Geom(GeomAdaptorSurface::new(&surf).unwrap());
    let cons = CurveOnSurface::new(a2, asurf).unwrap();

    // Exact endpoint at u = 1 has distance 10.0 -> compute_tol_reached must be >= 1.05 * 10.0.
    let tol = compute_tol_reached(&a3, &cons, 22);
    assert!(
        (tol - 10.5).abs() < 1e-9,
        "expected 1.05 * 10.0 = 10.5 at exact last endpoint, got {tol}"
    );

    // Same check with sharp deviation at exact first endpoint u = 0.
    let c3d_start = Arc::new(Curve::Bezier(
        BezierCurve::new(vec![
            Pnt::new(0.0, 0.0, 7.0),
            Pnt::new(0.5, 0.0, 0.0),
            Pnt::new(1.0, 0.0, 0.0),
        ])
        .unwrap(),
    ));
    let a3_start = CurveAdaptor::Geom(GeomAdaptorCurve::with_bounds(&c3d_start, 0.0, 1.0).unwrap());
    let tol_start = compute_tol_reached(&a3_start, &cons, 22);
    assert!(
        (tol_start - 7.35).abs() < 1e-9,
        "expected 1.05 * 7.0 = 7.35 at exact first endpoint, got {tol_start}"
    );
}

#[test]
fn occt_issue_1843_nan_in_3d_curve_never_silently_ignored() {
    for &bad in &[f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        // Non-finite at exact endpoint u = 1 (and also spreads into interior via Bernstein basis).
        let c3d = Arc::new(Curve::Bezier(
            BezierCurve::new(vec![
                Pnt::new(0.0, 0.0, 0.0),
                Pnt::new(0.5, 0.0, 0.0),
                Pnt::new(1.0, bad, 0.0),
            ])
            .unwrap(),
        ));
        let c2d = Arc::new(Curve2d::Line(Line2d::new(Ax2d::new(
            Pnt2d::new(0.0, 0.0),
            Dir2d::DX,
        ))));
        let surf = xy_plane();

        let a3 = CurveAdaptor::Geom(GeomAdaptorCurve::with_bounds(&c3d, 0.0, 1.0).unwrap());
        let a2 = Curve2dAdaptor::Geom(Geom2dAdaptorCurve::with_bounds(&c2d, 0.0, 1.0).unwrap());
        let asurf = SurfaceAdaptor::Geom(GeomAdaptorSurface::new(&surf).unwrap());
        let cons = CurveOnSurface::new(a2.clone(), asurf.clone()).unwrap();

        let tol = compute_tol_reached(&a3, &cons, 22);
        assert!(
            precision::is_infinite(tol),
            "compute_tol_reached must reject {bad} in 3D curve, got {tol}"
        );

        let sp = SameParameter::with_adaptors(a3, a2, asurf, 1e-5);
        match sp {
            Err(_) => {}
            Ok(sp) => {
                assert!(
                    !sp.is_done(),
                    "SameParameter must not report is_done=true when 3D curve evaluates to {bad}"
                );
            }
        }
    }
}

#[test]
fn occt_issue_1843_nan_in_2d_pcurve_never_silently_ignored() {
    for &bad in &[f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        let c3d = Arc::new(Curve::Line(Line::new(Ax1::new(Pnt::new(0.0, 0.0, 0.0), Dir::DX))));
        let c2d = Arc::new(Curve2d::Bezier(
            BezierCurve2d::new(vec![
                Pnt2d::new(0.0, 0.0),
                Pnt2d::new(0.5, bad),
                Pnt2d::new(1.0, 0.0),
            ])
            .unwrap(),
        ));
        let surf = xy_plane();

        let a3 = CurveAdaptor::Geom(GeomAdaptorCurve::with_bounds(&c3d, 0.0, 1.0).unwrap());
        let a2 = Curve2dAdaptor::Geom(Geom2dAdaptorCurve::with_bounds(&c2d, 0.0, 1.0).unwrap());
        let asurf = SurfaceAdaptor::Geom(GeomAdaptorSurface::new(&surf).unwrap());
        let cons = CurveOnSurface::new(a2.clone(), asurf.clone()).unwrap();

        let tol = compute_tol_reached(&a3, &cons, 22);
        assert!(
            precision::is_infinite(tol),
            "compute_tol_reached must reject {bad} in 2D pcurve, got {tol}"
        );

        let sp = SameParameter::with_adaptors(a3, a2, asurf, 1e-5);
        match sp {
            Err(_) => {}
            Ok(sp) => {
                assert!(
                    !sp.is_done(),
                    "SameParameter must not report is_done=true when 2D pcurve evaluates to {bad}"
                );
            }
        }
    }
}

#[test]
fn occt_issue_1843_nan_in_surface_evaluation_never_silently_ignored() {
    for &bad in &[f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        let c3d = Arc::new(Curve::Line(Line::new(Ax1::new(Pnt::new(0.0, 0.0, 0.0), Dir::DX))));
        let c2d = Arc::new(Curve2d::Line(Line2d::new(Ax2d::new(
            Pnt2d::new(0.0, 0.0),
            Dir2d::DX,
        ))));
        // Bilinear Bezier surface with one non-finite pole at (u=1, v=0).
        let poles = [
            Pnt::new(0.0, 0.0, 0.0),
            Pnt::new(0.0, 1.0, 0.0),
            Pnt::new(1.0, 0.0, bad),
            Pnt::new(1.0, 1.0, 0.0),
        ];
        let surf = Arc::new(Surface::Bezier(BezierSurface::new(&poles, 2).unwrap()));

        let a3 = CurveAdaptor::Geom(GeomAdaptorCurve::with_bounds(&c3d, 0.0, 1.0).unwrap());
        let a2 = Curve2dAdaptor::Geom(Geom2dAdaptorCurve::with_bounds(&c2d, 0.0, 1.0).unwrap());
        let asurf = SurfaceAdaptor::Geom(GeomAdaptorSurface::new(&surf).unwrap());
        let cons = CurveOnSurface::new(a2.clone(), asurf.clone()).unwrap();

        let tol = compute_tol_reached(&a3, &cons, 22);
        assert!(
            precision::is_infinite(tol),
            "compute_tol_reached must reject {bad} in surface evaluation, got {tol}"
        );

        let sp = SameParameter::with_adaptors(a3, a2, asurf, 1e-5);
        match sp {
            Err(_) => {}
            Ok(sp) => {
                assert!(
                    !sp.is_done(),
                    "SameParameter must not report is_done=true when surface evaluates to {bad}"
                );
            }
        }
    }
}

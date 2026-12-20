//! Regression tests for OCCT #1675: BRepGProp / Gauss integration on swept B-splines and
//! full-revolution surfaces must run U-direction subdivision/refinement and include U's error
//! in the error estimate so surface area and volume match exact analytical values.

use std::f64::consts::PI;
use std::sync::Arc;

use occt_geom::{
    BSplineCurve, Curve, GeomCurve, Surface, SurfaceOfLinearExtrusion, SurfaceOfRevolution,
    ToroidalSurface,
};
use occt_gp::{Ax1, Ax3, Dir, Pnt};
use occt_gprop::{
    surface_properties, surface_properties_eps, volume_properties, volume_properties_eps,
};
use occt_topo::Builder;

fn make_natural_face(s: Surface) -> occt_topo::Shape {
    Builder.make_face(Some(Arc::new(s)), 1e-7).into_shape()
}

/// High-accuracy composite Gauss-Legendre 1D quadrature reference for exact analytical verification.
fn integrate_1d(a: f64, b: f64, panels: usize, f: impl Fn(f64) -> f64) -> f64 {
    let mut gp = occt_math::vector::Vector::new(1, 15);
    let mut gw = occt_math::vector::Vector::new(1, 15);
    occt_math::integration::gauss_points(15, &mut gp);
    occt_math::integration::gauss_weights(15, &mut gw);
    let h = (b - a) / panels as f64;
    let mut total = 0.0;
    for p in 0..panels {
        let x0 = a + p as f64 * h;
        let x1 = x0 + h;
        let mid = 0.5 * (x0 + x1);
        let half = 0.5 * (x1 - x0);
        let mut s = 0.0;
        for i in 1..=15 {
            s += gw[i] * f(mid + half * gp[i]);
        }
        total += half * s;
    }
    total
}

#[test]
fn occt_issue_1675_full_torus_area_and_volume() {
    let r_maj = 10.0;
    let r_min = 3.0;
    let torus = ToroidalSurface::new(Ax3::default(), r_maj, r_min).unwrap();
    let face = make_natural_face(Surface::Torus(torus));

    let exact_area = 4.0 * PI * PI * r_maj * r_min;
    let exact_vol = 2.0 * PI * PI * r_maj * r_min * r_min;

    let sp = surface_properties(&face, false).unwrap();
    assert!(
        (sp.mass() - exact_area).abs() / exact_area < 1e-10,
        "fixed-order torus area {} vs exact {exact_area}",
        sp.mass()
    );

    let (sp_eps, s_err) = surface_properties_eps(&face, 1e-6, false).unwrap();
    assert!(s_err.is_finite() && s_err < 1e-5, "torus area err {s_err}");
    assert!(
        (sp_eps.mass() - exact_area).abs() / exact_area < 1e-7,
        "adaptive torus area {} vs exact {exact_area}",
        sp_eps.mass()
    );

    let vp = volume_properties(&face, false, false).unwrap();
    assert!(
        (vp.mass() - exact_vol).abs() / exact_vol < 1e-10,
        "fixed-order torus volume {} vs exact {exact_vol}",
        vp.mass()
    );

    let (vp_eps, v_err) = volume_properties_eps(&face, 1e-6, false, false).unwrap();
    assert!(v_err.is_finite() && v_err < 1e-5, "torus vol err {v_err}");
    assert!(
        (vp_eps.mass() - exact_vol).abs() / exact_vol < 1e-7,
        "adaptive torus volume {} vs exact {exact_vol}",
        vp_eps.mass()
    );
}

#[test]
fn occt_issue_1675_full_revolution_multispan_bspline_surface() {
    // Multi-span cubic B-spline profile in XZ plane revolved 2*PI around the Z axis.
    // Closed profile endpoints at r = 0 (z = 0 and z = 6) so the surface of revolution itself
    // bounds a closed solid with zero cap area!
    let poles = vec![
        Pnt::new(0.0, 0.0, 0.0),
        Pnt::new(4.0, 0.0, 0.5),
        Pnt::new(1.5, 0.0, 1.5),
        Pnt::new(5.5, 0.0, 3.0),
        Pnt::new(2.0, 0.0, 4.5),
        Pnt::new(4.5, 0.0, 5.5),
        Pnt::new(0.0, 0.0, 6.0),
    ];
    let knots = vec![0.0, 1.0, 2.0, 3.0, 4.0];
    let mults = vec![4, 1, 1, 1, 4];
    let profile = BSplineCurve::new(poles, knots, mults, 3, false).unwrap();

    // Analytical reference via 1D Pappus/Gauss-Legendre over each knot span [k, k+1]:
    // Area = 2*pi * int r(v) * sqrt(r'(v)^2 + z'(v)^2) dv
    // Volume = pi * int r(v)^2 * z'(v) dv (signed; outward normal on SurfaceOfRevolution(profile, +Z)
    // has D1U x D1V pointing outward when z increases along v).
    let mut exact_area = 0.0;
    let mut exact_vol = 0.0;
    for span in 0..4 {
        let a = span as f64;
        let b = (span + 1) as f64;
        exact_area += integrate_1d(a, b, 16, |v| {
            let d = profile.d1(v).unwrap();
            2.0 * PI * d.p.x() * (d.d1.x().hypot(d.d1.z()))
        });
        exact_vol += integrate_1d(a, b, 16, |v| {
            let d = profile.d1(v).unwrap();
            PI * d.p.x() * d.p.x() * d.d1.z()
        });
    }

    let rev = SurfaceOfRevolution::new(
        Arc::new(Curve::BSpline(profile)),
        &Ax1::new(Pnt::new(0.0, 0.0, 0.0), Dir::DZ),
    );
    let face = make_natural_face(Surface::Revolution(rev));

    let (sp_eps, s_err) = surface_properties_eps(&face, 1e-6, false).unwrap();
    assert!(
        (0.0..1e-5).contains(&s_err),
        "unexpected s_err={s_err}, area={}, exact={exact_area}",
        sp_eps.mass()
    );
    assert!(
        (sp_eps.mass() - exact_area).abs() / exact_area < 1e-6,
        "adaptive revolution area {} vs exact {exact_area}",
        sp_eps.mass()
    );

    let (vp_eps, v_err) = volume_properties_eps(&face, 1e-6, false, false).unwrap();
    assert!((0.0..1e-5).contains(&v_err));
    assert!(
        (vp_eps.mass().abs() - exact_vol).abs() / exact_vol < 1e-6,
        "adaptive revolution volume {} vs exact {exact_vol}",
        vp_eps.mass().abs()
    );
}

#[test]
fn occt_issue_1675_extruded_wavy_bspline_u_direction_refinement() {
    // SurfaceOfLinearExtrusion along Z of a multi-span wavy cubic B-spline in XY:
    // linear in V (so L-error is identically 0!), highly curved/oscillatory in U.
    // Only working U-direction subdivision/refinement + U-error inclusion can accurately
    // integrate this surface under adaptive `eps`.
    let poles = vec![
        Pnt::new(0.0, 0.0, 0.0),
        Pnt::new(1.0, 4.0, 0.0),
        Pnt::new(2.0, -4.0, 0.0),
        Pnt::new(3.0, 5.0, 0.0),
        Pnt::new(4.0, -5.0, 0.0),
        Pnt::new(5.0, 4.0, 0.0),
        Pnt::new(6.0, -3.0, 0.0),
        Pnt::new(7.0, 0.0, 0.0),
    ];
    let knots = vec![0.0, 1.0, 2.0, 3.0, 4.0, 5.0];
    let mults = vec![4, 1, 1, 1, 1, 4];
    let bs = BSplineCurve::new(poles, knots, mults, 3, false).unwrap();

    // Exact arc length of the B-spline curve over its 5 spans, times extrusion height H = 4.0.
    let height = 4.0;
    let mut exact_len = 0.0;
    for span in 0..5 {
        let a = span as f64;
        let b = (span + 1) as f64;
        exact_len += integrate_1d(a, b, 16, |u| bs.d1(u).unwrap().d1.magnitude());
    }
    let exact_area = exact_len * height;

    let ext = SurfaceOfLinearExtrusion::new(Arc::new(Curve::BSpline(bs)), Dir::DZ);
    let trimmed = occt_geom::RectangularTrimmedSurface::new(
        Arc::new(Surface::LinearExtrusion(ext)),
        0.0,
        5.0,
        0.0,
        height,
        true,
        true,
    )
    .unwrap();
    let face = make_natural_face(Surface::RectangularTrimmed(trimmed));

    let (sp_eps, s_err) = surface_properties_eps(&face, 1e-6, false).unwrap();
    assert!(
        (0.0..1e-5).contains(&s_err),
        "unexpected s_err={s_err}, area={}, exact={exact_area}",
        sp_eps.mass()
    );
    assert!(
        (sp_eps.mass() - exact_area).abs() / exact_area < 1e-6,
        "adaptive extruded B-spline area {} vs exact {exact_area}",
        sp_eps.mass()
    );

    let sp_fixed = surface_properties(&face, false).unwrap();
    assert!(
        (sp_fixed.mass() - exact_area).abs() / exact_area < 1e-3,
        "fixed-order extruded B-spline area {} vs exact {exact_area}",
        sp_fixed.mass()
    );
}

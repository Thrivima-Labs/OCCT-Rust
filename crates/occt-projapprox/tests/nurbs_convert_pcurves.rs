//! BRepBuilderAPI_NurbsConvert and BRepBuilderAPI_GTransform on solids whose edges lie on planes, on seams and at
//! poles: NewCurve2d projects every pcurve anew (ProjLib_ComputeApprox on a plane, ComputeApproxOnPolarSurface on
//! the rest, the two pcurves of a seam together) and measures each edge's tolerance on the new surface.

use std::f64::consts::PI;

use occt_check::Analyzer;
use occt_gp::{GTrsf, Mat, XYZ};
use occt_gprop::brep_gprop::{surface_properties_eps, volume_properties_eps};
use occt_prim::api::MakeOneAxis;
use occt_projapprox::brep_convert::{gtransform, nurbs_convert};
use occt_topo::brep::tool as bt;
use occt_topo::{Explorer, Shape, ShapeEnum};

fn diag(a: f64, b: f64, c: f64) -> GTrsf {
    GTrsf::from_mat(
        Mat::new(a, 0.0, 0.0, 0.0, b, 0.0, 0.0, 0.0, c),
        XYZ::new(0.0, 0.0, 0.0),
    )
}

/// The BRepCheck statuses other than NoError, with the shapes they are on.
fn invalid(s: &Shape) -> Vec<String> {
    let ana = Analyzer::new(s, true).unwrap();
    let mut out = Vec::new();
    for i in 1..=ana.extent() {
        if let Some(r) = ana.result_at(i) {
            for (sub, st) in r.base().status_map().iter() {
                if st.iter().any(|x| *x != occt_check::status::Status::NoError) {
                    out.push(format!(
                        "{:?} in {:?}: {:?}",
                        ana.find_key(i).shape_type(),
                        sub.shape_type(),
                        st
                    ));
                }
            }
        }
    }
    out
}

fn all_bspline(s: &Shape) -> bool {
    let mut ex = Explorer::find(s, ShapeEnum::Face);
    while ex.more() {
        let f = occt_topo::Face::from_shape_unchecked(ex.current().clone());
        if !matches!(
            bt::surface(&f).0.as_deref(),
            Some(occt_geom::Surface::BSpline(_))
        ) {
            return false;
        }
        ex.next();
    }
    true
}

fn check(s: &Shape, volume: f64, area: Option<f64>) {
    assert!(!s.is_null());
    assert!(all_bspline(s));
    let v = volume_properties_eps(s, 1e-12, false, false)
        .unwrap()
        .0
        .mass();
    assert!(
        (v - volume).abs() < 1e-9 * volume,
        "volume {v} against {volume}"
    );
    if let Some(area) = area {
        let a = surface_properties_eps(s, 1e-12, false).unwrap().0.mass();
        assert!((a - area).abs() < 1e-9 * area, "area {a} against {area}");
    }
    let bad = invalid(s);
    assert!(bad.is_empty(), "{bad:#?}");
}

#[test]
fn cylinder_converted_and_stretched_along_its_axis() {
    // Planes whose circles project with ComputeApprox, a cylinder with a seam.
    let cyl: Shape = MakeOneAxis::cylinder(3.0, 4.0).solid().unwrap().into();
    check(&nurbs_convert(&cyl).unwrap(), 36.0 * PI, Some(42.0 * PI));
    check(
        &gtransform(&cyl, &diag(1.0, 1.0, 2.5)).unwrap(),
        90.0 * PI,
        Some(78.0 * PI),
    );
}

#[test]
fn sphere_stretched_into_an_ellipsoid() {
    // A seam and two degenerated edges at the poles.
    let ball: Shape = MakeOneAxis::sphere(1.0).solid().unwrap().into();
    check(
        &nurbs_convert(&ball).unwrap(),
        4.0 * PI / 3.0,
        Some(4.0 * PI),
    );
    check(
        &gtransform(&ball, &diag(3.0, 2.0, 1.5)).unwrap(),
        4.0 * PI * 9.0 / 3.0,
        None,
    );
}

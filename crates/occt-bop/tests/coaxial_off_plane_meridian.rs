//! A surface of revolution whose basis curve leaves the meridian plane meets a coaxial surface along
//! parallels (occt-inttools `coaxial`, fitted meridian). The half disc x = R, y >= 0, y^2 + z^2 <= r^2 turned
//! about Z fills R <= rho <= sqrt(R^2 + r^2 - z^2): volume 4 pi r^3 / 3 whatever R. It lies inside the torus
//! (R, r) and touches it along the circles z = +-r, rho = R, where the two surfaces are tangent. Closed-form
//! checks of the fitted path on whole solids; the walk also gets these right (the failing configuration,
//! partial faces from the five-axis dome, is occt-inttools tests/ff_coaxial_fitted_meridian.rs).

use std::f64::consts::{PI, TAU};
use std::sync::Arc;

use occt_bop::{Common, Cut};
use occt_brepbuilder::{MakeEdge, MakeFace, MakeWire};
use occt_check::Analyzer;
use occt_geom::{Circle, Curve, GeomCurve, HCurve, HSurface, Plane, Surface};
use occt_gp::{Ax2, Ax3, Dir, Pnt};
use occt_gprop::volume_properties_eps;
use occt_prim::api::MakeOneAxis;
use occt_prim::MakeRevol;
use occt_topo::brep::tool as bt;
use occt_topo::{Edge, Explorer, Shape, ShapeEnum, Vertex};

/// The half disc in the plane x = `big_r` (its normal radial), centre (R, 0, 0), radius `r`, y >= 0, turned
/// once about Z.
fn turned_half_disc(big_r: f64, r: f64) -> Shape {
    let centre = Pnt::new(big_r, 0.0, 0.0);
    // From (R, 0, -r) through (R, r, 0) to (R, 0, r).
    let ax = Ax2::new(
        centre,
        Dir::new(-1.0, 0.0, 0.0).unwrap(),
        Dir::new(0.0, 0.0, -1.0).unwrap(),
    )
    .unwrap();
    let circ: HCurve = Arc::new(Curve::Circle(Circle::new(ax, r).unwrap()));
    let arc = MakeEdge::curve_params(&circ, 0.0, PI)
        .unwrap()
        .edge()
        .unwrap()
        .clone();
    let (a, b) = (circ.value(0.0).unwrap(), circ.value(PI).unwrap());
    let seg = MakeEdge::from_points(&b, &a)
        .unwrap()
        .edge()
        .unwrap()
        .clone();
    let wire = MakeWire::from_edges(&[arc, seg])
        .unwrap()
        .wire()
        .unwrap()
        .clone();
    let plane: HSurface = Arc::new(Surface::Plane(Plane::new(Ax3::from_pnt_d_d(
        centre,
        occt_gp::D::X,
        occt_gp::D::Y,
    ))));
    let face = MakeFace::surface_wire(&plane, &wire, true)
        .unwrap()
        .face_result()
        .unwrap()
        .clone();
    let s = MakeRevol::new(face.as_shape(), &occt_gp::gp::OZ, TAU, true)
        .unwrap()
        .shape()
        .clone();
    if volume_properties_eps(&s, 1e-12, false, false)
        .unwrap()
        .0
        .mass()
        < 0.0
    {
        s.reversed()
    } else {
        s
    }
}

fn torus(big_r: f64, r: f64) -> Shape {
    MakeOneAxis::torus(big_r, r).solid().unwrap().into()
}

fn max_tolerance(s: &Shape) -> f64 {
    let mut t: f64 = 0.0;
    let mut ex = Explorer::new(s, ShapeEnum::Edge, ShapeEnum::Shape);
    while ex.more() {
        t = t.max(bt::tolerance_edge(&Edge::from_shape_unchecked(
            ex.current().clone(),
        )));
        ex.next();
    }
    let mut ex = Explorer::new(s, ShapeEnum::Vertex, ShapeEnum::Shape);
    while ex.more() {
        t = t.max(bt::tolerance_vertex(&Vertex::from_shape_unchecked(
            ex.current().clone(),
        )));
        ex.next();
    }
    t
}

fn check(s: &Shape, volume: f64) {
    let v = volume_properties_eps(s, 1e-12, false, false)
        .unwrap()
        .0
        .mass();
    assert!(
        (v - volume).abs() <= 1e-9 * volume,
        "volume {v}, expected {volume}"
    );
    assert!(
        Analyzer::new(s, true).unwrap().is_valid(s).unwrap(),
        "the result is not valid"
    );
    let t = max_tolerance(s);
    assert!(t <= 1e-5, "a tolerance grew to {t}");
}

#[test]
fn turned_half_disc_is_its_own_common_with_the_torus_it_touches() {
    for (big_r, r) in [(44.0, 4.0), (10.0, 3.0)] {
        let disc = turned_half_disc(big_r, r);
        check(&disc, 4.0 * PI * r * r * r / 3.0);
        let mut op = Common::new(torus(big_r, r), disc);
        op.build();
        assert!(op.is_done(), "R {big_r}");
        check(op.shape(), 4.0 * PI * r * r * r / 3.0);
    }
}

#[test]
fn torus_cut_by_the_turned_half_disc_it_touches() {
    for (big_r, r) in [(44.0, 4.0), (10.0, 3.0)] {
        let mut op = Cut::new(torus(big_r, r), turned_half_disc(big_r, r));
        op.build();
        assert!(op.is_done(), "R {big_r}");
        check(
            op.shape(),
            2.0 * PI * PI * big_r * r * r - 4.0 * PI * r * r * r / 3.0,
        );
    }
}

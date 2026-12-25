//! BRepPrimAPI_MakePrism against goldens/prim_prism.json (oracle/prim_prism.cpp): the input shape is read from the
//! same .brep text OCCT swept.
mod common;
use common::*;
use occt_gp::{Dir, Vec3};
use occt_prim::prism::MakePrism;
use occt_testkit::golden;
use occt_topo::Shape;

fn make(c: &serde_json::Value) -> Result<Shape, String> {
    let v = nums(&c["in"]);
    let input = occt_topo::brep_tools::read(c["input"].as_str().unwrap()).map_err(|e| format!("read: {e}"))?.shape;
    let vec = Vec3::new(v[0], v[1], v[2]);
    let (mode, copy, canon) = (v[3] as i64, v[4] != 0., v[5] != 0.);
    let r = if mode < 4 {
        MakePrism::new(&input, &vec, copy, canon)
    } else {
        Dir::from_vec(vec).map_err(occt_prim::Error::from).and_then(|d| MakePrism::new_dir(&input, &d, mode == 4, copy, canon))
    };
    match r {
        Ok(m) if !m.shape.is_null() => Ok(m.shape),
        Ok(_) => Err("null shape".into()),
        Err(e) => Err(e.to_string()),
    }
}

#[test]
fn prism() {
    let mut t = Tally::default();
    for c in golden("prim_prism") {
        t.check(&c, make(&c));
    }
    t.finish("prim_prism");
}

/// A ball-end mill's leading half ball (the lower half of a sphere cut through its centre square to
/// the slide) swept along the slide. The face crosses the sphere's seam, so its U bounds are the
/// whole period and the middle of its UV box lies on the trailing half: OCCT 8.0.2 orients the solid
/// by the normal there and returns it inside out (volume −71.546). The face's vector area gives the
/// sign of the volume swept.
#[test]
fn prism_of_a_face_whose_uv_middle_is_off_it() {
    let f = occt_topo::brep_tools::read(include_str!("data/half_ball_across_seam.brep"))
        .unwrap()
        .shape;
    let v = Vec3::new(5.0, 0.0, -0.060_497_472_914_843_53);
    let m = MakePrism::new(&f, &v, false, true).unwrap();
    let (g, _) = occt_gprop::volume_properties_eps(&m.shape, 1e-9, false, false).unwrap();
    assert!((g.mass() - 71.546_27).abs() < 1e-3, "volume {}", g.mass());
    assert!(occt_check::Analyzer::new(&m.shape, true)
        .unwrap()
        .is_valid_shape()
        .unwrap());
}

/// A Bezier curve 5e-8 wide across its chord, whose tangent at the start runs across the chord
/// (the top of a sliver of an ellipse, as the shadow of a drum's end seen almost edge on gives),
/// extruded along a direction its poles are coplanar with to 1e-7: the plane it lies in. Built
/// through the start's tangent, the plane stood square to the curve and the face's parameter
/// curves collapsed (its area 0, its wire reversed).
#[test]
fn prism_of_a_spline_turning_sharply_at_its_start() {
    use occt_geom::{BezierCurve, Curve, HCurve};
    use occt_gp::Pnt;
    let c: HCurve = std::sync::Arc::new(Curve::Bezier(
        BezierCurve::new(vec![
            Pnt::new(0.0, 0.0, 0.0),
            Pnt::new(5e-8, 0.0, 0.0),
            Pnt::new(5e-8, 1.0, 0.0),
        ])
        .unwrap(),
    ));
    let e = occt_brepbuilder::MakeEdge::curve(&c)
        .unwrap()
        .edge()
        .unwrap()
        .clone();
    let m = MakePrism::new(e.as_shape(), &Vec3::new(0.0, 0.0, 2.0), false, true).unwrap();
    let mut ex = occt_topo::top_exp::Explorer::find(&m.shape, occt_topo::ShapeEnum::Face);
    let f = occt_topo::Face::from_shape_unchecked(ex.current().clone());
    ex.next();
    assert!(!ex.more(), "one face");
    let s = occt_topo::brep::tool::surface(&f).0.unwrap();
    let occt_geom::Surface::Plane(pl) = &*s else {
        panic!("{s:?}")
    };
    // square to (1, 0, 0), up to the curve's bow of 5e-8
    let n = *pl.pln().axis().direction();
    assert!(n.x().abs() > 1.0 - 1e-14 && n.z() == 0.0, "{n:?}");
    // the curve is 1 + O(1e-15) long: the face is 2 square
    let (g, _) = occt_gprop::surface_properties_eps(&m.shape, 1e-12, false).unwrap();
    assert!((g.mass() - 2.0).abs() < 1e-9, "area {}", g.mass());
    assert!(occt_check::Analyzer::new(&m.shape, true)
        .unwrap()
        .is_valid_shape()
        .unwrap());
}

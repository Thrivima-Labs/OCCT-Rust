//! Rounds of radius 2 on the 3DBenchy hull's stem and transom edges (free-form B-spline faces meeting along
//! B-spline edges that run into planar caps at both ends).
//!
//! At the last station of each edge the ball's contacts lean a little past the hull faces' natural v range,
//! where the edge meets the deck cap. The B-spline faces have to be carried on there, as OCCT's walk carries on
//! past a face boundary; clamping the solver to the natural range left that station without a solution.
//! Expected values are OCCT 8.0.2's BRepFilletAPI_MakeFillet on the same shape and edges, measured with
//! BRepGProp at eps 1e-9 (the plain Gauss rule is off by ~1e-5 on these faces in both kernels).
use occt_fillet::brep_fillet_api::MakeFillet;
use occt_geom::GeomCurve;
use occt_gp::Pnt;
use occt_topo::{Shape, ShapeEnum};

fn hull() -> Shape {
    occt_topo::brep_tools::read(include_str!("data/benchy_hull_sharp.brep"))
        .expect("brep")
        .shape
}

/// The edge passing nearest `q`.
fn edge_near(s: &Shape, q: &Pnt) -> occt_topo::Edge {
    let mut m = occt_topo::top_tools::IndexedMapOfShape::new();
    occt_topo::top_exp::map_shapes(s, ShapeEnum::Edge, &mut m);
    let (mut best, mut bd) = (0, f64::MAX);
    for i in 1..=m.extent() {
        let e = occt_topo::topods::edge(m.find_key(i)).unwrap();
        if let Ok((Some(c), f, l)) = occt_topo::brep::tool::curve_transformed(&e) {
            for k in 0..=2000 {
                let d = c
                    .value(f + (l - f) * k as f64 / 2000.0)
                    .unwrap()
                    .distance(q);
                if d < bd {
                    (bd, best) = (d, i);
                }
            }
        }
    }
    assert!(bd < 0.05, "no edge near {q:?}");
    occt_topo::topods::edge(m.find_key(best)).unwrap()
}

fn rounded(points: &[(f64, f64, f64)]) -> (f64, f64) {
    let s = hull();
    let mut mf = MakeFillet::new(s.clone());
    for &(x, y, z) in points {
        mf.add_radius(2.0, &edge_near(&s, &Pnt::new(x, y, z)));
    }
    mf.build();
    assert!(mf.is_done(), "fillet failed: {:?}", mf.last_error());
    let r = mf.shape().unwrap().clone();
    assert!(
        occt_check::Analyzer::new(&r, true)
            .unwrap()
            .is_valid_shape()
            .unwrap(),
        "invalid result"
    );
    let v = occt_gprop::brep_gprop::volume_properties_eps(&r, 1e-9, false, false)
        .unwrap()
        .0
        .mass();
    let a = occt_gprop::brep_gprop::surface_properties_eps(&r, 1e-9, false)
        .unwrap()
        .0
        .mass();
    (v, a)
}

const STEM: (f64, f64, f64) = (25.000000015, 0.0, 10.0);
const TRANSOM_L: (f64, f64, f64) = (-27.284753052, 8.982958109, 5.0);
const TRANSOM_R: (f64, f64, f64) = (-27.284753052, -8.982958109, 5.0);

#[test]
fn stem_round_matches_occt() {
    let (v, a) = rounded(&[STEM]);
    assert!((v - 38_923.849_640).abs() < 1.0e-6 * v, "volume {v}");
    assert!((a - 6_641.683_393).abs() < 1.0e-6 * a, "area {a}");
}

#[test]
fn stem_and_transom_rounds_match_occt() {
    let (v, a) = rounded(&[TRANSOM_L, TRANSOM_R, STEM]);
    assert!((v - 38_884.279_622).abs() < 1.0e-6 * v, "volume {v}");
    assert!((a - 6_599.305_530).abs() < 1.0e-6 * a, "area {a}");
}

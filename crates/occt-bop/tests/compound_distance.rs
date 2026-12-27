//! The distance to what a boolean made: a boolean hands over a compound, and what lies inside one of
//! its solids is at distance 0, just as it is inside a bare solid.

use occt_bop::Fuse;
use occt_extrema2::brep_extrema::DistShapeShape;
use occt_extrema2::gen_ext_ps::{ExtAlgo, ExtFlag};
use occt_gp::Pnt;
use occt_prim::api::MakeBox;
use occt_topo::{Shape, ShapeEnum};

fn block(x: f64, y: f64, z: f64, size: f64) -> Shape {
    MakeBox::from_pnt(&Pnt::new(x, y, z), size, size, size).solid().unwrap().into()
}

fn distance(a: &Shape, b: &Shape) -> f64 {
    let d = DistShapeShape::new(a, b, ExtFlag::Min, ExtAlgo::Grad, 1).unwrap();
    assert!(d.is_done());
    d.value().unwrap()
}

#[test]
fn a_solid_inside_a_fused_compound_is_at_distance_zero() {
    let fuse = Fuse::new(block(0.0, 0.0, 0.0, 10.0), block(6.0, 6.0, 6.0, 10.0));
    let union = fuse.shape().clone();
    assert_eq!(union.shape_type(), ShapeEnum::Compound);
    for (x, want) in [(3.0, 0.0), (12.0, 0.0), (18.0, 2.0)] {
        // In the first block, in the second one, and past both.
        let probe = block(x, if x < 6.0 { 3.0 } else { 12.0 }, if x < 6.0 { 3.0 } else { 12.0 }, 1.0);
        assert!((distance(&union, &probe) - want).abs() < 1e-9, "x = {x}");
        assert!((distance(&probe, &union) - want).abs() < 1e-9, "x = {x}, other way round");
    }
}

//! A box grown with Arc joins: 6 planes, 12 quarter cylinders, 8 sphere triangles (OCCT's 26 faces, 48 edges and
//! 24 vertices), BRepCheck-valid, with the closed-form volume and area of the Minkowski sum. The corner spheres
//! must keep their poles and seams out of the patches, or the patches' wires do not close in UV.

use std::f64::consts::PI;

use occt_check::Analyzer;
use occt_gp::Pnt;
use occt_gprop::brep_gprop;
use occt_offset::api::MakeOffsetShape;
use occt_offset::{JoinType, OffsetMode};
use occt_prim::api::MakeBox;
use occt_topo::{top_exp, IndexedMapOfShape, Shape, ShapeEnum};

fn count(s: &Shape, t: ShapeEnum) -> usize {
    let mut m = IndexedMapOfShape::new();
    top_exp::map_shapes(s, t, &mut m);
    m.extent()
}

#[test]
fn box_grown_with_arcs_is_valid_and_exact() {
    for &((a, b, c), r) in &[
        ((12.0, 8.0, 7.5), 3.0),
        ((1.0, 20.0, 0.5), 0.25),
        ((5.0, 5.0, 5.0), 10.0),
    ] {
        let block: Shape = MakeBox::from_corners(
            &Pnt::new(-a / 2.0, -b / 2.0, -c / 2.0),
            &Pnt::new(a / 2.0, b / 2.0, c / 2.0),
        )
        .solid()
        .unwrap()
        .into();
        let mut maker = MakeOffsetShape::new();
        maker.perform_by_join(
            &block,
            r,
            1e-7,
            OffsetMode::Skin,
            true,
            false,
            JoinType::Arc,
            false,
        );
        assert!(maker.is_done());
        let grown = maker.shape().clone();
        assert_eq!(
            (
                count(&grown, ShapeEnum::Face),
                count(&grown, ShapeEnum::Edge),
                count(&grown, ShapeEnum::Vertex)
            ),
            (26, 48, 24)
        );
        assert!(
            Analyzer::new(&grown, true)
                .unwrap()
                .is_valid_shape()
                .unwrap(),
            "box {a}x{b}x{c} grown by {r}"
        );
        let ev = a * b * c
            + 2.0 * r * (a * b + b * c + a * c)
            + PI * r * r * (a + b + c)
            + 4.0 / 3.0 * PI * r * r * r;
        let ea = 2.0 * (a * b + b * c + a * c) + 2.0 * PI * r * (a + b + c) + 4.0 * PI * r * r;
        let v = brep_gprop::volume_properties_eps(&grown, 1e-12, false, false)
            .unwrap()
            .0
            .mass();
        let s = brep_gprop::surface_properties_eps(&grown, 1e-12, false)
            .unwrap()
            .0
            .mass();
        assert!((v - ev).abs() < 1e-9 * ev, "volume {v} against {ev}");
        assert!((s - ea).abs() < 1e-9 * ea, "area {s} against {ea}");
    }
}

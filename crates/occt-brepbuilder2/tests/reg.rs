//! BRepLib::EncodeRegularity (shape and list forms), ContinuityOfFaces and OrientClosedSolid against
//! goldens/brepb2_reg.json (oracle/brepb2_reg.cpp): results written with BRepTools::Write must be byte-identical,
//! continuities and booleans equal.
mod common;
use common::*;
use occt_brepbuilder2::brep_lib as bl;
use occt_brepbuilder2::Result;
use occt_topo::{top_exp, Edge, Explorer, Face, IndexedDataMapOfShapeListOfShape, IndexedMapOfShape, Shape, ShapeEnum, Solid};

fn run(text: &str, name: &str, a: &[f64]) -> Result<(i32, String)> {
    let x = occt_shapediff::read_text(text).expect("input");
    Ok(match name {
        "er" => {
            bl::encode_regularity(&x, a[0])?;
            (0, written(Some(&x)))
        }
        "erl" => {
            let mut es = IndexedMapOfShape::new();
            top_exp::map_shapes(&x, ShapeEnum::Edge, &mut es);
            let k = a[1] as usize;
            let le: Vec<Shape> = (1..=es.extent()).step_by(k).map(|i| es.find_key(i).clone()).collect();
            bl::encode_regularity_list(&x, &le, a[0])?;
            (0, written(Some(&x)))
        }
        "cof" => {
            let mut m = IndexedDataMapOfShapeListOfShape::new();
            top_exp::map_shapes_and_ancestors(&x, ShapeEnum::Edge, ShapeEnum::Face, &mut m);
            let i = a[0] as usize;
            let e = Edge::from_shape_unchecked(m.find_key(i).clone());
            let l = m.find_from_index(i);
            let f1 = Face::from_shape_unchecked(l.first().expect("face").clone());
            let f2 = Face::from_shape_unchecked(l.last().expect("face").clone());
            match bl::continuity_of_faces(&e, &f1, &f2, a[1]) {
                Ok(c) => (c.as_i32(), String::new()),
                Err(err) if is_gap(&err) => return Err(err),
                Err(_) => (-1, String::new()),
            }
        }
        "ocs" => {
            let ex = Explorer::find(&x, ShapeEnum::Solid);
            let mut so = Solid::from_shape_unchecked(ex.current().clone());
            let ok = bl::orient_closed_solid(&mut so)?;
            (ok as i32, written(Some(so.as_shape())))
        }
        o => panic!("op {o}"),
    })
}

#[test]
fn reg() {
    let mut t = Tally::default();
    for (ci, case) in golden("brepb2_reg").iter().enumerate() {
        let text = case["in"].as_str().unwrap();
        for op in case["ops"].as_array().unwrap() {
            let a = fs(&op["a"]);
            let name = op["o"].as_str().unwrap();
            t.check(ci, op, run(text, name, &a));
        }
    }
    t.finish("brepb2_reg");
}

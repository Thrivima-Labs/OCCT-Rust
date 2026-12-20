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

//! BRepBndLib::Add / AddClose on shapes read from the oracle's .brep text, against goldens/bnd_brep.json
//! (oracle/bnd_brep.cpp).
mod common;
use common::*;
use occt_bnd::brep_bnd_lib as bb;

#[test]
fn bnd_brep() {
    let cases = golden("bnd_brep");
    let mut t = Table::default();
    for (i, c) in cases.iter().enumerate() {
        let op = c["op"].as_str().unwrap();
        let text = c["brep"].as_str().unwrap();
        let shape = occt_topo::brep_tools::read(text).unwrap_or_else(|e| panic!("case {i}: read: {e:?}")).shape;
        let a = fs(&c["a"]);
        let mut rd = Rd::new(&a);
        let mut b = rd.box3();
        let r = match op {
            "add" => bb::add(&shape, &mut b, true),
            "addclose" => bb::add_close(&shape, &mut b),
            o => panic!("{o}"),
        };
        match (c.get("e"), r) {
            (Some(_), Err(_)) => t.errors += 1,
            (Some(_), Ok(())) => panic!("{op} case {i}: OCCT threw, Rust returned"),
            (None, Err(e)) => panic!("{op} case {i}: Rust failed ({e:?}), OCCT returned {:?}", c["r"]),
            (None, Ok(())) => {
                let mut v = Vec::new();
                raw3(&mut v, &b);
                t.check(op, i, &v, &fs(&c["r"]));
            }
        }
    }
    t.finish("bnd_brep", 0);
}

//! TopLoc_Location against goldens/topo_loc.json (oracle/topo_loc.cpp): item lists must be equal (same datums,
//! same powers, same order) and transformations bit-identical.
mod common;
use common::*;
use occt_testkit::{golden, Agreement};
use occt_topo::{Datum3D, Location};

#[test]
fn location_algebra() {
    let cases = golden("topo_loc");
    let mut ids = Ids::default();
    let datums: Vec<_> = cases[0]["datums"].as_array().unwrap().iter().map(|s| Datum3D::new(datum_trsf(s))).collect();
    for d in &datums {
        ids.add_datum(d);
    }
    let mut pool = vec![Location::default()];
    pool.extend(datums.iter().map(Location::from_datum));
    let mut ag = Agreement::default();
    let (mut n, mut eqs) = (0, 0);
    for (k, c) in cases[1..].iter().enumerate() {
        let a = &pool[c["a"].as_u64().unwrap() as usize];
        let b = &pool[c["b"].as_u64().unwrap() as usize];
        let p = c["p"].as_i64().unwrap() as i32;
        let x = match c["op"].as_str().unwrap() {
            "mul" => a.multiplied(b),
            "div" => a.divided(b),
            "prediv" => a.predivided(b),
            "pow" => a.powered(p),
            "inv" => a.inverted(),
            o => panic!("{o}"),
        };
        assert_eq!(ids.loc(&x), c["items"], "case {k}: items");
        assert_eq!(x.is_identity() as u64, c["identity"].as_u64().unwrap(), "case {k}");
        check_trsf(&mut ag, &format!("case {k} trsf"), x.transformation(), &c["trsf"]);
        let other = &pool[c["c"].as_u64().unwrap() as usize];
        assert_eq!(x.is_equal(other) as u64, c["eq"].as_u64().unwrap(), "case {k}: IsEqual");
        assert_eq!((x != *other) as u64, c["neq"].as_u64().unwrap(), "case {k}: IsDifferent");
        if x == *other {
            assert_eq!(x.hash_code(), other.hash_code());
            eqs += 1;
        }
        // Rebuilding from the item list gives an equal location (same datums and powers) and the same matrix.
        let y = loc_from_items(&c["items"], &datums);
        assert!(y == x, "case {k}: rebuilt");
        n += 1;
        if c["keep"].as_u64().unwrap() == 1 {
            pool.push(x);
        }
    }
    eprintln!("topo_loc: {n} operations, {eqs} equal pairs");
    ag.assert_within("topo_loc transformations", 0);
}

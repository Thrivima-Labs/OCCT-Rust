//! TopoDS_Builder / TopoDS_Shape / TopoDS_Iterator / TopExp_Explorer on random scripts, against
//! goldens/topo_build.json (oracle/topo_build.cpp). Topology is discrete: every id, orientation, location item
//! list, flag word and result code must be equal.
mod common;
use common::*;
use occt_testkit::golden;
use occt_topo::brep::{TEdge, TFace, TVertex};
use occt_topo::topods::Iterator as TIterator;
use occt_topo::*;
use serde_json::{json, Value};

fn make(b: &Builder, k: usize, n: usize) -> Shape {
    match k {
        0 => b.make_compound().into(),
        1 => b.make_compsolid().into(),
        2 => b.make_solid().into(),
        3 => b.make_shell().into(),
        4 => b.make_face_empty().into(),
        5 => b.make_wire().into(),
        6 => b.make_edge_empty().into(),
        _ => b.make_vertex(&occt_gp::Pnt::new(n as f64, 0., 0.), 1e-7).into(),
    }
}

fn set_flag(s: &Shape, f: usize, b: bool) {
    match f {
        0 => s.set_free(b),
        1 => s.set_modified(b),
        2 => s.set_checked(b),
        3 => s.set_orientable(b),
        4 => s.set_closed(b),
        5 => s.set_infinite(b),
        6 => s.set_convex(b),
        _ => s.set_locked(b),
    }
}

#[test]
fn builder_scripts() {
    let _ = (TVertex::default(), TEdge::default(), TFace::default());
    let cases = golden("topo_build");
    let mut ids = Ids::default();
    let datums: Vec<_> = cases[0]["datums"].as_array().unwrap().iter().map(|s| Datum3D::new(datum_trsf(s))).collect();
    for d in &datums {
        ids.add_datum(d);
    }
    let l = |i: usize| Location::from_datum(&datums[i]);
    let locs = vec![
        Location::default(),
        l(0),
        l(1),
        l(2),
        l(3),
        l(0).multiplied(&l(1)),
        l(1).inverted(),
        l(0).powered(2),
        l(2).multiplied(&l(0)).multiplied(&l(1)),
    ];
    let b = Builder;
    let (mut nops, mut nex, mut nit, mut nrel) = (0, 0, 0, 0);
    // Ids are keyed by address: keep every script's shapes alive so no address is reused by a later script.
    let mut keep_alive: Vec<Vec<Shape>> = Vec::new();
    for c in &cases[1..] {
        let script = c["script"].as_u64().unwrap();
        let mut pool: Vec<Shape> = Vec::new();
        for (k, op) in c["ops"].as_array().unwrap().iter().enumerate() {
            let at = || format!("script {script} op {k}: {op}");
            match op[0].as_str().unwrap() {
                "new" => {
                    let s = make(&b, u(&op[1]), pool.len());
                    assert_eq!(ids.shape(&s), op[2], "{}", at());
                    pool.push(s);
                }
                "add" => {
                    let (s, cc) = (u(&op[1]), u(&op[2]));
                    let code = match b.add(&pool[s], &pool[cc]) {
                        Ok(()) => 0,
                        Err(Error::FrozenShape(_)) => 1,
                        Err(Error::UnCompatibleShapes(_)) => 2,
                        Err(e) => panic!("{e}"),
                    };
                    let got = json!([code, flags(&pool[s]), flags(&pool[cc]), pool[s].nb_children()]);
                    assert_eq!(got, json!([op[3], op[4], op[5], op[6]]), "{}", at());
                }
                "remove" => {
                    let s = u(&op[1]);
                    let mut it = TIterator::of(&pool[s]);
                    for _ in 0..u(&op[2]) {
                        it.next();
                    }
                    let mut comp = it.value().clone();
                    if op[3].as_u64().unwrap() == 1 {
                        comp.reverse();
                    }
                    let code = match b.remove(&pool[s], &comp) {
                        Ok(()) => 0,
                        Err(Error::FrozenShape(_)) => 1,
                        Err(e) => panic!("{e}"),
                    };
                    assert_eq!(json!([code, flags(&pool[s]), pool[s].nb_children()]), json!([op[4], op[5], op[6]]), "{}", at());
                }
                "orient" => {
                    let (s, w) = (u(&op[1]), u(&op[2]));
                    let o = Orientation::from_i32(op[3].as_i64().unwrap() as i32).unwrap();
                    let x = match w {
                        0 => pool[s].reversed(),
                        1 => pool[s].complemented(),
                        2 => pool[s].composed(o),
                        _ => pool[s].oriented(o),
                    };
                    assert_eq!(ids.shape(&x), op[4], "{}", at());
                    pool.push(x);
                }
                "loc" => {
                    let (s, li, w) = (u(&op[1]), u(&op[2]), u(&op[3]));
                    let r: Result<Shape> = match w {
                        0 => Ok(pool[s].moved(&locs[li])),
                        1 => Ok(pool[s].located(locs[li].clone())),
                        2 => {
                            let mut x = pool[s].clone();
                            x.move_checked(&locs[li]).map(|_| x)
                        }
                        _ => {
                            let mut x = pool[s].clone();
                            x.set_location_checked(locs[li].clone()).map(|_| x)
                        }
                    };
                    match r {
                        Ok(x) => {
                            assert_eq!(op[4], 0, "{}", at());
                            assert_eq!(ids.shape(&x), op[5], "{}", at());
                            pool.push(x);
                        }
                        Err(Error::Domain(_)) => assert_eq!(op[4], 1, "{}", at()),
                        Err(e) => panic!("{e}"),
                    }
                }
                "emptycopied" => {
                    let x = pool[u(&op[1])].empty_copied();
                    assert_eq!(json!([ids.shape(&x), flags(&x)]), json!([op[2], op[3]]), "{}", at());
                    pool.push(x);
                }
                "flag" => {
                    let s = u(&op[1]);
                    set_flag(&pool[s], u(&op[2]), op[3].as_u64().unwrap() == 1);
                    assert_eq!(flags(&pool[s]), op[4].as_u64().unwrap(), "{}", at());
                }
                o => panic!("unknown op {o}"),
            }
            nops += 1;
        }
        let desc = c["pool"].as_array().unwrap();
        assert_eq!(desc.len(), pool.len());
        for (i, (s, d)) in pool.iter().zip(desc).enumerate() {
            let at = format!("script {script} shape {i}");
            assert_eq!(ids.shape(s), d["s"], "{at}");
            assert_eq!(flags(s), d["flags"].as_u64().unwrap(), "{at}");
            assert_eq!(s.nb_children(), u(&d["n"]), "{at}");
            for m in 0..4 {
                let mut got = Vec::new();
                let mut it = TIterator::new(s, m & 1 != 0, m & 2 != 0);
                while it.more() {
                    got.push(ids.shape(it.value()));
                    it.next();
                }
                nit += got.len();
                assert_eq!(Value::Array(got), d["it"][m], "{at} iterator {m}");
            }
            for t in 0..9 {
                let e = d["ex"][t].as_array().unwrap();
                let avoid = ShapeEnum::from_i32(e[0].as_i64().unwrap() as i32).unwrap();
                let mut ex = Explorer::new(s, ShapeEnum::from_i32(t as i32).unwrap(), avoid);
                let mut got = Vec::new();
                while ex.more() {
                    got.push(ids.shape(ex.current()));
                    ex.next();
                }
                nex += got.len();
                assert_eq!(&got[..], &e[1..], "{at} explorer {t} avoid {avoid:?}");
            }
        }
        for r in c["rel"].as_array().unwrap() {
            let (a, bb) = (&pool[u(&r[0])], &pool[u(&r[1])]);
            assert_eq!(json!([a.is_partner(bb), a.is_same(bb), a.is_equal(bb)]), json!([r[2] == 1, r[3] == 1, r[4] == 1]));
            nrel += 1;
        }
        keep_alive.push(pool);
    }
    eprintln!("topo_build: {nops} operations, {nit} iterator values, {nex} explorer values, {nrel} relations: all equal");
}

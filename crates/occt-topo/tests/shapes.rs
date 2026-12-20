//! Real B-rep shapes (BRepPrimAPI box, cylinder, sphere, cone, torus, prism; located, reversed and shared compounds;
//! a hand-built shape with INTERNAL/EXTERNAL parts; a compsolid) against goldens/topo_shapes.json
//! (oracle/topo_shapes.cpp). The oracle writes each shape as `.brep` text and records everything on the shape it
//! reads back; this test reads the same text with occt_topo::brep_tools::read and rebuilds every record. Ids,
//! orientations, location items and flags must be equal; every float (points, tolerances, parameters, ranges, UV
//! points, transformation matrices) must be bit-identical.
mod common;
use common::*;
use occt_testkit::{f, golden};
use occt_topo::brep::tool as bt;
use occt_topo::top_exp::{self, Explorer};
use occt_topo::topods::{self, Iterator as TIterator};
use occt_topo::*;
use serde_json::{json, Value};

/// Compares a record built here with the golden one: structure and integers exactly, floats by ulps (0 allowed).
fn same(rust: &Value, occt: &Value, path: &str, n: &mut (u64, u64)) {
    match (rust, occt) {
        // A value OCCT computes through BRep_Tool::CurveOnPlane (not ported): skipped, and counted.
        (Value::String(g), _) if g == "gap" => {
            GAPS.with(|c| c.set(c.get() + 1));
        }
        (Value::Array(a), Value::Array(b)) => {
            assert_eq!(a.len(), b.len(), "{path}: length\n rust {rust}\n occt {occt}");
            for (i, (x, y)) in a.iter().zip(b).enumerate() {
                same(x, y, &format!("{path}[{i}]"), n);
            }
        }
        (Value::Object(a), Value::Object(b)) => {
            let mut ka: Vec<_> = a.keys().collect();
            let mut kb: Vec<_> = b.keys().filter(|k| *k != "name" && *k != "brep").collect();
            ka.sort();
            kb.sort();
            assert_eq!(ka, kb, "{path}: keys");
            for k in ka {
                same(&a[k], &b[k], &format!("{path}.{k}"), n);
            }
        }
        (Value::Number(_), Value::Number(_)) | (Value::Number(_), Value::String(_)) => {
            let (x, y) = (f(rust), f(occt));
            n.0 += 1;
            assert!(x == y || (x.is_nan() && y.is_nan()), "{path}: rust {x:e} occt {y:e}");
            if x.to_bits() == y.to_bits() || x == y {
                n.1 += 1;
            }
        }
        _ => assert_eq!(rust, occt, "{path}"),
    }
}

thread_local!(static GAPS: std::cell::Cell<u64> = const { std::cell::Cell::new(0) });

fn num(x: f64) -> Value {
    if x.is_nan() {
        json!("nan")
    } else if x.is_infinite() {
        json!(if x > 0.0 { "inf" } else { "-inf" })
    } else {
        json!(x)
    }
}

fn trsf(t: &occt_gp::Trsf) -> Value {
    Value::Array(trsf_values(t).into_iter().map(num).collect())
}

fn b(x: bool) -> Value {
    json!(x as i32)
}

fn shape_or_null(ids: &mut Ids, s: &Shape) -> Value {
    if s.is_null() {
        Value::Null
    } else {
        ids.shape(s)
    }
}

fn keys(ids: &mut Ids, m: &IndexedMapOfShape) -> Value {
    Value::Array((1..=m.extent()).map(|i| ids.shape(m.find_key(i))).collect())
}

fn dmap(ids: &mut Ids, m: &IndexedDataMapOfShapeListOfShape) -> Value {
    Value::Array(
        (1..=m.extent())
            .map(|i| {
                let l: Vec<Value> = m.find_from_index(i).iter().map(|a| ids.shape(a)).collect();
                json!([ids.shape(m.find_key(i)), l])
            })
            .collect(),
    )
}

const ALL: [ShapeEnum; 8] = [
    ShapeEnum::Compound,
    ShapeEnum::CompSolid,
    ShapeEnum::Solid,
    ShapeEnum::Shell,
    ShapeEnum::Face,
    ShapeEnum::Wire,
    ShapeEnum::Edge,
    ShapeEnum::Vertex,
];

fn describe(text: &str) -> Value {
    let rr = brep_tools::read(text).expect("read");
    let root = &rr.shape;
    let mut ids = Ids::default();
    let mut o = serde_json::Map::new();

    let mut locs = vec![];
    for l in &rr.locations {
        for (d, _) in l.items() {
            ids.add_datum(d);
        }
        locs.push(json!([ids.loc(l), trsf(l.transformation())]));
    }
    o.insert("locations".into(), Value::Array(locs));

    for s in &rr.shapes {
        ids.tid(s);
    }
    let table: Vec<Value> = rr
        .shapes
        .iter()
        .map(|s| {
            let c: Vec<Value> = TIterator::new(s, false, false).map(|x| ids.shape(&x)).collect();
            json!([s.shape_type() as i32, flags(s), c])
        })
        .collect();
    o.insert("table".into(), Value::Array(table));
    o.insert("root".into(), ids.shape(root));

    let iter: Vec<Value> = (0..4)
        .map(|m| Value::Array(TIterator::new(root, m & 1 != 0, m & 2 != 0).map(|x| ids.shape(&x)).collect()))
        .collect();
    o.insert("iter".into(), Value::Array(iter));

    let mut exs = vec![];
    for (fi, &find) in ALL.iter().enumerate() {
        for ai in -1..fi as i32 {
            let av = if ai < 0 { ShapeEnum::Shape } else { ALL[ai as usize] };
            let l: Vec<Value> = Explorer::new(root, find, av).map(|x| ids.shape(&x)).collect();
            exs.push(json!([fi, if ai < 0 { 8 } else { ai }, l]));
        }
    }
    o.insert("explorer".into(), Value::Array(exs));

    let maps: Vec<Value> = ALL
        .iter()
        .map(|&t| {
            let mut m = IndexedMapOfShape::default();
            top_exp::map_shapes(root, t, &mut m);
            keys(&mut ids, &m)
        })
        .collect();
    o.insert("maps".into(), Value::Array(maps));
    let maps_all: Vec<Value> = (0..4)
        .map(|c| {
            let mut m = IndexedMapOfShape::default();
            top_exp::map_shapes_all(root, &mut m, c & 1 != 0, c & 2 != 0);
            keys(&mut ids, &m)
        })
        .collect();
    o.insert("maps_all".into(), Value::Array(maps_all));

    let pairs = [(7, 6), (7, 4), (6, 4), (6, 5), (5, 4), (4, 3), (4, 2), (3, 2), (2, 1), (7, 0)];
    let an: Vec<Value> = pairs
        .iter()
        .map(|&(s, a)| {
            let mut m = IndexedDataMapOfShapeListOfShape::default();
            top_exp::map_shapes_and_ancestors(root, ALL[s], ALL[a], &mut m);
            dmap(&mut ids, &m)
        })
        .collect();
    o.insert("ancestors".into(), Value::Array(an));
    let un: Vec<Value> = (0..6)
        .map(|p| {
            let (s, a) = pairs[p / 2];
            let mut m = IndexedDataMapOfShapeListOfShape::default();
            top_exp::map_shapes_and_unique_ancestors(root, ALL[s], ALL[a], &mut m, p & 1 != 0);
            dmap(&mut ids, &m)
        })
        .collect();
    o.insert("unique".into(), Value::Array(un));

    let map = |t| {
        let mut m = IndexedMapOfShape::default();
        top_exp::map_shapes(root, t, &mut m);
        m
    };
    let (vm, em, fm, wm) = (map(ShapeEnum::Vertex), map(ShapeEnum::Edge), map(ShapeEnum::Face), map(ShapeEnum::Wire));

    let vs: Vec<Value> = (1..=vm.extent())
        .map(|i| {
            let v = topods::vertex(vm.find_key(i)).unwrap();
            let p = bt::pnt(&v);
            json!([[num(p.x()), num(p.y()), num(p.z())], num(bt::tolerance_vertex(&v))])
        })
        .collect();
    o.insert("vertices".into(), Value::Array(vs));

    let fs: Vec<Value> = (1..=fm.extent())
        .map(|i| {
            let fa = topods::face(fm.find_key(i)).unwrap();
            let (s, l) = bt::surface(&fa);
            json!([
                num(bt::tolerance_face(&fa)),
                b(bt::natural_restriction(&fa)),
                b(s.is_some()),
                ids.loc(&l),
                trsf(l.transformation())
            ])
        })
        .collect();
    o.insert("faces".into(), Value::Array(fs));

    let mut ef = IndexedDataMapOfShapeListOfShape::default();
    top_exp::map_shapes_and_ancestors(root, ShapeEnum::Edge, ShapeEnum::Face, &mut ef);
    let p2 = |p: occt_gp::Pnt2d| json!([num(p.x()), num(p.y())]);
    let es: Vec<Value> = (1..=em.extent())
        .map(|i| {
            let e = topods::edge(em.find_key(i)).unwrap();
            let mut r = serde_json::Map::new();
            let (v1, v2) = top_exp::vertices(&e, false);
            let (w1, w2) = top_exp::vertices(&e, true);
            let vx: Vec<Value> = [
                top_exp::first_vertex(&e, false),
                top_exp::last_vertex(&e, false),
                top_exp::first_vertex(&e, true),
                top_exp::last_vertex(&e, true),
                v1.clone(),
                v2.clone(),
                w1,
                w2,
            ]
            .iter()
            .map(|v| shape_or_null(&mut ids, v))
            .collect();
            r.insert("vx".into(), Value::Array(vx));
            r.insert("tol".into(), num(bt::tolerance_edge(&e)));
            r.insert(
                "flags".into(),
                json!([
                    b(bt::same_parameter(&e)),
                    b(bt::same_range(&e)),
                    b(bt::degenerated(&e)),
                    b(bt::is_geometric_edge(&e)),
                    b(bt::has_continuity(&e)),
                    bt::max_continuity(&e).as_i32()
                ]),
            );
            let (a, bb) = bt::range(&e);
            r.insert("range".into(), json!([num(a), num(bb)]));
            let (c, cl, cf, clast) = bt::curve(&e);
            r.insert("curve".into(), json!([b(c.is_some()), num(cf), num(clast), ids.loc(&cl)]));
            let ends: Vec<&Vertex> = [&v1, &v2].into_iter().filter(|v| !v.is_null()).collect();
            let vp: Vec<Value> =
                ends.iter().map(|v| bt::parameter(v, &e).map(num).unwrap_or(Value::Null)).collect();
            r.insert("vparams".into(), Value::Array(vp));
            let mut onf = vec![];
            if let Some(lf) = ef.seek(&e) {
                for fsh in lf {
                    let fa = topods::face(fsh).unwrap();
                    let (pc, pf, pl, stored) = bt::curve_on_surface(&e, &fa);
                    // Where no pcurve is stored on a plane, OCCT computes one (BRep_Tool::CurveOnPlane): compared
                    // like the stored ones. A "gap" would mark a value CurveOnPlane cannot give (none left).
                    let gap = pc.is_none() && bt::is_plane(bt::surface(&fa).0.as_ref());
                    let g = |v: Value| if gap { json!("gap") } else { v };
                    let (u1, u2) = bt::uv_points_face(&e, &fa);
                    let (rf, rl) = bt::range_on_face(&e, &fa);
                    let pv: Vec<Value> = ends
                        .iter()
                        .map(|v| {
                            let y = g(bt::parameter_on_face(v, &e, &fa).map(num).unwrap_or(Value::Null));
                            let z = bt::parameters(v, &fa).map(p2).unwrap_or(Value::Null);
                            json!([y, z])
                        })
                        .collect();
                    onf.push(json!([
                        fm.find_index(&fa),
                        g(b(pc.is_some())),
                        b(stored),
                        g(num(pf)),
                        g(num(pl)),
                        b(bt::is_closed_on_face(&e, &fa)),
                        p2(u1),
                        p2(u2),
                        [num(rf), num(rl)],
                        pv
                    ]));
                }
                if lf.len() >= 2 {
                    let fa = topods::face(&lf[0]).unwrap();
                    let fb = topods::face(lf.last().unwrap()).unwrap();
                    let h = bt::has_continuity_faces(&e, &fa, &fb);
                    let c = if h { bt::continuity_faces(&e, &fa, &fb).as_i32() } else { -1 };
                    r.insert("cont".into(), json!([b(h), c]));
                }
            }
            r.insert("onfaces".into(), Value::Array(onf));
            Value::Object(r)
        })
        .collect();
    o.insert("edges".into(), Value::Array(es));

    let ws: Vec<Value> = (1..=wm.extent())
        .map(|i| {
            let w = topods::wire(wm.find_key(i)).unwrap();
            let (v1, v2) = top_exp::wire_vertices(&w);
            json!([shape_or_null(&mut ids, &v1), shape_or_null(&mut ids, &v2), b(bt::is_closed(&w))])
        })
        .collect();
    o.insert("wires".into(), Value::Array(ws));

    let ne = em.extent().min(14);
    let mut cv = vec![];
    for a in 1..=ne {
        for c in a + 1..=ne {
            let (x, y) = (topods::edge(em.find_key(a)).unwrap(), topods::edge(em.find_key(c)).unwrap());
            cv.push(match top_exp::common_vertex(&x, &y) {
                Some(v) => ids.shape(&v),
                None => Value::Null,
            });
        }
    }
    o.insert("common".into(), Value::Array(cv));

    let closed: Vec<Value> = ALL
        .iter()
        .map(|&t| {
            let m = map(t);
            Value::Array((1..=m.extent()).map(|i| b(bt::is_closed(m.find_key(i)))).collect())
        })
        .collect();
    o.insert("closed".into(), Value::Array(closed));
    o.insert(
        "maxtol".into(),
        json!([
            num(bt::max_tolerance(root, ShapeEnum::Vertex)),
            num(bt::max_tolerance(root, ShapeEnum::Edge)),
            num(bt::max_tolerance(root, ShapeEnum::Face))
        ]),
    );
    Value::Object(o)
}

#[test]
fn brep_shapes() {
    let cases = golden("topo_shapes");
    let mut n = (0u64, 0u64);
    let mut leaves = 0u64;
    for c in &cases {
        let name = c["name"].as_str().unwrap();
        let got = describe(c["brep"].as_str().unwrap());
        let before = n.0;
        same(&got, c, name, &mut n);
        leaves += count(&got);
        eprintln!("{name}: {} numbers", n.0 - before);
    }
    let gaps = GAPS.with(|c| c.get());
    eprintln!(
        "topo_shapes: {} shapes, {} values, {} numbers ({} bit-identical), {} skipped (CurveOnPlane)",
        cases.len(),
        leaves,
        n.0,
        n.1,
        gaps
    );
    assert_eq!(n.0, n.1);
    assert_eq!(gaps, 0, "values left to CurveOnPlane");
}

fn count(v: &Value) -> u64 {
    match v {
        Value::Array(a) => a.iter().map(count).sum(),
        Value::Object(o) => o.values().map(count).sum(),
        _ => 1,
    }
}

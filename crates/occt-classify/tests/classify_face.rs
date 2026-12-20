//! BRepClass_FaceClassifier against goldens/classify_face.json (oracle/classify_face.cpp): states, rejection, the
//! closest edge, its parameter and position for 2D and 3D points; for every third 2D point also the explorer's first
//! segment and BRepClass_Intersector's result for each edge against it.
use occt_classify::brep_class::{BRepClassEdge, FaceClassifier, FaceExplorer, Intersector};
use occt_classify::Error;
use occt_gp::{Pnt, Pnt2d};
use occt_int2d::{IntersectionPoint, Position, Situation, Transition, TypeTrans};
use occt_testkit::{f, fs, golden, Agreement};
use occt_topo::top_abs::{ShapeEnum, State};
use occt_topo::top_exp;
use occt_topo::top_tools::IndexedMapOfShape;
use occt_topo::topods::Face;
use serde_json::Value;

fn state_code(s: State) -> i64 {
    match s {
        State::In => 0,
        State::Out => 1,
        State::On => 2,
        State::Unknown => 3,
    }
}
fn pos_code(p: Position) -> f64 {
    match p {
        Position::Head => 0.0,
        Position::Middle => 1.0,
        Position::End => 2.0,
    }
}
fn put_trans(v: &mut Vec<f64>, t: &Transition) {
    let ty = t.transition_type();
    v.push(match ty {
        TypeTrans::In => 0.0,
        TypeTrans::Out => 1.0,
        TypeTrans::Touch => 2.0,
        TypeTrans::Undecided => 3.0,
    });
    v.push(pos_code(t.position_on_curve()));
    v.push(if ty == TypeTrans::Touch {
        match t.situation().unwrap() {
            Situation::Inside => 0.0,
            Situation::Outside => 1.0,
            Situation::Unknown => 2.0,
        }
    } else {
        -1.0
    });
}
fn put_ip(v: &mut Vec<f64>, p: &IntersectionPoint) {
    v.push(p.param_on_first());
    v.push(p.param_on_second());
    v.push(p.value().x());
    v.push(p.value().y());
    put_trans(v, p.transition_of_first());
    put_trans(v, p.transition_of_second());
}

#[derive(Default)]
struct Stats {
    agree: Agreement,
    points: usize,
    states: usize,
    state_mismatch: usize,
    errors_agreed: usize,
    traces: usize,
    first_bad: Vec<String>,
}

impl Stats {
    fn bad(&mut self, s: String) {
        if self.first_bad.len() < 20 {
            self.first_bad.push(s);
        }
    }
}

fn trace(face: &Face, p0: Pnt2d, tol: f64, bnd: bool, gap: f64) -> Result<(Vec<f64>, Vec<Vec<f64>>), Error> {
    let mut fex = FaceExplorer::new(face);
    fex.set_max_tolerance(gap);
    fex.set_use_bnd_box(bnd);
    let mut p = p0;
    while !fex.check_point(&mut p)? {}
    let (ok, l, par) = fex.segment(&p)?;
    let seg = vec![p.x(), p.y(), l.location().x(), l.location().y(), l.direction().x(), l.direction().y(), par, if ok { 1.0 } else { 0.0 }];
    let mut ix = Vec::new();
    fex.init_wires();
    while fex.more_wires() {
        fex.init_edges();
        while fex.more_edges() {
            let mut e = BRepClassEdge::default();
            fex.current_edge(&mut e);
            let mut v = Vec::new();
            let mut it = Intersector::default();
            match it.perform(&l, par, tol, &e) {
                Ok(()) => {
                    v.push(if it.is_done() { 1.0 } else { 0.0 });
                    if it.is_done() {
                        v.push(it.points().len() as f64);
                        v.push(it.segments().len() as f64);
                        for q in it.points() {
                            put_ip(&mut v, q);
                        }
                        for s in it.segments() {
                            v.push(if s.has_first_point() { 1.0 } else { 0.0 });
                            if s.has_first_point() {
                                put_ip(&mut v, s.first_point().unwrap());
                            }
                            v.push(if s.has_last_point() { 1.0 } else { 0.0 });
                            if s.has_last_point() {
                                put_ip(&mut v, s.last_point().unwrap());
                            }
                        }
                    }
                }
                Err(_) => v.push(-1.0),
            }
            ix.push(v);
            fex.next_edge();
        }
        fex.next_wire();
    }
    Ok((seg, ix))
}

#[test]
fn classify_face() {
    let mut st = Stats::default();
    let only: Option<usize> = std::env::var("CF_CASE").ok().map(|s| s.parse().unwrap());
    for (ci, c) in golden("classify_face").iter().enumerate() {
        if only.is_some_and(|o| o != ci) {
            continue;
        }
        let name = c["name"].as_str().unwrap();
        let shape = occt_topo::brep_tools::read(c["brep"].as_str().unwrap()).unwrap_or_else(|e| panic!("{name}: read: {e:?}")).shape;
        let face = Face::from_shape_unchecked(shape);
        let mut edges = IndexedMapOfShape::new();
        top_exp::map_shapes(&face, ShapeEnum::Edge, &mut edges);
        for (pi, p) in c["pts"].as_array().unwrap().iter().enumerate() {
            st.points += 1;
            let id = format!("case {ci} {name} pt {pi}");
            let tol = f(&p["t"]);
            let bnd = p["b"].as_i64().unwrap() != 0;
            let gap = f(&p["g"]);
            let mut fc = FaceClassifier::new();
            let r = if let Some(q) = p.get("q") {
                let q = fs(q);
                fc.perform_3d(&face, &Pnt::new(q[0], q[1], q[2]), tol, bnd, gap)
            } else {
                let q = fs(&p["p"]);
                fc.perform(&face, &Pnt2d::new(q[0], q[1]), tol, bnd, gap)
            };
            match (p.get("err").is_some(), r) {
                (true, Err(_)) => st.errors_agreed += 1,
                (true, Ok(())) => st.bad(format!("{id}: OCCT threw, Rust returned {:?}", fc.state())),
                (false, Err(e)) => {
                    st.state_mismatch += 1;
                    st.bad(format!("{id}: Rust error {e}"));
                }
                (false, Ok(())) => {
                    st.states += 1;
                    let s = state_code(fc.state());
                    let rej = fc.rejected() as i64;
                    if s != p["s"].as_i64().unwrap() || rej != p["r"].as_i64().unwrap() {
                        st.state_mismatch += 1;
                        st.bad(format!("{id}: state {s} rej {rej}, OCCT {} {}", p["s"], p["r"]));
                    } else if !fc.rejected() {
                        let e = &fc.edge().edge;
                        let ei = if e.is_null() { 0 } else { edges.find_index(e) as i64 };
                        let eo = if e.is_null() { -1 } else { e.orientation() as i64 };
                        if ei != p["e"].as_i64().unwrap() || eo != p["eo"].as_i64().unwrap() {
                            st.state_mismatch += 1;
                            st.bad(format!("{id}: edge {ei}/{eo}, OCCT {}/{}", p["e"], p["eo"]));
                        }
                        st.agree.check(|| format!("{id} ep"), fc.edge_parameter(), f(&p["ep"]));
                        if ei != 0 {
                            let pos = pos_code(fc.position().unwrap()) as i64;
                            if pos != p["pos"].as_i64().unwrap() {
                                st.state_mismatch += 1;
                                st.bad(format!("{id}: pos {pos}, OCCT {}", p["pos"]));
                            }
                        }
                    }
                }
            }
            if let Some(seg) = p.get("seg") {
                st.traces += 1;
                let q = fs(&p["p"]);
                match trace(&face, Pnt2d::new(q[0], q[1]), tol, bnd, gap) {
                    Err(e) => st.bad(format!("{id}: trace error {e}")),
                    Ok((rs, rix)) => {
                        st.agree.check_all(&format!("{id} seg"), &rs, &fs(seg));
                        let oix = p["ix"].as_array().unwrap();
                        if oix.len() != rix.len() {
                            st.bad(format!("{id}: {} edges traced, OCCT {}", rix.len(), oix.len()));
                            continue;
                        }
                        for (k, (r, o)) in rix.iter().zip(oix).enumerate() {
                            let o = fs(o);
                            if r.len() != o.len() || (r.len() >= 3 && o.len() >= 3 && (r[0] != o[0] || r[1] != o[1] || r[2] != o[2])) {
                                st.state_mismatch += 1;
                                st.bad(format!("{id}: edge {k} intersection {:?}, OCCT {:?}", r, o));
                                continue;
                            }
                            st.agree.check_all(&format!("{id} ix {k}"), r, &o);
                        }
                    }
                }
            }
        }
    }
    eprintln!(
        "classify_face: {} points, {} states compared, {} mismatches, {} OCCT errors agreed, {} traces",
        st.points, st.states, st.state_mismatch, st.errors_agreed, st.traces
    );
    for b in &st.first_bad {
        eprintln!("  {b}");
    }
    st.agree.assert_within("classify_face", 0);
    assert!(st.first_bad.is_empty(), "{} disagreements", st.first_bad.len());
}

#[allow(dead_code)]
fn _v(_: &Value) {}

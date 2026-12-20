//! BRepTopAdaptor_FClass2d and CSLib_Class2d against goldens/classify_fclass2d.json (oracle/classify_fclass2d.cpp).
use occt_classify::fclass2d::FClass2d;
use occt_gp::Pnt2d;
use occt_testkit::{f, fs, golden, Agreement};
use occt_topo::top_abs::State;
use occt_topo::topods::Face;

fn code(r: occt_classify::Result<State>) -> f64 {
    match r {
        Ok(State::In) => 0.0,
        Ok(State::Out) => 1.0,
        Ok(State::On) => 2.0,
        Ok(State::Unknown) => 3.0,
        Err(_) => -1.0,
    }
}

#[test]
fn classify_fclass2d() {
    let mut agree = Agreement::default();
    let (mut faces, mut points, mut states, mut mism, mut not_impl) = (0, 0, 0, 0, 0);
    let mut bad = Vec::new();
    for (ci, c) in golden("classify_fclass2d").iter().enumerate() {
        let name = c["name"].as_str().unwrap();
        let face = Face::from_shape_unchecked(occt_topo::brep_tools::read(c["brep"].as_str().unwrap()).unwrap().shape);
        let toluv = f(&c["toluv"]);
        let fc = match FClass2d::new(&face, toluv) {
            Ok(fc) => fc,
            Err(occt_classify::Error::NotImplemented(m)) => {
                not_impl += 1;
                eprintln!("case {ci} {name}: not ported: {m}");
                continue;
            }
            Err(e) => {
                assert!(c.get("err").is_some(), "case {ci} {name}: Rust error {e}, OCCT built");
                continue;
            }
        };
        assert!(c.get("err").is_none(), "case {ci} {name}: OCCT threw, Rust built");
        faces += 1;
        let orien: Vec<f64> = fc.orientations().iter().map(|&o| o as f64).collect();
        if orien != fs(&c["orien"]) {
            mism += 1;
            bad.push(format!("case {ci} {name}: orien {orien:?}, OCCT {}", c["orien"]));
            continue;
        }
        let (a, b, cc, d) = fc.bounds();
        agree.check_all(&format!("case {ci} bounds"), &[a, b, cc, d], &fs(&c["bounds"]));
        states += 1;
        if code(fc.perform_infinite_point()) != f(&c["inf"]) {
            mism += 1;
            bad.push(format!("case {ci} {name}: infinite point"));
        }
        for (pi, p) in c["pts"].as_array().unwrap().iter().enumerate() {
            points += 1;
            let q = fs(&p["p"]);
            let pt = Pnt2d::new(q[0], q[1]);
            let tol = f(&p["t"]);
            let r = [
                code(fc.perform(&pt, true)),
                code(fc.perform(&pt, false)),
                code(fc.test_on_restriction(&pt, tol, true)),
                code(fc.test_on_restriction(&pt, tol, false)),
            ];
            let mut cl = Vec::new();
            for k in fc.classes() {
                cl.push(k.si_dans(&pt) as i32 as f64);
                cl.push(k.si_dans_on_mode(&pt, tol) as i32 as f64);
            }
            states += 4 + cl.len();
            if r.as_slice() != fs(&p["s"]).as_slice() || cl != fs(&p["c"]) {
                mism += 1;
                if bad.len() < 20 {
                    bad.push(format!("case {ci} {name} pt {pi}: {r:?} {cl:?}, OCCT {} {}", p["s"], p["c"]));
                }
            }
        }
    }
    eprintln!("classify_fclass2d: {faces} faces, {points} points, {states} states, {mism} mismatches, {not_impl} not ported");
    for b in &bad {
        eprintln!("  {b}");
    }
    agree.assert_within("classify_fclass2d", 0);
    assert_eq!(mism, 0);
}

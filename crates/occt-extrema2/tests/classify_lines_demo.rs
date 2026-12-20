//! Demo test: runs occt-extrema2's IntCurvesFace_Intersector (with the polyhedral path) on every face and line
//! query of goldens/classify_lines.json, including the free-form faces that occt-classify skips.
use occt_extrema2::int_cs::curves_face::CurvesFaceIntersector;
use occt_extrema2::int_cs::TransitionOnCurve;
use occt_gp::{Dir, Lin, Pnt};
use occt_testkit::{fs, golden, Agreement};
use occt_topo::top_abs::{ShapeEnum, State};
use occt_topo::top_exp;
use occt_topo::top_tools::IndexedMapOfShape;
use occt_topo::topods::Face;

fn lin(l: &[f64]) -> Lin {
    Lin::from_pnt_dir(Pnt::new(l[0], l[1], l[2]), Dir::from_xyz_unchecked(occt_gp::XYZ::new(l[3], l[4], l[5])))
}
fn tcode(t: TransitionOnCurve) -> i64 {
    match t {
        TransitionOnCurve::Tangent => 0,
        TransitionOnCurve::In => 1,
        TransitionOnCurve::Out => 2,
    }
}
fn scode(s: State) -> i64 {
    match s {
        State::In => 0,
        State::Out => 1,
        State::On => 2,
        State::Unknown => 3,
    }
}

#[test]
fn classify_lines_demo() {
    let mut agree = Agreement::default();
    let mut face_q = 0usize;
    let mut face_cmp = 0usize;
    let mut errors_agreed = 0usize;
    let mut mismatch = 0usize;
    let mut first_bad = Vec::new();
    for (ci, c) in golden("classify_lines").iter().enumerate() {
        let name = c["name"].as_str().unwrap();
        let shape = occt_topo::brep_tools::read(c["brep"].as_str().unwrap()).unwrap().shape;
        let mut faces = IndexedMapOfShape::new();
        top_exp::map_shapes(&shape, ShapeEnum::Face, &mut faces);
        for (fi, qs) in c["faces"].as_array().unwrap().iter().enumerate() {
            let face = Face::from_shape_unchecked(faces.find_key(fi + 1).clone());
            let qs = qs.as_array().unwrap();
            face_q += qs.len();
            let mut it = match CurvesFaceIntersector::new(&face, true) {
                Ok(it) => it,
                Err(e) => {
                    mismatch += qs.len();
                    if first_bad.len() < 10 {
                        first_bad.push(format!("case {ci} {name} face {}: build {e:?}", fi + 1));
                    }
                    continue;
                }
            };
            for (qi, q) in qs.iter().enumerate() {
                let id = format!("case {ci} {name} face {} line {qi}", fi + 1);
                let l = fs(&q["l"]);
                if let Err(e) = it.perform(&lin(&l), l[6], l[7]) {
                    if q.get("err").is_some() {
                        errors_agreed += 1;
                    } else {
                        mismatch += 1;
                        if first_bad.len() < 10 {
                            first_bad.push(format!("{id}: Rust error {e:?}"));
                        }
                    }
                    continue;
                }
                if q.get("err").is_some() {
                    mismatch += 1;
                    if first_bad.len() < 10 {
                        first_bad.push(format!("{id}: OCCT threw"));
                    }
                    continue;
                }
                face_cmp += 1;
                let mut v = Vec::new();
                let mut ts = Vec::new();
                for i in 1..=it.nb_pnt() {
                    let p = it.pnt(i);
                    v.extend([it.w_parameter(i), it.u_parameter(i), it.v_parameter(i), p.x(), p.y(), p.z()]);
                    ts.push(tcode(it.transition(i)));
                    ts.push(scode(it.state(i)));
                }
                let ots: Vec<i64> = q["ts"].as_array().unwrap().iter().map(|x| x.as_i64().unwrap()).collect();
                let od = q["d"].as_i64().unwrap();
                let opar = q["par"].as_i64().unwrap();
                let ov = fs(&q["v"]);
                if ots != ts || od != it.is_done() as i64 || opar != it.is_parallel() as i64 || ov.len() != v.len() {
                    mismatch += 1;
                    if first_bad.len() < 10 {
                        first_bad.push(format!(
                            "{id}: done {} par {} ts {ts:?} n {}, OCCT {od} {opar} {ots:?} n {}",
                            it.is_done(),
                            it.is_parallel(),
                            v.len(),
                            ov.len()
                        ));
                    }
                    continue;
                }
                agree.check_all(&id, &v, &ov);
            }
        }
    }
    eprintln!("classify_lines_demo: {face_cmp}/{face_q} line queries compared, {mismatch} mismatch, {errors_agreed} OCCT throws agreed");
    for s in &first_bad {
        eprintln!("  BAD {s}");
    }
    assert_eq!(mismatch, 0, "{mismatch} mismatches");
    assert_eq!(face_cmp + errors_agreed, face_q, "not all queries covered");
    agree.assert_within("classify_lines_demo", 0);
}

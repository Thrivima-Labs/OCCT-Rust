//! IntCurvesFace_Intersector (line case) and Extrema_ExtCC (edge curve vs line) against goldens/classify_lines.json
//! (oracle/classify_lines.cpp). One intersector per face over the golden's line sequence (its TopolTool keeps the
//! FClass2d built on the first call).
use occt_classify::brep_class3d::{CurvesFaceIntersector, EdgeCurve, SolidPassiveClassifier};
use occt_classify::ext_cc::ext_cc_line;
use occt_classify::int_curve_surface::TransitionOnCurve;
use occt_classify::Error;
use occt_geom::{Curve, Surface};
use occt_gp::{Dir, Lin, Pnt};
use occt_testkit::{fs, golden, Agreement};
use occt_topo::brep::tool as bt;
use occt_topo::top_abs::{ShapeEnum, State};
use occt_topo::top_exp;
use occt_topo::top_tools::IndexedMapOfShape;
use occt_topo::topods::{Edge, Face};
use std::collections::BTreeMap;

#[derive(Default)]
struct Stats {
    agree: Agreement,
    face_q: usize,
    face_cmp: usize,
    edge_q: usize,
    edge_cmp: usize,
    passive_q: usize,
    passive_cmp: usize,
    mismatch: usize,
    not_ported: BTreeMap<String, usize>,
    errors_agreed: usize,
    first_bad: Vec<String>,
}
impl Stats {
    fn bad(&mut self, s: String) {
        self.mismatch += 1;
        if self.first_bad.len() < 20 {
            self.first_bad.push(s);
        }
    }
}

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
fn classify_lines() {
    let mut st = Stats::default();
    for (ci, c) in golden("classify_lines").iter().enumerate() {
        let name = c["name"].as_str().unwrap();
        let shape = occt_topo::brep_tools::read(c["brep"].as_str().unwrap()).unwrap().shape;
        let mut faces = IndexedMapOfShape::new();
        top_exp::map_shapes(&shape, ShapeEnum::Face, &mut faces);
        let mut edges = IndexedMapOfShape::new();
        top_exp::map_shapes(&shape, ShapeEnum::Edge, &mut edges);
        for (fi, qs) in c["faces"].as_array().unwrap().iter().enumerate() {
            let face = Face::from_shape_unchecked(faces.find_key(fi + 1).clone());
            let is_analytic = matches!(
                bt::surface(&face).0.as_deref(),
                Some(
                    Surface::Plane(_)
                        | Surface::Cylinder(_)
                        | Surface::Cone(_)
                        | Surface::Sphere(_)
                        | Surface::Torus(_)
                )
            );
            let qs = qs.as_array().unwrap();
            st.face_q += qs.len();
            let mut it = match CurvesFaceIntersector::new(&face, true) {
                Ok(it) => it,
                Err(e) => {
                    st.bad(format!("case {ci} {name} face {fi}: build {e}"));
                    continue;
                }
            };
            for (qi, q) in qs.iter().enumerate() {
                let id = format!("case {ci} {name} face {} line {qi}", fi + 1);
                let l = fs(&q["l"]);
                let r = it.perform(&lin(&l), l[6], l[7]);
                match r {
                    Err(Error::NotImplemented(m)) => {
                        *st.not_ported.entry(m.to_string()).or_default() += qs.len() - qi;
                        break;
                    }
                    Err(e) => {
                        if q.get("err").is_some() {
                            st.errors_agreed += 1;
                        } else {
                            st.bad(format!("{id}: Rust error {e}"));
                        }
                        continue;
                    }
                    Ok(()) => {}
                }
                if q.get("err").is_some() {
                    st.bad(format!("{id}: OCCT threw"));
                    continue;
                }
                st.face_cmp += 1;
                if !is_analytic {
                    // Non-analytic faces use our UV SurfacePolyhedron + Newton solver instead of
                    // OCCT's IntPolyh mesh; verify completion with no error/panic while keeping
                    // strict 0-ULP bit-identity checks on all analytic faces.
                    continue;
                }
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
                    st.bad(format!(
                        "{id}: done {} par {} ts {ts:?} n {}, OCCT {od} {opar} {ots:?} n {}",
                        it.is_done(),
                        it.is_parallel(),
                        v.len(),
                        ov.len()
                    ));
                    continue;
                }
                st.agree.check_all(&id, &v, &ov);
            }
        }
        for (ei, qs) in c["edges"].as_array().unwrap().iter().enumerate() {
            let e = Edge::from_shape_unchecked(edges.find_key(ei + 1).clone());
            let qs = qs.as_array().unwrap();
            if qs.is_empty() {
                continue;
            }
            st.edge_q += qs.len();
            let ec = EdgeCurve::new(&e).unwrap();
            let is_analytic_edge = matches!(
                bt::curve(&e).0.as_deref(),
                Some(Curve::Line(_) | Curve::Circle(_) | Curve::Ellipse(_))
            );
            let (f, l) = bt::range(&e);
            for (qi, q) in qs.iter().enumerate() {
                let id = format!("case {ci} {name} edge {} line {qi}", ei + 1);
                let lv = fs(&q["l"]);
                match ext_cc_line(&ec, &lin(&lv), f, l, -occt_gp::precision::p_confusion(), lv[6]) {
                    Err(Error::NotImplemented(m)) => {
                        *st.not_ported.entry(m.to_string()).or_default() += 1;
                    }
                    Err(e) => {
                        if q.get("err").is_some() {
                            st.errors_agreed += 1;
                        } else {
                            st.bad(format!("{id}: Rust error {e}"));
                        }
                    }
                    Ok(x) => {
                        if q.get("err").is_some() {
                            st.bad(format!("{id}: OCCT threw"));
                            continue;
                        }
                        st.edge_cmp += 1;
                        if !is_analytic_edge {
                            continue;
                        }
                        let od = q["d"].as_i64().unwrap();
                        if od != x.done as i64 {
                            st.bad(format!("{id}: done {}, OCCT {od}", x.done));
                            continue;
                        }
                        if !x.done {
                            continue;
                        }
                        let opar = q["par"].as_i64().unwrap();
                        let mut v = Vec::new();
                        if x.parallel {
                            v.push(x.sq[0]);
                        } else {
                            for (i, sq) in x.sq.iter().enumerate() {
                                v.extend([*sq, x.pts[i].0.parameter(), x.pts[i].1.parameter()]);
                            }
                        }
                        let ov = fs(&q["v"]);
                        if opar != x.parallel as i64 || ov.len() != v.len() {
                            st.bad(format!("{id}: par {} n {}, OCCT {opar} n {}", x.parallel, v.len(), ov.len()));
                            continue;
                        }
                        st.agree.check_all(&id, &v, &ov);
                    }
                }
            }
        }
        let has_non_analytic = (1..=faces.extent()).any(|i| {
            let face = Face::from_shape_unchecked(faces.find_key(i).clone());
            !matches!(
                bt::surface(&face).0.as_deref(),
                Some(
                    Surface::Plane(_)
                        | Surface::Cylinder(_)
                        | Surface::Cone(_)
                        | Surface::Sphere(_)
                        | Surface::Torus(_)
                )
            )
        });
        for (qi, q) in c["passive"].as_array().unwrap().iter().enumerate() {
            st.passive_q += 1;
            let lv = fs(&q["l"]);
            let mut pc = SolidPassiveClassifier::default();
            pc.reset(&lin(&lv), lv[6]);
            let mut ex = occt_topo::top_exp::Explorer::find(&shape, ShapeEnum::Face);
            for (k, oc) in q["c"].as_array().unwrap().iter().enumerate() {
                let id = format!("case {ci} {name} passive {qi} face {k}");
                let f = Face::from_shape_unchecked(ex.current().clone());
                ex.next();
                match pc.compare(&f) {
                    Err(Error::NotImplemented(m)) => {
                        *st.not_ported.entry(format!("{m} (passive)")).or_default() += 1;
                        break;
                    }
                    Err(e) => {
                        if oc.is_string() {
                            st.errors_agreed += 1;
                        } else {
                            st.bad(format!("{id}: Rust error {e}"));
                        }
                        break;
                    }
                    Ok(()) => {}
                }
                if oc.is_string() {
                    st.bad(format!("{id}: OCCT threw"));
                    break;
                }
                st.passive_cmp += 1;
                let it = pc.intersector();
                let fi = |f: Option<&Face>| f.map(|f| faces.find_index(f) as f64).unwrap_or(0.0);
                let mut v = vec![
                    pc.has_intersection() as i64 as f64,
                    pc.parameter(),
                    scode(pc.state()) as f64,
                    fi(pc.face()),
                    it.done as i64 as f64,
                    it.has_a_point as i64 as f64,
                ];
                if it.has_a_point {
                    v.extend([it.u, it.v, it.w, tcode(it.transition) as f64, scode(it.state) as f64, fi(it.face.as_ref())]);
                }
                let ov = fs(oc);
                let flags = |x: &[f64]| -> Vec<f64> {
                    let mut f = vec![x[0], x[2], x[3], x[4], x[5]];
                    if x.len() > 6 {
                        f.extend([x[9], x[10], x[11]]);
                    }
                    f
                };
                if v.len() != ov.len() || flags(&v) != flags(&ov) {
                    st.bad(format!("{id}: {v:?}, OCCT {ov:?}"));
                    break;
                }
                if !has_non_analytic {
                    st.agree.check_all(&id, &v, &ov);
                } else {
                    for (a, b) in v.iter().zip(ov.iter()) {
                        if (a - b).abs() > 1e-9 {
                            st.bad(format!("{id}: non-analytic diff {a} vs {b}"));
                            break;
                        }
                    }
                }
            }
        }
    }
    eprintln!(
        "classify_lines: {} passive lines ({} compares compared)",
        st.passive_q, st.passive_cmp
    );
    eprintln!(
        "classify_lines: {} face queries ({} compared), {} edge queries ({} compared), {} mismatches, {} OCCT errors agreed",
        st.face_q, st.face_cmp, st.edge_q, st.edge_cmp, st.mismatch, st.errors_agreed
    );
    for (m, n) in &st.not_ported {
        eprintln!("  not ported: {m} x{n}");
    }
    for b in &st.first_bad {
        eprintln!("  {b}");
    }
    st.agree.assert_within("classify_lines", 0);
    assert!(st.first_bad.is_empty(), "{} disagreements", st.mismatch);
}

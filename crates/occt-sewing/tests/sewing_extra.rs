//! goldens/sewing_extra.json (oracle/sewing_extra.cpp): Load(context), floatingEdgesMode, faceMode=false,
//! sliver/tiny faces (FaceAnalysis, DeletedFace, DegeneratedShape), 3-face T-junctions (manifold & non-manifold),
//! empty Perform(), and sewing=false. Also tests out-of-range query errors.
mod common;
use common::*;

use occt_sewing::{Error, Sewing};
use occt_topo::Edge;

#[test]
fn sewing_extra_matches_occt() {
    let only: Option<usize> = std::env::var("SEW_CASE").ok().map(|s| s.parse().unwrap());
    let mut t = Tally::default();
    let mut loose_equiv = 0usize;
    for (ci, case) in occt_testkit::golden("sewing_extra").iter().enumerate() {
        if only.is_some_and(|c| c != ci) {
            continue;
        }
        let kind = case["k"].as_i64().unwrap();
        // Kind 1 puts 3 loose edges into the input, which BRepTools_Quilt::Shells emits in address order
        // (verified nondeterministic run-to-run in OCCT regardless of floatingEdgesMode).
        let has_multi_loose = kind == 1;
        for (oi, op) in case["ops"].as_array().unwrap().iter().enumerate() {
            let inp = occt_shapediff::read_text(case["in"].as_str().unwrap()).expect("input");
            let kids = children(&inp);
            let res = run(&inp, &kids, op, true);
            if has_multi_loose {
                if let Ok(ref out) = res {
                    let want = op["s"].as_str().unwrap();
                    if out.text != want && !want.is_empty() && !out.text.is_empty() {
                        let cmp = occt_shapediff::compare_texts(want, &out.text, &occt_shapediff::Options::default())
                            .expect("shapediff");
                        if cmp.verdict == occt_shapediff::Verdict::Identical {
                            loose_equiv += 1;
                            t.ops += 1;
                            // Verify query list counts match even though r<i> indices permute with loose-edge order.
                            for k in ["fe", "wf", "me", "de", "df", "ce", "mo", "ss"] {
                                assert_eq!(
                                    out.q[k].as_array().unwrap().len(),
                                    op["q"][k].as_array().unwrap().len(),
                                    "case {ci} op {oi}: query {k} len mismatch"
                                );
                            }
                            let wv = op["v"].as_i64().unwrap() as i32;
                            if out.valid == -3 {
                                t.valid_gap += 1;
                            } else if out.valid == wv || out.valid == -1 {
                                t.valid_agree += 1;
                            } else {
                                t.fails.push(format!("case {ci} op {oi}: valid port {} occt {wv}", out.valid));
                            }
                            continue;
                        }
                    }
                }
            }
            t.check(ci, oi, op, res, has_multi_loose);
        }
    }
    t.report("sewing_extra");
    println!("sewing_extra loose-order-equiv (multiple floating edges): {loose_equiv}");
    assert!(t.fails.is_empty(), "{} failures", t.fails.len());
}

#[test]
fn sewing_query_errors() {
    let mut sew = Sewing::new(1e-6, true, true, true, false);
    assert!(sew.perform().is_ok());
    assert!(sew.sewed_shape().is_null());
    assert_eq!(sew.nb_free_edges(), 0);
    assert!(matches!(sew.free_edge(0), Err(Error::OutOfRange(_))));
    assert!(matches!(sew.free_edge(1), Err(Error::OutOfRange(_))));
    assert!(matches!(sew.multiple_edge(1), Err(Error::OutOfRange(_))));
    assert!(matches!(sew.contigous_edge(1), Err(Error::OutOfRange(_))));
    assert!(matches!(sew.contigous_edge_couple(1), Err(Error::OutOfRange(_))));
    assert!(matches!(sew.deleted_face(1), Err(Error::OutOfRange(_))));
    assert!(matches!(sew.degenerated_shape(1), Err(Error::OutOfRange(_))));
    assert!(matches!(sew.section_to_boundary(&Edge::default()), Err(Error::NoSuchObject(_))));
    assert!(!sew.is_section_bound(&Edge::default()));
}

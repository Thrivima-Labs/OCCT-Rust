//! goldens/sewing_quilt.json (oracle/sewing_quilt.cpp): BRepTools_Quilt over shuffled faces, Bind(Edge) (same and
//! opposite orientations -> pcurve reversal), Bind(Vertex) (NeedCopied + CopyShape), chained Bind, non-orientable
//! shells, loose shapes, duplicate Add, and NurbsConvert B-spline pcurves.
mod common;
use common::*;

use occt_sewing::Quilt;
use occt_topo::top_exp;
use occt_topo::top_tools::IndexedMapOfShape;
use occt_topo::{Edge, Orientation, ShapeEnum, Vertex};
use serde_json::Value;

#[test]
fn quilt_matches_occt() {
    let cases = occt_testkit::golden("sewing_quilt");
    let mut ops_total = 0usize;
    let mut identical = 0usize;
    let mut unordered_ok = 0usize;
    let mut copies_ok = 0usize;
    let mut fails = Vec::new();
    let mut copy_err_checked = 0usize;

    for (ci, case) in cases.iter().enumerate() {
        let mode = case["m"].as_i64().unwrap();
        let loose = case["loose"].as_i64().unwrap();
        let inp = occt_shapediff::read_text(case["in"].as_str().unwrap()).expect("input");
        let kids = children(&inp);
        let im_full = Maps::new(&inp);
        let mut in_f = IndexedMapOfShape::new();
        let mut in_e = IndexedMapOfShape::new();
        let mut in_v = IndexedMapOfShape::new();
        top_exp::map_shapes(&inp, ShapeEnum::Face, &mut in_f);
        top_exp::map_shapes(&inp, ShapeEnum::Edge, &mut in_e);
        top_exp::map_shapes(&inp, ShapeEnum::Vertex, &mut in_v);

        let mut q = Quilt::new();
        let ops = case["ops"].as_array().unwrap();
        ops_total += 1;
        let mut step_err = None;
        for op in ops {
            let a = op.as_array().unwrap();
            match a[0].as_str().unwrap() {
                "a" => {
                    let idx = a[1].as_u64().unwrap() as usize;
                    if let Err(e) = q.add(&kids[idx]) {
                        step_err = Some(format!("{e:?}"));
                        break;
                    }
                }
                "bv" => {
                    let io = a[1].as_u64().unwrap() as usize + 1;
                    let inn = a[2].as_u64().unwrap() as usize + 1;
                    let vo = Vertex::from_shape_unchecked(in_v.find_key(io).clone());
                    let vn = Vertex::from_shape_unchecked(in_v.find_key(inn).clone());
                    q.bind_vertex(&vo, &vn);
                }
                "be" => {
                    let io = a[1].as_u64().unwrap() as usize + 1;
                    let inn = a[2].as_u64().unwrap() as usize + 1;
                    let fo = a[3].as_u64().unwrap() != 0;
                    let fn_ = a[4].as_u64().unwrap() != 0;
                    let eo = Edge::from_shape_unchecked(
                        in_e.find_key(io).oriented(if fo { Orientation::Reversed } else { Orientation::Forward }),
                    );
                    let en = Edge::from_shape_unchecked(
                        in_e.find_key(inn).oriented(if fn_ { Orientation::Reversed } else { Orientation::Forward }),
                    );
                    if let Err(e) = q.bind_edge(&eo, &en) {
                        step_err = Some(format!("{e:?}"));
                        break;
                    }
                }
                other => panic!("unknown quilt op {other}"),
            }
        }
        if let Some(e) = step_err {
            fails.push(format!("case {ci} (m={mode}): op err {e}"));
            continue;
        }
        let res = match q.shells() {
            Ok(s) => s,
            Err(e) => {
                fails.push(format!("case {ci} (m={mode}): shells err {e:?}"));
                continue;
            }
        };
        let text = if res.is_null() { String::new() } else { occt_shapediff::brep_write::write(&res) };
        let want = case["s"].as_str().unwrap();
        if text == want {
            identical += 1;
        } else if loose >= 2 && same_lines_unordered(&text, want) {
            unordered_ok += 1;
        } else if loose >= 2 {
            // Multiple loose shapes: OCCT inserts them in TShape-address order, so compound child order and
            // BRepTools::Write numbering may permute. Verify structural equivalence via occt-shapediff!
            let cmp = occt_shapediff::compare_texts(want, &text, &occt_shapediff::Options::default()).expect("shapediff");
            if cmp.verdict == occt_shapediff::Verdict::Identical {
                unordered_ok += 1;
            } else {
                fails.push(format!(
                    "case {ci} (m={mode} loose={loose}): text differs (shapediff {:?}): {}",
                    cmp.verdict,
                    first_diff(&text, want)
                ));
            }
        } else {
            fails.push(format!("case {ci} (m={mode} loose={loose}): text differs: {}", first_diff(&text, want)));
        }

        // Check IsCopied and Copy refs.
        let rm = Maps::new(&res);
        let want_cp = case["cp"].as_array().unwrap();
        let want_crefs = case["crefs"].as_array().unwrap();
        let mut idx = 0usize;
        let mut cp_ok = true;
        for m in [&in_f, &in_e, &in_v] {
            for i in 1..=m.extent() {
                let s = m.find_key(i);
                let got_c = q.is_copied(s);
                let wc = want_cp[idx].as_i64().unwrap() != 0;
                if got_c != wc {
                    fails.push(format!("case {ci} (m={mode}): is_copied[{idx}] port={got_c} occt={wc}"));
                    cp_ok = false;
                } else if got_c {
                    let cref = shape_ref(q.copy(s).unwrap(), &rm, &im_full);
                    let wref = want_crefs[idx].as_str().unwrap();
                    if cref != wref {
                        // When loose >= 2, result shape indices can permute.
                        if loose < 2 {
                            fails.push(format!("case {ci} (m={mode}): copy[{idx}] port={cref} occt={wref}"));
                            cp_ok = false;
                        }
                    }
                } else {
                    // Verify Copy() returns Err(NoSuchObject) when not copied (checked-build condition).
                    assert!(matches!(q.copy(s), Err(occt_sewing::Error::NoSuchObject(_))));
                    copy_err_checked += 1;
                }
                idx += 1;
            }
        }
        assert_eq!(idx, want_cp.len());
        if cp_ok {
            copies_ok += 1;
        }
    }

    println!(
        "sewing_quilt: {ops_total} cases, {identical} byte-identical, {unordered_ok} loose-order-equiv, {copies_ok} copy-maps equal, {copy_err_checked} Copy()-on-uncopied Err agreed, {} failures",
        fails.len()
    );
    for f in fails.iter().take(25) {
        println!("  {f}");
    }
    assert!(fails.is_empty(), "{} failures", fails.len());
    let _ = Value::Null;
}

//! goldens/sewing.json (oracle/sewing.cpp): solids split into faces, gaps around the tolerance, faces reversed,
//! dropped, duplicated, shuffled; every option. The sewn shape must be byte-identical to OCCT's BRepTools::Write and
//! the query lists equal.
mod common;
use common::*;

#[test]
fn sewing_matches_occt() {
    let only: Option<usize> = std::env::var("SEW_CASE").ok().map(|s| s.parse().unwrap());
    let mut t = Tally::default();
    for (ci, case) in occt_testkit::golden("sewing").iter().enumerate() {
        if only.is_some_and(|c| c != ci) {
            continue;
        }
        for (oi, op) in case["ops"].as_array().unwrap().iter().enumerate() {
            // Read for every op, as the oracle does: sewing changes tolerances of the input's own shapes in place.
            let inp = occt_shapediff::read_text(case["in"].as_str().unwrap()).expect("input");
            let kids = children(&inp);
            let res = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| run(&inp, &kids, op, true)));
            match res {
                Ok(r) => t.check(ci, oi, op, r, false),
                Err(_) => {
                    t.ops += 1;
                    t.fails.push(format!("case {ci} op {oi}: panic"));
                    *t.by_kind.entry("panic".into()).or_default() += 1;
                }
            }
        }
    }
    t.report("sewing");
    assert!(t.fails.is_empty(), "{} failures", t.fails.len());
}

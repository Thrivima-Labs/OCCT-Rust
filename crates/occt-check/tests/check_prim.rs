//! BRepCheck_Analyzer on every shape of the occt-prim oracles (goldens/check_prim_*.json from
//! oracle/check_prim_*.cpp): status lists, IsValid, Tolerance() and edge deviations against OCCT.
mod common;

fn check(name: &str) {
    let st = common::run(name);
    common::report(name, &st);
    assert!(st.mismatches.is_empty(), "{name}: {} mismatches", st.mismatches.len());
    assert!(st.skipped.is_empty(), "{name}: refused {:?}", st.skipped);
    st.agree.assert_within(name, 0);
}

#[test]
fn prim_wedge() {
    check("check_prim_wedge");
}
#[test]
fn prim_oneaxis() {
    check("check_prim_oneaxis");
}
#[test]
fn prim_prism() {
    check("check_prim_prism");
}

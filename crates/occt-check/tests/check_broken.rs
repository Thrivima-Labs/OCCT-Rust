//! BRepCheck_Analyzer on shapes broken on purpose (goldens/check_broken.json from oracle/check_broken.cpp): every
//! status list, IsValid, Tolerance() and edge deviation against OCCT.
mod common;

#[test]
fn broken() {
    let name = "check_broken";
    let st = common::run(name);
    common::report(name, &st);
    assert!(st.mismatches.is_empty(), "{name}: {} mismatches", st.mismatches.len());
    assert!(st.skipped.is_empty(), "{name}: refused {:?}", st.skipped);
    st.agree.assert_within(name, 0);
}

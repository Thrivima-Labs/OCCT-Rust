//! BRepCheck_Analyzer on shapes made by OCCT algorithms (goldens/check_occt.json from oracle/check_occt.cpp): every
//! status list, IsValid, Tolerance() and edge deviation against OCCT.
mod common;

#[test]
fn occt_made() {
    let name = "check_occt";
    let st = common::run(name);
    common::report(name, &st);
    assert!(st.mismatches.is_empty(), "{name}: {} mismatches", st.mismatches.len());
    st.agree.assert_within(name, 0);
}

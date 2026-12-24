//! BRepCheck_Analyzer on shapes made by OCCT algorithms (goldens/check_occt.json from oracle/check_occt.cpp): every
//! status list, IsValid, Tolerance() and edge deviation against OCCT.
mod common;

#[test]
fn occt_made() {
    let name = "check_occt";
    let st = common::run(name);
    common::report(name, &st);
    assert!(st.mismatches.is_empty(), "{name}: {} mismatches", st.mismatches.len());
    // Every shape here is analyzed in full: a pcurve's self-intersection (Geom2dInt_GInter on one curve) is
    // ported, so B-spline sections are no longer refused.
    assert!(st.skipped.is_empty(), "{name}: refused {:?}", st.skipped);
    st.agree.assert_within(name, 0);
}

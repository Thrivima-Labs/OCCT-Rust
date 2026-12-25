//! Geom2dInt_GInter::Perform(C, D, TolConf, Tol), the self-intersection of one freeform curve, against
//! goldens/int2d_polyself.json (oracle/int2d_polyself.cpp).
mod common;
use common::*;
use occt_geom::Geom2dAdaptorCurve;
use occt_int2d::ginter::GInter;
use occt_testkit::golden;

fn perform(case: &serde_json::Value) -> Result<GInter, String> {
    let c = geom2d_curve(&case["c"]);
    let ac = Geom2dAdaptorCurve::new(&c).map_err(|e| e.to_string())?;
    let d = GInter::compute_domain(&ac, num(&case["dt"])).map_err(|e| e.to_string())?;
    let mut inter = GInter::new();
    let tol = num(&case["t"]);
    inter
        .perform_self(&ac, &d, tol, tol)
        .map_err(|e| e.to_string())?;
    Ok(inter)
}

#[test]
fn polyself() {
    let name = "int2d_polyself";
    let mut chk = Check::default();
    for (n, case) in golden(name).iter().enumerate() {
        let r = perform(case);
        chk.compare(
            &format!("case {n} k{}", case["c"][0]),
            case,
            r.as_ref().map(|i| &**i).map_err(|e| e.clone()),
        );
    }
    chk.finish(name, 0);
}

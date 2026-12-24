//! Geom2dInt_GInter::Perform(C, D, TolConf, Tol), the self-intersections of one curve, against
//! goldens/int2d_self.json (oracle/int2d_self.cpp): random freeform curves, looped Beziers, curves running back
//! along themselves, folded offsets and circles. Cases with "w" call the domain-less overload
//! Perform(C, TolConf, Tol) on the adaptor bounded to the domain's two parameters.
mod common;
use common::*;
use occt_geom::Geom2dAdaptorCurve;
use occt_int2d::GInter;
use occt_testkit::golden;

#[test]
fn self_intersection() {
    let name = "int2d_self";
    let mut chk = Check::default();
    for (n, case) in golden(name).iter().enumerate() {
        let c = geom2d_curve(&case["c"]);
        let mut ac = Geom2dAdaptorCurve::default();
        let mut g = GInter::new();
        let r = if case.get("w").is_some() {
            let dv = &case["dom"];
            ac.load_with_bounds(&c, num(&dv[3]), num(&dv[7])).unwrap();
            g.perform_self_whole(&ac, num(&case["tc"]), num(&case["t"]))
        } else {
            let d = domain(&case["dom"]);
            ac.load(&c).unwrap();
            g.perform_self(&ac, &d, num(&case["tc"]), num(&case["t"]))
        };
        let id = format!("case {n} k{}", case["c"][0]);
        chk.compare(&id, case, r.map(|()| &*g).map_err(|e| e.to_string()));
    }
    chk.finish(name, 0);
}

//! BndLib_Add3dCurve::Add / AddOptimal (GeomBndLib_Curve) against goldens/bnd_curve.json (oracle/bnd_curve.cpp).
mod common;
use common::*;
use occt_bnd::geom_bnd_lib as g;
use occt_geom::GeomAdaptorCurve;
use std::sync::Arc;

#[test]
fn bnd_curve() {
    run("bnd_curve", 0, |op, rd| {
        let mut b = rd.box3();
        let (mode, u1, u2, t) = (rd.n(), rd.n(), rd.n(), rd.n());
        let c = Arc::new(build_curve(rd).expect("oracle built this curve"));
        let ga = GeomAdaptorCurve::new(&c).expect("oracle loaded this curve");
        let r = match (op, mode == 0.0) {
            ("add", true) => g::add_curve(&ga, t, &mut b),
            ("add", false) => g::add_curve_range(&ga, u1, u2, t, &mut b),
            ("addopt", true) => g::add_curve_optimal(&ga, t, &mut b),
            ("addopt", false) => g::add_curve_optimal_range(&ga, u1, u2, t, &mut b),
            (o, _) => panic!("{o}"),
        };
        r.map_err(|_| ())?;
        let mut v = Vec::new();
        raw3(&mut v, &b);
        Ok(v)
    });
}

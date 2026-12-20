//! BndLib_Add2dCurve::Add / AddOptimal (GeomBndLib_Curve2d) against goldens/bnd_curve2d.json (oracle/bnd_curve2d.cpp).
mod common;
use common::*;
use occt_bnd::geom_bnd_lib2d as g;
use occt_geom::Geom2dAdaptorCurve;
use std::sync::Arc;

#[test]
fn bnd_curve2d() {
    run("bnd_curve2d", 0, |op, rd| {
        let mut b = rd.box2();
        let (mode, u1, u2, t) = (rd.n(), rd.n(), rd.n(), rd.n());
        let c = Arc::new(build_curve2d(rd).expect("oracle built this curve"));
        let ga = Geom2dAdaptorCurve::new(&c).expect("oracle loaded this curve");
        let r = match (op, mode == 0.0) {
            ("add", true) => g::add_curve2d(&ga, t, &mut b),
            ("add", false) => g::add_curve2d_range(&ga, u1, u2, t, &mut b),
            ("addopt", _) => g::add_curve2d_optimal_range(&ga, u1, u2, t, &mut b),
            (o, _) => panic!("{o}"),
        };
        r.map_err(|_| ())?;
        let mut v = Vec::new();
        raw2(&mut v, &b);
        Ok(v)
    });
}

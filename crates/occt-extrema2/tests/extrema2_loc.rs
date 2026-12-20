//! Extrema_LocateExtPC (3D) against goldens/extrema2_loc.json (oracle/extrema2_loc.cpp): results and the number of
//! curve evaluations of every run.
mod common;
use common::count3d::Counting;
use common::curves::{build_curve, In};
use common::*;
use occt_extrema2::locate_ext_pc::LocateExtPC;
use occt_geom::GeomAdaptorCurve;
use occt_gp::Pnt;
use std::sync::Arc;

fn b(x: bool) -> f64 {
    if x {
        1.0
    } else {
        0.0
    }
}

#[test]
fn extrema2_loc() {
    let mut tl = Tally::default();
    for (ci, case) in golden("extrema2_loc").iter().enumerate() {
        let a = fs(&case["c"]);
        let c = Arc::new(build_curve(&mut In { a: &a, i: 0 }).expect("curve"));
        let bd = fs(&case["b"]);
        let ad = GeomAdaptorCurve::with_bounds(&c, bd[0], bd[1]).unwrap();
        for rec in case["recs"].as_array().unwrap() {
            let a = fs(&rec["a"]);
            let p = Pnt::new(a[0], a[1], a[2]);
            let k = rec["k"].as_str().unwrap();
            let mut r = Rec::default();
            if k == "loc" {
                r.q(|o| {
                    let e = LocateExtPC::with_range(&p, &ad, a[3], a[4], a[5], a[6])?;
                    o.push(b(e.is_done()));
                    if e.is_done() {
                        let q = e.point()?;
                        o.extend([e.square_distance()?, b(e.is_min()?), q.parameter()]);
                        o.extend([q.value().x(), q.value().y(), q.value().z()]);
                    }
                    Ok(())
                });
            } else {
                let kc = Counting::new(&ad);
                r.q(|o| {
                    let e = LocateExtPC::with_range(&p, &kc, a[3], a[4], a[5], a[6])?;
                    o.push(kc.n.get() as f64);
                    o.extend((0..4).map(|i| kc.k[i].get() as f64));
                    o.push(b(e.is_done()));
                    Ok(())
                });
            }
            if r.ni {
                continue;
            }
            tl.check(&r, &format!("case {ci} {k}"), rec);
        }
    }
    tl.finish("extrema2_loc");
}

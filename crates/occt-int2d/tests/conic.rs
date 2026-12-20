//! IntCurve_IntConicConic against goldens/int2d_conic.json (oracle/int2d_conic.cpp).
mod common;
use common::*;
use occt_int2d::IntConicConic;
use occt_testkit::golden;

fn run(name: &str) {
    let mut chk = Check::default();
    for (n, case) in golden(name).iter().enumerate() {
        let c1 = conic(&case["c1"]);
        let c2 = conic(&case["c2"]);
        let d1 = domain(&case["d1"]);
        let d2 = domain(&case["d2"]);
        let (tc, t) = (num(&case["tc"]), num(&case["t"]));
        let mut ii = IntConicConic::new();
        ii.set_reversed_parameters(case["rev"].as_i64().unwrap() != 0);
        let r = match (&c1, &c2) {
            (Conic::Lin(a), Conic::Lin(b)) => ii.perform_lin_lin(a, &d1, b, &d2, tc, t),
            (Conic::Lin(a), Conic::Circ(b)) => ii.perform_lin_circ(a, &d1, b, &d2, tc, t),
            (Conic::Lin(a), Conic::Elips(b)) => ii.perform_lin_elips(a, &d1, b, &d2, tc, t),
            (Conic::Circ(a), Conic::Circ(b)) => ii.perform_circ_circ(a, &d1, b, &d2, tc, t),
            (Conic::Circ(a), Conic::Elips(b)) => ii.perform_circ_elips(a, &d1, b, &d2, tc, t),
            (Conic::Elips(a), Conic::Elips(b)) => ii.perform_elips_elips(a, &d1, b, &d2, tc, t),
            (Conic::Lin(a), Conic::Parab(b)) => ii.perform_lin_parab(a, &d1, b, &d2, tc, t),
            (Conic::Lin(a), Conic::Hypr(b)) => ii.perform_lin_hypr(a, &d1, b, &d2, tc, t),
            (Conic::Circ(a), Conic::Parab(b)) => ii.perform_circ_parab(a, &d1, b, &d2, tc, t),
            (Conic::Circ(a), Conic::Hypr(b)) => ii.perform_circ_hypr(a, &d1, b, &d2, tc, t),
            (Conic::Elips(a), Conic::Parab(b)) => ii.perform_elips_parab(a, &d1, b, &d2, tc, t),
            (Conic::Elips(a), Conic::Hypr(b)) => ii.perform_elips_hypr(a, &d1, b, &d2, tc, t),
            (Conic::Parab(a), Conic::Parab(b)) => ii.perform_parab_parab(a, &d1, b, &d2, tc, t),
            (Conic::Parab(a), Conic::Hypr(b)) => ii.perform_parab_hypr(a, &d1, b, &d2, tc, t),
            (Conic::Hypr(a), Conic::Hypr(b)) => ii.perform_hypr_hypr(a, &d1, b, &d2, tc, t),
            _ => panic!("pair"),
        };
        let k = case["k"].as_array().unwrap();
        let id = format!("case {n} k{}{}", k[0], k[1]);
        chk.compare(&id, case, r.as_ref().map(|_| &*ii).map_err(|e| e.to_string()));
    }
    chk.finish(name, 0);
}

#[test]
fn conic_conic() {
    run("int2d_conic");
}

/// The pairs with a parabola or a hyperbola (IntAna2d bounds).
#[test]
fn conic_conic_parab_hypr() {
    run("int2d_conic2");
}

//! BSplCLib curve evaluation against OCCT 8.0.2 (goldens/bspl.json, oracle/bspl.cpp).

use occt_bspl::bsplclib as b;
use occt_testkit::{f, fs, golden, Agreement};
mod common;
use common::*;


#[test]
fn curve_d0_d3_dn() {
    let mut a3 = Agreement::default();
    let mut a2 = Agreement::default();
    let mut a1 = Agreement::default();
    let mut af = Agreement::default();
    let mut adn = Agreement::default();
    let mut ncurves = 0;
    for case in golden("bspl").iter().filter(|c| c["kind"] == "curve") {
        ncurves += 1;
        let c = curve(case);
        let w = c.w.as_deref();
        let (k, m, d, per) = (&c.knots[..], Some(&c.mults[..]), c.deg, c.periodic);
        let flat = fs(&case["flat"]);
        let us = fs(&case["u"]);
        let (mut r3, mut r2, mut r1, mut fl, mut dn) = (vec![], vec![], vec![], vec![], vec![]);
        for &u in &us {
            push(&mut r3, b::d0(u, 0, d, per, &c.p3, w, k, m).unwrap());
            let (p, v1) = b::d1(u, 0, d, per, &c.p3, w, k, m).unwrap();
            push(&mut r3, p);
            push(&mut r3, v1);
            let (p, v1, v2) = b::d2(u, 0, d, per, &c.p3, w, k, m).unwrap();
            for x in [p, v1, v2] {
                push(&mut r3, x);
            }
            let (p, v1, v2, v3) = b::d3(u, 0, d, per, &c.p3, w, k, m).unwrap();
            for x in [p, v1, v2, v3] {
                push(&mut r3, x);
            }
            push(&mut r2, b::d0(u, 0, d, per, &c.p2, w, k, m).unwrap());
            let (p, v1) = b::d1(u, 0, d, per, &c.p2, w, k, m).unwrap();
            push(&mut r2, p);
            push(&mut r2, v1);
            let (p, v1, v2) = b::d2(u, 0, d, per, &c.p2, w, k, m).unwrap();
            for x in [p, v1, v2] {
                push(&mut r2, x);
            }
            let (p, v1, v2, v3) = b::d3(u, 0, d, per, &c.p2, w, k, m).unwrap();
            for x in [p, v1, v2, v3] {
                push(&mut r2, x);
            }
            push(&mut r1, b::d0(u, 0, d, per, &c.p1, w, k, m).unwrap());
            let (p, v1) = b::d1(u, 0, d, per, &c.p1, w, k, m).unwrap();
            push(&mut r1, p);
            push(&mut r1, v1);
            let (p, v1, v2) = b::d2(u, 0, d, per, &c.p1, w, k, m).unwrap();
            for x in [p, v1, v2] {
                push(&mut r1, x);
            }
            let (p, v1, v2, v3) = b::d3(u, 0, d, per, &c.p1, w, k, m).unwrap();
            for x in [p, v1, v2, v3] {
                push(&mut r1, x);
            }
            push(&mut fl, b::d0(u, 0, d, per, &c.p3, w, &flat, None).unwrap());
            let (p, v1, v2) = b::d2(u, 0, d, per, &c.p3, w, &flat, None).unwrap();
            for x in [p, v1, v2] {
                push(&mut fl, x);
            }
        }
        for &u in us.iter().take(3) {
            for n in 1..=d + 2 {
                push(&mut dn, b::dn(u, n, 0, d, per, &c.p3, w, k, m).unwrap());
                push(&mut dn, b::dn(u, n, 0, d, per, &c.p1, w, k, m).unwrap());
            }
        }
        let tag = format!("deg {d} periodic {per} rational {}", w.is_some());
        a3.check_all(&format!("r3 {tag}"), &r3, &fs(&case["r3"]));
        a2.check_all(&format!("r2 {tag}"), &r2, &fs(&case["r2"]));
        a1.check_all(&format!("r1 {tag}"), &r1, &fs(&case["r1"]));
        af.check_all(&format!("flat {tag}"), &fl, &fs(&case["fl"]));
        adn.check_all(&format!("dn {tag}"), &dn, &fs(&case["dn"]));
    }
    assert!(ncurves > 100);
    a3.assert_within("BSplCLib::D0..D3 3D", 0);
    a2.assert_within("BSplCLib::D0..D3 2D", 0);
    a1.assert_within("BSplCLib::D0..D3 1D", 0);
    af.assert_within("BSplCLib::D0/D2 flat knots", 0);
    adn.assert_within("BSplCLib::DN", 0);
}

#[test]
fn bezier_d0_d3_and_coefficients() {
    let mut a = Agreement::default();
    let mut ac = Agreement::default();
    for case in golden("bspl").iter().filter(|c| c["kind"] == "bezier") {
        let poles = fs(&case["poles"]);
        let p3: Vec<[f64; 3]> = poles.chunks(3).map(|p| [p[0], p[1], p[2]]).collect();
        let w = case.get("weights").map(fs);
        let w = w.as_deref();
        let mut r3 = vec![];
        for u in fs(&case["u"]) {
            push(&mut r3, b::bezier_d0(u, &p3, w).unwrap());
            let (p, v1) = b::bezier_d1(u, &p3, w).unwrap();
            push(&mut r3, p);
            push(&mut r3, v1);
            let (p, v1, v2) = b::bezier_d2(u, &p3, w).unwrap();
            for x in [p, v1, v2] {
                push(&mut r3, x);
            }
            let (p, v1, v2, v3) = b::bezier_d3(u, &p3, w).unwrap();
            for x in [p, v1, v2, v3] {
                push(&mut r3, x);
            }
        }
        a.check_all("bezier", &r3, &fs(&case["r3"]));
        let n = p3.len();
        let mut cp = vec![[0.0; 3]; n];
        let mut cw = vec![0.0; n];
        b::poles_coefficients(&p3, w, &mut cp, if w.is_some() { Some(&mut cw) } else { None }).unwrap();
        ac.check_all("coefs", cp.as_flattened(), &fs(&case["coefs"]));
        if w.is_some() {
            ac.check_all("cweights", &cw, &fs(&case["cweights"]));
        }
    }
    a.assert_within("BSplCLib::D0..D3 Bezier", 0);
    ac.assert_within("BSplCLib::PolesCoefficients", 0);
}

#[test]
fn degree_above_max_is_out_of_range() {
    let poles = vec![[0.0; 3]; 27];
    let r = b::d0(0.5, 0, 26, false, &poles, None, &[0.0, 1.0], Some(&[27, 27]));
    assert!(matches!(r, Err(occt_bspl::Error::OutOfRange(_))));
    let _ = f(&serde_json::json!(1.0));
}

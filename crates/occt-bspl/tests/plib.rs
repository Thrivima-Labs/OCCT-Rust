//! PLib against OCCT 8.0.2 (goldens/bspl_plib.json, oracle/bspl_plib.cpp).

use occt_bspl::plib;
use occt_testkit::{f, fs, golden, Agreement};

fn i(v: &serde_json::Value) -> i32 {
    v.as_i64().unwrap() as i32
}

#[test]
fn plib_all() {
    let g = golden("bspl_plib");
    let (mut ab, mut ae, mut a2, mut ar, mut acp) =
        (Agreement::default(), Agreement::default(), Agreement::default(), Agreement::default(), Agreement::default());
    for case in &g {
        match case["kind"].as_str().unwrap() {
            "bin" => {
                let mut v = vec![];
                for n in 0..=25 {
                    for p in 0..=n {
                        v.push(plib::try_bin(n, p).unwrap());
                    }
                }
                ab.check_all("bin", &v, &fs(&case["v"]));
                assert!(plib::try_bin(26, 1).is_err());
                assert!(plib::try_bin(3, 4).is_err());
            }
            "eval" => {
                let (deg, dim, dr) = (i(&case["deg"]), i(&case["dim"]), i(&case["dr"]));
                let c = fs(&case["c"]);
                let par = f(&case["par"]);
                let mut res = vec![0.0; ((dr + 1) * dim) as usize];
                plib::eval_polynomial(par, dr, deg, dim, &c, &mut res);
                ae.check_all("EvalPolynomial", &res, &fs(&case["res"]));
                let mut r0 = vec![0.0; dim as usize];
                plib::no_derivative_eval_polynomial(par, deg, dim, deg * dim, &c, &mut r0);
                ae.check_all("NoDerivativeEvalPolynomial", &r0, &fs(&case["res0"]));
            }
            "poly2" => {
                let mut res = vec![0.0; i(&case["dim"]) as usize];
                plib::eval_poly2var(
                    f(&case["u"]),
                    f(&case["v"]),
                    i(&case["udr"]),
                    i(&case["vdr"]),
                    i(&case["ud"]),
                    i(&case["vd"]),
                    i(&case["dim"]),
                    &fs(&case["c"]),
                    &mut res,
                );
                a2.check_all("EvalPoly2Var", &res, &fs(&case["res"]));
            }
            "rat" => {
                let (deg, dim, dr) = (i(&case["deg"]), i(&case["dim"]), i(&case["dr"]));
                let d = fs(&case["d"]);
                let mut all = vec![0.0; ((dr + 1) * dim) as usize];
                plib::rational_derivative(deg, dr, dim, &d, &mut all, true);
                ar.check_all("RationalDerivative all", &all, &fs(&case["all"]));
                let mut last = vec![0.0; dim as usize];
                plib::rational_derivative(deg, dr, dim, &d, &mut last, false);
                ar.check_all("RationalDerivative last", &last, &fs(&case["last"]));
                let mut rd = vec![0.0; ((dr + 1) * dim) as usize];
                plib::rational_derivatives(dr, dim, &fs(&case["p"]), &fs(&case["w"]), &mut rd);
                ar.check_all("RationalDerivatives", &rd, &fs(&case["rd"]));
            }
            "cp" => {
                let dim = i(&case["dim"]);
                let rat = case["rat"].as_bool().unwrap();
                let c = fs(&case["c"]);
                let wc = fs(&case["wc"]);
                let mut p = vec![0.0; c.len()];
                let mut wp = vec![0.0; wc.len()];
                plib::coefficients_poles(dim, &c, rat.then_some(&wc[..]), &mut p, if rat { Some(&mut wp) } else { None });
                acp.check_all("CoefficientsPoles", &p, &fs(&case["poles"]));
                let mut t = c.clone();
                let mut tw = wc.clone();
                plib::trimming(f(&case["u1"]), f(&case["u2"]), dim, &mut t, if rat { Some(&mut tw) } else { None }).unwrap();
                acp.check_all("Trimming", &t, &fs(&case["trim"]));
                if rat {
                    acp.check_all("CoefficientsPoles w", &wp, &fs(&case["weights"]));
                    acp.check_all("Trimming w", &tw, &fs(&case["trimw"]));
                }
            }
            k => panic!("{k}"),
        }
    }
    ab.assert_within("PLib::Bin", 0);
    ae.assert_within("PLib::EvalPolynomial", 0);
    a2.assert_within("PLib::EvalPoly2Var", 0);
    ar.assert_within("PLib::RationalDerivative(s)", 0);
    acp.assert_within("PLib::CoefficientsPoles/Trimming", 0);
}

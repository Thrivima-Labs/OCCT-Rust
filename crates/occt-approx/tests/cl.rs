//! Approx_ComputeLine (AppDef_Compute) and Approx_MCurvesToBSpCurve against goldens/approx_cl.json
//! (oracle/approx_cl.cpp).

mod common;
use common::{int, ints, multiline};
use occt_approx::app_par_curves::{Constraint, MultiCurve};
use occt_approx::bspl_compute_line::ParametrizationType;
use occt_approx::compute_line::ComputeLine;
use occt_math::Vector;
use occt_testkit::{f, fs, golden, Agreement};

fn flat(c: &MultiCurve) -> Vec<f64> {
    let mut v = Vec::new();
    for mp in &c.poles {
        for q in &mp.p3 {
            v.extend_from_slice(q);
        }
        for q in &mp.p2 {
            v.extend_from_slice(q);
        }
    }
    v
}

#[test]
fn compute_line() {
    let mut agr = Agreement::default();
    let (mut n, mut ub, mut errs, mut run, mut all, mut pieces, mut tr_cmp, mut ints_ok) = (0, 0, 0, 0, 0, 0, 0, 0u64);
    let dbg = std::env::var("APX_DBG").is_ok();
    for c in golden("approx_cl") {
        n += 1;
        if c.get("ub").is_some() {
            ub += 1;
            continue;
        }
        run += 1;
        let ml = multiline(&c);
        let (dmin, dmax, t3, t2, nit) = (int(&c["dmin"]), int(&c["dmax"]), f(&c["t3"]), f(&c["t2"]), int(&c["nit"]));
        let (cut, sq) = (int(&c["cut"]) != 0, int(&c["sq"]) != 0);
        let mut cl = match c.get("gpar") {
            Some(g) => ComputeLine::with_parameters(&Vector::from_slice(1, &fs(g)), dmin, dmax, t3, t2, nit, cut, sq),
            None => ComputeLine::new(dmin, dmax, t3, t2, nit, cut, ParametrizationType::from_i32(int(&c["par"])), sq),
        };
        if int(&c["setc"]) != 0 {
            cl.set_constraints(Constraint::from_i32(int(&c["fc"])), Constraint::from_i32(int(&c["lc"])));
        }
        let r = cl.perform(&ml);
        if c.get("e").is_some() {
            assert!(r.is_err(), "case {n}: OCCT threw, Rust did not");
            errs += 1;
            continue;
        }
        if let Err(e) = r {
            panic!("case {n}: Rust error {e:?}, OCCT did not throw");
        }
        let mut chk = |what: &str, a: &[f64], b: &[f64]| {
            let before = agr.compared - agr.exact;
            agr.check_all(&format!("case {n} {what}"), a, b);
            if dbg && agr.compared - agr.exact > before {
                eprintln!("MISMATCH case {n} {what}");
            }
        };
        assert_eq!(cl.is_all_approximated() as i32, int(&c["all"]), "case {n} all");
        all += cl.is_all_approximated() as i32;
        if let Some(t) = cl.is_tolerance_reached() {
            assert_eq!(t as i32, int(&c["tr"]), "case {n} tr");
            tr_cmp += 1;
        }
        let nmc = cl.nb_multi_curves();
        assert_eq!(nmc, int(&c["nmc"]), "case {n} nmc");
        ints_ok += 2;
        let (mut poles, mut npol, mut err, mut plo, mut plen, mut pars) = (vec![], vec![], vec![], vec![], vec![], vec![]);
        for i in 1..=nmc {
            let v = cl.value(i).unwrap();
            poles.extend(flat(v));
            npol.push(v.nb_poles());
            let (e3, e2) = cl.error(i).unwrap();
            err.push(e3);
            err.push(e2);
            let (lo, p) = cl.parameters(i).unwrap();
            plo.push(*lo);
            plen.push(p.len() as i32);
            pars.extend_from_slice(p);
        }
        pieces += nmc;
        assert_eq!(npol, ints(&c["npol"]), "case {n} npol");
        assert_eq!(plo, ints(&c["plo"]), "case {n} plo");
        assert_eq!(plen, ints(&c["plen"]), "case {n} plen");
        ints_ok += 3 * nmc as u64;
        chk("poles", &poles, &fs(&c["poles"]));
        chk("err", &err, &fs(&c["err"]));
        chk("pars", &pars, &fs(&c["pars"]));
        if nmc >= 1 {
            let s = cl.spline_value().unwrap();
            chk("spoles", &flat(&s.curve), &fs(&c["spoles"]));
            chk("sknots", s.knots(), &fs(&c["sknots"]));
            assert_eq!(s.degree(), int(&c["sdeg"]), "case {n} sdeg");
            assert_eq!(s.multiplicities(), ints(&c["smults"]).as_slice(), "case {n} smults");
            ints_ok += 1 + s.multiplicities().len() as u64;
        }
    }
    println!(
        "compute_line: {run} run ({ub} OCCT-UB skipped), {errs} OCCT throws agreed, {all} all approximated, {pieces} Bezier pieces, tolreached compared in {tr_cmp}, {ints_ok} integers equal"
    );
    agr.assert_within("Approx_ComputeLine", 0);
}

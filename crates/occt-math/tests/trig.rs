//! math_TrigonometricFunctionRoots against OCCT 8.0.2 (goldens/math_trig.json, oracle/math_trig.cpp).

use occt_math::TrigonometricFunctionRoots;
use occt_testkit::{f, fs, golden, Agreement};

fn push(r: &mut Vec<f64>, t: &TrigonometricFunctionRoots) {
    r.push(if t.is_done() { 1.0 } else { 0.0 });
    r.push(if t.infinite_roots() { 1.0 } else { 0.0 });
    if t.is_done() && !t.infinite_roots() {
        let n = t.nb_solutions().unwrap();
        r.push(n as f64);
        for i in 1..=n {
            r.push(t.value(i).unwrap());
        }
    }
}

#[test]
fn trig_against_occt() {
    let mut ag = Agreement::default();
    for (n, c) in golden("math_trig").iter().enumerate() {
        let k = fs(&c["c"]);
        let (inf, sup) = (f(&c["inf"]), f(&c["sup"]));
        let pat = c["pat"].as_i64().unwrap();
        let mut r = vec![];
        push(&mut r, &TrigonometricFunctionRoots::new(k[0], k[1], k[2], k[3], k[4], inf, sup));
        if pat == 1 {
            push(&mut r, &TrigonometricFunctionRoots::new_de(k[3], k[4], inf, sup));
        }
        if pat == 3 {
            push(&mut r, &TrigonometricFunctionRoots::new_cde(k[2], k[3], k[4], inf, sup));
        }
        let o = fs(&c["r"]);
        if std::env::var("DEBUG_TRIG").is_ok() && r != o {
            eprintln!("case {n} pat {pat}: rust {r:?}\n  occt {o:?}");
        }
        ag.check_all(&format!("trig case {n}"), &r, &o);
    }
    ag.assert_within("TrigonometricFunctionRoots", 0);
}

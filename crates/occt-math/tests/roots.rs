//! Polynomial roots and one-variable solvers against OCCT 8.0.2 (goldens/math_roots.json, oracle/math_roots.cpp).
//! The call counts recorded next to each result compare the iteration path, not only where it ends.

use occt_math::*;
use occt_testkit::{f, fs, golden, Agreement};
use serde_json::Value;

fn eval(k: i32, p: f64, x: f64) -> (f64, f64) {
    match k {
        0 => (
            ((x - p) * (x - 1.0)) * (x + 2.0),
            (x - 1.0) * (x + 2.0) + (x - p) * (x + 2.0) + (x - p) * (x - 1.0),
        ),
        1 => (x.sin() - p * x, x.cos() - p),
        2 => (x.exp() - 3.0 - p, x.exp()),
        3 => ((x - p) * (x - p) * (x + 1.0), 2.0 * (x - p) * (x + 1.0) + (x - p) * (x - p)),
        4 => (x * x * x - p, 3.0 * x * x),
        5 => ((3.0 * x).cos() + 0.2 * x - p, -3.0 * (3.0 * x).sin() + 0.2),
        6 => ((x - p) * (x - p) - 1.0e-10, 2.0 * (x - p)),
        _ => (
            (5.0 * x).sin() * (-x * x).exp() - p,
            (5.0 * (5.0 * x).cos() - 2.0 * x * (5.0 * x).sin()) * (-x * x).exp(),
        ),
    }
}

struct F1 {
    k: i32,
    p: f64,
    nv: i32,
    nd: i32,
    nvs: i32,
    ns: i32,
}

impl Function for F1 {
    fn value(&mut self, x: f64, f: &mut f64) -> bool {
        *f = eval(self.k, self.p, x).0;
        self.nv += 1;
        true
    }
    fn get_state_number(&mut self) -> i32 {
        self.ns += 1;
        self.ns
    }
}
impl FunctionWithDerivative for F1 {
    fn derivative(&mut self, x: f64, d: &mut f64) -> bool {
        *d = eval(self.k, self.p, x).1;
        self.nd += 1;
        true
    }
    fn values(&mut self, x: f64, f: &mut f64, d: &mut f64) -> bool {
        (*f, *d) = eval(self.k, self.p, x);
        self.nvs += 1;
        true
    }
}
impl F1 {
    fn counts(&mut self, r: &mut Vec<f64>) {
        r.extend([self.nv as f64, self.nd as f64, self.nvs as f64, self.ns as f64]);
        self.nv = 0;
        self.nd = 0;
        self.nvs = 0;
        self.ns = 0;
    }
}

fn b(x: bool) -> f64 {
    if x {
        1.0
    } else {
        0.0
    }
}

fn poly_case(c: &Value) -> Vec<f64> {
    let cc = fs(&c["c"]);
    let pr = match cc.len() {
        5 => DirectPolynomialRoots::quartic(cc[0], cc[1], cc[2], cc[3], cc[4]),
        4 => DirectPolynomialRoots::cubic(cc[0], cc[1], cc[2], cc[3]),
        3 => DirectPolynomialRoots::quadratic(cc[0], cc[1], cc[2]),
        _ => DirectPolynomialRoots::linear(cc[0], cc[1]),
    };
    let mut r = vec![b(pr.is_done())];
    if pr.is_done() {
        r.push(b(pr.infinite_roots()));
        if !pr.infinite_roots() {
            r.push(pr.nb_solutions() as f64);
            for i in 1..=pr.nb_solutions() {
                r.push(pr.value(i).unwrap());
            }
        }
    }
    r
}

fn f1_case(c: &Value) -> Vec<f64> {
    let k = c["k"].as_i64().unwrap() as i32;
    let (p, guess, a, bb, tol) = (f(&c["p"]), f(&c["guess"]), f(&c["a"]), f(&c["b"]), f(&c["tol"]));
    let ns = c["ns"].as_i64().unwrap() as i32;
    let (epsx, epsf, epsnull, kk) = (f(&c["epsx"]), f(&c["epsf"]), f(&c["epsnull"]), f(&c["kk"]));
    let mut fun = F1 { k, p, nv: 0, nd: 0, nvs: 0, ns: 0 };
    let mut r = vec![];
    for bounded in [false, true] {
        let fr = if bounded {
            FunctionRoot::new_bounded(&mut fun, guess, tol, a, bb, 100)
        } else {
            FunctionRoot::new(&mut fun, guess, tol, 100)
        };
        r.push(b(fr.is_done()));
        if fr.is_done() {
            r.extend([
                fr.root().unwrap(),
                fr.derivative().unwrap(),
                fr.value().unwrap(),
                fr.nb_iterations().unwrap() as f64,
            ]);
        }
        fun.counts(&mut r);
    }
    {
        let mut bn = BissecNewton::new(tol);
        bn.perform(&mut fun, a, bb, 100);
        r.push(b(bn.is_done()));
        if bn.is_done() {
            r.extend([bn.root().unwrap(), bn.derivative().unwrap(), bn.value().unwrap()]);
        }
        fun.counts(&mut r);
    }
    {
        let br = BracketedRoot::new(&mut fun, a, bb, tol, 100, 1e-12);
        r.push(b(br.is_done()));
        if br.is_done() {
            r.extend([br.root().unwrap(), br.value().unwrap(), br.nb_iterations().unwrap() as f64]);
        }
        fun.counts(&mut r);
    }
    for bounded in [false, true] {
        let nr = if bounded {
            NewtonFunctionRoot::new_bounded(&mut fun, guess, tol, tol, a, bb, 100)
        } else {
            NewtonFunctionRoot::new(&mut fun, guess, tol, tol, 100)
        };
        r.push(b(nr.is_done()));
        if nr.is_done() {
            r.extend([
                nr.root().unwrap(),
                nr.derivative().unwrap(),
                nr.value().unwrap(),
                nr.nb_iterations().unwrap() as f64,
            ]);
        }
        fun.counts(&mut r);
    }
    {
        let fr = FunctionRoots::new(&mut fun, a, bb, ns, epsx, epsf, epsnull, kk);
        r.push(b(fr.is_done()));
        if fr.is_done() {
            let all_null = fr.is_all_null().unwrap();
            r.push(b(all_null));
            if !all_null {
                let n = fr.nb_solutions().unwrap();
                r.push(n as f64);
                for i in 1..=n {
                    r.push(fr.value(i).unwrap());
                    r.push(fr.state_number(i).unwrap() as f64);
                }
            }
        }
        fun.counts(&mut r);
    }
    {
        let bm = BracketMinimum::with_function(&mut fun, guess, guess + 0.25);
        r.push(b(bm.is_done()));
        if bm.is_done() {
            let (ax, bx, cx) = bm.values().unwrap();
            let (fa, fb, fc) = bm.function_values().unwrap();
            r.extend([ax, bx, cx, fa, fb, fc]);
            fun.counts(&mut r);
            let mut bmin = BrentMinimum::new(tol, 100, 1e-12);
            bmin.perform(&mut fun, ax, bx, cx);
            r.push(b(bmin.is_done()));
            if bmin.is_done() {
                r.extend([bmin.location().unwrap(), bmin.minimum().unwrap(), bmin.nb_iterations().unwrap() as f64]);
            }
            let mut bfb = BrentMinimum::with_fbx(tol, fb, 100, 1e-12);
            bfb.perform(&mut fun, ax, bx, cx);
            r.push(b(bfb.is_done()));
            if bfb.is_done() {
                r.extend([bfb.location().unwrap(), bfb.minimum().unwrap(), bfb.nb_iterations().unwrap() as f64]);
            }
        }
        fun.counts(&mut r);
        let mut lim = BracketMinimum::new(guess, guess + 0.25);
        lim.set_limits(a, bb);
        lim.perform(&mut fun);
        r.push(b(lim.is_done()));
        if lim.is_done() {
            let (ax, bx, cx) = lim.values().unwrap();
            let (fa, fb, fc) = lim.function_values().unwrap();
            r.extend([ax, bx, cx, fa, fb, fc]);
        }
        fun.counts(&mut r);
    }
    r
}

#[test]
fn roots_against_occt() {
    let g = golden("math_roots");
    let mut ag: std::collections::BTreeMap<&str, Agreement> = Default::default();
    for (n, c) in g.iter().enumerate() {
        let kind = c["kind"].as_str().unwrap();
        let r = match kind {
            "poly" => poly_case(c),
            "f1" => f1_case(c),
            _ => unreachable!(),
        };
        let o = fs(&c["r"]);
        if std::env::var("DEBUG_ROOTS").is_ok() {
            if let Some(p) = r.iter().zip(&o).position(|(x, y)| x.to_bits() != y.to_bits() && !(x.is_nan() && y.is_nan())) {
                eprintln!("{kind} case {n} (k={}): first diff at {p}: {} vs {}\n  rust {:?}\n  occt {:?}", c["k"], r[p], o[p], r, o);
            } else if r.len() != o.len() {
                eprintln!("{kind} case {n}: length {} vs {}\n  rust {:?}\n  occt {:?}", r.len(), o.len(), r, o);
            }
        }
        ag.entry(kind).or_default().check_all(&format!("{kind} case {n}"), &r, &o);
    }
    for (k, a) in &ag {
        a.assert_within(k, 0);
    }
}

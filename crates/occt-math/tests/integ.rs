//! Gauss/Kronrod tables and integrators against OCCT 8.0.2 (goldens/math_integ.json, oracle/math_integ.cpp).

use occt_math::*;
use occt_testkit::{f, fs, golden, Agreement};
use serde_json::Value;

fn pv(r: &mut Vec<f64>, v: &Vector) {
    r.extend_from_slice(v.as_slice());
}
fn b(x: bool) -> f64 {
    if x {
        1.0
    } else {
        0.0
    }
}
fn i(v: &Value) -> i32 {
    v.as_i64().unwrap() as i32
}

fn f1(k: i32, p: f64, x: f64) -> f64 {
    match k {
        0 => (p * x).exp(),
        1 => 1.0 / (1.0 + 25.0 * x * x),
        2 => x.abs().sqrt(),
        3 => (p * x).sin() * x * x,
        4 => (x + 3.0).ln(),
        _ => x * x * x * x * x - p * x * x + 1.0,
    }
}
struct F1 {
    k: i32,
    p: f64,
    n: i32,
}
impl Function for F1 {
    fn value(&mut self, x: f64, f: &mut f64) -> bool {
        *f = f1(self.k, self.p, x);
        self.n += 1;
        true
    }
}
struct Fm {
    nv: i32,
    p: f64,
    n: i32,
}
impl MultipleVarFunction for Fm {
    fn nb_variables(&self) -> i32 {
        self.nv
    }
    fn value(&mut self, xv: &Vector, f: &mut f64) -> bool {
        let (mut c, mut s) = (1.0, 0.0);
        for k in 0..self.nv {
            let x = xv[xv.lower() + k];
            c *= (x * (k as f64 + 1.0)).cos();
            s += x * x;
        }
        *f = c + self.p * s;
        self.n += 1;
        true
    }
}
struct FSet {
    p: f64,
    n: i32,
}
impl FunctionSet for FSet {
    fn nb_variables(&self) -> i32 {
        1
    }
    fn nb_equations(&self) -> i32 {
        3
    }
    fn value(&mut self, xv: &Vector, fv: &mut Vector) -> bool {
        let x = xv[xv.lower()];
        let l = fv.lower();
        fv[l] = x.sin();
        fv[l + 1] = x * x;
        fv[l + 2] = (self.p * x).exp();
        self.n += 1;
        true
    }
}

fn integ_case(c: &Value) -> Vec<f64> {
    let (k, order, nbp, maxit) = (i(&c["k"]), i(&c["order"]), i(&c["nbp"]), i(&c["maxit"]));
    let (p, a, bb, tol) = (f(&c["p"]), f(&c["a"]), f(&c["b"]), f(&c["tol"]));
    let mut fun = F1 { k, p, n: 0 };
    let mut r = vec![];
    {
        let gi = GaussSingleIntegration::new(&mut fun, a, bb, order);
        r.push(b(gi.is_done()));
        if gi.is_done() {
            r.push(gi.value().unwrap());
        }
        r.push(fun.n as f64);
        fun.n = 0;
    }
    {
        let gi = GaussSingleIntegration::with_tolerance(&mut fun, a, bb, 1 + order % 12, tol);
        r.push(b(gi.is_done()));
        if gi.is_done() {
            r.push(gi.value().unwrap());
        }
        r.push(fun.n as f64);
        fun.n = 0;
    }
    for adaptive in [false, true] {
        let ki = if adaptive {
            KronrodSingleIntegration::with_tolerance(&mut fun, a, bb, nbp, tol, maxit)
        } else {
            KronrodSingleIntegration::new(&mut fun, a, bb, nbp)
        };
        r.push(b(ki.is_done()));
        if ki.is_done() {
            r.extend([
                ki.value().unwrap(),
                ki.error_reached().unwrap(),
                ki.absolut_error().unwrap(),
                ki.order_reached().unwrap() as f64,
                ki.nb_iter_reached().unwrap() as f64,
            ]);
        }
        r.push(fun.n as f64);
        fun.n = 0;
    }
    r
}

#[test]
fn integ_against_occt() {
    let g = golden("math_integ");
    let mut ag: std::collections::BTreeMap<&str, Agreement> = Default::default();
    let mut t = 0;
    for (n, c) in g.iter().enumerate() {
        let kind = c["kind"].as_str().unwrap();
        let o = fs(&c["r"]);
        let r = match kind {
            "gauss" => {
                let idx = i(&c["n"]);
                let mut p = Vector::new(1, idx);
                let mut w = Vector::new(1, idx);
                let mut op = Vector::new(1, idx);
                let mut ow = Vector::new(1, idx);
                gauss_points(idx, &mut p);
                gauss_weights(idx, &mut w);
                let mut r = vec![];
                pv(&mut r, &p);
                pv(&mut r, &w);
                r.push(b(ordered_gauss_points_and_weights(idx, &mut op, &mut ow)));
                pv(&mut r, &op);
                pv(&mut r, &ow);
                r
            }
            "ogauss" => {
                let idx = i(&c["n"]);
                let mut op = Vector::new(1, idx);
                let mut ow = Vector::new(1, idx);
                let mut r = vec![b(ordered_gauss_points_and_weights(idx, &mut op, &mut ow))];
                pv(&mut r, &op);
                pv(&mut r, &ow);
                r
            }
            "kronrod" => {
                let idx = i(&c["n"]);
                let mut kp = Vector::new(1, idx);
                let mut kw = Vector::new(1, idx);
                let ok = kronrod_points_and_weights(idx, &mut kp, &mut kw);
                let mut r = vec![b(ok)];
                if ok {
                    pv(&mut r, &kp);
                    pv(&mut r, &kw);
                }
                r
            }
            "compute" => {
                let nn = i(&c["n"]);
                let cg = ComputeGaussPointsAndWeights::new(nn);
                let mut r = vec![b(cg.is_done())];
                if cg.is_done() {
                    pv(&mut r, &cg.points());
                    pv(&mut r, &cg.weights());
                }
                let ck = ComputeKronrodPointsAndWeights::new(nn);
                r.push(b(ck.is_done()));
                if ck.is_done() {
                    pv(&mut r, &ck.points());
                    pv(&mut r, &ck.weights());
                }
                r
            }
            "integ" => {
                let mut r = integ_case(c);
                let (order, p, a, bb) = (i(&c["order"]), f(&c["p"]), f(&c["a"]), f(&c["b"]));
                {
                    // nv = 1 + t % 3 with t the integrator case index, as in the oracle.
                    let nv = 1 + t % 3;
                    let mut m = Fm { nv, p, n: 0 };
                    let mut lo = Vector::new(1, nv);
                    let mut up = Vector::new(1, nv);
                    let mut ord = IntegerVector::new(1, nv);
                    for q in 1..=nv {
                        lo[q] = a - 0.1 * q as f64;
                        up[q] = bb + 0.2 * q as f64;
                        ord[q] = 1 + (order + 7 * q) % (if nv == 3 { 12 } else { 30 });
                    }
                    let mi = GaussMultipleIntegration::new(&mut m, &lo, &up, &ord);
                    r.push(b(mi.is_done()));
                    if mi.is_done() {
                        r.push(mi.value().unwrap());
                    }
                    r.push(m.n as f64);
                }
                {
                    let mut s = FSet { p, n: 0 };
                    let lo = Vector::with_value(1, 1, a);
                    let up = Vector::with_value(1, 1, bb);
                    let ord = IntegerVector::with_value(1, 1, order.min(61));
                    let si = GaussSetIntegration::new(&mut s, &lo, &up, &ord).unwrap();
                    r.push(b(si.is_done()));
                    if si.is_done() {
                        pv(&mut r, si.value().unwrap());
                    }
                    r.push(s.n as f64);
                }
                t += 1;
                r
            }
            _ => unreachable!(),
        };
        if std::env::var("DEBUG_INTEG").is_ok() {
            if let Some(p) = r.iter().zip(&o).position(|(x, y)| x.to_bits() != y.to_bits() && !(x.is_nan() && y.is_nan())) {
                eprintln!("{kind} case {n} n={}: first diff at {p}: {} vs {} (len {} vs {})", c["n"], r[p], o[p], r.len(), o.len());
            } else if r.len() != o.len() {
                eprintln!("{kind} case {n}: length {} vs {}", r.len(), o.len());
            }
        }
        ag.entry(kind).or_default().check_all(&format!("{kind} case {n}"), &r, &o);
    }
    for (k, a) in &ag {
        a.assert_within(k, 0);
    }
}

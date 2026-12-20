//! Systems and multi-variable minimisation against OCCT 8.0.2 (goldens/math_min.json, oracle/math_min.cpp).
//! Call counts next to each result compare the iteration path.

use occt_math::*;
use occt_testkit::{f, fs, golden, Agreement};
use serde_json::Value;

fn pv(r: &mut Vec<f64>, v: &Vector) {
    r.extend_from_slice(v.as_slice());
}
fn pm(r: &mut Vec<f64>, m: &Matrix) {
    r.extend_from_slice(m.as_slice());
}
fn b(x: bool) -> f64 {
    if x {
        1.0
    } else {
        0.0
    }
}

const SET_NV: [i32; 6] = [2, 3, 2, 2, 2, 2];
const SET_NE: [i32; 6] = [2, 3, 3, 1, 2, 2];

fn set_eval(k: usize, p: f64, xv: &Vector, fv: &mut Vector, d: &mut Matrix) {
    let (l, fl, dr, dc) = (xv.lower(), fv.lower(), d.lower_row(), d.lower_col());
    let (x, y) = (xv[l], xv[l + 1]);
    match k {
        0 => {
            fv[fl] = x * x + y * y - p;
            fv[fl + 1] = x.exp() + y - 1.0;
            d[(dr, dc)] = 2.0 * x;
            d[(dr, dc + 1)] = 2.0 * y;
            d[(dr + 1, dc)] = x.exp();
            d[(dr + 1, dc + 1)] = 1.0;
        }
        1 => {
            let z = xv[l + 2];
            fv[fl] = x + y + z - p;
            fv[fl + 1] = x * y - 1.0;
            fv[fl + 2] = x * x - z;
            d[(dr, dc)] = 1.0;
            d[(dr, dc + 1)] = 1.0;
            d[(dr, dc + 2)] = 1.0;
            d[(dr + 1, dc)] = y;
            d[(dr + 1, dc + 1)] = x;
            d[(dr + 1, dc + 2)] = 0.0;
            d[(dr + 2, dc)] = 2.0 * x;
            d[(dr + 2, dc + 1)] = 0.0;
            d[(dr + 2, dc + 2)] = -1.0;
        }
        2 => {
            fv[fl] = x * x + y * y - 1.0;
            fv[fl + 1] = x - y;
            fv[fl + 2] = x + y - p;
            d[(dr, dc)] = 2.0 * x;
            d[(dr, dc + 1)] = 2.0 * y;
            d[(dr + 1, dc)] = 1.0;
            d[(dr + 1, dc + 1)] = -1.0;
            d[(dr + 2, dc)] = 1.0;
            d[(dr + 2, dc + 1)] = 1.0;
        }
        3 => {
            fv[fl] = x * x + y * y - p;
            d[(dr, dc)] = 2.0 * x;
            d[(dr, dc + 1)] = 2.0 * y;
        }
        4 => {
            fv[fl] = 10.0 * (y - x * x);
            fv[fl + 1] = 1.0 - x;
            d[(dr, dc)] = -20.0 * x;
            d[(dr, dc + 1)] = 10.0;
            d[(dr + 1, dc)] = -1.0;
            d[(dr + 1, dc + 1)] = 0.0;
        }
        _ => {
            fv[fl] = (x - p) * (x - p);
            fv[fl + 1] = y - x;
            d[(dr, dc)] = 2.0 * (x - p);
            d[(dr, dc + 1)] = 0.0;
            d[(dr + 1, dc)] = -1.0;
            d[(dr + 1, dc + 1)] = 1.0;
        }
    }
}

struct Fs {
    k: usize,
    p: f64,
    c: [i32; 4],
}
impl FunctionSet for Fs {
    fn nb_variables(&self) -> i32 {
        SET_NV[self.k]
    }
    fn nb_equations(&self) -> i32 {
        SET_NE[self.k]
    }
    fn value(&mut self, x: &Vector, f: &mut Vector) -> bool {
        let mut d = Matrix::new(1, SET_NE[self.k], 1, SET_NV[self.k]);
        set_eval(self.k, self.p, x, f, &mut d);
        self.c[0] += 1;
        true
    }
    fn get_state_number(&mut self) -> i32 {
        self.c[3] += 1;
        self.c[3]
    }
}
impl FunctionSetWithDerivatives for Fs {
    fn derivatives(&mut self, x: &Vector, d: &mut Matrix) -> bool {
        let mut f = Vector::new(1, SET_NE[self.k]);
        set_eval(self.k, self.p, x, &mut f, d);
        self.c[1] += 1;
        true
    }
    fn values(&mut self, x: &Vector, f: &mut Vector, d: &mut Matrix) -> bool {
        set_eval(self.k, self.p, x, f, d);
        self.c[2] += 1;
        true
    }
}

fn min_eval(k: i32, n: i32, p: f64, xv: &Vector, f: &mut f64, g: &mut Vector, h: &mut Matrix) {
    let (l, gl, hr, hc) = (xv.lower(), g.lower(), h.lower_row(), h.lower_col());
    h.init(0.0);
    g.init(0.0);
    match k {
        0 => {
            *f = 0.0;
            for i in 0..n - 1 {
                let (xi, xj) = (xv[l + i], xv[l + i + 1]);
                let (a, bb) = (xj - xi * xi, 1.0 - xi);
                *f += 100.0 * a * a + bb * bb;
                g[gl + i] += -400.0 * a * xi - 2.0 * bb;
                g[gl + i + 1] += 200.0 * a;
                h[(hr + i, hc + i)] += 1200.0 * xi * xi - 400.0 * xj + 2.0;
                h[(hr + i, hc + i + 1)] += -400.0 * xi;
                h[(hr + i + 1, hc + i)] += -400.0 * xi;
                h[(hr + i + 1, hc + i + 1)] += 200.0;
            }
        }
        1 => {
            *f = 0.5 * xv[l] * xv[l + 1];
            g[gl] = 0.5 * xv[l + 1];
            g[gl + 1] = 0.5 * xv[l];
            h[(hr, hc + 1)] = 0.5;
            h[(hr + 1, hc)] = 0.5;
            for i in 0..n {
                let d = xv[l + i] - p;
                *f += (i as f64 + 1.0) * d * d;
                g[gl + i] += 2.0 * (i as f64 + 1.0) * d;
                h[(hr + i, hc + i)] += 2.0 * (i as f64 + 1.0);
            }
        }
        2 => {
            let (x, y) = (xv[l], xv[l + 1]);
            let (a, bb) = (x * x + y - 11.0, x + y * y - 7.0);
            *f = a * a + bb * bb;
            g[gl] = 4.0 * a * x + 2.0 * bb;
            g[gl + 1] = 2.0 * a + 4.0 * bb * y;
            h[(hr, hc)] = 12.0 * x * x + 4.0 * y - 42.0;
            h[(hr, hc + 1)] = 4.0 * x + 4.0 * y;
            h[(hr + 1, hc)] = 4.0 * x + 4.0 * y;
            h[(hr + 1, hc + 1)] = 4.0 * x + 12.0 * y * y - 26.0;
        }
        _ => {
            let (x, y) = (xv[l], xv[l + 1]);
            *f = x * x * x * x - 2.0 * x * x + y * y + p * x;
            g[gl] = 4.0 * x * x * x - 4.0 * x + p;
            g[gl + 1] = 2.0 * y;
            h[(hr, hc)] = 12.0 * x * x - 4.0;
            h[(hr + 1, hc + 1)] = 2.0;
        }
    }
}

struct Mf {
    k: i32,
    n: i32,
    p: f64,
    c: [i32; 5],
}
impl MultipleVarFunction for Mf {
    fn nb_variables(&self) -> i32 {
        self.n
    }
    fn value(&mut self, x: &Vector, f: &mut f64) -> bool {
        let mut g = Vector::new(1, self.n);
        let mut h = Matrix::new(1, self.n, 1, self.n);
        min_eval(self.k, self.n, self.p, x, f, &mut g, &mut h);
        self.c[0] += 1;
        true
    }
    fn get_state_number(&mut self) -> i32 {
        self.c[4] += 1;
        self.c[4]
    }
}
impl MultipleVarFunctionWithGradient for Mf {
    fn gradient(&mut self, x: &Vector, g: &mut Vector) -> bool {
        let mut f = 0.0;
        let mut h = Matrix::new(1, self.n, 1, self.n);
        min_eval(self.k, self.n, self.p, x, &mut f, g, &mut h);
        self.c[1] += 1;
        true
    }
    fn values(&mut self, x: &Vector, f: &mut f64, g: &mut Vector) -> bool {
        let mut h = Matrix::new(1, self.n, 1, self.n);
        min_eval(self.k, self.n, self.p, x, f, g, &mut h);
        self.c[2] += 1;
        true
    }
}
impl MultipleVarFunctionWithHessian for Mf {
    fn values_hessian(&mut self, x: &Vector, f: &mut f64, g: &mut Vector, h: &mut Matrix) -> bool {
        min_eval(self.k, self.n, self.p, x, f, g, h);
        self.c[3] += 1;
        true
    }
}

fn counts<const N: usize>(c: &mut [i32; N], r: &mut Vec<f64>) {
    r.extend(c.iter().map(|&v| v as f64));
    *c = [0; N];
}

fn set_case(c: &Value) -> Vec<f64> {
    let k = c["k"].as_u64().unwrap() as usize;
    let p = f(&c["p"]);
    let (nv, ne) = (SET_NV[k], SET_NE[k]);
    let start = Vector::from_slice(1, &fs(&c["start"]));
    let inf = Vector::from_slice(1, &fs(&c["inf"]));
    let sup = Vector::from_slice(1, &fs(&c["sup"]));
    let tol = Vector::with_value(1, nv, 1e-10);
    let mut fun = Fs { k, p, c: [0; 4] };
    let mut r = vec![];
    for mode in 0..3 {
        let mut sr = FunctionSetRoot::with_tolerance(&fun, &tol, 100);
        match mode {
            0 => sr.perform(&mut fun, &start, false),
            1 => sr.perform_bounded(&mut fun, &start, &inf, &sup, false),
            _ => sr.perform_bounded(&mut fun, &start, &inf, &sup, true),
        }
        r.push(b(sr.is_done()));
        r.push(b(sr.is_divergent()));
        if sr.is_done() {
            pv(&mut r, sr.root().unwrap());
            r.push(sr.nb_iterations().unwrap() as f64);
            r.push(sr.state_number().unwrap() as f64);
            pv(&mut r, sr.function_set_errors().unwrap());
            pm(&mut r, sr.derivative().unwrap());
        }
        counts(&mut fun.c, &mut r);
    }
    if nv == ne {
        for mode in 0..2 {
            let mut nr = NewtonFunctionSetRoot::with_tolerance(&fun, &tol, 1e-10, 100);
            if mode == 0 {
                nr.perform(&mut fun, &start);
            } else {
                nr.perform_bounded(&mut fun, &start, &inf, &sup);
            }
            r.push(b(nr.is_done()));
            if nr.is_done() {
                pv(&mut r, nr.root().unwrap());
                r.push(nr.nb_iterations().unwrap() as f64);
                pv(&mut r, nr.function_set_errors().unwrap());
                pm(&mut r, nr.derivative().unwrap());
            }
            counts(&mut fun.c, &mut r);
        }
    }
    r
}

fn min_case(c: &Value) -> Vec<f64> {
    let k = c["k"].as_i64().unwrap() as i32;
    let n = c["n"].as_i64().unwrap() as i32;
    let p = f(&c["p"]);
    let start = Vector::from_slice(1, &fs(&c["start"]));
    let left = Vector::from_slice(1, &fs(&c["left"]));
    let right = Vector::from_slice(1, &fs(&c["right"]));
    let mut fun = Mf { k, n, p, c: [0; 5] };
    let mut r = vec![];
    {
        let mut dirs = Matrix::with_value(1, n, 1, n, 0.0);
        dirs.set_diag(1.0).unwrap();
        let mut pw = Powell::new(&fun, 1e-10, 200, 1e-12);
        pw.perform(&mut fun, &start, &dirs);
        r.push(b(pw.is_done()));
        if pw.is_done() {
            pv(&mut r, pw.location().unwrap());
            r.push(pw.minimum().unwrap());
            r.push(pw.nb_iterations().unwrap() as f64);
        }
        counts(&mut fun.c, &mut r);
    }
    for bounded in [false, true] {
        let mut bf = Bfgs::new(n, 1e-8, 200, 1e-12);
        if bounded {
            bf.set_boundary(&left, &right);
        }
        bf.perform(&mut fun, &start);
        r.push(b(bf.is_done()));
        if bf.is_done() {
            pv(&mut r, bf.location().unwrap());
            r.push(bf.minimum().unwrap());
            pv(&mut r, bf.gradient().unwrap());
            r.push(bf.nb_iterations().unwrap() as f64);
        }
        counts(&mut fun.c, &mut r);
    }
    {
        let mut fr = Frpr::new(&fun, 1e-10, 200, 1e-12);
        fr.perform(&mut fun, &start);
        r.push(b(fr.is_done()));
        if fr.is_done() {
            pv(&mut r, fr.location().unwrap());
            r.push(fr.minimum().unwrap());
            pv(&mut r, fr.gradient().unwrap());
            r.push(fr.nb_iterations().unwrap() as f64);
        }
        counts(&mut fun.c, &mut r);
    }
    for mode in 0..3 {
        let mut nm = NewtonMinimum::new(&fun, 1e-7, 40, 1e-6, mode != 2);
        if mode == 1 {
            nm.set_boundary(&left, &right);
        }
        nm.perform(&mut fun, &start);
        r.push(b(nm.is_done()));
        r.push(nm.status() as i32 as f64);
        if nm.is_done() {
            pv(&mut r, nm.location().unwrap());
            r.push(nm.minimum().unwrap());
            pv(&mut r, nm.gradient().unwrap());
            r.push(nm.nb_iterations().unwrap() as f64);
        }
        counts(&mut fun.c, &mut r);
    }
    r
}

#[test]
fn min_against_occt() {
    let g = golden("math_min");
    let mut ag: std::collections::BTreeMap<&str, Agreement> = Default::default();
    for (n, c) in g.iter().enumerate() {
        let kind = c["kind"].as_str().unwrap();
        let r = match kind {
            "set" => set_case(c),
            "min" => min_case(c),
            _ => unreachable!(),
        };
        let o = fs(&c["r"]);
        if std::env::var("DEBUG_MIN").is_ok() {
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

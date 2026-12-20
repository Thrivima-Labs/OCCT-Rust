//! Vectors, matrices and linear algebra against OCCT 8.0.2 (goldens/math_linalg.json, oracle/math_linalg.cpp).
//! Each case carries its inputs; the results are pushed in the oracle's order and compared as one list.

use occt_math::*;
use occt_testkit::{f, fs, golden, Agreement};
use serde_json::Value;

fn i(v: &Value) -> i32 {
    v.as_i64().unwrap() as i32
}
fn b(x: bool) -> f64 {
    if x {
        1.0
    } else {
        0.0
    }
}
fn pv(r: &mut Vec<f64>, v: &Vector) {
    r.extend_from_slice(v.as_slice());
}
fn pm(r: &mut Vec<f64>, m: &Matrix) {
    r.extend_from_slice(m.as_slice());
}

/// The oracle's `square`: only used for its kind = 0 extra operand, which the golden carries anyway.
fn mat(lr: i32, lc: i32, n: usize, m: usize, v: &[f64]) -> Matrix {
    Matrix::from_rows(lr, lc, n, m, v)
}

fn vec_case(c: &Value) -> Vec<f64> {
    let (l1, l2) = (i(&c["l1"]), i(&c["l2"]));
    let a = Vector::from_slice(l1, &fs(&c["a"]));
    let bv = Vector::from_slice(l2, &fs(&c["b"]));
    let s = f(&c["s"]);
    let mut r = vec![a.norm(), a.norm2(), a.max() as f64, a.min() as f64];
    pv(&mut r, &a.normalized().unwrap());
    match a.inverse() {
        Ok(v) => {
            r.push(1.0);
            pv(&mut r, &v);
        }
        Err(_) => r.push(0.0),
    }
    pv(&mut r, &a.multiplied(s));
    pv(&mut r, &a.divided(s).unwrap());
    pv(&mut r, &a.added(&bv));
    pv(&mut r, &a.subtracted(&bv));
    r.push(a.dot(&bv));
    pv(&mut r, &a.opposite());
    let mut c2 = a.clone();
    c2.add(&bv);
    c2.multiply(s);
    c2.subtract(&a);
    c2.divide(1.7).unwrap();
    pv(&mut r, &c2);
    c2.set(l1, l1, &bv.slice(l2, l2).unwrap()).unwrap();
    pv(&mut r, &c2);
    r
}

thread_local!(static MARKS: std::cell::RefCell<Vec<(usize, &'static str)>> = Default::default());
fn mark(r: &[f64], s: &'static str) {
    MARKS.with(|m| m.borrow_mut().push((r.len(), s)));
}

fn square_case(c: &Value) -> Vec<f64> {
    let n = i(&c["n"]);
    let nu = n as usize;
    let (lr, lc, lb, kind) = (i(&c["lr"]), i(&c["lc"]), i(&c["lb"]), i(&c["type"]));
    let a = mat(lr, lc, nu, nu, &fs(&c["a"]));
    let bm = mat(lc, lr, nu, nu, &fs(&c["bm"]));
    let bv = Vector::from_slice(lb, &fs(&c["b"]));
    let mut r = vec![];
    pm(&mut r, &a.multiplied_mat(&bm));
    pm(&mut r, &a.t_multiply(&a));
    pm(&mut r, &a.transposed());
    pm(&mut r, &a.added(&a));
    pm(&mut r, &a.subtracted(&a.multiplied(0.5)));
    pv(&mut r, &a.multiplied_vec(&bv));
    pv(&mut r, &bv.multiplied_mat(&a.transposed()));
    {
        let mut p = Matrix::new(lr, lr + n - 1, lr, lr + n - 1);
        p.set_mul(&a, &bm);
        pm(&mut r, &p);
    }
    {
        let mut v = Vector::new(1, n);
        v.set_mat_vec(&a, &bv);
        pv(&mut r, &v);
        v.set_tmat_vec(&a, &bv);
        pv(&mut r, &v);
        v.set_vec_mat(&bv, &a.transposed());
        pv(&mut r, &v);
    }
    mark(&r, "ops");
    r.push(a.determinant());
    match a.inverse() {
        Ok(inv) => {
            pm(&mut r, &inv);
            r.push(1.0);
        }
        Err(_) => r.push(0.0),
    }
    mark(&r, "inverse");
    let ga = Gauss::new(&a, 1.0e-20).unwrap();
    r.push(b(ga.is_done()));
    if ga.is_done() {
        let mut x = Vector::new(lc, lc + n - 1);
        ga.solve(&bv, &mut x).unwrap();
        pv(&mut r, &x);
        r.push(ga.determinant().unwrap());
        let mut inv = Matrix::new(lc, lc + n - 1, lr, lr + n - 1);
        ga.invert(&mut inv).unwrap();
        pm(&mut r, &inv);
    }
    mark(&r, "gauss");
    let mut sv = Svd::new(&a);
    r.push(b(sv.is_done()));
    if sv.is_done() {
        let mut x = Vector::new(1, n);
        sv.solve(&bv, &mut x, 1.0e-6).unwrap();
        pv(&mut r, &x);
        let mut pi = Matrix::new(1, n, 1, n);
        sv.pseudo_inverse(&mut pi, 1.0e-6).unwrap();
        pm(&mut r, &pi);
    }
    mark(&r, "svd");
    let mut sym = a.t_multiply(&a);
    for k in 0..n {
        let (rr, cc) = (sym.lower_row() + k, sym.lower_col() + k);
        sym[(rr, cc)] += if kind == 3 { 0.0 } else { 1.0 };
    }
    let cr = Crout::new(&sym, 1.0e-20).unwrap();
    r.push(b(cr.is_done()));
    if cr.is_done() {
        let mut x = Vector::new(1, n);
        cr.solve(&bv, &mut x).unwrap();
        pv(&mut r, &x);
        r.push(cr.determinant().unwrap());
        // Lower triangle only: OCCT leaves the upper one uninitialised.
        let ci = cr.inverse().unwrap();
        for i2 in 0..n {
            for j2 in 0..=i2 {
                r.push(ci[(ci.lower_row() + i2, ci.lower_col() + j2)]);
            }
        }
    }
    mark(&r, "crout");
    let jc = Jacobi::new(&sym).unwrap();
    r.push(b(jc.is_done()));
    if jc.is_done() {
        pv(&mut r, jc.values().unwrap());
        pm(&mut r, jc.vectors().unwrap());
    }
    mark(&r, "jacobi");
    let hh = Householder::new_vec(&a, &bv, 1.0e-20).unwrap();
    r.push(b(hh.is_done()));
    if hh.is_done() {
        pv(&mut r, &hh.value(1).unwrap());
    }
    mark(&r, "householder");
    let gl = GaussLeastSquare::new(&a, 1.0e-20);
    r.push(b(gl.is_done()));
    if gl.is_done() {
        let mut x = Vector::new(1, n);
        gl.solve(&bv, &mut x).unwrap();
        pv(&mut r, &x);
    }
    r
}

fn rect_case(c: &Value) -> Vec<f64> {
    let (m, n, lr, lc) = (i(&c["m"]), i(&c["n"]), i(&c["lr"]), i(&c["lc"]));
    let a = mat(lr, lc, m as usize, n as usize, &fs(&c["a"]));
    let bv = Vector::from_slice(1, &fs(&c["b"]));
    let bb = mat(1, 1, m as usize, 2, &fs(&c["bb"]));
    let mut r = vec![];
    let mut sv = Svd::new(&a);
    r.push(b(sv.is_done()));
    if sv.is_done() {
        let mut x = Vector::new(1, n);
        sv.solve(&bv, &mut x, 1.0e-6).unwrap();
        pv(&mut r, &x);
        let mut pi = Matrix::new(1, n, 1, m);
        sv.pseudo_inverse(&mut pi, 1.0e-6).unwrap();
        pm(&mut r, &pi);
    }
    if m >= n {
        let hh = Householder::new_vec(&a, &bv, 1.0e-20).unwrap();
        r.push(b(hh.is_done()));
        if hh.is_done() {
            pv(&mut r, &hh.value(1).unwrap());
        }
        let mut a1 = a.clone();
        a1.set_lower_col(1);
        let hm = Householder::new(&a1, &bb, 1.0e-20).unwrap();
        r.push(b(hm.is_done()));
        if hm.is_done() {
            pm(&mut r, hm.all_values().unwrap());
        }
        let gl = GaussLeastSquare::new(&a, 1.0e-20);
        r.push(b(gl.is_done()));
        if gl.is_done() {
            let mut x = Vector::new(1, n);
            gl.solve(&bv, &mut x).unwrap();
            pv(&mut r, &x);
        }
    }
    r
}

fn ops_case(c: &Value) -> Vec<f64> {
    let n = i(&c["n"]);
    let nu = n as usize;
    let (lr, lc, lb) = (i(&c["lr"]), i(&c["lc"]), i(&c["lb"]));
    let s = f(&c["s"]);
    let a = mat(lr, lc, nu, nu, &fs(&c["a"]));
    let bm = mat(lr, lc, nu, nu, &fs(&c["bm"]));
    let v = Vector::from_slice(lb, &fs(&c["v"]));
    let w = Vector::from_slice(lb, &fs(&c["w"]));
    let mut r = vec![];
    {
        let mut m = a.clone();
        m.divide(s).unwrap();
        pm(&mut r, &m);
    }
    pm(&mut r, &a.divided(s).unwrap());
    pm(&mut r, &a.opposite());
    pm(&mut r, &a.t_multiplied(s));
    {
        let mut m = a.clone();
        m.multiply(s);
        m.add(&bm);
        m.subtract(&a);
        pm(&mut r, &m);
    }
    {
        let mut m = a.clone();
        let mut sub = Matrix::new(1, n - 1, 1, n - 1);
        for p in 1..n {
            for q in 1..n {
                sub[(p, q)] = bm[(lr + p - 1, lc + q - 1)];
            }
        }
        m.set(lr + 1, lr + n - 1, lc, lc + n - 2, &sub).unwrap();
        pm(&mut r, &m);
    }
    {
        let mut m = a.clone();
        r.push(b(m.set_diag(s).is_ok()));
        pm(&mut r, &m);
        if m.transpose().is_ok() {
            r.extend([1.0, m.lower_row() as f64, m.lower_col() as f64]);
            pm(&mut r, &m);
        } else {
            r.push(0.0);
        }
    }
    {
        let mut m = a.clone();
        m.invert().unwrap();
        pm(&mut r, &m);
    }
    {
        let mut m = a.clone();
        m.multiply_mat(&bm);
        pm(&mut r, &m);
    }
    {
        let mut m = Matrix::new(lr, lr + n - 1, lc, lc + n - 1);
        m.set_t_mul(&a, &bm);
        pm(&mut r, &m);
    }
    {
        let mut m = a.clone();
        m.set_row(lr, &v);
        m.set_col(lc + n - 1, &w);
        pm(&mut r, &m);
        pv(&mut r, &m.row(lr + 1));
        pv(&mut r, &m.col(lc));
        m.swap_row(lr, lr + n - 1);
        m.swap_col(lc, lc + 1);
        pm(&mut r, &m);
    }
    {
        let vr = Vector::from_slice(lr, v.as_slice());
        let wc = Vector::from_slice(lc, w.as_slice());
        let mut m = Matrix::new(lr, lr + n - 1, lc, lc + n - 1);
        m.set_outer(&vr, &wc);
        pm(&mut r, &m);
        m.set_added(&a, &bm);
        pm(&mut r, &m);
        m.set_subtracted(&a, &bm);
        pm(&mut r, &m);
    }
    {
        let mut u = v.clone();
        r.push(b(u.invert().is_ok()));
        pv(&mut r, &u);
        pv(&mut r, &v.t_multiplied(s));
        u.set_vec_tmat(&w, &a);
        pv(&mut r, &u);
        u.set_added(&v, &w);
        pv(&mut r, &u);
        u.set_subtracted(&v, &w);
        pv(&mut r, &u);
        u.set_scaled(s, &w);
        pv(&mut r, &u);
        u.normalize().unwrap();
        pv(&mut r, &u);
    }
    {
        let mut bb = Matrix::new(1, n, 1, 2);
        for p in 1..=n {
            bb[(p, 1)] = v[lb + p - 1];
            bb[(p, 2)] = w[lb + p - 1];
        }
        let h = Householder::new_block(&a, &bb, lr, lr + n - 1, lc + 1, lc + n - 1, 1.0e-20).unwrap();
        r.push(b(h.is_done()));
        if h.is_done() {
            pm(&mut r, h.all_values().unwrap());
        }
    }
    r
}

fn skyline_case(c: &Value) -> Vec<f64> {
    let h = fs(&c["h"]);
    let mut pos = 0;
    let ix: Vec<i32> = h
        .iter()
        .map(|&x| {
            pos += x as i32;
            pos
        })
        .collect();
    let ix = IntegerVector::from_slice(1, &ix);
    let mut a = Vector::from_slice(1, &fs(&c["a"]));
    let mut bv = Vector::from_slice(1, &fs(&c["b"]));
    let mut r = vec![recipes::dactcl_decompose(&mut a, &ix, 1e-20) as f64];
    pv(&mut r, &a);
    r.push(recipes::dactcl_solve(&a, &mut bv, &ix, 1e-20) as f64);
    pv(&mut r, &bv);
    r
}

fn tridiag_case(c: &Value) -> Vec<f64> {
    let (d, e) = (fs(&c["d"]), fs(&c["e"]));
    let es = EigenValuesSearcher::new(&d, &e);
    let mut r = vec![b(es.is_done())];
    if es.is_done() {
        for k in 1..=d.len() as i32 {
            r.push(es.eigen_value(k));
            pv(&mut r, &es.eigen_vector(k));
        }
    }
    r
}

#[test]
fn linalg_against_occt() {
    let g = golden("math_linalg");
    let mut ag: std::collections::BTreeMap<&str, Agreement> = Default::default();
    for (k, c) in g.iter().enumerate() {
        let kind = c["kind"].as_str().unwrap();
        let r = match kind {
            "vec" => vec_case(c),
            "square" => square_case(c),
            "rect" => rect_case(c),
            "tridiag" => tridiag_case(c),
            "ops" => ops_case(c),
            "skyline" => skyline_case(c),
            _ => unreachable!(),
        };
        if std::env::var("DEBUG_LINALG").is_ok() {
            let o = fs(&c["r"]);
            if let Some(p) = r.iter().zip(&o).position(|(x, y)| x.to_bits() != y.to_bits() && !(x.is_nan() && y.is_nan())) {
                let marks = MARKS.with(|m| m.borrow().clone());
                let sec = marks.iter().find(|(at, _)| p < *at).map(|m| m.1).unwrap_or("gls");
                eprintln!("{kind} case {k} n={} type={}: first diff at {p} in {sec}: {} vs {}", c["n"], c["type"], r[p], o[p]);
            }
        }
        MARKS.with(|m| m.borrow_mut().clear());
        ag.entry(kind).or_default().check_all(&format!("{kind} case {k}"), &r, &fs(&c["r"]));
    }
    for (k, a) in &ag {
        a.assert_within(k, 0);
    }
}

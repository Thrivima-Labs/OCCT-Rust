//! PLib_JacobiPolynomial, PLib_HermitJacobi, PLib::HermiteCoefficients against goldens/approx2_plib.json.
mod common;
use common::*;
use occt_approx2::plib_hermit_jacobi::{hermite_coefficients, HermitJacobi};
use occt_approx2::plib_jacobi::JacobiPolynomial;
use occt_geom::Shape;

#[test]
fn plib_matches_occt() {
    let cases = golden("approx2_plib");
    let ords = [Shape::C0, Shape::C1, Shape::C2];
    let mut ag = Agreement::default();
    let mut fails = Vec::new();
    let mut thrown = 0;
    for (ci, c) in cases.iter().enumerate() {
        let q = c["q"].as_str().unwrap();
        let i = ints(&c["i"]);
        let a = fs(&c["a"]);
        let what = format!("case {ci} {q} {i:?}");
        let x = c.get("x").is_some();
        let occt = if x { Vec::new() } else { fs(&c["v"]) };
        let mut threw = |r: bool| {
            if r != x {
                fails.push(format!("{what}: threw rust {r} occt {x}"));
            } else if r {
                thrown += 1;
            }
        };
        if q == "hcf" {
            let (fo, lo) = (i[0], i[1]);
            if fo + lo + 2 < 1 {
                continue;
            }
            let m = hermite_coefficients(a[0], a[1], fo, lo).unwrap();
            let mut v = vec![if m.is_some() { 1.0 } else { 0.0 }];
            if let Some(m) = m {
                let n = fo + lo + 2;
                for r in 1..=n {
                    for c in 1..=n {
                        v.push(m[(r, c)]);
                    }
                }
            }
            ag.check_all(&what, &v, &occt);
            continue;
        }
        let (niv, w) = (i[0] as usize, i[1]);
        let j = JacobiPolynomial::new(w, ords[niv]);
        if q == "jnew" {
            threw(j.is_err());
            if let Ok(j) = j {
                ag.check_all(&what, &[j.work_degree() as f64, j.niv_constr() as f64], &occt);
            }
            continue;
        }
        let j = j.unwrap();
        let h = HermitJacobi::new(w, ords[niv]).unwrap();
        let deg = j.degree();
        match q {
            "jpts" => {
                let p = j.points(i[2]);
                threw(p.is_err());
                if let Ok(p) = p {
                    ag.check_all(&what, &p, &occt);
                }
            }
            "jwts" => ag.check_all(&what, &j.weights(i[2]), &occt),
            "jmax" => {
                let mut t = vec![0.0; deg as usize + 1];
                j.max_value(&mut t);
                ag.check_all(&what, &t, &occt);
            }
            "jerr" | "herr" => {
                let (dim, nd, md) = (i[2], i[3], i[4]);
                let tol = occt[4];
                let v = if q == "jerr" {
                    let (newd, merr) = j.reduce_degree(dim, md, tol, &a);
                    vec![j.max_error(dim, &a, nd), j.average_error(dim, &a, nd), newd as f64, merr, tol]
                } else {
                    let (newd, merr) = h.reduce_degree(dim, md, tol, &a);
                    vec![h.max_error(dim, &a, nd), h.average_error(dim, &a, nd), newd as f64, merr, tol]
                };
                ag.check_all(&what, &v, &occt);
            }
            "jcoef" | "hcoef" => {
                let (dim, td) = (i[2], i[3]);
                let mut out = vec![0.0; ((td + 1) * dim) as usize];
                if q == "jcoef" {
                    j.to_coefficients(dim, td, &a, &mut out);
                } else {
                    h.to_coefficients(dim, td, &a, &mut out);
                }
                ag.check_all(&what, &out, &occt);
            }
            "jd" | "hd" => {
                let nder = i[2];
                let n = if q == "jd" { deg as usize + 1 } else { w as usize + 1 };
                let (mut b0, mut b1, mut b2, mut b3) = (vec![0.0; n], vec![0.0; n], vec![0.0; n], vec![0.0; n]);
                if q == "jd" {
                    j.d0123(nder, a[0], &mut b0, &mut b1, &mut b2, &mut b3);
                } else {
                    h.d0123(nder, a[0], &mut b0, &mut b1, &mut b2, &mut b3).unwrap();
                }
                let v: Vec<f64> = [b0, b1, b2, b3].concat();
                ag.check_all(&what, &v, &occt);
            }
            _ => panic!("{q}"),
        }
    }
    eprintln!("plib: {} records, both threw {thrown}", cases.len());
    for x in fails.iter().take(20) {
        eprintln!("FAIL {x}");
    }
    assert!(fails.is_empty(), "{} failures", fails.len());
    ag.assert_within("plib", 0);
}

//! Differential test for Geom2dConvert_ApproxCurve against goldens/projapprox_g2d_approx.json.

use std::sync::Arc;

use occt_geom::geom2d::*;
use occt_geom::Shape;
use occt_gp::{Ax22d, Ax2d, Dir2d, Pnt2d};
use occt_projapprox::geom2d_convert_approx::ApproxCurve2dConvert;
use occt_testkit::{f, golden, Agreement};

fn put_bs2_compact(o: &mut Vec<f64>, b: &BSplineCurve2d) {
    let nk = b.nb_knots();
    let np = b.nb_poles();
    o.extend([
        b.degree() as f64,
        if b.is_periodic() { 1.0 } else { 0.0 },
        if b.is_rational() { 1.0 } else { 0.0 },
        nk as f64,
        np as f64,
    ]);
    let pick = |n: i32, i: i32| n <= 60 || i <= 30 || i > n - 30;
    let (mut ks, mut ms) = (0.0, 0.0);
    for i in 1..=nk {
        let k = b.knot(i).unwrap();
        let m = b.multiplicity(i).unwrap() as f64;
        if pick(nk, i) {
            o.extend([k, m]);
        }
        ks += k;
        ms += m;
    }
    o.extend([ks, ms]);
    for i in 1..=np {
        if pick(np, i) {
            let p = b.pole(i).unwrap();
            o.extend([p.x(), p.y()]);
            if b.is_rational() {
                o.push(b.weight(i).unwrap());
            }
        }
    }
    let (fp, lp) = (b.first_parameter(), b.last_parameter());
    for i in 0..=8 {
        let p = b.value(fp + (lp - fp) * i as f64 / 8.0).unwrap();
        o.extend([p.x(), p.y()]);
    }
}

fn eval(a: &[f64]) -> occt_projapprox::Result<Vec<f64>> {
    let mut i = 0usize;
    let mut rd = || {
        let v = a[i];
        i += 1;
        v
    };
    let kind = rd() as i32;
    let c: HCurve2d = match kind {
        0 => {
            let (ox, oy, dx, dy, t1, t2) = (rd(), rd(), rd(), rd(), rd(), rd());
            let base: HCurve2d = Arc::new(Line2d::new(Ax2d::new(Pnt2d::new(ox, oy), Dir2d::new(dx, dy)?)).into());
            Arc::new(TrimmedCurve2d::new(base, t1, t2, true, true)?.into())
        }
        1 => {
            let (ox, oy, dx, dy, yx, yy, rad, t1, t2) = (rd(), rd(), rd(), rd(), rd(), rd(), rd(), rd(), rd());
            let ax = Ax22d::new(Pnt2d::new(ox, oy), Dir2d::new(dx, dy)?, Dir2d::new(yx, yy)?);
            let base: HCurve2d = Arc::new(Circle2d::from_circ2d(&occt_gp::Circ2d::from_ax22d(&ax, rad)?).into());
            Arc::new(TrimmedCurve2d::new(base, t1, t2, true, true)?.into())
        }
        2 => {
            let (ox, oy, dx, dy, yx, yy, ma, mi, t1, t2) = (rd(), rd(), rd(), rd(), rd(), rd(), rd(), rd(), rd(), rd());
            let ax = Ax22d::new(Pnt2d::new(ox, oy), Dir2d::new(dx, dy)?, Dir2d::new(yx, yy)?);
            let base: HCurve2d = Arc::new(Ellipse2d::from_elips2d(&occt_gp::Elips2d::from_ax22d(&ax, ma, mi)?).into());
            Arc::new(TrimmedCurve2d::new(base, t1, t2, true, true)?.into())
        }
        3 => {
            let (ox, oy, dx, dy, yx, yy, ma, mi, t1, t2) = (rd(), rd(), rd(), rd(), rd(), rd(), rd(), rd(), rd(), rd());
            let ax = Ax22d::new(Pnt2d::new(ox, oy), Dir2d::new(dx, dy)?, Dir2d::new(yx, yy)?);
            let base: HCurve2d = Arc::new(Hyperbola2d::from_hypr2d(&occt_gp::Hypr2d::from_ax22d(&ax, ma, mi)?).into());
            Arc::new(TrimmedCurve2d::new(base, t1, t2, true, true)?.into())
        }
        4 => {
            let (ox, oy, dx, dy, yx, yy, fl, t1, t2) = (rd(), rd(), rd(), rd(), rd(), rd(), rd(), rd(), rd());
            let ax = Ax22d::new(Pnt2d::new(ox, oy), Dir2d::new(dx, dy)?, Dir2d::new(yx, yy)?);
            let base: HCurve2d = Arc::new(Parabola2d::from_parab2d(&occt_gp::Parab2d::from_ax22d(&ax, fl)?).into());
            Arc::new(TrimmedCurve2d::new(base, t1, t2, true, true)?.into())
        }
        5 => {
            let np = rd() as usize;
            let rat = rd() != 0.0;
            let poles: Vec<Pnt2d> = (0..np).map(|_| Pnt2d::new(rd(), rd())).collect();
            let bz = if rat {
                let w: Vec<f64> = (0..np).map(|_| rd()).collect();
                BezierCurve2d::new_rational(poles, &w)?
            } else {
                BezierCurve2d::new(poles)?
            };
            Arc::new(bz.into())
        }
        _ => {
            let deg = rd() as i32;
            let rat = rd() != 0.0;
            let nk = rd() as usize;
            let np = rd() as usize;
            let mut knots = Vec::with_capacity(nk);
            let mut mults = Vec::with_capacity(nk);
            for _ in 0..nk {
                knots.push(rd());
                mults.push(rd() as i32);
            }
            let poles: Vec<Pnt2d> = (0..np).map(|_| Pnt2d::new(rd(), rd())).collect();
            let bs = if rat {
                let w: Vec<f64> = (0..np).map(|_| rd()).collect();
                BSplineCurve2d::new_rational(poles, w, knots, mults, deg, false)?
            } else {
                BSplineCurve2d::new(poles, knots, mults, deg, false)?
            };
            Arc::new(bs.into())
        }
    };
    let tol = rd();
    let oi = rd() as i32;
    let max_seg = rd() as i32;
    let max_deg = rd() as i32;
    let order = [Shape::C0, Shape::C1, Shape::C2][oi as usize];
    let ap = ApproxCurve2dConvert::from_geom(&c, tol, order, max_seg, max_deg)?;
    let mut o = vec![
        if ap.is_done() { 1.0 } else { 0.0 },
        if ap.has_result() { 1.0 } else { 0.0 },
        ap.max_error(),
    ];
    if ap.has_result() {
        if let Some(bs) = ap.curve() {
            put_bs2_compact(&mut o, bs);
        }
    }
    Ok(o)
}

#[test]
fn g2d_approx_matches_occt() {
    let cases = golden("projapprox_g2d_approx");
    let mut agr = Agreement::default();
    let mut errs = 0usize;
    for (ci, c) in cases.iter().enumerate() {
        let a: Vec<f64> = c["a"].as_array().unwrap().iter().map(f).collect();
        match (eval(&a), c.get("r"), c.get("e")) {
            (Err(_), None, Some(_)) => errs += 1,
            (Ok(v), Some(r), None) => {
                let exp: Vec<f64> = r.as_array().unwrap().iter().map(f).collect();
                assert_eq!(v.len(), exp.len(), "case {ci}: len {} != {}", v.len(), exp.len());
                agr.check_all("g2d_approx", &v, &exp);
            }
            (res, _, e) => panic!("case {ci}: mismatch err={e:?} res={:?}", res.as_ref().err()),
        }
    }
    eprintln!("projapprox_g2d_approx: {} cases, {} values, {} bit-identical, worst {} ulps, {} errors agreed",
        cases.len(), agr.compared, agr.exact, agr.max_ulps, errs);
    agr.assert_within("g2d_approx", 0);
}

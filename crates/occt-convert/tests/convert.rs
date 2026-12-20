//! Convert (conics, elementary surfaces, composite Bezier, composite polynomial, polynomial grid) against
//! goldens/convert.json (oracle/convert.cpp).

use occt_convert::comp_bezier::{CompBezierCurves2dToBSplineCurve2d, CompBezierCurvesToBSplineCurve3d};
use occt_convert::comp_polynomial::CompPolynomialToPoles;
use occt_convert::grid_polynomial::GridPolynomialToPoles;
use occt_convert::{ConicToBSplineCurve, ElementarySurfaceToBSplineSurface, ParameterisationType};
use occt_gp::{gp2d, Ax2d, Ax3, Circ2d, Cone, Cylinder, Dir, Dir2d, Elips2d, Hypr2d, Parab2d, Pnt, Pnt2d, Sphere, Torus};
use occt_testkit::{f, fs, golden, Agreement};
use std::collections::BTreeMap;

#[derive(Default)]
struct Stats {
    by_kind: BTreeMap<String, (Agreement, u64, u64)>,
}

impl Stats {
    fn get(&mut self, k: &str) -> &mut (Agreement, u64, u64) {
        self.by_kind.entry(k.to_string()).or_default()
    }
}

fn ax3(a: &[f64], i: usize) -> Ax3 {
    let mut ax = Ax3::new(Pnt::new(a[i], a[i + 1], a[i + 2]), Dir::new(a[i + 3], a[i + 4], a[i + 5]).unwrap(), Dir::new(a[i + 6], a[i + 7], a[i + 8]).unwrap()).unwrap();
    if a[i + 9] == 0.0 {
        ax.y_reverse();
    }
    ax
}

fn put_conic(o: &mut Vec<f64>, c: &ConicToBSplineCurve) {
    o.push(c.degree as f64);
    o.push(if c.periodic { 1. } else { 0. });
    o.push(c.poles.len() as f64);
    for p in &c.poles {
        o.extend([p.x(), p.y()]);
    }
    o.extend(&c.weights);
    o.push(c.knots.len() as f64);
    o.extend(&c.knots);
    o.extend(c.mults.iter().map(|&m| m as f64));
}

fn conic(i: &[f64]) -> occt_convert::Result<Vec<f64>> {
    let (ty, form, par) = (i[0] as i32, i[8] as i32, i[11] as i32);
    let ax = Ax2d::new(Pnt2d::new(i[1], i[2]), Dir2d::new(i[3], i[4]).unwrap());
    let sense = i[5] != 0.;
    let (r1, r2, u1, u2) = (i[6], i[7], i[9], i[10]);
    let p = ParameterisationType::from_index(par).unwrap();
    let c = match ty {
        0 => {
            let c = Circ2d::new(&ax, r1, sense)?;
            if form == 0 { ConicToBSplineCurve::circle(&c, p)? } else { ConicToBSplineCurve::circle_arc(&c, u1, u2, p)? }
        }
        1 => {
            let e = Elips2d::new(&ax, r1, r2, sense)?;
            if form == 0 { ConicToBSplineCurve::ellipse(&e, p)? } else { ConicToBSplineCurve::ellipse_arc(&e, u1, u2, p)? }
        }
        2 => ConicToBSplineCurve::hyperbola(&Hypr2d::new(&ax, r1, r2, sense)?, u1, u2)?,
        _ => ConicToBSplineCurve::parabola(&Parab2d::new(&ax, r1, sense)?, u1, u2)?,
    };
    let mut o = Vec::new();
    put_conic(&mut o, &c);
    Ok(o)
}

fn put_elem(o: &mut Vec<f64>, s: &ElementarySurfaceToBSplineSurface) {
    o.extend([s.u_degree, s.v_degree, s.nb_u_poles, s.nb_v_poles].map(|x| x as f64));
    o.push(s.u_periodic as i32 as f64);
    o.push(s.v_periodic as i32 as f64);
    for p in &s.poles {
        o.extend([p.x(), p.y(), p.z()]);
    }
    o.extend(&s.weights);
    o.push(s.u_knots.len() as f64);
    o.extend(&s.u_knots);
    o.extend(s.u_mults.iter().map(|&m| m as f64));
    o.push(s.v_knots.len() as f64);
    o.extend(&s.v_knots);
    o.extend(s.v_mults.iter().map(|&m| m as f64));
}

fn elem(i: &[f64]) -> occt_convert::Result<Vec<f64>> {
    let (ty, form) = (i[0] as i32, i[1] as i32);
    let ax = ax3(i, 2);
    let (r1, r2, p1, p2, p3, p4) = (i[12], i[13], i[14], i[15], i[16], i[17]);
    let utrim = i[18] != 0.;
    type E = ElementarySurfaceToBSplineSurface;
    let s = match (ty, form) {
        (0, 0) => E::cylinder(&Cylinder::new(ax, r1)?, p1, p2, p3, p4)?,
        (0, _) => E::cylinder_periodic(&Cylinder::new(ax, r1)?, p1, p2)?,
        (1, 0) => E::cone(&Cone::new(ax, r2, r1)?, p1, p2, p3, p4)?,
        (1, _) => E::cone_periodic(&Cone::new(ax, r2, r1)?, p1, p2)?,
        (2, 0) => E::sphere(&Sphere::new(ax, r1)?, p1, p2, p3, p4)?,
        (2, 1) => E::sphere_trim(&Sphere::new(ax, r1)?, p1, p2, utrim)?,
        (2, _) => E::sphere_full(&Sphere::new(ax, r1)?),
        (3, 0) => E::torus(&Torus::new(ax, r1, r2)?, p1, p2, p3, p4)?,
        (3, 1) => E::torus_trim(&Torus::new(ax, r1, r2)?, p1, p2, utrim)?,
        _ => E::torus_full(&Torus::new(ax, r1, r2)?),
    };
    let mut o = Vec::new();
    put_elem(&mut o, &s);
    Ok(o)
}

fn compbez(i: &[f64], dim: usize) -> occt_convert::Result<Vec<f64>> {
    let nc = i[1] as usize;
    let mut k = 2;
    let mut o = Vec::new();
    if dim == 3 {
        let mut c = CompBezierCurvesToBSplineCurve3d::new(i[0]);
        for _ in 0..nc {
            let np = i[k] as usize;
            k += 1;
            let poles: Vec<Pnt> = (0..np).map(|j| Pnt::new(i[k + 3 * j], i[k + 3 * j + 1], i[k + 3 * j + 2])).collect();
            k += 3 * np;
            c.add_curve(&poles);
        }
        c.perform()?;
        o.push(c.degree() as f64);
        o.push(c.nb_poles() as f64);
        for p in c.poles() {
            o.extend([p.x(), p.y(), p.z()]);
        }
        o.push(c.nb_knots() as f64);
        o.extend(c.knots());
        o.extend(c.mults().iter().map(|&m| m as f64));
    } else {
        let mut c = CompBezierCurves2dToBSplineCurve2d::new(i[0]);
        for _ in 0..nc {
            let np = i[k] as usize;
            k += 1;
            let poles: Vec<Pnt2d> = (0..np).map(|j| Pnt2d::new(i[k + 2 * j], i[k + 2 * j + 1])).collect();
            k += 2 * np;
            c.add_curve(&poles);
        }
        c.perform()?;
        o.push(c.degree() as f64);
        o.push(c.nb_poles() as f64);
        for p in c.poles() {
            o.extend([p.x(), p.y()]);
        }
        o.push(c.nb_knots() as f64);
        o.extend(c.knots());
        o.extend(c.mults().iter().map(|&m| m as f64));
    }
    Ok(o)
}

fn comppoly(i: &[f64]) -> occt_convert::Result<Vec<f64>> {
    let (variant, nc, dim, maxdeg) = (i[0] as i32, i[1] as i32, i[2] as i32, i[3] as i32);
    let n = nc as usize;
    let mut k = 4;
    let (mut cont, mut degree) = (0, 0);
    let mut conts = vec![0i32; n + 1];
    match variant {
        0 => {
            cont = i[k] as i32;
            k += 1;
        }
        1 => {
            for c in conts.iter_mut() {
                *c = i[k] as i32;
                k += 1;
            }
        }
        _ => {
            degree = i[k] as i32;
            k += 1;
        }
    }
    let mut numc = vec![0i32; n];
    if variant != 2 {
        for c in numc.iter_mut() {
            *c = i[k] as i32;
            k += 1;
        }
    }
    let ncoef = i[k] as usize;
    k += 1;
    let coefs = &i[k..k + ncoef];
    k += ncoef;
    let pint: Vec<[f64; 2]> = (0..n).map(|j| [i[k + 2 * j], i[k + 2 * j + 1]]).collect();
    k += 2 * n;
    let tint = &i[k..k + n + 1];
    let c = match variant {
        0 => CompPolynomialToPoles::new(nc, cont, dim, maxdeg, &numc, coefs, &pint, tint)?,
        1 => CompPolynomialToPoles::with_continuities(nc, dim, maxdeg, &conts, &numc, coefs, &pint, tint)?,
        _ => CompPolynomialToPoles::single(dim, maxdeg, degree, coefs, pint[0], tint)?,
    };
    let mut o = vec![c.degree as f64, c.nb_poles() as f64];
    o.extend(&c.poles);
    o.push(c.nb_knots() as f64);
    o.extend(&c.knots);
    o.extend(c.mults.iter().map(|&m| m as f64));
    Ok(o)
}

fn grid(i: &[f64]) -> occt_convert::Result<Vec<f64>> {
    let v: Vec<i32> = i[..7].iter().map(|&x| x as i32).collect();
    let (variant, nbu, nbv, uc, vc, mu, mv) = (v[0], v[1], v[2], v[3], v[4], v[5], v[6]);
    let mut k = 7;
    let numc: Vec<[i32; 2]> = (0..(nbu * nbv) as usize).map(|j| [i[k + 2 * j] as i32, i[k + 2 * j + 1] as i32]).collect();
    k += 2 * numc.len();
    let ncoef = i[k] as usize;
    k += 1;
    let coefs = &i[k..k + ncoef];
    k += ncoef;
    let pu = [i[k], i[k + 1]];
    let pv = [i[k + 2], i[k + 3]];
    k += 4;
    let g = if variant == 0 {
        GridPolynomialToPoles::single(mu, mv, numc[0], coefs, pu, pv)?
    } else {
        let tu = &i[k..k + nbu as usize + 1];
        k += nbu as usize + 1;
        let tv = &i[k..k + nbv as usize + 1];
        GridPolynomialToPoles::new(nbu, nbv, uc, vc, mu, mv, &numc, coefs, pu, pv, tu, tv)?
    };
    let mut o = vec![1., g.u_degree as f64, g.v_degree as f64, g.nb_u_poles as f64, g.nb_v_poles as f64];
    for p in &g.poles {
        o.extend([p.x(), p.y(), p.z()]);
    }
    o.push(g.u_knots.len() as f64);
    o.extend(&g.u_knots);
    o.extend(g.u_mults.iter().map(|&m| m as f64));
    o.push(g.v_knots.len() as f64);
    o.extend(&g.v_knots);
    o.extend(g.v_mults.iter().map(|&m| m as f64));
    Ok(o)
}

#[test]
fn convert_goldens() {
    let _ = gp2d::OX2D;
    let mut st = Stats::default();
    for (n, c) in golden("convert").iter().enumerate() {
        let kind = c["k"].as_str().unwrap();
        let input: Vec<f64> = c["in"].as_array().unwrap().iter().map(f).collect();
        let got = match kind {
            "conic" => conic(&input),
            "elem" => elem(&input),
            "compbez3" => compbez(&input, 3),
            "compbez2" => compbez(&input, 2),
            "comppoly" => comppoly(&input),
            "grid" => grid(&input),
            _ => panic!("unknown kind {kind}"),
        };
        let s = st.get(kind);
        match (c.get("e").is_some(), got) {
            (true, Err(_)) => s.1 += 1,
            (true, Ok(_)) => panic!("case {n} ({kind}) {input:?}: OCCT throws, Rust returned a value"),
            (false, Err(e)) => panic!("case {n} ({kind}) {input:?}: Rust error {e:?}, OCCT returned a value"),
            (false, Ok(o)) => {
                let want = fs(&c["out"]);
                assert_eq!(o.len(), want.len(), "case {n} ({kind}): output length {input:?}");
                s.0.check_all(&format!("case {n} {kind}"), &o, &want);
                s.2 += 1;
            }
        }
    }
    let mut total = Agreement::default();
    for (k, (a, e, ok)) in &st.by_kind {
        eprintln!("{k}: {ok} cases compared, {e} errors agreed");
        a.assert_within(k, 0);
        total.compared += a.compared;
        total.exact += a.exact;
    }
    eprintln!("convert total: {} values, {} bit-identical", total.compared, total.exact);
}

//! math_Uzawa and AppParCurves_ResolConstraint against goldens/approx2_resol.json.
mod common;
use common::*;
use occt_approx::app_par_curves::{bernstein, Constraint, ConstraintCouple, MultiCurve, MultiPoint};
use occt_approx::line_tool::{MultiLine, MultiPointConstraint};
use occt_approx2::math_uzawa::Uzawa;
use occt_approx2::resol_constraint::ResolConstraint;
use occt_math::{Matrix, Vector};

fn mat(m: &Matrix) -> Vec<f64> {
    let mut v = Vec::new();
    for i in m.lower_row()..=m.upper_row() {
        for j in m.lower_col()..=m.upper_col() {
            v.push(m[(i, j)]);
        }
    }
    v
}
fn lowmat(m: &Matrix) -> Vec<f64> {
    let mut v = Vec::new();
    for i in m.lower_row()..=m.upper_row() {
        for j in m.lower_col()..=i - m.lower_row() + m.lower_col() {
            v.push(m[(i, j)]);
        }
    }
    v
}
fn vec(x: &Vector) -> Vec<f64> {
    (x.lower()..=x.upper()).map(|i| x[i]).collect()
}

#[test]
fn uzawa_and_resol_constraint_match_occt() {
    let cases = golden("approx2_resol");
    let mut ag = Agreement::default();
    let mut fails = Vec::new();
    let (mut ub, mut ub_err, mut done_agree, mut not_done, mut iters, mut crashes) = (0, 0, 0, 0, 0, 0);
    for (ci, c) in cases.iter().enumerate() {
        let n = ints(&c["n"]);
        let what = format!("case {ci} {} {n:?}", c["q"].as_str().unwrap());
        let is_ub = c.get("ub").map(int).unwrap_or(0);
        if c["q"] == "uza" {
            let (nl, nc, nce, nci, nit) = (n[0], n[1], n[2], n[3], n[4]);
            let cm = Matrix::from_rows(1, 1, nl as usize, nc as usize, &fs(&c["c"]));
            let s = Vector::from_slice(1, &fs(&c["s"]));
            let x0 = Vector::from_slice(1, &fs(&c["x0"]));
            let eps = fs(&c["eps"]);
            let r = Uzawa::with_inequalities(&cm, &s, &x0, nce, nci, eps[0], eps[1], nit);
            if is_ub != 0 {
                ub += 1;
                if r.is_ok() {
                    fails.push(format!("{what}: OCCT undefined (Crout failed) but the port returned a result"));
                } else {
                    ub_err += 1;
                }
                continue;
            }
            let u = match r {
                Ok(u) => u,
                Err(e) => {
                    fails.push(format!("{what}: {e:?}"));
                    continue;
                }
            };
            let done = int(&c["done"]) != 0;
            if u.is_done() != done {
                fails.push(format!("{what}: done rust {} occt {done}", u.is_done()));
                continue;
            }
            done_agree += 1;
            ag.check_all(&format!("{what} duale"), &vec(u.duale()), &fs(&c["d"]));
            if !done {
                not_done += 1;
                continue;
            }
            ag.check_all(&format!("{what} value"), &vec(u.value().unwrap()), &fs(&c["v"]));
            ag.check_all(&format!("{what} error"), &vec(u.error().unwrap()), &fs(&c["e"]));
            ag.check_all(&format!("{what} e0"), &vec(u.initial_error().unwrap())[..nl as usize], &fs(&c["e0"]));
            if u.nb_iterations().unwrap() as i64 == int(&c["it"]) {
                iters += 1;
            } else {
                fails.push(format!("{what}: iterations rust {} occt {}", u.nb_iterations().unwrap(), int(&c["it"])));
            }
            if nci == 0 {
                ag.check_all(&format!("{what} inv"), &lowmat(u.inverse_cont().unwrap()), &fs(&c["inv"]));
            }
            continue;
        }
        // ResolConstraint
        let (nb3d, nb2d, np, deg) = (n[0], n[1], n[2], n[3]);
        let pts = fs(&c["pts"]);
        let tg = fs(&c["tg"]);
        let mut ml = MultiLine::new(np).unwrap();
        let mut at = 0;
        for i in 1..=np {
            let mut p3 = Vec::new();
            let mut p2 = Vec::new();
            for _ in 0..nb3d {
                p3.push([pts[at], pts[at + 1], pts[at + 2]]);
                at += 3;
            }
            for _ in 0..nb2d {
                p2.push([pts[at], pts[at + 1]]);
                at += 2;
            }
            let mut m = MultiPointConstraint::from_points(p3, p2);
            for t in tg.chunks(5).filter(|t| t[0] as i32 == i) {
                let k = t[1] as i32;
                if k <= nb3d {
                    m.set_tang(k, [t[2], t[3], t[4]]).unwrap();
                } else {
                    m.set_tang2d(k, [t[2], t[3]]).unwrap();
                }
            }
            ml.set_value(i, m).unwrap();
        }
        let cons: Vec<ConstraintCouple> =
            ints(&c["cons"]).chunks(2).map(|p| ConstraintCouple::new(p[0], Constraint::from_i32(p[1]))).collect();
        let u = Vector::from_slice(1, &fs(&c["u"]));
        let mut a = Matrix::new(1, np, 1, deg + 1);
        let mut da = Matrix::new(1, np, 1, deg + 1);
        bernstein(deg + 1, &u, &mut a, &mut da);
        let start = fs(&c["start"]);
        let mut sc = MultiCurve::new(deg + 1);
        let mut at = 0;
        for j in 1..=deg + 1 {
            let mut mp = MultiPoint::new(nb3d, nb2d);
            for k in 1..=nb3d {
                mp.set_point(k, [start[at], start[at + 1], start[at + 2]]);
                at += 3;
            }
            for k in nb3d + 1..=nb3d + nb2d {
                mp.set_point2d(k, [start[at], start[at + 1]]);
                at += 2;
            }
            sc.set_value(j, mp).unwrap();
        }
        let tol = c["tol"].as_f64().unwrap();
        let r = ResolConstraint::new(&ml, &mut sc, 1, np, &cons, &a, &da, tol);
        if is_ub != 0 {
            ub += 1;
            if is_ub == 2 {
                crashes += 1;
            }
            if r.is_ok() {
                fails.push(format!("{what}: OCCT undefined (ub {is_ub}) but the port returned a result"));
            } else {
                ub_err += 1;
            }
            continue;
        }
        let mut r = match r {
            Ok(r) => r,
            Err(e) => {
                fails.push(format!("{what}: {e:?}"));
                continue;
            }
        };
        let done = int(&c["done"]) != 0;
        if r.is_done() != done {
            fails.push(format!("{what}: done rust {} occt {done}", r.is_done()));
            continue;
        }
        done_agree += 1;
        ag.check_all(&format!("{what} cont"), &mat(r.constraint_matrix()), &fs(&c["cont"]));
        let mut poles = Vec::new();
        for j in 1..=deg + 1 {
            for k in 1..=nb3d {
                poles.extend(sc.value(j).point(k));
            }
            for k in nb3d + 1..=nb3d + nb2d {
                poles.extend(sc.value(j).point2d(k));
            }
        }
        ag.check_all(&format!("{what} poles"), &poles, &fs(&c["poles"]));
        if c.get("inv").is_some() {
            ag.check_all(&format!("{what} inv"), &mat(r.inverse_matrix()), &fs(&c["inv"]));
            ag.check_all(&format!("{what} duale"), &vec(r.duale()), &fs(&c["d"]));
        }
        if c.get("dc").is_some() {
            match r.constraint_derivative(&ml, &u, deg, &da) {
                Ok(dc) => {
                    let dc = mat(dc);
                    ag.check_all(&format!("{what} dc"), &dc, &fs(&c["dc"]));
                    ag.check_all(&format!("{what} cont2"), &mat(r.constraint_matrix()), &fs(&c["cont2"]));
                }
                Err(e) => fails.push(format!("{what}: ConstraintDerivative {e:?}")),
            }
        }
    }
    eprintln!(
        "resol: {} cases, done flags agreed {done_agree} (Uzawa not done {not_done}), Uzawa iteration counts equal {iters}, \
         OCCT undefined {ub} (crashed {crashes}), port refused {ub_err}",
        cases.len()
    );
    for f in fails.iter().take(20) {
        eprintln!("{f}");
    }
    assert!(fails.is_empty(), "{} failures", fails.len());
    ag.assert_within("resol", 0);
}

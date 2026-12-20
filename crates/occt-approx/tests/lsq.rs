//! AppParCurves_LeastSquare against goldens/approx_lsq.json (oracle/approx_lsq.cpp).

mod common;
use common::{int, ints, multiline};
use occt_approx::app_par_curves::Constraint;
use occt_approx::least_square::LeastSquare;
use occt_math::Vector;
use occt_testkit::{f, fs, golden, Agreement};

#[test]
fn least_square() {
    let mut agr = Agreement::default();
    let (mut n, mut ub, mut done, mut notdone) = (0, 0, 0, 0);
    for c in golden("approx_lsq") {
        n += 1;
        if c.get("ub").is_some() {
            ub += 1;
            continue;
        }
        let ml = multiline(&c);
        let (fp, lp) = (int(&c["fp"]), int(&c["lp"]));
        let fc = Constraint::from_i32(int(&c["fc"]));
        let lc = Constraint::from_i32(int(&c["lc"]));
        let nbpol = int(&c["nbpol"]);
        let par = fs(&c["par"]);
        let p = Vector::from_slice(fp, &par);
        let mut lsq = if int(&c["bs"]) != 0 {
            LeastSquare::new_bspline(&ml, &fs(&c["knots"]), &ints(&c["mults"]), fp, lp, fc, lc, nbpol)
        } else {
            LeastSquare::new(&ml, fp, lp, fc, lc, nbpol)
        };
        let (l1, l2) = (f(&c["l1"]), f(&c["l2"]));
        let v = |k: &str| Vector::from_slice(1, &fs(&c[k]));
        match int(&c["mode"]) {
            0 => lsq.perform(&p),
            1 => lsq.perform_lambdas(&p, l1, l2),
            2 => lsq.perform_tangents(&p, &v("v1t"), &v("v2t"), l1, l2),
            _ => lsq.perform_curvatures(&p, &v("v1t"), &v("v2t"), &v("v1c"), &v("v2c"), l1, l2),
        }
        let want = int(&c["done"]) != 0;
        assert_eq!(lsq.is_done(), want, "done, case {n}");
        if !want {
            notdone += 1;
            continue;
        }
        done += 1;
        let before = agr.compared - agr.exact;
        let mut g = Vector::new(fp, lp);
        let eg = lsq.error_gradient(&mut g).unwrap();
        agr.check_all(&format!("case {n} grad"), g.as_slice(), &fs(&c["grad"]));
        agr.check_all(&format!("case {n} eg"), &[eg.0, eg.1, eg.2], &fs(&c["eg"]));
        let e = lsq.error().unwrap();
        agr.check_all(&format!("case {n} err"), &[e.0, e.1, e.2], &fs(&c["err"]));
        let d = lsq.distance().as_slice().to_vec();
        agr.check_all(&format!("case {n} dist"), &d, &fs(&c["dist"]));
        let lm = ints(&c["lm"]);
        let mut lam = Vec::new();
        if lm[0] != 0 {
            lam.push(lsq.first_lambda());
        }
        if lm[1] != 0 {
            lam.push(lsq.last_lambda());
        }
        agr.check_all(&format!("case {n} lam"), &lam, &fs(&c["lam"]));
        let sc = lsq.bspline_value().unwrap();
        let mut pv = Vec::new();
        for mp in &sc.curve.poles {
            for q in &mp.p3 {
                pv.extend_from_slice(q);
            }
            for q in &mp.p2 {
                pv.extend_from_slice(q);
            }
        }
        agr.check_all(&format!("case {n} poles"), &pv, &fs(&c["poles"]));
        if std::env::var("APX_DBG").is_ok() && agr.compared - agr.exact > before {
            let mut a = Agreement::default();
            a.check_all("lam", &lam, &fs(&c["lam"]));
            a.check_all("poles", &pv, &fs(&c["poles"]));
            a.check_all("err", &[e.0, e.1, e.2], &fs(&c["err"]));
            eprintln!(
                "case {n}: bs {} mode {} fc {} lc {} n3 {} n2 {} np {} nbpol {} | {} {}",
                c["bs"], c["mode"], c["fc"], c["lc"], c["n3"], c["n2"], par.len(), nbpol, a.max_ulps, a.worst
            );
        }
    }
    println!("least_square: {n} cases, {done} done, {notdone} not done (agreed), {ub} OCCT-UB skipped");
    agr.assert_within("AppParCurves_LeastSquare", 0);
}

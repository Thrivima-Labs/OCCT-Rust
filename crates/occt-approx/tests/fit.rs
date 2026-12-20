//! Approx_BSplComputeLine, the Gradient classes, their BFGS runs and GeomAPI/Geom2dAPI_PointsToBSpline against
//! goldens/approx_fit.json (oracle/approx_fit.cpp).

mod common;
use common::{int, ints, multiline};
use occt_approx::app_par_curves::{Constraint, ConstraintCouple, MultiBSpCurve, MultiCurve};
use occt_approx::bspl_compute_line::{BSplComputeLine, ParametrizationType};
use occt_approx::gradient::{bsp_gradient, gradient, gradient_bfgs, BSpParFunction, ParFunction};
use occt_approx::points_to_bspline::{approximate, approximate_values, approximate_with_parameters, curve2d, curve3d, Shape};
use occt_geom::geom2d::GeomCurve2d;
use occt_geom::GeomCurve;
use occt_math::Vector;
use occt_testkit::{f, fs, golden, Agreement};
use serde_json::Value;

fn flat_curve(c: &MultiCurve) -> Vec<f64> {
    let mut v = Vec::new();
    for mp in &c.poles {
        for q in &mp.p3 {
            v.extend_from_slice(q);
        }
        for q in &mp.p2 {
            v.extend_from_slice(q);
        }
    }
    v
}

struct Cmp {
    agr: Agreement,
    n: usize,
    ints_ok: u64,
}

impl Cmp {
    fn vals(&mut self, what: &str, r: &[f64], o: &[f64]) {
        let before = self.agr.compared - self.agr.exact;
        self.agr.check_all(&format!("case {} {what}", self.n), r, o);
        if std::env::var("APX_DBG").is_ok() && self.agr.compared - self.agr.exact > before {
            let i = r.iter().zip(o).position(|(a, b)| occt_testkit::ulps(*a, *b) > 0).unwrap();
            eprintln!("MISMATCH case {} {what}[{i}] rust {:e} occt {:e} (len {})", self.n, r[i], o[i], r.len());
        }
    }
    fn i(&mut self, what: &str, r: i64, o: &Value) {
        assert_eq!(r, o.as_i64().unwrap(), "case {} {what}", self.n);
        self.ints_ok += 1;
    }
    fn ia(&mut self, what: &str, r: &[i32], o: &Value) {
        assert_eq!(r, ints(o).as_slice(), "case {} {what}", self.n);
        self.ints_ok += r.len() as u64;
    }
    fn bsp(&mut self, c: &MultiBSpCurve, g: &Value) {
        self.vals("poles", &flat_curve(&c.curve), &fs(&g["poles"]));
        self.i("deg", c.degree() as i64, &g["deg"]);
        if c.nb_poles() > 0 {
            self.vals("knots", c.knots(), &fs(&g["knots"]));
            self.ia("mults", c.multiplicities(), &g["mults"]);
        }
    }
}

fn couples(c: &Value, np: i32) -> [ConstraintCouple; 2] {
    [ConstraintCouple::new(1, Constraint::from_i32(int(&c["fc"]))), ConstraintCouple::new(np, Constraint::from_i32(int(&c["lc"])))]
}

#[test]
fn fit() {
    let mut cmp = Cmp { agr: Agreement::default(), n: 0, ints_ok: 0 };
    let mut counts = [[0u32; 4]; 4]; // per kind: run, ub, error agreed, done
    let (mut it_cases, mut it_equal, mut calls_equal) = (0, 0, 0);
    for c in golden("approx_fit") {
        cmp.n += 1;
        let k = int(&c["k"]) as usize;
        if c.get("ub").is_some() {
            counts[k][1] += 1;
            continue;
        }
        counts[k][0] += 1;
        let want_e = c.get("e").is_some();
        let r: Result<(), occt_approx::Error> = (|| {
            match k {
                0 => {
                    let ml = multiline(&c);
                    let np = ml.nb_multi_points();
                    let mut comp = BSplComputeLine::new(
                        int(&c["dmin"]),
                        int(&c["dmax"]),
                        f(&c["t3"]),
                        f(&c["t2"]),
                        int(&c["nit"]),
                        int(&c["cut"]) != 0,
                        ParametrizationType::from_i32(int(&c["par"])),
                        int(&c["sq"]) != 0,
                    );
                    comp.set_constraints(Constraint::from_i32(int(&c["fc"])), Constraint::from_i32(int(&c["lc"])));
                    comp.set_continuity(int(&c["cont"]));
                    comp.set_periodic(int(&c["per"]) != 0);
                    match int(&c["kn"]) {
                        1 => comp.set_knots(&fs(&c["ik"])),
                        2 => comp.set_knots_and_multiplicities(&fs(&c["ik"]), &ints(&c["im"])),
                        _ => {}
                    }
                    if let Some(g) = c.get("gpar") {
                        comp.set_parameters(&Vector::from_slice(1, &fs(g)));
                    }
                    comp.perform(&ml)?;
                    assert!(!want_e, "case {}: OCCT threw", cmp.n);
                    cmp.bsp(comp.value(), &c);
                    let (e3, e2) = comp.error();
                    cmp.i("all", comp.is_all_approximated() as i64, &c["all"]);
                    counts[k][3] += comp.is_all_approximated() as u32;
                    cmp.i("tr", comp.is_tolerance_reached() as i64, &c["tr"]);
                    cmp.vals("err", &[e3, e2], &fs(&c["err"]));
                    let (_, p) = comp.parameters().unwrap();
                    cmp.vals("par_out", p, &fs(&c["par_out"]));
                    let _ = np;
                }
                1 => {
                    let ml = multiline(&c);
                    let np = ml.nb_multi_points();
                    let cc = couples(&c, np);
                    let mut p = Vector::from_slice(1, &fs(&c["par"]));
                    let deg = int(&c["ideg"]);
                    let (t3, t2, nit) = (f(&c["t3"]), f(&c["t2"]), int(&c["nit"]));
                    if int(&c["bs"]) != 0 {
                        let lam = if int(&c["lam"]) != 0 { Some((f(&c["l1"]), f(&c["l2"]))) } else { None };
                        let g = bsp_gradient(&ml, 1, np, &cc, &mut p, &fs(&c["ik"]), &ints(&c["im"]), deg, t3, t2, nit, lam)?;
                        assert!(!want_e, "case {}: OCCT threw", cmp.n);
                        cmp.bsp(&g.value, &c);
                        cmp.i("done", g.done as i64, &c["done"]);
                        cmp.vals("e", &[g.max_error3d, g.max_error2d, g.av_error], &[f(&c["e3"]), f(&c["e2"]), f(&c["av"])]);
                        cmp.vals("pe", g.par_error.as_slice(), &fs(&c["pe"]));
                        counts[k][3] += g.done as u32;
                    } else {
                        let g = gradient(&ml, 1, np, &cc, &mut p, deg, t3, t2, nit)?;
                        assert!(!want_e, "case {}: OCCT threw", cmp.n);
                        cmp.vals("poles", &flat_curve(&g.value), &fs(&c["poles"]));
                        cmp.i("done", g.done as i64, &c["done"]);
                        cmp.vals("e", &[g.max_error3d, g.max_error2d, g.av_error], &[f(&c["e3"]), f(&c["e2"]), f(&c["av"])]);
                        cmp.vals("pe", g.par_error.as_slice(), &fs(&c["pe"]));
                        counts[k][3] += g.done as u32;
                    }
                    cmp.vals("par_out", p.as_slice(), &fs(&c["par_out"]));
                }
                2 => {
                    let ml = multiline(&c);
                    let np = ml.nb_multi_points();
                    let cc = couples(&c, np);
                    let p = Vector::from_slice(1, &fs(&c["par"]));
                    let deg = int(&c["ideg"]);
                    let (t3, t2, nit) = (f(&c["t3"]), f(&c["t2"]), int(&c["nit"]));
                    let (b, calls, np_out, e3, e2) = if int(&c["bs"]) != 0 {
                        let (knots, mults) = (fs(&c["ik"]), ints(&c["im"]));
                        let nbpol = -deg - 1 + mults.iter().sum::<i32>();
                        let mut fun = BSpParFunction::new(&ml, 1, np, &cc, &p, &knots, &mults, nbpol)?;
                        fun.set_first_lambda(f(&c["l1"]));
                        fun.set_last_lambda(f(&c["l2"]));
                        let b = gradient_bfgs(&mut fun, &p, t3, t2, 1.0e-7, nit);
                        (b, fun.calls, fun.new_parameters().clone(), fun.max_error3d(), fun.max_error2d())
                    } else {
                        let mut fun = ParFunction::new(&ml, 1, np, &cc, &p, deg)?;
                        let b = gradient_bfgs(&mut fun, &p, t3, t2, 1.0e-7, nit);
                        (b, fun.calls, fun.new_parameters().clone(), fun.max_error3d(), fun.max_error2d())
                    };
                    assert!(!want_e, "case {}: OCCT threw", cmp.n);
                    cmp.i("done", b.is_done() as i64, &c["done"]);
                    if b.is_done() {
                        it_cases += 1;
                        cmp.i("it", b.nb_iterations().unwrap() as i64, &c["it"]);
                        it_equal += 1;
                        cmp.vals("loc", b.location().unwrap().as_slice(), &fs(&c["loc"]));
                        cmp.vals("min", &[b.minimum().unwrap()], &[f(&c["min"])]);
                        counts[k][3] += 1;
                    }
                    cmp.ia("calls", &[calls.value as i32, calls.gradient as i32, calls.values as i32], &c["calls"]);
                    calls_equal += 1;
                    cmp.vals("np_out", np_out.as_slice(), &fs(&c["np_out"]));
                    cmp.vals("e", &[e3, e2], &[f(&c["e3"]), f(&c["e2"])]);
                }
                _ => {
                    let d = int(&c["d"]);
                    let pts = fs(&c["pts"]);
                    let (dmin, dmax, cont, tol) = (int(&c["dmin"]), int(&c["dmax"]), Shape::from_i32(int(&c["cont"])), f(&c["tol"]));
                    let par = fs(&c["par"]);
                    let form = int(&c["form"]);
                    let pt = ParametrizationType::from_i32(int(&c["pt"]));
                    if d == 3 {
                        let p: Vec<[f64; 3]> = pts.chunks(3).map(|x| [x[0], x[1], x[2]]).collect();
                        let fit = if form == 0 { Some(approximate(&p, pt, dmin, dmax, cont, tol)?) } else { approximate_with_parameters(&p, &par, dmin, dmax, cont, tol)? };
                        let curve = match &fit {
                            Some(x) => Some(curve3d(x)?),
                            None => None,
                        };
                        assert!(!want_e, "case {}: OCCT threw", cmp.n);
                        cmp.i("done", curve.is_some() as i64, &c["done"]);
                        if let Some(cv) = curve {
                            cmp.vals("poles", &cv.poles().iter().flat_map(|q| [q.x(), q.y(), q.z()]).collect::<Vec<_>>(), &fs(&c["poles"]));
                            cmp.vals("knots", cv.knots(), &fs(&c["knots"]));
                            cmp.ia("mults", cv.multiplicities(), &c["mults"]);
                            cmp.i("deg", cv.degree() as i64, &c["deg"]);
                            let _ = cv.is_periodic();
                            counts[k][3] += 1;
                        }
                    } else {
                        let p: Vec<[f64; 2]> = pts.chunks(2).map(|x| [x[0], x[1]]).collect();
                        let fit = match form {
                            0 => Some(approximate(&p, pt, dmin, dmax, cont, tol)?),
                            1 => approximate_with_parameters(&p, &par, dmin, dmax, cont, tol)?,
                            _ => Some(approximate_values(&fs(&c["yv"]), f(&c["x0"]), f(&c["dx"]), dmin, dmax, cont, tol)?),
                        };
                        let curve = match &fit {
                            Some(x) => Some(curve2d(x)?),
                            None => None,
                        };
                        assert!(!want_e, "case {}: OCCT threw", cmp.n);
                        cmp.i("done", curve.is_some() as i64, &c["done"]);
                        if let Some(cv) = curve {
                            cmp.vals("poles", &cv.poles().iter().flat_map(|q| [q.x(), q.y()]).collect::<Vec<_>>(), &fs(&c["poles"]));
                            cmp.vals("knots", cv.knots(), &fs(&c["knots"]));
                            cmp.ia("mults", cv.multiplicities(), &c["mults"]);
                            cmp.i("deg", cv.degree() as i64, &c["deg"]);
                            let _ = cv.is_periodic();
                            counts[k][3] += 1;
                        }
                    }
                }
            }
            Ok(())
        })();
        match r {
            Ok(()) => {}
            Err(e) => {
                assert!(want_e, "case {} (k {k}): Rust error {e:?}, OCCT did not throw", cmp.n);
                counts[k][2] += 1;
            }
        }
    }
    for (k, name) in ["BSplineCompute", "Gradient", "BFGS", "PointsToBSpline"].iter().enumerate() {
        println!("{name}: {} run, {} OCCT-UB skipped, {} errors agreed, {} done", counts[k][0], counts[k][1], counts[k][2], counts[k][3]);
    }
    println!("BFGS: {it_cases} done runs, iterations equal in {it_equal}; call counts equal in {calls_equal}; {} integers equal", cmp.ints_ok);
    cmp.agr.assert_within("approx fit", 0);
}

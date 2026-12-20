//! Point/surface extrema on every surface kind against goldens/extrema2_ps.json (oracle/extrema2_ps.cpp):
//! Extrema_ExtPS, Extrema_GenExtPS (grid sizes, flags, Grad/Tree) and GeomAPI_ProjectPointOnSurf, on faces read
//! from the oracle's .brep text.
mod common;
use common::*;
use occt_brepadaptor::BRepAdaptorSurface;
use occt_extrema2::ext_ps::{ExtPS, ProjectPointOnSurf};
use occt_extrema2::gen_ext_ps::{ExtAlgo, ExtFlag, GenExtPS};
use occt_extrema2::gen_locate_ext_ps::GenLocateExtPS;
use occt_gp::Pnt;
use occt_topo::{Explorer, Face, ShapeEnum};

fn flag(i: i64) -> ExtFlag {
    match i {
        0 => ExtFlag::Min,
        1 => ExtFlag::Max,
        _ => ExtFlag::MinMax,
    }
}
fn algo(i: i64) -> ExtAlgo {
    if i == 1 {
        ExtAlgo::Tree
    } else {
        ExtAlgo::Grad
    }
}
fn clamp_lo(f: f64) -> f64 {
    if occt_gp::precision::is_infinite(f) {
        -20.0
    } else {
        f
    }
}
fn clamp_hi(f: f64) -> f64 {
    if occt_gp::precision::is_infinite(f) {
        20.0
    } else {
        f
    }
}

fn pts(a: &[f64], from: usize) -> Vec<Pnt> {
    a[from..].chunks(3).map(|c| Pnt::new(c[0], c[1], c[2])).collect()
}

macro_rules! put_ext {
    ($o:expr, $e:expr) => {{
        let e = &$e;
        $o.push(if e.is_done() { 1.0 } else { 0.0 });
        if e.is_done() {
            let n = e.nb_ext()?;
            $o.push(n as f64);
            for i in 1..=n {
                let p = e.point(i)?;
                let (u, v) = p.parameter();
                let q = p.value();
                $o.extend([u, v, q.x(), q.y(), q.z(), e.square_distance(i)?]);
            }
        }
    }};
}

#[test]
fn extrema2_ps() {
    let cases = golden("extrema2_ps");
    let mut tl = Tally::default();
    let mut fams = std::collections::BTreeMap::<i64, (u64, u64)>::new();
    let only = std::env::var("E2_ONLY").ok().map(|s| s.parse::<usize>().unwrap());
    for (ci, c) in cases.iter().enumerate() {
        if only.is_some_and(|o| o != ci) {
            continue;
        }
        let fam = c["fam"].as_i64().unwrap();
        let shape = occt_topo::brep_tools::read(c["brep"].as_str().unwrap()).unwrap().shape;
        let ex = Explorer::find(&shape, ShapeEnum::Face);
        let face = Face::from_shape_unchecked(ex.current().clone());
        let a = BRepAdaptorSurface::new(&face, true).unwrap().to_surface();
        for (ri, g) in c["recs"].as_array().unwrap().iter().enumerate() {
            let k = g["k"].as_str().unwrap();
            let i = ints(&g["i"]);
            let av = fs(&g["a"]);
            let what = format!("case {ci} fam {fam} rec {ri} {k} {i:?}");
            let mut r = Rec::default();
            match k {
                "ps" => {
                    let tol = av[0];
                    let mut e = ExtPS::empty(&a);
                    e.set_flag(flag(i[0]));
                    e.set_algo(algo(i[1]));
                    r.q(|o| {
                        e.initialize(&a, a.first_u_parameter(), a.last_u_parameter(), a.first_v_parameter(), a.last_v_parameter(), tol, tol)?;
                        o.push(1.0);
                        Ok(())
                    });
                    if r.x.is_empty() {
                        for p in pts(&av, 1) {
                            r.q(|o| {
                                e.perform(&p)?;
                                put_ext!(o, e);
                                Ok(())
                            });
                        }
                    }
                }
                "gen" => {
                    let (tolu, tolv) = (av[0], av[1]);
                    let mut e = GenExtPS::new();
                    e.set_flag(flag(i[0]));
                    e.set_algo(algo(i[1]));
                    let (u1, u2) = (clamp_lo(a.first_u_parameter()), clamp_hi(a.last_u_parameter()));
                    let (v1, v2) = (clamp_lo(a.first_v_parameter()), clamp_hi(a.last_v_parameter()));
                    r.q(|o| {
                        e.initialize(&a, i[2] as i32, i[3] as i32, u1, u2, v1, v2, tolu, tolv)?;
                        o.push(1.0);
                        Ok(())
                    });
                    if r.x.is_empty() {
                        for p in pts(&av, 2) {
                            r.q(|o| {
                                e.perform(&a, &p)?;
                                put_ext!(o, e);
                                Ok(())
                            });
                        }
                    }
                }
                "proj" => {
                    let tol = av[0];
                    let gs = occt_topo::brep::tool::surface_transformed(&face).unwrap().unwrap();
                    let (u1, u2, v1, v2) = (a.first_u_parameter(), a.last_u_parameter(), a.first_v_parameter(), a.last_v_parameter());
                    for p in pts(&av, 1) {
                        r.q(|o| {
                            let pr = ProjectPointOnSurf::with_bounds_tol(&p, &gs, u1, u2, v1, v2, tol, algo(i[0]))?;
                            let n = pr.nb_points();
                            o.push(n as f64);
                            for j in 1..=n {
                                let (u, v) = pr.parameters(j)?;
                                let q = pr.point(j)?;
                                o.extend([u, v, q.x(), q.y(), q.z(), pr.distance(j)?]);
                            }
                            if n > 0 {
                                let (u, v) = pr.lower_distance_parameters()?;
                                o.extend([u, v, pr.lower_distance()?]);
                            }
                            Ok(())
                        });
                    }
                }
                "loc" => {
                    let mut l = GenLocateExtPS::new(&a, av[0], av[1]);
                    for q in av[2..].chunks(5) {
                        let p = Pnt::new(q[0], q[1], q[2]);
                        r.q(|o| {
                            l.perform(&p, q[3], q[4], i[0] == 1)?;
                            o.push(if l.is_done() { 1.0 } else { 0.0 });
                            if l.is_done() {
                                let pt = l.point()?;
                                let (u, v) = pt.parameter();
                                let x = pt.value();
                                o.extend([u, v, x.x(), x.y(), x.z(), l.square_distance()?]);
                                o.push(if GenLocateExtPS::is_min_dist(&p, &a, u, v)? { 1.0 } else { 0.0 });
                            }
                            Ok(())
                        });
                    }
                }
                _ => panic!("{k}"),
            }
            let before = tl.bad;
            tl.check(&r, &what, g);
            let e = fams.entry(fam).or_default();
            e.0 += 1;
            e.1 += tl.bad - before;
        }
    }
    for (f, (n, b)) in &fams {
        eprintln!("fam {f}: {n} records, {b} bad");
    }
    tl.finish("extrema2_ps");
}

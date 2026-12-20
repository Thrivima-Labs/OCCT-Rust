//! Surface/surface extrema against goldens/extrema2_ss.json (oracle/extrema2_ss.cpp): Extrema_ExtSS (ExtElSS
//! plane/plane and Extrema_GenExtSS), GeomAPI_ExtremaSurfaceSurface and Extrema_GenLocateExtSS, on pairs of faces
//! read from the oracle's .brep text.
mod common;
use common::*;
use occt_brepadaptor::{BRepAdaptorSurface, SurfaceAdaptor};
use occt_extrema2::ext_ss::{ExtSS, ExtremaSurfaceSurface, GenLocateExtSS};
use occt_gp::Pnt;
use occt_topo::{Explorer, Face, ShapeEnum};

fn b(x: bool) -> f64 {
    if x {
        1.0
    } else {
        0.0
    }
}
fn p3(o: &mut Vec<f64>, p: Pnt) {
    o.extend([p.x(), p.y(), p.z()]);
}
fn face(text: &str) -> Face {
    let shape = occt_topo::brep_tools::read(text).unwrap().shape;
    let ex = Explorer::find(&shape, ShapeEnum::Face);
    Face::from_shape_unchecked(ex.current().clone())
}

#[test]
fn extrema2_ss() {
    let mut tl = Tally::default();
    let mut kinds = std::collections::BTreeMap::<String, (u64, u64)>::new();
    let only = std::env::var("E2_ONLY").ok().map(|s| s.parse::<usize>().unwrap());
    let mut skipped = 0;
    for (ci, c) in golden("extrema2_ss").iter().enumerate() {
        if only.is_some_and(|o| o != ci) {
            continue;
        }
        let (fam1, fam2) = (c["fam1"].as_i64().unwrap(), c["fam2"].as_i64().unwrap());
        let f1 = face(c["brep1"].as_str().unwrap());
        let f2 = face(c["brep2"].as_str().unwrap());
        let s1: SurfaceAdaptor = BRepAdaptorSurface::new(&f1, true).unwrap().to_surface();
        let s2: SurfaceAdaptor = BRepAdaptorSurface::new(&f2, true).unwrap().to_surface();
        for g in c["recs"].as_array().unwrap() {
            let k = g["k"].as_str().unwrap();
            let a = fs(&g["a"]);
            let mut r = Rec::default();
            match k {
                "ss" => r.q(|o| {
                    let e = ExtSS::with_ranges(&s1, &s2, [a[0], a[1], a[2], a[3]], [a[4], a[5], a[6], a[7]], a[8], a[9])?;
                    o.push(b(e.is_done()));
                    if !e.is_done() {
                        return Ok(());
                    }
                    let n = e.nb_ext()?;
                    o.extend([b(e.is_parallel()?), n as f64]);
                    for i in 1..=n {
                        o.push(e.square_distance(i)?);
                    }
                    if e.is_parallel()? {
                        return Ok(());
                    }
                    for i in 1..=n {
                        let (p, q) = e.points(i)?;
                        let ((u1, v1), (u2, v2)) = (p.parameter(), q.parameter());
                        o.extend([u1, v1]);
                        p3(o, p.value());
                        o.extend([u2, v2]);
                        p3(o, q.value());
                    }
                    Ok(())
                }),
                "api" => {
                    let gs1 = occt_topo::brep::tool::surface_transformed(&f1).unwrap().unwrap();
                    let gs2 = occt_topo::brep::tool::surface_transformed(&f2).unwrap().unwrap();
                    r.q(|o| {
                        let x = ExtremaSurfaceSurface::with_bounds(&gs1, &gs2, [a[0], a[1], a[2], a[3]], [a[4], a[5], a[6], a[7]])?;
                        let n = x.nb_extrema();
                        o.push(n as f64);
                        for i in 1..=n {
                            let (p, q) = x.points(i)?;
                            let (u1, v1, u2, v2) = x.parameters(i)?;
                            o.extend([x.distance(i)?, u1, v1, u2, v2]);
                            p3(o, p);
                            p3(o, q);
                        }
                        if n > 0 {
                            let (p, q) = x.nearest_points()?;
                            let (u1, v1, u2, v2) = x.lower_distance_parameters()?;
                            o.extend([x.lower_distance()?, u1, v1, u2, v2]);
                            p3(o, p);
                            p3(o, q);
                        }
                        Ok(())
                    })
                }
                "loc" => r.q(|o| {
                    let l = GenLocateExtSS::new(&s1, &s2, a[0], a[1], a[2], a[3], a[4], a[5])?;
                    o.push(b(l.is_done()));
                    if !l.is_done() {
                        return Ok(());
                    }
                    let (p, q) = (l.point_on_s1()?, l.point_on_s2()?);
                    let ((u1, v1), (u2, v2)) = (p.parameter(), q.parameter());
                    o.extend([l.square_distance()?, u1, v1]);
                    p3(o, p.value());
                    o.extend([u2, v2]);
                    p3(o, q.value());
                    Ok(())
                }),
                _ => panic!("record {k}"),
            }
            if r.ni {
                skipped += 1;
                continue;
            }
            let before = tl.bad;
            tl.check(&r, &format!("case {ci} fams {fam1}/{fam2} {k}"), g);
            let e = kinds.entry(k.to_string()).or_default();
            e.0 += 1;
            e.1 += tl.bad - before;
        }
    }
    for (k, (n, b)) in &kinds {
        eprintln!("{k}: {n} records, {b} bad");
    }
    eprintln!("skipped (not ported): {skipped}");
    tl.finish("extrema2_ss");
}

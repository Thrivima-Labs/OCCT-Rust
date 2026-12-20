//! Curve/surface intersection against goldens/extrema2_ics.json (oracle/extrema2_ics.cpp):
//! IntCurveSurface_HInter (IntAna, quadric/curve root finder, polyhedral path), its pieces
//! (ThePolyhedronOfHInter, ThePolygonOfHInter, TheInterferenceOfHInter), GeomAPI_IntCS and
//! IntCurvesFace_Intersector (UseBToler false, restricted or not).
mod common;
use common::curves::{build_curve, In};
use common::*;
use occt_bnd::BndBox;
use occt_brepadaptor::BRepAdaptorSurface;
use occt_extrema2::int_cs::curves_face::CurvesFaceIntersector;
use occt_extrema2::int_cs::intf::{Interference, PIType};
use occt_extrema2::int_cs::polygon::Polygon;
use occt_extrema2::int_cs::polyhedron::Polyhedron;
use occt_extrema2::int_cs::{HInter, IntCS, TransitionOnCurve};
use occt_geom::{BSplineCurve, Curve, CurveType, GeomAdaptorCurve, TrimmedCurve};
use occt_gp::Pnt;
use occt_topo::top_abs::State;
use occt_topo::{Explorer, Face, ShapeEnum};
use std::sync::Arc;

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
fn trans(t: TransitionOnCurve) -> f64 {
    match t {
        TransitionOnCurve::Tangent => 0.0,
        TransitionOnCurve::In => 1.0,
        TransitionOnCurve::Out => 2.0,
    }
}
fn pit(t: PIType) -> f64 {
    match t {
        PIType::External => 0.0,
        PIType::Face => 1.0,
        PIType::Edge => 2.0,
        PIType::Vertex => 3.0,
    }
}
fn state_id(s: State) -> f64 {
    match s {
        State::In => 0.0,
        State::Out => 1.0,
        State::On => 2.0,
        State::Unknown => 3.0,
    }
}
fn put_box(o: &mut Vec<f64>, bx: &BndBox) {
    o.push(b(bx.is_void()));
    if bx.is_void() {
        return;
    }
    let (a, bb, c, d, e, f) = bx.get().expect("non-void box");
    o.extend([a, bb, c, d, e, f]);
}

/// The B-spline of kind 5 in oracle/extrema2_ics.cpp: clamped, uniform knots.
fn pole_spline(e: &[f64]) -> Curve {
    let deg = e[1] as usize;
    let np = e[2] as usize;
    let poles: Vec<Pnt> = (0..np).map(|i| Pnt::new(e[3 + 3 * i], e[4 + 3 * i], e[5 + 3 * i])).collect();
    let nk = np - deg + 1;
    let knots: Vec<f64> = (1..=nk).map(|i| (i - 1) as f64).collect();
    let mut mults = vec![1i32; nk];
    mults[0] = (deg + 1) as i32;
    mults[nk - 1] = (deg + 1) as i32;
    Curve::BSpline(BSplineCurve::new(poles, knots, mults, deg as i32, false).expect("poleSpline"))
}

#[test]
fn extrema2_ics() {
    let mut tl = Tally::default();
    let mut kinds = std::collections::BTreeMap::<String, (u64, u64)>::new();
    let only = std::env::var("E2_ONLY").ok().map(|s| s.parse::<usize>().unwrap());
    let mut skipped = 0;
    for (ci, c) in golden("extrema2_ics").iter().enumerate() {
        if only.is_some_and(|o| o != ci) {
            continue;
        }
        let fam = c["fam"].as_i64().unwrap();
        let kind = c["kind"].as_i64().unwrap();
        let shape = occt_topo::brep_tools::read(c["brep"].as_str().unwrap()).unwrap().shape;
        let ex = Explorer::find(&shape, ShapeEnum::Face);
        let face = Face::from_shape_unchecked(ex.current().clone());
        let s = BRepAdaptorSurface::new(&face, true).unwrap().to_surface();
        let gs = occt_topo::brep::tool::surface_transformed(&face).unwrap().unwrap();
        let ca = fs(&c["c"]);
        let raw_curve = if kind == 5 { pole_spline(&ca) } else { build_curve(&mut In { a: &ca, i: 0 }).expect("curve") };
        let hc = Arc::new(raw_curve);
        let bd = fs(&c["b"]);
        let (f, l, keep_inf) = (bd[0], bd[1], bd[2] != 0.0);
        let ac = if keep_inf { GeomAdaptorCurve::new(&hc).unwrap() } else { GeomAdaptorCurve::with_bounds(&hc, f, l).unwrap() };
        for g in c["recs"].as_array().unwrap() {
            let k = g["k"].as_str().unwrap();
            let a = fs(&g["a"]);
            let mut r = Rec::default();
            match k {
                "hi" => r.q(|o| {
                    let h = HInter::perform(&ac, &s)?;
                    o.push(b(h.is_done()));
                    if !h.is_done() {
                        return Ok(());
                    }
                    let n = h.nb_points()?;
                    o.extend([b(h.is_parallel()), n as f64]);
                    for p in &h.points {
                        p3(o, p.p);
                        o.extend([p.u, p.v, p.w, trans(p.trans)]);
                    }
                    o.push(h.nb_segments()? as f64);
                    Ok(())
                }),
                "ph" => r.q(|o| {
                    let (nbu, nbv) = (a[0] as i32, a[1] as i32);
                    let (a1, b1, a2, b2) = (a[2], a[3], a[4], a[5]);
                    let np = a[6] as i32;
                    let ph = Polyhedron::new(&s, nbu, nbv, a1, b1, a2, b2)?;
                    o.extend([ph.deflection_over_estimation(), ph.border_deflection()]);
                    put_box(o, ph.bounding());
                    o.push(ph.nb_triangles() as f64);
                    let cb = ph.components_bounding();
                    put_box(o, &cb[0]);
                    put_box(o, &cb[cb.len() - 1]);
                    let pg = Polygon::with_range(&ac, f, l, np)?;
                    o.push(pg.deflection_over_estimation());
                    put_box(o, pg.bounding());
                    let itf = Interference::new(&pg, &ph)?;
                    let n = itf.points.len();
                    o.push(n as f64);
                    for sp in itf.points.iter().take(40) {
                        p3(o, sp.pnt);
                        o.extend([
                            pit(sp.dim_obje),
                            sp.index_o2 as f64,
                            sp.param_obje,
                            pit(sp.dim_tool),
                            sp.index_t1 as f64,
                            sp.index_t2 as f64,
                        ]);
                    }
                    Ok(())
                }),
                "pp" => r.q(|o| {
                    let (nbu, nbv) = (a[0] as i32, a[1] as i32);
                    let (a1, b1, a2, b2) = (a[2], a[3], a[4], a[5]);
                    let np = a[6] as i32;
                    let ph = Polyhedron::new(&s, nbu, nbv, a1, b1, a2, b2)?;
                    let pg = Polygon::with_range(&ac, f, l, np)?;
                    let h = HInter::perform_polygon_polyhedron(&ac, &pg, &s, &ph)?;
                    o.extend([b(h.is_done()), h.nb_points()? as f64]);
                    for p in &h.points {
                        p3(o, p.p);
                        o.extend([p.u, p.v, p.w, trans(p.trans)]);
                    }
                    Ok(())
                }),
                "api" => r.q(|o| {
                    let tc = Arc::new(Curve::Trimmed(TrimmedCurve::new(hc.clone(), a[0], a[1], true, false)?));
                    let tac = GeomAdaptorCurve::new(&tc)?;
                    let sa = occt_brepadaptor::SurfaceAdaptor::Geom(occt_geom::GeomAdaptorSurface::new(&gs)?);
                    let g = IntCS::new(&tac, &sa)?;
                    let n = g.nb_points()?;
                    o.extend([b(g.is_done()), n as f64]);
                    for i in 1..=n {
                        let (u, v, w) = g.parameters(i)?;
                        p3(o, g.point(i)?);
                        o.extend([u, v, w]);
                    }
                    Ok(())
                }),
                "ifs" => r.q(|o| {
                    let (restr, pmin, pmax) = (a[0] != 0.0, a[1], a[2]);
                    let mut ifs = CurvesFaceIntersector::new(&face, restr)?;
                    if ac.get_type() == CurveType::Line {
                        ifs.perform(&ac.line()?, pmin, pmax)?;
                    } else {
                        ifs.perform_curve(&ac, pmin, pmax)?;
                    }
                    let n = if ifs.is_done() { ifs.nb_pnt() } else { 0 };
                    o.extend([b(ifs.is_done()), n as f64]);
                    if ifs.is_done() {
                        for i in 1..=n {
                            p3(o, ifs.pnt(i));
                            o.extend([
                                ifs.u_parameter(i),
                                ifs.v_parameter(i),
                                ifs.w_parameter(i),
                                trans(ifs.transition(i)),
                                state_id(ifs.state(i)),
                            ]);
                        }
                    }
                    o.push(b(ifs.is_parallel()));
                    put_box(o, &ifs.bounding());
                    Ok(())
                }),
                _ => panic!("record {k}"),
            }
            if r.ni {
                skipped += 1;
                continue;
            }
            let before = tl.bad;
            tl.check(&r, &format!("case {ci} fam {fam} kind {kind} {k}"), g);
            let e = kinds.entry(format!("{k} fam {fam}")).or_default();
            e.0 += 1;
            e.1 += tl.bad - before;
        }
    }
    for (k, (n, bad)) in &kinds {
        if *bad > 0 {
            eprintln!("{k}: {n} records, {bad} bad");
        }
    }
    eprintln!("skipped (not ported): {skipped}");
    tl.finish("extrema2_ics");
}

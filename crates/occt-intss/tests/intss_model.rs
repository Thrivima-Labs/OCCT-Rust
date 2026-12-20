//! IntPatch data model against OCCT 8.0.2 (goldens/intss_model.json, goldens/intss_model_pl.json written by
//! oracle/intss_model.cpp): every case replays the oracle's recipe (surfaces, line, vertices, edit script) and
//! compares the whole line dump.

mod common;

use common::*;
use occt_gp::{Ax2, Circ, Cone, Cylinder, Dir, Elips, Hypr, Lin, Parab, Sphere};
use occt_intana::{IntQuadQuad, Quadric};
use occt_intss::adaptor::topol_tool::TopolTool;
use occt_intss::adaptor::HVertex;
use occt_intss::intpatch::aline::ALine;
use occt_intss::intpatch::gline::GLine;
use occt_intss::intpatch::line::{curvature_radius_of_inters_line, Line, LineTrans};
use occt_intss::intpatch::point::Point;
use occt_intss::intpatch::rline::RLine;
use occt_intss::intpatch::wline::{WLType, WLine};
use occt_intss::intsurf::PntOn2S;
use occt_testkit::{f, fs, golden, Agreement};
use occt_topo::top_abs::Orientation;
use serde_json::Value;
use std::sync::Arc;

fn make_vtx(v: &Value, t1: &TopolTool, t2: &TopolTool) -> Point {
    let p = fs(&v["p"]);
    let mut pt = Point::new();
    pt.set_value_tol(&pnt(&p), f(&v["tol"]), bo(&v["tg"]));
    pt.set_parameters(p[3], p[4], p[5], p[6]);
    pt.set_parameter(f(&v["par"]));
    for (k, t) in [(1, t1), (2, t2)] {
        let s = &v[format!("s{k}")];
        let first = k == 1;
        if bo(&s["vx"]) {
            let hv = if bo(&s["vnull"]) {
                None
            } else {
                let h = fs(&s["hv"]);
                Some(Arc::new(HVertex::new(
                    occt_gp::Pnt2d::new(h[0], h[1]),
                    Orientation::from_i32(h[2] as i32).unwrap(),
                    1e-7,
                )))
            };
            pt.set_vertex(first, hv);
        }
        let a = i(&s["arc"]);
        if a != -100 {
            pt.set_arc(first, arc(t, a), f(&s["pa"]), transition(&s["tl"]), transition(&s["ta"]));
        }
    }
    pt.set_multiple(bo(&v["mu"]));
    pt
}

fn line_trans(v: &Value) -> (LineTrans, bool) {
    let a: Vec<i64> = v.as_array().unwrap().iter().map(i).collect();
    let lt = match a[0] {
        0 => LineTrans::Trans(type_trans(a[1]), type_trans(a[2])),
        1 => LineTrans::Situ(situation(a[1]), situation(a[2])),
        _ => LineTrans::Undecided,
    };
    (lt, a[3] != 0)
}

/// Replays the edit script; returns the indices of the ops that failed.
fn run_ops(l: &mut Line, inp: &Value, t1: &TopolTool, t2: &TopolTool) -> Vec<i64> {
    let vs = inp["vs"].as_array().unwrap();
    let mut errs = Vec::new();
    for (n, o) in inp["ops"].as_array().unwrap().iter().enumerate() {
        let k = i(&o["k"]) as i32;
        let v = || make_vtx(&vs[i(&o["v"]) as usize], t1, t2);
        let ok: bool = match o["op"].as_str().unwrap() {
            "add" | "addp" => {
                let pre = o["op"] == "addp";
                match l {
                    Line::G(g) => g.add_vertex(&v()),
                    Line::A(a) => a.add_vertex(&v()),
                    Line::R(r) => r.add_vertex(&v(), pre),
                    Line::W(w) => w.add_vertex(&v(), pre),
                }
                true
            }
            "first" => {
                match l {
                    Line::G(g) => g.set_first_point(k),
                    Line::A(a) => a.set_first_point(k),
                    Line::R(r) => r.set_first_point(k),
                    Line::W(w) => w.set_first_point(k),
                }
                true
            }
            "last" => {
                match l {
                    Line::G(g) => g.set_last_point(k),
                    Line::A(a) => a.set_last_point(k),
                    Line::R(r) => r.set_last_point(k),
                    Line::W(w) => w.set_last_point(k),
                }
                true
            }
            "replace" => {
                match l {
                    Line::G(g) => g.replace(k, &v()),
                    Line::A(a) => a.replace(k, &v()),
                    Line::R(r) => r.replace(k, &v()),
                    Line::W(w) => w.replace(k, &v()),
                }
                true
            }
            "cvp" => l.compute_vertex_parameters(f(&o["tol"])).is_ok(),
            "rev" => match l {
                Line::G(_) => false,
                _ => {
                    l.vertex_mut(k).reverse_transition();
                    true
                }
            },
            "remove" => match l {
                Line::R(r) => r.remove_vertex(k).is_ok(),
                Line::W(w) => w.remove_vertex(k).is_ok(),
                _ => true,
            },
            "clear" => {
                match l {
                    Line::R(r) => r.clear_vertexes(),
                    Line::W(w) => w.clear_vertexes(),
                    _ => {}
                }
                true
            }
            "insert" => {
                if let Line::W(w) = l {
                    w.insert_vertex_before(k, &v());
                }
                true
            }
            other => panic!("op {other}"),
        };
        if !ok {
            errs.push(n as i64);
        }
    }
    errs
}

fn check_line(c: &Value, l: &mut Line, t1: &TopolTool, t2: &TopolTool, agr: &mut Agreement, errs_agreed: &mut u64) {
    let errs = run_ops(l, &c["in"], t1, t2);
    let occt_errs: Vec<i64> = c["errs"].as_array().unwrap().iter().map(i).collect();
    assert_eq!(errs, occt_errs, "case {}: failing ops differ", c["id"]);
    *errs_agreed += errs.len() as u64;
    if let Err(bad) = compare_line(l, &c["out"], Some(t1), Some(t2), agr) {
        panic!("case {} ({}): {} mismatches, first: {:?}", c["id"], c["op"], bad.len(), &bad[..bad.len().min(6)]);
    }
}

#[test]
fn model_points_glines_alines() {
    let mut agr_pt = Agreement::default();
    let mut agr_g = Agreement::default();
    let mut agr_a = Agreement::default();
    let mut agr_q = Agreement::default();
    let mut agr_c = Agreement::default();
    let (mut n_pt, mut n_g, mut n_a, mut n_c, mut errs_g, mut errs_a, mut q_err) = (0, 0, 0, 0, 0u64, 0u64, 0);
    for c in golden("intss_model") {
        let inp = &c["in"];
        let s1 = surface(&inp["s1"]);
        let s2 = surface(&inp["s2"]);
        match c["op"].as_str().unwrap() {
            "point" => {
                let t1 = TopolTool::new(&s1).unwrap();
                let t2 = TopolTool::new(&s2).unwrap();
                let mut p = make_vtx(&inp["v"], &t1, &t2);
                let mut bad = Vec::new();
                compare_json(&point_json(&p, Some(&t1), Some(&t2)), &c["out"], "pt", &mut agr_pt, &mut bad);
                p.reverse_transition();
                compare_json(&point_json(&p, Some(&t1), Some(&t2)), &c["rev"], "rev", &mut agr_pt, &mut bad);
                let mut q = p.clone();
                q.set_value_tol(&occt_gp::Pnt::new(1.0, 2.0, 3.0), 0.5, true);
                compare_json(&point_json(&q, Some(&t1), Some(&t2)), &c["reset"], "reset", &mut agr_pt, &mut bad);
                assert!(bad.is_empty(), "case {}: {bad:?}", c["id"]);
                n_pt += 1;
            }
            "gline" => {
                let t1 = TopolTool::new(&s1).unwrap();
                let t2 = TopolTool::new(&s2).unwrap();
                let (lt, tang) = line_trans(&inp["lt"]);
                let ax = fs(&inp["ax"]);
                let r = fs(&inp["r"]);
                let p = pnt(&ax[0..3]);
                let nd = Dir::new(ax[3], ax[4], ax[5]).unwrap();
                let xd = Dir::new(ax[6], ax[7], ax[8]).unwrap();
                let g = match i(&inp["gt"]) {
                    0 => GLine::from_lin(&Lin::from_pnt_dir(p, nd), tang, lt).unwrap(),
                    gt => {
                        let a2 = Ax2::new(p, nd, xd).unwrap();
                        match gt {
                            1 => GLine::from_circ(&Circ::new(a2, r[0]).unwrap(), tang, lt),
                            2 => GLine::from_elips(&Elips::new(a2, r[0], r[1]).unwrap(), tang, lt),
                            3 => GLine::from_parab(&Parab::new(a2, r[0]).unwrap(), tang, lt),
                            _ => GLine::from_hypr(&Hypr::new(a2, r[0], r[1]).unwrap(), tang, lt),
                        }
                    }
                };
                let mut l = Line::G(g);
                check_line(&c, &mut l, &t1, &t2, &mut agr_g, &mut errs_g);
                n_g += 1;
            }
            "aline" => {
                let t1 = TopolTool::new(&s1).unwrap();
                let t2 = TopolTool::new(&s2).unwrap();
                let q = &inp["quad"];
                let v = fs(&q["v"]);
                let a1 = ax3(&q["a1"]);
                let a2 = ax3(&q["a2"]);
                let quad = match i(&q["q"]) {
                    0 => Quadric::from_sphere(&Sphere::new(a2, v[2]).unwrap()),
                    1 => Quadric::from_cylinder(&Cylinder::new(a2, v[2]).unwrap()),
                    _ => Quadric::from_cone(&Cone::new(a2, v[3], v[2]).unwrap()),
                };
                let iqq = if i(&q["c"]) == 0 {
                    IntQuadQuad::cylinder(&Cylinder::new(a1, v[0]).unwrap(), &quad, v[4])
                } else {
                    IntQuadQuad::cone(&Cone::new(a1, v[1], v[0]).unwrap(), &quad, v[4])
                };
                let curve = *iqq.curve(i(&inp["ci"]) as i32).unwrap();
                let (lt, tang) = line_trans(&inp["lt"]);
                let al = ALine::new(&curve, tang, lt);
                // Value / D1 / FindParameter
                for qq in c["q"].as_array().unwrap() {
                    let t = f(&qq["t"]);
                    let r = (|| -> occt_intss::Result<_> {
                        let p = al.value(t)?;
                        let d1 = al.d1(t)?;
                        let fp = al.find_parameter(&p)?;
                        Ok((p, d1, fp))
                    })();
                    match (r, qq.get("e")) {
                        (Err(_), Some(_)) => q_err += 1,
                        (Ok((p, (p1, d), fp)), None) => {
                            agr_q.check_all("value", &[p.x(), p.y(), p.z()], &fs(&qq["v"]));
                            agr_q.check_all("d1p", &[p1.x(), p1.y(), p1.z()], &fs(&qq["d1p"]));
                            assert_eq!(d.is_some(), bo(&qq["d1ok"]), "case {} d1ok", c["id"]);
                            if let Some(d) = d {
                                agr_q.check_all("d1", &[d.x(), d.y(), d.z()], &fs(&qq["d1"]));
                            }
                            agr_q.check_all("fp", &fp, &fs(&qq["fp"]));
                        }
                        (r, e) => panic!("case {}: error disagreement at {t}: {:?} vs {:?}", c["id"], r.err(), e),
                    }
                }
                let mut l = Line::A(al);
                check_line(&c, &mut l, &t1, &t2, &mut agr_a, &mut errs_a);
                n_a += 1;
            }
            "curv" => {
                for qq in c["q"].as_array().unwrap() {
                    let v = fs(qq);
                    let mut p = PntOn2S::new();
                    p.set_value(&occt_gp::Pnt::new(0.0, 0.0, 0.0), v[0], v[1], v[2], v[3]);
                    let r = curvature_radius_of_inters_line(&s1, &s2, &p).unwrap();
                    agr_c.check(|| format!("case {} curv", c["id"]), r, v[4]);
                }
                n_c += 1;
            }
            other => panic!("op {other}"),
        }
    }
    eprintln!("points {n_pt}, glines {n_g} ({errs_g} failing ops agreed), alines {n_a} ({errs_a} agreed, {q_err} query throws agreed), curvature {n_c}");
    agr_pt.assert_within("point", 0);
    agr_g.assert_within("gline", 0);
    agr_a.assert_within("aline", 0);
    agr_q.assert_within("aline value/d1/find_parameter", 0);
    agr_c.assert_within("curvature radius", 0);
}

#[test]
fn model_rlines_wlines() {
    let mut agr_r = Agreement::default();
    let mut agr_w = Agreement::default();
    let (mut n_r, mut n_w, mut errs_r, mut errs_w, mut boxes) = (0, 0, 0u64, 0u64, 0);
    for c in golden("intss_model_pl") {
        let inp = &c["in"];
        let s1 = surface(&inp["s1"]);
        let s2 = surface(&inp["s2"]);
        let t1 = TopolTool::new(&s1).unwrap();
        let t2 = TopolTool::new(&s2).unwrap();
        let (lt, tang) = line_trans(&inp["lt"]);
        let pts = fs(&inp["pts"]);
        match c["op"].as_str().unwrap() {
            "rline" => {
                let mut r = RLine::new(tang, lt);
                if bo(&inp["poly"]) {
                    r.add(line_on_2s(&pts));
                }
                let (a1, a2) = (i(&inp["a1"]), i(&inp["a2"]));
                if a1 != -100 {
                    r.set_arc_on_s1(arc(&t1, a1));
                }
                if a2 != -100 {
                    r.set_arc_on_s2(arc(&t2, a2));
                }
                let mut l = Line::R(r);
                check_line(&c, &mut l, &t1, &t2, &mut agr_r, &mut errs_r);
                n_r += 1;
            }
            "wline" => {
                let mut w = WLine::new(line_on_2s(&pts), tang, lt);
                let per = fs(&inp["per"]);
                w.set_period(per[0], per[1], per[2], per[3]);
                w.set_creating_way_info([WLType::Unknown, WLType::ImpImp, WLType::ImpPrm, WLType::PrmPrm][i(&inp["way"]) as usize]);
                let (a1, a2) = (i(&inp["a1"]), i(&inp["a2"]));
                if a1 != -100 {
                    w.set_arc_on_s1(arc(&t1, a1));
                }
                if a2 != -100 {
                    w.set_arc_on_s2(arc(&t2, a2));
                }
                w.enable_purging(bo(&inp["purge"]));
                let mut l = Line::W(w);
                check_line(&c, &mut l, &t1, &t2, &mut agr_w, &mut errs_w);
                let w = l.as_wline_mut().unwrap();
                for b in inp["box"].as_array().unwrap() {
                    let p = fs(&b["p"]);
                    let q = fs(&b["q"]);
                    let q = occt_gp::Pnt2d::new(q[0], q[1]);
                    let got = [w.is_out_box(&pnt(&p)) as i64, w.is_out_surf1_box(&q) as i64, w.is_out_surf2_box(&q) as i64];
                    let exp: Vec<i64> = b["r"].as_array().unwrap().iter().map(i).collect();
                    assert_eq!(got.to_vec(), exp, "case {} boxes", c["id"]);
                    boxes += 1;
                }
                n_w += 1;
            }
            other => panic!("op {other}"),
        }
    }
    eprintln!("rlines {n_r} ({errs_r} failing ops agreed), wlines {n_w} ({errs_w} agreed, {boxes} box queries equal)");
    agr_r.assert_within("rline", 0);
    agr_w.assert_within("wline", 0);
}

fn box_json(b: &occt_bnd::BndBox2d) -> Vec<f64> {
    let (a, c, d, e) = b.get().unwrap();
    vec![a, c, d, e, b.get_gap()]
}
fn poly_pts<P: occt_intss::intpatch::poly::Polygo>(p: &P) -> Vec<f64> {
    (1..=p.nb_points()).flat_map(|k| { let q = p.point(k); [q.x(), q.y()] }).collect()
}

#[test]
fn model_polygons() {
    use occt_intss::intpatch::poly::{PolyArc, PolyLine, Polygo, Polygon2d};
    let mut agr_l = Agreement::default();
    let mut agr_a = Agreement::default();
    let (mut n_l, mut n_a, mut e_a) = (0, 0, 0);
    for c in golden("intss_model_poly") {
        let inp = &c["in"];
        let o = &c["out"];
        match c["op"].as_str().unwrap() {
            "polyline" => {
                let pts = fs(&inp["pts"]);
                let defl = f(&inp["defl"]);
                let first = bo(&inp["first"]);
                let w = WLine::new(line_on_2s(&pts), false, LineTrans::Undecided);
                let mut r = RLine::new(false, LineTrans::Undecided);
                r.add(line_on_2s(&pts));
                let mut pl = if defl < 0.0 { PolyLine::new() } else { PolyLine::with_deflection(defl) };
                if bo(&inp["w"]) {
                    pl.set_wline(first, &w).unwrap();
                } else {
                    pl.set_rline(first, &r).unwrap();
                }
                assert_eq!(pl.nb_points() as i64, i(&o["n"]), "case {}", c["id"]);
                assert_eq!(pl.nb_segments() as i64, i(&o["ns"]), "case {}", c["id"]);
                assert_eq!(pl.closed(), bo(&o["closed"]));
                agr_l.check_all("pts", &poly_pts(&pl), &fs(&o["pts"]));
                agr_l.check(|| format!("case {} err", c["id"]), pl.error(), f(&o["err"]));
                agr_l.check(|| "defl".into(), pl.deflection_over_estimation(), f(&o["defl"]));
                agr_l.check_all("box", &box_json(pl.bounding()), &fs(&o["box"]));
                pl.reset_error();
                agr_l.check(|| "reset".into(), pl.error(), f(&o["reset"]));
                n_l += 1;
            }
            "polyarc" => {
                let a = &inp["arc"];
                let surf;
                let arc_h: occt_intss::adaptor::HCurve2d = match a["k"].as_str().unwrap() {
                    "tool" => {
                        surf = surface(&a["s"]);
                        let t = TopolTool::new(&surf).unwrap();
                        t.arcs()[i(&a["i"]) as usize].clone()
                    }
                    k => {
                        use occt_geom::geom2d::{Circle2d, Curve2d, Ellipse2d};
                        let v = fs(&a["v"]);
                        let ax = occt_gp::Ax2d::new(occt_gp::Pnt2d::new(v[0], v[1]), occt_gp::Dir2d::new(v[2], v[3]).unwrap());
                        let g = if k == "circ" {
                            Curve2d::Circle(Circle2d::new(&ax, v[4], v[6] != 0.0).unwrap())
                        } else {
                            Curve2d::Ellipse(Ellipse2d::new(&ax, v[4], v[5], v[6] != 0.0).unwrap())
                        };
                        let ad = occt_geom::Geom2dAdaptorCurve::new(&Arc::new(g)).unwrap();
                        #[allow(clippy::arc_with_non_send_sync)]
                        Arc::new(occt_brepadaptor::Curve2dAdaptor::Geom(ad))
                    }
                };
                let mut bx = occt_bnd::BndBox2d::default();
                if !inp["box"].is_null() {
                    let b = fs(&inp["box"]);
                    bx.update(b[0], b[1], b[2], b[3]);
                    if b[4] != 0.0 {
                        bx.set_gap(b[4]);
                    }
                }
                let p = fs(&inp["p"]);
                let r = PolyArc::new(&arc_h, i(&inp["ns"]) as i32, p[0], p[1], &bx);
                match (r, o.get("e")) {
                    (Err(_), Some(_)) => e_a += 1,
                    (Ok(mut pa), None) => {
                        assert_eq!(pa.nb_points() as i64, i(&o["n"]));
                        assert_eq!(pa.closed(), bo(&o["closed"]), "case {} closed", c["id"]);
                        agr_a.check_all("pts", &poly_pts(&pa), &fs(&o["pts"]));
                        let prm: Vec<f64> = (1..=pa.nb_points()).map(|k| pa.parameter(k)).collect();
                        agr_a.check_all("prm", &prm, &fs(&o["prm"]));
                        agr_a.check(|| format!("case {} err", c["id"]), pa.error(), f(&o["err"]));
                        agr_a.check_all("box", &box_json(pa.bounding()), &fs(&o["box"]));
                        let off = fs(&inp["off"]);
                        pa.set_offset(off[0], off[1]);
                        agr_a.check_all("opts", &poly_pts(&pa), &fs(&o["opts"]));
                        agr_a.check_all("obox", &box_json(pa.bounding()), &fs(&o["obox"]));
                    }
                    (r, e) => panic!("case {}: error disagreement {:?} vs {:?}", c["id"], r.err(), e),
                }
                n_a += 1;
            }
            other => panic!("op {other}"),
        }
    }
    eprintln!("polylines {n_l}, polyarcs {n_a} ({e_a} throws agreed)");
    agr_l.assert_within("polyline", 0);
    agr_a.assert_within("polyarc", 0);
}

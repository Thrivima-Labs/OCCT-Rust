//! IntPatch_ALineToWLine against OCCT 8.0.2 (goldens/intss_model_a2w.json written by oracle/intss_model_a2w.cpp):
//! analytic lines of IntAna_IntQuadQuad with vertices, sampled into walking lines; the line points are compared
//! on the oracle's sample (at most 61 per line, see `sampled` there) plus their count.

mod common;

use common::*;
use occt_gp::{Cone, Cylinder, Sphere};
use occt_intana::{IntQuadQuad, Quadric as AnaQuadric};
use occt_intss::adaptor::topol_tool::TopolTool;
use occt_intss::intpatch::aline::ALine;
use occt_intss::intpatch::aline_to_wline::ALineToWLine;
use occt_intss::intpatch::line::{Line, LineTrans};
use occt_intss::intpatch::point::Point;
use occt_intss::intsurf::quadric::Quadric;
use occt_testkit::{f, fs, golden, Agreement};
use serde_json::{json, Value};

/// The oracle's `sampled`: "pts" cut to every stride-th point and the last, "np" the count.
fn sampled(mut j: Value) -> Value {
    let Some(p) = j.get("pts").cloned() else { return j };
    let v = p.as_array().unwrap();
    let n = v.len() / 7;
    let stride = if n <= 61 { 1 } else { n.div_ceil(60) };
    let mut o = Vec::new();
    for k in 0..n {
        if k % stride != 0 && k != n - 1 {
            continue;
        }
        o.extend_from_slice(&v[k * 7..k * 7 + 7]);
    }
    j["np"] = json!(n);
    j["pts"] = Value::Array(o);
    j
}

#[test]
fn model_aline_to_wline() {
    let mut agr = Agreement::default();
    let (mut n_cases, mut n_lines, mut n_pts) = (0, 0, 0u64);
    for c in golden("intss_model_a2w") {
        let inp = &c["in"];
        let q = &inp["quad"];
        let v = fs(&q["v"]);
        let (a1, a2) = (ax3(&q["a1"]), ax3(&q["a2"]));
        let (qk, ck) = (i(&q["q"]), i(&q["c"]));
        let quad = match qk {
            0 => AnaQuadric::from_sphere(&Sphere::new(a2, v[2]).unwrap()),
            1 => AnaQuadric::from_cylinder(&Cylinder::new(a2, v[2]).unwrap()),
            _ => AnaQuadric::from_cone(&Cone::new(a2, v[3], v[2]).unwrap()),
        };
        let iqq = if ck == 0 {
            IntQuadQuad::cylinder(&Cylinder::new(a1, v[0]).unwrap(), &quad, v[4])
        } else {
            IntQuadQuad::cone(&Cone::new(a1, v[1], v[0]).unwrap(), &quad, v[4])
        };
        let curve = *iqq.curve(i(&inp["ci"]) as i32).unwrap();
        let lt: Vec<i64> = inp["lt"].as_array().unwrap().iter().map(i).collect();
        let trans = match lt[0] {
            0 => LineTrans::Trans(type_trans(lt[1]), type_trans(lt[2])),
            1 => LineTrans::Situ(situation(lt[1]), situation(lt[2])),
            _ => LineTrans::Undecided,
        };
        let mut al = ALine::new(&curve, lt[3] != 0, trans);
        let q1 = if ck == 0 {
            Quadric::from_cylinder(&Cylinder::new(a1, v[0]).unwrap())
        } else {
            Quadric::from_cone(&Cone::new(a1, v[1], v[0]).unwrap())
        };
        let q2 = match qk {
            0 => Quadric::from_sphere(&Sphere::new(a2, v[2]).unwrap()),
            1 => Quadric::from_cylinder(&Cylinder::new(a2, v[2]).unwrap()),
            _ => Quadric::from_cone(&Cone::new(a2, v[3], v[2]).unwrap()),
        };
        for vt in inp["vs"].as_array().unwrap() {
            let vt = fs(vt);
            let p = al.value(vt[0]).unwrap();
            let (u1, v1) = q1.parameters(&p);
            let (u2, v2) = q2.parameters(&p);
            let mut pt = Point::new();
            pt.set_value_tol(&p, vt[1], false);
            pt.set_parameters(u1, v1, u2, v2);
            pt.set_parameter(vt[0]);
            al.add_vertex(&pt);
        }
        // The two surfaces, as the oracle builds them (Surf JSON of the quadrics, untrimmed).
        let s1j = if ck == 0 {
            json!({"k": "cyl", "ax": q["a1"], "r": v[0]})
        } else {
            json!({"k": "con", "ax": q["a1"], "ang": v[1], "r": v[0]})
        };
        let s2j = match qk {
            0 => json!({"k": "sph", "ax": q["a2"], "r": v[2]}),
            1 => json!({"k": "cyl", "ax": q["a2"], "r": v[2]}),
            _ => json!({"k": "con", "ax": q["a2"], "ang": v[3], "r": v[2]}),
        };
        let (s1, s2) = (surface(&s1j), surface(&s2j));
        let (t1, t2) = (TopolTool::new(&s1).unwrap(), TopolTool::new(&s2).unwrap());
        let mut a2w = ALineToWLine::new(&s1, &s2, i(&inp["nb"]) as i32).unwrap();
        let tol3d = f(&inp["tol3d"]);
        if tol3d > 0.0 {
            a2w.set_tol3d(tol3d);
        }
        let mut lines = Vec::new();
        let r = if inp["range"].is_null() {
            a2w.make_wline(&mut al, &mut lines)
        } else {
            let rg = fs(&inp["range"]);
            a2w.make_wline_range(&mut al, rg[0], rg[1], &mut lines)
        };
        let o = &c["out"];
        match (r, o.get("e")) {
            (Err(e), None) => panic!("case {}: port error {e:?}", c["id"]),
            (Ok(()), Some(_)) => panic!("case {}: OCCT threw", c["id"]),
            (Err(_), Some(_)) => continue,
            (Ok(()), None) => {}
        }
        let ol = o["lines"].as_array().unwrap();
        assert_eq!(lines.len(), ol.len(), "case {}: number of lines", c["id"]);
        for (k, (l, oj)) in lines.iter().zip(ol).enumerate() {
            let port = sampled(line_json(l, Some(&t1), Some(&t2)));
            let mut bad = Vec::new();
            compare_json(&port, oj, &format!("line{k}"), &mut agr, &mut bad);
            assert!(bad.is_empty(), "case {}: {} mismatches, first: {:?}", c["id"], bad.len(), &bad[..bad.len().min(6)]);
            n_pts += oj["np"].as_u64().unwrap();
            assert!(matches!(l, Line::W(_)));
        }
        let vt: Vec<f64> = al.vertices().iter().map(|p| p.tolerance()).collect();
        agr.check_all("vertex tolerances", &vt, &fs(&o["vt"]));
        n_cases += 1;
        n_lines += lines.len();
    }
    eprintln!("{n_cases} alines, {n_lines} walking lines, {n_pts} points (sampled in the golden)");
    agr.assert_within("aline to wline", 0);
}

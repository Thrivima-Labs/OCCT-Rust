//! IntPatch_HInterTool, IntPatch_HCurve2dTool and IntPatch_ArcFunction against goldens/intss_tools_arc.json
//! (oracle/intss_tools_arc.cpp).
mod intss_tools_common;
use intss_tools_common::*;
use occt_brepadaptor::Curve2dAdaptor;
use occt_geom::geom2d::{BSplineCurve2d, BezierCurve2d, Circle2d, Curve2d, Ellipse2d, Hyperbola2d, Line2d, Parabola2d};
use occt_geom::Geom2dAdaptorCurve;
use occt_gp::{Ax2d, Dir2d, Pnt2d, XY};
use occt_intss::adaptor::topol_tool::TopolTool;
use occt_intss::adaptor::HCurve2d;
use occt_intss::intpatch::arc_function::ArcFunction;
use occt_intss::intpatch::{hcurve2d_tool, hinter_tool};
use occt_math::function::{Function, FunctionWithDerivative};
use std::sync::Arc;

fn project(rec: &mut Rec, arc: &HCurve2d, p: Pnt2d) {
    rec.q(|t| {
        match hinter_tool::project(arc, &p)? {
            Some((w, pp)) => put!(t, 1.0, w, pp),
            None => put!(t, 0.0),
        }
        Ok(())
    });
}

#[test]
fn hinter_tool_on_surfaces() {
    let mut agr = Agreement::default();
    let mut fails = 0;
    let mut n = 0;
    for c in golden("intss_tools_arc") {
        if c["op"] != "surf" {
            continue;
        }
        n += 1;
        let b = fs(&c["b"]);
        let a = surface(c["brep"].as_str().unwrap(), &b);
        let mut rec = Rec::default();
        let mut h = hinter_tool::HInterTool::new();
        rec.q(|t| {
            put!(t, hinter_tool::nb_samples_u(&a, 0., 0.)? as f64, hinter_tool::nb_samples_v(&a, 0., 0.)? as f64);
            Ok(())
        });
        let mut m = 0;
        rec.q(|t| {
            m = h.nb_sample_points(&a)?;
            put!(t, m as f64);
            Ok(())
        });
        let mut i = 1;
        while i <= m {
            rec.q(|t| {
                let (u, v) = h.sample_point(&a, i)?;
                put!(t, i as f64, u, v);
                Ok(())
            });
            i += 1 + m / 80;
        }
        let q = &c["q"];
        let quad = quadric(q["k"].as_i64().unwrap(), &fs(&q["a"]), &fs(&q["r"]));
        let tt = TopolTool::new(&a).unwrap();
        let mut f = ArcFunction::new();
        f.set_quadric(&quad);
        f.set_surface(&a);
        let prm = fs(&c["prm"]);
        let mut pi = 0;
        for arc in tt.arcs() {
            f.set_arc(arc);
            let (f0, l0) = (arc.first_parameter(), arc.last_parameter());
            let (f2, l2) = (f0.max(-20.0), l0.min(20.0));
            rec.q(|t| {
                put!(
                    t,
                    hinter_tool::nb_samples_on_arc(arc)? as f64,
                    f.nb_samples()? as f64,
                    hcurve2d_tool::nb_samples(arc, f2, l2)? as f64
                );
                Ok(())
            });
            for _ in 0..5 {
                let x = prm[pi];
                pi += 1;
                let f = &mut f;
                rec.q(|t| {
                    let mut y = 0.0;
                    f.value(x, &mut y);
                    if let Some(e) = f.take_error() {
                        return Err(e);
                    }
                    put!(t, y, *f.last_computed_point());
                    Ok(())
                });
                rec.q(|t| {
                    let mut y = 0.0;
                    f.derivative(x, &mut y);
                    if let Some(e) = f.take_error() {
                        return Err(e);
                    }
                    put!(t, y);
                    Ok(())
                });
                rec.q(|t| {
                    let (mut y, mut d) = (0.0, 0.0);
                    f.values(x, &mut y, &mut d);
                    if let Some(e) = f.take_error() {
                        return Err(e);
                    }
                    put!(t, y, d);
                    Ok(())
                });
                rec.q(|t| {
                    let n = f.get_state_number();
                    put!(t, n as f64, f.valpoint(n)?);
                    Ok(())
                });
            }
            for _ in 0..3 {
                let p = Pnt2d::new(prm[pi], prm[pi + 1]);
                pi += 2;
                project(&mut rec, arc, p);
            }
        }
        fails += rec.check(&c, &mut agr, &format!("surf {}", c["name"]));
    }
    eprintln!("hinter_tool_on_surfaces: {n} surfaces, {fails} failing queries agreed");
    agr.assert_within("hinter_tool_on_surfaces", 0);
}

#[allow(clippy::arc_with_non_send_sync)]
fn curve(c: &serde_json::Value) -> HCurve2d {
    let k = c["k"].as_i64().unwrap();
    let a = fs(&c["a"]);
    let ax = Ax2d::new(Pnt2d::new(a[0], a[1]), Dir2d::from_xy_unchecked(XY::new(a[2], a[3])));
    let (r1, r2) = (a[4], a[5]);
    let pts = || -> (Vec<Pnt2d>, Vec<f64>, bool) {
        let rest = &a[6..];
        let rat = rest[rest.len() - 1] != 0.0;
        let p = rest[..rest.len() - 1].chunks(3).map(|w| Pnt2d::new(w[0], w[1])).collect();
        let w = rest[..rest.len() - 1].chunks(3).map(|w| w[2]).collect();
        (p, w, rat)
    };
    let g = match k {
        1 => Curve2d::Circle(Circle2d::new(&ax, r1, true).unwrap()),
        2 => Curve2d::Ellipse(Ellipse2d::new(&ax, r1, r2, true).unwrap()),
        3 => Curve2d::Hyperbola(Hyperbola2d::new(&ax, r1, r2, true).unwrap()),
        4 => Curve2d::Parabola(Parabola2d::new(&ax, r2, true).unwrap()),
        5 => {
            let (p, w, rat) = pts();
            Curve2d::Bezier(if rat { BezierCurve2d::new_rational(p, &w).unwrap() } else { BezierCurve2d::new(p).unwrap() })
        }
        6 => {
            let (p, w, rat) = pts();
            let kn = fs(&c["kn"]);
            let mu: Vec<i32> = ints(&c["mu"]).iter().map(|&x| x as i32).collect();
            let d = c["deg"].as_i64().unwrap() as i32;
            Curve2d::BSpline(if rat {
                BSplineCurve2d::new_rational(p, w, kn, mu, d, false).unwrap()
            } else {
                BSplineCurve2d::new(p, kn, mu, d, false).unwrap()
            })
        }
        _ => Curve2d::Line(Line2d::new(ax)),
    };
    let b = fs(&c["b"]);
    Arc::new(Curve2dAdaptor::Geom(Geom2dAdaptorCurve::with_bounds(&Arc::new(g), b[0], b[1]).unwrap()))
}

#[test]
fn hinter_tool_on_curves() {
    let mut agr = Agreement::default();
    let mut fails = 0;
    let mut n = 0;
    for c in golden("intss_tools_arc") {
        if c["op"] != "c2d" {
            continue;
        }
        n += 1;
        let arc = curve(&c);
        let input = fs(&c["in"]);
        let mut rec = Rec::default();
        rec.q(|t| {
            put!(t, hinter_tool::nb_samples_on_arc(&arc)? as f64);
            Ok(())
        });
        for i in 0..3 {
            let (u0, u1) = (input[2 * i], input[2 * i + 1]);
            rec.q(|t| {
                put!(t, hcurve2d_tool::nb_samples(&arc, u0, u1)? as f64);
                Ok(())
            });
        }
        for i in 0..6 {
            project(&mut rec, &arc, Pnt2d::new(input[6 + 2 * i], input[7 + 2 * i]));
        }
        fails += rec.check(&c, &mut agr, &format!("c2d k={}", c["k"]));
    }
    eprintln!("hinter_tool_on_curves: {n} curves, {fails} failing queries agreed");
    agr.assert_within("hinter_tool_on_curves", 0);
}

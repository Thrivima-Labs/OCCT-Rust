//! BRepAdaptor_Curve(E), BRepAdaptor_Curve(E, F) and BRepAdaptor_Curve2d(E, F) on shapes read from the oracle's
//! .brep text, against goldens/badapt_curve.json (oracle/badapt_curve.cpp).
mod common;
use common::*;
use occt_brepadaptor::{BRepAdaptorCurve, BRepAdaptorCurve2d, CurveAdaptor};
use occt_topo::{Edge, Face, ShapeEnum};

fn curve2d_queries(r: &mut Rec, c: &BRepAdaptorCurve2d) {
    let (f, l) = (c.first_parameter(), c.last_parameter());
    r.q(|o| {
        o.extend([f, l, c.get_type().as_i32() as f64, c.continuity()?.as_i32() as f64]);
        Ok(())
    });
    for k in 0..=4 {
        let t = f + (l - f) * k as f64 / 4.0;
        r.q(|o| {
            let d = c.d3(t)?;
            o.extend([d.p.x(), d.p.y(), d.d1.x(), d.d1.y(), d.d2.x(), d.d2.y(), d.d3.x(), d.d3.y()]);
            Ok(())
        });
    }
}

#[test]
fn badapt_curve() {
    let cases = golden("badapt_curve");
    let mut t = Agreement::default();
    let mut errors = 0u64;
    let mut recs = 0u64;
    for (ci, c) in cases.iter().enumerate() {
        let shape = occt_topo::brep_tools::read(c["brep"].as_str().unwrap()).unwrap().shape;
        let m = edge_map(&shape);
        let faces = explore(&shape, ShapeEnum::Face);
        for g in c["recs"].as_array().unwrap() {
            let k = g["k"].as_str().unwrap();
            let i = ints(&g["i"]);
            let what = format!("case {ci} {k} {i:?}");
            let mut r = Rec::default();
            match k {
                "e" => {
                    let e = Edge::from_shape_unchecked(m[i[0] as usize].clone());
                    let mut ad = None;
                    r.q(|o| {
                        let a = BRepAdaptorCurve::new(&e)?;
                        o.push(a.tolerance());
                        ad = Some(a);
                        Ok(())
                    });
                    if let Some(a) = ad {
                        curve_queries(&mut r, &CurveAdaptor::BRep(Box::new(a)), false);
                    }
                }
                "ef" | "c2d" => {
                    let f = Face::from_shape_unchecked(faces[i[0] as usize].clone());
                    let mut e = Edge::from_shape_unchecked(m[i[1] as usize].clone());
                    e.set_orientation(occt_topo::Orientation::from_i32(i[2] as i32).unwrap());
                    if k == "ef" {
                        let mut ad = None;
                        r.q(|o| {
                            let a = BRepAdaptorCurve::on_face(&e, &f)?;
                            o.push(a.tolerance());
                            ad = Some(a);
                            Ok(())
                        });
                        if let Some(a) = ad {
                            curve_queries(&mut r, &CurveAdaptor::BRep(Box::new(a)), false);
                        }
                    } else {
                        let a = BRepAdaptorCurve2d::new(&e, &f).unwrap();
                        curve2d_queries(&mut r, &a);
                    }
                }
                _ => panic!("{k}"),
            }
            r.check(&mut t, &mut errors, &what, g);
            recs += 1;
        }
    }
    eprintln!("badapt_curve: {recs} records, {errors} failing queries agreed");
    t.assert_within("badapt_curve", 0);
}

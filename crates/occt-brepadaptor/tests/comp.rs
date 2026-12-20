//! BRepTools_WireExplorer and BRepAdaptor_CompCurve on wires read from the oracle's .brep text, against
//! goldens/badapt_comp.json (oracle/badapt_comp.cpp).
mod common;
use common::*;
use occt_brepadaptor::{CompCurve, CurveAdaptor, WireExplorer};
use occt_topo::{top_exp, Face, IndexedMapOfShape, ShapeEnum, Wire};

#[test]
fn badapt_comp() {
    let cases = golden("badapt_comp");
    let mut t = Agreement::default();
    let mut errors = 0u64;
    let mut recs = 0u64;
    for (ci, c) in cases.iter().enumerate() {
        let shape = occt_topo::brep_tools::read(c["brep"].as_str().unwrap()).unwrap().shape;
        let m = edge_map(&shape);
        let mut mv = IndexedMapOfShape::new();
        top_exp::map_shapes(&shape, ShapeEnum::Vertex, &mut mv);
        let faces = explore(&shape, ShapeEnum::Face);
        for g in c["recs"].as_array().unwrap() {
            let k = g["k"].as_str().unwrap();
            let i = ints(&g["i"]);
            let what = format!("case {ci} {k} {i:?}");
            let (f, w) = if i[0] >= 0 {
                let f = faces[i[0] as usize].clone();
                let w = explore(&f, ShapeEnum::Wire)[i[1] as usize].clone();
                (Face::from_shape_unchecked(f), Wire::from_shape_unchecked(w))
            } else {
                (Face::default(), Wire::from_shape_unchecked(explore(&shape, ShapeEnum::Wire)[i[1] as usize].clone()))
            };
            let mut r = Rec::default();
            match k {
                "w" | "wf" => {
                    let mut ex = None;
                    r.q(|_| {
                        ex = Some(if k == "wf" { WireExplorer::with_face(&w, &f)? } else { WireExplorer::new(&w)? });
                        Ok(())
                    });
                    if let Some(mut ex) = ex {
                        let mut n = 0;
                        let mut ok = true;
                        while n < 60 && ok && ex.more() {
                            r.q(|o| {
                                let v = ex.current_vertex();
                                let vi = if v.is_null() { 0.0 } else { mv.find_index(v.as_shape()) as f64 };
                                o.extend([m.find_index(ex.current().as_shape()) as f64, ex.current().orientation() as i32 as f64, vi]);
                                Ok(())
                            });
                            r.q(|o| {
                                o.push(ex.orientation()? as i32 as f64);
                                Ok(())
                            });
                            let before = r.x.len();
                            r.q(|_| ex.next());
                            ok = r.x.len() == before;
                            n += 1;
                        }
                    }
                }
                "c" => {
                    let mut cc = None;
                    r.q(|_| {
                        cc = Some(CompCurve::new(&w, false)?);
                        Ok(())
                    });
                    if let Some(cc) = cc {
                        let ca = CurveAdaptor::Comp(Box::new(cc.clone()));
                        curve_queries(&mut r, &ca, true);
                        let (f, l) = (cc.first_parameter(), cc.last_parameter());
                        for j in 0..=6 {
                            let u = f + (l - f) * j as f64 / 6.0;
                            r.q(|o| {
                                let (e, ue) = cc.edge(u)?;
                                o.extend([m.find_index(e.as_shape()) as f64, e.orientation() as i32 as f64, ue]);
                                Ok(())
                            });
                        }
                        // The trim bounds come from the oracle's random stream: read them off the output instead.
                        let gv = fs(&g["v"]);
                        let n = r.v.len();
                        let (a, b) = (gv.get(n).copied().unwrap_or(f), gv.get(n + 1).copied().unwrap_or(l));
                        r.q(|o| {
                            let h = cc.trim(a, b, 1e-9)?;
                            let mid = 0.5 * (h.first_parameter() + h.last_parameter());
                            let d = h.d1(mid)?;
                            put!(o, h.first_parameter(), h.last_parameter(), d.p, d.d1);
                            Ok(())
                        });
                    }
                }
                "ct" => {
                    let a = fs(&g["a"]);
                    let mut cc = None;
                    r.q(|_| {
                        cc = Some(CompCurve::with_bounds(&w, false, a[0], a[1], a[2])?);
                        Ok(())
                    });
                    if let Some(cc) = cc {
                        curve_queries(&mut r, &CurveAdaptor::Comp(Box::new(cc)), true);
                    }
                }
                _ => panic!("{k}"),
            }
            r.check(&mut t, &mut errors, &what, g);
            recs += 1;
        }
    }
    eprintln!("badapt_comp: {recs} records, {errors} failing queries agreed");
    t.assert_within("badapt_comp", 0);
}

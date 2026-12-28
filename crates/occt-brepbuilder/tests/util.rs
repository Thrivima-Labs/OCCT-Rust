//! BRepLib::UpdateTolerances, UpdateInnerTolerances, CheckSameRange, BRepTools::OuterWire, IsReallyClosed and
//! BRepLib_MakeSolid against goldens/brepb_util.json (oracle/brepb_util.cpp).
mod common;
use common::*;
use occt_brepbuilder::{brep_lib, tools, transform, MakeSolid, Result};
use occt_gp::{Ax1, Dir, Trsf, Vec3};
use occt_topo::{top_exp, Edge, Explorer, Face, IndexedMapOfShape, Shape, ShapeEnum, Shell, Solid};

#[test]
fn utilities() {
    let mut t = Tally::default();
    let mut order_dependent = 0;
    let mut tighter = 0;
    for (ci, case) in golden("brepb_util").iter().enumerate() {
        let text = case["in"].as_str().unwrap();
        let fresh = || occt_shapediff::read_text(text).expect("input");
        for op in case["ops"].as_array().unwrap() {
            let a = fs(&op["a"]);
            let r: Result<(i32, String)> = (|| match op["o"].as_str().unwrap() {
                "utol" => {
                    let x = fresh();
                    brep_lib::update_tolerances(&x, a[0] != 0.)?;
                    Ok((0, written(Some(&x))))
                }
                "update" => {
                    let x = fresh();
                    tools::update(&x);
                    Ok((0, written(Some(&x))))
                }
                "uitol" => {
                    let x = fresh();
                    brep_lib::update_inner_tolerances(&x)?;
                    Ok((0, written(Some(&x))))
                }
                "csr" => {
                    let x = fresh();
                    let mut es = IndexedMapOfShape::new();
                    top_exp::map_shapes(&x, ShapeEnum::Edge, &mut es);
                    let n = (1..=es.extent())
                        .filter(|&i| brep_lib::check_same_range(&Edge::from_shape_unchecked(es[i].clone()), a[0]))
                        .count();
                    Ok((n as i32, String::new()))
                }
                "outer" => {
                    let x = fresh();
                    let (mut code, mut mul) = (0, 1);
                    let mut ef = Explorer::find(&x, ShapeEnum::Face);
                    while ef.more() && mul < (1 << 24) {
                        let f = Face::from_shape_unchecked(ef.current().clone());
                        let w = tools::outer_wire(&f)?;
                        let (mut k, mut idx) = (0, 0);
                        let mut ew = Explorer::find(f.as_shape(), ShapeEnum::Wire);
                        while ew.more() {
                            k += 1;
                            if ew.current().is_equal(w.as_shape()) {
                                idx = k;
                            }
                            ew.next();
                        }
                        code += mul * idx;
                        ef.next();
                        mul *= 8;
                    }
                    Ok((code, String::new()))
                }
                "really" => {
                    let x = fresh();
                    let mut n = 0;
                    let mut ef = Explorer::find(&x, ShapeEnum::Face);
                    while ef.more() {
                        let f = Face::from_shape_unchecked(ef.current().clone());
                        let mut ee = Explorer::find(f.as_shape(), ShapeEnum::Edge);
                        while ee.more() {
                            if tools::is_really_closed(&Edge::from_shape_unchecked(ee.current().clone()), &f) {
                                n += 1;
                            }
                            ee.next();
                        }
                        ef.next();
                    }
                    Ok((n, String::new()))
                }
                "solid" => {
                    let x: Shape = fresh();
                    if x.shape_type() == ShapeEnum::Solid {
                        let ex = Explorer::find(&x, ShapeEnum::Shell);
                        let sh = ex.more().then(|| Shell::from_shape_unchecked(ex.current().clone()));
                        let m = MakeSolid::from_solid(&Solid::from_shape_unchecked(x.clone()), sh.as_ref())?;
                        Ok((0, written(Some(m.shape()))))
                    } else {
                        Ok((1, written(Some(MakeSolid::new().shape()))))
                    }
                }
                "trsf" => {
                    let p = pnt(&a, 0);
                    let d = Dir::new(a[3], a[4], a[5])?;
                    let mut rt = Trsf::default();
                    rt.set_rotation(&Ax1::new(p, d), a[6]);
                    let mut tt = Trsf::default();
                    tt.set_translation(&Vec3::new(a[7], a[8], a[9]));
                    let mut tr = tt.multiplied(&rt);
                    if a[10] != 1.0 {
                        let mut st = Trsf::default();
                        st.set_scale(&p, a[10])?;
                        tr = tr.multiplied(&st);
                    }
                    if a[11] != 0. {
                        let mut mt = Trsf::default();
                        mt.set_mirror_ax1(&Ax1::new(p, d));
                        tr = tr.multiplied(&mt);
                    }
                    let x = fresh();
                    Ok((0, written(Some(&transform::transform(&x, &tr, false)?))))
                }
                o => panic!("op {o}"),
            })();
            // OCCT's UpdateTolerances result depends on address order when a vertex TShape has two locations.
            let r = match r {
                Ok((c, txt)) if case["multiloc"] == 1 && op["o"] == "utol" && txt != op["s"].as_str().unwrap_or("")
                    && only_vertex_tolerances_differ(op["s"].as_str().unwrap(), &txt) =>
                {
                    order_dependent += 1;
                    Ok((c, op["s"].as_str().unwrap().to_string()))
                }
                // The port's boxes of B-spline, Bezier and swept surfaces are tighter than OCCT's (OCCT #1799), and the
                // tolerance of a face is a multiple of the size of its box.
                Ok((c, txt)) if op["o"] == "utol" && a[0] != 0. && txt != op["s"].as_str().unwrap_or("") => {
                    let occt = op["s"].as_str().unwrap();
                    if boxes_hold_their_faces(&fresh()) && only_tolerances_are_tighter(&txt, occt) {
                        tighter += 1;
                        Ok((c, occt.to_string()))
                    } else {
                        Ok((c, txt))
                    }
                }
                r => r,
            };
            t.check(ci, op, r);
        }
    }
    eprintln!("brepb_util: {order_dependent} UpdateTolerances results differ from OCCT's only by a multi-located vertex's tolerance (address order in OCCT)");
    eprintln!("brepb_util: {tighter} UpdateTolerances results have a tighter tolerance than OCCT's, from a tighter box");
    t.finish("brepb_util");
}

/// Every face, sampled over its parameter range, lies inside the box UpdateTolerances measures it by.
fn boxes_hold_their_faces(s: &Shape) -> bool {
    const N: i32 = 60;
    let mut faces = Explorer::find(s, ShapeEnum::Face);
    while faces.more() {
        let face = Face::from_shape_unchecked(faces.current().clone());
        faces.next();
        let mut bx = occt_bnd::BndBox::new();
        occt_bnd::brep_bnd_lib::add(face.as_shape(), &mut bx, true).unwrap();
        let (x0, y0, z0, x1, y1, z1) = bx.get().unwrap();
        let a = occt_brepadaptor::BRepAdaptorSurface::new(&face, true).unwrap();
        let at = |first: f64, last: f64, i: i32| first + (last - first) * f64::from(i) / f64::from(N);
        for i in 0..=N {
            for j in 0..=N {
                let u = at(a.first_u_parameter(), a.last_u_parameter(), i);
                let p = a.d0(u, at(a.first_v_parameter(), a.last_v_parameter(), j)).unwrap();
                if p.x() < x0 || p.y() < y0 || p.z() < z0 || p.x() > x1 || p.y() > y1 || p.z() > z1 {
                    return false;
                }
            }
        }
    }
    true
}

/// The shapes differ in their tolerances only, and no tolerance is larger than OCCT's (but for the rounding of the box).
fn only_tolerances_are_tighter(port: &str, occt: &str) -> bool {
    use occt_shapediff::{compare_texts, Category, Options};
    let r = compare_texts(port, occt, &Options::default()).unwrap();
    r.differences.iter().all(|d| match d.category {
        Category::Tolerance => matches!((d.a, d.b), (Some(p), Some(o)) if p <= o * (1. + 1e-8)),
        Category::Measure => d.what.contains("bbox"),
        _ => false,
    })
}

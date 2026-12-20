//! BRepAdaptor_Surface (restricted and not) and the swept-surface adaptors on BRepAdaptor_Curve bases, on shapes
//! read from the oracle's .brep text, against goldens/badapt_surf.json (oracle/badapt_surf.cpp).
mod common;
use common::*;
use occt_brepadaptor::{
    BRepAdaptorCurve, BRepAdaptorSurface, CurveAdaptor, SurfaceAdaptor, SurfaceOfLinearExtrusionAdaptor,
    SurfaceOfRevolutionAdaptor,
};
use occt_gp::{Ax1, Dir, Pnt, XYZ};
use occt_topo::{Edge, Face, ShapeEnum};

#[test]
fn badapt_surf() {
    let cases = golden("badapt_surf");
    let mut t = Agreement::default();
    let mut errors = 0u64;
    let mut recs = 0u64;
    let mut types = std::collections::BTreeMap::<String, u32>::new();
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
                "s" | "su" => {
                    let f = Face::from_shape_unchecked(faces[i[0] as usize].clone());
                    let a = BRepAdaptorSurface::new(&f, k == "s").unwrap();
                    r.q(|o| {
                        o.push(a.tolerance());
                        Ok(())
                    });
                    let sa = a.to_surface();
                    *types.entry(format!("{k} {:?}", sa.get_type().unwrap())).or_default() += 1;
                    surf_queries(&mut r, &sa);
                }
                "ext" | "rev" => {
                    let e = Edge::from_shape_unchecked(m[i[0] as usize].clone());
                    let basis = CurveAdaptor::BRep(Box::new(BRepAdaptorCurve::new(&e).unwrap()));
                    let a = fs(&g["a"]);
                    let dir = |o: usize| Dir::from_xyz_unchecked(XYZ::new(a[o], a[o + 1], a[o + 2]));
                    if k == "ext" {
                        let s = SurfaceAdaptor::Extrusion(Box::new(SurfaceOfLinearExtrusionAdaptor::new(basis, dir(0))));
                        *types.entry(format!("ext {:?}", s.get_type().unwrap())).or_default() += 1;
                        surf_queries(&mut r, &s);
                    } else {
                        let ax = Ax1::new(Pnt::new(a[0], a[1], a[2]), dir(3));
                        let mut sa = None;
                        r.q(|_| {
                            sa = Some(SurfaceOfRevolutionAdaptor::new(basis, &ax)?);
                            Ok(())
                        });
                        if let Some(sa) = sa {
                            r.q(|o| {
                                put!(o, *sa.axis());
                                Ok(())
                            });
                            let s = SurfaceAdaptor::Revolution(Box::new(sa));
                            *types.entry(format!("rev {:?}", s.get_type().unwrap())).or_default() += 1;
                            surf_queries(&mut r, &s);
                        }
                    }
                }
                _ => panic!("{k}"),
            }
            r.check(&mut t, &mut errors, &what, g);
            recs += 1;
        }
    }
    eprintln!("types: {types:?}");
    eprintln!("badapt_surf: {recs} records, {errors} failing queries agreed");
    t.assert_within("badapt_surf", 0);
}

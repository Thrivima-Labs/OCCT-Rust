//! ProjectCurveOnSurface against `goldens/shapefix_project.json` (oracle/shapefix_project.cpp): curves drawn on eleven
//! kinds of surface, one after the other on one surface analysis (each starts where the one before ended) and alone.

use occt_geom::geom2d::{Curve2d, GeomCurve2d};
use occt_geom::GeomSurface;
use occt_shapeanalysis::shape_analysis::ShapeAnalysisSurface;
use occt_shapeanalysis::shape_extend::Status;
use occt_shapefix::ProjectCurveOnSurface;
use occt_testkit::{f, golden};
use occt_topo::brep::tool as bt;
use occt_topo::{brep_tools, Edge, Explorer, Face, ShapeEnum};

#[test]
fn projects_as_occt_does() {
    let (mut n, mut same, mut exact, mut bad) = (0, 0, 0, Vec::new());
    for case in golden("shapefix_project") {
        let (name, shared, preci) = (case["name"].as_str().unwrap(), case["shared"].as_bool().unwrap(), f(&case["preci"]));
        let all = brep_tools::read(case["brep"].as_str().unwrap()).unwrap().shape;
        let face = Face::try_from(Explorer::find(&all, ShapeEnum::Face).current().clone()).unwrap();
        let surf = bt::surface(&face).0.unwrap();
        let mut sas = ShapeAnalysisSurface::new(surf.clone());
        let mut p = ProjectCurveOnSurface::new();
        let mut ex = Explorer::find(&all, ShapeEnum::Edge);
        for (i, want) in case["curves"].as_array().unwrap().iter().enumerate() {
            let (c, a, b) = bt::curve_transformed(&Edge::try_from(ex.current().clone()).unwrap()).unwrap();
            ex.next();
            if !shared {
                sas = ShapeAnalysisSurface::new(surf.clone());
                p = ProjectCurveOnSurface::new();
            }
            p.init_analysis(&sas, preci);
            let got = p.perform(&c.unwrap(), a, b, 1e-7, 1e-7);
            n += 1;
            let status: String = [Status::Done1, Status::Done2, Status::Done4, Status::Fail]
                .into_iter()
                .map(|s| if p.status(s) { '1' } else { '0' })
                .collect();
            let (kind, poles) = match got.as_deref() {
                None => (-1, 0),
                Some(Curve2d::Line(_)) => (0, 0),
                Some(Curve2d::BSpline(b)) => (1, b.poles().len() as i64),
                Some(_) => (2, 0),
            };
            // the largest distance in space between the two curves, and in the plane
            let (mut off, mut flat) = (0.0_f64, 0.0_f64);
            if let Some(c) = &got {
                for (k, uv) in want["uv"].as_array().unwrap().chunks(2).enumerate() {
                    let q = c.d0(a + (b - a) * k as f64 / 40.0).unwrap();
                    let (u, v) = (f(&uv[0]), f(&uv[1]));
                    flat = flat.max((q.x() - u).abs()).max((q.y() - v).abs());
                    off = off.max(surf.d0(q.x(), q.y()).unwrap().distance(&surf.d0(u, v).unwrap()));
                }
            }
            // The same curve in space counts: at a seam or a pole a rounding decides which turn it is on, and whether
            // the ends are 0 or 1e-16 apart decides between a line and a flat spline. ProjLib's approximation (status
            // 1000 off a plane) stops at its own tolerance, with a pole more or less.
            let by_proj_lib = status == "1000" && name != "plane";
            let close = if by_proj_lib { off < 1e-5 } else { off < 1e-12 };
            if status == want["status"].as_str().unwrap() && got.is_some() == want["ok"].as_bool().unwrap() && close {
                same += 1;
                exact += usize::from(flat < 1e-12);
            } else {
                bad.push(format!(
                    "{name} shared {shared} {preci:.0e} curve {i}: kind {kind}/{poles}/{status}, OCCT {}/{}/{}, off {off:.2e} in the plane {flat:.2e}",
                    want["kind"], want["poles"], want["status"]
                ));
            }
        }
    }
    eprintln!("{n} curves: {same} as OCCT, {exact} of them in the parameter plane too");
    assert!(exact > 650);
    assert!(bad.is_empty(), "{same} of {n} as OCCT, {} not:\n{}", bad.len(), bad.join("\n"));
}

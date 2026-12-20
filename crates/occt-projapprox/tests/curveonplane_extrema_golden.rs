//! occt-extrema's BRep_Tool::CurveOnPlane golden (goldens/extrema_curveonplane.json, oracle/extrema_curveonplane.cpp)
//! re-run with this crate's ProjectOnPlane / ProjectedCurve: every case, including those occt-topo skips because
//! OCCT approximates them. The edge, location and range handling is occt-topo's (BRep_Tool::Curve + the location
//! division), the geometry is geom_proj_lib::curve_on_plane.

#[path = "../../occt-extrema/tests/common/mod.rs"]
mod ecommon;

use std::sync::Arc;

use ecommon::{build_curve, run, In, Res};
use occt_geom::geom2d::{Curve2d, GeomCurve2d};
use occt_geom::{GeomCurve, HSurface, Plane, RectangularTrimmedSurface, Surface};
use occt_projapprox::geom_proj_lib;
use occt_gp::{Mat, Trsf, TrsfForm};
use occt_topo::brep::tool as bt;
use occt_topo::top_loc::Location;
use occt_topo::topods::Builder;

fn trsf(i: &mut In) -> Trsf {
    let s = i.f();
    let form = TrsfForm::from_i32(i.int()).expect("form");
    let mut m = Mat::default();
    for r in 0..3 {
        for c in 0..3 {
            m.m[r][c] = i.f();
        }
    }
    let l = i.xyz();
    Trsf::from_parts_unchecked(s, form, m, l)
}

fn kind(c: &Curve2d) -> f64 {
    match c {
        Curve2d::Line(_) => 0.,
        Curve2d::Circle(_) => 1.,
        Curve2d::Ellipse(_) => 2.,
        Curve2d::Hyperbola(_) => 3.,
        Curve2d::Parabola(_) => 4.,
        Curve2d::Trimmed(_) => 5.,
        Curve2d::Offset(_) => 6.,
        Curve2d::BSpline(_) => 7.,
        Curve2d::Bezier(_) => 8.,
    }
}

/// BRep_Tool::CurveOnPlane with occt-topo's edge handling and this crate's projections.
fn curve_on_plane(
    e: &occt_topo::topods::Edge,
    s: &HSurface,
    l: &Location,
) -> occt_projapprox::Result<(Option<occt_geom::geom2d::HCurve2d>, f64, f64)> {
    let gp = match &**s {
        Surface::Plane(p) => *p,
        Surface::RectangularTrimmed(t) => match &**t.basis_surface() {
            Surface::Plane(p) => *p,
            _ => return Ok((None, 0.0, 0.0)),
        },
        _ => return Ok((None, 0.0, 0.0)),
    };
    let (c3d, cloc, f, la) = bt::curve(e);
    let Some(mut c3d) = c3d else { return Ok((None, 0.0, 0.0)) };
    let cloc = cloc.predivided(l);
    let (first, last) = (f, la);
    let (mut f, mut la) = (f, la);
    if !cloc.is_identity() {
        let t = cloc.transformation();
        let tc = c3d.transformed(t)?;
        f = tc.transformed_parameter(f, t);
        la = tc.transformed_parameter(la, t);
        c3d = Arc::new(tc);
    }
    if !geom_proj_lib::is_valid_trim_range(&c3d, f, la) {
        return Ok((None, first, last));
    }
    Ok((geom_proj_lib::curve_on_plane(&c3d, f, la, &gp)?, first, last))
}

fn eval(i: &mut In) -> Result<Vec<f64>, String> {
    let pk = i.int();
    let pa = i.ax3();
    let (f, l) = (i.f(), i.f());
    let te = trsf(i);
    let ts = trsf(i);
    let c = build_curve(i).map_err(|e| e.to_string())?;
    let gp: HSurface = Arc::new(Surface::Plane(Plane::new(pa)));
    let s: HSurface = if pk == 1 {
        Arc::new(Surface::RectangularTrimmed(
            RectangularTrimmedSurface::new(gp, -100.0, 100.0, -50.0, 50.0, true, true).map_err(|e| e.to_string())?,
        ))
    } else {
        gp
    };
    let b = Builder;
    let e = b.make_edge(Some(Arc::new(c)), 1e-7);
    b.range(&e, f, l, false).map_err(|e| e.to_string())?;
    let e = e.located(Location::new(&te));
    // CurveOnSurface finds no stored pcurve, then runs CurveOnPlane: its errors are the case's.
    let (pc, first, last) = curve_on_plane(&e, &s, &Location::new(&ts)).map_err(|e| format!("{e:?}"))?;
    let mut o = vec![if pc.is_none() { 1.0 } else { 0.0 }, first, last];
    if let Some(pc) = pc {
        o.extend([kind(&pc), pc.first_parameter(), pc.last_parameter()]);
        for k in 0..=6 {
            let u = first + (last - first) * k as f64 / 6.0;
            let d = pc.d1(u).map_err(|e| e.to_string())?;
            o.extend([d.p.x(), d.p.y(), d.d1.x(), d.d1.y()]);
        }
    }
    Ok(o)
}

#[test]
fn curve_on_plane_matches_occt() {
    let (stats, skips) = run(
        "extrema_curveonplane",
        |_op, i| match eval(i) {
            Ok(v) => Res::Vals(v),
            Err(e) if e.contains("NotImplemented") => Res::Skip("not ported"),
            Err(e) => Res::Err(e),
        },
        |_| 0,
    );
    let compared: u64 = stats.values().map(|s| s.compared).sum();
    eprintln!("curve_on_plane: {compared} values, skipped {skips:?}");
    assert!(compared > 30_000, "only {compared} values compared");
    assert!(skips.is_empty(), "skipped {skips:?}");
}

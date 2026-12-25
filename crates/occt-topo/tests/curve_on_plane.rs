//! BRep_Tool::CurveOnPlane (through BRep_Tool::CurveOnSurface(E, S, L)) against OCCT 8.0.2
//! (goldens/extrema_curveonplane.json from oracle/extrema_curveonplane.cpp): edges without pcurves on every curve
//! kind, on planes and rectangular trimmed planes, with edge and surface locations. Compares the null flag, the
//! range, the kind of the 2D curve, its bounds and Value + D1 at 7 parameters.

#[path = "../../occt-extrema/tests/common/mod.rs"]
mod ecommon;

use std::sync::Arc;

use ecommon::{build_curve, run, In, Res};
use occt_geom::geom2d::{Curve2d, GeomCurve2d};
use occt_geom::{HSurface, Plane, RectangularTrimmedSurface, Surface};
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
    let (pc, first, last) = bt::curve_on_plane(&e, Some(&s), &Location::new(&ts)).map_err(|e| e.to_string())?;
    let mut o = vec![if pc.is_none() { 1.0 } else { 0.0 }, first, last];
    if let Some(pc) = pc {
        o.extend([kind(&pc), pc.first_parameter(), pc.last_parameter()]);
        for k in 0..=6 {
            let u = first + (last - first) * k as f64 / 6.0;
            let d = pc.d1(u).map_err(|e| e.to_string())?;
            o.extend([d.p.x(), d.p.y(), d.d1.x(), d.d1.y()]);
        }
    }
    // The same answer through BRep_Tool::CurveOnSurface (not stored).
    let (pc2, f2, l2, stored) = bt::curve_on_surface_sl(&e, Some(&s), &Location::new(&ts));
    assert!(!stored && pc2.is_some() == (o[0] == 0.0) && f2 == first && l2 == last);
    Ok(o)
}

#[test]
fn curve_on_plane_matches_occt() {
    let (stats, skips) = run(
        "extrema_curveonplane",
        |_op, i| match eval(i) {
            Ok(v) => Res::Vals(v),
            Err(e) if e.contains("NotImplemented") => Res::Skip("approximation (not ported)"),
            Err(e) => Res::Err(e),
        },
        |_| 0,
    );
    let compared: u64 = stats.values().map(|s| s.compared).sum();
    eprintln!("curve_on_plane: {compared} values, skipped {skips:?}");
    assert!(compared > 30_000, "only {compared} values compared");
}

#[test]
fn tilted_circle_on_plane_pcurve_fallback() {
    use occt_geom::{Circle, Curve, GeomCurve};
    use occt_gp::{Ax2, Ax3, Circ, Dir, Pnt};

    // Circle of radius 51.6 tilted slightly (1e-3 rad) from the XY plane: OCCT's
    // ProjLib_ProjectOnPlane with KeepParametrization=true takes the PerformApprox branch.
    let plane: HSurface = Arc::new(Surface::Plane(Plane::new(
        Ax3::new(Pnt::new(0.0, 0.0, 0.0), Dir::DZ, Dir::DX).unwrap(),
    )));
    let tilt_n = Dir::new(1e-3, 0.0, 1.0).unwrap();
    let circ = Circ::new(Ax2::new(Pnt::new(0.0, 0.0, 0.0), tilt_n, Dir::DY).unwrap(), 51.6).unwrap();
    let c3d: Arc<Curve> = Arc::new(Circle::from_circ(&circ).into());
    let b = Builder;
    let e = b.make_edge(Some(c3d.clone()), 1e-3);
    b.range(&e, 0.2, 1.1, false).unwrap();

    // curve_on_plane keeps the exact OCCT NotImplemented status; curve_on_surface_sl falls back
    // to our adaptive C1 Hermite cubic projection keeping exact parameterization.
    let (pc, f, l, stored) = bt::curve_on_surface_sl(&e, Some(&plane), &Location::default());
    assert!(!stored);
    assert!((f - 0.2).abs() < 1e-12 && (l - 1.1).abs() < 1e-12);
    let pc = pc.expect("tilted circle on plane must produce a pcurve");
    for k in 0..=20 {
        let t = f + (l - f) * k as f64 / 20.0;
        let p3 = c3d.d0(t).unwrap();
        let p2 = pc.d0(t).unwrap();
        let err = (p2.x() - p3.x()).hypot(p2.y() - p3.y());
        assert!(err < 1e-7, "t={t}: projected pcurve error {err:.2e}");
    }
}

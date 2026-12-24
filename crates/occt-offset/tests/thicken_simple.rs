//! Sheets thickened by the simple algorithm (BRepOffset_MakeSimpleOffset with its walls): a plate with two
//! round holes and a hemisphere, to one side and to both. The walls need the sheet's free boundary, which
//! `ShapeAnalysis_FreeBounds(shape)` gives from the shared edges (the sewing constructor is not ported and
//! refused, so no wall, and no solid, was ever built). Closed-form volumes and areas.

use std::f64::consts::PI;
use std::sync::Arc;

use occt_brepbuilder::{MakeEdge, MakeFace, MakeWire};
use occt_check::Analyzer;
use occt_geom::{Circle, Curve, HSurface, Plane, SphericalSurface, Surface};
use occt_gp::{Ax2, Ax3, Dir, Pnt};
use occt_gprop::brep_gprop;
use occt_offset::api::MakeThickSolid;
use occt_topo::{Shape, ShapeEnum, Wire};

fn check(label: &str, s: &Shape, volume: f64, area: f64) {
    assert_eq!(s.shape_type(), ShapeEnum::Solid, "{label}: a solid");
    let v = brep_gprop::volume_properties_eps(s, 1e-12, false, false)
        .unwrap()
        .0
        .mass()
        .abs();
    let a = brep_gprop::surface_properties_eps(s, 1e-12, false)
        .unwrap()
        .0
        .mass();
    assert!(
        (v - volume).abs() <= 1e-9 * volume,
        "{label}: volume {v}, expected {volume}"
    );
    assert!(
        (a - area).abs() <= 1e-9 * area,
        "{label}: area {a}, expected {area}"
    );
    assert!(
        Analyzer::new(s, true).unwrap().is_valid(s).unwrap(),
        "{label}: not valid"
    );
}

/// The square [-10, 10]^2 in the plane z = 0 with round holes of radius 3 about (-5, 0) and (5, 0).
fn plate() -> Shape {
    let c = [(-10.0, -10.0), (10.0, -10.0), (10.0, 10.0), (-10.0, 10.0)];
    let edges: Vec<_> = (0..4)
        .map(|i| {
            let (a, b) = (c[i], c[(i + 1) % 4]);
            MakeEdge::from_points(&Pnt::new(a.0, a.1, 0.0), &Pnt::new(b.0, b.1, 0.0))
                .unwrap()
                .edge()
                .unwrap()
                .clone()
        })
        .collect();
    let outer = MakeWire::from_edges(&edges)
        .unwrap()
        .wire()
        .unwrap()
        .clone();
    let pl: HSurface = Arc::new(Surface::Plane(Plane::new(
        Ax3::new(Pnt::new(0.0, 0.0, 0.0), Dir::DZ, Dir::DX).unwrap(),
    )));
    let mut mf = MakeFace::surface_wire(&pl, &outer, true).unwrap();
    for x in [-5.0, 5.0] {
        let circle = Circle::new(
            Ax2::new(Pnt::new(x, 0.0, 0.0), Dir::DZ, Dir::DX).unwrap(),
            3.0,
        )
        .unwrap();
        let e = MakeEdge::curve(&Arc::new(Curve::Circle(circle)))
            .unwrap()
            .edge()
            .unwrap()
            .clone();
        let w = MakeWire::from_edges(&[e]).unwrap().wire().unwrap().clone();
        mf.add(&Wire::from_shape_unchecked(w.as_shape().reversed()))
            .unwrap();
    }
    mf.face_result().unwrap().clone().into_shape()
}

#[test]
fn plate_with_holes_thickened() {
    let sheet = plate();
    let face = 400.0 - 18.0 * PI;
    let walls = |h: f64| 80.0 * h + 12.0 * PI * h;
    // One side, as OCCT: 2 along the normal.
    let mut ts = MakeThickSolid::new();
    ts.make_thick_solid_by_simple(&sheet, 2.0);
    assert!(ts.is_done(), "one side");
    check(
        "plate one side",
        ts.shape(),
        2.0 * face,
        2.0 * face + walls(2.0),
    );
    // Both sides: 1 below, 1.5 above.
    let mut ts = MakeThickSolid::new();
    ts.make_thick_solid_by_simple_both_sides(&sheet, 1.0, 1.5);
    assert!(ts.is_done(), "both sides");
    check(
        "plate both sides",
        ts.shape(),
        2.5 * face,
        2.0 * face + walls(2.5),
    );
    let v = brep_gprop::volume_properties(ts.shape(), false, false).unwrap();
    assert!(v.mass() > 0.0, "oriented outward");
    // The slab spans z = -1 .. 1.5: its centre of mass is at z = 0.25.
    assert!(
        (v.centre_of_mass().z() - 0.25).abs() < 1e-9,
        "z of the centre {}",
        v.centre_of_mass().z()
    );
}

#[test]
fn hemisphere_thickened_both_sides() {
    let sphere: HSurface = Arc::new(Surface::Sphere(
        SphericalSurface::new(Ax3::default(), 5.0).unwrap(),
    ));
    let sheet = MakeFace::surface_bounds(&sphere, 0.0, 2.0 * PI, 0.0, PI / 2.0, 1e-7)
        .unwrap()
        .face_result()
        .unwrap()
        .clone()
        .into_shape();
    let mut ts = MakeThickSolid::new();
    ts.make_thick_solid_by_simple_both_sides(&sheet, 1.0, 1.0);
    assert!(ts.is_done());
    let (ri, ro) = (4.0_f64, 6.0_f64);
    check(
        "hemisphere",
        ts.shape(),
        2.0 / 3.0 * PI * (ro.powi(3) - ri.powi(3)),
        2.0 * PI * (ro * ro + ri * ri) + PI * (ro * ro - ri * ri),
    );
}

/// A sheet of revolution about z whose meridian is an arc of an ellipse (a surface of revolution, so its
/// offsets are offset surfaces, whose rims come from their UIso / VIso), thickened by h to both sides.
/// Steiner: the slab has volume 2hS + (2h^3/3) Ktot and its two faces area 2S + 2h^2 Ktot (S the sheet's area,
/// Ktot its total Gaussian curvature); each rim closes with a frustum of area 2 pi rho 2h.
#[test]
fn elliptic_sheet_of_revolution_thickened_both_sides() {
    use occt_geom::Ellipse;
    let (cx, a, b, h) = (6.0_f64, 3.0_f64, 5.0_f64, 0.5_f64);
    let (t0, t1) = (PI / 2.0 - 1.0, PI / 2.0 + 1.0);
    // The meridian: (rho, z) = (cx + a sin t, b cos t).
    let ell = Ellipse::new(
        Ax2::new(Pnt::new(cx, 0.0, 0.0), Dir::DY, Dir::DZ).unwrap(),
        b,
        a,
    )
    .unwrap();
    let edge = MakeEdge::curve_params(&Arc::new(Curve::Ellipse(ell)), t0, t1)
        .unwrap()
        .edge()
        .unwrap()
        .clone();
    let sheet = occt_prim::revol::MakeRevol::new(edge.as_shape(), &occt_gp::gp::OZ, 2.0 * PI, true)
        .unwrap()
        .shape()
        .clone();
    let speed = |t: f64| (a * a * t.cos().powi(2) + b * b * t.sin().powi(2)).sqrt();
    let rho = |t: f64| cx + a * t.sin();
    // S = 2 pi int rho |r'| dt, by Gauss-Legendre on 64 panels of 8 points.
    let (xg, wg) = (
        [
            0.1834346424956498,
            0.525532409916329,
            0.7966664774136267,
            0.9602898564975363,
        ],
        [
            0.362683783378362,
            0.3137066458778873,
            0.2223810344533745,
            0.1012285362903763,
        ],
    );
    let mut s = 0.0;
    let n = 64;
    for k in 0..n {
        let (lo, hi) = (
            t0 + (t1 - t0) * k as f64 / n as f64,
            t0 + (t1 - t0) * (k + 1) as f64 / n as f64,
        );
        let (m, r) = (0.5 * (lo + hi), 0.5 * (hi - lo));
        for i in 0..4 {
            for sg in [-1.0, 1.0] {
                let t = m + sg * r * xg[i];
                s += wg[i] * r * rho(t) * speed(t);
            }
        }
    }
    let s = 2.0 * PI * s;
    // Ktot = 2 pi (drho/ds at the start - at the end).
    let drho = |t: f64| a * t.cos() / speed(t);
    let ktot = 2.0 * PI * (drho(t0) - drho(t1)).abs();
    let mut ts = MakeThickSolid::new();
    ts.make_thick_solid_by_simple_both_sides(&sheet, h, h);
    assert!(ts.is_done());
    let rims = 2.0 * PI * 2.0 * h * (rho(t0) + rho(t1));
    check(
        "elliptic sheet",
        ts.shape(),
        2.0 * h * s + 2.0 * h.powi(3) / 3.0 * ktot,
        2.0 * s + 2.0 * h * h * ktot + rims,
    );
}

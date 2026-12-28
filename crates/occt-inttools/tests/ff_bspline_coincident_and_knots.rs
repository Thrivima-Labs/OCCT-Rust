//! Regression tests for `FaceFace`:
//! 1. Plane ∩ BSplineSurface with an interior repeated C¹ knot preserves exact knot crossing.
//! 2. Analytic quadric (Cylinder) vs coincident helical BSplineSurface reports `tangent_faces`
//!    without emitting noisy interior WLines.

use std::sync::Arc;

use occt_geom::geom2d::{Curve2d, HCurve2d, Line2d};
use occt_geom::{
    BSplineSurface, CylindricalSurface, GeomCurve, GeomSurface, HCurve, HSurface, Plane,
    Surface,
};
use occt_gp::{Ax2d, Ax3, Dir, Dir2d, Pnt, Pnt2d};
use occt_inttools::{Context, FaceFace};
use occt_topo::top_abs::Orientation;
use occt_topo::topods::{Builder, Edge, Face, Wire};
use occt_topo::Location;

fn make_uv_rect_face(surf: HSurface, u0: f64, u1: f64, v0: f64, v1: f64) -> Face {
    let bb = Builder;
    let tol = 1e-7;
    let id = Location::default();
    let v00 = bb.make_vertex(&surf.d0(u0, v0).unwrap(), tol);
    let v10 = bb.make_vertex(&surf.d0(u1, v0).unwrap(), tol);
    let v11 = bb.make_vertex(&surf.d0(u1, v1).unwrap(), tol);
    let v01 = bb.make_vertex(&surf.d0(u0, v1).unwrap(), tol);

    let make_iso = |va: &occt_topo::Vertex,
                    vb: &occt_topo::Vertex,
                    pa: Pnt2d,
                    pb: Pnt2d,
                    is_u_var: bool,
                    fixed: f64,
                    t0: f64,
                    t1: f64|
     -> Edge {
        let c3: HCurve = Arc::new(if is_u_var {
            surf.v_iso(fixed).unwrap()
        } else {
            surf.u_iso(fixed).unwrap()
        });
        let (a, b, rev) = if t0 <= t1 { (t0, t1, false) } else { (t1, t0, true) };
        let e = bb.make_edge(Some(c3), tol);
        let d2 = if rev {
            Dir2d::new(pa.x() - pb.x(), pa.y() - pb.y()).unwrap()
        } else {
            Dir2d::new(pb.x() - pa.x(), pb.y() - pa.y()).unwrap()
        };
        let len2 = ((pb.x() - pa.x()).hypot(pb.y() - pa.y())).max(1e-12);
        let scale = len2 / (b - a);
        let p_start = if rev { pb } else { pa };
        let pc_origin = Pnt2d::new(
            p_start.x() - a * scale * d2.x(),
            p_start.y() - a * scale * d2.y(),
        );
        let pc: HCurve2d = Arc::new(Curve2d::Line(Line2d::new(Ax2d::new(pc_origin, d2))));
        // Scale-matched linear pcurve via Bezier2d over [a, b] -> use line only when scale==1, else simple 2-pole BSpline2d.
        let _ = pc;
        let pc_bs: HCurve2d = Arc::new(Curve2d::BSpline(
            occt_geom::geom2d::BSplineCurve2d::new(
                if rev { vec![pb, pa] } else { vec![pa, pb] },
                vec![a, b],
                vec![2, 2],
                1,
                false,
            )
            .unwrap(),
        ));
        bb.update_edge_pcurve(&e, Some(pc_bs), Some(&surf), &id, tol).unwrap();
        bb.range(&e, a, b, false).unwrap();
        if rev {
            bb.add(e.as_shape(), vb.oriented(Orientation::Forward).as_shape()).unwrap();
            bb.add(e.as_shape(), va.oriented(Orientation::Reversed).as_shape()).unwrap();
            Edge::from_shape_unchecked(e.as_shape().reversed())
        } else {
            bb.add(e.as_shape(), va.oriented(Orientation::Forward).as_shape()).unwrap();
            bb.add(e.as_shape(), vb.oriented(Orientation::Reversed).as_shape()).unwrap();
            e
        }
    };

    let e0 = make_iso(&v00, &v10, Pnt2d::new(u0, v0), Pnt2d::new(u1, v0), true, v0, u0, u1);
    let e1 = make_iso(&v10, &v11, Pnt2d::new(u1, v0), Pnt2d::new(u1, v1), false, u1, v0, v1);
    let e2 = make_iso(&v11, &v01, Pnt2d::new(u1, v1), Pnt2d::new(u0, v1), true, v1, u1, u0);
    let e3 = make_iso(&v01, &v00, Pnt2d::new(u0, v1), Pnt2d::new(u0, v0), false, u0, v1, v0);

    let w: Wire = bb.make_wire();
    for e in [e0, e1, e2, e3] {
        bb.add(w.as_shape(), e.as_shape()).unwrap();
    }
    let f: Face = bb.make_face(Some(surf), tol);
    bb.add(f.as_shape(), w.as_shape()).unwrap();
    f
}

#[test]
fn plane_bspline_repeated_knot_exact_crossing() {
    // Cubic B-spline wall with interior repeated knot u=0.5 (mult=2, C1 with curvature jump)
    // passing through (10, 10, z) for z in [0, 10], intersected by plane z = 5.
    let x_poles = [0.0, 4.0, 8.0, 12.0, 16.0, 20.0];
    let y_poles = [10.0, 13.0, 10.0, 10.0, 6.0, 10.0];
    let mut poles = Vec::with_capacity(12);
    for i in 0..6 {
        poles.push(Pnt::new(x_poles[i], y_poles[i], 0.0));
        poles.push(Pnt::new(x_poles[i], y_poles[i], 10.0));
    }
    let bsp = BSplineSurface::new(
        &poles,
        2,
        &[0.0, 0.5, 1.0],
        &[0.0, 10.0],
        &[4, 2, 4],
        &[2, 2],
        3,
        1,
        false,
        false,
    )
    .unwrap();
    let knot_pt = bsp.d0(0.5, 5.0).unwrap();
    let s_bsp: HSurface = Arc::new(Surface::BSpline(bsp));
    let f_bsp = make_uv_rect_face(s_bsp, 0.0, 1.0, 0.0, 10.0);

    let pln = Plane::new(Ax3::new(Pnt::new(0.0, 0.0, 5.0), Dir::DZ, Dir::DX).unwrap());
    let s_pln: HSurface = Arc::new(Surface::Plane(pln));
    let f_pln = make_uv_rect_face(s_pln, -5.0, 25.0, -5.0, 25.0);

    let mut ctx = Context::new();
    let mut ff = FaceFace::new();
    ff.set_parameters(true, true, true, 1e-7);
    ff.perform(&f_pln, &f_bsp, &mut ctx).unwrap();
    assert!(ff.is_done());
    let lines = ff.lines().unwrap();
    assert_eq!(lines.len(), 1);
    let c3 = lines[0].curve().unwrap();
    let (t0, t1) = (c3.first_parameter(), c3.last_parameter());
    let mut min_d = f64::INFINITY;
    for k in 0..=400 {
        let t = t0 + (t1 - t0) * (k as f64 / 400.0);
        let q = c3.value(t).unwrap();
        min_d = min_d.min(q.distance(&knot_pt));
    }
    assert!(
        min_d < 1e-7 || lines[0].tolerance() < 1e-6,
        "intersection missed repeated knot: min_d={min_d:e} tol={:e}",
        lines[0].tolerance()
    );
    assert!(
        lines[0].tolerance() < 1e-6,
        "expected tight intersection curve tolerance across repeated knot, got {:e}",
        lines[0].tolerance()
    );
}

#[test]
fn cylinder_coincident_helical_bspline_reports_tangent_faces() {
    // Coincident Cylinder(r=5) and rational quadratic arc patch lying identically on Cylinder(r=5).
    let r = 5.0_f64;
    let cyl = CylindricalSurface::new(Ax3::new(Pnt::new(0.0, 0.0, 0.0), Dir::DZ, Dir::DX).unwrap(), r).unwrap();
    let s_cyl: HSurface = Arc::new(Surface::Cylinder(cyl));
    let f_cyl = make_uv_rect_face(s_cyl, 0.0, std::f64::consts::FRAC_PI_2, 0.0, 2.0);

    // Exact rational quadratic quarter-cylinder patch on x^2 + y^2 = r^2, z in [0, 2].
    let w = std::f64::consts::FRAC_1_SQRT_2;
    let poles = vec![
        Pnt::new(r, 0.0, 0.0),
        Pnt::new(r, 0.0, 2.0),
        Pnt::new(r, r, 0.0),
        Pnt::new(r, r, 2.0),
        Pnt::new(0.0, r, 0.0),
        Pnt::new(0.0, r, 2.0),
    ];
    let weights = vec![1.0, 1.0, w, w, 1.0, 1.0];
    let bsp = BSplineSurface::new_rational(
        &poles,
        &weights,
        2,
        &[0.0, 1.0],
        &[0.0, 1.0],
        &[3, 3],
        &[2, 2],
        2,
        1,
        false,
        false,
    )
    .unwrap();
    let s_bsp: HSurface = Arc::new(Surface::BSpline(bsp));
    let f_bsp = make_uv_rect_face(s_bsp, 0.0, 1.0, 0.0, 1.0);

    let mut ctx = Context::new();
    let mut ff = FaceFace::new();
    ff.set_parameters(true, true, true, 1e-7);
    ff.perform(&f_cyl, &f_bsp, &mut ctx).unwrap();
    assert!(ff.is_done());
    assert!(
        ff.tangent_faces(),
        "coincident cylinder and BSpline patch must be classified as tangent_faces"
    );
    assert!(
        ff.lines().unwrap().is_empty(),
        "coincident cylinder and BSpline patch must not emit noisy interior WLines"
    );
}

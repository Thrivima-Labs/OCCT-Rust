//! Unit tests for non-analytic surface classification (`SurfacePolyhedron` + Newton-Raphson),
//! thin curved wire refinement in `FClass2d`, general `ext_cc_line`, and `defl_curv_intervals`.

use std::sync::Arc;

use occt_classify::brep_class3d::{CurvesFaceIntersector, SolidClassifier};
use occt_classify::ext_cc::ext_cc_line;
use occt_classify::ext_pc2d::defl_curv_intervals;
use occt_classify::fclass2d::FClass2d;
use occt_classify::int_curve_surface::TransitionOnCurve;
use occt_extrema::curve_tool::CurveTool;
use occt_geom::geom2d::{BezierCurve2d, Circle2d, Curve2d, HCurve2d, Line2d};
use occt_geom::{
    BSplineCurve, BezierCurve, BezierSurface, Curve, CurveType, Geom2dAdaptorCurve, GeomCurve, HCurve, HSurface, Line,
    Plane, Surface, SurfaceOfLinearExtrusion, SurfaceOfRevolution,
};
use occt_gp::{Ax1, Ax2d, Ax3, Dir, Dir2d, Lin, Pnt, Pnt2d, Vec3};
use occt_topo::top_abs::{Orientation, State};
use occt_topo::topods::{Builder, Edge, Face, Shell, Solid, Vertex, Wire};
use occt_topo::Location;

/// Helper: build a rectangular face on `surf` covering `[u1, u2] x [v1, v2]` with 4 boundary edges & pcurves.
fn make_rect_face(surf: HSurface, u1: f64, u2: f64, v1: f64, v2: f64) -> Face {
    use occt_geom::GeomSurface;
    let bb = Builder;
    let tol = 1e-7;
    let id = Location::default();

    let p00 = surf.d0(u1, v1).unwrap();
    let p10 = surf.d0(u2, v1).unwrap();
    let p11 = surf.d0(u2, v2).unwrap();
    let p01 = surf.d0(u1, v2).unwrap();

    let v00: Vertex = bb.make_vertex(&p00, tol);
    let v10: Vertex = bb.make_vertex(&p10, tol);
    let v11: Vertex = bb.make_vertex(&p11, tol);
    let v01: Vertex = bb.make_vertex(&p01, tol);

    let make_edge = |va: &Vertex, vb: &Vertex, pa: Pnt2d, pb: Pnt2d, is_u: bool, fixed: f64, t0: f64, t1: f64| -> Edge {
        // Sample 3D boundary curve as a degree-4 Bezier curve.
        let n = 5;
        let mut pts3 = Vec::with_capacity(n);
        for i in 0..n {
            let t = t0 + (t1 - t0) * (i as f64 / (n - 1) as f64);
            let p = if is_u { surf.d0(t, fixed).unwrap() } else { surf.d0(fixed, t).unwrap() };
            pts3.push(p);
        }
        let c3: HCurve = Arc::new(Curve::Bezier(BezierCurve::new(pts3).unwrap()));
        let e = bb.make_edge(Some(c3), tol);
        let pc: HCurve2d = Arc::new(Curve2d::Bezier(BezierCurve2d::new(vec![pa, pb]).unwrap()));
        bb.update_edge_pcurve(&e, Some(pc), Some(&surf), &id, tol).unwrap();
        bb.range(&e, 0.0, 1.0, false).unwrap();

        bb.add(e.as_shape(), va.oriented(Orientation::Forward).as_shape()).unwrap();
        bb.add(e.as_shape(), vb.oriented(Orientation::Reversed).as_shape()).unwrap();
        e
    };

    let e_bot = make_edge(&v00, &v10, Pnt2d::new(u1, v1), Pnt2d::new(u2, v1), true, v1, u1, u2);
    let e_right = make_edge(&v10, &v11, Pnt2d::new(u2, v1), Pnt2d::new(u2, v2), false, u2, v1, v2);
    let e_top = make_edge(&v11, &v01, Pnt2d::new(u2, v2), Pnt2d::new(u1, v2), true, v2, u2, u1);
    let e_left = make_edge(&v01, &v00, Pnt2d::new(u1, v2), Pnt2d::new(u1, v1), false, u1, v2, v1);

    let wire: Wire = bb.make_wire();
    bb.add(wire.as_shape(), e_bot.as_shape()).unwrap();
    bb.add(wire.as_shape(), e_right.as_shape()).unwrap();
    bb.add(wire.as_shape(), e_top.as_shape()).unwrap();
    bb.add(wire.as_shape(), e_left.as_shape()).unwrap();

    let face: Face = bb.make_face(Some(surf), tol);
    bb.add(face.as_shape(), wire.as_shape()).unwrap();
    face
}

fn make_bezier_dome_surface(bump_z: f64) -> HSurface {
    // 4x4 Bezier patch over x in [-1, 1], y in [-1, 1], z = 1 on boundary, bumped at center.
    let xs = [-1.0, -1.0 / 3.0, 1.0 / 3.0, 1.0];
    let ys = [-1.0, -1.0 / 3.0, 1.0 / 3.0, 1.0];
    let mut poles = Vec::with_capacity(16);
    for (i, &x) in xs.iter().enumerate() {
        for (j, &y) in ys.iter().enumerate() {
            let interior = (i == 1 || i == 2) && (j == 1 || j == 2);
            let z = if interior { 1.0 + bump_z } else { 1.0 };
            poles.push(Pnt::new(x, y, z));
        }
    }
    Arc::new(Surface::Bezier(BezierSurface::new(&poles, 4).unwrap()))
}

#[test]
fn bezier_face_intersector_hits_and_transitions() {
    let surf = make_bezier_dome_surface(0.8);
    let face = make_rect_face(surf.clone(), 0.0, 1.0, 0.0, 1.0);

    let mut inter = CurvesFaceIntersector::new(&face, true).unwrap();
    assert!(!inter.bounding().is_void(), "polyhedron bounding box must be populated");

    // Vertical ray up through center (0, 0, -5) -> +Z: surface normal is +Z, so dot(dir, n) > 0 => Out.
    let ray_up = Lin::from_pnt_dir(Pnt::new(0.0, 0.0, -5.0), Dir::DZ);
    inter.perform(&ray_up, -100.0, 100.0).unwrap();
    assert!(inter.is_done());
    assert_eq!(inter.nb_pnt(), 1);
    let p = inter.pnt(1);
    assert!(p.x().abs() < 1e-8 && p.y().abs() < 1e-8);
    // For symmetric 4x4 Bezier at (0.5, 0.5): Bernstein weights at 0.5 are [1/8, 3/8, 3/8, 1/8],
    // interior sum = (6/8)*(6/8) = 9/16 = 0.5625 => z = 1.0 + 0.8 * 0.5625 = 1.45.
    assert!((p.z() - 1.45).abs() < 1e-8, "expected z=1.45, got {}", p.z());
    assert_eq!(inter.transition(1), TransitionOnCurve::Out);
    assert_eq!(inter.state(1), State::In);

    // Reversed face flips transition to In.
    let rev_face = face.oriented(Orientation::Reversed);
    let mut inter_rev = CurvesFaceIntersector::new(&rev_face, true).unwrap();
    inter_rev.perform(&ray_up, -100.0, 100.0).unwrap();
    assert_eq!(inter_rev.nb_pnt(), 1);
    assert_eq!(inter_rev.transition(1), TransitionOnCurve::In);

    // Ray missing the patch entirely.
    let ray_miss = Lin::from_pnt_dir(Pnt::new(5.0, 5.0, -5.0), Dir::DZ);
    inter.perform(&ray_miss, -100.0, 100.0).unwrap();
    assert_eq!(inter.nb_pnt(), 0);
}

#[test]
fn solid_classifier_with_bezier_dome_top() {
    // Build a closed solid: [-1,1] x [-1,1] x [-1,1] with a bumped Bezier top face (z up to 1.45)
    // and 5 planar faces (bottom + 4 sides), all oriented outward.
    let bb = Builder;
    let shell: Shell = bb.make_shell();

    // Top: Bezier dome (normal +Z => outward)
    let f_top = make_rect_face(make_bezier_dome_surface(0.8), 0.0, 1.0, 0.0, 1.0);
    bb.add(shell.as_shape(), f_top.as_shape()).unwrap();

    // Bottom: plane z = -1, normal -Z => outward
    let pln_bot: HSurface = Arc::new(Surface::Plane(Plane::new(
        Ax3::new(Pnt::new(0.0, 0.0, -1.0), Dir::new(0.0, 0.0, -1.0).unwrap(), Dir::DX).unwrap(),
    )));
    let f_bot = make_rect_face(pln_bot, -1.0, 1.0, -1.0, 1.0);
    bb.add(shell.as_shape(), f_bot.as_shape()).unwrap();

    // +X face: x = 1, normal +X
    let pln_px: HSurface = Arc::new(Surface::Plane(Plane::new(
        Ax3::new(Pnt::new(1.0, 0.0, 0.0), Dir::DX, Dir::DY).unwrap(),
    )));
    bb.add(shell.as_shape(), make_rect_face(pln_px, -1.0, 1.0, -1.0, 1.0).as_shape()).unwrap();

    // -X face: x = -1, normal -X
    let pln_mx: HSurface = Arc::new(Surface::Plane(Plane::new(
        Ax3::new(Pnt::new(-1.0, 0.0, 0.0), Dir::new(-1.0, 0.0, 0.0).unwrap(), Dir::DY).unwrap(),
    )));
    bb.add(shell.as_shape(), make_rect_face(pln_mx, -1.0, 1.0, -1.0, 1.0).as_shape()).unwrap();

    // +Y face: y = 1, normal +Y
    let pln_py: HSurface = Arc::new(Surface::Plane(Plane::new(
        Ax3::new(Pnt::new(0.0, 1.0, 0.0), Dir::DY, Dir::DZ).unwrap(),
    )));
    bb.add(shell.as_shape(), make_rect_face(pln_py, -1.0, 1.0, -1.0, 1.0).as_shape()).unwrap();

    // -Y face: y = -1, normal -Y
    let pln_my: HSurface = Arc::new(Surface::Plane(Plane::new(
        Ax3::new(Pnt::new(0.0, -1.0, 0.0), Dir::new(0.0, -1.0, 0.0).unwrap(), Dir::DZ).unwrap(),
    )));
    bb.add(shell.as_shape(), make_rect_face(pln_my, -1.0, 1.0, -1.0, 1.0).as_shape()).unwrap();

    let solid: Solid = bb.make_solid();
    bb.add(solid.as_shape(), shell.as_shape()).unwrap();

    let mut sc = SolidClassifier::new(solid.as_shape()).unwrap();
    // Deep inside
    sc.perform(&Pnt::new(0.0, 0.0, 0.0), 1e-7).unwrap();
    assert_eq!(sc.state(), State::In);
    // Inside the bumped dome region (above z=1.0, below z=1.45!)
    sc.perform(&Pnt::new(0.0, 0.0, 1.25), 1e-7).unwrap();
    assert_eq!(sc.state(), State::In);
    // On the curved Bezier dome apex
    sc.perform(&Pnt::new(0.0, 0.0, 1.45), 1e-7).unwrap();
    assert_eq!(sc.state(), State::On);
    // Just above the curved Bezier dome apex
    sc.perform(&Pnt::new(0.0, 0.0, 1.6), 1e-7).unwrap();
    assert_eq!(sc.state(), State::Out);
    // Far outside
    sc.perform(&Pnt::new(5.0, 0.0, 0.0), 1e-7).unwrap();
    assert_eq!(sc.state(), State::Out);
    // Infinite point must be Out
    sc.perform_infinite_point().unwrap();
    assert_eq!(sc.state(), State::Out);
}

#[test]
fn revolution_and_extrusion_surface_intersector() {
    // SurfaceOfRevolution: quarter-ellipse meridian revolved around Z.
    let meridian: HCurve = Arc::new(Curve::Bezier(
        BezierCurve::new(vec![
            Pnt::new(2.0, 0.0, 0.0),
            Pnt::new(2.0, 0.0, 1.0),
            Pnt::new(1.0, 0.0, 2.0),
        ])
        .unwrap(),
    ));
    let rev_surf: HSurface = Arc::new(Surface::Revolution(
        SurfaceOfRevolution::new(meridian, &Ax1::new(Pnt::new(0.0, 0.0, 0.0), Dir::DZ)),
    ));
    let rev_face = make_rect_face(rev_surf, 0.0, std::f64::consts::PI, 0.0, 1.0);
    let mut inter = CurvesFaceIntersector::new(&rev_face, true).unwrap();
    // Ray along +Y at z = 0.5 should hit the revolved surface once at y > 0.
    let ray = Lin::from_pnt_dir(Pnt::new(0.0, 0.0, 0.5), Dir::DY);
    inter.perform(&ray, 0.0, 10.0).unwrap();
    assert_eq!(inter.nb_pnt(), 1);
    let hit = inter.pnt(1);
    assert!(hit.y() > 1.5 && hit.y() < 2.1 && (hit.z() - 0.5).abs() < 1e-7);

    // SurfaceOfLinearExtrusion: parabolic Bezier in XY extruded along +Z.
    let profile: HCurve = Arc::new(Curve::Bezier(
        BezierCurve::new(vec![
            Pnt::new(-1.0, 0.0, 0.0),
            Pnt::new(0.0, 1.0, 0.0),
            Pnt::new(1.0, 0.0, 0.0),
        ])
        .unwrap(),
    ));
    let ext_surf: HSurface = Arc::new(Surface::LinearExtrusion(SurfaceOfLinearExtrusion::new(profile, Dir::DZ)));
    let ext_face = make_rect_face(ext_surf, 0.0, 1.0, 0.0, 3.0);
    let mut inter_ext = CurvesFaceIntersector::new(&ext_face, true).unwrap();
    let ray_y = Lin::from_pnt_dir(Pnt::new(0.0, -2.0, 1.5), Dir::DY);
    inter_ext.perform(&ray_y, 0.0, 10.0).unwrap();
    assert_eq!(inter_ext.nb_pnt(), 1);
    let h = inter_ext.pnt(1);
    // At u = 0.5, quadratic Bezier (-1,0),(0,1),(1,0) evaluates to (0, 0.5).
    assert!(h.x().abs() < 1e-8 && (h.y() - 0.5).abs() < 1e-8 && (h.z() - 1.5).abs() < 1e-8);
}

#[test]
fn fclass2d_thin_curved_sliver_refinement() {
    // Thin curved annulus arc: R_outer = 1.0, R_inner = 0.9999 (thickness = 1e-4), angle [0, pi].
    // Initial coarse discretization has sag >> 1e-4, triggering the adaptive deflection refinement path.
    let bb = Builder;
    let tol = 1e-7;
    let id = Location::default();
    let pln: HSurface = Arc::new(Surface::Plane(Plane::new(Ax3::default())));

    let r_out = 1.0;
    let r_in = 0.9999;
    let p_a = Pnt2d::new(r_out, 0.0);
    let p_b = Pnt2d::new(-r_out, 0.0);
    let p_c = Pnt2d::new(-r_in, 0.0);
    let p_d = Pnt2d::new(r_in, 0.0);

    let va = bb.make_vertex(&Pnt::new(p_a.x(), p_a.y(), 0.0), tol);
    let vb = bb.make_vertex(&Pnt::new(p_b.x(), p_b.y(), 0.0), tol);
    let vc = bb.make_vertex(&Pnt::new(p_c.x(), p_c.y(), 0.0), tol);
    let vd = bb.make_vertex(&Pnt::new(p_d.x(), p_d.y(), 0.0), tol);

    let make_arc_edge = |r: f64, v1: &Vertex, v2: &Vertex, rev: bool| -> Edge {
        let c3: HCurve = Arc::new(Curve::Circle(
            occt_geom::Circle::new(occt_gp::Ax2::default(), r).unwrap(),
        ));
        let e = bb.make_edge(Some(c3), tol);
        let c2: HCurve2d = Arc::new(Curve2d::Circle(
            Circle2d::new(&Ax2d::default(), r, true).unwrap(),
        ));
        bb.update_edge_pcurve(&e, Some(c2), Some(&pln), &id, tol).unwrap();
        bb.range(&e, 0.0, std::f64::consts::PI, false).unwrap();
        if !rev {
            bb.add(e.as_shape(), v1.oriented(Orientation::Forward).as_shape()).unwrap();
            bb.add(e.as_shape(), v2.oriented(Orientation::Reversed).as_shape()).unwrap();
            e
        } else {
            bb.add(e.as_shape(), v2.oriented(Orientation::Forward).as_shape()).unwrap();
            bb.add(e.as_shape(), v1.oriented(Orientation::Reversed).as_shape()).unwrap();
            e.oriented(Orientation::Reversed)
        }
    };

    let make_seg_edge = |pa: Pnt2d, pb: Pnt2d, v1: &Vertex, v2: &Vertex| -> Edge {
        let d = Vec3::new(pb.x() - pa.x(), pb.y() - pa.y(), 0.0);
        let len = d.magnitude();
        let c3: HCurve = Arc::new(Curve::Line(Line::new(Ax1::new(
            Pnt::new(pa.x(), pa.y(), 0.0),
            Dir::new(d.x() / len, d.y() / len, 0.0).unwrap(),
        ))));
        let e = bb.make_edge(Some(c3), tol);
        let c2: HCurve2d = Arc::new(Curve2d::Line(Line2d::new(Ax2d::new(
            pa,
            Dir2d::new(d.x() / len, d.y() / len).unwrap(),
        ))));
        bb.update_edge_pcurve(&e, Some(c2), Some(&pln), &id, tol).unwrap();
        bb.range(&e, 0.0, len, false).unwrap();
        bb.add(e.as_shape(), v1.oriented(Orientation::Forward).as_shape()).unwrap();
        bb.add(e.as_shape(), v2.oriented(Orientation::Reversed).as_shape()).unwrap();
        e
    };

    let e1 = make_arc_edge(r_out, &va, &vb, false);
    let e2 = make_seg_edge(p_b, p_c, &vb, &vc);
    let e3 = make_arc_edge(r_in, &vc, &vd, true);
    let e4 = make_seg_edge(p_d, p_a, &vd, &va);

    let wire: Wire = bb.make_wire();
    bb.add(wire.as_shape(), e1.as_shape()).unwrap();
    bb.add(wire.as_shape(), e2.as_shape()).unwrap();
    bb.add(wire.as_shape(), e3.as_shape()).unwrap();
    bb.add(wire.as_shape(), e4.as_shape()).unwrap();

    let face: Face = bb.make_face(Some(pln), tol);
    bb.add(face.as_shape(), wire.as_shape()).unwrap();

    // Must not return NotImplemented!
    let cls = FClass2d::new(&face, 1e-7).unwrap();
    // Midpoint of the thin sliver at angle pi/2, r = 0.99995
    assert_eq!(cls.perform(&Pnt2d::new(0.0, 0.99995), false).unwrap(), State::In);
    // Just outside inner radius
    assert_eq!(cls.perform(&Pnt2d::new(0.0, 0.9995), false).unwrap(), State::Out);
    // Just outside outer radius
    assert_eq!(cls.perform(&Pnt2d::new(0.0, 1.0005), false).unwrap(), State::Out);
}

#[test]
fn ext_cc_line_and_defl_curv_intervals_freeform() {
    // Free-form Bezier curve: y = 0.5 at u = 0.5, intersected by line along Z at (0, 0.5, z).
    struct BezWrap(BezierCurve);
    impl CurveTool for BezWrap {
        fn first_parameter(&self) -> f64 { 0.0 }
        fn last_parameter(&self) -> f64 { 1.0 }
        fn get_type(&self) -> CurveType { CurveType::BezierCurve }
        fn nb_intervals(&self, _: occt_geom::Shape) -> occt_extrema::Result<i32> { Ok(1) }
        fn intervals(&self, _: occt_geom::Shape) -> occt_extrema::Result<Vec<f64>> { Ok(vec![0.0, 1.0]) }
        fn is_periodic(&self) -> occt_extrema::Result<bool> { Ok(false) }
        fn period(&self) -> occt_extrema::Result<f64> { unreachable!() }
        fn resolution(&self, r: f64) -> f64 { r }
        fn value(&self, u: f64) -> occt_extrema::Result<Pnt> { Ok(self.0.d0(u)?) }
        fn d1(&self, u: f64) -> occt_extrema::Result<(Pnt, Vec3)> {
            let r = self.0.d1(u)?;
            Ok((r.p, r.d1))
        }
        fn d2(&self, u: f64) -> occt_extrema::Result<(Pnt, Vec3, Vec3)> {
            let r = self.0.d2(u)?;
            Ok((r.p, r.d1, r.d2))
        }
        fn dn(&self, u: f64, n: i32) -> occt_extrema::Result<Vec3> { Ok(self.0.dn(u, n)?) }
        fn line(&self) -> occt_extrema::Result<Lin> { unreachable!() }
        fn circle(&self) -> occt_extrema::Result<occt_gp::Circ> { unreachable!() }
        fn ellipse(&self) -> occt_extrema::Result<occt_gp::Elips> { unreachable!() }
        fn hyperbola(&self) -> occt_extrema::Result<occt_gp::Hypr> { unreachable!() }
        fn parabola(&self) -> occt_extrema::Result<occt_gp::Parab> { unreachable!() }
        fn bezier(&self) -> occt_extrema::Result<&BezierCurve> { Ok(&self.0) }
        fn bspline(&self) -> occt_extrema::Result<&BSplineCurve> { unreachable!() }
    }

    let bez = BezWrap(
        BezierCurve::new(vec![
            Pnt::new(-1.0, 0.0, 0.0),
            Pnt::new(0.0, 1.0, 0.0),
            Pnt::new(1.0, 0.0, 0.0),
        ])
        .unwrap(),
    );
    let line = Lin::from_pnt_dir(Pnt::new(0.0, 0.5, -1.0), Dir::DZ);
    let res = ext_cc_line(&bez, &line, 0.0, 1.0, -5.0, 5.0).unwrap();
    assert!(res.done);
    let min_sq = res.sq.iter().copied().fold(f64::INFINITY, f64::min);
    assert!(min_sq < 1e-12, "expected intersection sq_dist ~ 0, got {min_sq}");

    // 2D Bezier curve deflection intervals
    let c2: HCurve2d = Arc::new(Curve2d::Bezier(
        BezierCurve2d::new(vec![
            Pnt2d::new(0.0, 0.0),
            Pnt2d::new(1.0, 2.0),
            Pnt2d::new(2.0, 0.0),
        ])
        .unwrap(),
    ));
    let ad = Geom2dAdaptorCurve::new(&c2).unwrap();
    let iv = defl_curv_intervals(&ad).unwrap();
    assert!(iv.len() >= 2);
    assert!((iv[0] - 0.0).abs() < 1e-12);
    assert!((*iv.last().unwrap() - 1.0).abs() < 1e-12);
    for w in iv.windows(2) {
        assert!(w[1] > w[0]);
    }
}

#[test]
fn bspline_surface_multi_hit_and_grazing() {
    // Wavy cubic BSpline surface z = sin(pi * u) * cos(pi * v) over [0, 2] x [0, 1] -> horizontal ray hits twice!
    use occt_geom::BSplineSurface;
    let nu = 7usize;
    let nv = 5usize;
    let mut poles = Vec::with_capacity(nu * nv);
    for i in 0..nu {
        let x = 2.0 * (i as f64) / ((nu - 1) as f64);
        for j in 0..nv {
            let y = (j as f64) / ((nv - 1) as f64);
            let z = (std::f64::consts::PI * x).sin();
            poles.push(Pnt::new(x, y, z));
        }
    }
    let u_knots = vec![0.0, 0.5, 1.0, 1.5, 2.0];
    let u_mults = vec![4, 1, 1, 1, 4];
    let v_knots = vec![0.0, 0.5, 1.0];
    let v_mults = vec![4, 1, 4];
    let bsp = BSplineSurface::new(&poles, nv, &u_knots, &v_knots, &u_mults, &v_mults, 3, 3, false, false).unwrap();
    let surf: HSurface = Arc::new(Surface::BSpline(bsp));
    let face = make_rect_face(surf, 0.0, 2.0, 0.0, 1.0);

    let mut inter = CurvesFaceIntersector::new(&face, true).unwrap();
    // Horizontal ray along +X at y=0.5, z=0.3 should intersect the positive half-wave twice!
    let ray = Lin::from_pnt_dir(Pnt::new(-1.0, 0.5, 0.3), Dir::DX);
    inter.perform(&ray, 0.0, 10.0).unwrap();
    assert!(inter.is_done());
    assert_eq!(inter.nb_pnt(), 2, "expected 2 intersections across wavy BSpline hump");
    assert!(inter.w_parameter(1) < inter.w_parameter(2));
    // Opposite transitions entering and leaving the hump
    assert_ne!(inter.transition(1), inter.transition(2));
}

#[test]
fn multi_turn_helical_bspline_ray_no_aliasing() {
    // Regression test: a C2 simple-knot cubic B-spline wrapping 20 helical turns along V
    // previously aliased in SurfacePolyhedron::build (Cont::C2 returned 1 span -> 16 samples
    // across 20 turns, missing ray hits on threaded rods).
    use occt_geom::BSplineSurface;
    let n_turns = 20usize;
    let pts_per_turn = 8usize;
    let n_spans = n_turns * pts_per_turn;
    let nv = n_spans + 3; // clamped cubic B-spline with simple interior knots
    let nu = 2usize;
    let r = 5.0_f64;
    let pitch = 1.5_f64;
    let width = 0.25_f64;
    let mut v_knots = Vec::with_capacity(n_spans + 1);
    let mut v_mults = Vec::with_capacity(n_spans + 1);
    for k in 0..=n_spans {
        v_knots.push(k as f64 / n_spans as f64);
        v_mults.push(if k == 0 || k == n_spans { 4 } else { 1 });
    }
    let u_knots = vec![0.0, 1.0];
    let u_mults = vec![2, 2];
    let mut poles = Vec::with_capacity(nu * nv);
    for iu in 0..nu {
        let z_off = if iu == 0 { -0.5 * width } else { 0.5 * width };
        for iv in 0..nv {
            let frac = iv as f64 / (nv - 1) as f64;
            let ang = frac * (n_turns as f64) * std::f64::consts::TAU;
            let z = frac * (n_turns as f64) * pitch + z_off;
            poles.push(Pnt::new(r * ang.cos(), r * ang.sin(), z));
        }
    }
    let bsp = BSplineSurface::new(
        &poles,
        nv,
        &u_knots,
        &v_knots,
        &u_mults,
        &v_mults,
        1,
        3,
        false,
        false,
    )
    .unwrap();
    let surf: HSurface = Arc::new(Surface::BSpline(bsp));
    let face = make_rect_face(surf.clone(), 0.0, 1.0, 0.0, 1.0);

    let mut inter = CurvesFaceIntersector::new(&face, true).unwrap();
    // Radial ray at z = 15.0 (turn 10, angle 0 -> x = +r, y = 0) must hit the helical ribbon.
    let ray = Lin::from_pnt_dir(Pnt::new(0.0, 0.0, 15.0), Dir::DX);
    inter.perform(&ray, 0.0, 20.0).unwrap();
    assert!(inter.is_done());
    assert!(
        inter.nb_pnt() >= 1,
        "expected radial ray to hit 20-turn helical B-spline at z=15.0, got 0 hits"
    );
    let w = inter.w_parameter(1);
    let p_hit = Pnt::new(w, 0.0, 15.0);
    let (u_hit, v_hit) = (inter.u_parameter(1), inter.v_parameter(1));
    let p_surf = occt_geom::GeomSurface::d0(surf.as_ref(), u_hit, v_hit).unwrap();
    assert!(
        p_surf.distance(&p_hit) < 1e-6 && w > 4.0 && w <= r + 1e-6,
        "expected accurate helical hit on surface, got w={w}, dist={:e}",
        p_surf.distance(&p_hit)
    );
}

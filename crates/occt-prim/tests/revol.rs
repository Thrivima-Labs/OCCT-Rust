//! Comprehensive unit tests for BRepPrimAPI_MakeRevol (`occt_prim::MakeRevol`):
//! exact analytical volumes / areas via `occt_gprop` and full topological + geometric validity
//! via `occt_check::Analyzer`.

use occt_check::Analyzer;
use occt_geom::geom2d::{Curve2d, Line2d};
use occt_geom::{BSplineCurve, Circle, Curve, Ellipse, Line, Plane, Surface};
use occt_gp::{elslib, precision, Ax1, Ax2, Ax3, Circ, Dir, Dir2d, Elips, Lin, Lin2d, Pln, Pnt, Pnt2d, Trsf, Vec3, D};
use occt_gprop::{surface_properties, volume_properties};
use occt_prim::{Error, MakeRevol};
use occt_topo::brep::tool;
use occt_topo::{Builder, Edge, Explorer, Face, Orientation, Shape, ShapeEnum, Vertex, Wire};
use std::f64::consts::PI;
use std::sync::Arc;

const TOL: f64 = precision::confusion();

/// Assert that `shape` is valid according to `occt_check::Analyzer`, printing detailed failure
/// diagnostics on mismatch.
fn assert_valid(label: &str, shape: &Shape) {
    let analyzer = Analyzer::new(shape, true).unwrap_or_else(|e| panic!("{label}: Analyzer::new failed: {e}"));
    let valid = analyzer.is_valid(shape).unwrap_or_else(|e| panic!("{label}: is_valid failed: {e}"));
    if !valid {
        let mut msg = format!("{label}: BRepCheck_Analyzer reported invalid shape!\n");
        let mut ex_types = [
            ShapeEnum::Solid,
            ShapeEnum::Shell,
            ShapeEnum::Face,
            ShapeEnum::Wire,
            ShapeEnum::Edge,
            ShapeEnum::Vertex,
        ];
        for st in &mut ex_types {
            let mut ex = Explorer::find(shape, *st);
            let mut idx = 0;
            while ex.more() {
                let s = ex.current();
                if let Some(res) = analyzer.result(s) {
                    let st_list = res.status();
                    if st_list.iter().any(|x| !matches!(x, occt_check::Status::NoError)) {
                        msg.push_str(&format!("  {st:?}[{idx}] status: {st_list:?}\n"));
                    }
                    // Also check context statuses on the parent shape
                    for (ctx_idx, (_, list)) in res.base().contexts().enumerate() {
                        if list.iter().any(|x| !matches!(x, occt_check::Status::NoError)) {
                            msg.push_str(&format!("  {st:?}[{idx}] in context[{ctx_idx}]: {list:?}\n"));
                        }
                    }
                }
                idx += 1;
                ex.next();
            }
        }
        panic!("{msg}");
    }
}

fn assert_volume(label: &str, shape: &Shape, expected: f64, rel_tol: f64) {
    let props = volume_properties(shape, false, false)
        .unwrap_or_else(|e| panic!("{label}: volume_properties failed: {e}"));
    let vol = props.mass();
    let err = (vol - expected).abs();
    let limit = expected.abs().max(1.0) * rel_tol;
    assert!(
        err <= limit,
        "{label}: volume mismatch: got {vol:.12}, expected {expected:.12} (diff {err:.3e} > {limit:.3e})"
    );
}

fn assert_area(label: &str, shape: &Shape, expected: f64, rel_tol: f64) {
    let props = surface_properties(shape, false)
        .unwrap_or_else(|e| panic!("{label}: surface_properties failed: {e}"));
    let area = props.mass();
    let err = (area - expected).abs();
    let limit = expected.abs().max(1.0) * rel_tol;
    assert!(
        err <= limit,
        "{label}: area mismatch: got {area:.12}, expected {expected:.12} (diff {err:.3e} > {limit:.3e})"
    );
}

fn count_shapes(shape: &Shape, typ: ShapeEnum) -> usize {
    let mut map = occt_topo::MapOfShape::new();
    let mut ex = Explorer::find(shape, typ);
    while ex.more() {
        map.add(ex.current());
        ex.next();
    }
    map.extent()
}

/// Build a line edge between two existing vertices.
fn make_line_edge(v1: &Vertex, v2: &Vertex) -> Edge {
    let p1 = tool::pnt(v1);
    let p2 = tool::pnt(v2);
    let vec = Vec3::from_points(&p1, &p2);
    let len = vec.magnitude();
    let dir = Dir::from_vec(vec).expect("non-zero segment");
    let lin = Lin::from_pnt_dir(p1, dir);
    let c = Arc::new(Curve::Line(Line::from_lin(&lin)));
    let b = Builder;
    let e = b.make_edge(Some(c), TOL);
    let vf = v1.oriented(Orientation::Forward);
    let vr = v2.oriented(Orientation::Reversed);
    b.add(&e, &vf).unwrap();
    b.add(&e, &vr).unwrap();
    b.update_vertex_on_edge(&vf, 0.0, &e, TOL).unwrap();
    b.update_vertex_on_edge(&vr, len, &e, TOL).unwrap();
    b.range(&e, 0.0, len, false).unwrap();
    e
}

/// Build a closed polygon wire in the XZ plane from `(x, z)` points, returning `(wire, edges)`.
fn make_xz_polygon_wire(pts: &[(f64, f64)]) -> (Wire, Vec<Edge>) {
    let b = Builder;
    let verts: Vec<Vertex> = pts.iter().map(|&(x, z)| b.make_vertex(&Pnt::new(x, 0.0, z), TOL)).collect();
    let w = b.make_wire();
    let mut edges = Vec::with_capacity(pts.len());
    for i in 0..pts.len() {
        let j = (i + 1) % pts.len();
        let e = make_line_edge(&verts[i], &verts[j]);
        b.add(&w, &e).unwrap();
        edges.push(e);
    }
    w.set_closed(true);
    (w, edges)
}

/// Attach explicit 2D line pcurves on `face` (with `Plane(pos)`) for all line edges in `edges`.
fn set_plane_line_pcurves(face: &Face, pos: &Ax3, edges: &[Edge]) {
    let b = Builder;
    for e in edges {
        let (cu, _, f, la) = tool::curve(e);
        let Some(Curve::Line(line)) = cu.as_deref() else { continue };
        let lin = line.lin();
        let (u0, v0) = elslib::plane_parameters(pos, lin.location());
        let dx = lin.direction().dot(pos.x_direction());
        let dy = lin.direction().dot(pos.y_direction());
        let d2d = Dir2d::new(dx, dy).unwrap();
        let l2d = Lin2d::new(Pnt2d::new(u0, v0), d2d);
        let c2d = Arc::new(Curve2d::Line(Line2d::from_lin2d(&l2d)));
        b.update_edge_pcurve_face(e, Some(c2d), face, TOL).unwrap();
        b.range(e, f, la, false).unwrap();
    }
    occt_prim::builder::update_face(face);
}

/// Build a planar face in the XZ plane (`normal = -Y` when `flip_normal == false`, `+Y` when `true`).
/// Points should be ordered CCW in `(X, Z)` when `flip_normal == false` (CW when `flip_normal == true`).
fn make_xz_polygon_face(pts: &[(f64, f64)], flip_normal: bool) -> (Face, Vec<Edge>) {
    let pos = if flip_normal {
        // Normal = +Y, X = -X, Y_plane = +Z -> right-handed
        Ax3::new(Pnt::new(0.0, 0.0, 0.0), Dir::from_d(D::Y), Dir::from_d(D::NX)).unwrap()
    } else {
        // Normal = -Y, X = +X, Y_plane = +Z -> right-handed
        Ax3::new(Pnt::new(0.0, 0.0, 0.0), Dir::from_d(D::NY), Dir::from_d(D::X)).unwrap()
    };
    let surf = Arc::new(Surface::Plane(Plane::from_pln(&Pln::new(pos))));
    let b = Builder;
    let face = b.make_face(Some(surf), TOL);
    let (wire, edges) = make_xz_polygon_wire(pts);
    b.add(&face, &wire).unwrap();
    set_plane_line_pcurves(&face, &pos, &edges);
    (face, edges)
}

/// Build a planar circular disc face in the XZ plane centered at `(cx, 0, cz)` with radius `r`.
fn make_xz_circle_face(cx: f64, cz: f64, r: f64) -> (Face, Edge) {
    let pos = Ax3::new(Pnt::new(0.0, 0.0, 0.0), Dir::from_d(D::NY), Dir::from_d(D::X)).unwrap();
    let surf = Arc::new(Surface::Plane(Plane::from_pln(&Pln::new(pos))));
    let b = Builder;
    let face = b.make_face(Some(surf), TOL);

    let circ_ax2 = Ax2::new(Pnt::new(cx, 0.0, cz), Dir::from_d(D::NY), Dir::from_d(D::X)).unwrap();
    let circ = Circ::new(circ_ax2, r).unwrap();
    let c3d = Arc::new(Curve::Circle(Circle::from_circ(&circ)));
    let e = b.make_edge(Some(c3d), TOL);
    let v = b.make_vertex(&Pnt::new(cx + r, 0.0, cz), TOL);
    b.add(&e, &v.oriented(Orientation::Forward)).unwrap();
    b.add(&e, &v.oriented(Orientation::Reversed)).unwrap();
    b.range(&e, 0.0, 2.0 * PI, false).unwrap();

    let w = b.make_wire();
    b.add(&w, &e).unwrap();
    w.set_closed(true);
    b.add(&face, &w).unwrap();
    occt_prim::builder::update_face(&face);
    (face, e)
}

fn z_axis() -> Ax1 {
    Ax1::new(Pnt::new(0.0, 0.0, 0.0), Dir::from_d(D::Z))
}

#[test]
fn test_revol_full_hollow_cylinder_tube() {
    let r_in = 3.0;
    let r_out = 5.0;
    let h = 10.0;
    let pts = [(r_in, 0.0), (r_out, 0.0), (r_out, h), (r_in, h)];
    let expected_vol = PI * (r_out * r_out - r_in * r_in) * h;

    for &copy in &[false, true] {
        let (face, edges) = make_xz_polygon_face(&pts, false);
        let rev = MakeRevol::full(&face, &z_axis(), copy).unwrap();
        let solid = rev.shape();
        assert_eq!(solid.shape_type(), ShapeEnum::Solid);
        // OCCT's FirstShape / LastShape of a full turn are the profile (or its copy).
        assert_eq!(count_shapes(rev.first_shape().unwrap(), ShapeEnum::Face), 1);
        assert_eq!(count_shapes(rev.last_shape().unwrap(), ShapeEnum::Face), 1);
        assert_eq!(count_shapes(solid, ShapeEnum::Face), 4);
        assert_eq!(count_shapes(solid, ShapeEnum::Shell), 1);

        // Verify canonical surface types and generated() traceability for every edge
        let mut cyl_count = 0;
        let mut plane_count = 0;
        // As in OCCT, without Copy the plane faces of a full turn are not reported by Generated (their edges
        // count as deleted: the sweep's IsUsed sees no copy of them used); with Copy they are.
        for e in &edges {
            let gen = rev.generated(e);
            if gen.is_empty() {
                assert!(!copy && rev.is_deleted(e));
                plane_count += 1;
                continue;
            }
            assert_eq!(gen.len(), 1, "each offset edge generates at most 1 face (copy={copy})");
            let f = Face::from_shape_unchecked(gen[0].clone());
            match tool::surface(&f).0.as_deref() {
                Some(Surface::Cylinder(_)) => cyl_count += 1,
                Some(Surface::Plane(_)) => plane_count += 1,
                other => panic!("unexpected surface type: {other:?}"),
            }
        }
        assert_eq!(cyl_count, 2);
        assert_eq!(plane_count, 2);

        if copy {
            // Ensure no TShapes are shared with input face
            let mut ex = Explorer::find(solid, ShapeEnum::Edge);
            while ex.more() {
                for orig_e in &edges {
                    assert_ne!(ex.current().tshape_addr(), orig_e.tshape_addr());
                }
                ex.next();
            }
        }

        assert_valid(&format!("tube copy={copy}"), solid);
        assert_volume(&format!("tube copy={copy}"), solid, expected_vol, 1e-6);
    }

    // Also verify flipped plane normal (+Y) with CW points in (X, Z) produces identical positive volume
    let pts_rev = [(r_in, 0.0), (r_in, h), (r_out, h), (r_out, 0.0)];
    let (face_flipped, _) = make_xz_polygon_face(&pts_rev, true);
    let rev = MakeRevol::full(&face_flipped, &z_axis(), false).unwrap();
    assert_valid("tube flipped normal", rev.shape());
    assert_volume("tube flipped normal", rev.shape(), expected_vol, 1e-6);
}

#[test]
fn test_revol_full_solid_cylinder_touching_axis() {
    let r = 4.0;
    let h = 7.0;
    let pts = [(0.0, 0.0), (r, 0.0), (r, h), (0.0, h)];
    let expected_vol = PI * r * r * h;

    for &copy in &[false, true] {
        let (face, edges) = make_xz_polygon_face(&pts, false);
        let rev = MakeRevol::full(&face, &z_axis(), copy).unwrap();
        let solid = rev.shape();
        assert_eq!(solid.shape_type(), ShapeEnum::Solid);
        assert_eq!(count_shapes(solid, ShapeEnum::Face), 3);

        // edges[3] lies on the Z axis -> must not generate a face (OCCT: deleted without Copy only)
        assert!(rev.generated(&edges[3]).is_empty());
        assert_eq!(rev.is_deleted(&edges[3]), !copy);
        // the outer side generates its face; the bottom and top discs of a full turn are reported with Copy only
        // (OCCT)
        let discs = if copy { 1 } else { 0 };
        assert_eq!(rev.generated(&edges[0]).len(), discs);
        assert_eq!(rev.generated(&edges[1]).len(), 1);
        assert_eq!(rev.generated(&edges[2]).len(), discs);

        assert_valid(&format!("solid cylinder copy={copy}"), solid);
        assert_volume(&format!("solid cylinder copy={copy}"), solid, expected_vol, 1e-6);
    }
}

#[test]
fn test_revol_full_cone_and_frustum() {
    let r = 4.0;
    let h = 9.0;
    // Right triangle touching axis: apex at (0, 0, h)
    let pts = [(0.0, 0.0), (r, 0.0), (0.0, h)];
    let expected_vol = (1.0 / 3.0) * PI * r * r * h;

    let (face, edges) = make_xz_polygon_face(&pts, false);
    let rev = MakeRevol::full(&face, &z_axis(), false).unwrap();
    let solid = rev.shape();
    assert_eq!(solid.shape_type(), ShapeEnum::Solid);
    assert_eq!(count_shapes(solid, ShapeEnum::Face), 2);

    // Hypotenuse (edges[1]) must produce a ConicalSurface
    let cone_faces = rev.generated(&edges[1]);
    assert_eq!(cone_faces.len(), 1);
    let cf = Face::from_shape_unchecked(cone_faces[0].clone());
    assert!(matches!(tool::surface(&cf).0.as_deref(), Some(Surface::Cone(_))));

    assert_valid("full cone apex-top", solid);
    assert_volume("full cone apex-top", solid, expected_vol, 1e-6);

    // Inverted cone: apex at bottom (0, 0, 0), base at top (0..r, h)
    let pts_inv = [(0.0, 0.0), (r, h), (0.0, h)];
    let (face_inv, _) = make_xz_polygon_face(&pts_inv, false);
    let rev_inv = MakeRevol::full(&face_inv, &z_axis(), false).unwrap();
    assert_valid("full cone apex-bottom", rev_inv.shape());
    assert_volume("full cone apex-bottom", rev_inv.shape(), expected_vol, 1e-6);

    // Frustum cone: r1 = 5, r2 = 2, h = 6
    let (r1, r2, hf) = (5.0, 2.0, 6.0);
    let pts_frust = [(0.0, 0.0), (r1, 0.0), (r2, hf), (0.0, hf)];
    let (face_frust, _) = make_xz_polygon_face(&pts_frust, false);
    let rev_frust = MakeRevol::full(&face_frust, &z_axis(), false).unwrap();
    let expected_frust = (PI * hf / 3.0) * (r1 * r1 + r1 * r2 + r2 * r2);
    assert_valid("full frustum", rev_frust.shape());
    assert_volume("full frustum", rev_frust.shape(), expected_frust, 1e-6);
}

#[test]
fn test_revol_full_torus_and_sphere() {
    let major = 6.0;
    let minor = 2.0;
    let (face, circ_edge) = make_xz_circle_face(major, 0.0, minor);
    let rev = MakeRevol::full(&face, &z_axis(), false).unwrap();
    let solid = rev.shape();
    assert_eq!(solid.shape_type(), ShapeEnum::Solid);
    assert_eq!(count_shapes(solid, ShapeEnum::Face), 1);

    let gen = rev.generated(&circ_edge);
    assert_eq!(gen.len(), 1);
    let tf = Face::from_shape_unchecked(gen[0].clone());
    assert!(matches!(tool::surface(&tf).0.as_deref(), Some(Surface::Torus(_))));

    let expected_vol = 2.0 * PI * PI * major * minor * minor;
    assert_valid("full torus", solid);
    assert_volume("full torus", solid, expected_vol, 1e-6);

    // Semicircle touching Z axis -> Sphere of radius R
    let r = 3.5;
    let pos = Ax3::new(Pnt::new(0.0, 0.0, 0.0), Dir::from_d(D::NY), Dir::from_d(D::X)).unwrap();
    let surf = Arc::new(Surface::Plane(Plane::from_pln(&Pln::new(pos))));
    let b = Builder;
    let sface = b.make_face(Some(surf), TOL);
    let v_bot = b.make_vertex(&Pnt::new(0.0, 0.0, -r), TOL);
    let v_top = b.make_vertex(&Pnt::new(0.0, 0.0, r), TOL);
    let ax2 = Ax2::new(Pnt::new(0.0, 0.0, 0.0), Dir::from_d(D::NY), Dir::from_d(D::X)).unwrap();
    let c3d = Arc::new(Curve::Circle(Circle::from_circ(&Circ::new(ax2, r).unwrap())));
    let e_arc = b.make_edge(Some(c3d), TOL);
    let vf = v_bot.oriented(Orientation::Forward);
    let vr = v_top.oriented(Orientation::Reversed);
    b.add(&e_arc, &vf).unwrap();
    b.add(&e_arc, &vr).unwrap();
    b.update_vertex_on_edge(&vf, -PI / 2.0, &e_arc, TOL).unwrap();
    b.update_vertex_on_edge(&vr, PI / 2.0, &e_arc, TOL).unwrap();
    b.range(&e_arc, -PI / 2.0, PI / 2.0, false).unwrap();
    let e_axis = make_line_edge(&v_top, &v_bot);
    let w = b.make_wire();
    b.add(&w, &e_arc).unwrap();
    b.add(&w, &e_axis).unwrap();
    w.set_closed(true);
    b.add(&sface, &w).unwrap();
    occt_prim::builder::update_face(&sface);

    let rev_sph = MakeRevol::full(&sface, &z_axis(), false).unwrap();
    let sph_gen = rev_sph.generated(&e_arc);
    assert_eq!(sph_gen.len(), 1);
    let sf = Face::from_shape_unchecked(sph_gen[0].clone());
    assert!(matches!(tool::surface(&sf).0.as_deref(), Some(Surface::Sphere(_))));
    let expected_sph_vol = (4.0 / 3.0) * PI * r * r * r;
    assert_valid("full sphere", rev_sph.shape());
    assert_volume("full sphere", rev_sph.shape(), expected_sph_vol, 1e-6);
}

#[test]
fn test_revol_partial_sectors_positive_and_negative() {
    // 1. Partial tube (180° and 90°, positive and negative)
    let (r_in, r_out, h) = (2.0, 5.0, 8.0);
    let tube_pts = [(r_in, 0.0), (r_out, 0.0), (r_out, h), (r_in, h)];
    let full_tube_vol = PI * (r_out * r_out - r_in * r_in) * h;

    for &angle in &[PI, PI / 2.0, -PI / 2.0, -PI] {
        let (face, _) = make_xz_polygon_face(&tube_pts, false);
        let rev = MakeRevol::new(&face, &z_axis(), angle, false).unwrap();
        let solid = rev.shape();
        assert_eq!(solid.shape_type(), ShapeEnum::Solid);
        assert!(rev.first_shape().is_some());
        assert!(rev.last_shape().is_some());
        assert_eq!(count_shapes(solid, ShapeEnum::Face), 6); // 4 swept + 2 caps

        let expected = full_tube_vol * (angle.abs() / (2.0 * PI));
        assert_valid(&format!("partial tube angle={angle:.3}"), solid);
        assert_volume(&format!("partial tube angle={angle:.3}"), solid, expected, 1e-6);
    }

    // 2. Partial solid cylinder touching axis (90° and -180°, copy=false and copy=true)
    let (r, hc) = (4.0, 6.0);
    let cyl_pts = [(0.0, 0.0), (r, 0.0), (r, hc), (0.0, hc)];
    let full_cyl_vol = PI * r * r * hc;

    for &(angle, copy) in &[(PI / 2.0, false), (PI / 2.0, true), (-PI, false), (-PI, true)] {
        let (face, _) = make_xz_polygon_face(&cyl_pts, false);
        let rev = MakeRevol::new(&face, &z_axis(), angle, copy).unwrap();
        let solid = rev.shape();
        assert_eq!(solid.shape_type(), ShapeEnum::Solid);
        assert!(rev.first_shape().is_some());
        assert!(rev.last_shape().is_some());
        assert_eq!(count_shapes(solid, ShapeEnum::Face), 5); // 3 swept + 2 caps

        let expected = full_cyl_vol * (angle.abs() / (2.0 * PI));
        assert_valid(&format!("partial solid cyl angle={angle:.3} copy={copy}"), solid);
        assert_volume(&format!("partial solid cyl angle={angle:.3} copy={copy}"), solid, expected, 1e-6);
    }

    // 3. Partial 180° cone (apex on axis + base on axis)
    let (rc, hcone) = (3.0, 6.0);
    let cone_pts = [(0.0, 0.0), (rc, 0.0), (0.0, hcone)];
    let (cone_face, _) = make_xz_polygon_face(&cone_pts, false);
    let rev_cone = MakeRevol::new(&cone_face, &z_axis(), PI, false).unwrap();
    assert_eq!(count_shapes(rev_cone.shape(), ShapeEnum::Face), 4); // cone + base + 2 caps
    assert_valid("partial 180 cone", rev_cone.shape());
    assert_volume("partial 180 cone", rev_cone.shape(), 0.5 * (1.0 / 3.0) * PI * rc * rc * hcone, 1e-6);

    // 4. Partial 90° torus
    let (maj, min) = (5.0, 1.5);
    let (torus_face, _) = make_xz_circle_face(maj, 0.0, min);
    let rev_torus = MakeRevol::new(&torus_face, &z_axis(), PI / 2.0, false).unwrap();
    assert_eq!(count_shapes(rev_torus.shape(), ShapeEnum::Face), 3); // torus + 2 circular caps
    assert_valid("partial 90 torus", rev_torus.shape());
    assert_volume("partial 90 torus", rev_torus.shape(), 0.25 * 2.0 * PI * PI * maj * min * min, 1e-6);
}

#[test]
fn test_revol_stepped_shaft_pulley_profile() {
    // Stepped shaft with cylindrical lands, radial shoulders, conical chamfer, and axis-touching caps:
    //   z = 0..3 : cylinder r = 2
    //   z = 3..5 : flange cylinder r = 5
    //   z = 5..6 : conical transition r = 5 -> 3
    //   z = 6..9 : upper shaft cylinder r = 3
    let pts = [
        (0.0, 0.0),
        (2.0, 0.0),
        (2.0, 3.0),
        (5.0, 3.0),
        (5.0, 5.0),
        (3.0, 6.0),
        (3.0, 9.0),
        (0.0, 9.0),
    ];
    let expected_full = PI * 2.0 * 2.0 * 3.0
        + PI * 5.0 * 5.0 * 2.0
        + (PI * 1.0 / 3.0) * (5.0 * 5.0 + 5.0 * 3.0 + 3.0 * 3.0)
        + PI * 3.0 * 3.0 * 3.0;

    // Full 360° stepped shaft
    let (face, edges) = make_xz_polygon_face(&pts, false);
    let rev_full = MakeRevol::full(&face, &z_axis(), false).unwrap();
    // 7 non-axis edges -> 7 swept faces (3 cylinders, 1 cone, 3 planes)
    assert_eq!(count_shapes(rev_full.shape(), ShapeEnum::Face), 7);
    assert!(rev_full.generated(&edges[7]).is_empty());
    // The 3 plane faces of a full turn are not reported by Generated (OCCT); the cylinders and the cone are.
    for (i, e) in edges[..7].iter().enumerate() {
        assert_eq!(rev_full.generated(e).len(), if i % 2 == 0 && i != 4 { 0 } else { 1 }, "edge {i}");
    }
    assert_valid("stepped shaft full", rev_full.shape());
    assert_volume("stepped shaft full", rev_full.shape(), expected_full, 1e-6);

    // Partial 270° cutaway of the same stepped shaft
    let (face2, _) = make_xz_polygon_face(&pts, false);
    let rev_part = MakeRevol::new(&face2, &z_axis(), 1.5 * PI, true).unwrap();
    assert_eq!(count_shapes(rev_part.shape(), ShapeEnum::Face), 9); // 7 swept + 2 caps
    assert_valid("stepped shaft 270deg", rev_part.shape());
    assert_volume("stepped shaft 270deg", rev_part.shape(), 0.75 * expected_full, 1e-6);
}

#[test]
fn test_revol_planar_face_with_hole() {
    // Outer rectangle [2, 6] x [0, 4] (CCW in XZ), inner hole [3, 5] x [1, 3] (CW in XZ)
    let pos = Ax3::new(Pnt::new(0.0, 0.0, 0.0), Dir::from_d(D::NY), Dir::from_d(D::X)).unwrap();
    let surf = Arc::new(Surface::Plane(Plane::from_pln(&Pln::new(pos))));
    let b = Builder;
    let face = b.make_face(Some(surf), TOL);

    let outer_pts = [(2.0, 0.0), (6.0, 0.0), (6.0, 4.0), (2.0, 4.0)];
    let hole_pts = [(3.0, 1.0), (3.0, 3.0), (5.0, 3.0), (5.0, 1.0)];
    let (w_outer, e_outer) = make_xz_polygon_wire(&outer_pts);
    let (w_hole, e_hole) = make_xz_polygon_wire(&hole_pts);
    b.add(&face, &w_outer).unwrap();
    b.add(&face, &w_hole).unwrap();
    set_plane_line_pcurves(&face, &pos, &e_outer);
    set_plane_line_pcurves(&face, &pos, &e_hole);

    let v_outer = PI * (6.0 * 6.0 - 2.0 * 2.0) * 4.0;
    let v_hole = PI * (5.0 * 5.0 - 3.0 * 3.0) * 2.0;
    let expected_full = v_outer - v_hole;

    // Full 360°: produces 2 disjoint closed shells (outer shell + internal cavity shell)
    let rev_full = MakeRevol::full(&face, &z_axis(), false).unwrap();
    assert_eq!(count_shapes(rev_full.shape(), ShapeEnum::Shell), 2);
    assert_eq!(count_shapes(rev_full.shape(), ShapeEnum::Face), 8);
    assert_valid("face with hole full 360", rev_full.shape());
    assert_volume("face with hole full 360", rev_full.shape(), expected_full, 1e-6);

    // Partial 180°: caps connect outer and inner walls into 1 connected closed shell
    let rev_half = MakeRevol::new(&face, &z_axis(), PI, true).unwrap();
    assert_eq!(count_shapes(rev_half.shape(), ShapeEnum::Shell), 1);
    assert_eq!(count_shapes(rev_half.shape(), ShapeEnum::Face), 10);
    assert_valid("face with hole partial 180", rev_half.shape());
    assert_volume("face with hole partial 180", rev_half.shape(), 0.5 * expected_full, 1e-6);
}

#[test]
fn test_revol_general_curves_ellipse_and_bspline() {
    // 1. Full ellipse in XZ plane offset from Z axis -> SurfaceOfRevolution
    let (cx, a, b_rad) = (6.0, 2.0, 1.0);
    let pos = Ax3::new(Pnt::new(0.0, 0.0, 0.0), Dir::from_d(D::NY), Dir::from_d(D::X)).unwrap();
    let surf = Arc::new(Surface::Plane(Plane::from_pln(&Pln::new(pos))));
    let builder = Builder;
    let face = builder.make_face(Some(surf), TOL);

    let el_ax2 = Ax2::new(Pnt::new(cx, 0.0, 0.0), Dir::from_d(D::NY), Dir::from_d(D::X)).unwrap();
    let elips = Elips::new(el_ax2, a, b_rad).unwrap();
    let c3d = Arc::new(Curve::Ellipse(Ellipse::from_elips(&elips)));
    let e = builder.make_edge(Some(c3d), TOL);
    let v = builder.make_vertex(&Pnt::new(cx + a, 0.0, 0.0), TOL);
    builder.add(&e, &v.oriented(Orientation::Forward)).unwrap();
    builder.add(&e, &v.oriented(Orientation::Reversed)).unwrap();
    builder.range(&e, 0.0, 2.0 * PI, false).unwrap();
    let w = builder.make_wire();
    builder.add(&w, &e).unwrap();
    w.set_closed(true);
    builder.add(&face, &w).unwrap();
    occt_prim::builder::update_face(&face);

    let rev_el = MakeRevol::full(&face, &z_axis(), false).unwrap();
    let gen = rev_el.generated(&e);
    assert_eq!(gen.len(), 1);
    let rf = Face::from_shape_unchecked(gen[0].clone());
    assert!(matches!(tool::surface(&rf).0.as_deref(), Some(Surface::Revolution(_))));
    // Pappus centroid theorem: V = 2π * cx * (π a b)
    let expected_vol = 2.0 * PI * PI * cx * a * b_rad;
    assert_valid("ellipse torus", rev_el.shape());
    assert_volume("ellipse torus", rev_el.shape(), expected_vol, 1e-5);

    // 2. BSpline profile touching axis -> SurfaceOfRevolution vase solid
    let poles = vec![
        Pnt::new(2.0, 0.0, 0.0),
        Pnt::new(3.5, 0.0, 2.0),
        Pnt::new(1.5, 0.0, 4.0),
        Pnt::new(2.5, 0.0, 6.0),
    ];
    let knots = vec![0.0, 1.0];
    let mults = vec![4, 4];
    let bsp = BSplineCurve::new(poles, knots, mults, 3, false).unwrap();
    let bsp_c = Arc::new(Curve::BSpline(bsp));

    let v0 = builder.make_vertex(&Pnt::new(0.0, 0.0, 0.0), TOL);
    let v1 = builder.make_vertex(&Pnt::new(2.0, 0.0, 0.0), TOL);
    let v2 = builder.make_vertex(&Pnt::new(2.5, 0.0, 6.0), TOL);
    let v3 = builder.make_vertex(&Pnt::new(0.0, 0.0, 6.0), TOL);

    let e_bot = make_line_edge(&v0, &v1);
    let e_bsp = builder.make_edge(Some(bsp_c), TOL);
    builder.add(&e_bsp, &v1.oriented(Orientation::Forward)).unwrap();
    builder.add(&e_bsp, &v2.oriented(Orientation::Reversed)).unwrap();
    builder.update_vertex_on_edge(&v1.oriented(Orientation::Forward), 0.0, &e_bsp, TOL).unwrap();
    builder.update_vertex_on_edge(&v2.oriented(Orientation::Reversed), 1.0, &e_bsp, TOL).unwrap();
    builder.range(&e_bsp, 0.0, 1.0, false).unwrap();
    let e_top = make_line_edge(&v2, &v3);
    let e_ax = make_line_edge(&v3, &v0);

    let vase_surf = Arc::new(Surface::Plane(Plane::from_pln(&Pln::new(pos))));
    let vase_face = builder.make_face(Some(vase_surf), TOL);
    let vw = builder.make_wire();
    builder.add(&vw, &e_bot).unwrap();
    builder.add(&vw, &e_bsp).unwrap();
    builder.add(&vw, &e_top).unwrap();
    builder.add(&vw, &e_ax).unwrap();
    vw.set_closed(true);
    builder.add(&vase_face, &vw).unwrap();
    occt_prim::builder::update_face(&vase_face);

    let rev_vase = MakeRevol::full(&vase_face, &z_axis(), false).unwrap();
    let bsp_gen = rev_vase.generated(&e_bsp);
    assert_eq!(bsp_gen.len(), 1);
    let vf = Face::from_shape_unchecked(bsp_gen[0].clone());
    assert!(matches!(tool::surface(&vf).0.as_deref(), Some(Surface::Revolution(_))));
    assert_valid("bspline vase", rev_vase.shape());
    let vase_vol = volume_properties(rev_vase.shape(), false, false).unwrap().mass();
    assert!(vase_vol > 50.0 && vase_vol < 150.0, "unexpected vase volume: {vase_vol}");
}

#[test]
fn test_revol_wire_and_edge() {
    let b = Builder;
    let v0 = b.make_vertex(&Pnt::new(3.0, 0.0, 0.0), TOL);
    let v1 = b.make_vertex(&Pnt::new(3.0, 0.0, 5.0), TOL);
    let v2 = b.make_vertex(&Pnt::new(5.0, 0.0, 5.0), TOL);
    let e_cyl = make_line_edge(&v0, &v1);
    let e_top = make_line_edge(&v1, &v2);

    // 1. Edge -> Face (cylinder lateral surface, full 360° and partial 90°)
    let rev_e_full = MakeRevol::full(&e_cyl, &z_axis(), false).unwrap();
    assert_eq!(rev_e_full.shape().shape_type(), ShapeEnum::Face);
    assert_valid("edge full cylinder", rev_e_full.shape());
    assert_area("edge full cylinder", rev_e_full.shape(), 2.0 * PI * 3.0 * 5.0, 1e-6);

    let rev_e_part = MakeRevol::new(&e_cyl, &z_axis(), PI / 2.0, false).unwrap();
    assert_eq!(rev_e_part.shape().shape_type(), ShapeEnum::Face);
    assert!(rev_e_part.first_shape().is_some());
    assert!(rev_e_part.last_shape().is_some());
    assert_valid("edge partial cylinder", rev_e_part.shape());
    assert_area("edge partial cylinder", rev_e_part.shape(), 0.25 * 2.0 * PI * 3.0 * 5.0, 1e-6);

    // 2. Open Wire -> Shell (cylinder + annular lip)
    let w = b.make_wire();
    b.add(&w, &e_cyl).unwrap();
    b.add(&w, &e_top).unwrap();

    let rev_w_full = MakeRevol::full(&w, &z_axis(), false).unwrap();
    assert_eq!(rev_w_full.shape().shape_type(), ShapeEnum::Shell);
    assert_eq!(count_shapes(rev_w_full.shape(), ShapeEnum::Face), 2);
    assert_valid("wire full shell", rev_w_full.shape());
    let expected_area = 2.0 * PI * 3.0 * 5.0 + PI * (5.0 * 5.0 - 3.0 * 3.0);
    assert_area("wire full shell", rev_w_full.shape(), expected_area, 1e-6);

    let rev_w_part = MakeRevol::new(&w, &z_axis(), PI, false).unwrap();
    assert_eq!(rev_w_part.shape().shape_type(), ShapeEnum::Shell);
    assert_valid("wire partial shell", rev_w_part.shape());
    assert_area("wire partial shell", rev_w_part.shape(), 0.5 * expected_area, 1e-6);
}

#[test]
fn test_revol_tilted_3d_axis() {
    let (r_in, r_out, h) = (2.0, 4.0, 6.0);
    let pts = [(r_in, 0.0), (r_out, 0.0), (r_out, h), (r_in, h)];
    let (mut face, _) = make_xz_polygon_face(&pts, false);

    // Apply an arbitrary 3D rotation + translation to both the face and the axis
    let mut tr = Trsf::default();
    let tilt_ax = Ax1::new(Pnt::new(1.0, -2.0, 3.0), Dir::new(1.0, 2.0, 3.0).unwrap());
    tr.set_rotation(&tilt_ax, 0.85);
    let mut tr_t = Trsf::default();
    tr_t.set_translation(&Vec3::new(4.0, -5.0, 2.5));
    let combined = tr_t.multiplied(&tr);

    let loc = occt_topo::Location::new(&combined);
    face.move_(&loc);
    let mut axis = z_axis();
    axis.transform(&combined);

    let rev = MakeRevol::new(&face, &axis, 1.2 * PI, true).unwrap();
    let expected_vol = 0.6 * PI * (r_out * r_out - r_in * r_in) * h;
    assert_valid("tilted 3D axis partial tube", rev.shape());
    assert_volume("tilted 3D axis partial tube", rev.shape(), expected_vol, 1e-6);
}

#[test]
fn test_revol_error_cases() {
    let (face, _) = make_xz_polygon_face(&[(1.0, 0.0), (2.0, 0.0), (2.0, 3.0), (1.0, 3.0)], false);
    assert!(matches!(MakeRevol::new(&face, &z_axis(), 0.0, false), Err(Error::Construction(_))));
    // BRepSweep_Revol reduces an angle past a full turn by whole turns: 3π is a half turn.
    assert!((MakeRevol::new(&face, &z_axis(), 3.0 * PI, false).unwrap().revol.angle() - PI).abs() < 1e-15);
    assert!(matches!(MakeRevol::full(&Shape::default(), &z_axis(), false), Err(Error::NoSuchObject(_))));
}

#[test]
fn test_revol_reversed_edges_and_trimmed_curves() {
    // Build a frustum profile in XZ using TrimmedCurve lines, some added Reversed to the wire,
    // and with L(0) past the apex (negative radius at t = 0) to test non-zero v_shift on ConicalSurface.
    let b = Builder;
    let pos = Ax3::new(Pnt::new(0.0, 0.0, 0.0), Dir::from_d(D::NY), Dir::from_d(D::X)).unwrap();
    let surf = Arc::new(Surface::Plane(Plane::from_pln(&Pln::new(pos))));
    let face = b.make_face(Some(surf), TOL);

    let v0 = b.make_vertex(&Pnt::new(0.0, 0.0, 0.0), TOL);
    let v1 = b.make_vertex(&Pnt::new(1.0, 0.0, 0.0), TOL);
    let v2 = b.make_vertex(&Pnt::new(4.0, 0.0, 3.0), TOL);
    let v3 = b.make_vertex(&Pnt::new(0.0, 0.0, 3.0), TOL);

    // Bottom edge built backwards (v1 -> v0), added Reversed to wire
    let e_bot_rev = make_line_edge(&v1, &v0);

    // Oblique line with origin L(0) = (-2, 0, -3) (negative radius!) trimmed to [3*sqrt(2), 6*sqrt(2)]
    let dir = Dir::new(1.0, 0.0, 1.0).unwrap();
    let lin = Lin::from_pnt_dir(Pnt::new(-2.0, 0.0, -3.0), dir);
    let base_line = Arc::new(Curve::Line(Line::from_lin(&lin)));
    let t1 = 3.0 * 2.0_f64.sqrt(); // (-2 + 3, 0, -3 + 3) = (1, 0, 0)
    let t2 = 6.0 * 2.0_f64.sqrt(); // (-2 + 6, 0, -3 + 6) = (4, 0, 3)
    let trimmed = Arc::new(Curve::Trimmed(occt_geom::TrimmedCurve::new(base_line, t1, t2, true, true).unwrap()));
    let e_cone = b.make_edge(Some(trimmed), TOL);
    b.add(&e_cone, &v1.oriented(Orientation::Forward)).unwrap();
    b.add(&e_cone, &v2.oriented(Orientation::Reversed)).unwrap();
    b.update_vertex_on_edge(&v1.oriented(Orientation::Forward), t1, &e_cone, TOL).unwrap();
    b.update_vertex_on_edge(&v2.oriented(Orientation::Reversed), t2, &e_cone, TOL).unwrap();
    b.range(&e_cone, t1, t2, false).unwrap();

    // Top edge built backwards (v3 -> v2), added Reversed
    let e_top_rev = make_line_edge(&v3, &v2);
    let e_ax = make_line_edge(&v3, &v0);

    let w = b.make_wire();
    b.add(&w, &e_bot_rev.oriented(Orientation::Reversed)).unwrap();
    b.add(&w, &e_cone).unwrap();
    b.add(&w, &e_top_rev.oriented(Orientation::Reversed)).unwrap();
    b.add(&w, &e_ax).unwrap();
    w.set_closed(true);
    b.add(&face, &w).unwrap();
    // Deliberately do NOT pre-attach pcurves on the Plane face to exercise CurveOnPlane fallback!
    occt_prim::builder::update_face(&face);

    let expected_full = (PI * 3.0 / 3.0) * (1.0 * 1.0 + 1.0 * 4.0 + 4.0 * 4.0);

    let rev_full = MakeRevol::full(&face, &z_axis(), false).unwrap();
    let cone_gen = rev_full.generated(&e_cone);
    assert_eq!(cone_gen.len(), 1);
    let cf = Face::from_shape_unchecked(cone_gen[0].clone());
    assert!(matches!(tool::surface(&cf).0.as_deref(), Some(Surface::Cone(_))));
    assert_valid("trimmed+reversed frustum full", rev_full.shape());
    assert_volume("trimmed+reversed frustum full", rev_full.shape(), expected_full, 1e-6);

    let rev_part = MakeRevol::new(&face, &z_axis(), PI / 2.0, true).unwrap();
    assert_valid("trimmed+reversed frustum 90deg copy=true", rev_part.shape());
    assert_volume("trimmed+reversed frustum 90deg copy=true", rev_part.shape(), 0.25 * expected_full, 1e-6);
}

#[test]
fn test_revol_torus_and_sphere_opposite_circle_orientation() {
    // Circle with normal +Y (det < 0 relative to (X, Z)) and rotated X_c axis (45°)
    let b = Builder;
    let pos = Ax3::new(Pnt::new(0.0, 0.0, 0.0), Dir::from_d(D::Y), Dir::from_d(D::NX)).unwrap();
    let surf = Arc::new(Surface::Plane(Plane::from_pln(&Pln::new(pos))));
    let face = b.make_face(Some(surf), TOL);

    let (maj, min) = (5.0, 1.5);
    let x_rot = Dir::new(1.0, 0.0, 1.0).unwrap();
    let circ_ax2 = Ax2::new(Pnt::new(maj, 0.0, 0.0), Dir::from_d(D::Y), x_rot).unwrap();
    let c3d = Arc::new(Curve::Circle(Circle::from_circ(&Circ::new(circ_ax2, min).unwrap())));
    let p_start = Pnt::new(maj + min / 2.0_f64.sqrt(), 0.0, min / 2.0_f64.sqrt());
    let v = b.make_vertex(&p_start, TOL);
    let e = b.make_edge(Some(c3d), TOL);
    b.add(&e, &v.oriented(Orientation::Forward)).unwrap();
    b.add(&e, &v.oriented(Orientation::Reversed)).unwrap();
    b.range(&e, 0.0, 2.0 * PI, false).unwrap();

    let w = b.make_wire();
    b.add(&w, &e).unwrap();
    w.set_closed(true);
    b.add(&face, &w).unwrap();
    occt_prim::builder::update_face(&face);

    let rev = MakeRevol::full(&face, &z_axis(), false).unwrap();
    let expected = 2.0 * PI * PI * maj * min * min;
    assert_valid("torus det<0 rotated x_c", rev.shape());
    assert_volume("torus det<0 rotated x_c", rev.shape(), expected, 1e-6);

    // Partial -120° revolution of same circle
    let rev_part = MakeRevol::new(&face, &z_axis(), -2.0 * PI / 3.0, true).unwrap();
    assert_valid("torus det<0 -120deg", rev_part.shape());
    assert_volume("torus det<0 -120deg", rev_part.shape(), expected / 3.0, 1e-6);
}

#[test]
fn test_revol_filleted_profile_tangent_arc_and_skew_line_and_vertex() {
    // 1. Tangent cylinder + convex semicircular bead (G1/C1 continuity at arc-line joints)
    let b = Builder;
    let pos = Ax3::new(Pnt::new(0.0, 0.0, 0.0), Dir::from_d(D::NY), Dir::from_d(D::X)).unwrap();
    let surf = Arc::new(Surface::Plane(Plane::from_pln(&Pln::new(pos))));
    let face = b.make_face(Some(surf), TOL);

    let r0 = 3.0;
    let rb = 1.0;
    let v0 = b.make_vertex(&Pnt::new(0.0, 0.0, 0.0), TOL);
    let v1 = b.make_vertex(&Pnt::new(r0, 0.0, 0.0), TOL);
    let v2 = b.make_vertex(&Pnt::new(r0, 0.0, 2.0), TOL);
    let v3 = b.make_vertex(&Pnt::new(r0, 0.0, 4.0), TOL);
    let v4 = b.make_vertex(&Pnt::new(r0, 0.0, 6.0), TOL);
    let v5 = b.make_vertex(&Pnt::new(0.0, 0.0, 6.0), TOL);

    let e0 = make_line_edge(&v0, &v1);
    let e1 = make_line_edge(&v1, &v2);
    // Semicircular bead centered at (r0, 0, 3.0) bulging outward to x = r0 + rb, from -PI/2 to +PI/2
    let bead_ax2 = Ax2::new(Pnt::new(r0, 0.0, 3.0), Dir::from_d(D::NY), Dir::from_d(D::X)).unwrap();
    let bead_c = Arc::new(Curve::Circle(Circle::from_circ(&Circ::new(bead_ax2, rb).unwrap())));
    let e_bead = b.make_edge(Some(bead_c), TOL);
    b.add(&e_bead, &v2.oriented(Orientation::Forward)).unwrap();
    b.add(&e_bead, &v3.oriented(Orientation::Reversed)).unwrap();
    b.update_vertex_on_edge(&v2.oriented(Orientation::Forward), -PI / 2.0, &e_bead, TOL).unwrap();
    b.update_vertex_on_edge(&v3.oriented(Orientation::Reversed), PI / 2.0, &e_bead, TOL).unwrap();
    b.range(&e_bead, -PI / 2.0, PI / 2.0, false).unwrap();

    let e3 = make_line_edge(&v3, &v4);
    let e4 = make_line_edge(&v4, &v5);
    let e5 = make_line_edge(&v5, &v0);

    let w = b.make_wire();
    for e in &[&e0, &e1, &e_bead, &e3, &e4, &e5] {
        b.add(&w, e).unwrap();
    }
    w.set_closed(true);
    b.add(&face, &w).unwrap();
    occt_prim::builder::update_face(&face);

    let rev = MakeRevol::full(&face, &z_axis(), false).unwrap();
    // Volume = cylinder(r0, 6) + Pappus volume of half-disc(radius rb, centroid at r0 + 4*rb/(3*PI))
    let expected_vol = PI * r0 * r0 * 6.0 + 2.0 * PI * (r0 + 4.0 * rb / (3.0 * PI)) * (0.5 * PI * rb * rb);
    assert_valid("beaded shaft full", rev.shape());
    assert_volume("beaded shaft full", rev.shape(), expected_vol, 1e-6);

    // 2. Skew oblique line -> SurfaceOfRevolution (hyperboloid of one sheet)
    let vs0 = b.make_vertex(&Pnt::new(3.0, -2.0, 0.0), TOL);
    let vs1 = b.make_vertex(&Pnt::new(3.0, 2.0, 4.0), TOL);
    let e_skew = make_line_edge(&vs0, &vs1);
    let rev_hyp = MakeRevol::full(&e_skew, &z_axis(), false).unwrap();
    assert_eq!(rev_hyp.shape().shape_type(), ShapeEnum::Face);
    let hf = Face::from_shape_unchecked(rev_hyp.shape().clone());
    assert!(matches!(tool::surface(&hf).0.as_deref(), Some(Surface::Revolution(_))));
    assert_valid("skew line hyperboloid", rev_hyp.shape());

    // 3. Single vertex -> closed circle edge (full) and circular arc edge (partial)
    let vtx = b.make_vertex(&Pnt::new(4.0, 0.0, 2.0), TOL);
    let rev_v_full = MakeRevol::full(&vtx, &z_axis(), false).unwrap();
    assert_eq!(rev_v_full.shape().shape_type(), ShapeEnum::Edge);
    assert_valid("vertex full circle", rev_v_full.shape());
    let len_full = occt_gprop::linear_properties(rev_v_full.shape(), false).unwrap().mass();
    assert!((len_full - 2.0 * PI * 4.0).abs() < 1e-9);

    let rev_v_part = MakeRevol::new(&vtx, &z_axis(), PI / 2.0, false).unwrap();
    assert_eq!(rev_v_part.shape().shape_type(), ShapeEnum::Edge);
    assert_valid("vertex 90deg arc", rev_v_part.shape());
    let len_part = occt_gprop::linear_properties(rev_v_part.shape(), false).unwrap().mass();
    assert!((len_part - 0.5 * PI * 4.0).abs() < 1e-9);
}

#[test]
fn test_revol_face_with_two_holes() {
    let pos = Ax3::new(Pnt::new(0.0, 0.0, 0.0), Dir::from_d(D::NY), Dir::from_d(D::X)).unwrap();
    let surf = Arc::new(Surface::Plane(Plane::from_pln(&Pln::new(pos))));
    let b = Builder;
    let face = b.make_face(Some(surf), TOL);

    let (w_out, e_out) = make_xz_polygon_wire(&[(1.0, 0.0), (8.0, 0.0), (8.0, 6.0), (1.0, 6.0)]);
    let (w_h1, e_h1) = make_xz_polygon_wire(&[(2.0, 1.0), (2.0, 3.0), (4.0, 3.0), (4.0, 1.0)]);
    let (w_h2, e_h2) = make_xz_polygon_wire(&[(5.0, 2.0), (5.0, 5.0), (7.0, 5.0), (7.0, 2.0)]);
    b.add(&face, &w_out).unwrap();
    b.add(&face, &w_h1).unwrap();
    b.add(&face, &w_h2).unwrap();
    set_plane_line_pcurves(&face, &pos, &e_out);
    set_plane_line_pcurves(&face, &pos, &e_h1);
    set_plane_line_pcurves(&face, &pos, &e_h2);

    let v_out = PI * (64.0 - 1.0) * 6.0;
    let v_h1 = PI * (16.0 - 4.0) * 2.0;
    let v_h2 = PI * (49.0 - 25.0) * 3.0;
    let expected = v_out - v_h1 - v_h2;

    let rev = MakeRevol::full(&face, &z_axis(), false).unwrap();
    assert_eq!(count_shapes(rev.shape(), ShapeEnum::Shell), 3);
    assert_valid("face with two holes full", rev.shape());
    assert_volume("face with two holes full", rev.shape(), expected, 1e-6);
}

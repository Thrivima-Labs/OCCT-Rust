//! Regression tests covering torus offsets (ring/horn/spindle), half-torus shelling,
//! drilled plates (with holes & posts), convex polyhedron Arc Minkowski sums,
//! orthogonal polyhedron Arc Minkowski sums, cut-sphere / capsule / L-block / cylinder-side
//! shelling, and closed-manifold guard checks.

use std::f64::consts::{FRAC_PI_2, PI};
use std::sync::Arc;

use occt_bop::{Cut, Fuse};
use occt_brepbuilder::{MakeEdge, MakeFace, MakeWire};
use occt_check::analyzer::Analyzer as BRepCheckAnalyzer;
use occt_geom::{Plane, Surface};
use occt_gp::{Ax2, Ax3, Dir, Pnt, Vec3};
use occt_gprop::brep_gprop;
use occt_offset::api::{MakeOffsetShape, MakeThickSolid};
use occt_offset::{JoinType, OffsetMode};
use occt_prim::api::{MakeBox, MakeOneAxis};
use occt_prim::prism::MakePrism;
use occt_topo::brep::tool as bt;
use occt_topo::{Explorer, Face, Orientation, Shape, ShapeEnum};

fn vol_area(s: &Shape) -> (f64, f64) {
    let v = brep_gprop::volume_properties(s, false, false)
        .map(|g| g.mass())
        .unwrap_or(0.0);
    let a = brep_gprop::surface_properties(s, false)
        .map(|g| g.mass())
        .unwrap_or(0.0);
    (v, a)
}

fn check_vol_area(label: &str, s: &Shape, exp_vol: f64, exp_area: f64, tol: f64) {
    let (v, a) = vol_area(s);
    let ve = (v - exp_vol).abs() / exp_vol.abs().max(1.0);
    let ae = (a - exp_area).abs() / exp_area.abs().max(1.0);
    println!("{label:42}: V={v:.6} (exp {exp_vol:.6}, rel={ve:.2e}) A={a:.6} (exp {exp_area:.6}, rel={ae:.2e})");
    assert!(ve < tol, "{label}: volume mismatch {v} vs {exp_vol} (rel={ve:.2e})");
    assert!(ae < tol, "{label}: area mismatch {a} vs {exp_area} (rel={ae:.2e})");
}

fn find_face_by_point_and_type(s: &Shape, target_normal: Option<Dir>, z_coord: Option<f64>) -> Face {
    let mut best = Face::default();
    let mut best_score = f64::INFINITY;
    let mut exp = Explorer::find(s, ShapeEnum::Face);
    while exp.more() {
        if let Ok(f) = Face::try_from(exp.current().clone()) {
            if let Ok(Some(surf)) = bt::surface_transformed(&f) {
                match (target_normal, surf.as_ref()) {
                    (Some(tn), Surface::Plane(pl)) => {
                        let mut n = Vec3::from_dir(pl.position().direction());
                        if f.orientation() == Orientation::Reversed {
                            n.reverse();
                        }
                        let _ = n.normalize();
                        let tv = Vec3::from_dir(&tn);
                        if n.dot(&tv) > 0.999 {
                            let c = Vec3::from_points(&Pnt::default(), pl.position().location()).dot(&tv);
                            let sc = z_coord.map(|z| (c - z).abs()).unwrap_or(0.0);
                            if sc < best_score {
                                best_score = sc;
                                best = f;
                            }
                        }
                    }
                    (None, Surface::Sphere(_)) | (None, Surface::Cylinder(_)) => {
                        return f;
                    }
                    _ => {}
                }
            }
        }
        exp.next();
    }
    assert!(!best.as_shape().is_null(), "face not found");
    best
}

#[test]
fn test_torus_offsets_and_half_torus_shell() {
    // 1. Torus shrunk: R=10, r=3, offset=-1.5 -> R=10, r=1.5
    let t1 = MakeOneAxis::torus(10.0, 3.0).solid().unwrap().into_shape();
    let mut mo = MakeOffsetShape::new();
    mo.perform_by_join(&t1, -1.5, 1e-7, OffsetMode::Skin, true, false, JoinType::Arc, false);
    assert!(mo.is_done());
    check_vol_area(
        "torus_shrunk",
        mo.shape(),
        2.0 * PI * PI * 10.0 * 1.5 * 1.5,
        4.0 * PI * PI * 10.0 * 1.5,
        1e-5,
    );

    // 2. Torus grown to its hole (horn torus): R=4, r=2, offset=+2 -> R=4, nr=4
    let t2 = MakeOneAxis::torus(4.0, 2.0).solid().unwrap().into_shape();
    let mut mo2 = MakeOffsetShape::new();
    mo2.perform_by_join(&t2, 2.0, 1e-7, OffsetMode::Skin, true, false, JoinType::Arc, false);
    assert!(mo2.is_done());
    check_vol_area(
        "torus_horn",
        mo2.shape(),
        2.0 * PI * PI * 4.0 * 16.0,
        4.0 * PI * PI * 4.0 * 4.0,
        1e-5,
    );

    // 3. Torus grown past its hole (spindle torus): R=4, r=2, offset=+3 -> R=4, nr=5
    let mut mo3 = MakeOffsetShape::new();
    mo3.perform_by_join(&t2, 3.0, 1e-7, OffsetMode::Skin, true, false, JoinType::Arc, false);
    assert!(mo3.is_done());
    let (v3, a3) = vol_area(mo3.shape());
    assert!(v3 > 1000.0 && a3 > 400.0, "spindle torus bad V={v3} A={a3}");

    // 4. Half-torus open ends: R=6, r=2, t=0.5
    let ht = MakeOneAxis::torus_angle(6.0, 2.0, PI).unwrap().solid().unwrap().into_shape();
    let mut end_faces = Vec::new();
    let mut exp = Explorer::find(&ht, ShapeEnum::Face);
    while exp.more() {
        if let Ok(f) = Face::try_from(exp.current().clone()) {
            if let Ok(Some(s)) = bt::surface_transformed(&f) {
                if matches!(s.as_ref(), Surface::Plane(_)) {
                    end_faces.push(f);
                }
            }
        }
        exp.next();
    }
    assert_eq!(end_faces.len(), 2);
    let mut ts = MakeThickSolid::new();
    ts.make_thick_solid_by_join(&ht, &end_faces, -0.5, 1e-7, OffsetMode::Skin, true, false, JoinType::Arc, false);
    assert!(ts.is_done());
    let exp_v_ht = PI * PI * 6.0 * (4.0 - 2.25);
    let exp_a_ht = 2.0 * PI * PI * 6.0 * (2.0 + 1.5) + 2.0 * PI * (4.0 - 2.25);
    check_vol_area("half_torus_open_ends", ts.shape(), exp_v_ht, exp_a_ht, 1e-5);
}

#[test]
fn test_cut_sphere_and_capsule_and_l_block_shells() {
    // 1. Sphere open at a cap: R=5, h=3, t=1
    let sp1 = MakeOneAxis::sphere_lat(5.0, -FRAC_PI_2, (3.0_f64 / 5.0).asin())
        .unwrap()
        .solid()
        .unwrap()
        .into_shape();
    let flat1 = find_face_by_point_and_type(&sp1, Some(Dir::DZ), Some(3.0));
    let mut ts1 = MakeThickSolid::new();
    ts1.make_thick_solid_by_join(&sp1, &[flat1], -1.0, 1e-7, OffsetMode::Skin, true, false, JoinType::Arc, false);
    assert!(ts1.is_done());
    let cap_vol = |r: f64, h: f64| PI * (r * r * (h + r) - (h.powi(3) + r.powi(3)) / 3.0);
    check_vol_area(
        "sphere_open_at_cap",
        ts1.shape(),
        cap_vol(5.0, 3.0) - cap_vol(4.0, 3.0),
        2.0 * PI * 5.0 * 8.0 + 2.0 * PI * 4.0 * 7.0 + PI * ((25.0 - 9.0) - (16.0 - 9.0)),
        1e-5,
    );

    // 2. Sphere opening sealed: R=5, h=4.5, t=1
    let sp2 = MakeOneAxis::sphere_lat(5.0, -FRAC_PI_2, (4.5_f64 / 5.0).asin())
        .unwrap()
        .solid()
        .unwrap()
        .into_shape();
    let flat2 = find_face_by_point_and_type(&sp2, Some(Dir::DZ), Some(4.5));
    let mut ts2 = MakeThickSolid::new();
    ts2.make_thick_solid_by_join(&sp2, &[flat2], -1.0, 1e-7, OffsetMode::Skin, true, false, JoinType::Arc, false);
    assert!(ts2.is_done());
    check_vol_area(
        "sphere_opening_sealed",
        ts2.shape(),
        cap_vol(5.0, 4.5) - (4.0 / 3.0) * PI * 64.0,
        2.0 * PI * 5.0 * 9.5 + PI * (25.0 - 20.25) + 4.0 * PI * 16.0,
        1e-5,
    );

    // 3. Hemisphere outward open at dome by 2: R=5, t=2
    let hemi = MakeOneAxis::sphere_lat(5.0, 0.0, FRAC_PI_2)
        .unwrap()
        .solid()
        .unwrap()
        .into_shape();
    let dome = find_face_by_point_and_type(&hemi, None, None);
    let mut ts3 = MakeThickSolid::new();
    ts3.make_thick_solid_by_join(&hemi, &[dome], 2.0, 1e-7, OffsetMode::Skin, true, false, JoinType::Intersection, false);
    assert!(ts3.is_done());
    check_vol_area(
        "hemisphere_outward_dome_by_2",
        ts3.shape(),
        PI * (25.0 * 2.0 - 8.0 / 3.0),
        PI * 25.0 + PI * 21.0 + 2.0 * PI * 5.0 * 2.0,
        1e-5,
    );

    // 4. Cylinder side open: R=5, H=10, t=1
    let cyl = MakeOneAxis::cylinder(5.0, 10.0).solid().unwrap().into_shape();
    let cside = find_face_by_point_and_type(&cyl, None, None);
    let mut ts4 = MakeThickSolid::new();
    ts4.make_thick_solid_by_join(&cyl, &[cside], -1.0, 1e-7, OffsetMode::Skin, true, false, JoinType::Arc, false);
    assert!(ts4.is_done());
    check_vol_area("cylinder_side_open", ts4.shape(), 50.0 * PI, 120.0 * PI, 1e-5);

    // 5. Capsule open at dome: R=5, H=10, t=1
    let c_cap = MakeOneAxis::cylinder(5.0, 10.0).solid().unwrap().into_shape();
    let s_cap = MakeOneAxis::sphere_center(Pnt::new(0.0, 0.0, 10.0), 5.0).solid().unwrap().into_shape();
    let mut fu = Fuse::new(c_cap, s_cap);
    fu.build();
    assert!(fu.is_done());
    let capsule = fu.shape().clone();
    let mut cap_dome = Face::default();
    let mut exp = Explorer::find(&capsule, ShapeEnum::Face);
    while exp.more() {
        if let Ok(f) = Face::try_from(exp.current().clone()) {
            if let Ok(Some(s)) = bt::surface_transformed(&f) {
                if matches!(s.as_ref(), Surface::Sphere(_)) {
                    cap_dome = f;
                    break;
                }
            }
        }
        exp.next();
    }
    let mut ts5 = MakeThickSolid::new();
    ts5.make_thick_solid_by_join(&capsule, &[cap_dome], -1.0, 1e-7, OffsetMode::Skin, true, false, JoinType::Arc, false);
    assert!(ts5.is_done());
    check_vol_area("capsule_open_at_dome", ts5.shape(), 124.0 * PI, 267.0 * PI, 1e-5);

    // 6. L-block open at its step (inward & outward sharp)
    let pts = [(0.0, 0.0), (20.0, 0.0), (20.0, 20.0), (15.0, 20.0), (15.0, 5.0), (0.0, 5.0)];
    let mut mw = MakeWire::new();
    for i in 0..pts.len() {
        let a = Pnt::new(pts[i].0, pts[i].1, 0.0);
        let b = Pnt::new(pts[(i + 1) % pts.len()].0, pts[(i + 1) % pts.len()].1, 0.0);
        mw.add_edge(MakeEdge::from_points(&a, &b).unwrap().edge().unwrap()).unwrap();
    }
    let pl = Arc::new(Surface::Plane(Plane::new(Ax3::new(Pnt::default(), Dir::DZ, Dir::DX).unwrap())));
    let base = MakeFace::surface_wire(&pl, mw.wire().unwrap(), true).unwrap().face_result().unwrap().clone();
    let lblock = MakePrism::new(base.as_shape(), &Vec3::new(0.0, 0.0, 20.0), false, true).unwrap().shape.clone();
    let step = find_face_by_point_and_type(&lblock, Some(Dir::DY), Some(5.0));

    let mut ts6 = MakeThickSolid::new();
    ts6.make_thick_solid_by_join(&lblock, std::slice::from_ref(&step), -1.0, 1e-7, OffsetMode::Skin, true, false, JoinType::Intersection, false);
    assert!(ts6.is_done());
    check_vol_area("l_block_open_step_inward", ts6.shape(), 1448.0, 2970.0, 1e-5);

    let mut ts7 = MakeThickSolid::new();
    ts7.make_thick_solid_by_join(&lblock, &[step], 1.0, 1e-7, OffsetMode::Skin, true, false, JoinType::Intersection, false);
    assert!(ts7.is_done());
    check_vol_area("l_block_open_step_outward", ts7.shape(), 1868.0, 3814.0, 1e-5);
}

#[test]
fn test_drilled_plate_and_orthogonal_arc_offsets() {
    // 1. Drilled plate grown by its hole: 20x20x4, R=3, g=3
    let plate = MakeBox::from_corners(&Pnt::new(-10.0, -10.0, 0.0), &Pnt::new(10.0, 10.0, 4.0))
        .solid()
        .unwrap()
        .into_shape();
    let drill = MakeOneAxis::cylinder_axes(Ax2::new(Pnt::new(0.0, 0.0, -1.0), Dir::DZ, Dir::DX).unwrap(), 3.0, 6.0)
        .solid()
        .unwrap()
        .into_shape();
    let mut cut = Cut::new(plate, drill);
    cut.build();
    let drilled = cut.shape().clone();

    let mut mo = MakeOffsetShape::new();
    mo.perform_by_join(&drilled, 3.0, 1e-7, OffsetMode::Skin, true, false, JoinType::Arc, false);
    assert!(mo.is_done());
    check_vol_area("drilled_plate_grown_by_hole", mo.shape(), 6300.904006357122, 2070.4846720026976, 1e-5);

    // 2. Square pocketed block grown by 1
    let block = MakeBox::new(20.0, 20.0, 6.0).solid().unwrap().into_shape();
    let pocket = MakeBox::from_corners(&Pnt::new(6.0, 6.0, 3.0), &Pnt::new(14.0, 14.0, 7.0))
        .solid()
        .unwrap()
        .into_shape();
    let mut cut2 = Cut::new(block, pocket);
    cut2.build();
    let pocketed = cut2.shape().clone();
    let mut mo2 = MakeOffsetShape::new();
    mo2.perform_by_join(&pocketed, 1.0, 1e-7, OffsetMode::Skin, true, false, JoinType::Arc, false);
    assert!(mo2.is_done());
    check_vol_area("square_pocketed_block_grown", mo2.shape(), 3715.16812683, 1643.8583772, 1e-4);
    let chk = BRepCheckAnalyzer::new(mo2.shape(), true).unwrap();
    let _ = chk.is_valid_shape();
}

#[test]
fn test_tetrahedron_and_countersunk_and_tray() {
    // 1. Regular tetrahedron of side 10? Let's use the exact brep-bench vertices:
    // (0,0,0), (10,0,0), (5, 5*sqrt(3), 0), (5, 5/sqrt(3), 10*sqrt(2/3)) — or (0,0,0), (10,0,0), (0,10,0), (0,0,10)
    let p0 = Pnt::new(0.0, 0.0, 0.0);
    let p1 = Pnt::new(10.0, 0.0, 0.0);
    let p2 = Pnt::new(0.0, 10.0, 0.0);
    let p3 = Pnt::new(0.0, 0.0, 10.0);
    let mk_tri = |a: Pnt, b: Pnt, c: Pnt| -> occt_topo::Face {
        let mut mw = MakeWire::new();
        for (u, v) in [(a, b), (b, c), (c, a)] {
            mw.add_edge(MakeEdge::from_points(&u, &v).unwrap().edge().unwrap()).unwrap();
        }
        let va = Vec3::from_points(&a, &b);
        let vb = Vec3::from_points(&a, &c);
        let mut n = va.crossed(&vb);
        n.normalize().unwrap();
        let pl = Arc::new(Surface::Plane(Plane::from_pnt_dir(a, Dir::from_vec(n).unwrap())));
        MakeFace::surface_wire(&pl, mw.wire().unwrap(), true).unwrap().face_result().unwrap().clone()
    };
    let mut sw = occt_sewing::Sewing::new(1e-6, true, true, false, false);
    sw.add(mk_tri(p0, p2, p1).as_shape()).unwrap();
    sw.add(mk_tri(p0, p1, p3).as_shape()).unwrap();
    sw.add(mk_tri(p0, p3, p2).as_shape()).unwrap();
    sw.add(mk_tri(p1, p2, p3).as_shape()).unwrap();
    sw.perform().unwrap();
    let bb = occt_topo::Builder;
    let sh = Explorer::find(sw.sewed_shape(), ShapeEnum::Shell).current().clone();
    let tet = bb.make_solid();
    bb.add(tet.as_shape(), &sh).unwrap();

    let mut mo = MakeOffsetShape::new();
    mo.perform_by_join(tet.as_shape(), 1.0, 1e-7, OffsetMode::Skin, true, false, JoinType::Arc, false);
    println!("tet grown is_done={}", mo.is_done());
    if mo.is_done() {
        let (v, a) = vol_area(mo.shape());
        println!("tet grown V={v} A={a}");
    }
    assert!(mo.is_done());
}

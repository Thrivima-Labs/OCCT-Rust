//! Tests for Mission 1 (zero global offset + per-face offsets via `MakeOffset`)
//! and parameterized probe stress tests for disphenoid, off-center drilled plate,
//! and cut sphere shelling.

use std::f64::consts::{FRAC_PI_2, PI};
use std::sync::Arc;

use occt_bop::{Common, Cut};
use occt_brepbuilder::{MakeEdge, MakeFace, MakeSolid, MakeWire};
use occt_check::analyzer::Analyzer as BRepCheckAnalyzer;
use occt_classify::brep_class::FaceClassifier;
use occt_geom::{Circle, Curve, Plane, Surface};
use occt_gp::{Ax2, Ax3, Dir, Pnt, Vec3};
use occt_gprop::brep_gprop;
use occt_offset::{JoinType, MakeOffset, MakeOffsetShape, MakeThickSolid, OffsetMode};
use occt_prim::api::{MakeBox, MakeOneAxis};
use occt_prim::prism::MakePrism;
use occt_sewing::Sewing;
use occt_shapeanalysis::shape_analysis::ShapeAnalysisSurface;
use occt_topo::brep::tool as bt;
use occt_topo::{Explorer, Face, Shape, ShapeEnum, Shell, State};

fn vol_area(s: &Shape) -> (f64, f64) {
    let v = brep_gprop::volume_properties(s, false, false)
        .map(|g| g.mass())
        .unwrap_or(0.0);
    let a = brep_gprop::surface_properties(s, false)
        .map(|g| g.mass())
        .unwrap_or(0.0);
    (v, a)
}

fn check_vol(label: &str, s: &Shape, exp_vol: f64, rel_tol: f64) {
    let (v, a) = vol_area(s);
    let rel = (v - exp_vol).abs() / exp_vol.abs().max(1.0);
    let valid = BRepCheckAnalyzer::new(s, true)
        .and_then(|c| c.is_valid_shape())
        .unwrap_or(false);
    println!("{label:40}: V={v:.6} (exp {exp_vol:.6}, rel={rel:.2e}) A={a:.4} valid={valid}");
    assert!(valid, "{label}: invalid shape");
    assert!(rel < rel_tol, "{label}: vol mismatch {v} vs {exp_vol}");
}

fn face_through(solid: &Shape, pt: Pnt) -> Face {
    let mut found = Vec::new();
    let mut exp = Explorer::find(solid, ShapeEnum::Face);
    while exp.more() {
        if let Ok(f) = Face::try_from(exp.current().clone()) {
            if let Ok(Some(surf)) = bt::surface_transformed(&f) {
                let mut sas = ShapeAnalysisSurface::new(surf);
                let uv = sas.value_of_uv(pt, 1e-6);
                if sas.value(uv.x(), uv.y()).distance(&pt) < 1e-4 {
                    let mut fc = FaceClassifier::new();
                    if fc.perform(&f, &uv, 1e-4, false, 0.1).is_ok()
                        && matches!(fc.state(), State::In | State::On)
                        && !found.iter().any(|g: &Face| g.as_shape().is_same(f.as_shape()))
                    {
                        found.push(f);
                    }
                }
            }
        }
        exp.next();
    }
    assert_eq!(
        found.len(),
        1,
        "expected 1 face through ({},{},{}), found {}",
        pt.x(),
        pt.y(),
        pt.z(),
        found.len()
    );
    found.into_iter().next().unwrap()
}

fn move_faces(solid: &Shape, moves: &[(Face, f64)]) -> Shape {
    let mut mk = MakeOffset::new();
    mk.initialize(
        solid,
        0.0,
        1e-7,
        OffsetMode::Skin,
        false,
        false,
        JoinType::Intersection,
        false,
        false,
    );
    for (f, d) in moves {
        mk.set_offset_on_face(f, *d);
    }
    mk.make_offset_shape();
    assert!(
        mk.is_done(),
        "MakeOffset failed with error {:?}",
        mk.error()
    );
    mk.shape().clone()
}

fn drilled(solid: &Shape, x: f64, y: f64, r: f64, z0: f64, z1: f64) -> Shape {
    let cyl = MakeOneAxis::cylinder_axes(
        Ax2::new(Pnt::new(x, y, z0), Dir::DZ, Dir::DX).unwrap(),
        r,
        z1 - z0,
    )
    .solid()
    .unwrap()
    .into_shape();
    let mut cut = Cut::new(solid.clone(), cyl);
    cut.build();
    assert!(cut.is_done() && !cut.has_errors());
    cut.shape().clone()
}

#[test]
fn test_mission1_all_7_face_moves() {
    // 1. block_top_moved_up
    let b1 = drilled(
        &MakeBox::new(40.0, 30.0, 10.0).solid().unwrap().into_shape(),
        20.0,
        15.0,
        5.0,
        -1.0,
        11.0,
    );
    let top1 = face_through(&b1, Pnt::new(5.0, 5.0, 10.0));
    let r1 = move_faces(&b1, &[(top1, 6.0)]);
    check_vol("1_block_top_moved_up", &r1, (40.0 * 30.0 - PI * 25.0) * 16.0, 1e-5);

    // 2. block_end_moved_into_its_hole
    let b2 = drilled(
        &MakeBox::new(40.0, 30.0, 10.0).solid().unwrap().into_shape(),
        30.0,
        15.0,
        5.0,
        -1.0,
        11.0,
    );
    let end2 = face_through(&b2, Pnt::new(40.0, 15.0, 5.0));
    let r2 = move_faces(&b2, &[(end2, -12.0)]);
    // Box [0,28]x[0,30] minus circular segment of circle centered at (30,15) r=5 inside x <= 28.
    // Distance from center (30) to line (28) is d = 2, r = 5 -> segment area = r^2*acos(d/r) - d*sqrt(r^2-d^2).
    let seg_area = 25.0 * (2.0_f64 / 5.0).acos() - 2.0 * (21.0_f64).sqrt();
    let exp2 = (28.0 * 30.0 - seg_area) * 10.0;
    check_vol("2_block_end_moved_into_hole", &r2, exp2, 1e-5);

    // 3. hole_widened
    let b3 = drilled(
        &MakeBox::new(40.0, 30.0, 8.0).solid().unwrap().into_shape(),
        20.0,
        15.0,
        5.0,
        -1.0,
        9.0,
    );
    let wall3 = face_through(&b3, Pnt::new(25.0, 15.0, 4.0));
    let r3 = move_faces(&b3, &[(wall3, -2.0)]);
    check_vol("3_hole_widened", &r3, (40.0 * 30.0 - PI * 49.0) * 8.0, 1e-5);

    // 4. holes_widened_until_merged
    let b4 = drilled(
        &drilled(
            &MakeBox::new(40.0, 30.0, 8.0).solid().unwrap().into_shape(),
            15.0,
            15.0,
            3.0,
            -1.0,
            9.0,
        ),
        25.0,
        15.0,
        3.0,
        -1.0,
        9.0,
    );
    let w4a = face_through(&b4, Pnt::new(15.0, 18.0, 4.0));
    let w4b = face_through(&b4, Pnt::new(25.0, 18.0, 4.0));
    let r4 = move_faces(&b4, &[(w4a, -3.0), (w4b, -3.0)]);
    // Two circles of radius 6 at distance 10 -> overlap lens = 2*(36*acos(5/6) - 5*sqrt(11)).
    let lens = 2.0 * (36.0 * (5.0_f64 / 6.0).acos() - 5.0 * (11.0_f64).sqrt());
    let exp4 = (40.0 * 30.0 - (2.0 * PI * 36.0 - lens)) * 8.0;
    check_vol("4_holes_widened_until_merged", &r4, exp4, 1e-5);

    // 5. l_block_riser_moved
    let pts = [
        Pnt::new(0.0, 0.0, 0.0),
        Pnt::new(40.0, 0.0, 0.0),
        Pnt::new(40.0, 0.0, 10.0),
        Pnt::new(15.0, 0.0, 10.0),
        Pnt::new(15.0, 0.0, 30.0),
        Pnt::new(0.0, 0.0, 30.0),
    ];
    let mut mw = MakeWire::new();
    for i in 0..pts.len() {
        let e = MakeEdge::from_points(&pts[i], &pts[(i + 1) % pts.len()])
            .unwrap()
            .edge()
            .unwrap()
            .clone();
        mw.add_edge(&e).unwrap();
    }
    let pl = Arc::new(Surface::Plane(Plane::new(
        Ax3::new(Pnt::default(), Dir::DY.reversed(), Dir::DX).unwrap(),
    )));
    let prof = MakeFace::surface_wire(&pl, mw.wire().unwrap(), true)
        .unwrap()
        .face_result()
        .unwrap()
        .clone();
    let b5 = MakePrism::new(prof.as_shape(), &Vec3::new(0.0, 20.0, 0.0), false, true)
        .unwrap()
        .shape
        .clone();
    let riser5 = face_through(&b5, Pnt::new(15.0, 10.0, 20.0));
    let r5 = move_faces(&b5, &[(riser5, 10.0)]);
    let exp5 = (40.0 * 10.0 + 25.0 * 20.0) * 20.0;
    check_vol("5_l_block_riser_moved", &r5, exp5, 1e-5);

    // 6. half_torus_flat_moved_down
    let tor = MakeOneAxis::torus(10.0, 4.0).solid().unwrap().into_shape();
    let clip = MakeBox::from_corners(&Pnt::new(-20.0, -20.0, 0.0), &Pnt::new(20.0, 20.0, 10.0))
        .solid()
        .unwrap()
        .into_shape();
    let mut cmn = Common::new(tor, clip);
    cmn.build();
    assert!(cmn.is_done());
    let b6 = cmn.shape().clone();
    let flat6 = face_through(&b6, Pnt::new(0.0, -10.0, 0.0));
    let r6 = move_faces(&b6, &[(flat6, 2.0)]);
    // Torus R=10, r=4 above z=-2: cross-section disk of radius 4 above z=-2 has area
    // pi*16 - (16*acos(2/4) - 2*sqrt(12)) = 16*(2*pi/3) + 4*sqrt(3), revolved around R=10 -> * 2*pi*10!
    // Wait: Pappus's theorem: since x-centroid of symmetric-in-x disk segment is at x=R=10, V = 2*pi*R * Area!
    let area_above = PI * 16.0 - (16.0 * (0.5_f64).acos() - 2.0 * (12.0_f64).sqrt());
    let exp6 = 2.0 * PI * 10.0 * area_above;
    check_vol("6_half_torus_flat_moved_down", &r6, exp6, 1e-4);

    // 7. rounded_block_top_moved_up: box [0,40]x[0,30]x[0,10] with back-top edge (y=30,z=10) rounded R=3.
    let p_a = Pnt::new(0.0, 0.0, 0.0);
    let p_b = Pnt::new(0.0, 30.0, 0.0);
    let p_c = Pnt::new(0.0, 30.0, 7.0);
    let p_d = Pnt::new(0.0, 27.0, 10.0);
    let p_e = Pnt::new(0.0, 0.0, 10.0);
    let arc_ax = Ax2::new(Pnt::new(0.0, 27.0, 7.0), Dir::DX, Dir::DY).unwrap();
    let arc_c = Arc::new(Curve::Circle(Circle::new(arc_ax, 3.0).unwrap()));
    let mut mw7 = MakeWire::new();
    mw7.add_edge(MakeEdge::from_points(&p_a, &p_b).unwrap().edge().unwrap()).unwrap();
    mw7.add_edge(MakeEdge::from_points(&p_b, &p_c).unwrap().edge().unwrap()).unwrap();
    mw7.add_edge(MakeEdge::curve_points_params(&arc_c, &p_c, &p_d, 0.0, FRAC_PI_2).unwrap().edge().unwrap()).unwrap();
    mw7.add_edge(MakeEdge::from_points(&p_d, &p_e).unwrap().edge().unwrap()).unwrap();
    mw7.add_edge(MakeEdge::from_points(&p_e, &p_a).unwrap().edge().unwrap()).unwrap();
    let pl7 = Arc::new(Surface::Plane(Plane::new(Ax3::new(Pnt::default(), Dir::DX, Dir::DY).unwrap())));
    let prof7 = MakeFace::surface_wire(&pl7, mw7.wire().unwrap(), true).unwrap().face_result().unwrap().clone();
    let b7 = MakePrism::new(prof7.as_shape(), &Vec3::new(40.0, 0.0, 0.0), false, true).unwrap().shape.clone();
    let top7 = face_through(&b7, Pnt::new(20.0, 15.0, 10.0));
    let r7 = move_faces(&b7, &[(top7, 6.0)]);
    let exp7 = (30.0 * 16.0 - (1.0 - PI / 4.0) * 9.0) * 40.0;
    check_vol("7_rounded_block_top_moved_up", &r7, exp7, 1e-5);
}

#[test]
fn test_diagnose_parameterized_probes() {
    // A. Disphenoid grown across extreme aspect ratios + square boundary
    let disphenoid_cases = [
        (3.0, 3.0, 3.0, 1.0),
        (2.0, 20.0, 20.0, 1.0),
        (20.0, 2.0, 2.0, 1.0),
        (2.0, 4.0, 5.0, 10.0),
        (20.0, 2.5, 18.0, 0.5),
        // square boundary: b=4, c=5 => ex=sqrt(41), a = b*c/ex = 20/sqrt(41)
        (20.0 / 41.0_f64.sqrt(), 4.0, 5.0, 1.0),
        (20.0 / 41.0_f64.sqrt(), 4.0, 5.0, 8.0),
        (2.0, 19.0, 3.0, 35.0),
    ];
    for (a, b, c, g) in disphenoid_cases {
        let corners = [
            Pnt::new(a, b, c),
            Pnt::new(a, -b, -c),
            Pnt::new(-a, b, -c),
            Pnt::new(-a, -b, c),
        ];
        let tris = [[0, 1, 2], [0, 1, 3], [0, 2, 3], [1, 2, 3]];
        let mut sw = Sewing::new(1e-6, true, true, true, false);
        for [i, j, k] in tris {
            let mut mw = MakeWire::new();
            for (u, v) in [(corners[i], corners[j]), (corners[j], corners[k]), (corners[k], corners[i])] {
                mw.add_edge(MakeEdge::from_points(&u, &v).unwrap().edge().unwrap()).unwrap();
            }
            let va = Vec3::from_points(&corners[i], &corners[j]);
            let vb = Vec3::from_points(&corners[i], &corners[k]);
            let mut n = va.crossed(&vb);
            n.normalize().unwrap();
            let pl = Arc::new(Surface::Plane(Plane::from_pnt_dir(corners[i], Dir::from_vec(n).unwrap())));
            let f = MakeFace::surface_wire(&pl, mw.wire().unwrap(), true).unwrap().face_result().unwrap().clone();
            sw.add(f.as_shape()).unwrap();
        }
        sw.perform().unwrap();
        let sh = Shell::from_shape_unchecked(Explorer::find(sw.sewed_shape(), ShapeEnum::Shell).current().clone());
        let mut solid = MakeSolid::from_shells(&[sh]).unwrap().solid().clone();
        if brep_gprop::volume_properties(solid.as_shape(), false, false).unwrap().mass() < 0.0 {
            solid = solid.reversed();
        }
        let mut mo = MakeOffsetShape::new();
        mo.perform_by_join(solid.as_shape(), g, 1e-7, OffsetMode::Skin, true, false, JoinType::Arc, false);
        let ex = (b * b + c * c).sqrt();
        let ey = (c * c + a * a).sqrt();
        let ez = (a * a + b * b).sqrt();
        let tx = 2.0 * (a * ex).atan2(b * c);
        let ty = 2.0 * (b * ey).atan2(c * a);
        let tz = 2.0 * (c * ez).atan2(a * b);
        let v0 = 8.0 * a * b * c / 3.0;
        let s0 = 8.0 * ((a * b).powi(2) + (b * c).powi(2) + (c * a).powi(2)).sqrt();
        let m0 = 2.0 * (ex * tx + ey * ty + ez * tz);
        let exp_v = v0 + s0 * g + m0 * g * g + 4.0 * PI * g.powi(3) / 3.0;
        let exp_a = s0 + 2.0 * m0 * g + 4.0 * PI * g * g;
        if !mo.is_done() {
            println!("FAIL disphenoid({a:.2},{b:.2},{c:.2},g={g:.2}): is_done=false err={:?}", mo.make_offset().error());
        } else {
            let (v, ar) = vol_area(mo.shape());
            let ve = (v - exp_v).abs() / exp_v;
            let ae = (ar - exp_a).abs() / exp_a;
            println!("disphenoid({a:.2},{b:.2},{c:.2},g={g:.2}): V={v:.3}/{exp_v:.3} (ve={ve:.2e}) A={ar:.3}/{exp_a:.3} (ae={ae:.2e})");
        }
    }

    // B. plate_drilled_off_center_grown across boundaries & extreme params
    let plate_cases = [
        (20.0, 20.0, 4.0, 3.0, 3.5, -1.75, 3.0),        // exact closing boundary
        (20.0, 20.0, 4.0, 3.0, 3.5, -1.75, 3.0 + 1e-6), // boundary +1e-6
        (20.0, 20.0, 4.0, 3.0, 3.5, -1.75, 3.0 - 1e-6), // boundary -1e-6
        (20.0, 20.0, 4.0, 3.0, 3.5, -1.75, 3.0 - 5e-7), // boundary -5e-7 (GAP BUG!)
        (20.0, 20.0, 4.0, 3.0, 3.5, -1.75, 3.0 - 1e-4),
        (20.0, 20.0, 4.0, 3.0, 3.5, -1.75, 9.0),
        (10.0, 60.0, 2.0, 4.0, 0.5, 20.0, 12.0),
        (80.0, 5.0, 1.0, 0.5, -30.0, 1.5, 0.1),
        (5.0, 80.0, 30.0, 2.0, 0.1, -30.0, 6.0),
        (20.0, 20.0, 1.0, 3.0, 5.0, 5.0, 5.0),
        (20.0, 20.0, 4.0, 0.5, -9.4, 9.4, 0.2),
        (5.0, 5.0, 1.0, 2.0, 0.45, -0.45, 5.5),
    ];
    for (l, w, t, r, x, y, g) in plate_cases {
        let plate = MakeBox::from_corners(&Pnt::new(-l / 2.0, -w / 2.0, 0.0), &Pnt::new(l / 2.0, w / 2.0, t))
            .solid()
            .unwrap()
            .into_shape();
        let d = drilled(&plate, x, y, r, -1.0, t + 1.0);
        let mut mo = MakeOffsetShape::new();
        mo.perform_by_join(&d, g, 1e-7, OffsetMode::Skin, true, false, JoinType::Arc, false);
        let u = r.min(g);
        let q = ((g - u) * (g + u)).max(0.0).sqrt();
        let phi = (u / g).clamp(0.0, 1.0).asin();
        let v0 = l * w * t + 2.0 * g * (l * w + w * t + t * l) + PI * g * g * (l + w + t) + 4.0 * PI * g.powi(3) / 3.0;
        let a0 = 2.0 * (l * w + w * t + t * l) + 2.0 * PI * g * (l + w + t) + 4.0 * PI * g * g;
        let exp_v = v0 - PI * (r - u).powi(2) * t - 2.0 * PI * (r * r * g - r * (u * q + g * g * phi) + 2.0 * (g.powi(3) - q.powi(3)) / 3.0);
        let exp_a = a0 - 2.0 * PI * r * r + 2.0 * PI * (r - u) * t + 4.0 * PI * g * (r * phi - (g - q));
        if !mo.is_done() {
            println!("FAIL plate({l},{w},{t},r={r},xy=({x},{y}),g={g}): is_done=false");
        } else {
            let (v, ar) = vol_area(mo.shape());
            let ve = (v - exp_v).abs() / exp_v;
            let ae = (ar - exp_a).abs() / exp_a;
            let valid = BRepCheckAnalyzer::new(mo.shape(), true).and_then(|c| c.is_valid_shape()).unwrap_or(false);
            if ve > 1e-5 || ae > 1e-5 || !valid {
                println!("BAD  plate({l},{w},{t},r={r},xy=({x},{y}),g={g}): V={v:.3}/{exp_v:.3} (ve={ve:.2e}) A={ar:.3}/{exp_a:.3} (ae={ae:.2e}) valid={valid}");
            }
        }
    }

    // C. sphere_open_at_a_cut across boundaries & extreme params
    let sph_cases = [
        (5.0, 8.0, 1.0),
        (5.0, 5.0, 1.0),           // equator boundary
        (5.0, 5.0 + 1e-6, 1.0),
        (5.0, 5.0 - 1e-6, 1.0),
        (5.0, 9.0, 1.0),           // exact sealed boundary (h + t = 2R)
        (5.0, 9.0 - 1e-8, 1.0),
        (5.0, 9.0 - 1e-6, 1.0),
        (5.0, 9.0 - 1e-4, 1.0),
        (5.0, 9.0 + 1e-8, 1.0),
        (5.0, 9.0 + 1e-6, 1.0),
        (5.0, 1.0, 0.5),
        (40.0, 4.0, 3.6),
        (1.0, 0.1, 0.09),
        (1.0, 1.9, 0.05),
        (40.0, 76.0, 3.9),
        (40.0, 76.0, 4.0),
        (40.0, 76.0, 4.1),
    ];
    for (r, h, t) in sph_cases {
        let cut_z: f64 = h - r;
        let vmax = (cut_z / r).clamp(-1.0, 1.0).asin();
        let solid = MakeOneAxis::sphere_lat(r, -FRAC_PI_2, vmax)
            .unwrap()
            .solid()
            .unwrap()
            .into_shape();
        let flat = face_through(&solid, Pnt::new(0.0, 0.0, cut_z));
        let mut ts = MakeThickSolid::new();
        ts.make_thick_solid_by_join(&solid, &[flat], -t, 1e-7, OffsetMode::Skin, true, false, JoinType::Arc, false);
        let ri = r - t;
        let hi = (h - t).min(2.0 * ri);
        let exp_v = PI * h * h * (3.0 * r - h) / 3.0 - PI * hi * hi * (3.0 * ri - hi) / 3.0;
        let exp_a = 2.0 * PI * r * h + 2.0 * PI * ri * hi + PI * (h * (2.0 * r - h) - hi * (2.0 * ri - hi));
        if !ts.is_done() {
            println!("FAIL sphere_cut(R={r}, h={h}, t={t}): is_done=false");
        } else {
            let (v, ar) = vol_area(ts.shape());
            let ve = (v - exp_v).abs() / exp_v;
            let ae = (ar - exp_a).abs() / exp_a;
            let valid = BRepCheckAnalyzer::new(ts.shape(), true).and_then(|c| c.is_valid_shape()).unwrap_or(false);
            if ve > 1e-5 || ae > 1e-5 || !valid {
                println!("BAD  sphere_cut(R={r}, h={h}, t={t}): V={v:.3}/{exp_v:.3} (ve={ve:.2e}) A={ar:.3}/{exp_a:.3} (ae={ae:.2e}) valid={valid}");
            }
        }
    }

    // D. Deterministic pseudo-random fuzz across all 3 parameterized case domains!
    let mut seed: u64 = 0x5EED_CAFE_1234_5678;
    let next_u = |s: &mut u64| -> f64 {
        *s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        ((*s >> 11) as f64) / ((1u64 << 53) as f64)
    };
    let log_u = |s: &mut u64, lo: f64, hi: f64| -> f64 {
        (lo.ln() + next_u(s) * (hi.ln() - lo.ln())).exp()
    };

    // 25 random disphenoids
    for _ in 0..25 {
        let a = log_u(&mut seed, 2.0, 20.0);
        let b = log_u(&mut seed, 2.0, 20.0);
        let c = log_u(&mut seed, 2.0, 20.0);
        let g = log_u(&mut seed, a.min(b).min(c) / 8.0, 2.0 * a.max(b).max(c));
        let corners = [
            Pnt::new(a, b, c),
            Pnt::new(a, -b, -c),
            Pnt::new(-a, b, -c),
            Pnt::new(-a, -b, c),
        ];
        let tris = [[0, 1, 2], [0, 1, 3], [0, 2, 3], [1, 2, 3]];
        let mut sw = Sewing::new(1e-6, true, true, true, false);
        for [i, j, k] in tris {
            let mut mw = MakeWire::new();
            for (u, v) in [(corners[i], corners[j]), (corners[j], corners[k]), (corners[k], corners[i])] {
                mw.add_edge(MakeEdge::from_points(&u, &v).unwrap().edge().unwrap()).unwrap();
            }
            let va = Vec3::from_points(&corners[i], &corners[j]);
            let vb = Vec3::from_points(&corners[i], &corners[k]);
            let mut n = va.crossed(&vb);
            n.normalize().unwrap();
            let pl = Arc::new(Surface::Plane(Plane::from_pnt_dir(corners[i], Dir::from_vec(n).unwrap())));
            let f = MakeFace::surface_wire(&pl, mw.wire().unwrap(), true).unwrap().face_result().unwrap().clone();
            sw.add(f.as_shape()).unwrap();
        }
        sw.perform().unwrap();
        let sh = Shell::from_shape_unchecked(Explorer::find(sw.sewed_shape(), ShapeEnum::Shell).current().clone());
        let mut solid = MakeSolid::from_shells(&[sh]).unwrap().solid().clone();
        if brep_gprop::volume_properties(solid.as_shape(), false, false).unwrap().mass() < 0.0 {
            solid = solid.reversed();
        }
        let mut mo = MakeOffsetShape::new();
        mo.perform_by_join(solid.as_shape(), g, 1e-7, OffsetMode::Skin, true, false, JoinType::Arc, false);
        assert!(mo.is_done(), "random disphenoid ({a},{b},{c},{g}) failed!");
        let ex = (b * b + c * c).sqrt();
        let ey = (c * c + a * a).sqrt();
        let ez = (a * a + b * b).sqrt();
        let tx = 2.0 * (a * ex).atan2(b * c);
        let ty = 2.0 * (b * ey).atan2(c * a);
        let tz = 2.0 * (c * ez).atan2(a * b);
        let v0 = 8.0 * a * b * c / 3.0;
        let s0 = 8.0 * ((a * b).powi(2) + (b * c).powi(2) + (c * a).powi(2)).sqrt();
        let m0 = 2.0 * (ex * tx + ey * ty + ez * tz);
        let exp_v = v0 + s0 * g + m0 * g * g + 4.0 * PI * g.powi(3) / 3.0;
        let exp_a = s0 + 2.0 * m0 * g + 4.0 * PI * g * g;
        let (v, ar) = vol_area(mo.shape());
        assert!((v - exp_v).abs() / exp_v < 1e-4 && (ar - exp_a).abs() / exp_a < 1e-4,
            "random disphenoid ({a},{b},{c},{g}): V={v}/{exp_v} A={ar}/{exp_a}");
    }

    // 25 random off-center drilled plates
    for _ in 0..25 {
        let l = log_u(&mut seed, 5.0, 80.0);
        let w = log_u(&mut seed, 5.0, 80.0);
        let t = log_u(&mut seed, 1.0, 30.0);
        let mn = l.min(w);
        let r = (0.05 + 0.35 * next_u(&mut seed)) * mn;
        let x = 0.9 * (l / 2.0 - r) * (2.0 * next_u(&mut seed) - 1.0);
        let y = 0.9 * (w / 2.0 - r) * (2.0 * next_u(&mut seed) - 1.0);
        let g = log_u(&mut seed, r / 8.0, r * 3.0);
        let plate = MakeBox::from_corners(&Pnt::new(-l / 2.0, -w / 2.0, 0.0), &Pnt::new(l / 2.0, w / 2.0, t))
            .solid().unwrap().into_shape();
        let d = drilled(&plate, x, y, r, -1.0, t + 1.0);
        let mut mo = MakeOffsetShape::new();
        mo.perform_by_join(&d, g, 1e-7, OffsetMode::Skin, true, false, JoinType::Arc, false);
        assert!(mo.is_done(), "random plate ({l},{w},{t},{r},{x},{y},{g}) failed!");
        let u = r.min(g);
        let q = ((g - u) * (g + u)).max(0.0).sqrt();
        let phi = (u / g).clamp(0.0, 1.0).asin();
        let v0 = l * w * t + 2.0 * g * (l * w + w * t + t * l) + PI * g * g * (l + w + t) + 4.0 * PI * g.powi(3) / 3.0;
        let a0 = 2.0 * (l * w + w * t + t * l) + 2.0 * PI * g * (l + w + t) + 4.0 * PI * g * g;
        let exp_v = v0 - PI * (r - u).powi(2) * t - 2.0 * PI * (r * r * g - r * (u * q + g * g * phi) + 2.0 * (g.powi(3) - q.powi(3)) / 3.0);
        let exp_a = a0 - 2.0 * PI * r * r + 2.0 * PI * (r - u) * t + 4.0 * PI * g * (r * phi - (g - q));
        let (v, ar) = vol_area(mo.shape());
        assert!((v - exp_v).abs() / exp_v < 1e-4 && (ar - exp_a).abs() / exp_a < 1e-4,
            "random plate ({l},{w},{t},{r},{x},{y},{g}): V={v}/{exp_v} A={ar}/{exp_a}");
    }

    // 25 random cut spheres
    for _ in 0..25 {
        let r = log_u(&mut seed, 1.0, 40.0);
        let h = (0.1 + 1.8 * next_u(&mut seed)) * r;
        let t = (0.05 + 0.85 * next_u(&mut seed)) * h.min(r);
        let cut_z: f64 = h - r;
        let vmax = (cut_z / r).clamp(-1.0, 1.0).asin();
        let solid = MakeOneAxis::sphere_lat(r, -FRAC_PI_2, vmax).unwrap().solid().unwrap().into_shape();
        let flat = face_through(&solid, Pnt::new(0.0, 0.0, cut_z));
        let mut ts = MakeThickSolid::new();
        ts.make_thick_solid_by_join(&solid, &[flat], -t, 1e-7, OffsetMode::Skin, true, false, JoinType::Arc, false);
        assert!(ts.is_done(), "random sphere_cut ({r},{h},{t}) failed!");
        let ri = r - t;
        let hi = (h - t).min(2.0 * ri);
        let exp_v = PI * h * h * (3.0 * r - h) / 3.0 - PI * hi * hi * (3.0 * ri - hi) / 3.0;
        let exp_a = 2.0 * PI * r * h + 2.0 * PI * ri * hi + PI * (h * (2.0 * r - h) - hi * (2.0 * ri - hi));
        let (v, ar) = vol_area(ts.shape());
        assert!((v - exp_v).abs() / exp_v < 1e-4 && (ar - exp_a).abs() / exp_a < 1e-4,
            "random sphere_cut ({r},{h},{t}): V={v}/{exp_v} A={ar}/{exp_a}");
    }
}

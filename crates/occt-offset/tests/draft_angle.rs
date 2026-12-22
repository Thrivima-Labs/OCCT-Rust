//! Comprehensive unit tests for native `DraftAngle` (`BRepOffsetAPI_DraftAngle`)
//! covering all 17 `brep-bench/cases/draft/` patterns:
//! - single side, partial sides, 4 sides, outward draft, neutral at middle, top drafted away
//! - L-block sides, L-block arms closing, T-block bar and stem closing
//! - rectangular pocket walls, rounded pocket walls, rounded box sides
//! - boss on plate, tapered hole, cross-drilled box, cylinder parted both ways.

use std::f64::consts::{FRAC_PI_2, PI};
use std::sync::Arc;

use occt_bop::{Cut, Fuse};
use occt_brepbuilder::{MakeEdge, MakeFace, MakeWire};
use occt_check::analyzer::Analyzer as BRepCheckAnalyzer;
use occt_classify::brep_class::FaceClassifier;
use occt_geom::{Circle, Curve, Plane, Surface};
use occt_gp::{Ax2, Ax3, Dir, Pln, Pnt, Vec3};
use occt_gprop::brep_gprop;
use occt_offset::DraftAngle;
use occt_prim::api::{MakeBox, MakeOneAxis};
use occt_prim::prism::MakePrism;
use occt_shapeanalysis::shape_analysis::ShapeAnalysisSurface;
use occt_topo::brep::tool as bt;
use occt_topo::{Edge, Explorer, Face, Shape, ShapeEnum, State};

fn vol_area(s: &Shape) -> (f64, f64) {
    let v = brep_gprop::volume_properties(s, false, false)
        .map(|g| g.mass())
        .unwrap_or(0.0);
    let a = brep_gprop::surface_properties(s, false)
        .map(|g| g.mass())
        .unwrap_or(0.0);
    (v, a)
}

fn check_draft(label: &str, s: &Shape, exp_vol: f64, rel_tol: f64) {
    let (v, a) = vol_area(s);
    let rel = (v - exp_vol).abs() / exp_vol.abs().max(1.0);
    let valid = BRepCheckAnalyzer::new(s, true)
        .and_then(|c| c.is_valid_shape())
        .unwrap_or(false);
    println!("{label:42}: V={v:.6} (exp {exp_vol:.6}, rel={rel:.2e}) A={a:.4} valid={valid}");
    assert!(valid, "{label}: invalid shape");
    assert!(rel < rel_tol, "{label}: vol mismatch {v} vs {exp_vol} (rel={rel:.2e})");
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

fn drafted(solid: &Shape, faces: &[Face], degrees: f64, neutral: Pnt, pull: Dir) -> Shape {
    let pln = Pln::from_pnt_dir(neutral, pull);
    let mut da = DraftAngle::new(solid);
    for (i, f) in faces.iter().enumerate() {
        da.add(f, pull, degrees.to_radians(), pln, false);
        assert!(
            da.add_done(),
            "DraftAngle::add failed on face {i}: {:?}",
            da.status()
        );
    }
    da.build();
    assert!(
        da.is_done(),
        "DraftAngle::build failed: {:?}",
        da.status()
    );
    da.shape().unwrap()
}

fn make_extruded_poly(pts: &[(f64, f64)], h: f64) -> Shape {
    let mut mw = MakeWire::new();
    for i in 0..pts.len() {
        let a = Pnt::new(pts[i].0, pts[i].1, 0.0);
        let b = Pnt::new(pts[(i + 1) % pts.len()].0, pts[(i + 1) % pts.len()].1, 0.0);
        mw.add_edge(MakeEdge::from_points(&a, &b).unwrap().edge().unwrap())
            .unwrap();
    }
    let pl = Arc::new(Surface::Plane(Plane::new(
        Ax3::new(Pnt::default(), Dir::DZ, Dir::DX).unwrap(),
    )));
    let f = MakeFace::surface_wire(&pl, mw.wire().unwrap(), true)
        .unwrap()
        .face_result()
        .unwrap()
        .clone();
    MakePrism::new(f.as_shape(), &Vec3::new(0.0, 0.0, h), false, true)
        .unwrap()
        .shape
        .clone()
}

fn make_rounded_box(lo: Pnt, hi: Pnt, r: f64) -> Shape {
    let (x0, y0, z0) = (lo.x(), lo.y(), lo.z());
    let (x1, y1, z1) = (hi.x(), hi.y(), hi.z());
    let cx0 = x0 + r;
    let cy0 = y0 + r;
    let cx1 = x1 - r;
    let cy1 = y1 - r;

    let arc = |cx: f64, cy: f64, u1: f64, u2: f64| -> Edge {
        let ax = Ax2::new(Pnt::new(cx, cy, z0), Dir::DZ, Dir::DX).unwrap();
        let c = Arc::new(Curve::Circle(Circle::new(ax, r).unwrap()));
        MakeEdge::curve_params(&c, u1, u2)
            .unwrap()
            .edge()
            .unwrap()
            .clone()
    };
    let seg = |a: Pnt, b: Pnt| -> Edge {
        MakeEdge::from_points(&a, &b).unwrap().edge().unwrap().clone()
    };

    let mut mw = MakeWire::new();
    for e in [
        seg(Pnt::new(cx0, y0, z0), Pnt::new(cx1, y0, z0)),
        arc(cx1, cy0, 1.5 * PI, 2.0 * PI),
        seg(Pnt::new(x1, cy0, z0), Pnt::new(x1, cy1, z0)),
        arc(cx1, cy1, 0.0, FRAC_PI_2),
        seg(Pnt::new(cx1, y1, z0), Pnt::new(cx0, y1, z0)),
        arc(cx0, cy1, FRAC_PI_2, PI),
        seg(Pnt::new(x0, cy1, z0), Pnt::new(x0, cy0, z0)),
        arc(cx0, cy0, PI, 1.5 * PI),
    ] {
        mw.add_edge(&e).unwrap();
    }
    let pl = Arc::new(Surface::Plane(Plane::new(
        Ax3::new(Pnt::new(0.0, 0.0, z0), Dir::DZ, Dir::DX).unwrap(),
    )));
    let f = MakeFace::surface_wire(&pl, mw.wire().unwrap(), true)
        .unwrap()
        .face_result()
        .unwrap()
        .clone();
    MakePrism::new(f.as_shape(), &Vec3::new(0.0, 0.0, z1 - z0), false, true)
        .unwrap()
        .shape
        .clone()
}

fn box_sides(solid: &Shape, lo: (f64, f64, f64), hi: (f64, f64, f64), r: f64) -> Vec<Face> {
    let (x0, y0, z0) = lo;
    let (x1, y1, z1) = hi;
    let xm = 0.5 * (x0 + x1);
    let ym = 0.5 * (y0 + y1);
    let zm = 0.5 * (z0 + z1);
    let mut pts = vec![
        Pnt::new(x0, ym, zm),
        Pnt::new(x1, ym, zm),
        Pnt::new(xm, y0, zm),
        Pnt::new(xm, y1, zm),
    ];
    if r > 0.0 {
        let k = r * (1.0 - 0.5_f64.sqrt());
        pts.push(Pnt::new(x0 + k, y0 + k, zm));
        pts.push(Pnt::new(x1 - k, y0 + k, zm));
        pts.push(Pnt::new(x1 - k, y1 - k, zm));
        pts.push(Pnt::new(x0 + k, y1 - k, zm));
    }
    pts.into_iter().map(|p| face_through(solid, p)).collect()
}

#[test]
fn test_draft_boxes_and_planar_solids() {
    // 1. box_one_side: 20x12x10, right side drafted 10 deg
    let bx = MakeBox::new(20.0, 12.0, 10.0).solid().unwrap().into_shape();
    let f_right = face_through(&bx, Pnt::new(20.0, 6.0, 5.0));
    let r1 = drafted(&bx, &[f_right], 10.0, Pnt::default(), Dir::DZ);
    let inset1 = 10.0 * 10.0_f64.to_radians().tan();
    check_draft("1_box_one_side", &r1, (20.0 - 0.5 * inset1) * 12.0 * 10.0, 1e-6);

    // 2. box_four_sides: 20x12x10, 4 sides drafted 5 deg
    let s4 = box_sides(&bx, (0.0, 0.0, 0.0), (20.0, 12.0, 10.0), 0.0);
    let r2 = drafted(&bx, &s4, 5.0, Pnt::default(), Dir::DZ);
    let d2 = 10.0 * 5.0_f64.to_radians().tan();
    let a0 = 20.0 * 12.0;
    let a1 = (20.0 - 2.0 * d2) * (12.0 - 2.0 * d2);
    // Exact frustum volume: integral_0^H (L - 2zt)(W - 2zt) dz
    let exp2 = (10.0 / 6.0) * (a0 + a1 + 4.0 * (20.0 - d2) * (12.0 - d2));
    check_draft("2_box_four_sides", &r2, exp2, 1e-6);

    // 3. box_outward: 20x12x10, 4 sides drafted -5 deg
    let r3 = drafted(&bx, &s4, -5.0, Pnt::default(), Dir::DZ);
    let a1_out = (20.0 + 2.0 * d2) * (12.0 + 2.0 * d2);
    let exp3 = (10.0 / 6.0) * (a0 + a1_out + 4.0 * (20.0 + d2) * (12.0 + d2));
    check_draft("3_box_outward", &r3, exp3, 1e-6);

    // 4. box_about_its_middle: neutral at z=5
    let r4 = drafted(&bx, &s4, 5.0, Pnt::new(0.0, 0.0, 5.0), Dir::DZ);
    let s_half = 5.0 * 5.0_f64.to_radians().tan();
    let ab = (20.0 + 2.0 * s_half) * (12.0 + 2.0 * s_half);
    let at = (20.0 - 2.0 * s_half) * (12.0 - 2.0 * s_half);
    let exp4 = (10.0 / 6.0) * (ab + at + 4.0 * a0);
    check_draft("4_box_about_its_middle", &r4, exp4, 1e-6);

    // 5. box_some_sides_drafted (2 sides)
    let r5 = drafted(&bx, &s4[0..2], 5.0, Pnt::default(), Dir::DZ);
    check_draft("5_box_two_sides", &r5, (20.0 - d2) * 12.0 * 10.0, 1e-6);

    // 6. box_top_drafted_away: 30x10x10 drafted 30 deg -> hip roof of height 5*sqrt(3)
    let bx6 = MakeBox::new(30.0, 10.0, 10.0).solid().unwrap().into_shape();
    let s6 = box_sides(&bx6, (0.0, 0.0, 0.0), (30.0, 10.0, 10.0), 0.0);
    let r6 = drafted(&bx6, &s6, 30.0, Pnt::default(), Dir::DZ);
    let h_ridge = 5.0 * 3.0_f64.sqrt();
    // Hip roof with base 30x10, ridge 20, height h_ridge: V = h_ridge * (10 * 20 / 2 + 10 * 10 / 3)
    let exp6 = h_ridge * (10.0 * 20.0 / 2.0 + 10.0 * 10.0 / 3.0);
    check_draft("6_box_top_drafted_away", &r6, exp6, 1e-6);
}

#[test]
fn test_draft_boss_hole_cross_drilled_and_cylinder() {
    // 7. boss_on_plate: plate [-20,20]^2 x [0,5] + boss R=8 H=12 drafted 4 deg about z=5
    let plate = MakeBox::from_corners(&Pnt::new(-20.0, -20.0, 0.0), &Pnt::new(20.0, 20.0, 5.0))
        .solid()
        .unwrap()
        .into_shape();
    let boss = MakeOneAxis::cylinder_axes(
        Ax2::new(Pnt::new(0.0, 0.0, 5.0), Dir::DZ, Dir::DX).unwrap(),
        8.0,
        12.0,
    )
    .solid()
    .unwrap()
    .into_shape();
    let mut fu = Fuse::new(plate, boss);
    fu.build();
    let part7 = fu.shape().clone();
    let bside = face_through(&part7, Pnt::new(8.0, 0.0, 11.0));
    let r7 = drafted(&part7, &[bside], 4.0, Pnt::new(0.0, 0.0, 5.0), Dir::DZ);
    let r_top = 8.0 - 12.0 * 4.0_f64.to_radians().tan();
    let exp7 = 40.0 * 40.0 * 5.0 + PI * 12.0 / 3.0 * (64.0 + 8.0 * r_top + r_top * r_top);
    check_draft("7_boss_on_plate", &r7, exp7, 1e-5);

    // 8. hole_tapered: [-15,15]^2 x [0,20], hole R=6 drafted 3 deg about z=0
    let blk8 = MakeBox::from_corners(&Pnt::new(-15.0, -15.0, 0.0), &Pnt::new(15.0, 15.0, 20.0))
        .solid()
        .unwrap()
        .into_shape();
    let dr8 = MakeOneAxis::cylinder_axes(
        Ax2::new(Pnt::new(0.0, 0.0, -1.0), Dir::DZ, Dir::DX).unwrap(),
        6.0,
        22.0,
    )
    .solid()
    .unwrap()
    .into_shape();
    let mut cut8 = Cut::new(blk8, dr8);
    cut8.build();
    let part8 = cut8.shape().clone();
    let hwall = face_through(&part8, Pnt::new(6.0, 0.0, 10.0));
    let r8 = drafted(&part8, &[hwall], 3.0, Pnt::default(), Dir::DZ);
    let rh_top = 6.0 + 20.0 * 3.0_f64.to_radians().tan();
    let exp8 = 30.0 * 30.0 * 20.0 - PI * 20.0 / 3.0 * (36.0 + 6.0 * rh_top + rh_top * rh_top);
    check_draft("8_hole_tapered", &r8, exp8, 1e-5);

    // 9. box_cross_drilled: 30x20x20 drilled along X (y=10,z=10,r=4), ends x=0,30 drafted 8 deg
    let blk9 = MakeBox::new(30.0, 20.0, 20.0).solid().unwrap().into_shape();
    let dr9 = MakeOneAxis::cylinder_axes(
        Ax2::new(Pnt::new(-1.0, 10.0, 10.0), Dir::DX, Dir::DZ).unwrap(),
        4.0,
        32.0,
    )
    .solid()
    .unwrap()
    .into_shape();
    let mut cut9 = Cut::new(blk9, dr9);
    cut9.build();
    let part9 = cut9.shape().clone();
    let end9a = face_through(&part9, Pnt::new(0.0, 10.0, 16.0));
    let end9b = face_through(&part9, Pnt::new(30.0, 10.0, 16.0));
    let r9 = drafted(&part9, &[end9a, end9b], 8.0, Pnt::default(), Dir::DZ);
    let ins9 = 20.0 * 8.0_f64.to_radians().tan();
    // Hole axis length is 30 - 2*(10*tan(8)) = 30 - ins9!
    let exp9 = (30.0 - ins9) * 20.0 * 20.0 - PI * 16.0 * (30.0 - ins9);
    check_draft("9_box_cross_drilled", &r9, exp9, 1e-5);

    // 10. cylinder_parted_both_ways: R=10, H=20 parted at z=10, both halves drafted 3 deg away from z=10
    let low = MakeOneAxis::cylinder(10.0, 10.0).solid().unwrap().into_shape();
    let high = MakeOneAxis::cylinder_axes(
        Ax2::new(Pnt::new(0.0, 0.0, 10.0), Dir::DZ, Dir::DX).unwrap(),
        10.0,
        10.0,
    )
    .solid()
    .unwrap()
    .into_shape();
    let mut fu10 = Fuse::new(low, high);
    fu10.build();
    let cyl10 = fu10.shape().clone();
    let up_f = face_through(&cyl10, Pnt::new(10.0, 0.0, 15.0));
    let step1 = drafted(&cyl10, &[up_f], 3.0, Pnt::new(0.0, 0.0, 10.0), Dir::DZ);
    let lo_f = face_through(&step1, Pnt::new(10.0, 0.0, 5.0));
    let r10 = drafted(
        &step1,
        &[lo_f],
        3.0,
        Pnt::new(0.0, 0.0, 10.0),
        Dir::DZ.reversed(),
    );
    let r_end = 10.0 - 10.0 * 3.0_f64.to_radians().tan();
    let exp10 = 2.0 * (PI * 10.0 / 3.0 * (100.0 + 10.0 * r_end + r_end * r_end));
    check_draft("10_cylinder_parted_both_ways", &r10, exp10, 1e-5);
}

#[test]
fn test_draft_pockets_rounded_and_concave_prisms() {
    // 11. pocket_walls: 40x30x15 with pocket [8,32]x[8,22]x[5,15], walls drafted 5 deg about z=5
    let blk11 = MakeBox::new(40.0, 30.0, 15.0).solid().unwrap().into_shape();
    let pk11 = MakeBox::from_corners(&Pnt::new(8.0, 8.0, 5.0), &Pnt::new(32.0, 22.0, 16.0))
        .solid()
        .unwrap()
        .into_shape();
    let mut cut11 = Cut::new(blk11, pk11);
    cut11.build();
    let part11 = cut11.shape().clone();
    let w11 = box_sides(&part11, (8.0, 8.0, 5.0), (32.0, 22.0, 15.0), 0.0);
    let r11 = drafted(&part11, &w11, 5.0, Pnt::new(0.0, 0.0, 5.0), Dir::DZ);
    let out11 = 10.0 * 5.0_f64.to_radians().tan();
    let p_bot = 24.0 * 14.0;
    let p_top = (24.0 + 2.0 * out11) * (14.0 + 2.0 * out11);
    let p_mid = (24.0 + out11) * (14.0 + out11);
    let exp11 = 40.0 * 30.0 * 15.0 - (10.0 / 6.0) * (p_bot + p_top + 4.0 * p_mid);
    check_draft("11_pocket_walls", &r11, exp11, 1e-5);

    // 12. rounded_box_sides: 30x20x10 with R=4 vertical rounds, all 8 sides drafted 5 deg
    let rb12 = make_rounded_box(Pnt::default(), Pnt::new(30.0, 20.0, 10.0), 4.0);
    let s12 = box_sides(&rb12, (0.0, 0.0, 0.0), (30.0, 20.0, 10.0), 4.0);
    let r12 = drafted(&rb12, &s12, 5.0, Pnt::default(), Dir::DZ);
    let area_rrect = |l: f64, w: f64, rad: f64| l * w - (4.0 - PI) * rad * rad;
    let d12 = 10.0 * 5.0_f64.to_radians().tan();
    let exp12 = (10.0 / 6.0)
        * (area_rrect(30.0, 20.0, 4.0)
            + area_rrect(30.0 - 2.0 * d12, 20.0 - 2.0 * d12, 4.0 - d12)
            + 4.0 * area_rrect(30.0 - d12, 20.0 - d12, 4.0 - 0.5 * d12));
    check_draft("12_rounded_box_sides", &r12, exp12, 1e-5);

    // 13. rounded_pocket_walls: 40x30x15, pocket [8,32]x[8,22]x[5,15] R=4, walls drafted 5 deg about z=5
    let blk13 = MakeBox::new(40.0, 30.0, 15.0).solid().unwrap().into_shape();
    let pk13 = make_rounded_box(Pnt::new(8.0, 8.0, 5.0), Pnt::new(32.0, 22.0, 16.0), 4.0);
    let mut cut13 = Cut::new(blk13, pk13);
    cut13.build();
    let part13 = cut13.shape().clone();
    let w13 = box_sides(&part13, (8.0, 8.0, 5.0), (32.0, 22.0, 15.0), 4.0);
    let r13 = drafted(&part13, &w13, 5.0, Pnt::new(0.0, 0.0, 5.0), Dir::DZ);
    let exp13 = 40.0 * 30.0 * 15.0
        - (10.0 / 6.0)
            * (area_rrect(24.0, 14.0, 4.0)
                + area_rrect(24.0 + 2.0 * out11, 14.0 + 2.0 * out11, 4.0 + out11)
                + 4.0 * area_rrect(24.0 + out11, 14.0 + out11, 4.0 + 0.5 * out11));
    check_draft("13_rounded_pocket_walls", &r13, exp13, 1e-5);

    // 14. l_block_sides: L outline [(0,0),(30,0),(30,10),(10,10),(10,25),(0,25)] H=12, drafted 6 deg
    let l14_pts = [(0.0, 0.0), (30.0, 0.0), (30.0, 10.0), (10.0, 10.0), (10.0, 25.0), (0.0, 25.0)];
    let blk14 = make_extruded_poly(&l14_pts, 12.0);
    let s14: Vec<Face> = (0..6)
        .map(|i| {
            let a = l14_pts[i];
            let b = l14_pts[(i + 1) % 6];
            face_through(&blk14, Pnt::new(0.5 * (a.0 + b.0), 0.5 * (a.1 + b.1), 6.0))
        })
        .collect();
    let r14 = drafted(&blk14, &s14, 6.0, Pnt::default(), Dir::DZ);
    let area_l = |d: f64| (30.0 - 2.0 * d) * (10.0 - 2.0 * d) + (10.0 - 2.0 * d) * 15.0;
    let d14 = 12.0 * 6.0_f64.to_radians().tan();
    let exp14 = (12.0 / 6.0) * (area_l(0.0) + area_l(d14) + 4.0 * area_l(0.5 * d14));
    check_draft("14_l_block_sides", &r14, exp14, 1e-5);

    // 15. l_block_sides_drafted_until_its_arms_close: [(0,0),(20,0),(20,5),(5,5),(5,15),(0,15)] H=8, 45 deg
    let l15_pts = [(0.0, 0.0), (20.0, 0.0), (20.0, 5.0), (5.0, 5.0), (5.0, 15.0), (0.0, 15.0)];
    let blk15 = make_extruded_poly(&l15_pts, 8.0);
    let s15: Vec<Face> = (0..6)
        .map(|i| {
            let a = l15_pts[i];
            let b = l15_pts[(i + 1) % 6];
            face_through(&blk15, Pnt::new(0.5 * (a.0 + b.0), 0.5 * (a.1 + b.1), 4.0))
        })
        .collect();
    let r15 = drafted(&blk15, &s15, 45.0, Pnt::default(), Dir::DZ);
    // At height z in [0, 2.5]: area = (20-2z)(5-2z) + (5-2z)(10) = (5-2z)(30-2z)
    // Integral_0^2.5 (150 - 70z + 4z^2) dz = 150*2.5 - 35*6.25 + (4/3)*15.625
    let exp15 = 150.0 * 2.5 - 35.0 * 6.25 + (4.0 / 3.0) * 15.625;
    check_draft("15_l_block_arms_close", &r15, exp15, 1e-4);

    // 16. t_block_sides_drafted_until_its_bar_and_stem_close: H=8, 45 deg
    let t16_pts = [
        (0.0, 0.0),
        (20.0, 0.0),
        (20.0, 4.0),
        (13.0, 4.0),
        (13.0, 16.0),
        (7.0, 16.0),
        (7.0, 4.0),
        (0.0, 4.0),
    ];
    let blk16 = make_extruded_poly(&t16_pts, 8.0);
    let s16: Vec<Face> = (0..8)
        .map(|i| {
            let a = t16_pts[i];
            let b = t16_pts[(i + 1) % 8];
            face_through(&blk16, Pnt::new(0.5 * (a.0 + b.0), 0.5 * (a.1 + b.1), 4.0))
        })
        .collect();
    let r16 = drafted(&blk16, &s16, 45.0, Pnt::default(), Dir::DZ);
    // Bar [0,20]x[0,4] closes at z=2; stem [7,13]x[0,16] closes at z=3!
    // Exact volume:
    // z in [0, 2]: (20-2z)(4-2z) + (6-2z)(12) = 80 - 48z + 4z^2 + 72 - 24z = 152 - 72z + 4z^2
    // z in [2, 3]: (6-2z)(16-2z) = 96 - 44z + 4z^2
    let v_02 = 152.0 * 2.0 - 36.0 * 4.0 + (4.0 / 3.0) * 8.0;
    let v_23 = 96.0 * (3.0 - 2.0) - 22.0 * (9.0 - 4.0) + (4.0 / 3.0) * (27.0 - 8.0);
    check_draft("16_t_block_bar_and_stem_close", &r16, v_02 + v_23, 1e-4);
}

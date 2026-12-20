//! Comprehensive integration tests for `MakeThickSolid` (shelling) and
//! `MakeOffsetShape` on real-world non-box solids, self-intersecting concave
//! corners, plates with through-holes, rounded-corner plates (`t < R` and
//! `t >= R`), multi-face openings, open-ended frames, outward shells, stepped
//! shafts, and chamfered/filleted solids.

use std::f64::consts::{FRAC_PI_2, PI};
use std::sync::Arc;

use occt_bop::{Cut, Fuse};
use occt_brepbuilder::{MakeEdge, MakeFace, MakeWire};
use occt_brepbuilder2::brep_lib::curves::build_curves3d;
use occt_check::analyzer::Analyzer as BRepCheckAnalyzer;
use occt_geom::{Circle, Curve, Plane, Surface};
use occt_gp::{Ax2, Ax3, Dir, Pnt, Vec3};
use occt_gprop::brep_gprop;
use occt_offset::api::{MakeOffsetShape, MakeThickSolid};
use occt_offset::{JoinType, OffsetMode};
use occt_prim::api::{MakeBox, MakeOneAxis};
use occt_prim::prism::MakePrism;
use occt_topo::brep::{tool as bt, Continuity};
use occt_topo::{Edge, Explorer, Face, Orientation, Shape, ShapeEnum, Wire};

fn volume(s: &Shape) -> f64 {
    brep_gprop::volume_properties(s, false, false)
        .map(|g| g.mass())
        .unwrap_or(0.0)
}

fn assert_valid_shell(label: &str, res: &Shape, expected_vol: f64, rel_tol: f64) {
    assert!(!res.is_null(), "{label}: result shape is null");
    let got_vol = volume(res);
    assert!(
        got_vol > 0.0,
        "{label}: expected positive volume, got {got_vol}"
    );
    let rel_err = (got_vol - expected_vol).abs() / expected_vol.abs().max(1.0);
    let chk = BRepCheckAnalyzer::new(res, true).unwrap();
    let valid = chk.is_valid_shape().unwrap_or(false);
    println!(
        "{label:42}: vol={got_vol:10.4} exp={expected_vol:10.4} rel_err={rel_err:.2e} valid={valid}"
    );
    assert!(
        valid,
        "{label}: BRepCheckAnalyzer reported invalid shape (vol={got_vol}, exp={expected_vol})"
    );
    assert!(
        rel_err < rel_tol,
        "{label}: volume mismatch got={got_vol} expected={expected_vol} rel_err={rel_err:.2e}"
    );
}

fn find_plane_face_by_normal_and_coord(
    s: &Shape,
    target_normal: Dir,
    coord_along_normal: Option<f64>,
) -> Face {
    let mut best_score = f64::INFINITY;
    let mut best_f = Face::default();
    let tvec = Vec3::from_dir(&target_normal);
    let mut exp = Explorer::find(s, ShapeEnum::Face);
    while exp.more() {
        if let Ok(f) = Face::try_from(exp.current().clone()) {
            if let Ok(Some(surf)) = bt::surface_transformed(&f) {
                if let Surface::Plane(pl) = surf.as_ref() {
                    let mut n = Vec3::from_dir(pl.position().direction());
                    if f.orientation() == Orientation::Reversed {
                        n.reverse();
                    }
                    let _ = n.normalize();
                    let dot = n.dot(&tvec);
                    if dot > 0.999 {
                        let c = Vec3::from_points(&Pnt::default(), pl.position().location())
                            .dot(&tvec);
                        let score = match coord_along_normal {
                            Some(target_c) => (c - target_c).abs(),
                            None => 1.0 - dot,
                        };
                        if score < best_score {
                            best_score = score;
                            best_f = f;
                        }
                    }
                }
            }
        }
        exp.next();
    }
    assert!(
        !best_f.as_shape().is_null(),
        "could not find planar face for normal"
    );
    best_f
}

fn make_extruded_polygon(pts: &[(f64, f64)], h: f64) -> Shape {
    let mut mw = MakeWire::new();
    let n = pts.len();
    for i in 0..n {
        let a = Pnt::new(pts[i].0, pts[i].1, 0.0);
        let b = Pnt::new(pts[(i + 1) % n].0, pts[(i + 1) % n].1, 0.0);
        let e = MakeEdge::from_points(&a, &b)
            .unwrap()
            .edge()
            .unwrap()
            .clone();
        mw.add_edge(&e).unwrap();
    }
    let wire = mw.wire().unwrap().clone();
    let surf = Arc::new(Surface::Plane(Plane::new(
        Ax3::new(Pnt::default(), Dir::DZ, Dir::DX).unwrap(),
    )));
    let face = MakeFace::surface_wire(&surf, &wire, true)
        .unwrap()
        .face_result()
        .unwrap()
        .clone();
    MakePrism::new(face.as_shape(), &Vec3::new(0.0, 0.0, h), false, true)
        .unwrap()
        .shape
        .clone()
}

fn make_l_bracket(w: f64, d: f64, leg: f64, h: f64) -> Shape {
    make_extruded_polygon(
        &[
            (0.0, 0.0),
            (w, 0.0),
            (w, leg),
            (leg, leg),
            (leg, d),
            (0.0, d),
        ],
        h,
    )
}

fn make_rounded_rect_plate(w: f64, d: f64, r: f64, h: f64) -> Shape {
    // CCW rounded rectangle [0, w] x [0, d] with corner fillet radius r.
    let p0 = Pnt::new(r, 0.0, 0.0);
    let p1 = Pnt::new(w - r, 0.0, 0.0);
    let p2 = Pnt::new(w, r, 0.0);
    let p3 = Pnt::new(w, d - r, 0.0);
    let p4 = Pnt::new(w - r, d, 0.0);
    let p5 = Pnt::new(r, d, 0.0);
    let p6 = Pnt::new(0.0, d - r, 0.0);
    let p7 = Pnt::new(0.0, r, 0.0);

    let mk_arc = |cx: f64, cy: f64, pa: &Pnt, pb: &Pnt, u0: f64, u1: f64| -> Edge {
        let c = Arc::new(Curve::Circle(
            Circle::new(Ax2::new(Pnt::new(cx, cy, 0.0), Dir::DZ, Dir::DX).unwrap(), r).unwrap(),
        ));
        MakeEdge::curve_points_params(&c, pa, pb, u0, u1)
            .unwrap()
            .edge()
            .unwrap()
            .clone()
    };

    let edges = [
        MakeEdge::from_points(&p0, &p1).unwrap().edge().unwrap().clone(),
        mk_arc(w - r, r, &p1, &p2, -FRAC_PI_2, 0.0),
        MakeEdge::from_points(&p2, &p3).unwrap().edge().unwrap().clone(),
        mk_arc(w - r, d - r, &p3, &p4, 0.0, FRAC_PI_2),
        MakeEdge::from_points(&p4, &p5).unwrap().edge().unwrap().clone(),
        mk_arc(r, d - r, &p5, &p6, FRAC_PI_2, PI),
        MakeEdge::from_points(&p6, &p7).unwrap().edge().unwrap().clone(),
        mk_arc(r, r, &p7, &p0, PI, 3.0 * FRAC_PI_2),
    ];

    let mut mw = MakeWire::new();
    for e in &edges {
        mw.add_edge(e).unwrap();
    }
    let wire: Wire = mw.wire().unwrap().clone();
    let _ = build_curves3d(wire.as_shape(), 1e-7, Continuity::C1, 14, 16);

    let surf = Arc::new(Surface::Plane(Plane::new(
        Ax3::new(Pnt::default(), Dir::DZ, Dir::DX).unwrap(),
    )));
    let face = MakeFace::surface_wire(&surf, &wire, true)
        .unwrap()
        .face_result()
        .unwrap()
        .clone();
    MakePrism::new(face.as_shape(), &Vec3::new(0.0, 0.0, h), false, true)
        .unwrap()
        .shape
        .clone()
}

fn run_shell(s: &Shape, closing: &[Face], offset: f64, join: JoinType) -> Shape {
    let mut mk = MakeThickSolid::new();
    mk.make_thick_solid_by_join(
        s,
        closing,
        offset,
        1e-4,
        OffsetMode::Skin,
        false,
        false,
        join,
        false,
    );
    assert!(
        mk.is_done(),
        "MakeThickSolid failed (offset={offset}, join={join:?}): {:?}",
        mk.make_offset().error()
    );
    mk.shape().clone()
}

#[test]
fn test_1_l_bracket_concave_inward_shell() {
    let (w, d, leg, h, t) = (30.0, 25.0, 10.0, 12.0, 2.0);
    let solid = make_l_bracket(w, d, leg, h);
    let top = find_plane_face_by_normal_and_coord(&solid, Dir::DZ, Some(h));

    // Intersection join: sharp inner concave corner at (leg - t, leg - t).
    let res_inter = run_shell(&solid, std::slice::from_ref(&top), -t, JoinType::Intersection);
    let a_orig = w * leg + leg * (d - leg);
    let a_cav_inter = (w - 2.0 * t) * (leg - 2.0 * t) + (leg - 2.0 * t) * (d - leg);
    let exp_inter = a_orig * h - a_cav_inter * (h - t);
    assert_valid_shell("l_bracket_inward_intersection", &res_inter, exp_inter, 1e-4);

    // Arc join: quarter-circle fillet of radius t around concave corner (leg, leg).
    let res_arc = run_shell(&solid, &[top], -t, JoinType::Arc);
    // Arc rounds the reflex corner, removing an extra (1 - pi/4) * t^2 from cavity footprint.
    let a_cav_arc = a_cav_inter + (1.0 - PI / 4.0) * t * t;
    let exp_arc = a_orig * h - a_cav_arc * (h - t);
    assert_valid_shell("l_bracket_inward_arc", &res_arc, exp_arc, 1e-4);
}

#[test]
fn test_1b_self_intersecting_narrow_arm_shell() {
    // L-bracket with one thin arm (width 3.0) and one wide base (width 12.0),
    // shelled inward by t = 2.0: the thin arm completely pinches off (self-intersects!)
    // so only the wide base forms a clean rectangular cavity!
    let pts = [
        (0.0, 0.0),
        (24.0, 0.0),
        (24.0, 12.0),
        (3.0, 12.0),
        (3.0, 24.0),
        (0.0, 24.0),
    ];
    let h = 10.0;
    let t = 2.0;
    let solid = make_extruded_polygon(&pts, h);
    let top = find_plane_face_by_normal_and_coord(&solid, Dir::DZ, Some(h));
    let res = run_shell(&solid, &[top], -t, JoinType::Intersection);

    let a_orig = 24.0 * 12.0 + 3.0 * 12.0;
    // Cavity exists only in the wide base: x in [2, 22], y in [2, 10] -> 20 x 8 = 160.
    let exp_vol = a_orig * h - (20.0 * 8.0) * (h - t);
    assert_valid_shell("narrow_arm_self_intersecting_shell", &res, exp_vol, 1e-4);
}

#[test]
fn test_2_l_bracket_two_removed_faces() {
    let (w, d, leg, h, t) = (20.0, 20.0, 8.0, 10.0, 1.5);
    let solid = make_l_bracket(w, d, leg, h);
    let top = find_plane_face_by_normal_and_coord(&solid, Dir::DZ, Some(h));
    let right_end = find_plane_face_by_normal_and_coord(&solid, Dir::DX, Some(w));

    let res = run_shell(&solid, &[top, right_end], -t, JoinType::Intersection);
    let a_orig = w * leg + leg * (d - leg);
    // Horizontal leg cavity extends all the way to x = w: width (w - t), height (leg - 2t).
    // Vertical leg cavity: width (leg - 2t), height (d - leg).
    let a_cav = (w - t) * (leg - 2.0 * t) + (leg - 2.0 * t) * (d - leg);
    let exp_vol = a_orig * h - a_cav * (h - t);
    assert_valid_shell("l_bracket_two_open_faces", &res, exp_vol, 1e-4);
}

#[test]
fn test_3_plate_with_circular_through_hole_shell() {
    let (w, d, h, r_hole, t) = (40.0, 40.0, 10.0, 6.0, 2.0);
    let box_s = MakeBox::new(w, d, h).solid().unwrap().as_shape().clone();
    let cyl_ax = Ax2::new(Pnt::new(20.0, 20.0, -2.0), Dir::DZ, Dir::DX).unwrap();
    let cyl_s = MakeOneAxis::cylinder_axes(cyl_ax, r_hole, h + 4.0)
        .solid()
        .unwrap()
        .as_shape()
        .clone();
    let mut cut = Cut::new(box_s, cyl_s);
    cut.build();
    assert!(cut.is_done() && !cut.has_errors());
    let plate = cut.shape().clone();

    let top = find_plane_face_by_normal_and_coord(&plate, Dir::DZ, Some(h));
    let res = run_shell(&plate, &[top], -t, JoinType::Intersection);

    // Original plate minus cavity (outer shrunk to (w-2t)x(d-2t), inner hole expanded to r_hole+t -> boss sleeve!).
    let v_orig = (w * d - PI * r_hole * r_hole) * h;
    let r_sleeve = r_hole + t;
    let v_cav = ((w - 2.0 * t) * (d - 2.0 * t) - PI * r_sleeve * r_sleeve) * (h - t);
    let exp_vol = v_orig - v_cav;
    assert_valid_shell("plate_with_through_hole_inward", &res, exp_vol, 1e-4);
}

#[test]
fn test_4_cylinder_cup() {
    let (r, h, t) = (12.0, 20.0, 2.0);
    let cyl = MakeOneAxis::cylinder(r, h)
        .solid()
        .unwrap()
        .as_shape()
        .clone();
    let top = find_plane_face_by_normal_and_coord(&cyl, Dir::DZ, Some(h));
    let res = run_shell(&cyl, &[top], -t, JoinType::Intersection);

    let exp_vol = PI * r * r * h - PI * (r - t) * (r - t) * (h - t);
    assert_valid_shell("cylinder_cup", &res, exp_vol, 1e-4);
}

#[test]
fn test_5_rounded_corner_plate_both_regimes() {
    let (w, d, r, h) = (40.0, 30.0, 5.0, 12.0);
    let plate = make_rounded_rect_plate(w, d, r, h);
    let top = find_plane_face_by_normal_and_coord(&plate, Dir::DZ, Some(h));
    let a_orig = w * d - (4.0 - PI) * r * r;
    let v_orig = a_orig * h;

    // Regime A: t < R_fillet (t = 2.0 < 5.0 -> inner corner radius shrinks to R - t = 3.0).
    let t1 = 2.0;
    let res1 = run_shell(&plate, std::slice::from_ref(&top), -t1, JoinType::Intersection);
    let r_in = r - t1;
    let a_cav1 = (w - 2.0 * t1) * (d - 2.0 * t1) - (4.0 - PI) * r_in * r_in;
    let exp1 = v_orig - a_cav1 * (h - t1);
    assert_valid_shell("rounded_plate_t_lt_R", &res1, exp1, 1e-4);

    // Regime B: t >= R_fillet (t = 6.0 >= 5.0 -> inner corners collapse cleanly to sharp 90° edges!).
    let t2 = 6.0;
    let res2 = run_shell(&plate, std::slice::from_ref(&top), -t2, JoinType::Intersection);
    let a_cav2 = (w - 2.0 * t2) * (d - 2.0 * t2);
    let exp2 = v_orig - a_cav2 * (h - t2);
    assert_valid_shell("rounded_plate_t_ge_R_sharp_collapse", &res2, exp2, 1e-4);

    // Regime C: exact boundary t == R_fillet (t = 5.0 == 5.0 -> sharp 90° inner corners!).
    let t3 = r;
    let res3 = run_shell(&plate, &[top], -t3, JoinType::Intersection);
    let a_cav3 = (w - 2.0 * t3) * (d - 2.0 * t3);
    let exp3 = v_orig - a_cav3 * (h - t3);
    assert_valid_shell("rounded_plate_t_eq_R_sharp_collapse", &res3, exp3, 1e-4);
}

#[test]
fn test_6_open_ended_frame() {
    // Open-ended rectangular frame (top AND bottom faces removed).
    let (w, d, h, t) = (30.0, 20.0, 15.0, 2.5);
    let box_s = MakeBox::new(w, d, h).solid().unwrap().as_shape().clone();
    let top = find_plane_face_by_normal_and_coord(&box_s, Dir::DZ, Some(h));
    let bot = find_plane_face_by_normal_and_coord(&box_s, Dir::DZ.reversed(), Some(0.0));
    let res_box = run_shell(&box_s, &[top, bot], -t, JoinType::Intersection);
    let exp_box = (w * d - (w - 2.0 * t) * (d - 2.0 * t)) * h;
    assert_valid_shell("open_ended_box_frame", &res_box, exp_box, 1e-4);

    // Open-ended rounded-corner frame (top AND bottom removed).
    let r = 4.0;
    let rplate = make_rounded_rect_plate(w, d, r, h);
    let rtop = find_plane_face_by_normal_and_coord(&rplate, Dir::DZ, Some(h));
    let rbot = find_plane_face_by_normal_and_coord(&rplate, Dir::DZ.reversed(), Some(0.0));
    let res_r = run_shell(&rplate, &[rtop, rbot], -t, JoinType::Intersection);
    let a_out = w * d - (4.0 - PI) * r * r;
    let a_in = (w - 2.0 * t) * (d - 2.0 * t) - (4.0 - PI) * (r - t) * (r - t);
    let exp_r = (a_out - a_in) * h;
    assert_valid_shell("open_ended_rounded_frame", &res_r, exp_r, 1e-4);
}

#[test]
fn test_7_outward_shell_box_and_cylinder() {
    let t = 2.0;

    // Box outward shell (top open).
    let (w, d, h) = (10.0, 14.0, 12.0);
    let box_s = MakeBox::new(w, d, h).solid().unwrap().as_shape().clone();
    let btop = find_plane_face_by_normal_and_coord(&box_s, Dir::DZ, Some(h));
    let res_box = run_shell(&box_s, &[btop], t, JoinType::Intersection);
    let exp_box = (w + 2.0 * t) * (d + 2.0 * t) * (h + t) - w * d * h;
    assert_valid_shell("outward_shell_box", &res_box, exp_box, 1e-4);

    // Cylinder outward shell (top open).
    let (r, ch) = (10.0, 18.0);
    let cyl_s = MakeOneAxis::cylinder(r, ch)
        .solid()
        .unwrap()
        .as_shape()
        .clone();
    let ctop = find_plane_face_by_normal_and_coord(&cyl_s, Dir::DZ, Some(ch));
    let res_cyl = run_shell(&cyl_s, &[ctop], t, JoinType::Intersection);
    let exp_cyl = PI * (r + t) * (r + t) * (ch + t) - PI * r * r * ch;
    assert_valid_shell("outward_shell_cylinder", &res_cyl, exp_cyl, 1e-4);

    // L-bracket outward shell (top open, concave corner trimmed cleanly!).
    let (lw, ld, lleg, lh) = (20.0, 20.0, 8.0, 10.0);
    let lbrk = make_l_bracket(lw, ld, lleg, lh);
    let ltop = find_plane_face_by_normal_and_coord(&lbrk, Dir::DZ, Some(lh));
    let res_l = run_shell(&lbrk, &[ltop], t, JoinType::Intersection);
    let a_in = lw * lleg + lleg * (ld - lleg);
    // Outward offset of L-bracket trims concave corner to (lleg + t, lleg + t).
    let a_out = (lw + 2.0 * t) * (lleg + 2.0 * t) + (lleg + 2.0 * t) * (ld - lleg);
    let exp_l = a_out * (lh + t) - a_in * lh;
    assert_valid_shell("outward_shell_l_bracket", &res_l, exp_l, 1e-4);
}

#[test]
fn test_9_multi_hole_plate_and_conical_cup() {
    // Plate with 2 circular through-holes shelled inward -> 2 internal boss sleeves!
    let (w, d, h, r_h, t) = (50.0, 30.0, 10.0, 4.0, 1.5);
    let box_s = MakeBox::new(w, d, h).solid().unwrap().as_shape().clone();
    let c1 = MakeOneAxis::cylinder_axes(
        Ax2::new(Pnt::new(15.0, 15.0, -2.0), Dir::DZ, Dir::DX).unwrap(),
        r_h,
        h + 4.0,
    )
    .solid()
    .unwrap()
    .as_shape()
    .clone();
    let c2 = MakeOneAxis::cylinder_axes(
        Ax2::new(Pnt::new(35.0, 15.0, -2.0), Dir::DZ, Dir::DX).unwrap(),
        r_h,
        h + 4.0,
    )
    .solid()
    .unwrap()
    .as_shape()
    .clone();
    let mut cut1 = Cut::new(box_s, c1);
    cut1.build();
    let mut cut2 = Cut::new(cut1.shape().clone(), c2);
    cut2.build();
    let plate2 = cut2.shape().clone();
    let top = find_plane_face_by_normal_and_coord(&plate2, Dir::DZ, Some(h));
    let res2 = run_shell(&plate2, &[top], -t, JoinType::Intersection);
    let v_orig = (w * d - 2.0 * PI * r_h * r_h) * h;
    let r_sl = r_h + t;
    let v_cav = ((w - 2.0 * t) * (d - 2.0 * t) - 2.0 * PI * r_sl * r_sl) * (h - t);
    assert_valid_shell("plate_two_through_holes_shell", &res2, v_orig - v_cav, 1e-4);

    // Conical frustum cup (top cap removed, revolved axisymmetric solid).
    let (r_bot, r_top, ch, ct) = (15.0, 10.0, 20.0, 2.0);
    let cone = MakeOneAxis::cone(r_bot, r_top, ch)
        .unwrap()
        .solid()
        .unwrap()
        .as_shape()
        .clone();
    let ctop = find_plane_face_by_normal_and_coord(&cone, Dir::DZ, Some(ch));
    let res_cone = run_shell(&cone, &[ctop], -ct, JoinType::Intersection);
    // Exact analytical frustum volume:
    // Slope angle alpha: tan(alpha) = (r_bot - r_top) / ch.
    // Offset slant wall inward by ct -> horizontal radius shift dr = ct / cos(alpha).
    let slope = (r_bot - r_top) / ch;
    let dr = ct * (1.0 + slope * slope).sqrt();
    let r_in_at_bot = (r_bot - slope * ct) - dr;
    let r_in_at_top = r_top - dr;
    let frustum_vol = |ra: f64, rb: f64, hh: f64| (PI * hh / 3.0) * (ra * ra + ra * rb + rb * rb);
    let exp_cone = frustum_vol(r_bot, r_top, ch) - frustum_vol(r_in_at_bot, r_in_at_top, ch - ct);
    assert_valid_shell("conical_frustum_cup", &res_cone, exp_cone, 1e-4);

    // Plate with circular through-hole near the edge so its internal boss sleeve
    // merges cleanly with the outer wall!
    let box_e = MakeBox::new(30.0, 20.0, 10.0).solid().unwrap().as_shape().clone();
    // Hole at (5, 10) with R=3 -> wall gap to x=0 is only 2.0; with t=2.0,
    // sleeve radius R+t=5.0 touches/merges with inner outer wall at x=2.0!
    let c_edge = MakeOneAxis::cylinder_axes(
        Ax2::new(Pnt::new(5.5, 10.0, -2.0), Dir::DZ, Dir::DX).unwrap(),
        3.0,
        14.0,
    )
    .solid()
    .unwrap()
    .as_shape()
    .clone();
    let mut cut_e = Cut::new(box_e, c_edge);
    cut_e.build();
    let plate_e = cut_e.shape().clone();
    let top_e = find_plane_face_by_normal_and_coord(&plate_e, Dir::DZ, Some(10.0));
    let res_e = run_shell(&plate_e, &[top_e], -2.0, JoinType::Intersection);
    let chk_e = BRepCheckAnalyzer::new(&res_e, true).unwrap();
    assert!(chk_e.is_valid_shape().unwrap_or(false));
    let ve = volume(&res_e);
    assert!(ve > 0.0 && ve < volume(&plate_e));
    println!("plate_hole_merged_sleeve                  : vol={ve:10.4} valid=true");
}

#[test]
fn test_8_stepped_shaft_and_offset_shape_non_box() {
    // Stepped shaft: lower cylinder R1=15, H1=12 + upper cylinder R2=10, H2=15.
    let (r1, h1, r2, h2, t) = (15.0, 12.0, 10.0, 15.0, 2.0);
    let c1 = MakeOneAxis::cylinder(r1, h1)
        .solid()
        .unwrap()
        .as_shape()
        .clone();
    let c2_ax = Ax2::new(Pnt::new(0.0, 0.0, h1), Dir::DZ, Dir::DX).unwrap();
    let c2 = MakeOneAxis::cylinder_axes(c2_ax, r2, h2)
        .solid()
        .unwrap()
        .as_shape()
        .clone();
    let mut fuse = Fuse::new(c1, c2);
    fuse.build();
    assert!(fuse.is_done() && !fuse.has_errors());
    let shaft = fuse.shape().clone();

    let top = find_plane_face_by_normal_and_coord(&shaft, Dir::DZ, Some(h1 + h2));
    let res = run_shell(&shaft, &[top], -t, JoinType::Intersection);

    // Exact cavity: lower part z in [t, h1 - t] has radius r1 - t,
    // upper part z in [h1 - t, h1 + h2] has radius r2 - t!
    let v_orig = PI * r1 * r1 * h1 + PI * r2 * r2 * h2;
    let v_cav = PI * (r1 - t) * (r1 - t) * (h1 - 2.0 * t)
        + PI * (r2 - t) * (r2 - t) * (h2 + t);
    let exp_vol = v_orig - v_cav;
    assert_valid_shell("stepped_shaft_inward_shell", &res, exp_vol, 1e-4);

    // MakeOffsetShape on rounded-corner plate (inward offset, t >= R collapses cleanly).
    let rplate = make_rounded_rect_plate(40.0, 30.0, 4.0, 12.0);
    let mut mo = MakeOffsetShape::new();
    mo.perform_by_join(
        &rplate,
        -5.0,
        1e-4,
        OffsetMode::Skin,
        false,
        false,
        JoinType::Intersection,
        false,
    );
    assert!(mo.is_done(), "MakeOffsetShape failed on rounded plate");
    let exp_off_vol = (40.0 - 10.0) * (30.0 - 10.0) * (12.0 - 10.0);
    assert_valid_shell("offset_shape_rounded_plate_collapse", mo.shape(), exp_off_vol, 1e-4);
}

#[test]
fn occt_issue_1910_thick_solid_over_offset_fails_cleanly() {
    // 40 x 30 x 2 box with top face (+Z) removed.
    let bx = MakeBox::new(40.0, 30.0, 2.0)
        .solid()
        .unwrap()
        .as_shape()
        .clone();
    let top = find_plane_face_by_normal_and_coord(&bx, Dir::DZ, Some(2.0));

    // d = -1.9 must succeed with exact volume 40*30*2 - (40-3.8)*(30-3.8)*(2-1.9) = 2305.156.
    let mut ts_ok = MakeThickSolid::new();
    ts_ok.make_thick_solid_by_join(
        &bx,
        std::slice::from_ref(&top),
        -1.9,
        1e-4,
        OffsetMode::Skin,
        false,
        false,
        JoinType::Intersection,
        false,
    );
    assert!(ts_ok.is_done(), "d=-1.9 should succeed cleanly");
    let expected_vol: f64 = 40.0 * 30.0 * 2.0 - (40.0 - 3.8) * (30.0 - 3.8) * (2.0 - 1.9);
    assert!((expected_vol - 2305.156).abs() < 1e-9);
    assert_valid_shell("occt_1910_box_d_-1.9", ts_ok.shape(), expected_vol, 1e-6);

    // d = -2.0 and d = -2.5 consume the entire height (2.0): MUST cleanly fail, never return
    // the unmodified 2400 mm^3 input box with is_done() == true!
    for &bad_d in &[-2.0, -2.5, -5.0] {
        let mut ts_bad = MakeThickSolid::new();
        ts_bad.make_thick_solid_by_join(
            &bx,
            std::slice::from_ref(&top),
            bad_d,
            1e-4,
            OffsetMode::Skin,
            false,
            false,
            JoinType::Intersection,
            false,
        );
        assert!(
            !ts_bad.is_done(),
            "OCCT #1910: MakeThickSolid with d={bad_d} on 40x30x2 box must fail cleanly, not return unmodified solid (vol={})",
            volume(ts_bad.shape())
        );
    }

    // Also verify the same boundary condition on a thin cylinder (R=10, H=2, top removed).
    let cyl = MakeOneAxis::cylinder(10.0, 2.0)
        .solid()
        .unwrap()
        .as_shape()
        .clone();
    let cyl_top = find_plane_face_by_normal_and_coord(&cyl, Dir::DZ, Some(2.0));
    let mut ts_cyl_ok = MakeThickSolid::new();
    ts_cyl_ok.make_thick_solid_by_join(
        &cyl,
        std::slice::from_ref(&cyl_top),
        -1.9,
        1e-4,
        OffsetMode::Skin,
        false,
        false,
        JoinType::Intersection,
        false,
    );
    assert!(ts_cyl_ok.is_done(), "cylinder d=-1.9 should succeed");
    let exp_cyl_vol = PI * 10.0 * 10.0 * 2.0 - PI * 8.1 * 8.1 * 0.1;
    assert_valid_shell("occt_1910_cyl_d_-1.9", ts_cyl_ok.shape(), exp_cyl_vol, 1e-5);

    let mut ts_cyl_bad = MakeThickSolid::new();
    ts_cyl_bad.make_thick_solid_by_join(
        &cyl,
        std::slice::from_ref(&cyl_top),
        -2.0,
        1e-4,
        OffsetMode::Skin,
        false,
        false,
        JoinType::Intersection,
        false,
    );
    assert!(
        !ts_cyl_bad.is_done(),
        "OCCT #1910: cylinder MakeThickSolid with d=-2.0 on H=2 must fail cleanly"
    );
}

#[test]
fn occt_issue_1905_offset_and_thick_solid_with_internal_void() {
    // 20 mm cube [0,20]^3 minus centered 10 mm cube [5,15]^3 via BOP Cut -> volume = 7000.
    let outer = MakeBox::new(20.0, 20.0, 20.0)
        .solid()
        .unwrap()
        .as_shape()
        .clone();
    let inner = MakeBox::from_corners(&Pnt::new(5.0, 5.0, 5.0), &Pnt::new(15.0, 15.0, 15.0))
        .solid()
        .unwrap()
        .as_shape()
        .clone();
    let mut cut = Cut::new(outer, inner);
    cut.build();
    assert!(cut.is_done() && !cut.has_errors(), "BOP Cut for void cube failed");
    let hollow = cut.shape().clone();
    assert_valid_shell("occt_1905_input_hollow_cube", &hollow, 7000.0, 1e-6);

    // 1. MakeOffsetShape (Intersection): +1.0 -> 22^3 - 8^3 = 10136.0; -1.0 -> 18^3 - 12^3 = 4104.0.
    for &(off, exp_vol, label) in &[
        (1.0, 22.0_f64.powi(3) - 8.0_f64.powi(3), "occt_1905_offset_inter_+1"),
        (-1.0, 18.0_f64.powi(3) - 12.0_f64.powi(3), "occt_1905_offset_inter_-1"),
    ] {
        let mut mo = MakeOffsetShape::new();
        mo.perform_by_join(
            &hollow,
            off,
            1e-4,
            OffsetMode::Skin,
            false,
            false,
            JoinType::Intersection,
            false,
        );
        assert!(mo.is_done(), "{label}: MakeOffsetShape must succeed");
        assert_valid_shell(label, mo.shape(), exp_vol, 1e-5);
    }

    // 2. MakeThickSolid with empty closing faces list (Intersection): identical exact volumes.
    for &(off, exp_vol, label) in &[
        (1.0, 10136.0, "occt_1905_thick_empty_+1"),
        (-1.0, 4104.0, "occt_1905_thick_empty_-1"),
    ] {
        let mut ts = MakeThickSolid::new();
        ts.make_thick_solid_by_join(
            &hollow,
            &[],
            off,
            1e-4,
            OffsetMode::Skin,
            false,
            false,
            JoinType::Intersection,
            false,
        );
        assert!(ts.is_done(), "{label}: MakeThickSolid(empty closing) must succeed");
        assert_valid_shell(label, ts.shape(), exp_vol, 1e-5);
    }

    // 3. MakeOffsetShape with JoinType::Arc on hollow cube (+1.0 and -1.0).
    // +1.0: Minkowski sum of 20mm cube + ball(1) minus 8mm cube void.
    let exp_arc_pos = (20.0_f64.powi(3)
        + 6.0 * 400.0 * 1.0
        + 3.0 * PI * 20.0 * 1.0
        + (4.0 / 3.0) * PI * 1.0)
        - 8.0_f64.powi(3);
    let mut mo_arc_pos = MakeOffsetShape::new();
    mo_arc_pos.perform_by_join(
        &hollow,
        1.0,
        1e-4,
        OffsetMode::Skin,
        false,
        false,
        JoinType::Arc,
        false,
    );
    assert!(mo_arc_pos.is_done(), "occt_1905_offset_arc_+1 must succeed");
    let got_arc_pos = volume(mo_arc_pos.shape());
    assert!(
        (got_arc_pos - exp_arc_pos).abs() / exp_arc_pos < 1e-4,
        "occt_1905_offset_arc_+1 vol mismatch: {got_arc_pos} vs {exp_arc_pos}"
    );

    // -1.0: 18mm cube minus Minkowski sum of 10mm void + ball(1).
    let exp_arc_neg = 18.0_f64.powi(3)
        - (10.0_f64.powi(3)
            + 6.0 * 100.0 * 1.0
            + 3.0 * PI * 10.0 * 1.0
            + (4.0 / 3.0) * PI * 1.0);
    let mut mo_arc_neg = MakeOffsetShape::new();
    mo_arc_neg.perform_by_join(
        &hollow,
        -1.0,
        1e-4,
        OffsetMode::Skin,
        false,
        false,
        JoinType::Arc,
        false,
    );
    assert!(mo_arc_neg.is_done(), "occt_1905_offset_arc_-1 must succeed");
    let got_arc_neg = volume(mo_arc_neg.shape());
    assert!(
        (got_arc_neg - exp_arc_neg).abs() / exp_arc_neg < 1e-4,
        "occt_1905_offset_arc_-1 vol mismatch: {got_arc_neg} vs {exp_arc_neg}"
    );
}

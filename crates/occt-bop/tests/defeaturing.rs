//! Comprehensive integration tests for native `BRepAlgoAPI_Defeaturing` (`Defeaturing`)
//! and `BOPAlgo_RemoveFeatures` (`RemoveFeatures`).

use std::f64::consts::{PI, SQRT_2, TAU};
use std::sync::Arc;

use occt_bop::{Cut, Defeaturing, Fuse, RemoveFeatures};
use occt_brepbuilder::{MakeEdge, MakeFace, MakeWire};
use occt_check::Analyzer;
use occt_classify::brep_class::FaceClassifier;
use occt_geom::{Circle, Curve, GeomCurve, GeomSurface, Plane, Surface};
use occt_gp::{Ax1, Ax2, Ax3, Dir, Pnt, Pnt2d, Vec3};
use occt_gprop::{surface_properties, volume_properties};
use occt_inttools::Context;
use occt_prim::api::{MakeBox, MakeOneAxis};
use occt_prim::prism::MakePrism;
use occt_prim::MakeRevol;
use occt_topo::brep::tool as bt;
use occt_topo::topods::{edge as to_edge, face as to_face};
use occt_topo::{Builder as BRepBuilder, Edge, Explorer, Face, Shape, ShapeEnum, State};

fn box_corners(p1: Pnt, p2: Pnt) -> Shape {
    MakeBox::from_corners(&p1, &p2).solid().unwrap().into()
}

fn cyl_z(base: (f64, f64, f64), r: f64, h: f64) -> Shape {
    MakeOneAxis::cylinder_axes(
        Ax2::from_pnt_dir(Pnt::new(base.0, base.1, base.2), Dir::DZ),
        r,
        h,
    )
    .solid()
    .unwrap()
    .into()
}

fn frustum_z(base: (f64, f64, f64), r1: f64, r2: f64, h: f64) -> Shape {
    MakeOneAxis::cone_axes(
        Ax2::from_pnt_dir(Pnt::new(base.0, base.1, base.2), Dir::DZ),
        r1,
        r2,
        h,
    )
    .unwrap()
    .solid()
    .unwrap()
    .into()
}

fn sphere_at(center: Pnt, r: f64) -> Shape {
    MakeOneAxis::sphere_axes(Ax2::from_pnt_dir(center, Dir::DZ), r)
        .solid()
        .unwrap()
        .into()
}

fn torus_z(center: Pnt, r_maj: f64, r_min: f64) -> Shape {
    MakeOneAxis::torus_axes(Ax2::from_pnt_dir(center, Dir::DZ), r_maj, r_min)
        .solid()
        .unwrap()
        .into()
}

fn do_cut(a: &Shape, b: &Shape) -> Shape {
    let op = Cut::new(a.clone(), b.clone());
    assert!(op.is_done(), "Cut failed");
    op.shape().clone()
}

fn do_fuse(a: &Shape, b: &Shape) -> Shape {
    let op = Fuse::new(a.clone(), b.clone());
    assert!(op.is_done(), "Fuse failed");
    op.shape().clone()
}

fn polygon_face(pts: &[Pnt], normal: Dir) -> Face {
    let mut mw = MakeWire::new();
    for i in 0..pts.len() {
        let e = MakeEdge::from_points(&pts[i], &pts[(i + 1) % pts.len()])
            .unwrap()
            .edge()
            .unwrap()
            .clone();
        mw.add_edge(&e).unwrap();
    }
    let w = mw.wire().unwrap().clone();
    let pln = Arc::new(Surface::Plane(Plane::new(Ax3::from_pnt_dir(pts[0], normal))));
    MakeFace::surface_wire(&pln, &w, true)
        .unwrap()
        .face_result()
        .unwrap()
        .clone()
}

enum MeridianSeg {
    Line((f64, f64), (f64, f64)),
    Arc {
        center: (f64, f64),
        radius: f64,
        start: (f64, f64),
        end: (f64, f64),
        ccw: bool,
    },
}

fn revolve_meridian(segs: &[MeridianSeg], angle: f64) -> Shape {
    let mut edges: Vec<Edge> = Vec::with_capacity(segs.len());
    let dir_neg_y = Dir::new(0.0, -1.0, 0.0).unwrap();
    let dir_pos_y = Dir::new(0.0, 1.0, 0.0).unwrap();
    for seg in segs {
        match *seg {
            MeridianSeg::Line((r0, z0), (r1, z1)) => {
                let me = MakeEdge::from_points(&Pnt::new(r0, 0.0, z0), &Pnt::new(r1, 0.0, z1))
                    .unwrap();
                edges.push(me.edge().unwrap().clone());
            }
            MeridianSeg::Arc {
                center: (rc, zc),
                radius,
                start: (r0, z0),
                end: (r1, z1),
                ccw,
            } => {
                let (ax, t0, mut t1) = if ccw {
                    let ax = Ax2::new(Pnt::new(rc, 0.0, zc), dir_neg_y, Dir::DX).unwrap();
                    let a0 = (z0 - zc).atan2(r0 - rc).rem_euclid(TAU);
                    let a1 = (z1 - zc).atan2(r1 - rc).rem_euclid(TAU);
                    (ax, a0, a1)
                } else {
                    let ax = Ax2::new(Pnt::new(rc, 0.0, zc), dir_pos_y, Dir::DX).unwrap();
                    let a0 = (-(z0 - zc)).atan2(r0 - rc).rem_euclid(TAU);
                    let a1 = (-(z1 - zc)).atan2(r1 - rc).rem_euclid(TAU);
                    (ax, a0, a1)
                };
                if t1 <= t0 + 1e-12 {
                    t1 += TAU;
                }
                let circ = Arc::new(Curve::Circle(Circle::new(ax, radius).unwrap()));
                let me = MakeEdge::curve_params(&circ, t0, t1).unwrap();
                edges.push(me.edge().unwrap().clone());
            }
        }
    }
    let mw = MakeWire::from_edges(&edges).unwrap();
    let pl = Arc::new(Surface::Plane(Plane::new(
        Ax3::new(Pnt::new(0.0, 0.0, 0.0), dir_neg_y, Dir::DX).unwrap(),
    )));
    let mf = MakeFace::surface_wire(&pl, mw.wire().unwrap(), true).unwrap();
    let f = mf.face_result().unwrap().clone();
    let s = MakeRevol::new(
        f.as_shape(),
        &Ax1::new(Pnt::new(0.0, 0.0, 0.0), Dir::DZ),
        angle,
        false,
    )
    .unwrap()
    .shape;
    if volume_properties(&s, false, false).unwrap().mass() < 0.0 {
        s.reversed()
    } else {
        s
    }
}

fn nearest_face(solid: &Shape, p: Pnt) -> Face {
    let mut ctx = Context::new();
    let mut best: Option<(f64, Face)> = None;
    let mut exp = Explorer::find(solid, ShapeEnum::Face);
    while exp.more() {
        let f = to_face(exp.current()).unwrap();
        let d = face_distance(&f, p, &mut ctx);
        if best.as_ref().is_none_or(|b| d < b.0) {
            best = Some((d, f));
        }
        exp.next();
    }
    best.expect("solid has faces").1
}

fn face_distance(f: &Face, p: Pnt, ctx: &mut Context) -> f64 {
    let Ok(Some(surf)) = bt::surface_transformed(f) else {
        return f64::INFINITY;
    };
    let Ok((u1, u2, v1, v2)) = ctx.uv_bounds(f) else {
        return f64::INFINITY;
    };
    if !u1.is_finite() || !u2.is_finite() || !v1.is_finite() || !v2.is_finite() {
        return f64::INFINITY;
    }
    let mut fc = FaceClassifier::new();
    let mut best = f64::INFINITY;
    let n = 8usize;
    for i in 0..=n {
        let u = u1 + (u2 - u1) * (i as f64) / (n as f64);
        for j in 0..=n {
            let v = v1 + (v2 - v1) * (j as f64) / (n as f64);
            if let Ok(q) = surf.d0(u, v) {
                let d = q.distance(&p);
                if d < best
                    && fc.perform(f, &Pnt2d::new(u, v), 1e-4, false, 1e-4).is_ok()
                    && matches!(fc.state(), State::In | State::On)
                {
                    best = d;
                }
            }
        }
    }
    let mut exp_e = Explorer::find(f.as_shape(), ShapeEnum::Edge);
    while exp_e.more() {
        if let Ok(e) = to_edge(exp_e.current()) {
            if let Ok((Some(c), t0, t1)) = bt::curve_transformed(&e) {
                for k in 0..=4 {
                    let t = t0 + (t1 - t0) * (k as f64) / 4.0;
                    if let Ok(q) = c.value(t) {
                        best = best.min(q.distance(&p));
                    }
                }
            }
        }
        exp_e.next();
    }
    best
}

fn run_defeature(solid: &Shape, faces: &[Face], label: &str, exp_vol: f64, exp_area: f64) -> Shape {
    let mut def = Defeaturing::new();
    def.set_shape(solid.clone());
    def.add_faces_to_remove(faces.iter().cloned());
    def.set_run_parallel(false);
    def.build();
    assert!(
        def.is_done(),
        "{label}: Defeaturing failed with report={:?}",
        def.report()
    );
    let res = def.shape().clone();
    let vol = volume_properties(&res, false, false).unwrap().mass();
    let area = surface_properties(&res, false).unwrap().mass();
    assert!(
        (vol - exp_vol).abs() < 1e-2,
        "{label}: vol={vol:.6} vs expected {exp_vol:.6}"
    );
    assert!(
        (area - exp_area).abs() < 1e-2,
        "{label}: area={area:.6} vs expected {exp_area:.6}"
    );
    // Verify BRep validity and closed shells.
    let ana = Analyzer::new(&res, true).unwrap();
    assert!(
        ana.is_valid_shape().unwrap(),
        "{label}: defeatured shape failed BRepCheck"
    );
    // Verify history tracks deleted faces.
    assert!(def.history().is_some(), "{label}: history missing");
    assert!(def.has_modified(), "{label}: expected has_modified()");
    for f in faces {
        assert!(
            def.is_deleted(f.as_shape()),
            "{label}: deleted face not marked deleted in history"
        );
    }
    res
}

#[test]
fn defeature_through_holes_and_partial_holes() {
    let block = box_corners(Pnt::new(0.0, 0.0, 0.0), Pnt::new(30.0, 10.0, 10.0));
    let h1 = cyl_z((7.0, 5.0, -1.0), 2.0, 12.0);
    let h2 = cyl_z((15.0, 5.0, -1.0), 2.0, 12.0);
    let h3 = cyl_z((23.0, 5.0, -1.0), 2.0, 12.0);
    let drilled = do_cut(&do_cut(&do_cut(&block, &h1), &h2), &h3);

    // Delete 1 of 3 holes -> 2 holes remain.
    let w1 = nearest_face(&drilled, Pnt::new(9.0, 5.0, 5.0));
    let exp_vol_2 = 3000.0 - 2.0 * PI * 4.0 * 10.0;
    let exp_area_2 = 2.0 * (300.0 + 300.0 + 100.0) - 4.0 * PI * 4.0 + 2.0 * (2.0 * PI * 2.0 * 10.0);
    run_defeature(
        &drilled,
        std::slice::from_ref(&w1),
        "delete_1_of_3_holes",
        exp_vol_2,
        exp_area_2,
    );

    // Delete all 3 holes -> clean 30x10x10 block.
    let w2 = nearest_face(&drilled, Pnt::new(17.0, 5.0, 5.0));
    let w3 = nearest_face(&drilled, Pnt::new(25.0, 5.0, 5.0));
    run_defeature(&drilled, &[w1, w2, w3], "delete_all_3_holes", 3000.0, 1400.0);
}

#[test]
fn defeature_countersink_and_blind_bore_bevel() {
    // Countersink deleted -> returns straight through-hole.
    let block = box_corners(Pnt::new(0.0, 0.0, 0.0), Pnt::new(20.0, 10.0, 10.0));
    let drilled = do_cut(&block, &cyl_z((10.0, 5.0, -1.0), 2.0, 12.0));
    let countersunk = do_cut(&drilled, &frustum_z((10.0, 5.0, 8.0), 2.0, 5.0, 3.0));
    let cone_face = nearest_face(&countersunk, Pnt::new(13.0, 5.0, 9.0));
    let exp_vol = 2000.0 - PI * 4.0 * 10.0;
    let exp_area = 1000.0 - 2.0 * PI * 4.0 + 2.0 * PI * 2.0 * 10.0;
    run_defeature(&countersunk, &[cone_face], "countersink_deleted", exp_vol, exp_area);

    // Blind bore floor bevel deleted -> returns sharp-bottomed blind bore.
    let cutter = do_fuse(
        &cyl_z((0.0, 0.0, 5.0), 4.0, 6.0),
        &frustum_z((0.0, 0.0, 4.0), 3.0, 4.0, 1.0),
    );
    let blk = box_corners(Pnt::new(-10.0, -10.0, 0.0), Pnt::new(10.0, 10.0, 10.0));
    let beveled = do_cut(&blk, &cutter);
    let bevel = nearest_face(&beveled, Pnt::new(0.0, -3.5, 4.5));
    let exp_bv = 4000.0 - PI * 16.0 * 6.0;
    let exp_ba = 1600.0 + 2.0 * PI * 4.0 * 6.0;
    run_defeature(&beveled, &[bevel], "blind_bore_floor_bevel_deleted", exp_bv, exp_ba);
}

#[test]
fn defeature_boss_and_bevels() {
    // Boss deleted -> returns flat disc.
    let plate = cyl_z((0.0, 0.0, -4.0), 8.0, 4.0);
    let boss = cyl_z((0.0, 0.0, 0.0), 3.0, 8.0);
    let solid = do_fuse(&plate, &boss);
    let side = nearest_face(&solid, Pnt::new(0.0, -3.0, 4.0));
    let top = nearest_face(&solid, Pnt::new(0.0, 0.0, 8.0));
    run_defeature(
        &solid,
        &[side, top],
        "boss_deleted",
        PI * 64.0 * 4.0,
        2.0 * PI * 64.0 + 2.0 * PI * 8.0 * 4.0,
    );

    // Block bevel deleted -> returns 20x10x10 block.
    let prof = polygon_face(
        &[
            Pnt::new(0.0, 0.0, 0.0),
            Pnt::new(20.0, 0.0, 0.0),
            Pnt::new(20.0, 0.0, 7.0),
            Pnt::new(17.0, 0.0, 10.0),
            Pnt::new(0.0, 0.0, 10.0),
        ],
        Dir::new(0.0, -1.0, 0.0).unwrap(),
    );
    let beveled = MakePrism::new(prof.as_shape(), &Vec3::new(0.0, 10.0, 0.0), false, true)
        .unwrap()
        .shape;
    let bevel = nearest_face(&beveled, Pnt::new(18.5, 5.0, 8.5));
    run_defeature(&beveled, &[bevel], "block_bevel_deleted", 2000.0, 1000.0);

    // Cylinder rim bevel deleted -> returns cylinder r=6, h=10.
    let cyl_bev = do_fuse(
        &cyl_z((0.0, 0.0, 0.0), 6.0, 8.0),
        &frustum_z((0.0, 0.0, 8.0), 6.0, 4.0, 2.0),
    );
    let c_bev = nearest_face(&cyl_bev, Pnt::new(0.0, -5.0, 9.0));
    run_defeature(
        &cyl_bev,
        &[c_bev],
        "cylinder_rim_bevel_deleted",
        PI * 36.0 * 10.0,
        2.0 * PI * 36.0 + 2.0 * PI * 6.0 * 10.0,
    );
}

#[test]
fn defeature_grooves_and_flats() {
    // Ball flat deleted -> exact full sphere r=10.
    let ball = sphere_at(Pnt::new(0.0, 0.0, 0.0), 10.0);
    let cut_ball = do_cut(
        &ball,
        &box_corners(Pnt::new(-12.0, -12.0, 6.0), Pnt::new(12.0, 12.0, 12.0)),
    );
    let flat = nearest_face(&cut_ball, Pnt::new(0.0, 0.0, 6.0));
    run_defeature(
        &cut_ball,
        &[flat],
        "ball_flat_deleted",
        (4.0 / 3.0) * PI * 1000.0,
        4.0 * PI * 100.0,
    );

    // Shaft two flats deleted -> exact cylinder r=5, h=20.
    let shaft = cyl_z((0.0, 0.0, 0.0), 5.0, 20.0);
    let s1 = do_cut(
        &shaft,
        &box_corners(Pnt::new(4.0, -6.0, -1.0), Pnt::new(6.0, 6.0, 21.0)),
    );
    let s2 = do_cut(
        &s1,
        &box_corners(Pnt::new(-6.0, -6.0, -1.0), Pnt::new(-4.0, 6.0, 21.0)),
    );
    let f1 = nearest_face(&s2, Pnt::new(4.0, 0.0, 10.0));
    let f2 = nearest_face(&s2, Pnt::new(-4.0, 0.0, 10.0));
    let exp_cyl_v = PI * 25.0 * 20.0;
    let exp_cyl_a = 2.0 * PI * 25.0 + 2.0 * PI * 5.0 * 20.0;
    run_defeature(&s2, &[f1, f2], "shaft_two_flats_deleted", exp_cyl_v, exp_cyl_a);

    // Shaft round torus groove deleted -> exact cylinder r=5, h=20.
    let ring = torus_z(Pnt::new(0.0, 0.0, 10.0), 5.0, 1.5);
    let grooved = do_cut(&shaft, &ring);
    let g_face = nearest_face(&grooved, Pnt::new(0.0, -3.5, 10.0));
    run_defeature(&grooved, &[g_face], "shaft_round_groove_deleted", exp_cyl_v, exp_cyl_a);

    // Shaft V-groove deleted -> exact cylinder r=5, h=20.
    let lower = do_cut(
        &cyl_z((0.0, 0.0, 7.0), 7.0, 3.0),
        &frustum_z((0.0, 0.0, 7.0), 6.0, 3.0, 3.0),
    );
    let upper = do_cut(
        &cyl_z((0.0, 0.0, 10.0), 7.0, 3.0),
        &frustum_z((0.0, 0.0, 10.0), 3.0, 6.0, 3.0),
    );
    let v_grooved = do_cut(&do_cut(&shaft, &lower), &upper);
    let vf1 = nearest_face(&v_grooved, Pnt::new(0.0, -4.0, 9.0));
    let vf2 = nearest_face(&v_grooved, Pnt::new(0.0, -4.0, 11.0));
    run_defeature(&v_grooved, &[vf1, vf2], "shaft_v_groove_deleted", exp_cyl_v, exp_cyl_a);

    // Tube bore ring groove deleted -> exact hollow tube R=10, r=4, h=20.
    let tube = do_cut(
        &cyl_z((0.0, 0.0, 0.0), 10.0, 20.0),
        &cyl_z((0.0, 0.0, -1.0), 4.0, 22.0),
    );
    let t_grooved = do_cut(&tube, &cyl_z((0.0, 0.0, 8.0), 6.0, 4.0));
    let tf1 = nearest_face(&t_grooved, Pnt::new(0.0, -6.0, 10.0));
    let tf2 = nearest_face(&t_grooved, Pnt::new(0.0, -5.0, 8.0));
    let tf3 = nearest_face(&t_grooved, Pnt::new(0.0, -5.0, 12.0));
    let exp_tube_v = PI * (100.0 - 16.0) * 20.0;
    let exp_tube_a = 2.0 * PI * (100.0 - 16.0) + 2.0 * PI * (10.0 + 4.0) * 20.0;
    run_defeature(
        &t_grooved,
        &[tf1, tf2, tf3],
        "tube_bore_ring_groove_deleted",
        exp_tube_v,
        exp_tube_a,
    );
}

#[test]
fn defeature_slots_keyways_and_revolved_rounds() {
    // Open keyway on shaft deleted -> exact cylinder r=5, h=20.
    let body = do_cut(
        &cyl_z((0.0, 0.0, 0.0), 5.0, 20.0),
        &box_corners(Pnt::new(-1.0, -6.0, 8.0), Pnt::new(1.0, -3.0, 21.0)),
    );
    let k_faces: Vec<Face> = [
        Pnt::new(0.0, -3.0, 15.0),
        Pnt::new(1.0, -4.0, 15.0),
        Pnt::new(-1.0, -4.0, 15.0),
        Pnt::new(0.0, -4.0, 8.0),
    ]
    .into_iter()
    .map(|p| nearest_face(&body, p))
    .collect();
    run_defeature(
        &body,
        &k_faces,
        "shaft_open_keyway_deleted",
        PI * 25.0 * 20.0,
        2.0 * PI * 25.0 + 2.0 * PI * 5.0 * 20.0,
    );

    // Side notch deleted -> exact 20x10x10 block.
    let block = box_corners(Pnt::new(0.0, 0.0, 0.0), Pnt::new(20.0, 10.0, 10.0));
    let notched = do_cut(&block, &cyl_z((10.0, 0.0, -1.0), 3.0, 12.0));
    let n_wall = nearest_face(&notched, Pnt::new(10.0, 3.0, 5.0));
    run_defeature(&notched, &[n_wall], "side_notch_deleted", 2000.0, 1000.0);

    // Half-torus with both rims rounded deleted -> exact half-torus (R=6, r=2, z>=0).
    let rc_out = 6.0 + SQRT_2;
    let rc_in = 6.0 - SQRT_2;
    let rt_out = 6.0 + (4.0 / 3.0) * SQRT_2;
    let rt_in = 6.0 - (4.0 / 3.0) * SQRT_2;
    let zt = 2.0 / 3.0;
    let ht = revolve_meridian(
        &[
            MeridianSeg::Line((rc_in, 0.0), (rc_out, 0.0)),
            MeridianSeg::Arc {
                center: (rc_out, 0.5),
                radius: 0.5,
                start: (rc_out, 0.0),
                end: (rt_out, zt),
                ccw: true,
            },
            MeridianSeg::Arc {
                center: (6.0, 0.0),
                radius: 2.0,
                start: (rt_out, zt),
                end: (rt_in, zt),
                ccw: true,
            },
            MeridianSeg::Arc {
                center: (rc_in, 0.5),
                radius: 0.5,
                start: (rt_in, zt),
                end: (rc_in, 0.0),
                ccw: true,
            },
        ],
        TAU,
    );
    let rf1 = nearest_face(&ht, Pnt::new(0.0, -7.794515558701765, 0.1753919415842729));
    let rf2 = nearest_face(&ht, Pnt::new(0.0, -4.205484441298235, 0.1753919415842729));
    let exp_ht_v = PI * PI * 6.0 * 4.0; // half of 2 * pi^2 * R * r^2
    let exp_ht_a = 2.0 * PI * PI * 6.0 * 2.0 + PI * (64.0 - 16.0);
    run_defeature(&ht, &[rf1, rf2], "half_torus_both_rims_rounds_deleted", exp_ht_v, exp_ht_a);

    // Ball-on-plate concave root round deleted -> plate + sphere fused cleanly.
    let bop = revolve_meridian(
        &[
            MeridianSeg::Line((0.0, -2.0), (8.0, -2.0)),
            MeridianSeg::Line((8.0, -2.0), (8.0, 0.0)),
            MeridianSeg::Line((8.0, 0.0), (4.0, 0.0)),
            MeridianSeg::Arc {
                center: (4.0, 1.0),
                radius: 1.0,
                start: (4.0, 0.0),
                end: (3.0, 1.0),
                ccw: false,
            },
            MeridianSeg::Arc {
                center: (0.0, 1.0),
                radius: 3.0,
                start: (3.0, 1.0),
                end: (0.0, 4.0),
                ccw: true,
            },
            MeridianSeg::Line((0.0, 4.0), (0.0, -2.0)),
        ],
        TAU,
    );
    let root_round = nearest_face(&bop, Pnt::new(0.0, -3.2393960073426595, 0.3507838831685456));
    let exact_ref = do_fuse(
        &cyl_z((0.0, 0.0, -2.0), 8.0, 2.0),
        &sphere_at(Pnt::new(0.0, 0.0, 1.0), 3.0),
    );
    let exp_bop_v = volume_properties(&exact_ref, false, false).unwrap().mass();
    let exp_bop_a = surface_properties(&exact_ref, false).unwrap().mass();
    run_defeature(
        &bop,
        &[root_round],
        "ball_on_plate_root_round_deleted",
        exp_bop_v,
        exp_bop_a,
    );
}

#[test]
fn defeature_compound_and_remove_features_api() {
    let b1 = do_cut(
        &box_corners(Pnt::new(0.0, 0.0, 0.0), Pnt::new(10.0, 10.0, 10.0)),
        &cyl_z((5.0, 5.0, -1.0), 2.0, 12.0),
    );
    let b2 = box_corners(Pnt::new(20.0, 0.0, 0.0), Pnt::new(30.0, 10.0, 10.0));
    let bb = BRepBuilder;
    let comp = bb.make_compound().into_shape();
    bb.add(&comp, &b1).unwrap();
    bb.add(&comp, &b2).unwrap();

    let hole_wall = nearest_face(&b1, Pnt::new(7.0, 5.0, 5.0));
    let mut rf = RemoveFeatures::new();
    rf.set_shape(comp);
    rf.add_face_to_remove(hole_wall.clone());
    rf.perform();
    assert!(!rf.has_errors(), "RemoveFeatures failed: {:?}", rf.report());
    let vol = volume_properties(rf.shape(), false, false).unwrap().mass();
    assert!((vol - 2000.0).abs() < 1e-2, "compound vol={vol} vs 2000.0");
    assert!(rf.is_deleted(hole_wall.as_shape()));
}

#[test]
fn defeature_l_block_slots_frustum_and_partial_torus_round() {
    // L-block step deleted -> simple rectangular block 20x10x10.
    let l_prof = polygon_face(
        &[
            Pnt::new(0.0, 0.0, 0.0),
            Pnt::new(20.0, 0.0, 0.0),
            Pnt::new(20.0, 0.0, 10.0),
            Pnt::new(10.0, 0.0, 10.0),
            Pnt::new(10.0, 0.0, 18.0),
            Pnt::new(0.0, 0.0, 18.0),
        ],
        Dir::new(0.0, -1.0, 0.0).unwrap(),
    );
    let l_block = MakePrism::new(l_prof.as_shape(), &Vec3::new(0.0, 10.0, 0.0), false, true)
        .unwrap()
        .shape;
    let step_wall = nearest_face(&l_block, Pnt::new(10.0, 5.0, 14.0));
    let step_top = nearest_face(&l_block, Pnt::new(5.0, 5.0, 18.0));
    run_defeature(&l_block, &[step_wall, step_top], "l_block_step_deleted", 2000.0, 1000.0);

    // L-block with concave inside round (extruded quarter-circle arc) deleted -> exact L-block.
    let dir_neg_y = Dir::new(0.0, -1.0, 0.0).unwrap();
    let dir_pos_y = Dir::new(0.0, 1.0, 0.0).unwrap();
    let e0 = MakeEdge::from_points(&Pnt::new(0.0, 0.0, 0.0), &Pnt::new(20.0, 0.0, 0.0))
        .unwrap()
        .edge()
        .unwrap()
        .clone();
    let e1 = MakeEdge::from_points(&Pnt::new(20.0, 0.0, 0.0), &Pnt::new(20.0, 0.0, 10.0))
        .unwrap()
        .edge()
        .unwrap()
        .clone();
    let e2 = MakeEdge::from_points(&Pnt::new(20.0, 0.0, 10.0), &Pnt::new(12.0, 0.0, 10.0))
        .unwrap()
        .edge()
        .unwrap()
        .clone();
    // Concave quarter-circle center (12, 0, 12), radius 2, from (12, 0, 10) to (10, 0, 12).
    let arc_ax = Ax2::new(Pnt::new(12.0, 0.0, 12.0), dir_pos_y, Dir::DX).unwrap();
    let arc_c = Arc::new(Curve::Circle(Circle::new(arc_ax, 2.0).unwrap()));
    let e3 = MakeEdge::curve_params(&arc_c, PI * 0.5, PI)
        .unwrap()
        .edge()
        .unwrap()
        .clone();
    let e4 = MakeEdge::from_points(&Pnt::new(10.0, 0.0, 12.0), &Pnt::new(10.0, 0.0, 18.0))
        .unwrap()
        .edge()
        .unwrap()
        .clone();
    let e5 = MakeEdge::from_points(&Pnt::new(10.0, 0.0, 18.0), &Pnt::new(0.0, 0.0, 18.0))
        .unwrap()
        .edge()
        .unwrap()
        .clone();
    let e6 = MakeEdge::from_points(&Pnt::new(0.0, 0.0, 18.0), &Pnt::new(0.0, 0.0, 0.0))
        .unwrap()
        .edge()
        .unwrap()
        .clone();
    let w_l = MakeWire::from_edges(&[e0, e1, e2, e3, e4, e5, e6])
        .unwrap()
        .wire()
        .unwrap()
        .clone();
    let pl_y = Arc::new(Surface::Plane(Plane::new(
        Ax3::new(Pnt::new(0.0, 0.0, 0.0), dir_neg_y, Dir::DX).unwrap(),
    )));
    let f_l = MakeFace::surface_wire(&pl_y, &w_l, true)
        .unwrap()
        .face_result()
        .unwrap()
        .clone();
    let l_rounded = MakePrism::new(f_l.as_shape(), &Vec3::new(0.0, 10.0, 0.0), false, true)
        .unwrap()
        .shape;
    let in_round = nearest_face(&l_rounded, Pnt::new(12.0 - SQRT_2, 5.0, 12.0 - SQRT_2));
    let exp_l_v = volume_properties(&l_block, false, false).unwrap().mass();
    let exp_l_a = surface_properties(&l_block, false).unwrap().mass();
    run_defeature(&l_rounded, &[in_round], "l_block_inside_round_deleted", exp_l_v, exp_l_a);

    // Open slot deleted -> exact 20x10x10 block.
    let block = box_corners(Pnt::new(0.0, 0.0, 0.0), Pnt::new(20.0, 10.0, 10.0));
    let slotted = do_cut(
        &block,
        &box_corners(Pnt::new(8.0, -1.0, 6.0), Pnt::new(12.0, 11.0, 11.0)),
    );
    let s_faces: Vec<Face> = [
        Pnt::new(10.0, 5.0, 6.0),
        Pnt::new(8.0, 5.0, 8.0),
        Pnt::new(12.0, 5.0, 8.0),
    ]
    .into_iter()
    .map(|p| nearest_face(&slotted, p))
    .collect();
    run_defeature(&slotted, &s_faces, "open_slot_deleted", 2000.0, 1000.0);

    // Hub keyway deleted -> exact hollow hub R=10, r=4, h=20.
    let hub = do_cut(
        &cyl_z((0.0, 0.0, 0.0), 10.0, 20.0),
        &cyl_z((0.0, 0.0, -1.0), 4.0, 22.0),
    );
    let keyed = do_cut(
        &hub,
        &box_corners(Pnt::new(-1.0, -5.0, -1.0), Pnt::new(1.0, 0.0, 21.0)),
    );
    let hk_faces: Vec<Face> = [
        Pnt::new(0.0, -5.0, 10.0),
        Pnt::new(1.0, -4.5, 10.0),
        Pnt::new(-1.0, -4.5, 10.0),
    ]
    .into_iter()
    .map(|p| nearest_face(&keyed, p))
    .collect();
    let exp_hub_v = volume_properties(&hub, false, false).unwrap().mass();
    let exp_hub_a = surface_properties(&hub, false).unwrap().mass();
    run_defeature(&keyed, &hk_faces, "hub_keyway_deleted", exp_hub_v, exp_hub_a);

    // Frustum ring groove deleted -> exact frustum r1=8, r2=4, h=20.
    let frustum = frustum_z((0.0, 0.0, 0.0), 8.0, 4.0, 20.0);
    let ring = do_cut(
        &cyl_z((0.0, 0.0, 8.0), 10.0, 4.0),
        &cyl_z((0.0, 0.0, 7.0), 4.0, 6.0),
    );
    let f_grooved = do_cut(&frustum, &ring);
    let fg_faces: Vec<Face> = [
        Pnt::new(0.0, -4.0, 10.0),
        Pnt::new(0.0, -5.0, 8.0),
        Pnt::new(0.0, -4.5, 12.0),
    ]
    .into_iter()
    .map(|p| nearest_face(&f_grooved, p))
    .collect();
    let exp_fr_v = volume_properties(&frustum, false, false).unwrap().mass();
    let exp_fr_a = surface_properties(&frustum, false).unwrap().mass();
    run_defeature(&f_grooved, &fg_faces, "frustum_ring_groove_deleted", exp_fr_v, exp_fr_a);

    // Half-torus outer rim round deleted (inner rim round preserved!).
    let rc_out = 6.0 + SQRT_2;
    let rc_in = 6.0 - SQRT_2;
    let rt_out = 6.0 + (4.0 / 3.0) * SQRT_2;
    let rt_in = 6.0 - (4.0 / 3.0) * SQRT_2;
    let zt = 2.0 / 3.0;
    let ht_both = revolve_meridian(
        &[
            MeridianSeg::Line((rc_in, 0.0), (rc_out, 0.0)),
            MeridianSeg::Arc {
                center: (rc_out, 0.5),
                radius: 0.5,
                start: (rc_out, 0.0),
                end: (rt_out, zt),
                ccw: true,
            },
            MeridianSeg::Arc {
                center: (6.0, 0.0),
                radius: 2.0,
                start: (rt_out, zt),
                end: (rt_in, zt),
                ccw: true,
            },
            MeridianSeg::Arc {
                center: (rc_in, 0.5),
                radius: 0.5,
                start: (rt_in, zt),
                end: (rc_in, 0.0),
                ccw: true,
            },
        ],
        TAU,
    );
    let ht_inner_only = revolve_meridian(
        &[
            MeridianSeg::Line((rc_in, 0.0), (8.0, 0.0)),
            MeridianSeg::Arc {
                center: (6.0, 0.0),
                radius: 2.0,
                start: (8.0, 0.0),
                end: (rt_in, zt),
                ccw: true,
            },
            MeridianSeg::Arc {
                center: (rc_in, 0.5),
                radius: 0.5,
                start: (rt_in, zt),
                end: (rc_in, 0.0),
                ccw: true,
            },
        ],
        TAU,
    );
    let outer_round = nearest_face(
        &ht_both,
        Pnt::new(0.0, -7.794515558701765, 0.1753919415842729),
    );
    let exp_ht_in_v = volume_properties(&ht_inner_only, false, false).unwrap().mass();
    let exp_ht_in_a = surface_properties(&ht_inner_only, false).unwrap().mass();
    run_defeature(
        &ht_both,
        &[outer_round],
        "half_torus_outer_rim_round_deleted",
        exp_ht_in_v,
        exp_ht_in_a,
    );

    // No-op & null-shape error handling.
    let mut noop = Defeaturing::new();
    noop.set_shape(block.clone());
    noop.build();
    assert!(noop.is_done());
    assert!(!noop.has_modified());

    let mut bad = Defeaturing::new();
    bad.build();
    assert!(!bad.is_done());
    assert!(bad.has_errors());
}

#[test]
fn defeature_radial_boss_across_both_torus_seams() {
    // A boss on the outer equator of a ring torus, straddling its longitudinal seam (the +x
    // half of the xz plane) and its tube seam (the outer equator). Once the boss's wall and end
    // are deleted, every kept face lies on the one torus: the healed solid is the whole torus.
    let (big, small) = (15.0, 4.0);
    let ring = torus_z(Pnt::new(0.0, 0.0, 0.0), big, small);
    let boss = MakeOneAxis::cylinder_axes(
        Ax2::from_pnt_dir(Pnt::new(big, 0.0, 0.0), Dir::DX),
        2.0,
        9.0,
    )
    .solid()
    .unwrap()
    .into();
    let mut fuse = Fuse::new(ring, boss);
    fuse.build();
    assert!(fuse.is_done());
    let part = fuse.shape().clone();
    let mut faces = Vec::new();
    let mut ex = Explorer::find(&part, ShapeEnum::Face);
    while ex.more() {
        let f = to_face(ex.current()).unwrap();
        if matches!(
            bt::surface(&f).0.as_deref(),
            Some(Surface::Cylinder(_)) | Some(Surface::Plane(_))
        ) {
            faces.push(f);
        }
        ex.next();
    }
    assert_eq!(faces.len(), 2);

    let mut def = Defeaturing::new();
    def.set_shape(part);
    def.add_faces_to_remove(faces);
    def.set_run_parallel(false);
    def.build();
    assert!(
        def.is_done(),
        "defeaturing failed: {:?}",
        def.report().errors()
    );
    let v = volume_properties(def.shape(), false, false).unwrap().mass();
    let a = surface_properties(def.shape(), false).unwrap().mass();
    let (ev, ea) = (
        2.0 * PI * PI * big * small * small,
        4.0 * PI * PI * big * small,
    );
    assert!((v - ev).abs() < 1e-9 * ev, "volume {v} against {ev}");
    assert!((a - ea).abs() < 1e-9 * ea, "area {a} against {ea}");
    assert!(Analyzer::new(def.shape(), true)
        .unwrap()
        .is_valid_shape()
        .unwrap());
}

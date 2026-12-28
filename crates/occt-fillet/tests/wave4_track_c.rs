//! Wave 4 Track C regression tests covering:
//! 1. Leaning-wall crease fillets (`corner_network` canal seed/walk-to-arc on tight crease ellipses).
//! 2. Wider upright crease fillet into earlier floor rounds (smooth C1 S-curve transition, zero cliff).
//! 3. Crowned bar on a hub side rounds wider than the end torus (`rb > ra`) and at the exact limit (`rb == ra`).
//! 4. Drafted box closed rim filleted at the corner radius (`apply_closed_rim_at_corner_radius_direct`).

use std::f64::consts::PI;
use std::sync::Arc;

use occt_bop::{Common, Cut, Fuse};
use occt_brepbuilder::{MakeEdge, MakeFace, MakeVertex, MakeWire};
use occt_check::Analyzer;
use occt_extrema2::brep_extrema::DistShapeShape;
use occt_extrema2::gen_ext_ps::{ExtAlgo, ExtFlag};
use occt_fillet::MakeFillet;
use occt_geom::{Circle, Curve, Line, Plane, Surface};
use occt_gp::{Ax2, Dir, Pln, Pnt, Vec3};
use occt_gprop::brep_gprop;
use occt_prim::api::{MakeBox, MakeOneAxis};
use occt_prim::prism::MakePrism;
use occt_topo::brep::tool as bt;
use occt_topo::{Edge, Explorer, Shape, ShapeEnum};

fn find_edge(s: &Shape, p: [f64; 3]) -> Edge {
    let v = MakeVertex::new(&Pnt::new(p[0], p[1], p[2])).into_shape();
    let mut best: Option<(f64, Edge)> = None;
    let mut ex = Explorer::find(s, ShapeEnum::Edge);
    while ex.more() {
        let e = Edge::from_shape_unchecked(ex.current().clone());
        ex.next();
        if bt::degenerated(&e) {
            continue;
        }
        if let Ok(d) = DistShapeShape::new(e.as_shape(), &v, ExtFlag::Min, ExtAlgo::Grad, 1) {
            if let Ok(val) = d.value() {
                if best.as_ref().is_none_or(|(bd, _)| val < *bd) {
                    best = Some((val, e));
                }
            }
        }
    }
    let (d, e) = best.unwrap();
    assert!(d < 1e-4, "no edge near {p:?}: best d={d}");
    e
}

fn assert_valid_solid(label: &str, s: &Shape) {
    let an = Analyzer::new(s, false).unwrap();
    assert!(an.is_valid_shape().unwrap(), "{label}: BRepCheck failed");
    let (gp, _) = brep_gprop::volume_properties_full(s, 1e-7, false).unwrap();
    assert!(gp.mass() > 1.0, "{label}: degenerate volume {}", gp.mass());
}

#[test]
fn leaning_wall_crease_fillets_converge() {
    for &(s_sign, rr) in &[(1.0_f64, 1.0), (1.0, 1.5), (-1.0, 1.0), (-1.0, 1.5)] {
        let th = 6.0_f64.to_radians();
        let (sn, cs) = (s_sign * th.sin(), th.cos());
        let block = MakeBox::from_pnt(&Pnt::new(-4.0, -4.0, -4.0), 24.0, 24.0, 14.0)
            .solid()
            .unwrap()
            .into_shape();
        let ax_rot = Ax2::new(
            Pnt::new(-s_sign * 10.0 * th.sin(), 0.0, -10.0 * cs),
            Dir::new(sn, 0.0, cs).unwrap(),
            Dir::new(cs, 0.0, -sn).unwrap(),
        )
        .unwrap();
        let rot_box = MakeBox::from_axes(ax_rot, 60.0, 60.0, 60.0)
            .solid()
            .unwrap()
            .into_shape();
        let cut_box = MakeBox::from_pnt(&Pnt::new(-10.0, 0.0, 0.0), 34.0, 24.0, 14.0)
            .solid()
            .unwrap()
            .into_shape();
        let mut inter = Common::new(rot_box, cut_box);
        inter.build();
        let mut diff = Cut::new(block, inter.shape().clone());
        diff.build();
        let room = diff.shape().clone();

        let e1 = find_edge(&room, [10.0, 0.0, 0.0]);
        let e2 = find_edge(&room, [0.0, 10.0, 0.0]);
        let mut mf1 = MakeFillet::new(room);
        mf1.add_radius(2.0, &e1);
        mf1.add_radius(2.0, &e2);
        mf1.build();
        assert!(mf1.is_done(), "floor fillet failed for s={s_sign}");
        let r1 = mf1.shape().unwrap().clone();

        let z = 6.0;
        let eu = find_edge(&r1, [s_sign * z * th.tan(), 0.0, z]);
        let mut mf2 = MakeFillet::new(r1);
        mf2.add_radius(rr, &eu);
        mf2.build();
        assert!(
            mf2.is_done(),
            "leaning wall upright fillet failed for s={s_sign}, rr={rr}: {:?}",
            mf2.last_error()
        );
        assert_valid_solid(&format!("leaning s={s_sign} rr={rr}"), mf2.shape().unwrap());
    }
}

#[test]
fn wider_concave_crease_smooth_transition_is_valid() {
    let block = MakeBox::from_pnt(&Pnt::new(-4.0, -4.0, -4.0), 24.0, 24.0, 14.0)
        .solid()
        .unwrap()
        .into_shape();
    let cutout = MakeBox::from_pnt(&Pnt::new(0.0, 0.0, 0.0), 24.0, 24.0, 14.0)
        .solid()
        .unwrap()
        .into_shape();
    let mut diff = Cut::new(block, cutout);
    diff.build();
    let room = diff.shape().clone();

    let e1 = find_edge(&room, [10.0, 0.0, 0.0]);
    let e2 = find_edge(&room, [0.0, 10.0, 0.0]);
    let mut mf1 = MakeFillet::new(room);
    mf1.add_radius(2.0, &e1);
    mf1.add_radius(2.0, &e2);
    mf1.build();
    assert!(mf1.is_done());
    let r1 = mf1.shape().unwrap().clone();

    let eu = find_edge(&r1, [0.0, 0.0, 5.0]);
    let mut mf2 = MakeFillet::new(r1);
    mf2.add_radius(2.3117, &eu);
    mf2.build();
    assert!(mf2.is_done(), "wider crease failed: {:?}", mf2.last_error());
    assert_valid_solid("wider concave crease", mf2.shape().unwrap());
}

#[test]
fn crowned_bar_side_rounds_wider_and_at_limit() {
    let z_e = 2.5 + (3.0_f64 * 3.0 - 1.5 * 1.5).sqrt();
    let p0 = Pnt::new(0.0, -1.5, 0.0);
    let p1 = Pnt::new(0.0, 1.5, 0.0);
    let p3 = Pnt::new(0.0, -1.5, z_e);
    let ax_c = Ax2::new(
        Pnt::new(0.0, 0.0, 2.5),
        Dir::new(1.0, 0.0, 0.0).unwrap(),
        Dir::new(0.0, 1.0, 0.0).unwrap(),
    )
    .unwrap();
    let circ = Arc::new(Curve::Circle(Circle::new(ax_c, 3.0).unwrap()));
    let a0 = (z_e - 2.5).atan2(1.5);
    let a1 = (z_e - 2.5).atan2(-1.5);
    let l0 = Arc::new(Curve::Line(Line::from_pnt_dir(p0, Dir::DY)));
    let l1 = Arc::new(Curve::Line(Line::from_pnt_dir(p1, Dir::DZ)));
    let l3 = Arc::new(Curve::Line(Line::from_pnt_dir(p3, Dir::DZ.reversed())));
    let e0 = MakeEdge::curve_params(&l0, 0.0, 3.0).unwrap().edge().unwrap().clone();
    let e1 = MakeEdge::curve_params(&l1, 0.0, z_e).unwrap().edge().unwrap().clone();
    let e2 = MakeEdge::curve_params(&circ, a0, a1).unwrap().edge().unwrap().clone();
    let e3 = MakeEdge::curve_params(&l3, 0.0, z_e).unwrap().edge().unwrap().clone();
    let w = MakeWire::from_edges(&[e0, e1, e2, e3]).unwrap().wire().unwrap().clone();
    let pln = Arc::new(Surface::Plane(Plane::from_pln(&Pln::from_pnt_dir(Pnt::new(0.0, 0.0, 0.0), Dir::DX))));
    let f = MakeFace::surface_wire(&pln, &w, false).unwrap().face_result().unwrap().clone();
    let bar = MakePrism::new(f.as_shape(), &Vec3::new(14.0, 0.0, 0.0), true, true)
        .unwrap()
        .shape
        .clone();
    let hub = MakeOneAxis::cylinder(4.0, 3.0).solid().unwrap().clone().into_shape();
    let mut u = Fuse::new(bar, hub);
    u.build();
    let base = u.shape().clone();

    let cx = (16.0_f64 - 2.25).sqrt();
    let ew1 = find_edge(&base, [cx, 1.5, 1.5]);
    let ew2 = find_edge(&base, [cx, -1.5, 1.5]);
    let mut mf1 = MakeFillet::new(base);
    mf1.add_radius(0.8, &ew1);
    mf1.add_radius(0.8, &ew2);
    mf1.build();
    assert!(mf1.is_done());
    let s1 = mf1.shape().unwrap().clone();

    let ee = find_edge(&s1, [14.0, 0.0, 5.5]);
    let mut mf2 = MakeFillet::new(s1);
    mf2.add_radius(0.8, &ee);
    mf2.build();
    assert!(mf2.is_done());
    let s2 = mf2.shape().unwrap().clone();

    for &rb in &[0.8, 0.8 * (1.0 + 1e-5), 1.05] {
        let es1 = find_edge(&s2, [8.0, 1.5, z_e]);
        let es2 = find_edge(&s2, [8.0, -1.5, z_e]);
        let mut mf3 = MakeFillet::new(s2.clone());
        mf3.add_radius(rb, &es1);
        mf3.add_radius(rb, &es2);
        mf3.build();
        assert!(mf3.is_done(), "crowned bar side round rb={rb} failed: {:?}", mf3.last_error());
        assert_valid_solid(&format!("crowned bar rb={rb}"), mf3.shape().unwrap());
    }
}

#[test]
fn drafted_box_rim_at_corner_radius() {
    // Drafted frustum-like box with 5-degree inward wall tilt on +X, vertical corners rounded at
    // r=2.0, then top rim filleted at the exact same radius r=2.0.
    let h = 12.0_f64;
    let ang = 5.0_f64.to_radians();
    let d = h * ang.tan();
    let r = 2.0_f64;
    let bx = MakeBox::from_pnt(&Pnt::new(-10.0, -10.0, 0.0), 20.0, 20.0, h)
        .solid()
        .unwrap()
        .into_shape();
    // Tilt the +X wall inward by 5 degrees: plane passing through (10, 0, 0) with outward normal
    // (cos(5°), 0, sin(5°)), removing the half-space (x - 10)*cos + z*sin > 0.
    let (sn, cs) = ang.sin_cos();
    let ax_cut = Ax2::new(
        Pnt::new(10.0, 20.0, 0.0),
        Dir::new(cs, 0.0, sn).unwrap(),
        Dir::new(-sn, 0.0, cs).unwrap(),
    )
    .unwrap();
    // In MakeBox::from_axes(ax, dx, dy, dz): local X = (-sn, 0, cs) (up along the tilted wall),
    // local Y = (0, 1, 0), local Z = (cs, 0, sn) (outward past the wall).
    let cutter = MakeBox::from_axes(ax_cut, 20.0, 40.0, 20.0)
        .solid()
        .unwrap()
        .into_shape();
    let mut cut = Cut::new(bx, cutter);
    cut.build();
    let drafted = cut.shape().clone();

    let mut mf1 = MakeFillet::new(drafted.clone());
    for pt in [
        [-10.0, -10.0, 6.0],
        [-10.0, 10.0, 6.0],
        [10.0 - 0.5 * d, -10.0, 6.0],
        [10.0 - 0.5 * d, 10.0, 6.0],
    ] {
        let e = find_edge(&drafted, pt);
        mf1.add_radius(r, &e);
    }
    mf1.build();
    assert!(mf1.is_done(), "vertical corner fillets failed: {:?}", mf1.last_error());
    let s1 = mf1.shape().unwrap().clone();

    let top_e = find_edge(&s1, [0.0, 10.0, h]);
    let mut mf2 = MakeFillet::new(s1);
    mf2.add_radius(r, &top_e);
    mf2.build();
    assert!(
        mf2.is_done(),
        "drafted box rim at corner radius failed: {:?}",
        mf2.last_error()
    );
    assert_valid_solid("drafted box rim at corner radius", mf2.shape().unwrap());
    let _ = PI;
}

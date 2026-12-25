//! Tests for exact planar-polyline sweeps of an upright ball-end mill through `sweep_cut_general`.

use occt_brepbuilder::{MakeEdge, MakeFace, MakeWire};
use occt_brepbuilder2::modifier::Transform;
use occt_check::Analyzer;
use occt_geom::{BSplineCurve, Circle, Curve, HCurve, HSurface, Plane, Surface};
use occt_gp::{gp, Ax2, Ax3, Dir, Pnt, Trsf, Vec3, D};
use occt_gprop::{surface_properties_eps, volume_properties_eps};
use occt_prim::api::MakeBox;
use occt_prim::revol::MakeRevol;
use occt_solidsweep::{sweep_cut_general, sweep_solid, Motion, PathMotion, PathOrientation};
use occt_topo::{Edge, Shape};
use std::f64::consts::{FRAC_1_SQRT_2, PI, TAU};
use std::sync::Arc;

fn arc_edge(p1: Pnt, p2: Pnt, p3: Pnt) -> Edge {
    let a = Vec3::from_points(&p1, &p2);
    let b = Vec3::from_points(&p1, &p3);
    let cross = a.crossed(&b);
    let denom = 2.0 * cross.square_magnitude();
    let u = b
        .crossed(&cross)
        .multiplied(a.square_magnitude())
        .added(&cross.crossed(&a).multiplied(b.square_magnitude()))
        .divided(denom);
    let center = p1.translated(&u);
    let r = center.distance(&p1);
    let normal = Dir::from_vec(cross).unwrap();
    let vx = Dir::from_vec(Vec3::from_points(&center, &p1)).unwrap();
    let ax2 = Ax2::new(center, normal, vx).unwrap();
    let v3 = Vec3::from_points(&center, &p3);
    let cx = v3.dot(&Vec3::from_dir(ax2.x_direction()));
    let cy = v3.dot(&Vec3::from_dir(ax2.y_direction()));
    let mut ang = cy.atan2(cx);
    if ang <= 0.0 {
        ang += TAU;
    }
    let circ: HCurve = Arc::new(Curve::Circle(Circle::new(ax2, r).unwrap()));
    MakeEdge::curve_params(&circ, 0.0, ang).unwrap().edge().unwrap().clone()
}

fn ball_mill(radius: f64, length: f64, tip: Pnt) -> Shape {
    let mid = (radius * FRAC_1_SQRT_2, radius - radius * FRAC_1_SQRT_2);
    let pts = [(0.0, 0.0), (radius, radius), (radius, length), (0.0, length)];
    let mut edges = Vec::new();
    for k in 0..4 {
        let a = Pnt::new(pts[k].0, 0.0, pts[k].1);
        let b = Pnt::new(pts[(k + 1) % 4].0, 0.0, pts[(k + 1) % 4].1);
        if k == 0 {
            edges.push(arc_edge(a, Pnt::new(mid.0, 0.0, mid.1), b));
        } else {
            edges.push(MakeEdge::from_points(&a, &b).unwrap().edge().unwrap().clone());
        }
    }
    let wire = MakeWire::from_edges(&edges).unwrap().wire().unwrap().clone();
    let xz: HSurface = Arc::new(Surface::Plane(Plane::new(Ax3::from_pnt_d_d(
        gp::ORIGIN,
        D::NY,
        D::X,
    ))));
    let face = MakeFace::surface_wire(&xz, &wire, true).unwrap().face_result().unwrap().clone();
    let mill = MakeRevol::full(face.as_shape(), &gp::OZ, true).unwrap().shape().clone();
    let mut t = Trsf::new();
    t.set_translation(&Vec3::new(tip.x(), tip.y(), tip.z()));
    Transform::new(&mill, &t, true).unwrap().shape().unwrap().clone()
}

fn polyline_motion(pts: &[Pnt]) -> PathMotion {
    let n = pts.len();
    let knots: Vec<f64> = (0..n).map(|i| i as f64).collect();
    let mut mults = vec![1i32; n];
    mults[0] = 2;
    mults[n - 1] = 2;
    let bsp = BSplineCurve::new(pts.to_vec(), knots, mults, 1, false).unwrap();
    PathMotion::new(Arc::new(Curve::BSpline(bsp)), PathOrientation::Fixed)
}

#[test]
fn ball_mill_convex_and_concave_polyline_matches_sequential_slides() {
    let plate = MakeBox::from_corners(&Pnt::new(0.0, 0.0, -20.0), &Pnt::new(40.0, 20.0, 0.0))
        .solid()
        .unwrap()
        .into_shape();
    // Zigzag up-down-up in z along y = 10: tests both concave (hill) and convex (trough) corners.
    let pts = vec![
        Pnt::new(-5.0, 10.0, -5.0),
        Pnt::new(10.0, 10.0, -2.5),
        Pnt::new(25.0, 10.0, -7.5),
        Pnt::new(45.0, 10.0, -4.0),
    ];
    let motion = polyline_motion(&pts);
    let mill0 = ball_mill(3.0, 30.0, pts[0]);
    let fast = sweep_cut_general(&plate, &mill0, &motion, 0.0, (pts.len() - 1) as f64).unwrap();
    assert!(Analyzer::new(&fast, true).unwrap().is_valid_shape().unwrap());

    // Reference: cut each straight slide individually via sweep_solid + Cut.
    let mut ref_plate = plate.clone();
    for w in pts.windows(2) {
        let m = ball_mill(3.0, 30.0, w[0]);
        let d = Vec3::from_points(&w[0], &w[1]);
        let s = sweep_solid(&m, &Motion::slide(d), 0.0, 1.0).unwrap();
        ref_plate = occt_bop::Cut::new(ref_plate, s).shape().clone();
    }

    let v_fast = volume_properties_eps(&fast, 1e-9, false, false).unwrap().0.mass();
    let v_ref = volume_properties_eps(&ref_plate, 1e-9, false, false).unwrap().0.mass();
    let a_fast = surface_properties_eps(&fast, 1e-9, false).unwrap().0.mass();
    let a_ref = surface_properties_eps(&ref_plate, 1e-9, false).unwrap().0.mass();
    assert!(
        (v_fast - v_ref).abs() <= 1e-9 * v_ref,
        "vol fast={v_fast:.10} ref={v_ref:.10}"
    );
    assert!(
        (a_fast - a_ref).abs() <= 1e-9 * a_ref,
        "area fast={a_fast:.10} ref={a_ref:.10}"
    );
}

#[test]
fn ball_mill_reverse_pass_matches_forward_pass() {
    let plate = MakeBox::from_corners(&Pnt::new(0.0, 0.0, -20.0), &Pnt::new(30.0, 20.0, 0.0))
        .solid()
        .unwrap()
        .into_shape();
    let mut pts: Vec<Pnt> = (0..=6)
        .map(|i| {
            let x = -5.0 + 6.0 * i as f64;
            let z = -5.0 + 3.0 * (PI * x / 30.0).sin();
            Pnt::new(x, 10.0, z)
        })
        .collect();
    let fwd_m = polyline_motion(&pts);
    let fwd = sweep_cut_general(&plate, &ball_mill(3.0, 30.0, pts[0]), &fwd_m, 0.0, 6.0).unwrap();

    pts.reverse();
    let rev_m = polyline_motion(&pts);
    let rev = sweep_cut_general(&plate, &ball_mill(3.0, 30.0, pts[0]), &rev_m, 0.0, 6.0).unwrap();

    let vf = volume_properties_eps(&fwd, 1e-9, false, false).unwrap().0.mass();
    let vr = volume_properties_eps(&rev, 1e-9, false, false).unwrap().0.mass();
    let af = surface_properties_eps(&fwd, 1e-9, false).unwrap().0.mass();
    let ar = surface_properties_eps(&rev, 1e-9, false).unwrap().0.mass();
    assert!((vf - vr).abs() <= 1e-10 * vf, "vf={vf:.10} vr={vr:.10}");
    assert!((af - ar).abs() <= 1e-10 * af, "af={af:.10} ar={ar:.10}");
}

#[test]
fn ball_mill_diagonal_pass_and_varied_radius_match_sequential_slides() {
    let plate = MakeBox::from_corners(&Pnt::new(0.0, 0.0, -20.0), &Pnt::new(40.0, 40.0, 0.0))
        .solid()
        .unwrap()
        .into_shape();
    // Diagonal vertical plane at 30 degrees in XY, smaller radius R = 2.0.
    let ang = PI / 6.0;
    let (ca, sa) = (ang.cos(), ang.sin());
    let pts: Vec<Pnt> = [(-4.0, -4.5), (10.0, -2.5), (24.0, -6.0), (38.0, -3.0)]
        .iter()
        .map(|&(s, z)| Pnt::new(4.0 + s * ca, 6.0 + s * sa, z))
        .collect();
    let motion = polyline_motion(&pts);
    let fast = sweep_cut_general(&plate, &ball_mill(2.0, 25.0, pts[0]), &motion, 0.0, 3.0).unwrap();
    assert!(Analyzer::new(&fast, true).unwrap().is_valid_shape().unwrap());

    let mut ref_plate = plate.clone();
    for w in pts.windows(2) {
        let m = ball_mill(2.0, 25.0, w[0]);
        let d = Vec3::from_points(&w[0], &w[1]);
        let s = sweep_solid(&m, &Motion::slide(d), 0.0, 1.0).unwrap();
        ref_plate = occt_bop::Cut::new(ref_plate, s).shape().clone();
    }
    let v_fast = volume_properties_eps(&fast, 1e-9, false, false).unwrap().0.mass();
    let v_ref = volume_properties_eps(&ref_plate, 1e-9, false, false).unwrap().0.mass();
    let a_fast = surface_properties_eps(&fast, 1e-9, false).unwrap().0.mass();
    let a_ref = surface_properties_eps(&ref_plate, 1e-9, false).unwrap().0.mass();
    assert!((v_fast - v_ref).abs() <= 1e-9 * v_ref, "v_fast={v_fast:.10} v_ref={v_ref:.10}");
    assert!((a_fast - a_ref).abs() <= 1e-9 * a_ref, "a_fast={a_fast:.10} a_ref={a_ref:.10}");
}

#[test]
fn overlapping_raster_valley_passes_cut_cleanly() {
    let plate = MakeBox::from_corners(&Pnt::new(0.0, 0.0, -20.0), &Pnt::new(100.0, 80.0, 0.0))
        .solid()
        .unwrap()
        .into_shape();
    let surface_z = |x: f64, y: f64| -5.0 + 4.0 * (PI * x / 50.0).sin() * (PI * y / 40.0).sin();
    let pass_pts = |j: usize| -> Vec<Pnt> {
        let y = 2.0 * j as f64;
        let mut pts: Vec<Pnt> = (14..=18)
            .map(|i| {
                let x = -5.0 + 5.0 * i as f64;
                Pnt::new(x, y, surface_z(x, y))
            })
            .collect();
        if j % 2 == 1 {
            pts.reverse();
        }
        pts
    };
    let p3 = pass_pts(3);
    let b3 = sweep_cut_general(&plate, &ball_mill(3.0, 30.0, p3[0]), &polyline_motion(&p3), 0.0, 4.0)
        .unwrap();
    let p4 = pass_pts(4);
    let b34 = sweep_cut_general(&b3, &ball_mill(3.0, 30.0, p4[0]), &polyline_motion(&p4), 0.0, 4.0)
        .unwrap();
    assert!(Analyzer::new(&b34, true).unwrap().is_valid_shape().unwrap());

    let mut ref_plate = plate;
    for pts in [&p3, &p4] {
        for w in pts.windows(2) {
            let m = ball_mill(3.0, 30.0, w[0]);
            let d = Vec3::from_points(&w[0], &w[1]);
            let s = sweep_solid(&m, &Motion::slide(d), 0.0, 1.0).unwrap();
            ref_plate = occt_bop::Cut::new(ref_plate, s).shape().clone();
        }
    }
    let v_fast = volume_properties_eps(&b34, 1e-9, false, false).unwrap().0.mass();
    let v_ref = volume_properties_eps(&ref_plate, 1e-9, false, false).unwrap().0.mass();
    let a_fast = surface_properties_eps(&b34, 1e-9, false).unwrap().0.mass();
    let a_ref = surface_properties_eps(&ref_plate, 1e-9, false).unwrap().0.mass();
    assert!((v_fast - v_ref).abs() <= 1e-9 * v_ref, "v_fast={v_fast:.10} v_ref={v_ref:.10}");
    assert!((a_fast - a_ref).abs() <= 1e-9 * a_ref, "a_fast={a_fast:.10} a_ref={a_ref:.10}");
}

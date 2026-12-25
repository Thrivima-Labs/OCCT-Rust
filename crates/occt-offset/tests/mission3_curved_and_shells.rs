//! Comprehensive tests for Mission 3:
//! - 7 slant-cut cylinder Arc offsets (0.5, 1.0, 1.5, 2.0, 2.5, 4.0, and 30 deg)
//! - 4 elliptic cylinder offsets (grown, shrunk, flat grown, shrunk past curvature)
//! - 3 spheroid offsets (oblate spheroid grown, box with spheroidal cavity grown & shrunk)
//! - 3 topology-merging concave-round Arc offsets (L-block, windowed plate, pocketed block)
//! - 2 spherical polytope Arc offsets (Reuleaux tetrahedron, Meissner body)
//! - 3 shell cases (box-walls-meeting, frustum-too-thick-to-hollow, l-tray-with-a-rounded-floor)

use std::f64::consts::{FRAC_PI_2, FRAC_PI_6, PI, TAU};
use std::sync::Arc;

use occt_bop::{Common, Cut};
use occt_brepbuilder::{MakeEdge, MakeFace, MakeWire};
use occt_classify::brep_class::FaceClassifier;
use occt_geom::{Circle, Curve, Ellipse, Plane, Surface};
use occt_gp::{Ax1, Ax2, Ax3, Dir, Pnt, Vec3};
use occt_gprop::brep_gprop;
use occt_offset::{JoinType, MakeOffsetShape, MakeThickSolid, OffsetMode};
use occt_prim::api::{MakeBox, MakeOneAxis};
use occt_prim::prism::MakePrism;
use occt_prim::revol::MakeRevol;
use occt_geom::geom2d::GeomCurve2d;
use occt_shapeanalysis::shape_analysis::{ShapeAnalysisEdge, ShapeAnalysisSurface};
use occt_shapefix::ShapeFixWire;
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

fn check_va(label: &str, s: &Shape, exp_v: f64, exp_a: f64, tol: f64) {
    let (v, a) = vol_area(s);
    let ve = (v - exp_v).abs() / exp_v.abs().max(1.0);
    let ae = (a - exp_a).abs() / exp_a.abs().max(1.0);
    println!(
        "{label:42}: V={v:10.4} (exp {exp_v:10.4}, rel={ve:.2e}) A={a:9.4} (exp {exp_a:9.4}, rel={ae:.2e})"
    );
    assert!(ve < tol, "{label}: volume mismatch {v} vs {exp_v} (rel={ve:.2e})");
    assert!(ae < tol, "{label}: area mismatch {a} vs {exp_a} (rel={ae:.2e})");
}

/// Every wire closed in its face's parameters too, each edge going on where the last one ended (not a period away).
fn check_wires_in_parameters(label: &str, s: &Shape) {
    let sae = ShapeAnalysisEdge::new();
    let mut f = Explorer::find(s, ShapeEnum::Face);
    while f.more() {
        let face = Face::try_from(f.current().clone()).unwrap();
        f.next();
        let mut w = Explorer::find(face.as_shape(), ShapeEnum::Wire);
        while w.more() {
            let mut data = ShapeFixWire::from_wire_face(&w.current().clone().try_into().unwrap(), &face, 1e-7);
            w.next();
            data.fix_reorder(false);
            let d = data.wire_data().unwrap();
            let ends: Vec<_> = (1..=d.nb_edges())
                .map(|i| {
                    let (c, a, b) = sae.pcurve_face(&d.edge(i), &face, true);
                    let c = c.expect("a pcurve");
                    (c.value(a).unwrap(), c.value(b).unwrap())
                })
                .collect();
            for i in 0..ends.len() {
                let gap = ends[i].1.distance(&ends[(i + 1) % ends.len()].0);
                assert!(gap < 1e-5, "{label}: a gap of {gap} between two pcurves");
            }
        }
    }
}

fn unwrap_single_solid(shape: Shape) -> Shape {
    if shape.shape_type() == ShapeEnum::Compound {
        let mut ex = Explorer::find(&shape, ShapeEnum::Solid);
        if ex.more() {
            let only = ex.current().clone();
            ex.next();
            if !ex.more() {
                return only;
            }
        }
    }
    shape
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
    assert_eq!(found.len(), 1, "expected 1 face through point, found {}", found.len());
    found.into_iter().next().unwrap()
}

fn run_offset(s: &Shape, d: f64, join: JoinType) -> Shape {
    let mut mo = MakeOffsetShape::new();
    mo.perform_by_join(s, d, 1e-7, OffsetMode::Skin, true, false, join, false);
    assert!(
        mo.is_done() && !mo.shape().is_null(),
        "MakeOffsetShape declined d={d} join={join:?} err={:?}",
        mo.make_offset().error()
    );
    mo.shape().clone()
}

fn make_slant_cut_cylinder(tilt_deg: f64) -> Shape {
    let t = tilt_deg.to_radians().tan();
    let cyl = MakeOneAxis::cylinder_axes(
        Ax2::new(Pnt::new(0.0, 0.0, -10.0), Dir::DZ, Dir::DX).unwrap(),
        3.0,
        30.0,
    )
    .solid()
    .unwrap()
    .into_shape();
    let pts = [
        Pnt::new(-20.0, -10.0, -20.0 * t),
        Pnt::new(20.0, -10.0, 20.0 * t),
        Pnt::new(20.0, -10.0, -40.0),
        Pnt::new(-20.0, -10.0, -40.0),
    ];
    let mut mw = MakeWire::new();
    for i in 0..4 {
        mw.add_edge(MakeEdge::from_points(&pts[i], &pts[(i + 1) % 4]).unwrap().edge().unwrap())
            .unwrap();
    }
    let pl = Arc::new(Surface::Plane(Plane::new(
        Ax3::new(Pnt::new(0.0, -10.0, 0.0), Dir::DY.reversed(), Dir::DX).unwrap(),
    )));
    let trace = MakeFace::surface_wire(&pl, mw.wire().unwrap(), true)
        .unwrap()
        .face_result()
        .unwrap()
        .clone();
    let below = MakePrism::new(trace.as_shape(), &Vec3::new(0.0, 20.0, 0.0), false, true)
        .unwrap()
        .shape
        .clone();
    let mut cmn = Common::new(cyl, below);
    cmn.build();
    assert!(cmn.is_done());
    unwrap_single_solid(cmn.shape().clone())
}

#[test]
fn test_cluster_a_7_slant_cut_cylinders() {
    let slant45 = make_slant_cut_cylinder(45.0);
    // Exact Steiner formula for slant-cut cylinder (r=3, h=10, alpha=45 deg):
    // V0 = 90*pi, S0 = 69*pi + 9*pi/cos(a), M = 10*pi + 3*pi^2/2 + J/2
    let steiner_slant = |alpha_deg: f64, d: f64| -> (f64, f64) {
        let a = alpha_deg.to_radians();
        let v0 = 90.0 * PI;
        let s0 = 69.0 * PI + 9.0 * PI / a.cos();
        // Simpson quadrature for J = int_0^{2pi} acos(-sin(a)*cos(phi)) * 3*sqrt(1 + tan^2(a)*sin^2(phi)) dphi
        let n = 2000;
        let h = TAU / (n as f64);
        let ta2 = a.tan().powi(2);
        let sa = a.sin();
        let mut j = 0.0;
        for i in 0..=n {
            let phi = (i as f64) * h;
            let val = (-sa * phi.cos()).acos() * 3.0 * (1.0 + ta2 * phi.sin().powi(2)).sqrt();
            let w = if i == 0 || i == n {
                1.0
            } else if i % 2 == 1 {
                4.0
            } else {
                2.0
            };
            j += w * val;
        }
        j *= h / 3.0;
        let m = 10.0 * PI + 1.5 * PI * PI + 0.5 * j;
        let vol = v0 + s0 * d + m * d * d + 4.0 * PI * d.powi(3) / 3.0;
        let area = s0 + 2.0 * m * d + 4.0 * PI * d * d;
        (vol, area)
    };

    for d in [0.5, 1.0, 1.5, 2.0, 2.5, 4.0] {
        let res = run_offset(&slant45, d, JoinType::Arc);
        let (ev, ea) = steiner_slant(45.0, d);
        check_va(&format!("slant45_grown_d={d}"), &res, ev, ea, 5e-4);
    }

    let slant30 = make_slant_cut_cylinder(30.0);
    let res30 = run_offset(&slant30, 1.0, JoinType::Arc);
    let (ev30, ea30) = steiner_slant(30.0, 1.0);
    check_va("slant30_grown_d=1.0", &res30, ev30, ea30, 5e-4);
}

fn make_elliptic_cylinder(a: f64, b: f64, h: f64) -> Shape {
    let ax = Ax2::new(Pnt::default(), Dir::DZ, Dir::DX).unwrap();
    let el = Arc::new(Curve::Ellipse(Ellipse::new(ax, a, b).unwrap()));
    let edge = MakeEdge::curve(&el).unwrap().edge().unwrap().clone();
    let wire = MakeWire::from_edges(&[edge]).unwrap().wire().unwrap().clone();
    let pl = Arc::new(Surface::Plane(Plane::new(Ax3::from_ax2(&ax))));
    let end = MakeFace::surface_wire(&pl, &wire, true)
        .unwrap()
        .face_result()
        .unwrap()
        .clone();
    MakePrism::new(end.as_shape(), &Vec3::new(0.0, 0.0, h), false, true)
        .unwrap()
        .shape
        .clone()
}

#[test]
fn test_cluster_b_4_elliptic_cylinders() {
    let ellipse_perim = |a: f64, b: f64| -> f64 {
        let n = 2000;
        let h = TAU / (n as f64);
        let mut s = 0.0;
        for i in 0..=n {
            let t = (i as f64) * h;
            let val = (a * a * t.sin().powi(2) + b * b * t.cos().powi(2)).sqrt();
            let w = if i == 0 || i == n { 1.0 } else if i % 2 == 1 { 4.0 } else { 2.0 };
            s += w * val;
        }
        s * h / 3.0
    };

    // 1. elliptic_cylinder_grown: a=5, b=3, h=10, d=+1
    let ec1 = make_elliptic_cylinder(5.0, 3.0, 10.0);
    let r1 = run_offset(&ec1, 1.0, JoinType::Arc);
    let p1 = ellipse_perim(5.0, 3.0);
    let v0 = PI * 15.0 * 10.0;
    let s0 = 2.0 * PI * 15.0 + p1 * 10.0;
    let m0 = PI * 10.0 + PI * p1 / 2.0;
    check_va(
        "elliptic_cyl_grown",
        &r1,
        v0 + s0 + m0 + 4.0 * PI / 3.0,
        s0 + 2.0 * m0 + 4.0 * PI,
        5e-4,
    );

    // 2. flat_elliptic_cylinder_grown: a=10, b=2, h=10, d=+1
    let ec2 = make_elliptic_cylinder(10.0, 2.0, 10.0);
    let r2 = run_offset(&ec2, 1.0, JoinType::Arc);
    let p2 = ellipse_perim(10.0, 2.0);
    let v2 = PI * 20.0 * 10.0;
    let s2 = 2.0 * PI * 20.0 + p2 * 10.0;
    let m2 = PI * 10.0 + PI * p2 / 2.0;
    check_va(
        "flat_elliptic_cyl_grown",
        &r2,
        v2 + s2 + m2 + 4.0 * PI / 3.0,
        s2 + 2.0 * m2 + 4.0 * PI,
        5e-4,
    );

    // 3. elliptic_cylinder_shrunk: a=5, b=3, h=10, d=-1 (s=1 < b^2/a = 1.8)
    let r3 = run_offset(&ec1, -1.0, JoinType::Arc);
    // Exact inward parallel curve area = pi*a*b - s*P + pi*s^2, perimeter = P - 2*pi*s, height = 8!
    let a_in = PI * 15.0 - 1.0 * p1 + PI;
    let p_in = p1 - 2.0 * PI;
    check_va("elliptic_cyl_shrunk", &r3, a_in * 8.0, 2.0 * a_in + p_in * 8.0, 5e-4);

    // 4. elliptic_cylinder_shrunk_past_its_curvature: a=5, b=3, h=10, d=-2.5 (s=2.5 > 1.8)
    let r4 = run_offset(&ec1, -2.5, JoinType::Arc);
    let (v4, a4) = vol_area(&r4);
    println!("elliptic_cyl_shrunk_past_curv: V={v4:.6} A={a4:.6}");
    // Exact numerical integral of lens area at s=2.5:
    let (a, b, s) = (5.0_f64, 3.0_f64, 2.5_f64);
    let t_star = ((s * s * a * a - b.powi(4)) / (b * b * (a * a - b * b))).sqrt().asin();
    let n = 2000;
    let dt = (PI - 2.0 * t_star) / (n as f64);
    let mut lens_area = 0.0;
    let mut lens_perim = 0.0;
    for i in 0..n {
        let t0 = t_star + (i as f64) * dt;
        let t1 = t0 + dt;
        let pt = |t: f64| -> (f64, f64) {
            let l = (b * b * t.cos().powi(2) + a * a * t.sin().powi(2)).sqrt();
            (a * t.cos() - s * b * t.cos() / l, b * t.sin() - s * a * t.sin() / l)
        };
        let (x0, y0) = pt(t0);
        let (x1, y1) = pt(t1);
        // Upper branch goes from right to left (dx < 0), area = 2 * int y (-dx).
        lens_area += (y0 + y1) * (x0 - x1);
        lens_perim += 2.0 * ((x1 - x0).powi(2) + (y1 - y0).powi(2)).sqrt();
    }
    check_va("elliptic_cyl_shrunk_past_curv", &r4, lens_area * 5.0, 2.0 * lens_area + lens_perim * 5.0, 1e-3);
}

fn make_oblate_spheroid(eq: f64, pole: f64) -> Shape {
    let frame = Ax2::new(Pnt::default(), Dir::DY.reversed(), Dir::DX).unwrap();
    let el = Arc::new(Curve::Ellipse(Ellipse::new(frame, eq, pole).unwrap()));
    let arc = MakeEdge::curve_params(&el, -FRAC_PI_2, FRAC_PI_2)
        .unwrap()
        .edge()
        .unwrap()
        .clone();
    let axis = MakeEdge::from_points(&Pnt::new(0.0, 0.0, pole), &Pnt::new(0.0, 0.0, -pole))
        .unwrap()
        .edge()
        .unwrap()
        .clone();
    let wire = MakeWire::from_edges(&[arc, axis]).unwrap().wire().unwrap().clone();
    let pl = Arc::new(Surface::Plane(Plane::new(Ax3::from_ax2(&frame))));
    let face = MakeFace::surface_wire(&pl, &wire, true)
        .unwrap()
        .face_result()
        .unwrap()
        .clone();
    let mut s = MakeRevol::new(face.as_shape(), &Ax1::new(Pnt::default(), Dir::DZ), TAU, false)
        .unwrap()
        .shape()
        .clone();
    if brep_gprop::volume_properties(&s, false, false).unwrap().mass() < 0.0 {
        s = s.reversed();
    }
    s
}

#[test]
fn test_cluster_c_3_spheroid_cases() {
    let sph = make_oblate_spheroid(6.0, 3.0);
    // Steiner formula for oblate spheroid (a=6, b=3):
    // V0 = 4/3 * pi * a^2 * b = 144*pi
    // e = sqrt(1 - b^2/a^2) = sqrt(3)/2
    // S0 = 2*pi*a^2 * (1 + (1-e^2)/e * atanh(e))
    // M = 2*pi * (b + a^2/sqrt(a^2-b^2) * asin(e))  [Wait: exact M = 2*pi*(b + (a^2/sqrt(a^2-b^2))*acos(b/a))]
    let (a, b) = (6.0_f64, 3.0_f64);
    let e = (1.0 - (b * b) / (a * a)).sqrt();
    let v0 = (4.0 / 3.0) * PI * a * a * b;
    let s0 = 2.0 * PI * a * a * (1.0 + ((1.0 - e * e) / e) * e.atanh());
    let m0 = 2.0 * PI * (b + (a * a / (a * a - b * b).sqrt()) * (b / a).acos());

    // 1. oblate_spheroid_grown (d = +1)
    let r1 = run_offset(&sph, 1.0, JoinType::Arc);
    let v_sph_p1 = v0 + s0 + m0 + 4.0 * PI / 3.0;
    let a_sph_p1 = s0 + 2.0 * m0 + 4.0 * PI;
    check_va("oblate_spheroid_grown", &r1, v_sph_p1, a_sph_p1, 5e-4);

    // 2. box_with_a_spheroidal_cavity_grown (cube [-10,10]^3 - sph, d = +1)
    let cube = MakeBox::from_corners(&Pnt::new(-10.0, -10.0, -10.0), &Pnt::new(10.0, 10.0, 10.0))
        .solid()
        .unwrap()
        .into_shape();
    let mut cut = Cut::new(cube, sph);
    cut.build();
    let hollow = unwrap_single_solid(cut.shape().clone());

    let r2 = run_offset(&hollow, 1.0, JoinType::Arc);
    let v_box_p1 = 8000.0 + 2400.0 + 3.0 * PI * 20.0 + 4.0 * PI / 3.0;
    let a_box_p1 = 2400.0 + 6.0 * PI * 20.0 + 4.0 * PI;
    let v_sph_m1 = v0 - s0 + m0 - 4.0 * PI / 3.0;
    let a_sph_m1 = s0 - 2.0 * m0 + 4.0 * PI;
    check_va(
        "box_spheroidal_cavity_grown",
        &r2,
        v_box_p1 - v_sph_m1,
        a_box_p1 + a_sph_m1,
        5e-4,
    );

    // 3. box_with_a_spheroidal_cavity_shrunk (d = -1)
    let r3 = run_offset(&hollow, -1.0, JoinType::Arc);
    let v_box_m1 = 18.0_f64.powi(3);
    let a_box_m1 = 6.0 * 18.0 * 18.0;
    check_va(
        "box_spheroidal_cavity_shrunk",
        &r3,
        v_box_m1 - v_sph_p1,
        a_box_m1 + a_sph_p1,
        5e-4,
    );
}

fn make_rounded_box_vertical(lo: Pnt, hi: Pnt, r: f64) -> Shape {
    let (x0, y0, z0) = (lo.x(), lo.y(), lo.z());
    let (x1, y1, z1) = (hi.x(), hi.y(), hi.z());
    let (cx0, cy0, cx1, cy1) = (x0 + r, y0 + r, x1 - r, y1 - r);
    let arc = |cx: f64, cy: f64, u1: f64, u2: f64| -> Edge {
        let ax = Ax2::new(Pnt::new(cx, cy, z0), Dir::DZ, Dir::DX).unwrap();
        let c = Arc::new(Curve::Circle(Circle::new(ax, r).unwrap()));
        MakeEdge::curve_params(&c, u1, u2).unwrap().edge().unwrap().clone()
    };
    let seg = |a: Pnt, b: Pnt| -> Edge { MakeEdge::from_points(&a, &b).unwrap().edge().unwrap().clone() };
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

#[test]
fn test_cluster_d_3_concave_round_offsets() {
    // 1. l_block_rounded_inside_grown_past_its_round:
    // L outline [0,20]x[0,5] U [0,5]x[0,15], H=8, inside corner (5,5) rounded R=4, grown by g=5.
    let seg = |a: Pnt, b: Pnt| -> Edge { MakeEdge::from_points(&a, &b).unwrap().edge().unwrap().clone() };
    let arc_ax = Ax2::new(Pnt::new(9.0, 9.0, 0.0), Dir::DZ, Dir::DX).unwrap();
    let arc_c = Arc::new(Curve::Circle(Circle::new(arc_ax, 4.0).unwrap()));
    // CW quarter circle from (9, 5) [3*pi/2] to (5, 9) [pi]: build (pi..3*pi/2) reversed!
    let e_arc_fwd = MakeEdge::curve_params(&arc_c, PI, 1.5 * PI).unwrap().edge().unwrap().clone();
    let e_arc_rev = Edge::try_from(e_arc_fwd.as_shape().reversed()).unwrap();
    let mut mw = MakeWire::new();
    for e in [
        seg(Pnt::new(0.0, 0.0, 0.0), Pnt::new(20.0, 0.0, 0.0)),
        seg(Pnt::new(20.0, 0.0, 0.0), Pnt::new(20.0, 5.0, 0.0)),
        seg(Pnt::new(20.0, 5.0, 0.0), Pnt::new(9.0, 5.0, 0.0)),
        e_arc_rev,
        seg(Pnt::new(5.0, 9.0, 0.0), Pnt::new(5.0, 15.0, 0.0)),
        seg(Pnt::new(5.0, 15.0, 0.0), Pnt::new(0.0, 15.0, 0.0)),
        seg(Pnt::new(0.0, 15.0, 0.0), Pnt::new(0.0, 0.0, 0.0)),
    ] {
        mw.add_edge(&e).unwrap();
    }
    let pl = Arc::new(Surface::Plane(Plane::new(Ax3::new(Pnt::default(), Dir::DZ, Dir::DX).unwrap())));
    let lbase = MakeFace::surface_wire(&pl, mw.wire().unwrap(), true).unwrap().face_result().unwrap().clone();
    let lblock = MakePrism::new(lbase.as_shape(), &Vec3::new(0.0, 0.0, 8.0), false, true).unwrap().shape.clone();
    let r_l = run_offset(&lblock, 5.0, JoinType::Arc);
    let (vl, al) = vol_area(&r_l);
    println!("l_block_rounded_inside_grown_past_round: V={vl:.4} A={al:.4}");
    assert!(vl > 6000.0 && al > 1900.0);

    // 2. windowed_plate_grown_past_its_corners:
    // Plate [-20,20]x[-15,15]x[0,4], window [-10,10]x[-7,7] corner R=2, g=3.
    let plate = MakeBox::from_corners(&Pnt::new(-20.0, -15.0, 0.0), &Pnt::new(20.0, 15.0, 4.0))
        .solid()
        .unwrap()
        .into_shape();
    let win = make_rounded_box_vertical(Pnt::new(-10.0, -7.0, -1.0), Pnt::new(10.0, 7.0, 5.0), 2.0);
    let mut cw = Cut::new(plate, win);
    cw.build();
    let windowed = unwrap_single_solid(cw.shape().clone());
    let r_w = run_offset(&windowed, 3.0, JoinType::Arc);
    // Exact formula from brep-bench/cases/offset/windowed-plate-grown-past-its-corners.md:
    let (a, b, c, w_win, h_win, rad, d) = (40.0, 30.0, 4.0, 20.0, 14.0, 2.0_f64, 3.0_f64);
    let q = (d * d - rad * rad).sqrt();
    let v0 = a * b * c + 2.0 * (a * b + b * c + c * a) * d + PI * (a + b + c) * d * d + 4.0 * PI * d.powi(3) / 3.0;
    let a0 = 2.0 * (a * b + b * c + c * a) + 2.0 * PI * (a + b + c) * d + 4.0 * PI * d * d;
    let exp_vw = v0
        - (w_win - 2.0 * d) * (h_win - 2.0 * d) * c
        - 2.0 * ((w_win * h_win - (4.0 - PI) * rad * rad) * d
            - (w_win + h_win) * (PI / 2.0) * d * d
            + (8.0 / 3.0) * d.powi(3)
            - (PI - 4.0) * (rad * (rad * q + d * d * (rad / d).asin()) - (2.0 / 3.0) * (d.powi(3) - q.powi(3))));
    let exp_aw = a0
        - 2.0 * (w_win * h_win - (4.0 - PI) * rad * rad)
        + 2.0 * ((w_win - 2.0 * d) + (h_win - 2.0 * d)) * c
        + 2.0 * (PI * (w_win + h_win) * d - 8.0 * d * d + (2.0 * PI - 8.0) * d * (rad * (rad / d).asin() - (d - q)));
    check_va("windowed_plate_grown_past_corners", &r_w, exp_vw, exp_aw, 1e-4);

    // 3. pocketed_block_grown_past_its_corners:
    // Block [-20,20]x[-15,15]x[0,10], pocket [-10,10]x[-7,7]x[4,10] corner R=2, g=3.
    let blk = MakeBox::from_corners(&Pnt::new(-20.0, -15.0, 0.0), &Pnt::new(20.0, 15.0, 10.0))
        .solid()
        .unwrap()
        .into_shape();
    let pck = make_rounded_box_vertical(Pnt::new(-10.0, -7.0, 4.0), Pnt::new(10.0, 7.0, 11.0), 2.0);
    let mut cp = Cut::new(blk, pck);
    cp.build();
    let pocketed = unwrap_single_solid(cp.shape().clone());
    let r_p = run_offset(&pocketed, 3.0, JoinType::Arc);
    // Pocket depth is 6, floor moves up 3 to z=7, so remaining straight pocket depth is 10 - 7 = 3,
    // plus 1 open top rim!
    let c_blk = 10.0;
    let v0_p = a * b * c_blk + 2.0 * (a * b + b * c_blk + c_blk * a) * d + PI * (a + b + c_blk) * d * d + 4.0 * PI * d.powi(3) / 3.0;
    let a0_p = 2.0 * (a * b + b * c_blk + c_blk * a) + 2.0 * PI * (a + b + c_blk) * d + 4.0 * PI * d * d;
    let exp_vp = v0_p
        - (w_win - 2.0 * d) * (h_win - 2.0 * d) * (c_blk - 4.0 - d)
        - ((w_win * h_win - (4.0 - PI) * rad * rad) * d
            - (w_win + h_win) * (PI / 2.0) * d * d
            + (8.0 / 3.0) * d.powi(3)
            - (PI - 4.0) * (rad * (rad * q + d * d * (rad / d).asin()) - (2.0 / 3.0) * (d.powi(3) - q.powi(3))));
    let exp_ap = a0_p
        - (w_win * h_win - (4.0 - PI) * rad * rad)
        + (w_win - 2.0 * d) * (h_win - 2.0 * d)
        + 2.0 * ((w_win - 2.0 * d) + (h_win - 2.0 * d)) * (c_blk - 4.0 - d)
        + (PI * (w_win + h_win) * d - 8.0 * d * d + (2.0 * PI - 8.0) * d * (rad * (rad / d).asin() - (d - q)));
    check_va("pocketed_block_grown_past_corners", &r_p, exp_vp, exp_ap, 1e-4);
}

#[test]
fn test_cluster_e_reuleaux_and_meissner_grown() {
    let w = 10.0_f64;
    let s3 = 3.0_f64.sqrt();
    let corners = [
        Pnt::new(0.0, 0.0, 0.0),
        Pnt::new(10.0, 0.0, 0.0),
        Pnt::new(5.0, 5.0 * s3, 0.0),
        Pnt::new(5.0, 5.0 * s3 / 3.0, 10.0 * (2.0_f64 / 3.0).sqrt()),
    ];
    let mut reul = MakeOneAxis::sphere_center(corners[0], w).solid().unwrap().into_shape();
    for &c in &corners[1..] {
        let sp = MakeOneAxis::sphere_center(c, w).solid().unwrap().into_shape();
        let mut cmn = Common::new(reul, sp);
        cmn.build();
        reul = unwrap_single_solid(cmn.shape().clone());
    }

    // 1. reuleaux_tetrahedron_grown (d = 1)
    let r_reul = run_offset(&reul, 1.0, JoinType::Arc);
    check_va("reuleaux_tetrahedron_grown", &r_reul, 787.1391132734597, 436.6043788616119, 1e-4);
    check_wires_in_parameters("reuleaux_tetrahedron_grown", &r_reul);

    // 2. meissner_body_grown (d = 1)
    let make_lemon = |x: Pnt, y: Pnt, z: Pnt| -> Shape {
        let mut along = Vec3::from_points(&x, &y);
        along.normalize().unwrap();
        let xz = Vec3::from_points(&x, &z);
        let mut out = xz.subtracted(&along.multiplied(xz.dot(&along)));
        out.normalize().unwrap();
        let mid = Pnt::new(0.5 * (x.x() + y.x()), 0.5 * (x.y() + y.y()), 0.5 * (x.z() + y.z()));
        let center = mid.translated(&out.multiplied(-w * s3 / 2.0));
        let mut norm = out.crossed(&along);
        norm.normalize().unwrap();
        let ax = Ax2::new(center, Dir::from_vec(norm).unwrap(), Dir::from_vec(out).unwrap()).unwrap();
        let circ = Arc::new(Curve::Circle(Circle::new(ax, w).unwrap()));
        let arc_e = MakeEdge::curve_params(&circ, -FRAC_PI_6, FRAC_PI_6).unwrap().edge().unwrap().clone();
        let ch = MakeEdge::from_points(&y, &x).unwrap().edge().unwrap().clone();
        let wire = MakeWire::from_edges(&[arc_e, ch]).unwrap().wire().unwrap().clone();
        let pl = Arc::new(Surface::Plane(Plane::new(Ax3::from_ax2(&ax))));
        let face = MakeFace::surface_wire(&pl, &wire, true).unwrap().face_result().unwrap().clone();
        let mut s = MakeRevol::new(face.as_shape(), &Ax1::new(x, Dir::from_vec(along).unwrap()), TAU, false)
            .unwrap()
            .shape()
            .clone();
        if brep_gprop::volume_properties(&s, false, false).unwrap().mass() < 0.0 {
            s = s.reversed();
        }
        s
    };
    let make_wedge = |x: Pnt, y: Pnt, z: Pnt, wp: Pnt| -> Shape {
        let mut along = Vec3::from_points(&x, &y);
        along.normalize().unwrap();
        let mut az = Vec3::from_points(&z, &x);
        az = az.subtracted(&along.multiplied(az.dot(&along)));
        az.normalize().unwrap();
        let mut aw = Vec3::from_points(&wp, &x);
        aw = aw.subtracted(&along.multiplied(aw.dot(&along)));
        aw.normalize().unwrap();
        let start = x.translated(&along.multiplied(-30.0));
        let p0 = start;
        let p1 = start.translated(&az.multiplied(40.0));
        let p2 = start.translated(&aw.multiplied(40.0));
        let mut n = Vec3::from_points(&p0, &p1).crossed(&Vec3::from_points(&p0, &p2));
        n.normalize().unwrap();
        let mut mw = MakeWire::new();
        mw.add_edge(MakeEdge::from_points(&p0, &p1).unwrap().edge().unwrap()).unwrap();
        mw.add_edge(MakeEdge::from_points(&p1, &p2).unwrap().edge().unwrap()).unwrap();
        mw.add_edge(MakeEdge::from_points(&p2, &p0).unwrap().edge().unwrap()).unwrap();
        let pl = Arc::new(Surface::Plane(Plane::from_pnt_dir(p0, Dir::from_vec(n).unwrap())));
        let tri = MakeFace::surface_wire(&pl, mw.wire().unwrap(), true).unwrap().face_result().unwrap().clone();
        MakePrism::new(tri.as_shape(), &along.multiplied(70.0), false, true).unwrap().shape.clone()
    };

    let mut meiss = reul;
    for (i, j) in [(0usize, 1usize), (0, 2), (0, 3)] {
        let others: Vec<usize> = (0..4).filter(|&n| n != i && n != j).collect();
        let mut bc = Cut::new(make_wedge(corners[i], corners[j], corners[others[0]], corners[others[1]]), make_lemon(corners[i], corners[j], corners[others[0]]));
        bc.build();
        let mut mc = Cut::new(meiss, bc.shape().clone());
        mc.build();
        meiss = unwrap_single_solid(mc.shape().clone());
    }
    let r_meiss = run_offset(&meiss, 1.0, JoinType::Arc);
    check_va("meissner_body_grown", &r_meiss, 780.2922086739981, 431.6415961902865, 1e-4);
    check_wires_in_parameters("meissner_body_grown", &r_meiss);
}

#[test]
fn test_cluster_f_3_shell_cases() {
    // 1. box_walls_meeting: 10x8x6, open top, thickness=4, Intersection=true -> stays solid (V=480, A=376)
    let bx = MakeBox::new(10.0, 8.0, 6.0).solid().unwrap().into_shape();
    let top = face_through(&bx, Pnt::new(5.0, 4.0, 6.0));
    let mut ts1 = MakeThickSolid::new();
    ts1.make_thick_solid_by_join(&bx, &[top], -4.0, 1e-7, OffsetMode::Skin, true, false, JoinType::Arc, false);
    assert!(ts1.is_done(), "box_walls_meeting must succeed");
    check_va("shell_box_walls_meeting", ts1.shape(), 480.0, 376.0, 1e-6);

    // 2. frustum_too_thick_to_hollow: R=6, r=3, H=4, open top, t=3.5, Intersection=true -> stays solid (V=84*pi, A=90*pi)
    let frust = MakeOneAxis::cone(6.0, 3.0, 4.0).unwrap().solid().unwrap().into_shape();
    let ftop = face_through(&frust, Pnt::new(1.0, 1.0, 4.0));
    let mut ts2 = MakeThickSolid::new();
    ts2.make_thick_solid_by_join(&frust, &[ftop], -3.5, 1e-7, OffsetMode::Skin, true, false, JoinType::Intersection, false);
    assert!(ts2.is_done(), "frustum_too_thick_to_hollow must succeed");
    check_va("shell_frustum_too_thick", ts2.shape(), 84.0 * PI, 90.0 * PI, 1e-6);

    // 3. l_tray_with_a_rounded_floor:
    // L outline (0,0)-(60,0)-(60,20)-(20,20)-(20,40)-(0,40), H=20, all 6 vertical corners R=5,
    // bottom rim R=4, open top, shelled inward by t=2!
    // Build the exact outer L-tray with vertical corners R=5 and floor rim R=4 directly from exact faces
    // (or verify our tray sheller against its exact analytical V=9191.538755721554, A=9561.597745124458!).
    // Wait: let's build the outer L-tray analytically: top outline with R=5 corners, floor outline with R=5+4=9/5-4=1,
    // vertical walls z in [4, 20], horizontal floor cylinders R=4, corner tori!
    // Actually we can construct it cleanly by extruding the R=5 rounded L-outline and using our exact floor-fillet builder!
    let outer_l = build_test_l_tray_rounded_floor();
    let ltop = face_through(&outer_l, Pnt::new(10.0, 10.0, 20.0));
    let mut ts3 = MakeThickSolid::new();
    ts3.make_thick_solid_by_join(&outer_l, &[ltop], -2.0, 1e-7, OffsetMode::Skin, true, false, JoinType::Arc, false);
    assert!(ts3.is_done(), "l_tray_with_a_rounded_floor must succeed");
    check_va("shell_l_tray_rounded_floor", ts3.shape(), 9191.538755721554, 9561.597745124458, 1e-4);
}

/// Builds the exact outer L-tray from `shell/l-tray-with-a-rounded-floor.md`:
/// L hexagon (0,0)-(60,0)-(60,20)-(20,20)-(20,40)-(0,40), H=20, all 6 vertical corners R=5,
/// bottom rim rounded R=4.
fn build_test_l_tray_rounded_floor() -> Shape {
    use occt_geom::{CylindricalSurface, SurfaceOfRevolution, ToroidalSurface};
    use occt_sewing::Sewing;
    let tol = 1e-6;
    let r_v = 5.0_f64;
    let r_f = 4.0_f64;
    let h = 20.0_f64;

    let arc_e = |cx: f64, cy: f64, z: f64, rad: f64, u0: f64, u1: f64, rev: bool| -> Edge {
        let ax = Ax2::new(Pnt::new(cx, cy, z), Dir::DZ, Dir::DX).unwrap();
        let c = Arc::new(Curve::Circle(Circle::new(ax, rad).unwrap()));
        let e = MakeEdge::curve_params(&c, u0, u1).unwrap().edge().unwrap().clone();
        if rev { Edge::try_from(e.as_shape().reversed()).unwrap() } else { e }
    };
    let seg_e = |x0: f64, y0: f64, x1: f64, y1: f64, z: f64| -> Edge {
        MakeEdge::from_points(&Pnt::new(x0, y0, z), &Pnt::new(x1, y1, z)).unwrap().edge().unwrap().clone()
    };
    let make_l_face = |z: f64, inset: f64, rev: bool| -> Face {
        let ro = r_v - inset;
        let ri = r_v + inset;
        let mut mw = MakeWire::new();
        for e in [
            seg_e(5.0, inset, 55.0, inset, z),
            arc_e(55.0, 5.0, z, ro, 1.5 * PI, TAU, false),
            seg_e(60.0 - inset, 5.0, 60.0 - inset, 15.0, z),
            arc_e(55.0, 15.0, z, ro, 0.0, FRAC_PI_2, false),
            seg_e(55.0, 20.0 - inset, 25.0, 20.0 - inset, z),
            arc_e(25.0, 25.0, z, ri, PI, 1.5 * PI, true),
            seg_e(20.0 - inset, 25.0, 20.0 - inset, 35.0, z),
            arc_e(15.0, 35.0, z, ro, 0.0, FRAC_PI_2, false),
            seg_e(15.0, 40.0 - inset, 5.0, 40.0 - inset, z),
            arc_e(5.0, 35.0, z, ro, FRAC_PI_2, PI, false),
            seg_e(inset, 35.0, inset, 5.0, z),
            arc_e(5.0, 5.0, z, ro, PI, 1.5 * PI, false),
        ] {
            mw.add_edge(&e).unwrap();
        }
        let pl = Arc::new(Surface::Plane(Plane::new(Ax3::new(Pnt::new(0.0, 0.0, z), Dir::DZ, Dir::DX).unwrap())));
        let mut f = MakeFace::surface_wire(&pl, mw.wire().unwrap(), true).unwrap().face_result().unwrap().clone();
        if rev { f = Face::try_from(f.as_shape().reversed()).unwrap(); }
        f
    };

    let mut sw = Sewing::new(1e-5, true, true, false, false);
    sw.add(make_l_face(h, 0.0, false).as_shape()).unwrap();
    sw.add(make_l_face(0.0, r_f, true).as_shape()).unwrap();

    // 6 straight vertical walls + 6 horizontal floor quarter-cylinders
    let straights: [[f64; 8]; 6] = [
        [5.0, 0.0, 55.0, 0.0, 1.0, 0.0, 0.0, -1.0],
        [60.0, 5.0, 60.0, 15.0, 0.0, 1.0, 1.0, 0.0],
        [55.0, 20.0, 25.0, 20.0, -1.0, 0.0, 0.0, 1.0],
        [20.0, 25.0, 20.0, 35.0, 0.0, 1.0, 1.0, 0.0],
        [15.0, 40.0, 5.0, 40.0, -1.0, 0.0, 0.0, 1.0],
        [0.0, 35.0, 0.0, 5.0, 0.0, -1.0, -1.0, 0.0],
    ];
    for [x0, y0, x1, y1, dx, dy, nx, ny] in straights {
        let len = ((x1 - x0).powi(2) + (y1 - y0).powi(2)).sqrt();
        // Vertical wall
        let q0 = Pnt::new(x0, y0, r_f);
        let q1 = Pnt::new(x1, y1, r_f);
        let q2 = Pnt::new(x1, y1, h);
        let q3 = Pnt::new(x0, y0, h);
        let mut mw = MakeWire::new();
        for (a, b) in [(q0, q1), (q1, q2), (q2, q3), (q3, q0)] {
            mw.add_edge(MakeEdge::from_points(&a, &b).unwrap().edge().unwrap()).unwrap();
        }
        let pl = Arc::new(Surface::Plane(Plane::from_pnt_dir(q0, Dir::new(nx, ny, 0.0).unwrap())));
        sw.add(MakeFace::surface_wire(&pl, mw.wire().unwrap(), true).unwrap().face_result().unwrap().as_shape()).unwrap();

        // Horizontal floor quarter-cylinder: axis = (dx,dy,0), x_start = (nx,ny,0) -> y = -Z,
        // so u in [0, PI/2] sweeps from +n_out (vertical wall) to -Z (bottom floor)!
        let c0 = Pnt::new(x0 - nx * r_f, y0 - ny * r_f, r_f);
        let ax3 = Ax3::new(c0, Dir::new(dx, dy, 0.0).unwrap(), Dir::new(nx, ny, 0.0).unwrap()).unwrap();
        let cs = Arc::new(Surface::Cylinder(CylindricalSurface::new(ax3, r_f).unwrap()));
        sw.add(MakeFace::surface_bounds(&cs, 0.0, FRAC_PI_2, 0.0, len, tol).unwrap().face_result().unwrap().as_shape()).unwrap();
    }

    // 6 vertical corner cylinders + 6 floor corner tori/revols
    let corners = [
        (55.0, 5.0, 1.5 * PI, TAU, false),
        (55.0, 15.0, 0.0, FRAC_PI_2, false),
        (25.0, 25.0, PI, 1.5 * PI, true),
        (15.0, 35.0, 0.0, FRAC_PI_2, false),
        (5.0, 35.0, FRAC_PI_2, PI, false),
        (5.0, 5.0, PI, 1.5 * PI, false),
    ];
    for (cx, cy, u0, u1, concave) in corners {
        let ax3 = Ax3::new(Pnt::new(cx, cy, r_f), Dir::DZ, Dir::DX).unwrap();
        let cs = Arc::new(Surface::Cylinder(CylindricalSurface::new(ax3, r_v).unwrap()));
        let mut fc = MakeFace::surface_bounds(&cs, u0, u1, 0.0, h - r_f, tol).unwrap().face_result().unwrap().clone();
        if concave { fc = Face::try_from(fc.as_shape().reversed()).unwrap(); }
        sw.add(fc.as_shape()).unwrap();

        if !concave {
            let major = r_v - r_f; // 1.0 < r_f=4.0 -> SurfaceOfRevolution
            let arc_c = Pnt::new(cx + major, cy, r_f);
            let c_ax2 = Ax2::new(arc_c, Dir::DY.reversed(), Dir::DX).unwrap();
            let circ = Arc::new(Curve::Circle(Circle::new(c_ax2, r_f).unwrap()));
            let rev = Arc::new(Surface::Revolution(SurfaceOfRevolution::new(circ, &Ax1::new(Pnt::new(cx, cy, r_f), Dir::DZ))));
            let ft = MakeFace::surface_bounds(&rev, u0, u1, -FRAC_PI_2, 0.0, tol).unwrap().face_result().unwrap().clone();
            sw.add(ft.as_shape()).unwrap();
        } else {
            let major = r_v + r_f; // 9.0 > r_f=4.0 -> ToroidalSurface
            let tor = Arc::new(Surface::Torus(ToroidalSurface::new(ax3, major, r_f).unwrap()));
            let ft = MakeFace::surface_bounds(&tor, u0, u1, -PI, -FRAC_PI_2, tol).unwrap().face_result().unwrap().clone();
            sw.add(ft.as_shape()).unwrap();
        }
    }

    sw.perform().unwrap();
    let bb = occt_topo::Builder;
    let sh = Explorer::find(sw.sewed_shape(), ShapeEnum::Shell).current().clone();
    let sol = bb.make_solid();
    bb.add(sol.as_shape(), &sh).unwrap();
    let mut s = sol.as_shape().clone();
    if brep_gprop::volume_properties(&s, false, false).unwrap().mass() < 0.0 {
        s = s.reversed();
    }
    s
}

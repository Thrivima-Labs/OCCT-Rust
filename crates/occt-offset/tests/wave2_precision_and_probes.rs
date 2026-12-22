//! Wave 2 regression tests:
//! 1. High-precision curved offsets (< 1e-8 relative volume & area error):
//!    - flat-elliptic-cylinder-grown
//!    - slant-cut-cylinder-grown-by-two
//!    - slant-cut-cylinder-grown-past-its-ellipse-curvature
//!    - slant-cut-cylinder-grown-by-four
//! 2. shell/l-tray-with-a-rounded-floor constructed via MakeFillet (split coplanar top face)
//! 3. Boundary probes at `low + 1e-6` for `offset/disphenoid-grown` and `shell/sphere-open-at-a-cut`.

use std::f64::consts::{FRAC_PI_2, PI};
use std::sync::Arc;

use occt_bop::Common;
use occt_brepbuilder::{MakeEdge, MakeFace, MakeSolid, MakeWire};
use occt_brepbuilder2::brep_lib::orient_closed_solid;
use occt_classify::brep_class::FaceClassifier;
use occt_fillet::MakeFillet;
use occt_geom::{Curve, Ellipse, GeomCurve, GeomSurface, Plane, Surface};
use occt_gp::{Ax2, Ax3, Dir, Pnt, Vec3};
use occt_gprop::brep_gprop;
use occt_offset::{JoinType, MakeOffsetShape, MakeThickSolid, OffsetMode};
use occt_prim::api::MakeOneAxis;
use occt_prim::prism::MakePrism;
use occt_sewing::Sewing;
use occt_shapeanalysis::shape_analysis::ShapeAnalysisSurface;
use occt_topo::brep::tool as bt;
use occt_topo::{
    top_exp, Edge, Explorer, Face, IndexedMapOfShape, Orientation, Shape, ShapeEnum, Shell, State,
};

fn vol_area(s: &Shape) -> (f64, f64) {
    let v = brep_gprop::volume_properties(s, false, false)
        .map(|g| g.mass())
        .unwrap_or(0.0);
    let a = brep_gprop::surface_properties(s, false)
        .map(|g| g.mass())
        .unwrap_or(0.0);
    (v, a)
}

/// Exact per-knot-span 5-point Gauss quadrature (exact up to degree 9 >= 8 for bicubic volume!).
fn exact_bspline_solid_vol_area(s: &Shape) -> (f64, f64) {
    let g5_x = [
        -0.906_179_845_938_664_f64,
        -0.538_469_310_105_683_1,
        0.0,
        0.538_469_310_105_683_1,
        0.906_179_845_938_664,
    ];
    let g5_w = [
        0.2369268850561891_f64,
        0.4786286704993665,
        0.5688888888888889,
        0.4786286704993665,
        0.2369268850561891,
    ];
    let g4_x = &g5_x;
    let g4_w = &g5_w;
    let mut total_v = 0.0;
    let mut total_a = 0.0;
    for f in all_faces(s) {
        let surf = bt::surface_transformed(&f).ok().flatten().unwrap();
        let sgn = if f.orientation() == Orientation::Reversed {
            -1.0
        } else {
            1.0
        };
        let (fv, fa) = match surf.as_ref() {
            Surface::BSpline(bs) => {
                let uk = bs.u_knots();
                let vk = bs.v_knots();
                let mut sv = 0.0;
                let mut sa = 0.0;
                for iu in 0..(uk.len() - 1) {
                    let (ua, ub) = (uk[iu], uk[iu + 1]);
                    if ub <= ua {
                        continue;
                    }
                    let hu = 0.5 * (ub - ua);
                    let mu = 0.5 * (ua + ub);
                    for iv in 0..(vk.len() - 1) {
                        let (va, vb) = (vk[iv], vk[iv + 1]);
                        if vb <= va {
                            continue;
                        }
                        let hv = 0.5 * (vb - va);
                        let mv = 0.5 * (va + vb);
                        for (&gu, &wu) in g4_x.iter().zip(g4_w.iter()) {
                            let u = mu + hu * gu;
                            for (&gv, &wv) in g4_x.iter().zip(g4_w.iter()) {
                                let v = mv + hv * gv;
                                let d1 = bs.d1(u, v).unwrap();
                                let cr = d1.d1u.crossed(&d1.d1v);
                                let w = hu * hv * wu * wv;
                                sa += w * cr.magnitude();
                                let p = Vec3::new(d1.p.x(), d1.p.y(), d1.p.z());
                                sv += w * sgn * p.dot(&cr) / 3.0;
                            }
                        }
                    }
                }
                (sv, sa)
            }
            Surface::Plane(pl) => {
                let n = Vec3::from_dir(pl.position().direction()).multiplied(sgn);
                let loc = pl.position().location();
                let mut green_a = 0.0;
                for e in all_edges(f.as_shape()) {
                    let (Some(c), u0, u1) = bt::curve_transformed(&e).unwrap() else {
                        continue;
                    };
                    let esgn = if e.orientation() == Orientation::Reversed {
                        -1.0
                    } else {
                        1.0
                    };
                    let knots: Vec<f64> = match c.as_ref() {
                        Curve::BSpline(bs) => bs.knots().to_vec(),
                        _ => vec![u0, u1],
                    };
                    for w in knots.windows(2) {
                        let (a, b) = (w[0].max(u0), w[1].min(u1));
                        if b <= a {
                            continue;
                        }
                        let hh = 0.5 * (b - a);
                        let mm = 0.5 * (a + b);
                        for (&gx, &gw) in g4_x.iter().zip(g4_w.iter()) {
                            let u = mm + hh * gx;
                            let d1 = c.d1(u).unwrap();
                            let r = Vec3::from_points(loc, &d1.p);
                            green_a += esgn * hh * gw * 0.5 * r.crossed(&d1.d1).dot(&n);
                        }
                    }
                }
                let fa = green_a.abs();
                let h = Vec3::new(loc.x(), loc.y(), loc.z()).dot(&n);
                (fa * h / 3.0, fa)
            }
            _ => (0.0, 0.0),
        };
        total_v += fv;
        total_a += fa;
    }
    (total_v, total_a)
}

fn all_edges(shape: &Shape) -> Vec<Edge> {
    let mut m = IndexedMapOfShape::new();
    top_exp::map_shapes(shape, ShapeEnum::Edge, &mut m);
    (1..=m.extent())
        .map(|i| Edge::from_shape_unchecked(m.find_key(i).clone()))
        .collect()
}

fn all_faces(shape: &Shape) -> Vec<Face> {
    let mut m = IndexedMapOfShape::new();
    top_exp::map_shapes(shape, ShapeEnum::Face, &mut m);
    (1..=m.extent())
        .map(|i| Face::from_shape_unchecked(m.find_key(i).clone()))
        .collect()
}

fn edge_midpoint(edge: &Edge) -> Option<Pnt> {
    let (Some(c), loc, f, l) = bt::curve(edge) else {
        return None;
    };
    let mut p = c.value(0.5 * (f + l)).ok()?;
    let tr = loc.transformation();
    p.transform(tr);
    Some(p)
}

fn polygon_face(pts: &[Pnt]) -> Face {
    let mut nx = 0.0;
    let mut ny = 0.0;
    let mut nz = 0.0;
    for i in 0..pts.len() {
        let a = pts[i];
        let b = pts[(i + 1) % pts.len()];
        nx += (a.y() - b.y()) * (a.z() + b.z());
        ny += (a.z() - b.z()) * (a.x() + b.x());
        nz += (a.x() - b.x()) * (a.y() + b.y());
    }
    let dir = Dir::new(nx, ny, nz).unwrap();
    let pl = Arc::new(Surface::Plane(Plane::from_pnt_dir(pts[0], dir)));
    let mut edges = Vec::with_capacity(pts.len());
    for i in 0..pts.len() {
        edges.push(
            MakeEdge::from_points(&pts[i], &pts[(i + 1) % pts.len()])
                .unwrap()
                .edge()
                .unwrap()
                .clone(),
        );
    }
    let w = MakeWire::from_edges(&edges).unwrap().wire().unwrap().clone();
    MakeFace::surface_wire(&pl, &w, true)
        .unwrap()
        .face_result()
        .unwrap()
        .clone()
}

fn face_through(solid: &Shape, pt: Pnt) -> Face {
    let mut found = Vec::new();
    for f in all_faces(solid) {
        let (Some(surf), loc) = bt::surface(&f) else {
            continue;
        };
        let pt_local = match loc.transformation().inverted() {
            Ok(inv) => pt.transformed(&inv),
            Err(_) => pt,
        };
        let mut sas = ShapeAnalysisSurface::new(surf);
        let uv = sas.value_of_uv(pt_local, 1e-6);
        if sas.value(uv.x(), uv.y()).distance(&pt_local) < 1e-5 {
            let mut fc = FaceClassifier::new();
            if fc.perform(&f, &uv, 1e-5, false, 0.1).is_ok()
                && matches!(fc.state(), State::In | State::On)
            {
                found.push(f);
            }
        }
    }
    assert_eq!(
        found.len(),
        1,
        "expected 1 face through pt, found {}",
        found.len()
    );
    found.into_iter().next().unwrap()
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

#[test]
fn test_shell_l_tray_with_rounded_floor_make_fillet() {
    const CORNERS: [[f64; 2]; 6] = [
        [0.0, 0.0],
        [60.0, 0.0],
        [60.0, 20.0],
        [20.0, 20.0],
        [20.0, 40.0],
        [0.0, 40.0],
    ];
    const HEIGHT: f64 = 20.0;
    let pts: Vec<Pnt> = CORNERS.iter().map(|&[x, y]| Pnt::new(x, y, 0.0)).collect();
    let base = polygon_face(&pts);
    let sharp = MakePrism::new(base.as_shape(), &Vec3::new(0.0, 0.0, HEIGHT), false, true)
        .unwrap()
        .shape
        .clone();
    let upright: Vec<Edge> = all_edges(&sharp)
        .into_iter()
        .filter(|e| edge_midpoint(e).is_some_and(|p| (p.z() - HEIGHT / 2.0).abs() < 1e-6))
        .collect();
    let mut f1 = MakeFillet::new(sharp);
    for e in &upright {
        f1.add_radius(5.0, e);
    }
    f1.build();
    assert!(f1.is_done());
    let block1 = f1.shape().unwrap().clone();

    let bottom_rim: Vec<Edge> = all_edges(&block1)
        .into_iter()
        .filter(|e| {
            let (Some(c), loc, a, b) = bt::curve(e) else {
                return false;
            };
            let tr = loc.transformation();
            (0..=8).all(|k| {
                let t = a + (b - a) * (k as f64) / 8.0;
                c.value(t).is_ok_and(|mut p| {
                    p.transform(tr);
                    p.z().abs() < 1e-6
                })
            })
        })
        .collect();
    let mut f2 = MakeFillet::new(block1);
    for e in &bottom_rim {
        f2.add_radius(4.0, e);
    }
    f2.build();
    assert!(f2.is_done());
    let block = f2.shape().unwrap().clone();

    let top = face_through(&block, Pnt::new(10.0, 10.0, HEIGHT));
    let mut maker = MakeThickSolid::new();
    maker.make_thick_solid_by_join(
        &block,
        &[top],
        -2.0,
        1e-7,
        OffsetMode::Skin,
        true,
        false,
        JoinType::Arc,
        false,
    );
    assert!(maker.is_done(), "MakeThickSolid declined rounded L-tray");
    let (v, a) = vol_area(maker.shape());
    let ev = 9191.538755721554_f64;
    let ea = 9561.597745124458_f64;
    let ve = (v - ev).abs() / ev;
    let ae = (a - ea).abs() / ea;
    println!("l-tray-with-a-rounded-floor: V={v:.10} (rel={ve:.2e}) A={a:.10} (rel={ae:.2e})");
    assert!(ve < 1e-10, "volume rel error {ve:.2e}");
    assert!(ae < 1e-10, "area rel error {ae:.2e}");
}

#[test]
fn test_4_curved_offset_precision() {
    // 1. flat-elliptic-cylinder-grown: a=10, b=2, h=10, d=1
    {
        let ax = Ax2::new(Pnt::default(), Dir::DZ, Dir::DX).unwrap();
        let el = Arc::new(Curve::Ellipse(Ellipse::new(ax, 10.0, 2.0).unwrap()));
        let edge = MakeEdge::curve(&el).unwrap().edge().unwrap().clone();
        let wire = MakeWire::from_edges(&[edge]).unwrap().wire().unwrap().clone();
        let pl = Arc::new(Surface::Plane(Plane::new(Ax3::from_ax2(&ax))));
        let end = MakeFace::surface_wire(&pl, &wire, true)
            .unwrap()
            .face_result()
            .unwrap()
            .clone();
        let cyl = MakePrism::new(end.as_shape(), &Vec3::new(0.0, 0.0, 10.0), false, true)
            .unwrap()
            .shape
            .clone();

        let t0 = std::time::Instant::now();
        let mut mo = MakeOffsetShape::new();
        mo.perform_by_join(
            &cyl,
            1.0,
            1e-7,
            OffsetMode::Skin,
            true,
            false,
            JoinType::Arc,
            false,
        );
        let dt = t0.elapsed();
        assert!(mo.is_done());
        let (v, a) = exact_bspline_solid_vol_area(mo.shape());
        let ev = 1275.792845973496_f64;
        let ea = 753.2728237784894_f64;
        let ve = (v - ev).abs() / ev;
        let ae = (a - ea).abs() / ea;
        println!(
            "flat-elliptic-cylinder-grown: V={v:.10} (rel={ve:.2e}) A={a:.10} (rel={ae:.2e}) [{dt:?}]"
        );
        assert!(ve < 1e-8, "flat-elliptic-cylinder-grown vol rel={ve:.2e}");
        assert!(ae < 1e-8, "flat-elliptic-cylinder-grown area rel={ae:.2e}");
    }

    // 2-4. slant-cut-cylinder at 45 deg, d = 2.0, 2.5, 4.0
    let t = 45.0_f64.to_radians().tan();
    let cyl = MakeOneAxis::cylinder_axes(
        Ax2::new(Pnt::new(0.0, 0.0, -10.0), Dir::DZ, Dir::DX).unwrap(),
        3.0,
        30.0,
    )
    .solid()
    .unwrap()
    .into_shape();
    let trace = polygon_face(&[
        Pnt::new(-20.0, -10.0, -20.0 * t),
        Pnt::new(20.0, -10.0, 20.0 * t),
        Pnt::new(20.0, -10.0, -40.0),
        Pnt::new(-20.0, -10.0, -40.0),
    ]);
    let below = MakePrism::new(trace.as_shape(), &Vec3::new(0.0, 20.0, 0.0), false, true)
        .unwrap()
        .shape
        .clone();
    let mut cmn = Common::new(cyl, below);
    cmn.build();
    let slant = unwrap_single_solid(cmn.shape().clone());

    for (label, d, ev, ea) in [
        (
            "slant-cut-cylinder-grown-by-two",
            2.0,
            1086.6557039535494_f64,
            563.9116864044606_f64,
        ),
        (
            "slant-cut-cylinder-grown-past-its-ellipse-curvature",
            2.5,
            1391.4739790124667_f64,
            656.4086113881113_f64,
        ),
        (
            "slant-cut-cylinder-grown-by-four",
            4.0,
            2605.410727722553_f64,
            971.5984981822976_f64,
        ),
    ] {
        let t0 = std::time::Instant::now();
        let mut mo = MakeOffsetShape::new();
        mo.perform_by_join(
            &slant,
            d,
            1e-7,
            OffsetMode::Skin,
            true,
            false,
            JoinType::Arc,
            false,
        );
        let dt = t0.elapsed();
        assert!(mo.is_done());
        let (v, a) = exact_bspline_solid_vol_area(mo.shape());
        let ve = (v - ev).abs() / ev;
        let ae = (a - ea).abs() / ea;
        println!("{label}: V={v:.10} (rel={ve:.2e}) A={a:.10} (rel={ae:.2e}) [{dt:?}]");
        assert!(ve < 1e-8, "{label} vol rel={ve:.2e}");
        assert!(ae < 1e-8, "{label} area rel={ae:.2e}");
    }
}

#[test]
fn test_boundary_probes_disphenoid_and_cut_sphere() {
    // Disphenoid probes: `low + 1e-6` of [0, 100] = 1e-4, plus extreme 1e-6.
    for (label, a, b, c, g) in [
        ("disphenoid half_length=1e-4", 1e-4, 3.0, 3.0, 1.0),
        ("disphenoid half_width=1e-4", 3.0, 1e-4, 3.0, 1.0),
        ("disphenoid half_height=1e-4", 3.0, 3.0, 1e-4, 1.0),
        ("disphenoid half_length=1e-6", 1e-6, 3.0, 3.0, 1.0),
    ] {
        let corners = [
            Pnt::new(a, b, c),
            Pnt::new(a, -b, -c),
            Pnt::new(-a, b, -c),
            Pnt::new(-a, -b, c),
        ];
        let tris = [[0, 1, 2], [0, 1, 3], [0, 2, 3], [1, 2, 3]];
        let mut sewing = Sewing::new(1e-6, true, true, true, false);
        for [i, j, k] in tris {
            let f = polygon_face(&[corners[i], corners[j], corners[k]]);
            sewing.add(f.as_shape()).unwrap();
        }
        sewing.perform().unwrap();
        let shells = Explorer::find(sewing.sewed_shape(), ShapeEnum::Shell);
        let shell = Shell::from_shape_unchecked(shells.current().clone());
        let mut solid = MakeSolid::from_shells(&[shell]).unwrap().solid().clone();
        orient_closed_solid(&mut solid).unwrap();

        let mut mo = MakeOffsetShape::new();
        mo.perform_by_join(
            solid.as_shape(),
            g,
            1e-7,
            OffsetMode::Skin,
            true,
            false,
            JoinType::Arc,
            false,
        );
        assert!(mo.is_done(), "{label}: MakeOffsetShape declined");
        let ex = (b * b + c * c).sqrt();
        let ey = (c * c + a * a).sqrt();
        let ez = (a * a + b * b).sqrt();
        let tx = 2.0 * (a * ex).atan2(b * c);
        let ty = 2.0 * (b * ey).atan2(c * a);
        let tz = 2.0 * (c * ez).atan2(a * b);
        let v0 = 8.0 * a * b * c / 3.0;
        let s = 8.0 * ((a * b).powi(2) + (b * c).powi(2) + (c * a).powi(2)).sqrt();
        let m = 2.0 * (ex * tx + ey * ty + ez * tz);
        let ev = v0 + s * g + m * g * g + 4.0 * PI * g.powi(3) / 3.0;
        let ea = s + 2.0 * m * g + 4.0 * PI * g * g;
        let (v, ar) = vol_area(mo.shape());
        let ve = (v - ev).abs() / ev;
        let ae = (ar - ea).abs() / ea;
        println!("{label}: V={v:.10} (rel={ve:.2e}) A={ar:.10} (rel={ae:.2e})");
        assert!(ve < 1e-7, "{label} vol rel={ve:.2e}");
        assert!(ae < 1e-7, "{label} area rel={ae:.2e}");
    }

    // Sphere open at a cut probes
    for (label, radius, height, thickness) in [
        ("sphere radius=1e-4", 1e-4_f64, 1.6e-4_f64, 2e-5_f64),
        ("sphere height=1e-5", 5.0, 1e-5, 2e-6),
        ("sphere thickness=5e-6", 5.0, 8.0, 5e-6),
        ("sphere height=high-1e-6", 5.0, 10.0 - 1e-5, 1.0),
        ("sphere sealed", 5.0, 9.5, 1.0),
    ] {
        let cut_z: f64 = height - radius;
        let vmax = (cut_z / radius).clamp(-1.0, 1.0).asin();
        let solid = MakeOneAxis::sphere_lat(radius, -FRAC_PI_2, vmax)
            .unwrap()
            .solid()
            .unwrap()
            .into_shape();
        let flat = all_faces(&solid)
            .into_iter()
            .find(|f| {
                matches!(
                    bt::surface_transformed(f).ok().flatten().as_deref(),
                    Some(Surface::Plane(_))
                )
            })
            .unwrap();
        let mut maker = MakeThickSolid::new();
        maker.make_thick_solid_by_join(
            &solid,
            &[flat],
            -thickness,
            1e-7,
            OffsetMode::Skin,
            true,
            false,
            JoinType::Arc,
            false,
        );
        assert!(maker.is_done(), "{label}: MakeThickSolid declined");
        let ri = radius - thickness;
        let hi = (height - thickness).min(2.0 * ri);
        let ev = PI * height * height * (3.0 * radius - height) / 3.0
            - PI * hi * hi * (3.0 * ri - hi) / 3.0;
        let ea = 2.0 * PI * radius * height
            + 2.0 * PI * ri * hi
            + PI * (height * (2.0 * radius - height) - hi * (2.0 * ri - hi));
        let (v, ar) = vol_area(maker.shape());
        let ve = (v - ev).abs() / ev;
        let ae = (ar - ea).abs() / ea;
        println!("{label}: V={v:.12e} (rel={ve:.2e}) A={ar:.12e} (rel={ae:.2e})");
        assert!(ve < 1e-7, "{label} vol rel={ve:.2e}");
        assert!(ae < 1e-7, "{label} area rel={ae:.2e}");
    }
}

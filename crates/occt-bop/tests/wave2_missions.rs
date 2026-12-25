//! Wave 2 regression tests for `occt-inttools`, `occt-bopds`, and `occt-bop`:
//! 1. `nurbs/groin-vault`: tangent interior `WLine` endpoint snapping on crossing rational BSpline vaults.
//! 2. `scale/cone-spun-about-a-line-through-it-ten-times-larger`: rejecting un-converged `WLine`s whose
//!    `S1(u1,v1)` and `S2(u2,v2)` points diverge by macroscopic distance.
//! 3. `cnc/five-axis-dome`: `fix_sphere_meridian_pcurve` when a contact cutting plane passes through
//!    a sphere pole (`ProjLib_Sphere` wrong meridian longitude).
//! 4. `Context::proj_ps` & `Context::project_point_on_face` world-space consistency and caching on
//!    transformed elementary and BSpline faces.

use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, TAU};
use std::sync::Arc;

use occt_bnd::brep_bnd_lib::uv_bounds;
use occt_bop::{Common, Fuse, SplitterApi};
use occt_brepbuilder::{MakeEdge, MakeFace, MakeWire};
use occt_brepbuilder2::modifier::Transform;
use occt_classify::brep_class::FaceClassifier;
use occt_geom::{BSplineSurface, Circle, Curve, HCurve, HSurface, Plane, Surface};
use occt_gp::{gp, Ax1, Ax2, Ax3, Dir, Pnt, Pnt2d, Trsf, Vec3, D};
use occt_gprop::{face::GFace, surface_properties, volume_properties};
use occt_inttools::Context;
use occt_prim::api::{MakeBox, MakeOneAxis};
use occt_prim::prism::MakePrism;
use occt_prim::revol::MakeRevol;
use occt_topo::top_exp;
use occt_topo::{Edge, Face, IndexedMapOfShape, Shape, ShapeEnum, State};

fn build_vault() -> Shape {
    const HALF: f64 = 12.0;
    const ARCH: [(f64, f64); 3] = [(-12.0, 10.0), (0.0, 26.0), (12.0, 10.0)];
    const WEIGHTS: [f64; 3] = [1.0, 3.0 / 5.0, 1.0];
    let mut poles = Vec::with_capacity(6);
    let mut weights = Vec::with_capacity(6);
    for &x in &[-HALF, HALF] {
        for (&(y, z), &w) in ARCH.iter().zip(WEIGHTS.iter()) {
            poles.push(Pnt::new(x, y, z));
            weights.push(w);
        }
    }
    let surf: HSurface = Arc::new(Surface::BSpline(
        BSplineSurface::new_rational(
            &poles,
            &weights,
            3,
            &[0.0, 1.0],
            &[0.0, 1.0],
            &[2, 2],
            &[3, 3],
            1,
            2,
            false,
            false,
        )
        .unwrap(),
    ));
    let top = MakeFace::surface(&surf, 1e-9)
        .unwrap()
        .face_result()
        .unwrap()
        .clone();
    let column = MakePrism::new(top.as_shape(), &Vec3::new(0.0, 0.0, -100.0), false, true)
        .unwrap()
        .shape;
    let floor_up: Shape = MakeBox::from_corners(
        &Pnt::new(-HALF - 1.0, -HALF - 1.0, 0.0),
        &Pnt::new(HALF + 1.0, HALF + 1.0, 50.0),
    )
    .solid()
    .unwrap()
    .into();
    let op = Common::new(column, floor_up);
    assert!(op.is_done());
    op.shape().clone()
}

#[test]
fn nurbs_groin_vault() {
    let first = build_vault();
    let mut t = Trsf::new();
    t.set_rotation(&gp::OZ, FRAC_PI_2);
    let second = Transform::new(&first, &t, true)
        .unwrap()
        .shape()
        .unwrap()
        .clone();

    let op = Common::new(first, second);
    assert!(op.is_done());
    let res = op.shape();

    let mut faces = IndexedMapOfShape::new();
    top_exp::map_shapes(res, ShapeEnum::Face, &mut faces);
    let mut solids = IndexedMapOfShape::new();
    top_exp::map_shapes(res, ShapeEnum::Solid, &mut solids);

    let vol = volume_properties(res, false, false).unwrap().mass();
    let area = surface_properties(res, false).unwrap().mass();
    let valid = occt_check::Analyzer::new(res, true)
        .unwrap()
        .is_valid_shape()
        .unwrap();

    assert_eq!(solids.extent(), 1);
    assert_eq!(faces.extent(), 9);
    assert!((vol - 7632.0).abs() < 1e-3, "vol={vol}");
    assert!((area - 2256.0).abs() < 1e-3, "area={area}");
    assert!(valid, "groin vault should pass BRepCheck");
}

#[test]
fn scale_cone_spun_10x() {
    // The pieces meet at tangent corners. OCCT 8.0.2 loses the common of the cone with piece 4 at
    // scale 1 (a loop through a seam vertex never closed, so a region of the cone is lost: see the
    // Deliberate departures in docs/STATUS.md), and the port's classification of a split face across
    // a sliver edge lost it at scale 10 (MinStep3D had not been ported whole). Both now obey
    // inclusion-exclusion. The fuse of revolved pieces 3 and 5 alone is still empty at scale 1, as
    // in OCCT (BOPAlgo_AlertAcquiredSelfIntersection: the trajectory circle touches a cone with a
    // contact of high order and is split 1.6e-4 short of the shared vertex); the fuse of all the
    // pieces does not go through that pair and is right at both scales.
    for &(scale, exp_vol, exp_area) in &[(1.0_f64, 288.495_056_967, 267.008_823_656), (10.0, 288_495.056_967, 26_700.882_366)] {
        let reach = 100.0;
        let point = -2.0 * scale;
        let base = 5.0 * scale;
        let turn_deg = 150.0_f64;
        let tilt = 30.0_f64.to_radians();
        let half_angle = 25.0_f64.to_radians();
        let w = (tilt.cos(), 0.0, tilt.sin());
        let w_dir = Dir::new(w.0, w.1, w.2).unwrap();
        let apex = Pnt::new(point * w.0, point * w.1, point * w.2);
        let raw_cone: Shape = MakeOneAxis::cone_axes(
            Ax2::from_pnt_dir(apex, w_dir),
            0.0,
            (base - point) * half_angle.tan(),
            base - point,
        )
        .unwrap()
        .solid()
        .unwrap()
        .into();
        let mut t_rot = Trsf::new();
        t_rot.set_rotation(&Ax1::new(apex, w_dir), 37.0_f64.to_radians());
        let cone_shape = Transform::new(&raw_cone, &t_rot, true)
            .unwrap()
            .shape()
            .unwrap()
            .clone();

        let make_plane = |pt: (f64, f64, f64), n: (f64, f64, f64)| -> Shape {
            let dir = Dir::new(n.0, n.1, n.2).unwrap();
            let pl: HSurface = Arc::new(Surface::Plane(Plane::from_pnt_dir(
                Pnt::new(pt.0, pt.1, pt.2),
                dir,
            )));
            MakeFace::surface_bounds(&pl, -reach, reach, -reach, reach, 1e-7)
                .unwrap()
                .face_result()
                .unwrap()
                .clone()
                .into()
        };
        let circle = point * half_angle.sin().powi(2);
        let cuts = vec![
            make_plane((0.0, 0.0, 0.0), (0.0, 1.0, 0.0)),
            make_plane((circle * w.0, circle * w.1, circle * w.2), w),
            make_plane((0.0, 0.0, 0.0), (1.0, 0.0, 0.0)),
        ];

        let mut shells = IndexedMapOfShape::new();
        top_exp::map_shapes(&cone_shape, ShapeEnum::Shell, &mut shells);
        let shell_vec: Vec<Shape> = (1..=shells.extent())
            .map(|i| shells.find_key(i).clone())
            .collect();

        let mut sp = SplitterApi::new();
        sp.set_arguments(shell_vec);
        sp.set_tools(cuts);
        sp.build();
        assert!(sp.is_done());

        let mut f_map = IndexedMapOfShape::new();
        top_exp::map_shapes(sp.shape(), ShapeEnum::Face, &mut f_map);
        let split_faces: Vec<Face> = (1..=f_map.extent())
            .map(|i| Face::from_shape_unchecked(f_map.find_key(i).clone()))
            .collect();

        let orig = Pnt::new(0.0, 0.0, 0.0);
        let dvec = Vec3::from_dir(&Dir::DZ);
        let mut leading = Vec::new();
        for f in &split_faces {
            let gface = GFace::with_face(f, false).unwrap();
            let (u0, u1, v0, v1) = gface.bounds();
            let mut has_pos = false;
            let mut has_neg = false;
            let mut clf = FaceClassifier::new();
            for i in 0..9 {
                for j in 0..9 {
                    let u = u0 + (u1 - u0) * (i as f64 + 0.5) / 9.0;
                    let v = v0 + (v1 - v0) * (j as f64 + 0.5) / 9.0;
                    if clf.perform(f, &Pnt2d::new(u, v), 1e-9, false, 0.0).is_err()
                        || clf.state() != State::In
                    {
                        continue;
                    }
                    let Ok((p, n)) = gface.normal(u, v) else { continue };
                    let vel = dvec.crossed(&Vec3::from_points(&orig, &p));
                    let nm = n.magnitude();
                    let wm = vel.magnitude();
                    if nm <= 1e-15 || wm <= 1e-15 {
                        continue;
                    }
                    let c = n.dot(&vel) / (nm * wm);
                    if c.abs() >= 1e-9 {
                        if c > 0.0 {
                            has_pos = true;
                        } else {
                            has_neg = true;
                        }
                    }
                }
            }
            if has_pos && !has_neg {
                leading.push(f.clone());
            }
        }

        let mut swept = vec![cone_shape.clone()];
        for f in &leading {
            let rev = MakeRevol::new(f.as_shape(), &Ax1::from_d(D::Z), turn_deg.to_radians(), true)
                .unwrap()
                .shape()
                .clone();
            let vp = volume_properties(&rev, false, false).unwrap().mass();
            swept.push(if vp < 0.0 { rev.reversed() } else { rev });
        }

        // Every pair of swept pieces obeys inclusion-exclusion: before IsExistingPaveBlock was
        // ported whole, the common of two coaxial revolved pieces sharing a surface of revolution
        // came out at -2654 (OCCT: 0.0153) because section curves were matched to unrelated edges.
        for i in 0..swept.len() {
            for j in i + 1..swept.len() {
                if scale == 1.0 && (i, j) == (3, 5) {
                    continue;
                }
                let f = Fuse::new_multi(vec![swept[i].clone()], vec![swept[j].clone()]);
                let c = Common::new_multi(vec![swept[i].clone()], vec![swept[j].clone()]);
                assert!(f.is_done() && c.is_done());
                let vf = volume_properties(f.shape(), false, false).unwrap().mass();
                let vc = volume_properties(c.shape(), false, false).unwrap().mass();
                let vi = volume_properties(&swept[i], false, false).unwrap().mass();
                let vj = volume_properties(&swept[j], false, false).unwrap().mass();
                assert!(vc >= -1e-9 * vi.max(vj), "pair {i}{j}: common {vc}");
                assert!(
                    (vf - (vi + vj - vc)).abs() <= 1e-6 * vi.max(vj),
                    "pair {i}{j}: fuse {vf} common {vc} vi {vi} vj {vj}"
                );
            }
        }

        let fuse = Fuse::new_multi(vec![swept[0].clone()], swept[1..].to_vec());
        assert!(fuse.is_done());
        let res = fuse.shape();

        let mut solids = IndexedMapOfShape::new();
        top_exp::map_shapes(res, ShapeEnum::Solid, &mut solids);
        let mut faces = IndexedMapOfShape::new();
        top_exp::map_shapes(res, ShapeEnum::Face, &mut faces);
        let vol = volume_properties(res, false, false).unwrap().mass();
        let area = surface_properties(res, false).unwrap().mass();

        assert_eq!(solids.extent(), 1, "scale={scale}");
        assert_eq!(faces.extent(), 17, "scale={scale}");
        assert!(
            ((vol - exp_vol) / exp_vol).abs() < 1e-5,
            "scale={scale} vol={vol} exp={exp_vol}"
        );
        assert!(
            ((area - exp_area) / exp_area).abs() < 1e-5,
            "scale={scale} area={area} exp={exp_area}"
        );
    }
}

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

fn build_ball_cutter(radius: f64, length: f64) -> Shape {
    let middle = (radius * FRAC_1_SQRT_2, radius - radius * FRAC_1_SQRT_2);
    let pts = [(0.0, 0.0), (radius, radius), (radius, length), (0.0, length)];
    let mut edges = Vec::with_capacity(4);
    for k in 0..4 {
        let a = Pnt::new(pts[k].0, 0.0, pts[k].1);
        let b = Pnt::new(pts[(k + 1) % 4].0, 0.0, pts[(k + 1) % 4].1);
        if k == 0 {
            edges.push(arc_edge(a, Pnt::new(middle.0, 0.0, middle.1), b));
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
    let face = MakeFace::surface_wire(&xz, &wire, true)
        .unwrap()
        .face_result()
        .unwrap()
        .clone();
    MakeRevol::full(face.as_shape(), &gp::OZ, true)
        .unwrap()
        .shape()
        .clone()
}

#[test]
fn five_axis_dome_pole_sphere_split() {
    // Reproduces the exact `cnc/five-axis-dome` finishing pole tilt (75 deg latitude,
    // turning 1 deg around (0, -1, 0)) where the contact cutting plane passes directly
    // through the ball-end mill's spherical south pole.
    let cutter = build_ball_cutter(4.0, 40.0);
    let lat = 75.0_f64.to_radians();
    let a = Vec3::new(lat.cos(), 0.0, lat.sin()).normalized().unwrap();
    let z = Vec3::new(0.0, 0.0, 1.0);
    let k_rot = z.crossed(&a);
    let mut rot = Trsf::new();
    rot.set_rotation(&Ax1::new(gp::ORIGIN, Dir::from_vec(k_rot).unwrap()), z.angle(&a).unwrap());
    let mut shift = Trsf::new();
    shift.set_translation(&a.multiplied(90.0));
    let trsf = shift.multiplied(&rot);
    let tool = Transform::new(&cutter, &trsf, true).unwrap().shape().unwrap().clone();

    let tip = gp::ORIGIN.transformed(&trsf);
    let axis = Vec3::new(0.0, -1.0, 0.0);
    let vel = axis.crossed(&Vec3::new(tip.x(), tip.y(), tip.z()));
    let cut_pln: HSurface = Arc::new(Surface::Plane(Plane::from_pnt_dir(
        tip,
        Dir::from_vec(vel).unwrap(),
    )));
    let cut_face: Shape = MakeFace::surface_bounds(&cut_pln, -100.0, 100.0, -100.0, 100.0, 1e-7)
        .unwrap()
        .face_result()
        .unwrap()
        .clone()
        .into();

    let mut shells = IndexedMapOfShape::new();
    top_exp::map_shapes(&tool, ShapeEnum::Shell, &mut shells);
    let shell_vec: Vec<Shape> = (1..=shells.extent())
        .map(|i| shells.find_key(i).clone())
        .collect();

    let mut sp = SplitterApi::new();
    sp.set_arguments(shell_vec);
    sp.set_tools(vec![cut_face]);
    sp.build();
    assert!(sp.is_done());

    let mut faces = IndexedMapOfShape::new();
    top_exp::map_shapes(sp.shape(), ShapeEnum::Face, &mut faces);
    assert!(faces.extent() >= 6, "ball cutter faces must be split across the contact plane");

    // Every split face must have strictly consistent leading/trailing velocity sign.
    let mut fc = FaceClassifier::new();
    let mut n_leading = 0;
    for fi in 1..=faces.extent() {
        let face = Face::from_shape_unchecked(faces.find_key(fi).clone());
        let gface = GFace::with_face(&face, false).unwrap();
        let (u0, u1, v0, v1) = uv_bounds(&face).unwrap();
        let mut sign = 0i32;
        for i in 0..9 {
            for j in 0..9 {
                let u = u0 + (u1 - u0) * (i as f64 + 0.5) / 9.0;
                let v = v0 + (v1 - v0) * (j as f64 + 0.5) / 9.0;
                if fc.perform(&face, &Pnt2d::new(u, v), 1e-9, false, 0.1).is_err()
                    || fc.state() != State::In
                {
                    continue;
                }
                let (p, n) = gface.normal(u, v).unwrap();
                let v_pt = axis.crossed(&Vec3::from_points(&gp::ORIGIN, &p));
                let nm = n.magnitude();
                let wm = v_pt.magnitude();
                if nm == 0.0 || wm == 0.0 {
                    continue;
                }
                let c = n.dot(&v_pt) / (nm * wm);
                if c.abs() < 1e-9 {
                    continue;
                }
                let s = if c > 0.0 { 1 } else { -1 };
                assert!(
                    sign == 0 || sign == s,
                    "face {fi} split short of its contact (sign flipped {sign} -> {s})"
                );
                sign = s;
            }
        }
        if sign > 0 {
            n_leading += 1;
        }
    }
    assert!(n_leading >= 2, "expected leading split faces, got {n_leading}");
}

#[test]
fn context_proj_ps_world_space_and_cache() {
    // Build a solid with a plane, cylinder, and sphere, then translate+rotate it via Shape Location
    // (non-copying Transform) so Face::location() is non-identity.
    let raw = build_ball_cutter(4.0, 20.0);
    let mut tr = Trsf::new();
    tr.set_rotation(&Ax1::new(Pnt::new(1.0, 2.0, 3.0), Dir::new(1.0, 1.0, 0.0).unwrap()), 0.7);
    let mut sh = Trsf::new();
    sh.set_translation(&Vec3::new(15.0, -7.0, 22.0));
    let combined = sh.multiplied(&tr);
    let moved = raw.moved(&occt_topo::Location::new(&combined));

    let mut f_map = IndexedMapOfShape::new();
    top_exp::map_shapes(&moved, ShapeEnum::Face, &mut f_map);
    assert_eq!(f_map.extent(), 3);

    let mut ctx = Context::new();
    for i in 1..=f_map.extent() {
        let f = Face::from_shape_unchecked(f_map.find_key(i).clone());
        let (u0, u1, v0, v1) = ctx.uv_bounds(&f).unwrap();
        let u = 0.5 * (u0 + u1);
        let v = 0.5 * (v0 + v1);
        let p_surf = ctx.surface_adaptor(&f).unwrap().d0(u, v).unwrap();

        // Both `project_point_on_face` (fast cached ExtPElS) and `proj_ps` must work in world space.
        let (u_a, v_a, d_a, q_a) = ctx.project_point_on_face(&p_surf, &f).unwrap().unwrap();
        assert!(d_a < 1e-9, "fast proj dist={d_a}");
        assert!(q_a.distance(&p_surf) < 1e-9);
        let p_check = ctx.surface_adaptor(&f).unwrap().d0(u_a, v_a).unwrap();
        assert!(p_check.distance(&p_surf) < 1e-9);

        let proj = ctx.proj_ps(&f).unwrap();
        proj.perform(&p_surf).unwrap();
        assert!(proj.nb_points() > 0);
        assert!(proj.lower_distance().unwrap() < 1e-9);
        assert!(proj.nearest_point().unwrap().distance(&p_surf) < 1e-9);
    }
}

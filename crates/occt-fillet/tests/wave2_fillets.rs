use std::f64::consts::PI;
use std::sync::Arc;

use occt_bop::{Common, Cut, Fuse};
use occt_brepadaptor::BRepAdaptorCurve;
use occt_brepbuilder::{MakeEdge, MakeFace, MakeSolid, MakeWire};
use occt_brepbuilder2::brep_lib::orient_closed_solid;
use occt_brepbuilder2::modifier::Transform;
use occt_check::Analyzer;
use occt_fillet::MakeFillet;
use occt_geom::{BezierSurface, Circle, Curve, GeomCurve, GeomSurface, Plane, Surface};
use occt_gp::{gp, Ax2, Dir, Pnt, Trsf, Vec3};
use occt_gprop::brep_gprop;
use occt_prim::api::MakeBox;
use occt_prim::prism::MakePrism;
use occt_prim::MakeRevol;
use occt_sewing::Sewing;
use occt_topo::brep::tool as bt;
use occt_topo::top_exp::{self, Explorer};
use occt_topo::topods::edge as to_edge;
use occt_topo::{Edge, Face, IndexedMapOfShape, Shape, ShapeEnum, Shell};

fn all_edges(s: &Shape) -> Vec<Edge> {
    let mut map = IndexedMapOfShape::new();
    top_exp::map_shapes(s, ShapeEnum::Edge, &mut map);
    (1..=map.extent())
        .filter_map(|i| to_edge(map.find_key(i)).ok())
        .filter(|e| !bt::degenerated(e))
        .collect()
}

fn edge_midpoint(e: &Edge) -> Option<Pnt> {
    let (Some(c), a, b) = bt::curve_transformed(e).ok()? else {
        return None;
    };
    c.value(0.5 * (a + b)).ok()
}

fn vol_and_area(s: &Shape) -> (f64, f64) {
    let (vp, _) = brep_gprop::volume_properties_gk(s, 1e-8, false, true, false, false, false)
        .expect("volume_properties_gk");
    let (sp, _) = brep_gprop::surface_properties_eps(s, 1e-8, false).expect("surface_properties_eps");
    (vp.mass(), sp.mass())
}

fn check_valid(label: &str, s: &Shape) {
    let ana = match Analyzer::new(s, true) {
        Ok(a) => a,
        Err(occt_check::Error::NotImplemented(_)) => Analyzer::new(s, false).unwrap(),
        Err(e) => panic!("{label}: Analyzer::new failed: {e}"),
    };
    let ok = ana.is_valid(s).unwrap();
    if !ok {
        let mut details = Vec::new();
        for i in 1..=ana.extent() {
            if let Some(r) = ana.result_at(i) {
                let k = ana.find_key(i);
                for st in r.status() {
                    if *st != occt_check::Status::NoError {
                        let msg = format!("{:?}:{:?}", k.shape_type(), st);
                        if !details.contains(&msg) {
                            details.push(msg);
                        }
                    }
                }
            }
        }
        panic!("{label}: BRepCheck failed: {details:?}");
    }
}

fn polygon_face(pts: &[Pnt]) -> Face {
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
    let n = Vec3::from_points(&pts[0], &pts[1])
        .crossed(&Vec3::from_points(&pts[0], &pts[2]))
        .normalized()
        .unwrap();
    let pl = Arc::new(Surface::Plane(Plane::from_pnt_dir(pts[0], Dir::from_vec(n).unwrap())));
    MakeFace::surface_wire(&pl, &w, true).unwrap().face_result().unwrap().clone()
}

fn inset(corners: &[[f64; 2]], d: f64) -> Vec<[f64; 2]> {
    let n = corners.len();
    let side = |k: usize| {
        let (a, b) = (corners[k], corners[(k + 1) % n]);
        let l = (b[0] - a[0]).hypot(b[1] - a[1]);
        let t = [(b[0] - a[0]) / l, (b[1] - a[1]) / l];
        ([a[0] - t[1] * d, a[1] + t[0] * d], t)
    };
    (0..n)
        .map(|k| {
            let ((p, u), (q, v)) = (side((k + n - 1) % n), side(k));
            let s = ((q[0] - p[0]) * v[1] - (q[1] - p[1]) * v[0]) / (u[0] * v[1] - u[1] * v[0]);
            [p[0] + s * u[0], p[1] + s * u[1]]
        })
        .collect()
}

fn drafted_polygon(pts_ccw: &[[f64; 2]], z_ref: f64, z_lo: f64, z_hi: f64, draft_deg: f64) -> Shape {
    let t = draft_deg.to_radians().tan();
    let lo = inset(pts_ccw, (z_ref - z_lo) * t);
    let hi = inset(pts_ccw, (z_ref - z_hi) * t);
    let n = pts_ccw.len();
    let mut sewing = Sewing::new(1e-5, true, true, true, false);
    let lo_pts: Vec<Pnt> = lo.iter().map(|&[x, y]| Pnt::new(x, y, z_lo)).collect();
    let hi_pts: Vec<Pnt> = hi.iter().map(|&[x, y]| Pnt::new(x, y, z_hi)).collect();
    let mut lo_rev = lo_pts.clone();
    lo_rev.reverse();
    sewing.add(polygon_face(&lo_rev).as_shape()).unwrap();
    sewing.add(polygon_face(&hi_pts).as_shape()).unwrap();
    for k in 0..n {
        let kn = (k + 1) % n;
        let side = polygon_face(&[lo_pts[k], lo_pts[kn], hi_pts[kn], hi_pts[k]]);
        sewing.add(side.as_shape()).unwrap();
    }
    sewing.perform().unwrap();
    let ex = Explorer::find(sewing.sewed_shape(), ShapeEnum::Shell);
    let shell = Shell::from_shape_unchecked(ex.current().clone());
    let mut solid = MakeSolid::from_shells(&[shell]).unwrap().solid().clone();
    orient_closed_solid(&mut solid).unwrap();
    solid.into_shape()
}

#[test]
fn case3_bezier_dome_one_edge() {
    let side = 20.0;
    let heights: [[f64; 4]; 4] = [
        [4.0, 6.0, 7.0, 5.0],
        [6.0, 14.0, 12.0, 7.0],
        [5.0, 13.0, 16.0, 8.0],
        [3.0, 6.0, 8.0, 6.0],
    ];
    let mut poles = Vec::with_capacity(16);
    for (i, row) in heights.iter().enumerate() {
        for (j, &z) in row.iter().enumerate() {
            poles.push(Pnt::new(side * (i as f64) / 3.0, side * (j as f64) / 3.0, z));
        }
    }
    let surf = Arc::new(Surface::Bezier(BezierSurface::new(&poles, 4).unwrap()));
    let dome = MakeFace::surface(&surf, 1e-9).unwrap().face_result().unwrap().clone();
    let column = MakePrism::new(dome.as_shape(), &Vec3::new(0.0, 0.0, -2.0 * side), false, true)
        .unwrap()
        .shape;
    let floor_up = MakeBox::from_corners(&Pnt::new(-1.0, -1.0, 0.0), &Pnt::new(side + 1.0, side + 1.0, 2.0 * side))
        .solid()
        .unwrap()
        .into_shape();
    let block = Common::new(column, floor_up).shape().clone();
    let (v0, a0) = vol_and_area(&block);
    println!("block before fillet: vol={v0:.9}, area={a0:.9}");
    let edges: Vec<_> = all_edges(&block)
        .into_iter()
        .filter(|e| {
            let (v1, v2) = top_exp::vertices(e, false);
            if v1.is_null() || v2.is_null() { return false; }
            let p1 = bt::pnt(&v1);
            let p2 = bt::pnt(&v2);
            p1.y().abs() < 1e-9 && p1.z() > 1.0 && p2.y().abs() < 1e-9 && p2.z() > 1.0
        })
        .collect();
    let mut mk = MakeFillet::new(block);
    for e in &edges { mk.add_radius(1.0, e); }
    mk.build();
    assert!(mk.is_done(), "bezier-dome-one-edge failed: {:?}", mk.last_error());
    let res = mk.shape().unwrap();
    let (v, a) = vol_and_area(res);
    let mut fmap = IndexedMapOfShape::new();
    top_exp::map_shapes(res, ShapeEnum::Face, &mut fmap);
    println!("res has {} faces", fmap.extent());
    for i in 1..=fmap.extent() {
        let f = occt_topo::topods::face(fmap.find_key(i)).unwrap();
        let (sp, _) = brep_gprop::surface_properties_eps(f.as_shape(), 1e-6, false).unwrap();
        let stype = format!("{:?}", occt_brepadaptor::BRepAdaptorSurface::new(&f, false).unwrap().get_type());
        println!("  face {i}: {stype} ori={:?} area={:.4}", f.as_shape().orientation(), sp.mass());
    }
    println!("bezier-dome-one-edge: vol={v:.9} (exp 3149.170713175, rel={:.3e}), area={a:.9} (exp 1307.507498975, rel={:.3e})",
        (v - 3149.170713175).abs() / 3149.170713175,
        (a - 1307.507498975).abs() / 1307.507498975);
    check_valid("bezier-dome-one-edge", res);
}

#[test]
fn case1_pocket_floor_eased() {
    let (a, r, floor, top, round) = (25.0, 4.0, 6.0, 16.0, 6.0);
    let c = a - r;
    let line = |p0: (f64, f64), p1: (f64, f64)| -> Edge {
        MakeEdge::from_points(&Pnt::new(p0.0, p0.1, 0.0), &Pnt::new(p1.0, p1.1, 0.0))
            .unwrap().edge().unwrap().clone()
    };
    let arc = |cx: f64, cy: f64, a0: f64, a1: f64| -> Edge {
        let circ = Arc::new(Curve::Circle(Circle::new(
            Ax2::from_pnt_dir(Pnt::new(cx, cy, 0.0), gp::DZ), r,
        ).unwrap()));
        MakeEdge::curve_params(&circ, a0, a1).unwrap().edge().unwrap().clone()
    };
    let edges = vec![
        line((-c, -a), (0.0, -a)),
        line((0.0, -a), (c, -a)),
        arc(c, -c, -0.5 * PI, 0.0),
        line((a, -c), (a, 0.0)),
        line((a, 0.0), (a, c)),
        arc(c, c, 0.0, 0.5 * PI),
        line((c, a), (0.0, a)),
        line((0.0, a), (-c, a)),
        arc(-c, c, 0.5 * PI, PI),
        line((-a, c), (-a, 0.0)),
        line((-a, 0.0), (-a, -c)),
        arc(-c, -c, PI, 1.5 * PI),
    ];
    let wire = MakeWire::from_edges(&edges).unwrap().wire().unwrap().clone();
    let pl = Arc::new(Surface::Plane(Plane::from_pnt_dir(Pnt::new(0.0, 0.0, 0.0), gp::DZ)));
    let face = MakeFace::surface_wire(&pl, &wire, true).unwrap().face_result().unwrap().clone();
    let prism = MakePrism::new(face.as_shape(), &Vec3::new(0.0, 0.0, top - floor + 1.0), false, true)
        .unwrap().shape;
    let tr = Trsf::translation(&Vec3::new(0.0, 0.0, floor));
    let pocket = Transform::new(&prism, &tr, true).unwrap().shape().unwrap().clone();
    let block = MakeBox::from_corners(&Pnt::new(-40.0, -40.0, 0.0), &Pnt::new(40.0, 40.0, top))
        .solid().unwrap().into_shape();
    let part = Cut::new(block, pocket).shape().clone();
    let rim: Vec<Edge> = all_edges(&part).into_iter().filter(|e| {
        let Ok((Some(c), a0, b0)) = bt::curve_transformed(e) else { return false };
        (0..=8).all(|k| {
            let t = a0 + (b0 - a0) * (k as f64) / 8.0;
            c.value(t).is_ok_and(|p| (p.z() - floor).abs() < 1e-7)
        })
    }).collect();
    let mut mk = MakeFillet::new(part);
    for edge in &rim {
        let is_line = matches!(BRepAdaptorCurve::new(edge).map(|c| c.get_type()), Ok(occt_geom::CurveType::Line));
        if is_line {
            let (v1, _) = top_exp::vertices(edge, false);
            let first = bt::pnt(&v1);
            let at_middle = first.x().abs() < 1e-7 || first.y().abs() < 1e-7;
            if at_middle {
                mk.add_variable(round, r, edge);
            } else {
                mk.add_variable(r, round, edge);
            }
        } else {
            mk.add_radius(r, edge);
        }
    }
    mk.build();
    assert!(mk.is_done(), "pocket-floor-eased failed: {:?}", mk.last_error());
    let res = mk.shape().unwrap();
    let (v, ar) = vol_and_area(res);
    println!("pocket-floor-eased: vol={v:.9} (exp 78517.711235283), area={ar:.9} (exp 19441.070085774)");
    check_valid("pocket-floor-eased", res);
}

#[test]
fn case4_vane_on_spherical_crown() {
    let (radius, rim, sphere, half, end_a, end_b, bottom, top, round): (f64, f64, f64, f64, f64, f64, f64, f64, f64) =
        (100.0, 3.0, 800.0, 2.0, 22.0, 88.0, 1.0, 31.0, 2.0);
    let centre = rim - (sphere * sphere - radius * radius).sqrt();
    let peak = centre + sphere;
    let seg = |a: Pnt, b: Pnt| MakeEdge::from_points(&a, &b).unwrap().edge().unwrap().clone();
    let crown_ax = Ax2::new(Pnt::new(0.0, 0.0, centre), Dir::new(0.0, -1.0, 0.0).unwrap(), gp::DX).unwrap();
    let crown_circ = Arc::new(Curve::Circle(Circle::new(crown_ax, sphere).unwrap()));
    let t_rim = (rim - centre).atan2(radius);
    let crown_arc = MakeEdge::curve_params(&crown_circ, t_rim, 0.5 * PI).unwrap().edge().unwrap().clone();
    let disc_wire = MakeWire::from_edges(&[
        seg(Pnt::new(0.0, 0.0, 0.0), Pnt::new(radius, 0.0, 0.0)),
        seg(Pnt::new(radius, 0.0, 0.0), Pnt::new(radius, 0.0, rim)),
        crown_arc,
        seg(Pnt::new(0.0, 0.0, peak), Pnt::new(0.0, 0.0, 0.0)),
    ]).unwrap().wire().unwrap().clone();
    let xz_plane = Arc::new(Surface::Plane(Plane::from_pnt_dir(Pnt::new(0.0, 0.0, 0.0), gp::DY)));
    let disc_face = MakeFace::surface_wire(&xz_plane, &disc_wire, true).unwrap().face_result().unwrap().clone();
    let disc = MakeRevol::new(disc_face.as_shape(), &gp::OZ, 2.0 * PI, true).unwrap().shape().clone();
    let c_right = Arc::new(Curve::Circle(Circle::new(Ax2::from_pnt_dir(Pnt::new(end_b, 0.0, bottom), gp::DZ), half).unwrap()));
    let c_left = Arc::new(Curve::Circle(Circle::new(Ax2::from_pnt_dir(Pnt::new(end_a, 0.0, bottom), gp::DZ), half).unwrap()));
    let foot_wire = MakeWire::from_edges(&[
        seg(Pnt::new(end_a, -half, bottom), Pnt::new(end_b, -half, bottom)),
        MakeEdge::curve_params(&c_right, -0.5 * PI, 0.5 * PI).unwrap().edge().unwrap().clone(),
        seg(Pnt::new(end_b, half, bottom), Pnt::new(end_a, half, bottom)),
        MakeEdge::curve_params(&c_left, 0.5 * PI, 1.5 * PI).unwrap().edge().unwrap().clone(),
    ]).unwrap().wire().unwrap().clone();
    let xy_plane = Arc::new(Surface::Plane(Plane::from_pnt_dir(Pnt::new(0.0, 0.0, bottom), gp::DZ)));
    let foot_face = MakeFace::surface_wire(&xy_plane, &foot_wire, true).unwrap().face_result().unwrap().clone();
    let vane = MakePrism::new(foot_face.as_shape(), &Vec3::new(0.0, 0.0, top - bottom), false, true).unwrap().shape;
    let body = Fuse::new(disc, vane).shape().clone();
    let sphere_center = Pnt::new(0.0, 0.0, centre);
    let picked: Vec<_> = all_edges(&body).into_iter().filter(|e| {
        edge_midpoint(e).is_some_and(|p| {
            let on_sphere = (sphere_center.distance(&p) - sphere).abs() < 1e-6;
            let along = p.x().clamp(end_a, end_b);
            let on_vane = (((p.x() - along).powi(2) + p.y().powi(2)).sqrt() - half).abs() < 1e-6;
            on_sphere && on_vane
        })
    }).collect();
    let mut ef = occt_topo::IndexedDataMapOfShapeListOfShape::new();
    top_exp::map_shapes_and_ancestors(&body, ShapeEnum::Edge, ShapeEnum::Face, &mut ef);
    println!("vane picked {} edges:", picked.len());
    for (idx, e) in picked.iter().enumerate() {
        let (v0, v1) = top_exp::vertices(e, false);
        let p0 = bt::pnt(&v0);
        let p1 = bt::pnt(&v1);
        let idx_e = ef.find_index(e.as_shape());
        let adj = ef.find_from_index(idx_e);
        let ftypes: Vec<String> = adj.iter().map(|s| {
            let f = occt_topo::topods::face(s).unwrap();
            format!("{:?}@0x{:x}", occt_brepadaptor::BRepAdaptorSurface::new(&f, false).unwrap().get_type(), s.tshape_addr() & 0xffff)
        }).collect();
        println!("  e[{idx}]: ({:.3},{:.3},{:.3})->({:.3},{:.3},{:.3}) c={:?} faces={ftypes:?}",
            p0.x(), p0.y(), p0.z(), p1.x(), p1.y(), p1.z(),
            BRepAdaptorCurve::new(e).unwrap().get_type());
    }
    let mut mk = MakeFillet::new(body);
    for e in &picked { mk.add_radius(round, e); }
    mk.build();
    assert!(mk.is_done(), "vane-on-a-spherical-crown failed: {:?}", mk.last_error());
    let res = mk.shape().unwrap();
    let (v, a) = vol_and_area(res);
    println!("vane-on-a-spherical-crown: vol={v:.9} (exp 199664.875954), area={a:.9} (exp 68173.01773885)");
    check_valid("vane-on-a-spherical-crown", res);
}

#[test]
fn case2_drafted_cross() {
    let (height, draft, round, bar_a, bar_b): (f64, f64, f64, f64, f64) = (40.0, 2.0, 8.0, 60.0, 20.0);
    let bar = |a: f64, b: f64| -> Shape {
        let sharp = drafted_polygon(&[[-a, -b], [a, -b], [a, b], [-a, b]], 0.0, 0.0, height, -draft);
        let mut mk = MakeFillet::new(sharp.clone());
        for e in all_edges(&sharp) { mk.add_radius(round, &e); }
        mk.build();
        assert!(mk.is_done(), "bar fillet failed: {:?}", mk.last_error());
        mk.shape().unwrap().clone()
    };
    let b1 = bar(bar_a, bar_b);
    let b2 = bar(bar_b, bar_a);
    let cross = Fuse::new(b1, b2).shape().clone();
    let creases: Vec<_> = all_edges(&cross).into_iter().filter(|e| {
        edge_midpoint(e).is_some_and(|p| {
            (p.x().abs() - p.y().abs()).abs() < 1e-6
                && p.x().abs() < bar_b
                && (p.z() - height / 2.0).abs() < height / 4.0
        })
    }).collect();
    assert_eq!(creases.len(), 4);
    let mut mk = MakeFillet::new(cross);
    for e in &creases { mk.add_radius(round, e); }
    mk.build();
    assert!(mk.is_done(), "drafted-cross failed: {:?}", mk.last_error());
    let res = mk.shape().unwrap();
    let (v, a) = vol_and_area(res);
    let exp_v = 292043.602;
    let exp_a = 29498.9483;
    assert!((v - exp_v).abs() / exp_v < 1e-6, "drafted-cross vol={v} exp={exp_v}");
    assert!((a - exp_a).abs() / exp_a < 1e-6, "drafted-cross area={a} exp={exp_a}");
    check_valid("drafted-cross", res);
}

#[test]
fn case5_nist_ctc_02_all_fillet_stages() {
    let keep_half = |shape: &Shape, on: [f64; 3], keep_normal: [f64; 3]| -> Shape {
        let n = Dir::new(keep_normal[0], keep_normal[1], keep_normal[2]).unwrap();
        let axes = Ax2::from_pnt_dir(Pnt::new(on[0], on[1], on[2]), n);
        let vx = axes.x_direction();
        let vy = axes.y_direction();
        let half_w = 1500.0;
        let depth = 3000.0;
        let corner = Pnt::new(
            on[0] - half_w * (vx.x() + vy.x()),
            on[1] - half_w * (vx.y() + vy.y()),
            on[2] - half_w * (vx.z() + vy.z()),
        );
        let h = MakeBox::from_axes(
            Ax2::new(corner, n, *vx).unwrap(),
            2.0 * half_w,
            2.0 * half_w,
            depth,
        )
        .solid()
        .unwrap()
        .into_shape();
        Common::new(shape.clone(), h).shape().clone()
    };
    let mirror_x = |s: &Shape| -> Shape {
        let t = Trsf::mirror_ax2(&Ax2::from_pnt_dir(Pnt::new(0.0, 0.0, 0.0), Dir::DX));
        Transform::new(s, &t, true).unwrap().shape().unwrap().clone()
    };
    let fillet_all = |s: &Shape, edges: &[Edge], r: f64, label: &str| -> Shape {
        let mut mk = MakeFillet::new(s.clone());
        for e in edges {
            mk.add_radius(r, e);
        }
        mk.build();
        assert!(mk.is_done(), "nist-ctc-02 {label} failed: {:?}", mk.last_error());
        let out = mk.shape().unwrap().clone();
        check_valid(label, &out);
        out
    };

    // 1. hollow(): outer rounded_body (R25) + inner cavity rounded_body (R25)
    let outline: [[f64; 2]; 8] = [
        [-250.0, 0.0], [250.0, 0.0], [250.0, 400.0], [175.0, 530.0],
        [175.0, 780.0], [-175.0, 780.0], [-175.0, 530.0], [-250.0, 400.0],
    ];
    let outer_sharp = drafted_polygon(&outline, 0.0, -330.0, 120.0, 2.0);
    let outer_r = fillet_all(&outer_sharp, &all_edges(&outer_sharp), 25.0, "outer rounded_body");
    let outer = keep_half(&outer_r, [0.0, 0.0, 0.0], [0.0, 0.0, -1.0]);
    let inset_d = 40.0 / 2.0_f64.to_radians().cos();
    let cavity_sharp = drafted_polygon(&inset(&outline, inset_d), 0.0, -290.0, 120.0, 2.0);
    let cavity_r = fillet_all(&cavity_sharp, &all_edges(&cavity_sharp), 25.0, "cavity rounded_body");
    let mut body = Cut::new(outer, cavity_r).shape().clone();

    // 2. Both lugs sequentially: wide lug (non-convex, R10) and narrow lug (convex, R10),
    //    each with wall_edges (R10) and step_edges (R6).
    let splay = 10.0_f64.to_radians().tan();
    let w = |x0: f64, y0: f64, x: f64, up: bool| {
        [x, if up { y0 + (x0 - x) * splay } else { y0 - (x0 - x) * splay }]
    };
    let (s5, c5) = 5.0_f64.to_radians().sin_cos();
    let wall_at = |wall: f64, z: f64| wall + z * 2.0_f64.to_radians().tan();

    struct LugSpec {
        name: &'static str,
        pts: Vec<[f64; 2]>,
        rim: f64,
        step: f64,
        wall: f64,
        y_min: f64,
        y_max: f64,
    }
    let lugs_spec = vec![
        LugSpec {
            name: "wide lug",
            pts: vec![
                w(340.0, 50.0, 225.0, false), [340.0, 50.0], [340.0, 140.0],
                w(340.0, 140.0, 305.0, true), w(340.0, 260.0, 305.0, false),
                [340.0, 260.0], [340.0, 350.0], w(340.0, 350.0, 225.0, true),
            ],
            rim: 340.0,
            step: 270.0,
            wall: 250.0,
            y_min: 50.0,
            y_max: 350.0,
        },
        LugSpec {
            name: "narrow lug",
            pts: vec![
                w(265.0, 574.0, 150.0, false), [265.0, 574.0],
                [265.0, 690.0], w(265.0, 690.0, 150.0, true),
            ],
            rim: 265.0,
            step: 195.0,
            wall: 175.0,
            y_min: 574.0,
            y_max: 690.0,
        },
    ];

    for lug in &lugs_spec {
        let (name, lug_pts, rim, step, wall, y_min, y_max) =
            (lug.name, &lug.pts, &lug.rim, &lug.step, &lug.wall, &lug.y_min, &lug.y_max);
        let piece = keep_half(
            &drafted_polygon(lug_pts, 40.0, -60.0, 80.0, 3.0),
            [*rim, 0.0, -40.0],
            [-s5, 0.0, c5],
        );
        let lug_r = fillet_all(&piece, &all_edges(&piece), 10.0, &format!("{name} solid"));
        let mut l = keep_half(&lug_r, [0.0, 0.0, 40.0], [0.0, 0.0, -1.0]);
        let back = MakeBox::from_corners(
            &Pnt::new(0.0, y_min - 50.0, 0.0),
            &Pnt::new(*step, y_max + 50.0, 45.0),
        )
        .solid()
        .unwrap()
        .into_shape();
        l = Cut::new(l, back).shape().clone();
        let lm = mirror_x(&l);
        body = Fuse::new(body, l).shape().clone();
        body = Fuse::new(body, lm).shape().clone();

        let wall_edges: Vec<Edge> = all_edges(&body)
            .into_iter()
            .filter(|e| {
                edge_midpoint(e).is_some_and(|m| {
                    m.z() < -0.5
                        && m.z() > -95.0
                        && m.y() >= y_min - 35.0
                        && m.y() <= y_max + 35.0
                        && (m.x().abs() - wall_at(*wall, m.z())).abs() < 1.5
                })
            })
            .collect();
        assert!(!wall_edges.is_empty(), "{name}: no wall_edges found");
        body = fillet_all(&body, &wall_edges, 10.0, &format!("{name} wall_edges"));

        let step_edges: Vec<Edge> = all_edges(&body)
            .into_iter()
            .filter(|e| {
                edge_midpoint(e).is_some_and(|m| {
                    m.z().abs() < 1.0
                        && (m.x().abs() - step).abs() < 1.0
                        && m.y() >= y_min - 25.0
                        && m.y() <= y_max + 25.0
                })
            })
            .collect();
        assert!(!step_edges.is_empty(), "{name}: no step_edges found");
        body = fillet_all(&body, &step_edges, 6.0, &format!("{name} step_edges"));
    }

    // 3. side_padded(): +X and -X elliptical 2-half BSpline pads, R10
    {
        let (x0, depth) = (265.0, 35.0);
        let grow = depth * 3.0_f64.to_radians().tan();
        let (yc, zc) = (200.0, -185.0);
        let wt = std::f64::consts::FRAC_1_SQRT_2;
        let semi = |d: [f64; 3], g: f64| if d[1] != 0.0 { 120.0 + g } else { 90.0 + g };
        let halves = [
            [[0.0, 0.0, 1.0], [0.0, 1.0, 0.0], [0.0, 0.0, -1.0]],
            [[0.0, 0.0, -1.0], [0.0, -1.0, 0.0], [0.0, 0.0, 1.0]],
        ];
        let mut surfs = Vec::with_capacity(2);
        for dirs in &halves {
            let at = |x: f64, g: f64| -> Vec<Pnt> {
                let p: Vec<[f64; 3]> = dirs
                    .iter()
                    .map(|&d| [d[0] * semi(d, g), d[1] * semi(d, g), d[2] * semi(d, g)])
                    .collect();
                let q = |v: [f64; 3]| Pnt::new(x, yc + v[1], zc + v[2]);
                let add3 = |a: [f64; 3], b: [f64; 3]| [a[0] + b[0], a[1] + b[1], a[2] + b[2]];
                vec![q(p[0]), q(add3(p[0], p[1])), q(p[1]), q(add3(p[1], p[2])), q(p[2])]
            };
            let near = at(x0, 0.0);
            let far = at(x0 - depth, grow);
            let mut poles = Vec::with_capacity(10);
            let mut weights = Vec::with_capacity(10);
            for i in 0..5 {
                poles.push(near[i]);
                poles.push(far[i]);
                let wi = if i % 2 == 1 { wt } else { 1.0 };
                weights.push(wi);
                weights.push(wi);
            }
            surfs.push(
                occt_geom::BSplineSurface::new_rational(
                    &poles, &weights, 2, &[0.0, 0.5, 1.0], &[0.0, 1.0], &[3, 2, 3], &[2, 2],
                    2, 1, false, false,
                )
                .unwrap(),
            );
        }
        let mut sewing = Sewing::new(1e-5, true, true, true, false);
        for s in &surfs {
            let hs = Arc::new(Surface::BSpline(s.clone()));
            sewing
                .add(MakeFace::surface(&hs, 1e-7).unwrap().face_result().unwrap().as_shape())
                .unwrap();
        }
        for &(v, x) in &[(0.0, x0), (1.0, x0 - depth)] {
            let e0 = MakeEdge::curve(&Arc::new(surfs[0].v_iso(v).unwrap())).unwrap().edge().unwrap().clone();
            let e1 = MakeEdge::curve(&Arc::new(surfs[1].v_iso(v).unwrap())).unwrap().edge().unwrap().clone();
            let wire = MakeWire::from_edges(&[e0, e1]).unwrap().wire().unwrap().clone();
            let pl = Arc::new(Surface::Plane(Plane::new(
                occt_gp::Ax3::new(Pnt::new(x, yc, zc), Dir::DX, Dir::DY).unwrap(),
            )));
            let cap = MakeFace::surface_wire(&pl, &wire, true).unwrap().face_result().unwrap().clone();
            sewing.add(cap.as_shape()).unwrap();
        }
        sewing.perform().unwrap();
        let ex = Explorer::find(sewing.sewed_shape(), ShapeEnum::Shell);
        let shell = Shell::from_shape_unchecked(ex.current().clone());
        let mut sol = MakeSolid::from_shells(&[shell]).unwrap().solid().clone();
        orient_closed_solid(&mut sol).unwrap();
        let pad = sol.into_shape();
        let pad_m = mirror_x(&pad);
        body = Fuse::new(body, pad).shape().clone();
        body = Fuse::new(body, pad_m).shape().clone();
        let edges: Vec<Edge> = all_edges(&body)
            .into_iter()
            .filter(|e| {
                edge_midpoint(e).is_some_and(|m| {
                    m.z() < -80.0
                        && m.z() > -295.0
                        && m.y() > 60.0
                        && m.y() < 340.0
                        && (m.x().abs() - wall_at(250.0, m.z())).abs() < 1.5
                })
            })
            .collect();
        assert_eq!(edges.len(), 4, "side_padded expected 4 edges");
        body = fillet_all(&body, &edges, 10.0, "side_padded");
    }

    // 4. end_padded(): front and back conical circular pads, R10
    {
        let grow = 100.0 + 60.0 * 3.0_f64.to_radians().tan();
        let t2 = 2.0_f64.to_radians().tan();
        for &(face_y, a, is_front) in &[(-40.0, 1.0, true), (820.0, -1.0, false)] {
            let pts = [
                Pnt::new(0.0, face_y, -140.0),
                Pnt::new(0.0, face_y, -140.0 + 100.0),
                Pnt::new(0.0, face_y + 60.0 * a, -140.0 + grow),
                Pnt::new(0.0, face_y + 60.0 * a, -140.0),
            ];
            let face = polygon_face(&pts);
            let pad = MakeRevol::new(
                face.as_shape(),
                &occt_gp::Ax1::new(Pnt::new(0.0, face_y, -140.0), Dir::new(0.0, a, 0.0).unwrap()),
                2.0 * PI,
                true,
            )
            .unwrap()
            .shape()
            .clone();
            body = Fuse::new(body, pad).shape().clone();
            let edges: Vec<Edge> = all_edges(&body)
                .into_iter()
                .filter(|e| {
                    edge_midpoint(e).is_some_and(|m| {
                        let y_wall = if is_front { -m.z() * t2 } else { 780.0 + m.z() * t2 };
                        m.z() < -30.0 && m.z() > -260.0 && m.x().abs() < 120.0 && (m.y() - y_wall).abs() < 1.5
                    })
                })
                .collect();
            assert!(!edges.is_empty(), "end_padded(front={is_front}): no edges found");
            body = fillet_all(&body, &edges, 10.0, &format!("end_padded(front={is_front})"));
        }
    }

    // 5. footed(): 6-gon drafted foot on z = -330, R10
    {
        let foot_pts: [[f64; 2]; 6] = [
            [-135.0, 115.0], [135.0, 115.0], [135.0, 365.0],
            [82.5, 465.0], [-82.5, 465.0], [-135.0, 365.0],
        ];
        let foot = drafted_polygon(&foot_pts, -360.0, -360.0, -320.0, 3.0);
        body = Fuse::new(body, foot).shape().clone();
        let edges: Vec<Edge> = all_edges(&body)
            .into_iter()
            .filter(|e| {
                edge_midpoint(e).is_some_and(|m| {
                    (m.z() + 330.0).abs() < 1.0 && m.x().abs() < 150.0 && m.y() > 100.0 && m.y() < 480.0
                })
            })
            .collect();
        assert_eq!(edges.len(), 6, "footed expected 6 edges");
        body = fillet_all(&body, &edges, 10.0, "footed");
    }

    let (vol, area) = vol_and_area(&body);
    println!("NIST CTC-02 full filleted casting (all 5 stages): vol={vol:.2}, area={area:.2}");
    assert!(vol > 50_000_000.0 && vol < 60_000_000.0, "unexpected casting volume {vol}");
    assert!(area > 1_800_000.0 && area < 2_500_000.0, "unexpected casting area {area}");
}

#[test]
fn case2b_drafted_cross_bspline_ruled_walls() {
    // Reproduces `ThruSections`-built drafted bars whose 4 side faces are degree 1x1 planar
    // BSplineSurface ruled walls rather than analytic `Plane` surfaces.
    let (height, draft, round, bar_a, bar_b): (f64, f64, f64, f64, f64) = (40.0, 2.0, 8.0, 60.0, 20.0);
    let inset_d = height * draft.to_radians().tan();
    let ruled_bar = |a: f64, b: f64| -> Shape {
        let bot = [
            Pnt::new(-a, -b, 0.0),
            Pnt::new(a, -b, 0.0),
            Pnt::new(a, b, 0.0),
            Pnt::new(-a, b, 0.0),
        ];
        let top = [
            Pnt::new(-(a - inset_d), -(b - inset_d), height),
            Pnt::new(a - inset_d, -(b - inset_d), height),
            Pnt::new(a - inset_d, b - inset_d, height),
            Pnt::new(-(a - inset_d), b - inset_d, height),
        ];
        let mut sewing = Sewing::new(1e-5, true, true, true, false);
        let mut bot_rev = bot.to_vec();
        bot_rev.reverse();
        sewing.add(polygon_face(&bot_rev).as_shape()).unwrap();
        sewing.add(polygon_face(&top).as_shape()).unwrap();
        for k in 0..4 {
            let kn = (k + 1) % 4;
            let surf = occt_geom::BSplineSurface::new(
                &[bot[k], top[k], bot[kn], top[kn]],
                2,
                &[0.0, 1.0],
                &[0.0, 1.0],
                &[2, 2],
                &[2, 2],
                1,
                1,
                false,
                false,
            )
            .unwrap();
            let hs = Arc::new(Surface::BSpline(surf));
            let f = MakeFace::surface(&hs, 1e-7).unwrap().face_result().unwrap().clone();
            sewing.add(f.as_shape()).unwrap();
        }
        sewing.perform().unwrap();
        let ex = Explorer::find(sewing.sewed_shape(), ShapeEnum::Shell);
        let shell = Shell::from_shape_unchecked(ex.current().clone());
        let mut solid = MakeSolid::from_shells(&[shell]).unwrap().solid().clone();
        orient_closed_solid(&mut solid).unwrap();
        let sharp = solid.into_shape();
        let mut mk = MakeFillet::new(sharp.clone());
        for e in all_edges(&sharp) {
            mk.add_radius(round, &e);
        }
        mk.build();
        assert!(mk.is_done(), "ruled bar fillet failed: {:?}", mk.last_error());
        mk.shape().unwrap().clone()
    };
    let b1 = ruled_bar(bar_a, bar_b);
    let b2 = ruled_bar(bar_b, bar_a);
    let cross = Fuse::new(b1, b2).shape().clone();
    let creases: Vec<_> = all_edges(&cross)
        .into_iter()
        .filter(|e| {
            edge_midpoint(e).is_some_and(|p| {
                (p.x().abs() - p.y().abs()).abs() < 1e-6
                    && p.x().abs() < bar_b
                    && (p.z() - height / 2.0).abs() < height / 4.0
            })
        })
        .collect();
    assert_eq!(creases.len(), 4);
    let mut mk = MakeFillet::new(cross);
    for e in &creases {
        mk.add_radius(round, e);
    }
    mk.build();
    assert!(mk.is_done(), "drafted-cross ruled walls failed: {:?}", mk.last_error());
    let res = mk.shape().unwrap();
    let (v, a) = vol_and_area(res);
    let exp_v = 292043.60181046;
    let exp_a = 29498.94801679;
    assert!((v - exp_v).abs() / exp_v < 1e-7, "vol={v} exp={exp_v}");
    assert!((a - exp_a).abs() / exp_a < 1e-7, "area={a} exp={exp_a}");
    check_valid("drafted-cross-bspline-ruled", res);
}

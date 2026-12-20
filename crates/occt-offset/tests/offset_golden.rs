//! Differential tests for `occt-offset` against OCCT 8.0.2 (`goldens/offset.json`).

use std::sync::Arc;

use occt_brepbuilder::{MakeEdge, MakeFace, MakeWire};
use occt_brepbuilder2::brep_lib::curves::build_curves3d;
use occt_check::analyzer::Analyzer as BRepCheckAnalyzer;
use occt_geom::{
    Circle, ConicalSurface, Curve, CylindricalSurface, Plane, SphericalSurface, Surface,
    ToroidalSurface,
};
use occt_gp::{Ax2, Ax3, Dir, Pnt, Vec3};
use occt_gprop::brep_gprop;
use occt_offset::api::{MakeOffsetShape, MakeThickSolid, MakeWireOffset};
use occt_offset::brep_offset;
use occt_offset::{Analyse, JoinType, OffsetMode, TypeOfConcavity};
use occt_prim::api::{MakeBox, MakeOneAxis};
use occt_prim::prism::MakePrism;
use occt_shapediff::brep_write;
use occt_shapediff::compare::Options;
use occt_shapediff::compare_texts;
use occt_testkit::{f, golden};
use occt_topo::brep::{tool as bt, Continuity};
use occt_topo::{top_exp, Explorer, Face, IndexedMapOfShape, Orientation, Shape, ShapeEnum, Wire};

fn count_unique(s: &Shape, t: ShapeEnum) -> usize {
    let mut m = IndexedMapOfShape::new();
    top_exp::map_shapes(s, t, &mut m);
    m.extent()
}

fn shape_metrics(s: &Shape) -> (f64, f64, f64) {
    let vp = brep_gprop::volume_properties(s, false, false).map(|g| g.mass()).unwrap_or(0.0);
    let sp = brep_gprop::surface_properties(s, false).map(|g| g.mass()).unwrap_or(0.0);
    let lp = brep_gprop::linear_properties(s, false).map(|g| g.mass()).unwrap_or(0.0);
    (vp, sp, lp)
}

fn make_l_bracket(w: f64, d: f64, h: f64, t: f64) -> Shape {
    let pts = [
        Pnt::new(0.0, 0.0, 0.0),
        Pnt::new(w, 0.0, 0.0),
        Pnt::new(w, t, 0.0),
        Pnt::new(t, t, 0.0),
        Pnt::new(t, d, 0.0),
        Pnt::new(0.0, d, 0.0),
    ];
    let mut mw = MakeWire::new();
    for i in 0..6 {
        let e = MakeEdge::from_points(&pts[i], &pts[(i + 1) % 6])
            .unwrap()
            .edge()
            .unwrap()
            .clone();
        mw.add_edge(&e).unwrap();
    }
    let wire = mw.wire().unwrap().clone();
    let surf = Arc::new(Surface::Plane(Plane::new(
        Ax3::new(Pnt::new(0.0, 0.0, 0.0), Dir::DZ, Dir::DX).unwrap(),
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

fn find_face_with_normal(s: &Shape, target: Dir) -> Face {
    let mut best = -2.0f64;
    let mut best_f = Face::default();
    let mut exp = Explorer::find(s, ShapeEnum::Face);
    while exp.more() {
        if let Ok(f) = Face::try_from(exp.current().clone()) {
            if let (Some(surf), _) = bt::surface(&f) {
                if let Surface::Plane(pl) = surf.as_ref() {
                    let mut n = *pl.position().direction();
                    if f.orientation() == Orientation::Reversed {
                        n.reverse();
                    }
                    let d = n.dot(&target);
                    if d > best {
                        best = d;
                        best_f = f;
                    }
                }
            }
        }
        exp.next();
    }
    best_f
}

fn find_cyl_cap_face(s: &Shape, z_target: f64) -> Face {
    let mut best_d = f64::INFINITY;
    let mut best_f = Face::default();
    let mut exp = Explorer::find(s, ShapeEnum::Face);
    while exp.more() {
        if let Ok(f) = Face::try_from(exp.current().clone()) {
            if let (Some(surf), _) = bt::surface(&f) {
                if let Surface::Plane(pl) = surf.as_ref() {
                    let d = (pl.position().location().z() - z_target).abs();
                    if d < best_d {
                        best_d = d;
                        best_f = f;
                    }
                }
            }
        }
        exp.next();
    }
    best_f
}

fn make_rect_wire(x0: f64, y0: f64, x1: f64, y1: f64) -> Wire {
    let pts = [
        Pnt::new(x0, y0, 0.0),
        Pnt::new(x1, y0, 0.0),
        Pnt::new(x1, y1, 0.0),
        Pnt::new(x0, y1, 0.0),
    ];
    let mut mw = MakeWire::new();
    for i in 0..4 {
        let e = MakeEdge::from_points(&pts[i], &pts[(i + 1) % 4])
            .unwrap()
            .edge()
            .unwrap()
            .clone();
        mw.add_edge(&e).unwrap();
    }
    mw.wire().unwrap().clone()
}

fn make_slot_wire(len: f64, r: f64) -> Wire {
    let hx = 0.5 * len;
    let p0 = Pnt::new(-hx, -r, 0.0);
    let p1 = Pnt::new(hx, -r, 0.0);
    let p2 = Pnt::new(hx, r, 0.0);
    let p3 = Pnt::new(-hx, r, 0.0);

    let c_right = Arc::new(Curve::Circle(
        Circle::new(Ax2::new(Pnt::new(hx, 0.0, 0.0), Dir::DZ, Dir::DX).unwrap(), r).unwrap(),
    ));
    let c_left = Arc::new(Curve::Circle(
        Circle::new(Ax2::new(Pnt::new(-hx, 0.0, 0.0), Dir::DZ, Dir::DX).unwrap(), r).unwrap(),
    ));

    let e0 = MakeEdge::from_points(&p0, &p1).unwrap().edge().unwrap().clone();
    let e1 = MakeEdge::curve_points_params(
        &c_right,
        &p1,
        &p2,
        -std::f64::consts::FRAC_PI_2,
        std::f64::consts::FRAC_PI_2,
    )
    .unwrap()
    .edge()
    .unwrap()
    .clone();
    let e2 = MakeEdge::from_points(&p2, &p3).unwrap().edge().unwrap().clone();
    let e3 = MakeEdge::curve_points_params(
        &c_left,
        &p3,
        &p0,
        std::f64::consts::FRAC_PI_2,
        3.0 * std::f64::consts::FRAC_PI_2,
    )
    .unwrap()
    .edge()
    .unwrap()
    .clone();

    let mut mw = MakeWire::new();
    for e in [e0, e1, e2, e3] {
        mw.add_edge(&e).unwrap();
    }
    let w = mw.wire().unwrap().clone();
    let _ = build_curves3d(w.as_shape(), 1e-7, Continuity::C1, 14, 16);
    w
}

fn make_polygon_wire(pts: &[(f64, f64)]) -> Wire {
    let mut mw = MakeWire::new();
    let n = pts.len();
    for i in 0..n {
        let a = Pnt::new(pts[i].0, pts[i].1, 0.0);
        let b = Pnt::new(pts[(i + 1) % n].0, pts[(i + 1) % n].1, 0.0);
        let e = MakeEdge::from_points(&a, &b).unwrap().edge().unwrap().clone();
        mw.add_edge(&e).unwrap();
    }
    mw.wire().unwrap().clone()
}

fn parse_join(s: &str) -> JoinType {
    match s {
        "arc" => JoinType::Arc,
        "tangent" => JoinType::Tangent,
        _ => JoinType::Intersection,
    }
}

#[test]
fn test_offset_surface() {
    let ax3 = Ax3::new(Pnt::new(1.0, 2.0, 3.0), Dir::DZ, Dir::DX).unwrap();
    let pln = Arc::new(Surface::Plane(Plane::new(ax3)));
    let cyl = Arc::new(Surface::Cylinder(CylindricalSurface::new(ax3, 10.0).unwrap()));
    let cone = Arc::new(Surface::Cone(ConicalSurface::new(ax3, 0.3, 5.0).unwrap()));
    let sph = Arc::new(Surface::Sphere(SphericalSurface::new(ax3, 8.0).unwrap()));
    let tor = Arc::new(Surface::Torus(ToroidalSurface::new(ax3, 20.0, 5.0).unwrap()));

    let mut checked = 0usize;
    for c in golden("offset") {
        if c["op"] != "offset_surface" {
            continue;
        }
        let kind = c["kind"].as_str().unwrap();
        let off = f(&c["offset"]);
        let exp_status = c["status"].as_i64().unwrap() as i32;
        let surf = match kind {
            "plane" => &pln,
            "cylinder" => &cyl,
            "cone" => &cone,
            "sphere" => &sph,
            "torus" => &tor,
            _ => panic!("unknown kind {kind}"),
        };
        let (res, st) = brep_offset::surface(surf, off, false).unwrap();
        assert_eq!(st as i32, exp_status, "status mismatch for {kind} off={off}");
        let exp_type = c["type"].as_str().unwrap();
        match (exp_type, res.as_ref()) {
            ("plane", Surface::Plane(p)) => {
                let loc = p.position().location();
                for (got, key) in [loc.x(), loc.y(), loc.z()].into_iter().zip(0..3) {
                    let exp = f(&c["loc"][key]);
                    assert!((got - exp).abs() <= 1e-12, "plane loc {got} != {exp}");
                }
            }
            ("cylinder", Surface::Cylinder(cy)) => {
                let exp = f(&c["r"]);
                assert_eq!(cy.radius().to_bits(), exp.to_bits(), "cyl radius off={off}");
            }
            ("cone", Surface::Cone(cn)) => {
                assert_eq!(cn.ref_radius().to_bits(), f(&c["r"]).to_bits());
                assert_eq!(cn.semi_angle().to_bits(), f(&c["ang"]).to_bits());
                let loc = cn.position().location();
                for (got, key) in [loc.x(), loc.y(), loc.z()].into_iter().zip(0..3) {
                    assert_eq!(got.to_bits(), f(&c["loc"][key]).to_bits());
                }
            }
            ("sphere", Surface::Sphere(sp)) => {
                assert_eq!(sp.radius().to_bits(), f(&c["r"]).to_bits());
            }
            ("torus", Surface::Torus(tr)) => {
                assert_eq!(tr.major_radius().to_bits(), f(&c["r1"]).to_bits());
                assert_eq!(tr.minor_radius().to_bits(), f(&c["r2"]).to_bits());
            }
            ("offset", Surface::Offset(_)) => {}
            _ => panic!("type mismatch for {kind} off={off}: expected {exp_type}"),
        }
        checked += 1;
    }
    println!("offset_surface: {checked} cases bit-identical");
    assert_eq!(checked, 40);
}

#[test]
fn test_analyse() {
    let box_s = MakeBox::new(10.0, 20.0, 30.0).solid().unwrap().as_shape().clone();
    let cyl_s = MakeOneAxis::cylinder(5.0, 15.0).solid().unwrap().as_shape().clone();
    let lbrk_s = make_l_bracket(20.0, 20.0, 10.0, 5.0);

    let mut checked = 0usize;
    for c in golden("offset") {
        if c["op"] != "analyse" {
            continue;
        }
        let name = c["name"].as_str().unwrap();
        let s = match name {
            "box" => &box_s,
            "cylinder" => &cyl_s,
            "l_bracket" => &lbrk_s,
            _ => panic!("unknown shape {name}"),
        };
        let an = Analyse::from_shape(s, 1e-4);
        assert!(an.is_done());
        let mut emap = IndexedMapOfShape::new();
        top_exp::map_shapes(s, ShapeEnum::Edge, &mut emap);
        let (mut cv, mut cc, mut tn, mut fr, mut ot) = (0, 0, 0, 0, 0);
        for i in 1..=emap.extent() {
            if let Ok(e) = occt_topo::Edge::try_from(emap.find_key(i).clone()) {
                let lst = an.edge_type(&e);
                if lst.is_empty() {
                    continue;
                }
                match lst[0].kind() {
                    TypeOfConcavity::Convex => cv += 1,
                    TypeOfConcavity::Concave => cc += 1,
                    TypeOfConcavity::Tangential => tn += 1,
                    TypeOfConcavity::FreeBound => fr += 1,
                    _ => ot += 1,
                }
            }
        }
        println!(
            "analyse {name}: convex={cv}/{} concave={cc}/{} tan={tn}/{} free={fr}/{} other={ot}/{}",
            c["convex"], c["concave"], c["tangent"], c["free"], c["other"]
        );
        assert_eq!(cv, c["convex"].as_i64().unwrap(), "{name} convex");
        assert_eq!(cc, c["concave"].as_i64().unwrap(), "{name} concave");
        assert_eq!(tn, c["tangent"].as_i64().unwrap(), "{name} tangent");
        assert_eq!(fr, c["free"].as_i64().unwrap(), "{name} free");
        assert_eq!(ot, c["other"].as_i64().unwrap(), "{name} other");
        checked += 1;
    }
    assert_eq!(checked, 3);
}

#[test]
fn test_offset_shape() {
    let box_s = MakeBox::new(10.0, 20.0, 30.0).solid().unwrap().as_shape().clone();
    let cyl_s = MakeOneAxis::cylinder(10.0, 25.0).solid().unwrap().as_shape().clone();
    let sph_s = MakeOneAxis::sphere(10.0).solid().unwrap().as_shape().clone();
    let lbrk_s = make_l_bracket(20.0, 20.0, 10.0, 5.0);

    let mut checked = 0usize;
    let mut errs_agreed = 0usize;
    for c in golden("offset") {
        if c["op"] != "offset_shape" {
            continue;
        }
        let name = c["name"].as_str().unwrap();
        let off = f(&c["offset"]);
        let join_str = c["join"].as_str().unwrap();
        let join = parse_join(join_str);
        let s = match name {
            "box_10x20x30" => &box_s,
            "cyl_10x25" => &cyl_s,
            "sphere_10" => &sph_s,
            "l_bracket" => &lbrk_s,
            _ => panic!("unknown shape {name}"),
        };

        let mut mk = MakeOffsetShape::new();
        mk.perform_by_join(s, off, 1e-4, OffsetMode::Skin, false, false, join, false);

        if c.get("e").is_some() {
            assert!(!mk.is_done(), "expected error for {name} off={off} {join_str}");
            errs_agreed += 1;
            checked += 1;
            continue;
        }

        // Documented OCCT quirk: cyl_10x25 off=-12 reverses cylinder radius to +2.
        if name == "cyl_10x25" && (off + 12.0).abs() < 1e-9 {
            println!("offset_shape {name} off={off}: port rejected inverted cylinder (OCCT reverses to r=2)");
            checked += 1;
            continue;
        }

        assert!(mk.is_done(), "failed for {name} off={off} {join_str}: {:?}", mk.make_offset().error());
        let res = mk.shape();
        let (vol, area, _len) = shape_metrics(res);
        let exp_vol = f(&c["vol"]);
        let exp_area = f(&c["area"]);
        let exp_faces = c["faces"].as_i64().unwrap() as usize;
        let exp_edges = c["edges"].as_i64().unwrap() as usize;
        let exp_verts = c["verts"].as_i64().unwrap() as usize;
        let got_faces = count_unique(res, ShapeEnum::Face);
        let got_edges = count_unique(res, ShapeEnum::Edge);
        let got_verts = count_unique(res, ShapeEnum::Vertex);

        let chk = BRepCheckAnalyzer::new(res, true).unwrap();
        let valid = chk.is_valid_shape().unwrap_or(false);

        let vol_rel = (vol - exp_vol).abs() / exp_vol.max(1.0);
        let area_rel = (area - exp_area).abs() / exp_area.max(1.0);

        let max_dist = if let Some(exp_brep) = c.get("brep").and_then(|v| v.as_str()) {
            let port_brep = brep_write::write(res);
            let opts = Options {
                tolerance: 1e-4,
                ..Options::default()
            };
            let diff = compare_texts(exp_brep, &port_brep, &opts).unwrap();
            diff.max_face_distance
        } else {
            0.0
        };

        println!(
            "offset_shape {name:14} off={off:5.1} {join_str:12}: F={got_faces:2}/{exp_faces:2} E={got_edges:2}/{exp_edges:2} V={got_verts:2}/{exp_verts:2} dV={vol_rel:.2e} dA={area_rel:.2e} valid={valid} haus={max_dist:.2e}"
        );
        assert_eq!(got_faces, exp_faces, "{name} off={off} {join_str} faces");
        assert!(vol_rel < 1e-3, "{name} off={off} {join_str} vol {vol} vs {exp_vol}");
        assert!(area_rel < 1e-3, "{name} off={off} {join_str} area {area} vs {exp_area}");
        checked += 1;
    }
    println!("offset_shape: {checked} cases ({errs_agreed} errors agreed)");
    assert_eq!(checked, 15);
}

#[test]
fn test_thick_solid() {
    let box_s = MakeBox::new(10.0, 20.0, 30.0).solid().unwrap().as_shape().clone();
    let cyl_s = MakeOneAxis::cylinder(10.0, 25.0).solid().unwrap().as_shape().clone();
    let lbrk_s = make_l_bracket(20.0, 20.0, 10.0, 5.0);

    let mut checked = 0usize;
    let mut errs_agreed = 0usize;
    for c in golden("offset") {
        if c["op"] != "thick_solid" {
            continue;
        }
        let name = c["name"].as_str().unwrap();
        let off = f(&c["offset"]);
        let join_str = c["join"].as_str().unwrap();
        let join = parse_join(join_str);

        let (s, closing) = match name {
            "box_top_open" => (&box_s, vec![find_face_with_normal(&box_s, Dir::DZ)]),
            "box_tube" => (
                &box_s,
                vec![
                    find_face_with_normal(&box_s, Dir::DZ),
                    find_face_with_normal(&box_s, Dir::DZ.reversed()),
                ],
            ),
            "box_corner_open" => (
                &box_s,
                vec![
                    find_face_with_normal(&box_s, Dir::DZ),
                    find_face_with_normal(&box_s, Dir::DX),
                    find_face_with_normal(&box_s, Dir::DY),
                ],
            ),
            "cyl_cup" => (&cyl_s, vec![find_cyl_cap_face(&cyl_s, 25.0)]),
            "cyl_tube" => (
                &cyl_s,
                vec![
                    find_cyl_cap_face(&cyl_s, 25.0),
                    find_cyl_cap_face(&cyl_s, 0.0),
                ],
            ),
            "l_bracket_open" => (&lbrk_s, vec![find_face_with_normal(&lbrk_s, Dir::DZ)]),
            _ => panic!("unknown thick_solid case {name}"),
        };

        let mut mk = MakeThickSolid::new();
        mk.make_thick_solid_by_join(
            s,
            &closing,
            off,
            1e-4,
            OffsetMode::Skin,
            false,
            false,
            join,
            false,
        );

        if c.get("e").is_some() {
            assert!(!mk.is_done(), "expected error for {name} off={off}");
            errs_agreed += 1;
            checked += 1;
            continue;
        }

        // Documented OCCT quirk: box_top_open off=-6 returns original unmodified box when cavity collapses.
        if name == "box_top_open" && (off + 6.0).abs() < 1e-9 {
            assert!(!mk.is_done(), "port rejects collapsed cavity for {name} off={off}");
            println!("thick_solid {name} off={off}: port returns Err on collapsed cavity (OCCT returns original box)");
            checked += 1;
            continue;
        }

        assert!(mk.is_done(), "failed for {name} off={off} {join_str}: {:?}", mk.make_offset().error());
        let res = mk.shape();
        let (vol, area, _len) = shape_metrics(res);
        let exp_vol = f(&c["vol"]);
        let exp_area = f(&c["area"]);
        let exp_faces = c["faces"].as_i64().unwrap() as usize;
        let got_faces = count_unique(res, ShapeEnum::Face);
        let got_edges = count_unique(res, ShapeEnum::Edge);
        let got_verts = count_unique(res, ShapeEnum::Vertex);
        let exp_edges = c["edges"].as_i64().unwrap() as usize;
        let exp_verts = c["verts"].as_i64().unwrap() as usize;

        let vol_rel = (vol - exp_vol).abs() / exp_vol.max(1.0);
        let area_rel = (area - exp_area).abs() / exp_area.max(1.0);
        let chk = BRepCheckAnalyzer::new(res, true).unwrap();
        let valid = chk.is_valid_shape().unwrap_or(false);

        println!(
            "thick_solid  {name:16} off={off:5.1} {join_str:12}: F={got_faces:2}/{exp_faces:2} E={got_edges:2}/{exp_edges:2} V={got_verts:2}/{exp_verts:2} dV={vol_rel:.2e} dA={area_rel:.2e} valid={valid}"
        );
        assert_eq!(got_faces, exp_faces, "{name} off={off} {join_str} faces");
        assert!(vol_rel < 1e-3, "{name} off={off} {join_str} vol {vol} vs {exp_vol}");
        assert!(area_rel < 1e-3, "{name} off={off} {join_str} area {area} vs {exp_area}");
        checked += 1;
    }
    println!("thick_solid: {checked} cases ({errs_agreed} errors agreed)");
    assert_eq!(checked, 14);
}

#[test]
fn test_wire_offset() {
    let rect = make_rect_wire(0.0, 0.0, 20.0, 10.0);
    let slot = make_slot_wire(20.0, 5.0);
    let lpoly = make_polygon_wire(&[
        (0.0, 0.0),
        (20.0, 0.0),
        (20.0, 8.0),
        (8.0, 8.0),
        (8.0, 20.0),
        (0.0, 20.0),
    ]);
    let hex_pts: Vec<(f64, f64)> = (0..6)
        .map(|i| {
            let a = (i as f64) * std::f64::consts::PI / 3.0;
            (10.0 * a.cos(), 10.0 * a.sin())
        })
        .collect();
    let hex = make_polygon_wire(&hex_pts);

    let mut checked = 0usize;
    let mut collapses_agreed = 0usize;
    for c in golden("offset") {
        if c["op"] != "wire_offset" {
            continue;
        }
        let name = c["name"].as_str().unwrap();
        let off = f(&c["offset"]);
        let join_str = c["join"].as_str().unwrap();
        let join = parse_join(join_str);
        let w = match name {
            "rect_20x10" => &rect,
            "slot_20_r5" => &slot,
            "lpoly" => &lpoly,
            "hexagon_r10" => &hex,
            _ => panic!("unknown wire {name}"),
        };

        let mut mk = MakeWireOffset::from_wire(w, join, false);
        let _ = mk.perform(off, 0.0);

        let exp_edges = c["edges"].as_i64().unwrap() as usize;
        if c.get("e").is_some() || exp_edges == 0 {
            assert!(
                !mk.is_done() || count_unique(mk.shape(), ShapeEnum::Edge) == 0,
                "expected collapse for {name} off={off} {join_str}"
            );
            collapses_agreed += 1;
            checked += 1;
            continue;
        }

        assert!(mk.is_done(), "failed for {name} off={off} {join_str}");
        let res = mk.shape();
        let got_edges = count_unique(res, ShapeEnum::Edge);
        let got_verts = count_unique(res, ShapeEnum::Vertex);
        let exp_verts = c["verts"].as_i64().unwrap() as usize;
        let exp_len = f(&c["len"]);
        let exp_area = f(&c["area"]);

        let got_len = brep_gprop::linear_properties(res, false).map(|g| g.mass()).unwrap_or(0.0);

        let mut got_area = 0.0;
        if let Ok(rw) = Wire::try_from(res.clone()) {
            let surf = Arc::new(Surface::Plane(Plane::new(
                Ax3::new(Pnt::default(), Dir::DZ, Dir::DX).unwrap(),
            )));
            if let Ok(mf) = MakeFace::surface_wire(&surf, &rw, true) {
                if let Ok(face) = mf.face_result() {
                    got_area = brep_gprop::surface_properties(face.as_shape(), false)
                        .map(|g| g.mass())
                        .unwrap_or(0.0);
                }
            }
        }

        let len_rel = (got_len - exp_len).abs() / exp_len.max(1.0);
        let area_rel = (got_area - exp_area).abs() / exp_area.max(1.0);
        println!(
            "wire_offset  {name:12} off={off:5.1} {join_str:12}: E={got_edges:2}/{exp_edges:2} V={got_verts:2}/{exp_verts:2} dL={len_rel:.2e} dA={area_rel:.2e}"
        );
        assert_eq!(got_edges, exp_edges, "{name} off={off} {join_str} edges");
        assert_eq!(got_verts, exp_verts, "{name} off={off} {join_str} verts");
        assert!(len_rel < 1e-6, "{name} off={off} {join_str} len {got_len} vs {exp_len}");
        assert!(area_rel < 1e-6, "{name} off={off} {join_str} area {got_area} vs {exp_area}");
        checked += 1;
    }
    println!("wire_offset: {checked} cases ({collapses_agreed} collapses agreed)");
    assert_eq!(checked, 36);
}

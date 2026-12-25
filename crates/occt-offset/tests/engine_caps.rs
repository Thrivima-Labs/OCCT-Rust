//! `MakeThickSolid` with closing faces (caps) through the general offset engine
//! (`occt_offset::engine::OffsetEngine::with_closing_faces` + `make_thick_solid`, the classic path
//! of `BRepOffset_MakeOffset` with the arc join) against OCCT 8.0.2 run on the same inputs
//! (`BRepOffset_MakeOffset::Initialize(S, Offset, 1e-7, Skin, Inter, false, GeomAbs_Arc, false)`,
//! `AddFace`, `MakeThickSolid`): volume, area, faces/edges/vertices, validity. The ball-tipped cone,
//! on which OCCT fails, is checked against its closed form.
#![allow(clippy::excessive_precision)]

use occt_check::Analyzer;
use occt_gp::{Ax2, Dir, Pnt};
use occt_gprop::brep_gprop;
use occt_offset::engine::OffsetEngine;
use occt_offset::JoinType;
use occt_prim::api::{MakeBox, MakeOneAxis};
use occt_topo::{Explorer, Face, Shape, ShapeEnum};

fn count(s: &Shape, t: ShapeEnum) -> usize {
    let mut m = occt_topo::top_tools::IndexedMapOfShape::new();
    occt_topo::top_exp::map_shapes(s, t, &mut m);
    m.extent()
}

fn volume(s: &Shape) -> f64 {
    brep_gprop::volume_properties_eps(s, 1e-12, false, false)
        .unwrap()
        .0
        .mass()
}

fn area(s: &Shape) -> f64 {
    brep_gprop::surface_properties_eps(s, 1e-12, false)
        .unwrap()
        .0
        .mass()
}

fn check(label: &str, s: &Shape, vol: f64, ar: f64, fev: (usize, usize, usize)) {
    assert_eq!(s.shape_type(), ShapeEnum::Solid, "{label}: a solid");
    let v = volume(s);
    let a = area(s);
    assert!(
        (v - vol).abs() <= 1e-9 * vol,
        "{label}: volume {v}, expected {vol}"
    );
    assert!(
        (a - ar).abs() <= 1e-9 * ar,
        "{label}: area {a}, expected {ar}"
    );
    let got = (
        count(s, ShapeEnum::Face),
        count(s, ShapeEnum::Edge),
        count(s, ShapeEnum::Vertex),
    );
    assert_eq!(got, fev, "{label}: faces/edges/vertices");
    assert!(
        Analyzer::new(s, true).unwrap().is_valid(s).unwrap(),
        "{label}: not valid"
    );
}

/// The planar faces of `s` whose centre of mass is at height `z`.
fn planar_faces_at(s: &Shape, z: f64) -> Vec<Face> {
    let mut out = Vec::new();
    let mut ex = Explorer::find(s, ShapeEnum::Face);
    while ex.more() {
        let f = Face::from_shape_unchecked(ex.current().clone());
        ex.next();
        let (srf, _) = occt_topo::brep::tool::surface(&f);
        if !matches!(srf.as_deref(), Some(occt_geom::Surface::Plane(_))) {
            continue;
        }
        let c = brep_gprop::surface_properties_eps(f.as_shape(), 1e-12, false)
            .unwrap()
            .0
            .centre_of_mass();
        if (c.z() - z).abs() < 1e-9 {
            out.push(f);
        }
    }
    out
}

fn thick_solid(s: &Shape, caps: Vec<Face>, d: f64, inter: bool) -> Shape {
    OffsetEngine::new(s, d, 1e-7, inter, JoinType::Arc, false)
        .with_closing_faces(caps)
        .make_thick_solid()
        .unwrap_or_else(|e| panic!("thick solid by {d} (inter {inter}): {e:?}"))
}

#[test]
fn box_shelled_open_at_its_top() {
    // a box 10 × 20 × 30, its top face removed: inwards the walls are planes; outwards the
    // vertical and bottom edges are rounded and the bottom corners are sphere triangles
    let b = MakeBox::new(10.0, 20.0, 30.0).solid().unwrap().into_shape();
    for (d, vol, ar, fev) in [
        (-2.0, 3312.0000000000009, 3432.0, (11, 24, 16)),
        (2.0, 4582.2418383565291, 4723.1857894611458, (23, 48, 28)),
    ] {
        for inter in [true, false] {
            let s = thick_solid(&b, planar_faces_at(&b, 30.0), d, inter);
            check(&format!("box by {d} (inter {inter})"), &s, vol, ar, fev);
        }
    }
}

#[test]
fn cylinder_shelled_open_at_its_top() {
    let c = MakeOneAxis::cylinder(5.0, 12.0)
        .solid()
        .unwrap()
        .into_shape();
    for (d, vol, ar, fev) in [
        (-1.0, 389.55748904513428, 810.5309046261666, (5, 6, 4)),
        (1.0, 519.99845271871402, 1076.6488197293093, (6, 8, 5)),
    ] {
        for inter in [true, false] {
            let s = thick_solid(&c, planar_faces_at(&c, 12.0), d, inter);
            check(
                &format!("cylinder by {d} (inter {inter})"),
                &s,
                vol,
                ar,
                fev,
            );
        }
    }
}

/// `fuse(cone, sphere)`, one solid: the cone on z of base radius 6, top radius 2/√5 and height
/// 12 − 4/√5 (apex at z = 12), its tip rounded by the ball of radius 1 centred at 12 − √5,
/// tangent to the side.
fn ball_tipped_cone() -> Shape {
    let r5 = 5f64.sqrt();
    let ax = Ax2::new(Pnt::new(0.0, 0.0, 0.0), Dir::DZ, Dir::DX).unwrap();
    let frustum = MakeOneAxis::cone_axes(ax, 6.0, 2.0 / r5, 12.0 - 4.0 / r5)
        .unwrap()
        .solid()
        .unwrap()
        .into_shape();
    let tip = MakeOneAxis::sphere_center(Pnt::new(0.0, 0.0, 12.0 - r5), 1.0)
        .solid()
        .unwrap()
        .into_shape();
    let mut fuse = occt_bop::Fuse::new(frustum, tip);
    fuse.build();
    Explorer::find(fuse.shape(), ShapeEnum::Solid)
        .current()
        .clone()
}

#[test]
fn ball_tipped_cone_shelled_open_past_its_tip() {
    // OCCT 8.0.2 fails here (BRepOffset_UnknownError from MakeThickSolid: the offset of the cone,
    // kept past its apex on the other nappe, leaves the offset shell open, SelectShells drops it).
    // The cone is cut at its apex (deliberate departure in BRepOffset_Offset): the outside is
    // unchanged, the base becomes the ring from H/2 to 6, the cavity is the cone of apex z = H and
    // base radius H/2, H = 12 − 1.5√5; the ball's offset (radius 1 − 1.5) drops out.
    let r5 = 5f64.sqrt();
    let pi = std::f64::consts::PI;
    let s0 = ball_tipped_cone();
    let v0 = volume(&s0);
    let a0 = area(&s0);
    let h: f64 = 12.0 - 1.5 * r5;
    let vol = v0 - pi * h.powi(3) / 12.0;
    // the base disc gives way to the ring and the cavity's side
    let ar = a0 - pi * h * h / 4.0 + pi * h * h * r5 / 4.0;
    assert!((vol - 282.47435834304663).abs() <= 1e-9 * vol, "{vol}");
    assert!((ar - 436.41329352551961).abs() <= 1e-9 * ar, "{ar}");
    for inter in [true, false] {
        let s = thick_solid(&s0, planar_faces_at(&s0, 0.0), -1.5, inter);
        let label = format!("ball-tipped cone (inter {inter})");
        let (v, a) = (volume(&s), area(&s));
        eprintln!(
            "{label}: V {v} A {a} F/E/V {:?}",
            (
                count(&s, ShapeEnum::Face),
                count(&s, ShapeEnum::Edge),
                count(&s, ShapeEnum::Vertex)
            )
        );
        assert_eq!(s.shape_type(), ShapeEnum::Solid, "{label}: a solid");
        assert!(
            (v - vol).abs() <= 1e-9 * vol,
            "{label}: volume {v}, exact {vol}"
        );
        assert!((a - ar).abs() <= 1e-9 * ar, "{label}: area {a}, exact {ar}");
        assert!(
            Analyzer::new(&s, true).unwrap().is_valid(&s).unwrap(),
            "{label}: not valid"
        );
    }
}

#[test]
fn make_thick_solid_shells_the_ball_tipped_cone_open() {
    // BRepOffsetAPI_MakeThickSolid::MakeThickSolidByJoin through MakeOffset::make_thick_solid,
    // which tries its analytic builders and then the general engine with the caps: the closed
    // form above
    let r5 = 5f64.sqrt();
    let pi = std::f64::consts::PI;
    let s0 = ball_tipped_cone();
    let h: f64 = 12.0 - 1.5 * r5;
    let vol = volume(&s0) - pi * h.powi(3) / 12.0;
    let ar = area(&s0) - pi * h * h / 4.0 + pi * h * h * r5 / 4.0;
    for inter in [true, false] {
        let mut m = occt_offset::MakeThickSolid::new();
        m.make_thick_solid_by_join(
            &s0,
            &planar_faces_at(&s0, 0.0),
            -1.5,
            1e-7,
            occt_offset::OffsetMode::Skin,
            inter,
            false,
            JoinType::Arc,
            false,
        );
        let label = format!("MakeThickSolid ball-tipped cone (inter {inter})");
        assert!(m.is_done(), "{label}: not done");
        let s = m.shape();
        let (v, a) = (volume(s), area(s));
        eprintln!(
            "{label}: V {v} A {a} F/E/V {:?}",
            (
                count(s, ShapeEnum::Face),
                count(s, ShapeEnum::Edge),
                count(s, ShapeEnum::Vertex)
            )
        );
        assert!(
            (v - vol).abs() <= 1e-9 * vol,
            "{label}: volume {v}, exact {vol}"
        );
        assert!((a - ar).abs() <= 1e-9 * ar, "{label}: area {a}, exact {ar}");
        assert!(
            Analyzer::new(s, true).unwrap().is_valid(s).unwrap(),
            "{label}: not valid"
        );
    }
}

/// `fuse(box 10 × 10 × 4, cylinder of radius 3 and height 4 standing on its top at (5, 5))`, one
/// solid.
fn box_with_boss() -> Shape {
    let b = MakeBox::new(10.0, 10.0, 4.0).solid().unwrap().into_shape();
    let ax = Ax2::new(Pnt::new(5.0, 5.0, 4.0), Dir::DZ, Dir::DX).unwrap();
    let c = MakeOneAxis::cylinder_axes(ax, 3.0, 4.0)
        .solid()
        .unwrap()
        .into_shape();
    let mut fuse = occt_bop::Fuse::new(b, c);
    fuse.build();
    Explorer::find(fuse.shape(), ShapeEnum::Solid)
        .current()
        .clone()
}

/// `fuse(box 10 × 10 × 4, ball of radius 3 centred at (5, 5, 4))`, one solid.
fn box_with_dome() -> Shape {
    let b = MakeBox::new(10.0, 10.0, 4.0).solid().unwrap().into_shape();
    let sp = MakeOneAxis::sphere_center(Pnt::new(5.0, 5.0, 4.0), 3.0)
        .solid()
        .unwrap()
        .into_shape();
    let mut fuse = occt_bop::Fuse::new(b, sp);
    fuse.build();
    Explorer::find(fuse.shape(), ShapeEnum::Solid)
        .current()
        .clone()
}

#[test]
fn make_thick_solid_goes_to_the_engine_with_caps() {
    // MakeThickSolidByJoin on solids no analytic builder of MakeOffset takes: the general engine
    // with the closing faces as caps, against OCCT 8.0.2 (same numbers in both Inter modes)
    let boss = box_with_boss();
    let dome = box_with_dome();
    check_input(
        "box with boss",
        &boss,
        513.09733552923251,
        435.39822368615501,
        (8, 15, 10),
    );
    check_input(
        "box with dome",
        &dome,
        456.54866776461625,
        388.2743338823081,
        (7, 15, 10),
    );
    let cases = [
        (
            "boss open at its top by -1",
            &boss,
            8.0,
            -1.0,
            319.26753068872864,
            660.14862954301282,
            (16, 32, 21),
        ),
        (
            "boss open at the bottom by -1",
            &boss,
            0.0,
            -1.0,
            267.83390130308771,
            576.71500015737195,
            (16, 32, 21),
        ),
        (
            "boss open at the bottom by +1",
            &boss,
            0.0,
            1.0,
            388.94893969472025,
            822.08666957147011,
            (28, 56, 33),
        ),
        (
            "dome open at the bottom by -1",
            &dome,
            0.0,
            -1.0,
            232.22918456240336,
            504.45836912480678,
            (14, 32, 21),
        ),
    ];
    for (label, s, z, d, vol, ar, fev) in cases {
        for inter in [true, false] {
            let mut m = occt_offset::MakeThickSolid::new();
            m.make_thick_solid_by_join(
                s,
                &planar_faces_at(s, z),
                d,
                1e-7,
                occt_offset::OffsetMode::Skin,
                inter,
                false,
                JoinType::Arc,
                false,
            );
            let label = format!("{label} (inter {inter})");
            assert!(m.is_done(), "{label}: not done");
            check(&label, m.shape(), vol, ar, fev);
        }
    }
}

fn check_input(label: &str, s: &Shape, vol: f64, ar: f64, fev: (usize, usize, usize)) {
    let (v, a) = (volume(s), area(s));
    assert!(
        (v - vol).abs() <= 1e-9 * vol,
        "{label}: volume {v}, OCCT {vol}"
    );
    assert!((a - ar).abs() <= 1e-9 * ar, "{label}: area {a}, OCCT {ar}");
    let got = (
        count(s, ShapeEnum::Face),
        count(s, ShapeEnum::Edge),
        count(s, ShapeEnum::Vertex),
    );
    assert_eq!(got, fev, "{label}: faces/edges/vertices");
}

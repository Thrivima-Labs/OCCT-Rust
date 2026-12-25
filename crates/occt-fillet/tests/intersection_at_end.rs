// A root fillet whose chain ends on a face leaning back over it (OCCT's
// ChFi3d_Builder::PerformIntersectionAtEnd): a U-shaped boss under a floor, its end cut by a plane
// at 22° that meets the floor across the boss, the root chain (wall, half circle, wall) rounded 5.
// The blend must stop on the leaning face's plane, not run square on to the end vertex.
//
// Golden: OCCT 8.0.2, BRepFilletAPI_MakeFillet on the same solid, built with BRepPrimAPI and
// BRepAlgoAPI (/data/occt-bench/a2-scratch/oct2/lean.cpp): volume 2652135.6538317883,
// area 171099.2705686172. The mirrored part (left-handed planes) must give the same.

use std::f64::consts::{PI, TAU};
use std::sync::Arc;

use occt_bop::{Common, Fuse};
use occt_brepbuilder::{MakeEdge, MakeFace, MakeWire};
use occt_brepbuilder2::modifier::api::Transform;
use occt_fillet::MakeFillet;
use occt_geom::{Circle, Curve, GeomCurve, HCurve, HSurface, Plane, Surface};
use occt_gp::{Ax2, Ax3, Dir, Pnt, Trsf, Vec3};
use occt_gprop::brep_gprop;
use occt_prim::api::MakeBox;
use occt_prim::prism::MakePrism;
use occt_topo::brep::tool as brep_tool;
use occt_topo::topods::edge as to_edge;
use occt_topo::{Edge, Explorer, Shape, ShapeEnum};

const OCCT_VOLUME: f64 = 2652135.6538317883;
const OCCT_AREA: f64 = 171099.2705686172;

const X0: f64 = 65.0;
const X1: f64 = 125.0;
const END: f64 = 105.0;
const FAR: f64 = 240.0;
const BOTTOM: f64 = -110.0;
const FLOOR: f64 = -40.0;
const LEAN_FROM: f64 = 225.0;
const ROUND: f64 = 5.0;

fn leaning_boss_part() -> Shape {
    let body = MakeBox::from_corners(&Pnt::new(0.0, 0.0, FLOOR), &Pnt::new(200.0, 300.0, 0.0))
        .solid()
        .unwrap()
        .into_shape();
    let (c, r) = ((X0 + X1) / 2.0, (X1 - X0) / 2.0);
    let circ: HCurve = Arc::new(Curve::Circle(
        Circle::new(
            Ax2::new(Pnt::new(c, END, BOTTOM), Dir::DZ, Dir::DX).unwrap(),
            r,
        )
        .unwrap(),
    ));
    let line = |a: Pnt, b: Pnt| {
        MakeEdge::from_points(&a, &b)
            .unwrap()
            .edge()
            .unwrap()
            .clone()
    };
    let edges = vec![
        line(Pnt::new(X1, END, BOTTOM), Pnt::new(X1, FAR, BOTTOM)),
        line(Pnt::new(X1, FAR, BOTTOM), Pnt::new(X0, FAR, BOTTOM)),
        line(Pnt::new(X0, FAR, BOTTOM), Pnt::new(X0, END, BOTTOM)),
        MakeEdge::curve_params(&circ, PI, TAU)
            .unwrap()
            .edge()
            .unwrap()
            .clone(),
    ];
    let wire = MakeWire::from_edges(&edges)
        .unwrap()
        .wire()
        .unwrap()
        .clone();
    let pl: HSurface = Arc::new(Surface::Plane(Plane::new(
        Ax3::new(Pnt::new(0.0, 0.0, BOTTOM), Dir::DZ, Dir::DX).unwrap(),
    )));
    let face = MakeFace::surface_wire(&pl, &wire, true)
        .unwrap()
        .face_result()
        .unwrap()
        .clone();
    let stock = MakePrism::new(
        face.as_shape(),
        &Vec3::new(0.0, 0.0, FLOOR + 2.0 - BOTTOM),
        true,
        true,
    )
    .unwrap()
    .shape
    .clone();
    // Keep the side of the leaning plane through (0, LEAN_FROM, FLOOR) that `up` points to.
    let (s, co) = 22f64.to_radians().sin_cos();
    let up = Dir::new(0.0, -s, co).unwrap();
    let on = Pnt::new(0.0, LEAN_FROM, FLOOR);
    let axes = Ax2::from_pnt_dir(on, up);
    let (vx, vy) = (*axes.x_direction(), *axes.y_direction());
    let h = 1000.0;
    let corner = Pnt::new(
        on.x() - h * (vx.x() + vy.x()),
        on.y() - h * (vx.y() + vy.y()),
        on.z() - h * (vx.z() + vy.z()),
    );
    let half = MakeBox::from_axes(Ax2::new(corner, up, vx).unwrap(), 2.0 * h, 2.0 * h, 2.0 * h)
        .solid()
        .unwrap()
        .into_shape();
    let boss = Common::new(stock, half).shape().clone();
    Fuse::new(body, boss).shape().clone()
}

fn root_edges(part: &Shape, mirrored: bool) -> Vec<Edge> {
    let mut out = Vec::new();
    let mut ex = Explorer::find(part, ShapeEnum::Edge);
    while ex.more() {
        let e = to_edge(ex.current()).unwrap();
        ex.next();
        let (Some(cv), f, l) = brep_tool::curve_transformed(&e).unwrap() else {
            continue;
        };
        let m = cv.value(0.5 * (f + l)).unwrap();
        let x = if mirrored { -m.x() } else { m.x() };
        if (m.z() - FLOOR).abs() < 1e-6
            && x > X0 - 31.0
            && x < X1 + 1.0
            && m.y() > END - 31.0
            && m.y() < LEAN_FROM - 1.0
            && !out
                .iter()
                .any(|o: &Edge| o.as_shape().is_same(e.as_shape()))
        {
            out.push(e);
        }
    }
    out
}

fn rounded(part: Shape, mirrored: bool) -> Shape {
    let edges = root_edges(&part, mirrored);
    assert_eq!(edges.len(), 3, "wall, half circle, wall");
    let mut f = MakeFillet::new(part);
    for e in &edges {
        f.add_radius(ROUND, e);
    }
    f.build();
    assert!(f.is_done(), "{:?}", f.last_error());
    f.shape().unwrap().clone()
}

fn check(label: &str, s: &Shape) {
    let v = brep_gprop::volume_properties(s, false, false)
        .unwrap()
        .mass();
    let a = brep_gprop::surface_properties(s, false).unwrap().mass();
    assert!(
        (v - OCCT_VOLUME).abs() <= 1e-9 * OCCT_VOLUME,
        "{label}: volume {v} against OCCT's {OCCT_VOLUME}"
    );
    assert!(
        (a - OCCT_AREA).abs() <= 1e-9 * OCCT_AREA,
        "{label}: area {a} against OCCT's {OCCT_AREA}"
    );
}

#[test]
fn root_chain_ends_on_the_leaning_face() {
    check("as built", &rounded(leaning_boss_part(), false));
}

#[test]
fn root_chain_ends_on_the_leaning_face_mirrored() {
    let t = Trsf::mirror_ax2(&Ax2::from_pnt_dir(Pnt::new(0.0, 0.0, 0.0), Dir::DX));
    let part = Transform::new(&leaning_boss_part(), &t, true)
        .unwrap()
        .shape()
        .unwrap()
        .clone();
    check("mirrored", &rounded(part, true));
}

// A root round running out under a notch whose curved wall is tangent to the root's wall: a plate
// with a quarter-round notch (radius 25 about (25, 60)) on a block that runs on under the notch.
// The root edge, x = 50 on the plate's underside from y = 0 to the tangent point y = 60, is
// rounded 10. Its contact line on the underside runs off the underside over the notch's foot, so
// the round ends on the notch's cylinder (the blend stays out of it), as NIST CTC-01's lug roots
// end on the waist walls.
//
// OCCT 8.0.2 builds no valid solid here (BRepCheck fails, volume about 37,000 too big), so the
// golden is exact instead: the plate is 10 × (7375 − 625π/4) and the block 150,000. The round is
// ∫ from x = 40 to 50 of (10 − √(100 − (x − 40)²)) · (60 − √(625 − (x − 25)²)) dx
// = 1089.49318462728813, which is the round's section times its length outside the cylinder.
const NOTCH_GOLDEN: f64 = 219930.75466339324;

fn notched_plate_on_block() -> Shape {
    let line = |a: (f64, f64), b: (f64, f64)| {
        MakeEdge::from_points(&Pnt::new(a.0, a.1, 0.0), &Pnt::new(b.0, b.1, 0.0))
            .unwrap()
            .edge()
            .unwrap()
            .clone()
    };
    let circ: HCurve = Arc::new(Curve::Circle(
        Circle::new(
            Ax2::new(Pnt::new(25.0, 60.0, 0.0), Dir::DZ, Dir::DX).unwrap(),
            25.0,
        )
        .unwrap(),
    ));
    let edges = vec![
        line((0.0, 0.0), (100.0, 0.0)),
        line((100.0, 0.0), (100.0, 100.0)),
        line((100.0, 100.0), (50.0, 100.0)),
        line((50.0, 100.0), (50.0, 60.0)),
        MakeEdge::curve_params(&circ, 1.5 * PI, TAU)
            .unwrap()
            .edge()
            .unwrap()
            .clone(),
        line((25.0, 35.0), (0.0, 35.0)),
        line((0.0, 35.0), (0.0, 0.0)),
    ];
    let wire = MakeWire::from_edges(&edges)
        .unwrap()
        .wire()
        .unwrap()
        .clone();
    let pl: HSurface = Arc::new(Surface::Plane(Plane::new(
        Ax3::new(Pnt::new(0.0, 0.0, 0.0), Dir::DZ, Dir::DX).unwrap(),
    )));
    let face = MakeFace::surface_wire(&pl, &wire, true)
        .unwrap()
        .face_result()
        .unwrap()
        .clone();
    let plate = MakePrism::new(face.as_shape(), &Vec3::new(0.0, 0.0, 10.0), true, true)
        .unwrap()
        .shape
        .clone();
    let block = MakeBox::from_corners(&Pnt::new(50.0, 0.0, -30.0), &Pnt::new(100.0, 100.0, 0.0))
        .solid()
        .unwrap()
        .into_shape();
    Fuse::new(plate, block).shape().clone()
}

#[test]
fn root_round_ends_on_a_tangent_notch_wall() {
    let part = notched_plate_on_block();
    let mut edges: Vec<Edge> = Vec::new();
    let mut ex = Explorer::find(&part, ShapeEnum::Edge);
    while ex.more() {
        let e = to_edge(ex.current()).unwrap();
        ex.next();
        let (Some(cv), f, l) = brep_tool::curve_transformed(&e).unwrap() else {
            continue;
        };
        let m = cv.value(0.5 * (f + l)).unwrap();
        if m.z().abs() < 1e-7
            && (m.x() - 50.0).abs() < 1e-7
            && m.y() < 60.0
            && !edges.iter().any(|o| o.as_shape().is_same(e.as_shape()))
        {
            edges.push(e);
        }
    }
    assert_eq!(edges.len(), 1, "the root edge under the plate");
    let mut f = MakeFillet::new(part);
    f.add_radius(10.0, &edges[0]);
    f.build();
    assert!(f.is_done(), "{:?}", f.last_error());
    let s = f.shape().unwrap().clone();
    let ana = occt_check::Analyzer::new(&s, true).unwrap();
    assert!(
        ana.is_valid(&s).unwrap(),
        "the rounded part is a valid solid"
    );
    // Integrated adaptively: the fixed Gauss rule alone is off by about 1e-9 on these faces.
    let v = brep_gprop::volume_properties_eps(&s, 1e-13, false, false)
        .unwrap()
        .0
        .mass();
    assert!(
        (v - NOTCH_GOLDEN).abs() <= 1e-9 * NOTCH_GOLDEN,
        "volume {v} against the exact {NOTCH_GOLDEN}"
    );
}

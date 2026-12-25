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

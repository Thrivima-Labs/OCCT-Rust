// Mitred chamfers (`MakeChamfer::set_mitre`, not in OCCT 8.0.2): every edge of a convex
// polyhedron chamfered, each chamfer running on to its neighbours, so the result is the solid cut
// by every chamfer plane.
//
// Goldens are exact: the octahedron's closed form (4/3)a³ − 8(3R − k³) = 2944/3 and
// 64√3 + 288√2, the cube's a³ − 6ad² + 6d³; the tetrahedron's volume and area are those of the
// intersection of its half-spaces with the chamfers', from the polytope's vertices
// (/data/occt-bench/a2-scratch/mitre/poly.py, which gives the octahedron's and cube's closed
// forms too).

use occt_bop::Cut;
use occt_fillet::MakeChamfer;
use occt_gp::{Ax2, Dir, Pnt, Vec3};
use occt_gprop::brep_gprop;
use occt_prim::api::MakeBox;
use occt_topo::topods::edge as to_edge;
use occt_topo::{Edge, Explorer, Shape, ShapeEnum};

/// A big box cut down to the half-spaces `n · x <= c`.
fn convex(planes: &[([f64; 3], f64)]) -> Shape {
    let mut s = MakeBox::from_corners(&Pnt::new(-50.0, -50.0, -50.0), &Pnt::new(50.0, 50.0, 50.0))
        .solid()
        .unwrap()
        .into_shape();
    for (n, c) in planes {
        let v = Vec3::new(n[0], n[1], n[2]);
        let m = v.magnitude();
        let dir = Dir::new(n[0], n[1], n[2]).unwrap();
        let on = Pnt::new(0.0, 0.0, 0.0).translated(&v.scaled(c / (m * m)));
        let axes = Ax2::from_pnt_dir(on, dir);
        let (vx, vy) = (*axes.x_direction(), *axes.y_direction());
        let h = 200.0;
        let corner = Pnt::new(
            on.x() - h * (vx.x() + vy.x()),
            on.y() - h * (vx.y() + vy.y()),
            on.z() - h * (vx.z() + vy.z()),
        );
        let outside = MakeBox::from_axes(Ax2::new(corner, dir, vx).unwrap(), 2.0 * h, 2.0 * h, h)
            .solid()
            .unwrap()
            .into_shape();
        s = Cut::new(s, outside).shape().clone();
    }
    s
}

fn all_edges(s: &Shape) -> Vec<Edge> {
    let mut out: Vec<Edge> = Vec::new();
    let mut ex = Explorer::find(s, ShapeEnum::Edge);
    while ex.more() {
        let e = to_edge(ex.current()).unwrap();
        ex.next();
        if !out.iter().any(|o| o.as_shape().is_same(e.as_shape())) {
            out.push(e);
        }
    }
    out
}

fn mitred(s: Shape, d: f64, n_edges: usize) -> Shape {
    let edges = all_edges(&s);
    assert_eq!(edges.len(), n_edges);
    let mut c = MakeChamfer::new(s);
    c.set_mitre(true);
    for e in &edges {
        c.add_sym(d, e);
    }
    c.build();
    assert!(c.is_done(), "{:?}", c.last_error());
    c.shape().unwrap().clone()
}

fn check(label: &str, s: &Shape, volume: f64, area: f64, faces: usize) {
    let ana = occt_check::Analyzer::new(s, true).unwrap();
    assert!(ana.is_valid(s).unwrap(), "{label}: not a valid solid");
    let v = brep_gprop::volume_properties(s, false, false)
        .unwrap()
        .mass();
    let a = brep_gprop::surface_properties(s, false).unwrap().mass();
    assert!(
        (v - volume).abs() <= 1e-9 * volume,
        "{label}: volume {v} against {volume}"
    );
    assert!(
        (a - area).abs() <= 1e-9 * area,
        "{label}: area {a} against {area}"
    );
    let mut n = 0;
    let mut ex = Explorer::find(s, ShapeEnum::Face);
    while ex.more() {
        n += 1;
        ex.next();
    }
    assert_eq!(n, faces, "{label}: faces");
}

#[test]
fn octahedron_four_chamfers_meet_in_a_point() {
    let mut planes = Vec::new();
    for sx in [1.0, -1.0] {
        for sy in [1.0, -1.0] {
            for sz in [1.0, -1.0] {
                planes.push(([sx, sy, sz], 10.0));
            }
        }
    }
    let s = mitred(convex(&planes), 6f64.sqrt(), 12);
    let area = 64.0 * 3f64.sqrt() + 288.0 * 2f64.sqrt();
    check("octahedron", &s, 2944.0 / 3.0, area, 20);
}

#[test]
fn cube_three_chamfers_meet_in_a_point() {
    let s = MakeBox::from_corners(&Pnt::new(0.0, 0.0, 0.0), &Pnt::new(10.0, 10.0, 10.0))
        .solid()
        .unwrap()
        .into_shape();
    let s = mitred(s, 2.0, 12);
    check("cube", &s, 808.0, 453.587_878_478_679_84, 18);
}

#[test]
fn tetrahedron_three_chamfers_meet_in_a_point() {
    let v = [
        [1.0, 1.0, 1.0],
        [1.0, -1.0, -1.0],
        [-1.0, 1.0, -1.0],
        [-1.0, -1.0, 1.0],
    ];
    let planes: Vec<([f64; 3], f64)> = (0..4)
        .map(|k| {
            let n = [-v[k][0], -v[k][1], -v[k][2]];
            let p = v[(k + 1) % 4];
            (n, 5.0 * (n[0] * p[0] + n[1] * p[1] + n[2] * p[2]))
        })
        .collect();
    let s = mitred(convex(&planes), 1.0, 6);
    check(
        "tetrahedron",
        &s,
        298.776_643_872_851_54,
        275.468_733_431_157_66,
        10,
    );
}

#[test]
fn a_curved_face_is_refused_with_a_reason() {
    let s = occt_prim::api::MakeOneAxis::cylinder(5.0, 10.0)
        .solid()
        .unwrap()
        .into_shape();
    let edges = all_edges(&s);
    let mut c = MakeChamfer::new(s);
    c.set_mitre(true);
    for e in &edges {
        if occt_topo::brep::tool::degenerated(e) {
            continue;
        }
        c.add_sym(1.0, e);
    }
    c.build();
    assert!(!c.is_done());
    let why = format!("{:?}", c.last_error());
    assert!(why.contains("planar") || why.contains("curved"), "{why}");
}

#[test]
fn one_mitred_edge_runs_to_its_end_faces() {
    let s = MakeBox::from_corners(&Pnt::new(0.0, 0.0, 0.0), &Pnt::new(10.0, 10.0, 10.0))
        .solid()
        .unwrap()
        .into_shape();
    let edge = all_edges(&s)
        .into_iter()
        .find(|e| {
            let (a, b) = occt_topo::top_exp::vertices(e, false);
            let (p, q) = (
                occt_topo::brep::tool::pnt(&a),
                occt_topo::brep::tool::pnt(&b),
            );
            p.x().abs() < 1e-9 && q.x().abs() < 1e-9 && p.y().abs() < 1e-9 && q.y().abs() < 1e-9
        })
        .unwrap();
    let mut c = MakeChamfer::new(s);
    c.set_mitre(true);
    c.add_sym(2.0, &edge);
    c.build();
    assert!(c.is_done(), "{:?}", c.last_error());
    let s = c.shape().unwrap().clone();
    check(
        "one edge",
        &s,
        1000.0 - 10.0 * 2.0,
        600.0 - 2.0 * 2.0 * 10.0 + 10.0 * 8f64.sqrt() - 2.0 * 2.0,
        7,
    );
}

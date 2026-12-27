//! Tangent-paired ("developable") loft: closed forms, independent constructions, refusals, and the
//! OCCT 8.0.2 `ThruSections` goldens that show why the edge-paired loft is not a transition.
//!
//! SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

use std::f64::consts::{PI, TAU};
use std::sync::Arc;

use occt_brepbuilder::make_edge::{MakeEdge, MakeVertex};
use occt_brepbuilder::make_polygon::MakePolygon;
use occt_brepbuilder2::make_wire::MakeWire;
use occt_brepfill::api::{DevelopableLoft, SectionFeature, ThruSections};
use occt_brepfill::Error;
use occt_check::analyzer::Analyzer;
use occt_geom::geom2d::GeomCurve2d;
use occt_geom::{Circle as GeomCircle, Curve, Ellipse, GeomSurface, HCurve, Surface};
use occt_gp::{Ax2, Dir, Pnt};
use occt_gprop::brep_gprop::{surface_properties, volume_properties};
use occt_topo::brep::tool;
use occt_topo::top_abs::ShapeEnum;
use occt_topo::top_exp::{self, Explorer};
use occt_topo::top_tools::{IndexedDataMapOfShapeListOfShape, IndexedMapOfShape};
use occt_topo::topods::{self, Edge, Face, Shape, Wire};

// ---------------------------------------------------------------- construction helpers

fn polygon3(pts: &[[f64; 3]]) -> Wire {
    let p: Vec<Pnt> = pts.iter().map(|q| Pnt::new(q[0], q[1], q[2])).collect();
    MakePolygon::from_points(&p, true)
        .unwrap()
        .wire()
        .unwrap()
        .clone()
}

fn polygon(pts: &[(f64, f64)], z: f64) -> Wire {
    let p: Vec<[f64; 3]> = pts.iter().map(|&(x, y)| [x, y, z]).collect();
    polygon3(&p)
}

fn wire_of(edges: &[Edge]) -> Wire {
    let mut mw = MakeWire::new();
    for e in edges {
        mw.add_edge(e).unwrap();
    }
    mw.wire().unwrap().clone()
}

fn circle_curve(c: [f64; 3], n: [f64; 3], r: f64) -> HCurve {
    let ax = Ax2::from_pnt_dir(
        Pnt::new(c[0], c[1], c[2]),
        Dir::new(n[0], n[1], n[2]).unwrap(),
    );
    Arc::new(Curve::Circle(GeomCircle::new(ax, r).unwrap()))
}

fn circle_n(c: [f64; 3], n: [f64; 3], r: f64) -> Wire {
    wire_of(&[MakeEdge::curve(&circle_curve(c, n, r))
        .unwrap()
        .edge()
        .unwrap()
        .clone()])
}

fn circle(cx: f64, cy: f64, z: f64, r: f64) -> Wire {
    circle_n([cx, cy, z], [0.0, 0.0, 1.0], r)
}

fn arc_edge(cx: f64, cy: f64, z: f64, r: f64, a0: f64, a1: f64) -> Edge {
    MakeEdge::curve_params(&circle_curve([cx, cy, z], [0.0, 0.0, 1.0], r), a0, a1)
        .unwrap()
        .edge()
        .unwrap()
        .clone()
}

fn seg(p: [f64; 3], q: [f64; 3]) -> Edge {
    MakeEdge::from_points(&Pnt::new(p[0], p[1], p[2]), &Pnt::new(q[0], q[1], q[2]))
        .unwrap()
        .edge()
        .unwrap()
        .clone()
}

fn square() -> Wire {
    polygon(
        &[(-20.0, -20.0), (20.0, -20.0), (20.0, 20.0), (-20.0, 20.0)],
        0.0,
    )
}

fn octagon() -> Wire {
    polygon(
        &[
            (6.0, -14.0),
            (14.0, -6.0),
            (14.0, 6.0),
            (6.0, 14.0),
            (-6.0, 14.0),
            (-14.0, 6.0),
            (-14.0, -6.0),
            (-6.0, -14.0),
        ],
        30.0,
    )
}

fn loft(a: &Wire, b: &Wire) -> DevelopableLoft {
    let mut dl = DevelopableLoft::new(true);
    dl.add_wire(a);
    dl.add_wire(b);
    dl.build().expect("developable loft");
    assert!(dl.is_done());
    dl
}

fn loft_err(a: &Wire, b: &Wire) -> Error {
    let mut dl = DevelopableLoft::new(true);
    dl.add_wire(a);
    dl.add_wire(b);
    let e = dl.build().expect_err("refused");
    assert!(!dl.is_done());
    e
}

// ---------------------------------------------------------------- measuring helpers

fn count(s: &Shape, t: ShapeEnum) -> usize {
    let mut m = IndexedMapOfShape::new();
    top_exp::map_shapes(s, t, &mut m);
    m.extent()
}

fn vol_area(s: &Shape) -> (f64, f64) {
    (
        volume_properties(s, false, false).unwrap().mass(),
        surface_properties(s, false).unwrap().mass(),
    )
}

fn face_area(f: &Face) -> f64 {
    surface_properties(f.as_shape(), false).unwrap().mass()
}

fn assert_valid_solid(s: &Shape) {
    assert_eq!(s.shape_type(), ShapeEnum::Solid);
    assert!(
        Analyzer::new(s, true).unwrap().is_valid_shape().unwrap(),
        "BRepCheck finds the solid invalid"
    );
    assert_eq!(count(s, ShapeEnum::Shell), 1);
    // Every edge but the degenerate apex edges is shared by exactly two faces.
    let mut m = IndexedDataMapOfShapeListOfShape::new();
    top_exp::map_shapes_and_ancestors(s, ShapeEnum::Edge, ShapeEnum::Face, &mut m);
    for i in 1..=m.extent() {
        let e = topods::edge(m.find_key(i)).unwrap();
        if !tool::degenerated(&e) {
            assert_eq!(
                m.find_from_index(i).len(),
                2,
                "an edge is not shared by two faces"
            );
        }
    }
}

fn faces(s: &Shape) -> Vec<Face> {
    let mut out = Vec::new();
    let mut ex = Explorer::new(s, ShapeEnum::Face, ShapeEnum::Shape);
    while ex.more() {
        out.push(topods::face(ex.current()).unwrap());
        ex.next();
    }
    out
}

fn surface_kind(f: &Face) -> &'static str {
    match &*tool::surface(f).0.unwrap() {
        Surface::Plane(_) => "plane",
        Surface::Cone(_) => "cone",
        Surface::Cylinder(_) => "cylinder",
        Surface::BSpline(_) => "bspline",
        _ => "other",
    }
}

fn kinds(s: &Shape) -> Vec<&'static str> {
    faces(s).iter().map(surface_kind).collect()
}

fn n_of(v: &[&str], k: &str) -> usize {
    v.iter().filter(|x| **x == k).count()
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs().max(1.0)
}

fn assert_rel(what: &str, got: f64, want: f64, tol: f64) {
    assert!(
        rel(got, want) <= tol,
        "{what}: got {got:.15}, want {want:.15}, rel {:.3e}",
        rel(got, want)
    );
}

/// Composite 5-point Gauss-Legendre on `[a, b]`.
fn gauss(a: f64, b: f64, panels: usize, f: &dyn Fn(f64) -> f64) -> f64 {
    const X: [f64; 5] = [
        0.0,
        -0.538_469_310_105_683_1,
        0.538_469_310_105_683_1,
        -0.906_179_845_938_664,
        0.906_179_845_938_664,
    ];
    const W: [f64; 5] = [
        0.568_888_888_888_888_9,
        0.478_628_670_499_366_5,
        0.478_628_670_499_366_5,
        0.236_926_885_056_189_1,
        0.236_926_885_056_189_1,
    ];
    let h = (b - a) / panels as f64;
    let mut s = 0.0;
    for i in 0..panels {
        let m = a + (i as f64 + 0.5) * h;
        for k in 0..5 {
            s += W[k] * f(m + 0.5 * h * X[k]);
        }
    }
    0.5 * h * s
}

type V3 = [f64; 3];
fn sub(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
fn cross(a: V3, b: V3) -> V3 {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn norm(a: V3) -> f64 {
    dot(a, a).sqrt()
}
fn tri_area(a: V3, b: V3, c: V3) -> f64 {
    0.5 * norm(cross(sub(b, a), sub(c, a)))
}

/// Area of the ruled surface joining `c1 + r1 (cos φ, sin φ, 0)` and `c2 + r2 (cos φ, sin φ, 0)`
/// over `φ ∈ [p0, p1]` (`r = 0` for an apex), by 2D Gauss-Legendre: an independent check of the
/// B-spline cone and arc-to-arc pieces.
fn ruled_area(c1: V3, r1: f64, c2: V3, r2: f64, p0: f64, p1: f64) -> f64 {
    gauss(p0, p1, 64, &|phi| {
        let (s, c) = phi.sin_cos();
        let a = [c1[0] + r1 * c, c1[1] + r1 * s, c1[2]];
        let b = [c2[0] + r2 * c, c2[1] + r2 * s, c2[2]];
        let (da, db) = ([-r1 * s, r1 * c, 0.0], [-r2 * s, r2 * c, 0.0]);
        let sv = sub(b, a);
        gauss(0.0, 1.0, 8, &|v| {
            let su = [
                da[0] + v * (db[0] - da[0]),
                da[1] + v * (db[1] - da[1]),
                0.0,
            ];
            norm(cross(su, sv))
        })
    })
}

/// Convex hull volume and area of a point set by brute force over supporting planes (n ≤ 16).
fn hull_vol_area(p: &[V3]) -> (f64, f64) {
    let n = p.len();
    let mut c = [0.0; 3];
    for q in p {
        c = [
            c[0] + q[0] / n as f64,
            c[1] + q[1] / n as f64,
            c[2] + q[2] / n as f64,
        ];
    }
    let mut planes: Vec<(V3, f64)> = Vec::new();
    for i in 0..n {
        for j in i + 1..n {
            for k in j + 1..n {
                let nr = cross(sub(p[j], p[i]), sub(p[k], p[i]));
                if norm(nr) < 1e-9 {
                    continue;
                }
                let mut nu = [nr[0] / norm(nr), nr[1] / norm(nr), nr[2] / norm(nr)];
                let mut d = dot(nu, p[i]);
                if dot(nu, c) > d {
                    nu = [-nu[0], -nu[1], -nu[2]];
                    d = -d;
                }
                let supporting = p.iter().all(|q| dot(nu, *q) <= d + 1e-9);
                let known = planes
                    .iter()
                    .any(|(m, e)| norm(sub(*m, nu)) < 1e-9 && (e - d).abs() < 1e-9);
                if supporting && !known {
                    planes.push((nu, d));
                }
            }
        }
    }
    let (mut vol, mut area) = (0.0, 0.0);
    for (nu, d) in planes {
        let on: Vec<V3> = p
            .iter()
            .copied()
            .filter(|q| (dot(nu, *q) - d).abs() < 1e-9)
            .collect();
        let mut m = [0.0; 3];
        for q in &on {
            m = [
                m[0] + q[0] / on.len() as f64,
                m[1] + q[1] / on.len() as f64,
                m[2] + q[2] / on.len() as f64,
            ];
        }
        let t = sub(on[0], m);
        let x = [t[0] / norm(t), t[1] / norm(t), t[2] / norm(t)];
        let y = cross(nu, x);
        let mut ang: Vec<(f64, V3)> = on
            .iter()
            .map(|q| (dot(sub(*q, m), y).atan2(dot(sub(*q, m), x)), *q))
            .collect();
        ang.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
        let mut fa = 0.0;
        for i in 0..ang.len() {
            fa += tri_area(m, ang[i].1, ang[(i + 1) % ang.len()].1);
        }
        area += fa;
        vol += fa * (d - dot(nu, c)) / 3.0;
    }
    (vol, area)
}

// ---------------------------------------------------------------- OCCT ThruSections (edge pairing)

/// OCCT 8.0.2 `BRepOffsetAPI_ThruSections(true, ruled, 1e-6)` on the two transition cases (probe in
/// /data/occt-bench/a1-scratch/loftp/probe.cpp; ruled and smooth give the same). The port agrees, and
/// neither is the transition: OCCT cuts edges to equal counts and rules edge to edge.
#[test]
fn thru_sections_goldens_on_transition_sections() {
    let cases: [(&str, Wire, f64, f64, usize, usize, usize); 2] = [
        (
            "square-octagon",
            octagon(),
            32845.71428571429,
            6087.268274340374,
            14,
            36,
            24,
        ),
        (
            "square-round",
            circle(0.0, 0.0, 30.0, 15.0),
            33872.379263137285,
            6171.861003682908,
            7,
            15,
            10,
        ),
    ];
    for (name, b, vol, area, nf, ne, nv) in cases {
        let mut ts = ThruSections::new(true, true, 1e-6);
        ts.add_wire(&square());
        ts.add_wire(&b);
        ts.build().unwrap();
        assert!(ts.is_done(), "{name}");
        let s = ts.shape().clone();
        let (v, a) = vol_area(&s);
        assert_rel(name, v, vol, 1e-9);
        assert_rel(name, a, area, 1e-9);
        let topo = (
            count(&s, ShapeEnum::Face),
            count(&s, ShapeEnum::Edge),
            count(&s, ShapeEnum::Vertex),
        );
        assert_eq!(topo, (nf, ne, nv), "{name}");
    }
}

// ---------------------------------------------------------------- the bench transitions

#[test]
fn square_to_octagon() {
    let dl = loft(&square(), &octagon());
    let s = dl.shape();
    assert_valid_solid(s);
    let (v, a) = vol_area(s);
    assert_rel("volume", v, 33760.0, 1e-9);
    let area = 2256.0 + 624.0 * 26f64.sqrt() + 160.0 * 22f64.sqrt();
    assert_rel("area", a, area, 1e-9);
    let k = kinds(s);
    assert_eq!(k.len(), 10);
    assert_eq!(n_of(&k, "plane"), 10);
    let lat = dl.lateral_faces();
    assert_eq!(lat.len(), 8);
    let pairs = |f, s| lat.iter().filter(|l| (l.first, l.second) == (f, s)).count();
    assert_eq!(pairs(SectionFeature::Edge, SectionFeature::Edge), 4);
    assert_eq!(pairs(SectionFeature::Vertex, SectionFeature::Edge), 4);
    assert_eq!(count(s, ShapeEnum::Edge), 20);
    assert_eq!(count(s, ShapeEnum::Vertex), 12);
    assert!(!dl.first_shape().is_null() && !dl.last_shape().is_null());
}

#[test]
fn square_to_round() {
    let dl = loft(&square(), &circle(0.0, 0.0, 30.0, 15.0));
    let s = dl.shape();
    assert_valid_solid(s);
    let (v, a) = vol_area(s);
    assert_rel("volume", v, 28000.0 + 2250.0 * PI, 1e-9);
    assert_rel("area", a, 6241.372840065616, 1e-9);
    let fs = faces(s);
    assert_eq!(fs.len(), 10);
    let k = kinds(s);
    assert_eq!((n_of(&k, "plane"), n_of(&k, "bspline")), (6, 4));
    let lat = dl.lateral_faces();
    let of = |f, s| -> Vec<&Face> {
        lat.iter()
            .filter(|l| (l.first, l.second) == (f, s))
            .map(|l| &l.face)
            .collect()
    };
    let tri = of(SectionFeature::Edge, SectionFeature::Arc);
    let cones = of(SectionFeature::Vertex, SectionFeature::Arc);
    assert_eq!((tri.len(), cones.len()), (4, 4));
    assert!(tri.iter().all(|f| surface_kind(f) == "plane"));
    assert!(cones.iter().all(|f| surface_kind(f) == "bspline"));
    // The floor, the disk and the triangles alone.
    let planar: f64 = fs
        .iter()
        .filter(|f| surface_kind(f) == "plane")
        .map(face_area)
        .sum();
    assert_rel(
        "planar area",
        planar,
        1600.0 + 225.0 * PI + 400.0 * 37f64.sqrt(),
        1e-11,
    );
    // Each cone is the oblique cone from a corner to a quarter circle.
    let cone_area: f64 = cones.iter().map(|f| face_area(f)).sum();
    let q = ruled_area(
        [20.0, 20.0, 0.0],
        0.0,
        [0.0, 0.0, 30.0],
        15.0,
        0.0,
        0.5 * PI,
    );
    assert_rel("cone area", cone_area, 4.0 * q, 1e-9);
    assert_tangent_rulings(s, 8);
}

/// Along every ruling shared by a plane and a curved face, the curved face's normal (from its own
/// surface and pcurve) is parallel to the plane's: the triangle and the cone are tangent.
fn assert_tangent_rulings(s: &Shape, expected: usize) {
    let mut m = IndexedDataMapOfShapeListOfShape::new();
    top_exp::map_shapes_and_ancestors(s, ShapeEnum::Edge, ShapeEnum::Face, &mut m);
    let mut checked = 0;
    for i in 1..=m.extent() {
        let e = topods::edge(m.find_key(i)).unwrap();
        let fl: Vec<Face> = m
            .find_from_index(i)
            .iter()
            .map(|f| topods::face(f).unwrap())
            .collect();
        if fl.len() != 2 {
            continue;
        }
        let (pl, cu) = match (surface_kind(&fl[0]), surface_kind(&fl[1])) {
            ("plane", "bspline" | "cone") => (&fl[0], &fl[1]),
            ("bspline" | "cone", "plane") => (&fl[1], &fl[0]),
            _ => continue,
        };
        let ps = tool::surface(pl).0.unwrap();
        let Surface::Plane(p) = &*ps else {
            unreachable!()
        };
        let pln = p.pln();
        let d = pln.position().direction();
        let pn = [d.x(), d.y(), d.z()];
        // Only rulings (lines): a cap's arc edge meets the cap at an angle.
        if !matches!(tool::curve(&e).0.as_deref(), Some(Curve::Line(_))) {
            continue;
        }
        let cs = tool::surface(cu).0.unwrap();
        let (pc, f0, f1, _) = tool::curve_on_surface(&e, cu);
        let pc = pc.unwrap();
        for j in 1..10 {
            let t = f0 + (f1 - f0) * j as f64 / 10.0;
            let uv = pc.d0(t).unwrap();
            let d = cs.d1(uv.x(), uv.y()).unwrap();
            let n = cross(
                [d.d1u.x(), d.d1u.y(), d.d1u.z()],
                [d.d1v.x(), d.d1v.y(), d.d1v.z()],
            );
            let sinang = norm(cross(n, pn)) / norm(n);
            assert!(
                sinang < 1e-9,
                "a ruling is not a tangent edge: sin = {sinang:e}"
            );
        }
        checked += 1;
    }
    assert_eq!(checked, expected);
}

// ---------------------------------------------------------------- closed forms

#[test]
fn coaxial_circles_frustum_and_cylinder() {
    let (r1, r2, h) = (12.0, 5.0, 20.0);
    let dl = loft(&circle(0.0, 0.0, 0.0, r1), &circle(0.0, 0.0, h, r2));
    let s = dl.shape();
    assert_valid_solid(s);
    let (v, a) = vol_area(s);
    assert_rel(
        "frustum volume",
        v,
        PI * h / 3.0 * (r1 * r1 + r1 * r2 + r2 * r2),
        1e-9,
    );
    assert_rel(
        "frustum area",
        a,
        PI * (r1 + r2) * h.hypot(r1 - r2) + PI * (r1 * r1 + r2 * r2),
        1e-9,
    );
    let k = kinds(s);
    assert_eq!((k.len(), n_of(&k, "cone"), n_of(&k, "plane")), (3, 1, 2));
    assert_eq!(dl.lateral_faces()[0].first, SectionFeature::Arc);

    // Circles that start at different angles still give one face; equal radii give a cylinder.
    let b = wire_of(&[arc_edge(0.0, 0.0, h, 7.0, 1.0, 1.0 + TAU)]);
    let dl = loft(&circle(0.0, 0.0, 0.0, 7.0), &b);
    let s = dl.shape();
    assert_valid_solid(s);
    let (v, a) = vol_area(s);
    assert_rel("cylinder volume", v, PI * 49.0 * h, 1e-9);
    assert_rel("cylinder area", a, TAU * 7.0 * h + 2.0 * PI * 49.0, 1e-9);
    let k = kinds(s);
    assert_eq!((k.len(), n_of(&k, "cylinder")), (3, 1));
}

#[test]
fn squares_rotated_45_degrees() {
    let (a, h) = (10.0, 20.0);
    let r = a * 2f64.sqrt();
    let b = polygon(&[(r, 0.0), (0.0, r), (-r, 0.0), (0.0, -r)], h);
    let dl = loft(&polygon(&[(-a, -a), (a, -a), (a, a), (-a, a)], 0.0), &b);
    let s = dl.shape();
    assert_valid_solid(s);
    // V = h (|S| + M + |O|) / 3 with M the mixed area: M = ½ Σ h_O(u_i) |e_i| = 4 √2 a².
    let mixed = 4.0 * 2f64.sqrt() * a * a;
    let (v, ar) = vol_area(s);
    assert_rel(
        "volume",
        v,
        h * (4.0 * a * a + mixed + 4.0 * a * a) / 3.0,
        1e-9,
    );
    // Eight triangles of base 2a and slant height √(h² + (a√2 - a)²), plus the two squares.
    let slant = h.hypot(a * (2f64.sqrt() - 1.0));
    assert_rel("area", ar, 8.0 * a * slant + 8.0 * a * a, 1e-9);
    let k = kinds(s);
    assert_eq!((k.len(), n_of(&k, "plane")), (10, 10));
    assert!(dl.lateral_faces().iter().all(|l| l.first != l.second));
}

#[test]
fn polygon_to_point_pyramid() {
    let base = [
        (0.0, 0.0),
        (14.0, -3.0),
        (22.0, 6.0),
        (15.0, 17.0),
        (2.0, 12.0),
    ];
    let apex = [9.0, 25.0, 18.0];
    for vertex_first in [false, true] {
        let mut dl = DevelopableLoft::new(true);
        let v = MakeVertex::new(&Pnt::new(apex[0], apex[1], apex[2]));
        if vertex_first {
            dl.add_vertex(&v);
            dl.add_wire(&polygon(&base, 0.0));
        } else {
            dl.add_wire(&polygon(&base, 0.0));
            dl.add_vertex(&v);
        }
        dl.build().unwrap();
        let s = dl.shape();
        assert_valid_solid(s);
        let mut b_area = 0.0;
        let mut lat = 0.0;
        for i in 0..base.len() {
            let (p, q) = (base[i], base[(i + 1) % base.len()]);
            b_area += 0.5 * (p.0 * q.1 - q.0 * p.1);
            lat += tri_area([p.0, p.1, 0.0], [q.0, q.1, 0.0], apex);
        }
        let (vol, ar) = vol_area(s);
        assert_rel("pyramid volume", vol, b_area * apex[2] / 3.0, 1e-9);
        assert_rel("pyramid area", ar, b_area + lat, 1e-9);
        assert_eq!(kinds(s).len(), 6);
        assert_eq!(dl.first_shape().is_null(), vertex_first);
        assert_eq!(dl.last_shape().is_null(), !vertex_first);
        let want = if vertex_first {
            (SectionFeature::Vertex, SectionFeature::Edge)
        } else {
            (SectionFeature::Edge, SectionFeature::Vertex)
        };
        assert!(dl
            .lateral_faces()
            .iter()
            .all(|l| (l.first, l.second) == want));
    }
}

#[test]
fn circle_to_point_cones() {
    let (r, h) = (9.0, 16.0);
    // On the axis: a right circular cone (Geom cone).
    let mut dl = DevelopableLoft::new(true);
    dl.add_wire(&circle(1.0, 2.0, 0.0, r));
    dl.add_vertex(&MakeVertex::new(&Pnt::new(1.0, 2.0, h)));
    dl.build().unwrap();
    let s = dl.shape();
    assert_valid_solid(s);
    let (v, a) = vol_area(s);
    assert_rel("right cone volume", v, PI * r * r * h / 3.0, 1e-9);
    assert_rel("right cone area", a, PI * r * r + PI * r * r.hypot(h), 1e-9);
    assert_eq!(kinds(s), vec!["cone", "plane"]);

    // Off the axis: an oblique cone (exact rational B-spline); the volume is still πr²h/3.
    let ap = [13.0, -4.0, h];
    let mut dl = DevelopableLoft::new(true);
    dl.add_wire(&circle(1.0, 2.0, 0.0, r));
    dl.add_vertex(&MakeVertex::new(&Pnt::new(ap[0], ap[1], ap[2])));
    dl.build().unwrap();
    let s = dl.shape();
    assert_valid_solid(s);
    let (v, a) = vol_area(s);
    assert_rel("oblique cone volume", v, PI * r * r * h / 3.0, 1e-9);
    let lat = ruled_area([1.0, 2.0, 0.0], r, ap, 0.0, 0.0, TAU);
    assert_rel("oblique cone area", a, PI * r * r + lat, 1e-9);
    // One face per rational span (four quarter turns), so that default GProp measures it exactly.
    assert_eq!(
        kinds(s),
        vec!["bspline", "bspline", "bspline", "bspline", "plane"]
    );
}

#[test]
fn rectangle_to_offset_circle() {
    let (a, b, r, h) = (20.0, 12.0, 8.0, 25.0);
    let c = [6.0, -4.0, h];
    let dl = loft(
        &polygon(&[(-a, -b), (a, -b), (a, b), (-a, b)], 0.0),
        &circle(c[0], c[1], c[2], r),
    );
    let s = dl.shape();
    assert_valid_solid(s);
    // Cavalieri: the section at height t·h is (1 - t) R + t D, so V = h (|R| + M + |D|) / 3 with the
    // mixed area M = ½ r · perimeter(R) = 2 r (a + b), whatever the offset.
    let (v, ar) = vol_area(s);
    assert_rel(
        "volume",
        v,
        h / 3.0 * (4.0 * a * b + 2.0 * r * (a + b) + PI * r * r),
        1e-9,
    );
    // Area: the triangles (each side to the circle point with the same normal), the four oblique
    // cone quarters by quadrature, and the caps.
    let corners = [[-a, -b, 0.0], [a, -b, 0.0], [a, b, 0.0], [-a, b, 0.0]];
    let normals = [-0.5 * PI, 0.0, 0.5 * PI, PI];
    let mut area = 4.0 * a * b + PI * r * r;
    for i in 0..4 {
        let t = normals[i];
        let q = [c[0] + r * t.cos(), c[1] + r * t.sin(), h];
        area += tri_area(corners[i], corners[(i + 1) % 4], q);
        // Corner i + 1 faces the quarter arc between the normals of its two sides.
        area += ruled_area(corners[(i + 1) % 4], 0.0, c, r, t, t + 0.5 * PI);
    }
    assert_rel("area", ar, area, 1e-9);
    let k = kinds(s);
    assert_eq!(
        (k.len(), n_of(&k, "plane"), n_of(&k, "bspline")),
        (10, 6, 4)
    );
    assert_tangent_rulings(s, 8);
}

#[test]
fn stadium_to_circle_arc_to_arc() {
    // A stadium (two lines, two half circles) to a circle: the half circles face circle arcs with the
    // same normals (non-coaxial, different radii: an oblique cone piece, ruled B-spline).
    let (d, r1, r2, h) = (10.0, 8.0, 15.0, 20.0);
    let st = wire_of(&[
        seg([-d, -r1, 0.0], [d, -r1, 0.0]),
        arc_edge(d, 0.0, 0.0, r1, -0.5 * PI, 0.5 * PI),
        seg([d, r1, 0.0], [-d, r1, 0.0]),
        arc_edge(-d, 0.0, 0.0, r1, 0.5 * PI, 1.5 * PI),
    ]);
    let dl = loft(&st, &circle(0.0, 0.0, h, r2));
    let s = dl.shape();
    assert_valid_solid(s);
    let s_area = 4.0 * d * r1 + PI * r1 * r1;
    let mixed = r2 * (2.0 * d + PI * r1);
    let (v, ar) = vol_area(s);
    assert_rel("volume", v, h / 3.0 * (s_area + mixed + PI * r2 * r2), 1e-9);
    let tri = 2.0 * 0.5 * 2.0 * d * h.hypot(r2 - r1);
    let arcs = ruled_area([d, 0.0, 0.0], r1, [0.0, 0.0, h], r2, -0.5 * PI, 0.5 * PI)
        + ruled_area([-d, 0.0, 0.0], r1, [0.0, 0.0, h], r2, 0.5 * PI, 1.5 * PI);
    assert_rel("area", ar, s_area + PI * r2 * r2 + tri + arcs, 1e-9);
    let lat = dl.lateral_faces();
    let pairs = |f, s| lat.iter().filter(|l| (l.first, l.second) == (f, s)).count();
    // Each half circle faces its arc over two rational spans, one face each.
    assert_eq!(pairs(SectionFeature::Arc, SectionFeature::Arc), 4);
    assert_eq!(pairs(SectionFeature::Edge, SectionFeature::Arc), 2);
    let k = kinds(s);
    assert_eq!((k.len(), n_of(&k, "bspline"), n_of(&k, "plane")), (8, 4, 4));
    assert_tangent_rulings(s, 4);
}

/// A rounded rectangle (G1 line-arc junctions, given clockwise) to a square whose first side is split
/// in two collinear edges: the fillets face the square's corners (cone pieces), the sides face the
/// parallel sides (trapezoids).
#[test]
fn rounded_rectangle_to_square() {
    let (a, b, rho, s2, h) = (14.0, 9.0, 5.0, 8.0, 22.0);
    let (xa, yb) = (a, b + rho);
    // Counter-clockwise outline, then reversed into a clockwise wire.
    let mut edges = vec![
        seg([-a, -yb, 0.0], [a, -yb, 0.0]),
        arc_edge(a, -b, 0.0, rho, -0.5 * PI, 0.0),
        seg([xa + rho, -b, 0.0], [xa + rho, b, 0.0]),
        arc_edge(a, b, 0.0, rho, 0.0, 0.5 * PI),
        seg([a, yb, 0.0], [-a, yb, 0.0]),
        arc_edge(-a, b, 0.0, rho, 0.5 * PI, PI),
        seg([-a - rho, b, 0.0], [-a - rho, -b, 0.0]),
        arc_edge(-a, -b, 0.0, rho, PI, 1.5 * PI),
    ];
    edges.reverse();
    let edges: Vec<Edge> = edges
        .into_iter()
        .map(|e| topods::edge(&e.reversed()).unwrap())
        .collect();
    let rr = wire_of(&edges);
    let sq = polygon(&[(-s2, -s2), (0.0, -s2), (s2, -s2), (s2, s2), (-s2, s2)], h);
    let dl = loft(&rr, &sq);
    let s = dl.shape();
    assert_valid_solid(s);
    // A = R ⊕ D_rho, so M(A, S) = M(R, S) + M(D_rho, S) = 2 s (a + b) + ½ rho · 8 s.
    let area_a = 4.0 * a * b + 2.0 * rho * (2.0 * a + 2.0 * b) + PI * rho * rho;
    let mixed = 2.0 * s2 * (a + b) + 4.0 * rho * s2;
    let (v, ar) = vol_area(s);
    assert_rel(
        "volume",
        v,
        h / 3.0 * (area_a + mixed + 4.0 * s2 * s2),
        1e-9,
    );
    let trap = |len_a: f64, off: f64| (len_a + 2.0 * s2) / 2.0 * h.hypot(off);
    let mut area =
        area_a + 4.0 * s2 * s2 + 2.0 * trap(2.0 * a, yb - s2) + 2.0 * trap(2.0 * b, xa + rho - s2);
    for (cx, cy, p0) in [
        (a, -b, -0.5 * PI),
        (a, b, 0.0),
        (-a, b, 0.5 * PI),
        (-a, -b, PI),
    ] {
        let corner = [s2 * cx.signum(), s2 * cy.signum(), h];
        area += ruled_area([cx, cy, 0.0], rho, corner, 0.0, p0, p0 + 0.5 * PI);
    }
    assert_rel("area", ar, area, 1e-9);
    let lat = dl.lateral_faces();
    let pairs = |f, s| lat.iter().filter(|l| (l.first, l.second) == (f, s)).count();
    assert_eq!(pairs(SectionFeature::Edge, SectionFeature::Edge), 4);
    assert_eq!(pairs(SectionFeature::Arc, SectionFeature::Vertex), 4);
    assert_eq!(lat.len(), 8);
    assert_tangent_rulings(s, 8);
}

#[test]
fn open_shell_when_not_solid() {
    let mut dl = DevelopableLoft::new(false);
    dl.add_wire(&square());
    dl.add_wire(&circle(0.0, 0.0, 30.0, 15.0));
    dl.build().unwrap();
    assert_eq!(dl.shape().shape_type(), ShapeEnum::Shell);
    assert_eq!(count(dl.shape(), ShapeEnum::Face), 8);
    assert!(dl.first_shape().is_null() && dl.last_shape().is_null());
    assert!(Analyzer::new(dl.shape(), true)
        .unwrap()
        .is_valid_shape()
        .unwrap());
}

// ---------------------------------------------------------------- non-parallel planes

#[test]
fn non_parallel_polygons_are_the_convex_hull() {
    let tri = [[-10.0, -8.0, 25.0], [12.0, -5.0, 30.0], [0.0, 12.0, 35.0]];
    let dl = loft(&square(), &polygon3(&tri));
    let s = dl.shape();
    assert_valid_solid(s);
    let mut pts: Vec<V3> = vec![
        [-20.0, -20.0, 0.0],
        [20.0, -20.0, 0.0],
        [20.0, 20.0, 0.0],
        [-20.0, 20.0, 0.0],
    ];
    pts.extend(tri);
    let (hv, ha) = hull_vol_area(&pts);
    let (v, a) = vol_area(s);
    assert_rel("volume", v, hv, 1e-9);
    assert_rel("area", a, ha, 1e-9);
    assert!(kinds(s).iter().all(|k| *k == "plane"));
}

fn regular(c: V3, n: V3, r: f64, k: usize) -> Vec<V3> {
    let nn = norm(n);
    let n = [n[0] / nn, n[1] / nn, n[2] / nn];
    let t = cross([0.0, 1.0, 0.0], n);
    let x = [t[0] / norm(t), t[1] / norm(t), t[2] / norm(t)];
    let y = cross(n, x);
    (0..k)
        .map(|i| {
            let (s, co) = (TAU * i as f64 / k as f64).sin_cos();
            [
                c[0] + r * (co * x[0] + s * y[0]),
                c[1] + r * (co * x[1] + s * y[1]),
                c[2] + r * (co * x[2] + s * y[2]),
            ]
        })
        .collect()
}

/// A circle in a tilted plane: the exact loft lies between the lofts to the inscribed and the
/// circumscribed polygons (volume and area of convex bodies are monotone under inclusion).
#[test]
fn non_parallel_circle_is_sandwiched_by_polygons() {
    let (c, n, r) = ([3.0, 2.0, 30.0], [0.25, -0.15, 1.0], 10.0);
    let k = 256;
    let ins = polygon3(&regular(c, n, r, k));
    let out = polygon3(&regular(c, n, r / (PI / k as f64).cos(), k));
    for circle_first in [false, true] {
        let pair = |w: &Wire| {
            if circle_first {
                loft(w, &square())
            } else {
                loft(&square(), w)
            }
        };
        let dl = pair(&circle_n(c, n, r));
        let s = dl.shape();
        assert_valid_solid(s);
        let (v, a) = vol_area(s);
        let (vi, ai) = vol_area(pair(&ins).shape());
        let (vo, ao) = vol_area(pair(&out).shape());
        assert!(vi < v && v < vo, "volume {vi} < {v} < {vo}");
        assert!(ai < a && a < ao, "area {ai} < {a} < {ao}");
        assert!((vo - vi) / v < 2e-4 && (ao - ai) / a < 2e-4);
        let k = kinds(s);
        assert!(n_of(&k, "bspline") >= 4 && n_of(&k, "plane") == 6, "{k:?}");
        assert_tangent_rulings(s, 8);
    }
    // The circle below, a tilted triangle above: arcs of the first section face corners of the second.
    let tri_pts = [[-10.0, -8.0, 25.0], [12.0, -5.0, 30.0], [0.0, 12.0, 35.0]];
    let s = loft(&circle(0.0, 0.0, 0.0, 15.0), &polygon3(&tri_pts))
        .shape()
        .clone();
    assert_valid_solid(&s);
    let (v, _) = vol_area(&s);
    let mut pi = regular([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], 15.0, 12);
    let mut po = regular(
        [0.0, 0.0, 0.0],
        [0.0, 0.0, 1.0],
        15.0 / (PI / 12.0).cos(),
        12,
    );
    pi.extend(tri_pts);
    po.extend(tri_pts);
    let (vi, _) = hull_vol_area(&pi);
    let (vo, _) = hull_vol_area(&po);
    assert!(vi < v && v < vo, "volume {vi} < {v} < {vo}");
}

// ---------------------------------------------------------------- refusals

#[test]
fn refusals() {
    let not_impl = |e: Error| assert!(matches!(e, Error::NotImplemented(_)), "{e}");
    // Two arcs facing each other in non-parallel planes.
    not_impl(loft_err(
        &circle(0.0, 0.0, 0.0, 10.0),
        &circle_n([0.0, 0.0, 30.0], [0.2, 0.0, 1.0], 8.0),
    ));
    // Non-convex (an L).
    let l = polygon(
        &[
            (0.0, 0.0),
            (20.0, 0.0),
            (20.0, 8.0),
            (8.0, 8.0),
            (8.0, 20.0),
            (0.0, 20.0),
        ],
        0.0,
    );
    not_impl(loft_err(&l, &circle(5.0, 5.0, 20.0, 3.0)));
    // A concave arc (a bite out of a square).
    let bite = wire_of(&[
        seg([-10.0, -10.0, 0.0], [10.0, -10.0, 0.0]),
        seg([10.0, -10.0, 0.0], [10.0, 10.0, 0.0]),
        arc_edge(0.0, 10.0, 0.0, 10.0, PI, TAU),
        seg([-10.0, 10.0, 0.0], [-10.0, -10.0, 0.0]),
    ]);
    not_impl(loft_err(&bite, &circle(0.0, 0.0, 20.0, 3.0)));
    // Non-planar.
    let skew = polygon3(&[
        [0.0, 0.0, 0.0],
        [10.0, 0.0, 0.0],
        [10.0, 10.0, 2.0],
        [0.0, 10.0, 0.0],
    ]);
    not_impl(loft_err(&skew, &circle(5.0, 5.0, 20.0, 3.0)));
    // A section crossing the other's plane.
    let upright = polygon3(&[
        [-5.0, 0.0, -5.0],
        [5.0, 0.0, -5.0],
        [5.0, 0.0, 5.0],
        [-5.0, 0.0, 5.0],
    ]);
    not_impl(loft_err(&square(), &upright));
    // An ellipse.
    let ax = Ax2::from_pnt_dir(Pnt::new(0.0, 0.0, 20.0), Dir::new(0.0, 0.0, 1.0).unwrap());
    let el: HCurve = Arc::new(Curve::Ellipse(Ellipse::new(ax, 6.0, 3.0).unwrap()));
    not_impl(loft_err(
        &square(),
        &wire_of(&[MakeEdge::curve(&el).unwrap().edge().unwrap().clone()]),
    ));
    // Three sections; two points.
    let mut dl = DevelopableLoft::new(true);
    dl.add_wire(&square());
    dl.add_wire(&octagon());
    dl.add_wire(&circle(0.0, 0.0, 60.0, 5.0));
    not_impl(dl.build().unwrap_err());
    let mut dl = DevelopableLoft::new(true);
    dl.add_vertex(&MakeVertex::new(&Pnt::new(0.0, 0.0, 0.0)));
    dl.add_vertex(&MakeVertex::new(&Pnt::new(0.0, 0.0, 5.0)));
    assert!(matches!(dl.build().unwrap_err(), Error::Construction(_)));
}

#[test]
fn smooth_loft_through_circles_is_rigid_motion_invariant() {
    use occt_brepfill::api::ThruSections;
    use occt_geom::Circle;
    use occt_gp::{Ax3, Trsf};

    let build_in = |frame: &Ax3| -> Shape {
        let mut tr = Trsf::new();
        tr.set_displacement(&Ax3::default(), frame);
        let section = |z: f64, r: f64| -> Wire {
            let ax = Ax2::new(Pnt::new(0.0, 0.0, z), Dir::DZ, Dir::DX)
                .unwrap()
                .transformed(&tr);
            let c: HCurve = Arc::new(Curve::Circle(Circle::new(ax, r).unwrap()));
            let e = MakeEdge::curve(&c).unwrap().edge().unwrap().clone();
            wire_of(&[e])
        };
        let mut ts = ThruSections::new(true, false, 1e-7);
        ts.add_wire(&section(0.0, 4.0));
        ts.add_wire(&section(4.0, 2.2));
        ts.add_wire(&section(9.0, 5.1));
        ts.build().unwrap();
        assert!(ts.is_done());
        ts.shape().clone()
    };

    let unmoved = build_in(&Ax3::default());
    let moved_frame = Ax3::new(
        Pnt::new(-27.4, 31.8, 19.2),
        Dir::new(0.37, -0.61, 0.70).unwrap(),
        Dir::new(0.84, 0.54, 0.03).unwrap(),
    )
    .unwrap();
    let moved = build_in(&moved_frame);

    let (vu, au) = vol_area(&unmoved);
    let (vm, am) = vol_area(&moved);
    assert!((vu - vm).abs() < 1e-7, "volume drift: {vu} vs {vm}");
    assert!((au - am).abs() < 1e-7, "area drift: {au} vs {am}");
}

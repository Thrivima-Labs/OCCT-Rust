//! Exact Minkowski sums of convex solids (`occt_offset::minkowski_sum`). OCCT has no such
//! operation, so every result is held to a closed form: the brep-bench rounded boxes against
//! Steiner's formula, zonotopes against `V = Σ|det|`, `A = 2Σ‖g_i × g_j‖`, a box and a ball against
//! Steiner, two balls, and tetrahedra against an independent convex hull of their vertex sums.

use std::f64::consts::PI;
use std::sync::Arc;
use std::time::Instant;

use occt_brepbuilder::{MakeEdge, MakeFace, MakePolygon, MakeWire};
use occt_check::Analyzer;
use occt_geom::{Plane, Surface};
use occt_gp::{Ax2, Dir, Pnt, Vec3};
use occt_gprop::brep_gprop;
use occt_offset::api::MakeOffsetShape;
use occt_offset::{minkowski_sum, JoinType, MinkowskiError, OffsetMode};
use occt_prim::api::{MakeBox, MakeOneAxis};
use occt_prim::prism::MakePrism;
use occt_topo::brep::tool as bt;
use occt_topo::{top_exp, Explorer, Face, IndexedMapOfShape, Shape, ShapeEnum};

type V = [f64; 3];

fn count(s: &Shape, t: ShapeEnum) -> usize {
    let mut m = IndexedMapOfShape::new();
    top_exp::map_shapes(s, t, &mut m);
    m.extent()
}

/// (planes, cylinders, spheres, others)
fn faces_by_type(s: &Shape) -> (usize, usize, usize, usize) {
    let mut n = (0, 0, 0, 0);
    let mut ex = Explorer::find(s, ShapeEnum::Face);
    while ex.more() {
        let f = Face::try_from(ex.current().clone()).unwrap();
        match bt::surface(&f).0.as_deref() {
            Some(Surface::Plane(_)) => n.0 += 1,
            Some(Surface::Cylinder(_)) => n.1 += 1,
            Some(Surface::Sphere(_)) => n.2 += 1,
            _ => n.3 += 1,
        }
        ex.next();
    }
    n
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

fn assert_valid(label: &str, s: &Shape) {
    assert_eq!(s.shape_type(), ShapeEnum::Solid, "{label}: a solid");
    assert!(
        Analyzer::new(s, true).unwrap().is_valid_shape().unwrap(),
        "{label}: BRepCheck-valid"
    );
}

fn assert_close(label: &str, got: f64, want: f64, rel: f64) {
    assert!(
        (got - want).abs() <= rel * want.abs(),
        "{label}: {got} against {want} (relative {:.2e})",
        (got - want).abs() / want.abs()
    );
}

fn sub(a: V, b: V) -> V {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
fn add(a: V, b: V) -> V {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}
fn dot(a: V, b: V) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn cross(a: V, b: V) -> V {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn norm(a: V) -> f64 {
    dot(a, a).sqrt()
}
fn scale(a: V, s: f64) -> V {
    [a[0] * s, a[1] * s, a[2] * s]
}
fn det(a: V, b: V, c: V) -> f64 {
    dot(a, cross(b, c))
}

/// A box of full sides `(a, b, c)` along the orthonormal right-handed `(u, v, w)`, centred at `o`.
fn boxed(o: V, (u, v, w): (V, V, V), (a, b, c): (f64, f64, f64)) -> Shape {
    let corner = sub(
        o,
        add(add(scale(u, a / 2.0), scale(v, b / 2.0)), scale(w, c / 2.0)),
    );
    let ax = Ax2::new(
        Pnt::new(corner[0], corner[1], corner[2]),
        Dir::new(w[0], w[1], w[2]).unwrap(),
        Dir::new(u[0], u[1], u[2]).unwrap(),
    )
    .unwrap();
    MakeBox::from_axes(ax, a, b, c).solid().unwrap().into()
}

const AXES: (V, V, V) = ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);

/// `s` grown by `r` with the arc join: planes, cylinders and spheres.
fn grown(s: &Shape, r: f64) -> Shape {
    let mut mo = MakeOffsetShape::new();
    mo.perform_by_join(
        s,
        r,
        1e-7,
        OffsetMode::Skin,
        true,
        false,
        JoinType::Arc,
        false,
    );
    assert!(mo.is_done());
    mo.shape().clone()
}

fn polygon_face(pts: &[V]) -> Face {
    let p = |a: V| Pnt::new(a[0], a[1], a[2]);
    let mut mw = MakeWire::new();
    for i in 0..pts.len() {
        let e = MakeEdge::from_points(&p(pts[i]), &p(pts[(i + 1) % pts.len()])).unwrap();
        mw.add_edge(e.edge().unwrap()).unwrap();
    }
    let n = cross(sub(pts[1], pts[0]), sub(pts[2], pts[0]));
    let pl = Arc::new(Surface::Plane(Plane::from_pnt_dir(
        p(pts[0]),
        Dir::new(n[0], n[1], n[2]).unwrap(),
    )));
    MakeFace::surface_wire(&pl, mw.wire().unwrap(), true)
        .unwrap()
        .face_result()
        .unwrap()
        .clone()
}

/// The tetrahedron on four points, faces sewn into a solid.
fn tetrahedron(p: [V; 4]) -> Shape {
    let c = scale(add(add(p[0], p[1]), add(p[2], p[3])), 0.25);
    let mut sw = occt_sewing::Sewing::new(1e-6, true, true, false, false);
    for skip in 0..4 {
        let mut t: Vec<V> = (0..4).filter(|&i| i != skip).map(|i| p[i]).collect();
        let n = cross(sub(t[1], t[0]), sub(t[2], t[0]));
        if dot(n, sub(t[0], c)) < 0.0 {
            t.swap(1, 2);
        }
        sw.add(polygon_face(&t).as_shape()).unwrap();
    }
    sw.perform().unwrap();
    let sh = Explorer::find(sw.sewed_shape(), ShapeEnum::Shell)
        .current()
        .clone();
    let bb = occt_topo::Builder;
    let solid = bb.make_solid();
    bb.add(solid.as_shape(), &sh).unwrap();
    let s = solid.into_shape();
    if volume(&s) < 0.0 {
        s.reversed()
    } else {
        s
    }
}

/// Facets of the convex hull of `pts` by brute force: (unit normal, offset, area). Independent
/// of the sum's construction: every plane through three points with all points on one side.
fn hull_facets(pts: &[V]) -> Vec<(V, f64, f64)> {
    let size = pts.iter().map(|&p| norm(p)).fold(0.0, f64::max).max(1.0);
    let eps = 1e-9 * size;
    let mut out: Vec<(V, f64, f64)> = Vec::new();
    for i in 0..pts.len() {
        for j in (i + 1)..pts.len() {
            for k in (j + 1)..pts.len() {
                let n = cross(sub(pts[j], pts[i]), sub(pts[k], pts[i]));
                let l = norm(n);
                if l < 1e-9 * size * size {
                    continue;
                }
                let mut n = scale(n, 1.0 / l);
                let h = dot(n, pts[i]);
                let (mut above, mut below) = (false, false);
                for &q in pts {
                    let s = dot(n, q) - h;
                    above |= s > eps;
                    below |= s < -eps;
                }
                if above && below {
                    continue;
                }
                if above {
                    n = scale(n, -1.0);
                }
                let h = dot(n, pts[i]);
                if out.iter().any(|f| norm(sub(f.0, n)) < 1e-9) {
                    continue;
                }
                // Area of the facet: 2D hull of the points on its plane.
                let e1 = {
                    let t = if n[0].abs() < 0.9 {
                        [1.0, 0.0, 0.0]
                    } else {
                        [0.0, 1.0, 0.0]
                    };
                    let c = cross(n, t);
                    scale(c, 1.0 / norm(c))
                };
                let e2 = cross(n, e1);
                let mut q2: Vec<(f64, f64)> = pts
                    .iter()
                    .filter(|&&q| (dot(n, q) - h).abs() <= eps)
                    .map(|&q| (dot(q, e1), dot(q, e2)))
                    .collect();
                q2.sort_by(|a, b| a.partial_cmp(b).unwrap());
                q2.dedup_by(|a, b| (a.0 - b.0).abs() < eps && (a.1 - b.1).abs() < eps);
                let turn = |o: (f64, f64), a: (f64, f64), b: (f64, f64)| {
                    (a.0 - o.0) * (b.1 - o.1) - (a.1 - o.1) * (b.0 - o.0)
                };
                let mut hull: Vec<(f64, f64)> = Vec::new();
                for pass in 0..2 {
                    let start = hull.len();
                    let it: Vec<(f64, f64)> = if pass == 0 {
                        q2.clone()
                    } else {
                        q2.iter().rev().cloned().collect()
                    };
                    for p in it {
                        while hull.len() >= start + 2
                            && turn(hull[hull.len() - 2], hull[hull.len() - 1], p) <= 0.0
                        {
                            hull.pop();
                        }
                        hull.push(p);
                    }
                    hull.pop();
                }
                let mut a2 = 0.0;
                for m in 0..hull.len() {
                    let (p, q) = (hull[m], hull[(m + 1) % hull.len()]);
                    a2 += p.0 * q.1 - p.1 * q.0;
                }
                out.push((n, h, 0.5 * a2.abs()));
            }
        }
    }
    out
}

fn vertices(s: &Shape) -> Vec<V> {
    let mut m = IndexedMapOfShape::new();
    top_exp::map_shapes(s, ShapeEnum::Vertex, &mut m);
    (1..=m.extent())
        .map(|i| {
            let p = bt::pnt(&occt_topo::Vertex::try_from(m.find_key(i).clone()).unwrap());
            [p.x(), p.y(), p.z()]
        })
        .collect()
}

fn zonotope_volume_area(g: &[V]) -> (f64, f64) {
    let (mut v, mut a) = (0.0, 0.0);
    for i in 0..g.len() {
        for j in (i + 1)..g.len() {
            a += 2.0 * norm(cross(g[i], g[j]));
            for k in (j + 1)..g.len() {
                v += det(g[i], g[j], g[k]).abs();
            }
        }
    }
    (v, a)
}

/// The rotation of brep-bench `offset/rounded-boxes-in-translation`: rows u, v, w.
fn bench_frame() -> (V, V, V) {
    (
        scale([1.0, 8.0, -4.0], 1.0 / 9.0),
        scale([8.0, 1.0, 4.0], 1.0 / 9.0),
        scale([4.0, -4.0, -7.0], 1.0 / 9.0),
    )
}

#[test]
fn rounded_boxes_in_translation() {
    let p = boxed([0.0; 3], AXES, (8.0, 6.0, 4.0));
    let q = boxed([0.0; 3], bench_frame(), (5.0, 3.0, 2.0));
    let a = grown(&p, 1.0);
    let b = grown(&q, 0.5);

    let t0 = Instant::now();
    let s = minkowski_sum(&a, &b).unwrap();
    let dt = t0.elapsed();
    assert_valid("A + B", &s);

    let a0 = 270.0
        + 64.0 * 2f64.sqrt() / 9.0
        + 12.0 * 17f64.sqrt()
        + 40.0 * 65f64.sqrt() / 3.0
        + 464.0 * 5f64.sqrt() / 9.0;
    let t = 1.5;
    let ev = 9278.0 / 9.0 + a0 * t + 28.0 * PI * t * t + 4.0 * PI * t * t * t / 3.0;
    let ea = a0 + 56.0 * PI * t + 4.0 * PI * t * t;
    assert_close("closed-form volume", ev, 2071.4149841585854, 1e-15);
    assert_close("closed-form area", ea, 844.4805108854412, 1e-15);
    assert_close("volume of A + B", volume(&s), ev, 1e-9);
    assert_close("area of A + B", area(&s), ea, 1e-9);
    // The zonohedron P + Q of six generators in general position has 30 faces, 60 edges and 32
    // vertices: they become the planes, cylinders and spheres of P + Q + B(3/2).
    let by_type = faces_by_type(&s);
    assert_eq!(by_type, (30, 60, 32, 0));
    eprintln!(
        "rounded boxes: {} planes, {} cylinders, {} spheres; {} edges, {} vertices; {:.1} ms",
        by_type.0,
        by_type.1,
        by_type.2,
        count(&s, ShapeEnum::Edge),
        count(&s, ShapeEnum::Vertex),
        dt.as_secs_f64() * 1e3
    );

    // The polyhedral cores alone: the zonohedron, against the zonotope formulas.
    let t0 = Instant::now();
    let z = minkowski_sum(&p, &q).unwrap();
    eprintln!("P + Q: {:.1} ms", t0.elapsed().as_secs_f64() * 1e3);
    assert_valid("P + Q", &z);
    assert_close("volume of P + Q", volume(&z), 9278.0 / 9.0, 1e-9);
    assert_close("area of P + Q", area(&z), a0, 1e-9);
    assert_eq!(faces_by_type(&z), (30, 0, 0, 0));
}

#[test]
fn cube_and_rotated_cube_make_a_zonotope() {
    let rotation = |q: [f64; 4]| {
        let l = q.iter().map(|c| c * c).sum::<f64>().sqrt();
        let [w, x, y, z] = q.map(|c| c / l);
        (
            [
                1.0 - 2.0 * (y * y + z * z),
                2.0 * (x * y + w * z),
                2.0 * (x * z - w * y),
            ],
            [
                2.0 * (x * y - w * z),
                1.0 - 2.0 * (x * x + z * z),
                2.0 * (y * z + w * x),
            ],
            [
                2.0 * (x * z + w * y),
                2.0 * (y * z - w * x),
                1.0 - 2.0 * (x * x + y * y),
            ],
        )
    };
    // A generic rotation (no three edge directions coplanar: 30 faces); the quaternion
    // (0.8, 0.2, -0.4, 0.4), which turns one edge into the xy-plane and puts the other two in a
    // plane with z (22 faces); and a turn about z by 30°, where the top normals coincide and the
    // side edges are parallel: an octagonal prism whose top is one face, not eight.
    let (c, s) = (30f64.to_radians().cos(), 30f64.to_radians().sin());
    let about_z = ([c, s, 0.0], [-s, c, 0.0], [0.0, 0.0, 1.0]);
    for (label, frame, faces) in [
        ("generic", rotation([0.9, 0.3, -0.2, 0.25]), 30),
        ("coplanar triples", rotation([0.8, 0.2, -0.4, 0.4]), 22),
        ("about z", about_z, 10),
    ] {
        let a = boxed([0.5, -1.0, 2.0], AXES, (2.0, 2.0, 2.0));
        let b = boxed([0.0; 3], frame, (3.0, 3.0, 3.0));
        let t0 = Instant::now();
        let sum = minkowski_sum(&a, &b).unwrap();
        eprintln!(
            "cube + cube {label}: {:.1} ms",
            t0.elapsed().as_secs_f64() * 1e3
        );
        assert_valid(label, &sum);
        let g = [
            [2.0, 0.0, 0.0],
            [0.0, 2.0, 0.0],
            [0.0, 0.0, 2.0],
            scale(frame.0, 3.0),
            scale(frame.1, 3.0),
            scale(frame.2, 3.0),
        ];
        let (v0, a0) = zonotope_volume_area(&g);
        assert_close(label, volume(&sum), v0, 1e-9);
        assert_close(label, area(&sum), a0, 1e-9);
        // A zonotope has two faces per plane spanned by a pair of generators.
        let mut planes: Vec<V> = Vec::new();
        for i in 0..6 {
            for j in (i + 1)..6 {
                let n = cross(g[i], g[j]);
                if norm(n) < 1e-9 {
                    continue; // parallel generators span no plane
                }
                let n = scale(n, 1.0 / norm(n));
                if !planes.iter().any(|&m| norm(cross(m, n)) < 1e-9) {
                    planes.push(n);
                }
            }
        }
        assert_eq!(2 * planes.len(), faces, "{label}: zonotope face count");
        assert_eq!(faces_by_type(&sum), (faces, 0, 0, 0), "{label}");
    }
    // The octagonal prism: 8 sides and two octagons, 24 edges, 16 vertices.
    let a = boxed([0.0; 3], AXES, (2.0, 2.0, 2.0));
    let b = boxed([0.0; 3], about_z, (3.0, 3.0, 3.0));
    let sum = minkowski_sum(&a, &b).unwrap();
    assert_eq!(
        (count(&sum, ShapeEnum::Edge), count(&sum, ShapeEnum::Vertex)),
        (24, 16)
    );
}

#[test]
fn box_and_ball_follow_steiner() {
    let (a, b, c, r) = (5.0, 3.0, 1.5, 1.25);
    let bx = boxed([1.0, 2.0, 3.0], AXES, (a, b, c));
    let ball: Shape = MakeOneAxis::sphere_center(Pnt::new(-2.0, 0.5, 4.0), r)
        .solid()
        .unwrap()
        .into();
    for (label, s) in [
        ("box + ball", minkowski_sum(&bx, &ball).unwrap()),
        ("ball + box", minkowski_sum(&ball, &bx).unwrap()),
    ] {
        assert_valid(label, &s);
        let ev = a * b * c
            + 2.0 * r * (a * b + b * c + a * c)
            + PI * r * r * (a + b + c)
            + 4.0 / 3.0 * PI * r * r * r;
        let ea = 2.0 * (a * b + b * c + a * c) + 2.0 * PI * r * (a + b + c) + 4.0 * PI * r * r;
        assert_close(label, volume(&s), ev, 1e-9);
        assert_close(label, area(&s), ea, 1e-9);
        assert_eq!(faces_by_type(&s), (6, 12, 8, 0), "{label}");
        // Translations add: the centre of the result is the sum of the centres.
        let props = brep_gprop::volume_properties(&s, false, false).unwrap();
        let g = props.centre_of_mass();
        assert!(
            (g.x() + 1.0).abs() < 1e-9 && (g.y() - 2.5).abs() < 1e-9 && (g.z() - 7.0).abs() < 1e-9,
            "{label}: centre {g:?}"
        );
    }
}

#[test]
fn ball_and_ball() {
    let a: Shape = MakeOneAxis::sphere_center(Pnt::new(1.0, 0.0, 0.0), 1.0)
        .solid()
        .unwrap()
        .into();
    let b: Shape = MakeOneAxis::sphere_center(Pnt::new(0.0, -2.0, 3.0), 2.5)
        .solid()
        .unwrap()
        .into();
    let s = minkowski_sum(&a, &b).unwrap();
    assert_valid("ball + ball", &s);
    let r: f64 = 3.5;
    assert_close("volume", volume(&s), 4.0 / 3.0 * PI * r.powi(3), 1e-9);
    assert_close("area", area(&s), 4.0 * PI * r * r, 1e-9);
    assert_eq!(faces_by_type(&s).2, 1);
}

#[test]
fn tetrahedra_match_the_hull_of_their_vertex_sums() {
    let generic = (
        [
            [0.0, 0.0, 0.0],
            [3.0, 0.2, 0.1],
            [0.4, 2.5, -0.3],
            [0.7, 0.6, 2.2],
        ],
        [
            [1.0, 1.0, 1.0],
            [-0.9, 1.3, 0.4],
            [0.5, -1.1, 0.8],
            [0.2, 0.3, -1.7],
        ],
    );
    // A regular tetrahedron and its point reflection: every edge of one is parallel to an edge
    // of the other, and the sum is a cuboctahedron of edge 2√2 (volume 160/3, 8 triangles and
    // 6 squares).
    let t = [
        [1.0, 1.0, 1.0],
        [1.0, -1.0, -1.0],
        [-1.0, 1.0, -1.0],
        [-1.0, -1.0, 1.0],
    ];
    let reflected = (t, t.map(|p| scale(p, -1.0)));
    for (label, (pa, pb)) in [("generic", generic), ("reflected", reflected)] {
        let (a, b) = (tetrahedron(pa), tetrahedron(pb));
        let t0 = Instant::now();
        let s = minkowski_sum(&a, &b).unwrap();
        eprintln!(
            "tetra + tetra {label}: {:.1} ms",
            t0.elapsed().as_secs_f64() * 1e3
        );
        assert_valid(label, &s);
        let sums: Vec<V> = pa
            .iter()
            .flat_map(|&p| pb.iter().map(move |&q| add(p, q)))
            .collect();
        let facets = hull_facets(&sums);
        let hv: f64 = facets.iter().map(|f| f.1 * f.2).sum::<f64>() / 3.0;
        let ha: f64 = facets.iter().map(|f| f.2).sum();
        assert_close(label, volume(&s), hv, 1e-9);
        assert_close(label, area(&s), ha, 1e-9);
        assert_eq!(faces_by_type(&s), (facets.len(), 0, 0, 0), "{label}");
        // Every vertex of the sum is a vertex sum on the hull.
        for v in vertices(&s) {
            assert!(
                sums.iter().any(|&q| norm(sub(q, v)) < 1e-9),
                "{label}: vertex {v:?} is not a vertex sum"
            );
        }
        if label == "reflected" {
            assert_close("cuboctahedron", hv, 160.0 / 3.0, 1e-12);
            assert_eq!(facets.len(), 14);
        }
    }
}

/// `∫ mean curvature` of a tetrahedron as Steiner's `t²` coefficient: half the sum over edges of
/// length times exterior dihedral angle.
fn tetra_mean_width_term(p: [V; 4]) -> f64 {
    let outward = |m: usize| {
        let t: Vec<V> = (0..4).filter(|&i| i != m).map(|i| p[i]).collect();
        let n = cross(sub(t[1], t[0]), sub(t[2], t[0]));
        let n = scale(n, 1.0 / norm(n));
        if dot(n, sub(p[m], t[0])) > 0.0 {
            scale(n, -1.0)
        } else {
            n
        }
    };
    let mut m = 0.0;
    for i in 0..4 {
        for j in (i + 1)..4 {
            let others: Vec<usize> = (0..4).filter(|&k| k != i && k != j).collect();
            let (na, nb) = (outward(others[0]), outward(others[1]));
            let psi = norm(cross(na, nb)).atan2(dot(na, nb));
            m += 0.5 * norm(sub(p[j], p[i])) * psi;
        }
    }
    m
}

#[test]
fn rounded_box_and_tetrahedron_follow_steiner() {
    // (P + B1) + T = (P + T) + B1, then + B(1/2) on the result itself: Steiner's formula of the
    // polytope P + T, whose volume and area come from the hull of the vertex sums and whose
    // mean-width term is the sum of those of P and T.
    let (a, b, c) = (4.0, 3.0, 2.0);
    let tp = [
        [0.0, 0.0, 0.0],
        [3.0, 0.2, 0.1],
        [0.4, 2.5, -0.3],
        [0.7, 0.6, 2.2],
    ];
    let p = boxed([0.0; 3], AXES, (a, b, c));
    let t = tetrahedron(tp);
    let rounded = grown(&p, 1.0);
    let mut corners = Vec::new();
    for sx in [-0.5, 0.5] {
        for sy in [-0.5, 0.5] {
            for sz in [-0.5, 0.5] {
                corners.push([sx * a, sy * b, sz * c]);
            }
        }
    }
    let sums: Vec<V> = corners
        .iter()
        .flat_map(|&q| tp.iter().map(move |&r| add(q, r)))
        .collect();
    let facets = hull_facets(&sums);
    let v0: f64 = facets.iter().map(|f| f.1 * f.2).sum::<f64>() / 3.0;
    let s0: f64 = facets.iter().map(|f| f.2).sum();
    let m = PI * (a + b + c) + tetra_mean_width_term(tp);
    let extreme = sums
        .iter()
        .filter(|&&q| {
            facets
                .iter()
                .filter(|f| (dot(f.0, q) - f.1).abs() < 1e-9)
                .count()
                >= 3
        })
        .count();
    let steiner = |r: f64| {
        (
            v0 + s0 * r + m * r * r + 4.0 / 3.0 * PI * r * r * r,
            s0 + 2.0 * m * r + 4.0 * PI * r * r,
        )
    };

    let ball: Shape = MakeOneAxis::sphere_center(Pnt::new(0.3, -0.2, 0.1), 0.5)
        .solid()
        .unwrap()
        .into();
    let t0 = Instant::now();
    let once = minkowski_sum(&rounded, &t).unwrap();
    let swapped = minkowski_sum(&t, &rounded).unwrap();
    let twice = minkowski_sum(&once, &ball).unwrap();
    eprintln!(
        "rounded box + tetra, both orders, then + ball: {:.1} ms",
        t0.elapsed().as_secs_f64() * 1e3
    );
    for (label, s, r) in [
        ("(P + B1) + T", &once, 1.0),
        ("T + (P + B1)", &swapped, 1.0),
        ("((P + B1) + T) + B(1/2)", &twice, 1.5),
    ] {
        assert_valid(label, s);
        let (ev, ea) = steiner(r);
        assert_close(label, volume(s), ev, 1e-9);
        assert_close(label, area(s), ea, 1e-9);
        // The rounded polytope: a plane per facet, a cylinder per edge, a sphere per vertex.
        let n_edges = facets.len() + extreme - 2;
        assert_eq!(
            faces_by_type(s),
            (facets.len(), n_edges, extreme, 0),
            "{label}"
        );
    }
}

/// A capsule: the segment from `(0, 0, -h/2)` to `(0, 0, h/2)` grown by `r`, revolved from its
/// half profile (one closed cylinder and two hemispheres).
fn capsule(h: f64, r: f64) -> Shape {
    use occt_geom::{Circle, Curve};
    let arc = |zc: f64, t0: f64, t1: f64| {
        let ax = Ax2::new(
            Pnt::new(0.0, 0.0, zc),
            Dir::new(0.0, -1.0, 0.0).unwrap(),
            Dir::DX,
        )
        .unwrap();
        let c = Arc::new(Curve::Circle(Circle::new(ax, r).unwrap()));
        MakeEdge::curve_params(&c, t0, t1)
            .unwrap()
            .edge()
            .unwrap()
            .clone()
    };
    let line = |a: Pnt, b: Pnt| {
        MakeEdge::from_points(&a, &b)
            .unwrap()
            .edge()
            .unwrap()
            .clone()
    };
    let mut mw = MakeWire::new();
    for e in [
        arc(-h / 2.0, -PI / 2.0, 0.0),
        line(Pnt::new(r, 0.0, -h / 2.0), Pnt::new(r, 0.0, h / 2.0)),
        arc(h / 2.0, 0.0, PI / 2.0),
        line(
            Pnt::new(0.0, 0.0, h / 2.0 + r),
            Pnt::new(0.0, 0.0, -h / 2.0 - r),
        ),
    ] {
        mw.add_edge(&e).unwrap();
    }
    let pl = Arc::new(Surface::Plane(Plane::from_pnt_dir(
        Pnt::new(0.0, 0.0, 0.0),
        Dir::new(0.0, -1.0, 0.0).unwrap(),
    )));
    let f = MakeFace::surface_wire(&pl, mw.wire().unwrap(), true)
        .unwrap()
        .face_result()
        .unwrap()
        .clone();
    let s = occt_prim::revol::MakeRevol::full(
        f.as_shape(),
        &occt_gp::Ax1::new(Pnt::new(0.0, 0.0, 0.0), Dir::DZ),
        true,
    )
    .unwrap()
    .shape
    .clone();
    if volume(&s) < 0.0 {
        s.reversed()
    } else {
        s
    }
}

#[test]
fn capsules_follow_steiner() {
    // A capsule's cylinder turns all the way round: its Gauss image is a whole great circle,
    // which the other solid's arcs cut. (seg + B_r) + K = (seg + K_core) + B_(r + r_K), a
    // zonotope grown by a ball: its mean-width term is π(a + b + c + length).
    let (h, r) = (3.0, 0.75);
    let cap = capsule(h, r);
    let (ev, ea) = (
        PI * r * r * h + 4.0 / 3.0 * PI * r * r * r,
        2.0 * PI * r * h + 4.0 * PI * r * r,
    );
    assert_close("capsule volume", volume(&cap), ev, 1e-9);
    assert_close("capsule area", area(&cap), ea, 1e-9);
    let frame = bench_frame();
    let (a, b, c) = (2.0, 1.5, 1.0);
    let plain = boxed([0.2, 0.1, -0.3], frame, (a, b, c));
    let rounded = grown(&plain, 0.5);
    for (label, other, t) in [
        ("capsule + box", &plain, r),
        ("capsule + rounded box", &rounded, r + 0.5),
    ] {
        let t0 = Instant::now();
        let s = minkowski_sum(&cap, other).unwrap();
        eprintln!("{label}: {:.1} ms", t0.elapsed().as_secs_f64() * 1e3);
        assert_valid(label, &s);
        let g = [
            scale(frame.0, a),
            scale(frame.1, b),
            scale(frame.2, c),
            [0.0, 0.0, h],
        ];
        let (v0, s0) = zonotope_volume_area(&g);
        let m = PI * (a + b + c + h);
        assert_close(
            label,
            volume(&s),
            v0 + s0 * t + m * t * t + 4.0 / 3.0 * PI * t * t * t,
            1e-9,
        );
        assert_close(label, area(&s), s0 + 2.0 * m * t + 4.0 * PI * t * t, 1e-9);
        // The zonotope of four generators in general position: 12 faces, 24 edges, 14 vertices.
        assert_eq!(faces_by_type(&s), (12, 24, 14, 0), "{label}");
    }
    // Two capsules at an angle: a parallelogram grown by a ball, whose corner spheres are lunes
    // from the parallelogram's normal to its opposite. Steiner for a flat core of area F and
    // perimeter L: V = 2Ft + πLt²/2 + 4πt³/3, A = 2F + πLt + 4πt².
    let (h2, r2, tilt) = (2.0, 0.4, 0.7f64);
    let mut tr = occt_gp::Trsf::default();
    tr.set_rotation(
        &occt_gp::Ax1::new(Pnt::new(0.0, 0.0, 0.0), Dir::new(1.0, 1.0, 0.0).unwrap()),
        tilt,
    );
    let tilted = capsule(h2, r2).moved(&occt_topo::Location::new(&tr));
    let s = minkowski_sum(&cap, &tilted).unwrap();
    assert_valid("capsule + tilted capsule", &s);
    let axis2 = [
        (0.5f64).sqrt() * tilt.sin(),
        -(0.5f64).sqrt() * tilt.sin(),
        tilt.cos(),
    ];
    let (ff, ll, t) = (
        h * h2 * norm(cross([0.0, 0.0, 1.0], axis2)),
        2.0 * (h + h2),
        r + r2,
    );
    assert_close(
        "capsule + tilted capsule volume",
        volume(&s),
        2.0 * ff * t + PI * ll * t * t / 2.0 + 4.0 / 3.0 * PI * t * t * t,
        1e-9,
    );
    assert_close(
        "capsule + tilted capsule area",
        area(&s),
        2.0 * ff + PI * ll * t + 4.0 * PI * t * t,
        1e-9,
    );
    assert_eq!(faces_by_type(&s), (2, 4, 4, 0));

    // Nothing crosses the great circle of a capsule added to a ball.
    let ball: Shape = MakeOneAxis::sphere_center(Pnt::new(0.0, 0.0, 0.0), 1.0)
        .solid()
        .unwrap()
        .into();
    let err = minkowski_sum(&cap, &ball).unwrap_err();
    assert!(matches!(err, MinkowskiError::NotImplemented(_)), "{err}");
}

#[test]
fn an_l_block_is_refused() {
    let w = MakePolygon::from_points(
        &[
            Pnt::new(0.0, 0.0, 0.0),
            Pnt::new(4.0, 0.0, 0.0),
            Pnt::new(4.0, 1.0, 0.0),
            Pnt::new(1.0, 1.0, 0.0),
            Pnt::new(1.0, 3.0, 0.0),
            Pnt::new(0.0, 3.0, 0.0),
        ],
        true,
    )
    .unwrap()
    .wire()
    .unwrap()
    .clone();
    let pl = Arc::new(Surface::Plane(Plane::from_pnt_dir(
        Pnt::new(0.0, 0.0, 0.0),
        Dir::DZ,
    )));
    let f = MakeFace::surface_wire(&pl, &w, true)
        .unwrap()
        .face_result()
        .unwrap()
        .clone();
    let l = MakePrism::new(f.as_shape(), &Vec3::new(0.0, 0.0, 2.0), false, true)
        .unwrap()
        .shape
        .clone();
    let cube = boxed([0.0; 3], AXES, (1.0, 1.0, 1.0));
    for err in [
        minkowski_sum(&l, &cube).unwrap_err(),
        minkowski_sum(&cube, &l).unwrap_err(),
    ] {
        match &err {
            MinkowskiError::NonConvex(m) => assert!(m.contains("concave"), "{err}"),
            other => panic!("expected a convexity refusal, got {other}"),
        }
        eprintln!("L-block: {err}");
    }
}

#[test]
fn a_cone_is_refused() {
    let cone: Shape = MakeOneAxis::cone(2.0, 0.5, 3.0)
        .unwrap()
        .solid()
        .unwrap()
        .into();
    let cube = boxed([0.0; 3], AXES, (1.0, 1.0, 1.0));
    let err = minkowski_sum(&cube, &cone).unwrap_err();
    match &err {
        MinkowskiError::UnsupportedFace(m) => assert!(m.contains("a cone"), "{err}"),
        other => panic!("expected an unsupported-face refusal, got {other}"),
    }
    eprintln!("cone: {err}");
}

#[test]
fn a_plain_cylinder_is_refused_for_its_circular_edges() {
    let cyl: Shape = MakeOneAxis::cylinder(1.0, 2.0).solid().unwrap().into();
    let cube = boxed([0.0; 3], AXES, (1.0, 1.0, 1.0));
    let err = minkowski_sum(&cyl, &cube).unwrap_err();
    match &err {
        MinkowskiError::UnsupportedEdge(m) => assert!(m.contains("circle"), "{err}"),
        other => panic!("expected an unsupported-edge refusal, got {other}"),
    }
    eprintln!("cylinder: {err}");
}

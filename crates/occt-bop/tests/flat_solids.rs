//! Solids with flat faces against a copy of themselves turned or moved by a hair. Along the lines
//! where such faces cross, everything is closer than the tolerance for a long way, and one in twelve
//! of these pairs came out with a face missing, or as nothing at all.

use occt_bop::{BooleanOperation, Operation};
use occt_brepbuilder::{MakeEdge, MakeFace, MakeWire};
use occt_brepbuilder2::modifier::Transform;
use occt_check::Analyzer;
use occt_geom::{Plane, Surface};
use occt_gp::{Ax1, Ax3, Dir, Pnt, Trsf, Vec3};
use occt_gprop::volume_properties_eps;
use occt_prim::prism::MakePrism;
use occt_topo::{Explorer, Shape, ShapeEnum, Wire};
use std::sync::Arc;

type Outline = [(f64, f64)];

fn wire(outline: &Outline) -> Wire {
    let at = |i: usize| {
        let (x, y) = outline[i % outline.len()];
        Pnt::new(x, y, 0.0)
    };
    let edges: Vec<_> = (0..outline.len())
        .map(|i| MakeEdge::from_points(&at(i), &at(i + 1)).unwrap().edge().unwrap().clone())
        .collect();
    MakeWire::from_edges(&edges).unwrap().wire().unwrap().clone()
}

/// The solid over an outline with holes through it.
fn prism(outline: &Outline, holes: &[&Outline], height: f64) -> Shape {
    let plane = Ax3::new(Pnt::new(0.0, 0.0, 0.0), Dir::DZ, Dir::DX).unwrap();
    let holes: Vec<Wire> = holes.iter().map(|h| wire(h)).collect();
    let plane = Arc::new(Surface::Plane(Plane::new(plane)));
    let face = MakeFace::planar_profile(&plane, &wire(outline), &holes).unwrap();
    let along = Vec3::new(0.0, 0.0, height);
    MakePrism::new(face.as_shape(), &along, false, true).unwrap().shape
}

fn volume(s: &Shape) -> f64 {
    volume_properties_eps(s, 1e-9, false, false).unwrap().0.mass()
}

fn moved(s: &Shape, t: &Trsf) -> Shape {
    Transform::new(s, t, true).unwrap().shape().unwrap().clone()
}

fn all(s: &Shape, t: ShapeEnum) -> Vec<Shape> {
    let mut out = Vec::new();
    let mut e = Explorer::find(s, t);
    while e.more() {
        out.push(e.current().clone());
        e.next();
    }
    out
}

/// The four results of two solids that differ by `far` at most, checked against each other. The
/// surface of each is no larger than `area`.
fn check(a: &Shape, b: &Shape, far: f64, area: f64, what: &str) {
    let whole = volume(a);
    let slack = 1e-6 * area;
    let [common, fused, cut, back] =
        [Operation::Common, Operation::Fuse, Operation::Cut, Operation::Cut21].map(|operation| {
            let mut op = BooleanOperation::with_shapes(a.clone(), b.clone(), operation);
            op.build();
            assert!(op.is_done(), "{what}: {operation:?} failed");
            let s = op.shape().clone();
            assert!(Analyzer::new(&s, true).unwrap().is_valid_shape().unwrap(), "{what}: {operation:?} is not valid");
            for of in [a, b] {
                for t in [ShapeEnum::Face, ShapeEnum::Edge, ShapeEnum::Vertex, ShapeEnum::Solid] {
                    let there = all(&s, t);
                    for x in all(of, t) {
                        let became = op.modified(&x);
                        let known = became.iter().all(|y| there.iter().any(|z| z.is_same(y)));
                        assert!(known, "{what}: {operation:?}: a {t:?} became one that is not there");
                        let kept = !became.is_empty() || there.iter().any(|z| z.is_same(&x));
                        assert_ne!(kept, op.is_deleted(&x), "{what}: {operation:?} has lost sight of a {t:?}");
                    }
                }
            }
            volume(&s)
        });
    let near = |x: f64, y: f64, of: &str| assert!((x - y).abs() < slack, "{what}: {of}: {x} against {y}");
    near(fused + common, 2.0 * whole, "union and intersection");
    near(cut + common, whole, "what is cut off and the intersection");
    near(back + common, whole, "what is cut off the copy and the intersection");
    assert!(whole - common <= far * area + slack, "{what}: the intersection is {common} of {whole}");
}

const PLATE: &Outline = &[(0.0, 0.0), (9.0, 0.0), (9.0, 6.0), (0.0, 6.0)];
const ANGLE: &Outline = &[(0.0, 0.0), (8.0, 0.0), (8.0, 2.5), (3.0, 2.5), (3.0, 7.0), (0.0, 7.0)];
const WEDGE: &Outline = &[(0.0, 0.0), (7.0, 1.0), (4.0, 6.0)];
const WINDOW: &Outline = &[(1.0, 1.0), (1.5, 3.5), (4.0, 3.0), (3.5, 1.2)];
const SLOT: &Outline = &[(5.5, 1.0), (5.5, 5.0), (7.0, 5.0), (7.0, 1.0)];

fn shapes() -> [(&'static str, Shape); 4] {
    [
        ("plate", prism(PLATE, &[], 4.0)),
        ("angle", prism(ANGLE, &[], 5.0)),
        ("wedge", prism(WEDGE, &[], 3.0)),
        ("plate with holes", prism(PLATE, &[WINDOW, SLOT], 2.0)),
    ]
}

#[test]
fn a_copy_turned_by_a_hair() {
    let mut seed = 7u64;
    let mut random = || {
        seed = seed.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1_442_695_040_888_963_407);
        (seed >> 32) as f64 / f64::from(1u32 << 31) - 1.0
    };
    for (name, a) in shapes() {
        for exponent in 4..=10 {
            for _ in 0..4 {
                let angle = 10f64.powi(-exponent);
                let axis = Dir::new(random(), random(), random()).unwrap();
                let about = Pnt::new(4.0 + random(), 3.0 + random(), 1.5 + random());
                let mut turn = Trsf::default();
                turn.set_rotation(&Ax1::new(about, axis), angle);
                let what = format!("{name} turned by {angle:e} about {axis:?}");
                check(&a, &moved(&a, &turn), 12.0 * angle, 400.0, &what);
            }
        }
    }
}

#[test]
fn a_copy_moved_by_a_hair() {
    for (name, a) in shapes() {
        for by in [1e-8, 1e-7, 3e-7, 1e-6, 1e-5] {
            for (x, y, z) in [(1.0, 0.0, 0.0), (0.0, -1.0, 1.0), (1.0, 0.7, -0.4)] {
                let mut shift = Trsf::default();
                shift.set_translation(&Vec3::new(x * by, y * by, z * by));
                let what = format!("{name} moved by {by:e} along {x} {y} {z}");
                check(&a, &moved(&a, &shift), 2.0 * by, 400.0, &what);
            }
        }
    }
}

/// Two plates standing on each other with a gap, or an overlap, that the tolerance does not cover.
#[test]
fn a_step_of_a_hair_between_two_plates() {
    let a = prism(PLATE, &[SLOT], 2.0);
    for by in [-1e-6, 1e-6] {
        let mut shift = Trsf::default();
        shift.set_translation(&Vec3::new(1.0, 1.0, 2.0 + by));
        let b = moved(&a, &shift);
        let mut fuse = BooleanOperation::with_shapes(a.clone(), b, Operation::Fuse);
        fuse.build();
        let solids = all(fuse.shape(), ShapeEnum::Solid).len();
        assert_eq!(solids, if by < 0.0 { 1 } else { 2 });
        assert!(Analyzer::new(fuse.shape(), true).unwrap().is_valid_shape().unwrap());
        assert!((volume(fuse.shape()) - 2.0 * volume(&a)).abs() < 1e-4);
    }
}

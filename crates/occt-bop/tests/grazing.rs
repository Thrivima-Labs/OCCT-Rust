//! Flat-faced solids that graze each other: one turned from the other by 1e-4 to 1e-7 rad.
//!
//! The volumes come from a closed form. Turned by a small angle about `k` through `c`, a point `x` of the boundary moves
//! by `angle * k x (x - c)`. What the block holds and its turned copy does not is where the boundary moved in: the
//! integral over the faces of how far it did, exact but for terms of the angle squared.

use std::sync::Arc;

use occt_bop::interference::section_area;
use occt_bop::{Common, Cut, Fuse};
use occt_brepbuilder::{transform, MakeFace, MakePolygon};
use occt_check::Analyzer;
use occt_geom::{Plane, Surface};
use occt_gp::{Ax1, Dir, Pnt, Trsf, Vec3};
use occt_gprop::brep_gprop;
use occt_prim::prism::MakePrism;
use occt_topo::brep::tool as bt;
use occt_topo::top_exp::Explorer;
use occt_topo::{Shape, ShapeEnum, Vertex};

type V = [f64; 3];
/// A face: its outward normal, and convex polygons that add up to it, each with a sign.
type Side = (V, Vec<(f64, Vec<V>)>);

const AXES: [V; 5] = [[0.4, -0.6, 0.7], [-0.8, 0.59, 0.18], [0.02, 0.9, -0.4], [-0.3, -0.5, 0.9], [0.62, 0.1, 0.77]];

fn sub(a: V, b: V) -> V {
    [0, 1, 2].map(|i| a[i] - b[i])
}
fn dot(a: V, b: V) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn cross(a: V, b: V) -> V {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}
fn unit(v: V) -> V {
    let n = dot(v, v).sqrt();
    v.map(|x| x / n)
}

/// An upright block: its outline and its holes, both counter-clockwise, from z = 0 to `h`.
#[derive(Clone)]
struct Block {
    outline: Vec<[f64; 2]>,
    holes: Vec<Vec<[f64; 2]>>,
    h: f64,
}

impl Block {
    fn plain(outline: &[[f64; 2]], h: f64) -> Block {
        Block { outline: outline.to_vec(), holes: vec![], h }
    }

    fn solid(&self) -> Shape {
        let wire = |p: &[[f64; 2]]| {
            let mut w = MakePolygon::new();
            p.iter().for_each(|q| w.add_point(&Pnt::new(q[0], q[1], 0.)).unwrap());
            w.close().unwrap();
            w.wire().unwrap().clone()
        };
        let floor = Arc::new(Surface::Plane(Plane::from_pnt_dir(Pnt::new(0., 0., 0.), Dir::new(0., 0., 1.).unwrap())));
        let holes: Vec<_> = self.holes.iter().map(|h| wire(&h.iter().rev().copied().collect::<Vec<_>>())).collect();
        let face = MakeFace::planar_profile(&floor, &wire(&self.outline), &holes).unwrap();
        MakePrism::new(face.as_shape(), &Vec3::new(0., 0., self.h), false, true).unwrap().shape
    }

    /// The ends are fans, whose triangles may overlap.
    fn faces(&self) -> Vec<Side> {
        let mut out = Vec::new();
        for (ring, sign) in [(&self.outline, 1.)].into_iter().chain(self.holes.iter().map(|h| (h, -1.))) {
            for i in 0..ring.len() {
                let (p, q) = (ring[i], ring[(i + 1) % ring.len()]);
                let n = unit([sign * (q[1] - p[1]), -sign * (q[0] - p[0]), 0.]);
                out.push((n, vec![(1., vec![[p[0], p[1], 0.], [q[0], q[1], 0.], [q[0], q[1], self.h], [p[0], p[1], self.h]])]));
            }
        }
        for (z, n) in [(0., [0., 0., -1.]), (self.h, [0., 0., 1.])] {
            let mut fan = Vec::new();
            for (ring, sign) in [(&self.outline, 1.)].into_iter().chain(self.holes.iter().map(|h| (h, -1.))) {
                for i in 1..ring.len() - 1 {
                    let t = [ring[0], ring[i], ring[i + 1]];
                    let area = (t[1][0] - t[0][0]) * (t[2][1] - t[0][1]) - (t[1][1] - t[0][1]) * (t[2][0] - t[0][0]);
                    fan.push((sign * area.signum(), t.iter().map(|p| [p[0], p[1], z]).collect()));
                }
            }
            out.push((n, fan));
        }
        out
    }

    fn area(&self) -> f64 {
        self.faces().iter().flat_map(|f| &f.1).map(|(s, p)| s * area(p)).sum()
    }

    fn volume(&self) -> f64 {
        self.h * self.faces().last().unwrap().1.iter().map(|(s, p)| s * area(p)).sum::<f64>()
    }

    /// What the block holds and its copy, moved by `m` there, does not.
    fn lost(&self, m: impl Fn(V) -> V) -> f64 {
        let mut all = 0.;
        for (n, parts) in self.faces() {
            for (sign, p) in parts {
                // How far each corner moved in, and the part where that is more than none.
                let d = |x: V| -dot(m(x), n);
                let mut kept = Vec::new();
                for i in 0..p.len() {
                    let (a, b) = (p[i], p[(i + 1) % p.len()]);
                    let (da, db) = (d(a), d(b));
                    if da >= 0. {
                        kept.push(a);
                    }
                    if (da >= 0.) != (db >= 0.) {
                        let t = da / (da - db);
                        kept.push([0, 1, 2].map(|k| a[k] + t * (b[k] - a[k])));
                    }
                }
                for i in 1..kept.len().max(2) - 1 {
                    let t = [kept[0], kept[i], kept[i + 1]];
                    all += sign * area(&t) * t.iter().map(|x| d(*x)).sum::<f64>() / 3.;
                }
            }
        }
        all
    }
}

fn area(p: &[V]) -> f64 {
    let s = (1..p.len() - 1).fold([0.; 3], |s, i| {
        let c = cross(sub(p[i], p[0]), sub(p[i + 1], p[0]));
        [0, 1, 2].map(|k| s[k] + c[k])
    });
    dot(s, s).sqrt() / 2.
}

fn turn(k: V, c: V, angle: f64) -> Trsf {
    let mut t = Trsf::default();
    t.set_rotation(&Ax1::new(Pnt::new(c[0], c[1], c[2]), Dir::new(k[0], k[1], k[2]).unwrap()), angle);
    t
}

fn moved(s: &Shape, t: &Trsf) -> Shape {
    transform::transform(s, t, false).unwrap()
}

fn volume(s: &Shape) -> f64 {
    brep_gprop::volume_properties_full(s, 1e-9, false).unwrap().0.mass()
}

fn valid(s: &Shape) -> bool {
    Analyzer::new(s, false).unwrap().is_valid_shape().unwrap()
}

fn widest_vertex(s: &Shape) -> f64 {
    let mut v = Explorer::find(s, ShapeEnum::Vertex);
    let mut most: f64 = 0.;
    while v.more() {
        most = most.max(bt::tolerance_vertex(&Vertex::from_shape_unchecked(v.current().clone())));
        v.next();
    }
    most
}

/// A block and its copy turned about `k` through `c`: the three volumes, and shapes others can work with.
fn check(what: &str, block: &Block, k: V, c: V, angle: f64, place: Option<&Trsf>) {
    let k = unit(k);
    let (mut a, mut b) = (block.solid(), moved(&block.solid(), &turn(k, c, angle)));
    if let Some(t) = place {
        (a, b) = (moved(&a, t), moved(&b, t));
    }
    let lost = block.lost(|x| cross(k, sub(x, c)).map(|d| d * angle));
    let whole = block.volume();
    let within = 1e-7 * block.area() + 40. * angle * lost;
    let (common, fuse, cut) = (Common::new(a.clone(), b.clone()), Fuse::new(a.clone(), b.clone()), Cut::new(a.clone(), b.clone()));
    for (name, s, want) in
        [("common", common.shape(), whole - lost), ("fuse", fuse.shape(), whole + lost), ("cut", cut.shape(), lost)]
    {
        let got = volume(s);
        assert!((got - want).abs() < within, "{what}, {angle:e}: {name} {got} for {want}, {within:e} allowed");
        assert!(valid(s), "{what}, {angle:e}: {name} is not valid");
    }
    for (name, s) in [("common", common.shape()), ("fuse", fuse.shape())] {
        assert!(widest_vertex(s) < 1e-6, "{what}, {angle:e}: a vertex of {name} is {:e} wide", widest_vertex(s));
    }
    // A plane through the middle, askew, meets what is left where it meets the block.
    let mut mid = Pnt::new(c[0] + 1e-3, c[1] + 2e-3, block.h * 0.47);
    let mut across = Dir::new(0.21, 0.37, 0.9).unwrap();
    if let Some(t) = place {
        (mid, across) = (mid.transformed(t), across.transformed(t));
    }
    let (want, got) = (section_area(&a, mid, across).unwrap(), section_area(common.shape(), mid, across).unwrap());
    assert!((want - got).abs() < 100. * angle * block.area(), "{what}, {angle:e}: a section of {got} for {want}");
}

const ANGLES: [f64; 4] = [1e-4, 1e-5, 1e-6, 1e-7];

#[test]
fn boxes_turned_about_their_middle() {
    for s in [[9.8, 8.3, 5.4], [7.0, 8.6, 1.2], [1.83, 2.48, 4.97]] {
        let block = Block::plain(&[[0., 0.], [s[0], 0.], [s[0], s[1]], [0., s[1]]], s[2]);
        for k in AXES {
            for angle in ANGLES {
                check(&format!("{s:?} about {k:?}"), &block, k, s.map(|x| x / 2.), angle, None);
            }
        }
    }
}

#[test]
fn boxes_far_from_the_origin_and_askew() {
    let mut place = turn([0.3, -0.7, 0.55], [1., 2., 3.], 1.1);
    place.set_translation_part(&Vec3::new(41., -63., 28.));
    let block = Block::plain(&[[0., 0.], [7., 0.], [7., 8.6], [0., 8.6]], 1.2);
    for k in AXES {
        for angle in ANGLES {
            check(&format!("askew about {k:?}"), &block, k, [3.5, 4.3, 0.6], angle, Some(&place));
        }
    }
}

/// The ends stay in one plane each; only the walls graze.
#[test]
fn turned_about_an_upright_axis() {
    let block = Block::plain(&[[0., 0.], [6., 0.], [6., 4.], [0., 4.]], 3.);
    for c in [[3., 2., 0.], [0., 0., 0.], [1., 4., 0.]] {
        for angle in ANGLES {
            check(&format!("upright through {c:?}"), &block, [0., 0., 1.], c, angle, None);
        }
    }
}

/// Inside corners, and a hole right through.
#[test]
fn blocks_that_are_not_convex() {
    let ell = Block::plain(&[[0., 0.], [8., 0.], [8., 3.], [3., 3.], [3., 7.], [0., 7.]], 2.5);
    let mut frame = Block::plain(&[[0., 0.], [9., 0.], [9., 7.], [0., 7.]], 2.);
    frame.holes = vec![vec![[2., 2.], [6., 2.], [6., 5.], [2., 5.]]];
    for (what, block) in [("ell", ell), ("frame", frame)] {
        for k in AXES {
            for angle in ANGLES {
                check(&format!("{what} about {k:?}"), &block, k, [1.7, 1.9, 1.1], angle, None);
            }
        }
    }
}

/// The history leads from each face to what is left of it, and every new face has one it comes from.
#[test]
fn faces_keep_their_history() {
    let block = Block::plain(&[[0., 0.], [9.8, 0.], [9.8, 8.3], [0., 8.3]], 5.4);
    let (a, b) = (block.solid(), moved(&block.solid(), &turn(unit(AXES[0]), [4.9, 4.15, 2.7], 1e-6)));
    let faces = |s: &Shape| {
        let mut f = Explorer::find(s, ShapeEnum::Face);
        let mut out = Vec::new();
        while f.more() {
            out.push(f.current().clone());
            f.next();
        }
        out
    };
    let fuse = Fuse::new(a.clone(), b.clone());
    let from: Vec<Shape> = [&a, &b].iter().flat_map(|s| faces(s)).flat_map(|f| fuse.modified(&f).to_vec()).collect();
    let made = faces(fuse.shape());
    assert!(made.len() >= 12);
    assert!(made.iter().all(|f| from.iter().any(|g| g.is_same(f))));
    assert!(faces(&a).iter().all(|f| !fuse.is_deleted(f) && !fuse.generated(f).is_empty()));
}

/// Blocks of every sort, turned by anything from 1e-8 to 1e-3 rad about axes askew, through a corner, the middle or
/// far off.
#[test]
fn any_block_any_axis() {
    let mut seed = 0x9E37_79B9_7F4A_7C15_u64;
    let mut of = |lo: f64, hi: f64| {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        lo + (hi - lo) * (seed >> 11) as f64 / (1u64 << 53) as f64
    };
    for i in 0..120 {
        let (w, d, h) = (of(1., 20.), of(1., 20.), of(1., 12.));
        let mut block = match i % 4 {
            1 => Block::plain(&[[0., 0.], [w, 0.], [w, d * 0.4], [w * 0.3, d * 0.4], [w * 0.3, d], [0., d]], h),
            2 => {
                let turn = std::f64::consts::TAU / 5.;
                Block::plain(&[0., 1., 2., 3., 4.].map(|k| [w * (k * turn).cos(), w * (k * turn).sin()]), h)
            }
            _ => Block::plain(&[[0., 0.], [w, 0.], [w, d], [0., d]], h),
        };
        if i % 4 == 3 {
            block.holes = vec![[[0.2, 0.3], [0.7, 0.3], [0.7, 0.8], [0.2, 0.8]].map(|p| [w * p[0], d * p[1]]).to_vec()];
        }
        let c = match i % 3 {
            0 => [0.; 3],
            1 => [w / 2., d / 2., h / 2.],
            _ => [of(-w, 2. * w), of(-d, 2. * d), of(-h, 2. * h)],
        };
        let axis = [of(-1., 1.), of(-1., 1.), of(0.1, 1.)];
        check(&format!("block {i}"), &block, axis, c, 10f64.powf(of(-8., -3.)), None);
    }
}

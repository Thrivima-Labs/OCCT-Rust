//! A wall that is a smooth closed spline meets a slope, as a boss that stands on it or a hole through it,
//! and is rounded where they meet. Wherever the round is, a ball that rests on it there on the inside
//! must touch the slope and the wall; both distances are worked out here from the outline itself.

use std::sync::Arc;

use occt_bop::{Cut, Fuse};
use occt_brepbuilder::{MakeEdge, MakeFace, MakePolygon, MakeWire};
use occt_check::Analyzer;
use occt_fillet::{FilletShape, MakeFillet};
use occt_geom::{BSplineCurve, Curve, GeomCurve, GeomSurface, HCurve, HSurface, Plane, Surface};
use occt_gp::{Dir, Pnt, Vec3};
use occt_prim::prism::MakePrism;
use occt_topo::brep::tool as bt;
use occt_topo::{Edge, Explorer, Face, Shape, ShapeEnum};

/// The slope: `z = 6 - 0.3 x + 0.1 y`.
const SLOPE: [f64; 3] = [6., -0.3, 0.1];

/// A uniform periodic cubic by its poles.
struct Outline(Vec<[f64; 2]>);

impl Outline {
    fn curve(&self) -> HCurve {
        let n = self.0.len();
        let poles = self.0.iter().map(|p| Pnt::new(p[0], p[1], -1.)).collect();
        let knots = (0..=n).map(|k| k as f64).collect();
        Arc::new(Curve::BSpline(BSplineCurve::new(poles, knots, vec![1; n + 1], 3, true).unwrap()))
    }

    /// The point and its first two derivatives.
    fn at(&self, t: f64) -> [[f64; 2]; 3] {
        let n = self.0.len();
        let t = t.rem_euclid(n as f64);
        let (i, f) = (t.floor() as usize % n, t - t.floor());
        let g = 1. - f;
        let w = [
            [g * g * g / 6., (3. * f * f * f - 6. * f * f + 4.) / 6., (3. * g * g * g - 6. * g * g + 4.) / 6., f * f * f / 6.],
            [-g * g / 2., (3. * f * f - 4. * f) / 2., -(3. * g * g - 4. * g) / 2., f * f / 2.],
            [g, 3. * f - 2., 3. * g - 2., f],
        ];
        w.map(|w| std::array::from_fn(|c| (0..4).map(|k| w[k] * self.0[(i + k) % n][c]).sum()))
    }

    fn distance(&self, p: [f64; 2]) -> f64 {
        let n = self.0.len() * 50;
        let far = |t: f64| {
            let [q, ..] = self.at(t);
            (q[0] - p[0]).hypot(q[1] - p[1])
        };
        let mut t = (0..n).map(|k| k as f64 / 50.).min_by(|&a, &b| far(a).total_cmp(&far(b))).unwrap();
        for _ in 0..20 {
            let [q, d, s] = self.at(t);
            let r = [q[0] - p[0], q[1] - p[1]];
            t -= (r[0] * d[0] + r[1] * d[1]) / (d[0] * d[0] + d[1] * d[1] + r[0] * s[0] + r[1] * s[1]);
        }
        far(t)
    }
}

fn prism(face: Face, up: Vec3) -> Shape {
    MakePrism::new(face.as_shape(), &up, false, true).unwrap().shape
}

fn check(outline: &Outline, hole: bool, r: f64) {
    let name = format!("{} poles, hole {hole}, radius {r}", outline.0.len());
    let [z0, a, b] = SLOPE;
    let floor: HSurface = Arc::new(Surface::Plane(Plane::from_pnt_dir(Pnt::new(0., 0., -1.), Dir::DZ)));
    let wire = MakeWire::from_edges(&[MakeEdge::curve(&outline.curve()).unwrap().edge().unwrap().clone()]).unwrap().wire().unwrap().clone();
    let post = prism(MakeFace::planar_profile(&floor, &wire, &[]).unwrap(), Vec3::new(0., 0., 15.));
    // The block, as its front face carried back, with a top that is level across and then turned to the slope.
    let block = MakePolygon::from_points(&[(-12., -12.), (12., -12.), (12., 12.), (-12., 12.)].map(|(x, y)| Pnt::new(x, y, z0 + a * x + b * y)), true).unwrap();
    let normal = Dir::new(-a, -b, 1.).unwrap();
    let slope: HSurface = Arc::new(Surface::Plane(Plane::from_pnt_dir(Pnt::new(0., 0., z0), normal)));
    let block = prism(MakeFace::planar_profile(&slope, block.wire().unwrap(), &[]).unwrap(), Vec3::new(0., 0., if hole { -5.9 } else { -4. }));
    let solid = if hole { Cut::new(block, post).shape().clone() } else { Fuse::new(block, post).shape().clone() };
    let mut on = None;
    let mut x = Explorer::find(&solid, ShapeEnum::Edge);
    while x.more() {
        let e = Edge::from_shape_unchecked(x.current().clone());
        x.next();
        let (Some(c), p, q) = bt::curve_transformed(&e).unwrap() else { continue };
        let here = |f: f64| {
            let p = c.value(p + f * (q - p)).unwrap();
            (p.z() - z0 - a * p.x() - b * p.y()).abs() < 1e-5 && outline.distance([p.x(), p.y()]) < 1e-5
        };
        if [0.1, 0.45, 0.8].iter().all(|&f| here(f)) {
            on = Some(e);
        }
    }
    let on = on.unwrap_or_else(|| panic!("{name}: no edge on the slope"));
    let mut mk = MakeFillet::with_shape(solid, FilletShape::Rational);
    mk.add_radius(r, &on);
    mk.build();
    let shape = mk.shape().unwrap_or_else(|_| panic!("{name}: {:?}", mk.last_error())).clone();
    assert!(Analyzer::new(&shape, true).unwrap().is_valid(&shape).unwrap(), "{name}: not valid");

    // The round: a ball inside it at each of its points.
    let rounds = mk.generated(on.as_shape()).to_vec();
    assert!(!rounds.is_empty(), "{name}: no round");
    let tilt = (1. + a * a + b * b).sqrt();
    let mut worst = 0.0_f64;
    for f in &rounds {
        let f = Face::from_shape_unchecked(f.clone());
        let s = bt::surface(&f).0.unwrap();
        let (u0, u1, v0, v1) = s.bounds();
        for i in 0..200 {
            for j in 0..=4 {
                let d = s.d1(u0 + (u1 - u0) * (i as f64 + 0.37) / 200., v0 + (v1 - v0) * j as f64 / 4.).unwrap();
                let n = d.d1u.crossed(&d.d1v).normalized().unwrap();
                let off = |sign: f64| {
                    let c = d.p.translated(&n.scaled(sign * r));
                    let up = (c.z() - z0 - a * c.x() - b * c.y()) / tilt;
                    let up = if hole { -up } else { up };
                    (up - r).abs().max((outline.distance([c.x(), c.y()]) - r).abs())
                };
                worst = worst.max(off(1.).min(off(-1.)));
            }
        }
    }
    // The normal is what a surface through sections knows least.
    assert!(worst < 2e-6, "{name}: a ball on the round is {worst:.1e} off its two faces");
    // And the faces beside it end where it begins.
    let mut x = Explorer::find(&shape, ShapeEnum::Edge);
    while x.more() {
        let e = Edge::from_shape_unchecked(x.current().clone());
        assert!(bt::tolerance_edge(&e) < 2e-6, "{name}: an edge of tolerance {:.1e}", bt::tolerance_edge(&e));
        x.next();
    }
}

#[test]
fn a_ball_on_the_round_touches_both_faces() {
    let outlines = [
        Outline(vec![[7., 0.], [3., 5.5], [-4., 4.], [-6., -2.], [1., -6.]]),
        // A waist, so that the wall is hollow on two sides.
        Outline(vec![[8., -3.], [8., 3.], [0., 2.2], [-8., 4.], [-8., -3.5], [0., -2.]]),
    ];
    for outline in &outlines {
        for hole in [false, true] {
            for r in [0.3, 0.8] {
                check(outline, hole, r);
            }
        }
    }
}

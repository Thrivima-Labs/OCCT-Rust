// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! A slab under a wall that is only once differentiable, cut across the wall's knot lines by a plane and by
//! another such wall. The section is no smoother there, and a curve fitted through it as if it were runs past
//! the knots.

use std::sync::Arc;

use occt_bop::{Common, Cut};
use occt_brepbuilder::{MakeEdge, MakeFace, MakeWire};
use occt_check::Analyzer;
use occt_geom::{BSplineCurve, Curve, HCurve, HSurface, Plane, Surface};
use occt_gp::{Ax2, Dir, Pnt, Trsf, Vec3};
use occt_gprop::brep_gprop::volume_properties_full;
use occt_gprop::VolumeMemo;
use occt_prim::api::MakeBox;
use occt_prim::prism::MakePrism;
use occt_topo::brep::tool::tolerance_edge;
use occt_topo::{Edge, Explorer, Location, Shape, ShapeEnum};

/// The poles' heights of a quadratic spline with knots at 0, 1, 2, ...
const HEIGHTS: [f64; 9] = [3., 3.4, 5.1, 4.2, 2.9, 4.8, 5.5, 3.6, 3.1];
const THICK: f64 = 6.0;

fn spans() -> usize {
    HEIGHTS.len() - 2
}

/// The wall's height at `x`, on the piece `k`.
fn height(k: usize, x: f64) -> f64 {
    // De Boor on the clamped knots.
    let n = spans() as f64;
    let knot = |i: usize| (i as f64 - 2.).clamp(0., n);
    let mut d = [HEIGHTS[k], HEIGHTS[k + 1], HEIGHTS[k + 2]];
    for r in 1..3 {
        for j in (r..3).rev() {
            let (a, b) = (knot(k + j), knot(k + j + 3 - r));
            d[j] += (x - a) / (b - a) * (d[j] - d[j - 1]) - (d[j] - d[j - 1]);
        }
    }
    d[2]
}

/// `f(x, height)` integrated along the slab, exactly for polynomials up to the ninth degree.
fn along(f: impl Fn(f64, f64) -> f64) -> f64 {
    let gauss = [(0., 128. / 225.), (0.538_469_310_105_683_1, 0.478_628_670_499_366_5), (0.906_179_845_938_664, 0.236_926_885_056_189_1)];
    let mut sum = 0.;
    for k in 0..spans() {
        for (at, w) in gauss {
            for at in if at == 0. { vec![0.] } else { vec![-at, at] } {
                let x = k as f64 + 0.5 + 0.5 * at;
                sum += 0.5 * w * f(x, height(k, x));
            }
        }
    }
    sum
}

/// The slab, standing on y = 0, from z = `up`.
fn slab(up: f64) -> Shape {
    MakePrism::new(&foot(up), &Vec3::new(0., 0., THICK), false, true).unwrap().shape
}

fn foot(up: f64) -> Shape {
    let n = spans();
    let greville = |i: usize| [i, i + 1].iter().map(|&j| (j as f64 - 1.).clamp(0., n as f64)).sum::<f64>() / 2.;
    let poles = HEIGHTS.iter().enumerate().map(|(i, h)| Pnt::new(greville(i), *h, up)).collect();
    let mut mults = vec![1; n + 1];
    (mults[0], mults[n]) = (3, 3);
    let wall: HCurve = Arc::new(Curve::BSpline(BSplineCurve::new(poles, (0..=n).map(|i| i as f64).collect(), mults, 2, false).unwrap()));
    let (w, last) = (n as f64, HEIGHTS[HEIGHTS.len() - 1]);
    let corner = |x: f64, y: f64| Pnt::new(x, y, up);
    let line = |a: Pnt, b: Pnt| MakeEdge::from_points(&a, &b).unwrap().edge().unwrap().clone();
    let edges = [
        line(corner(0., 0.), corner(w, 0.)),
        line(corner(w, 0.), corner(w, last)),
        MakeEdge::curve(&wall).unwrap().edge().unwrap().clone(),
        line(corner(0., HEIGHTS[0]), corner(0., 0.)),
    ];
    let wire = MakeWire::from_edges(&edges).unwrap().wire().unwrap().clone();
    let plane: HSurface = Arc::new(Surface::Plane(Plane::from_pnt_dir(Pnt::new(0., 0., up), Dir::DZ)));
    MakeFace::planar_profile(&plane, &wire, &[]).unwrap().as_shape().clone()
}

fn volume(s: &Shape) -> f64 {
    assert!(Analyzer::new(s, true).unwrap().is_valid_shape().unwrap(), "not valid");
    volume_properties_full(s, 1e-11, false).unwrap().0.mass()
}

#[test]
fn a_plane_across_the_knots_of_a_wall() {
    // Below z = 2 + x / 10 + y / 5.
    let (a, b, c) = (2., 0.1, 0.2);
    // A large box with the middle of one side at that plane.
    let axes = Ax2::from_pnt_dir(Pnt::new(0., 0., a), Dir::new(b, c, -1.).unwrap());
    let (x, y) = (axes.x_direction(), axes.y_direction());
    let corner = Pnt::from_xyz(axes.location().xyz() - x.xyz().multiplied(100.) - y.xyz().multiplied(100.));
    let mut below = MakeBox::from_axes(Ax2::new(corner, *axes.direction(), *x).unwrap(), 200., 200., 50.);
    let below = below.solid().unwrap().clone().into_shape();
    let low = volume(&Common::new(slab(0.), below.clone()).shape().clone());
    let high = volume(&Cut::new(slab(0.), below).shape().clone());
    let want = along(|x, h| (a + b * x) * h + 0.5 * c * h * h);
    assert!((low - want).abs() < 1e-8 * want, "{low}, not {want}");
    let rest = THICK * along(|_, h| h) - want;
    assert!((high - rest).abs() < 1e-8 * rest, "{high}, not {rest}");
}

/// Two slabs whose walls cross: one stands along z, the other lies along x.
#[test]
fn two_walls_across_each_other() {
    // (x, y, z) to (z, x, y): the lying slab is where z is less than the height at y.
    let mut turn = Trsf::default();
    turn.set_values(0., 0., 1., -1., 1., 0., 0., 0., 0., 1., 0., 0.).unwrap();
    let tall = MakePrism::new(&foot(0.), &Vec3::new(0., 0., 9.), false, true).unwrap().shape;
    let lying = tall.located(Location::new(&turn));
    let common = Common::new(tall.clone(), lying.clone()).shape().clone();
    let both = volume(&common);
    // No edge is farther off its two faces than the walls' own edges are.
    let mut edges = Explorer::find(&common, ShapeEnum::Edge);
    while edges.more() {
        let off = tolerance_edge(&Edge::from_shape_unchecked(edges.current().clone()));
        assert!(off < 1e-6, "an edge is up to {off:e} off its faces");
        edges.next();
    }
    let rest = volume(&Cut::new(tall, lying).shape().clone());
    // The area under the lying wall up to y.
    let under = |y: f64| {
        let mut sum = 0.;
        for k in 0..spans() {
            let w = (y - k as f64).clamp(0., 1.);
            // Simpson's rule is exact for a parabola.
            let at = |t: f64| height(k, k as f64 + t * w);
            sum += w / 6. * (at(0.) + 4. * at(0.5) + at(1.));
        }
        sum
    };
    let steps = 2000;
    let mut want = 0.;
    for k in 0..spans() {
        for i in 0..steps {
            let at = |t: f64| under(height(k, k as f64 + (i as f64 + t) / steps as f64));
            want += (at(0.) + 4. * at(0.5) + at(1.)) / (6. * steps as f64);
        }
    }
    assert!((both - want).abs() < 2e-9 * want, "{both}, not {want}");
    let left = 9. * along(|_, h| h) - want;
    assert!((rest - left).abs() < 2e-9 * left, "{rest}, not {left}");
}

/// The quick volume that steps of an algorithm are compared by is right on such a wall too, also where
/// faces lie in line with the point it is measured from.
#[test]
fn the_volume_under_a_wall_with_knots() {
    let want = THICK * along(|_, h| h);
    for about in [[0., 0., 0.], [3.5, 0., 0.], [-20., 7., 3.]] {
        let v = VolumeMemo::new(Pnt::new(about[0], about[1], about[2])).volume(&slab(0.)).unwrap();
        assert!((v - want).abs() < 1e-9 * want, "about {about:?}: {v}, not {want}");
    }
}

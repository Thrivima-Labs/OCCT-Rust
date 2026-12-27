//! A post through a ball, one of its walls a hair beside the ball's pole. The wall meets the ball in a
//! circle that turns through half the sphere's grid within that hair.

use occt_bop::{Common, Cut, Fuse};
use occt_check::Analyzer;
use occt_gp::{Ax2, Dir, Pnt};
use occt_gprop::brep_gprop::volume_properties_full;
use occt_prim::api::{MakeBox, MakeOneAxis};
use occt_topo::{Explorer, Shape, ShapeEnum};

/// `∬ √(R² − x² − y²)` over a rectangle, by Simpson's rule.
fn under(big: f64, x: [f64; 2], y: [f64; 2]) -> f64 {
    let n = 200;
    let w = |i: usize| if i == 0 || i == n { 1. } else { 2. + 2. * (i % 2) as f64 };
    let (h, k) = ((x[1] - x[0]) / n as f64, (y[1] - y[0]) / n as f64);
    let at = |i: usize, j: usize| {
        let (x, y) = (x[0] + i as f64 * h, y[0] + j as f64 * k);
        w(i) * w(j) * (big * big - x * x - y * y).sqrt()
    };
    (0..=n).map(|i| (0..=n).map(|j| at(i, j)).sum::<f64>()).sum::<f64>() * h * k / 9.
}

fn faces(s: &Shape) -> usize {
    let mut x = Explorer::find(s, ShapeEnum::Face);
    let mut n = 0;
    while x.more() {
        n += 1;
        x.next();
    }
    n
}

#[test]
fn a_wall_a_hair_from_the_pole() {
    for big in [5.0_f64, 7.3, 10.0] {
        let ball = MakeOneAxis::sphere_axes(Ax2::new(Pnt::new(0., 0., 0.), Dir::DZ, Dir::DX).unwrap(), big).solid().unwrap().clone().into_shape();
        let whole = 4. / 3. * std::f64::consts::PI * big.powi(3);
        for x0 in [0., 5e-7, 1e-6, 3e-6, 1e-5, 1e-4, -1e-6, -1e-5] {
            let (y0, floor, top) = (-0.18 * big, 0.3 * big, 1.4 * big);
            let side = [0.37 * big, 0.35 * big];
            let post = MakeBox::from_axes(Ax2::new(Pnt::new(x0, y0, floor), Dir::DZ, Dir::DX).unwrap(), side[0], side[1], top - floor).solid().unwrap().clone().into_shape();
            let shared = under(big, [x0, x0 + side[0]], [y0, y0 + side[1]]) - floor * side[0] * side[1];
            let block = side[0] * side[1] * (top - floor);
            for (what, s, want, n) in [
                ("common", Common::new(ball.clone(), post.clone()).shape().clone(), shared, 6),
                ("fuse", Fuse::new(ball.clone(), post.clone()).shape().clone(), whole + block - shared, 6),
                ("cut", Cut::new(ball.clone(), post.clone()).shape().clone(), whole - shared, 6),
            ] {
                let name = format!("{what}, radius {big}, wall at {x0}");
                assert!(Analyzer::new(&s, true).unwrap().is_valid(&s).unwrap(), "{name}: not valid");
                let got = volume_properties_full(&s, 1e-10, false).unwrap().0.mass();
                assert!((got - want).abs() < 1e-7 * whole, "{name}: {got} instead of {want}");
                assert!(faces(&s) <= n + 1, "{name}: {} faces", faces(&s));
            }
        }
    }
}

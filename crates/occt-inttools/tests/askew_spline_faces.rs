//! Edges through a B-spline face near its border, however the two are turned: the search for crossings halves both and
//! drops the pieces whose boxes are apart, and a box that does not hold its piece loses a crossing.

use std::sync::Arc;

use occt_brepbuilder::{MakeEdge, MakeFace};
use occt_geom::{BSplineSurface, GeomSurface, Surface};
use occt_gp::{Ax1, Dir, Pnt, Trsf, Vec3};
use occt_inttools::{BeanFaceIntersector, Context};

struct Dice(u64);

impl Dice {
    fn roll(&mut self, from: f64, to: f64) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        from + (to - from) * (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }
}

/// Hills over a square 10 wide, on `n` x `n` poles, that rise from one pole to the next by at most one and a half times
/// the length of a span; rational if `weigh`.
fn hills(dice: &mut Dice, n: usize, weigh: bool) -> BSplineSurface {
    let mut poles = Vec::new();
    for i in 0..n {
        for j in 0..n {
            // Where the poles of x and y have to be for them to run evenly.
            let at = |k: usize| (k.min(3) + k.min(n - 3) + k.min(n - 2) + k.min(n - 1)) as f64;
            let even = |k: usize| 10. * (at(k) - at(0)) / (at(n - 1) - at(0));
            poles.push(Pnt::new(even(i), even(j), dice.roll(0., 15. / (n - 3) as f64)));
        }
    }
    let knots: Vec<f64> = (0..=n - 3).map(|k| k as f64 / (n - 3) as f64).collect();
    let mut mults = vec![1; n - 2];
    (mults[0], mults[n - 3]) = (4, 4);
    if !weigh {
        return BSplineSurface::new(&poles, n, &knots, &knots, &mults, &mults, 3, 3, false, false).unwrap();
    }
    let weights: Vec<f64> = poles.iter().map(|_| dice.roll(0.6, 1.7)).collect();
    BSplineSurface::new_rational(&poles, &weights, n, &knots, &knots, &mults, &mults, 3, 3, false, false).unwrap()
}

/// How many of `count` edges are not found to cross the face where they do.
fn lost(weigh: bool, n: usize, count: usize) -> usize {
    let mut dice = Dice(3);
    let mut lost = 0;
    for _ in 0..count {
        let s = Surface::BSpline(hills(&mut dice, n, weigh));
        let (u, v) = (dice.roll(0., 1.), 1. - 10f64.powf(dice.roll(-3.5, -1.)));
        let p = s.d0(u, v).unwrap();
        // So steep that as a rule it goes through once.
        let along = Vec3::new(dice.roll(-0.15, 0.15), dice.roll(-0.15, 0.15), 1.);
        let (before, after) = (dice.roll(1., 6.), dice.roll(1., 6.));
        let mut t = Trsf::new();
        let about = Dir::new(dice.roll(-1., 1.), dice.roll(-1., 1.), dice.roll(0.1, 1.)).unwrap();
        t.set_rotation(&Ax1::new(Pnt::new(0., 0., 0.), about), dice.roll(0., 6.));
        let face = MakeFace::surface(&Arc::new(s.transformed(&t).unwrap()), 1e-7).unwrap().face_result().unwrap().clone();
        let end = |by: f64| p.translated(&Vec3::from_xyz(along.xyz() * by)).transformed(&t);
        let edge = MakeEdge::from_points(&end(-before), &end(after)).unwrap().edge().unwrap().clone();
        let mut ctx = Context::new();
        let mut bean = BeanFaceIntersector::from_edge_face(&edge, &face, &mut ctx).unwrap();
        bean.perform(&mut ctx).unwrap();
        let at = before * along.magnitude();
        lost += usize::from(!bean.result().iter().any(|r| r.first() - 1e-4 < at && at < r.last() + 1e-4));
    }
    lost
}

#[test]
fn no_crossing_is_lost() {
    assert_eq!(lost(false, 7, 1500), 0);
}

#[test]
fn nor_with_weights() {
    assert_eq!(lost(true, 7, 400), 0);
}

#[test]
fn nor_with_many_knots() {
    assert_eq!(lost(false, 16, 1500), 0);
}

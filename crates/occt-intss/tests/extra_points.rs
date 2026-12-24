//! SeekAdditionalPoints looks into several gaps at a time when cores are idle. The line stays the same.

use std::sync::Arc;

use occt_geom::bspline_surface::BSplineSurface;
use occt_geom::{GeomAdaptorSurface, Surface as GSurface};
use occt_gp::Pnt;
use occt_intss::adaptor::Surface;
use occt_intss::intwalk::PWalking;

/// A patch of 6 x 6 poles over a square of 10 x 10, `wavy` high.
fn patch(wavy: f64, at: impl Fn(f64, f64, f64) -> Pnt) -> Surface {
    let poles: Vec<Pnt> = (0..36)
        .map(|k| {
            let (i, j) = ((k / 6) as f64, (k % 6) as f64);
            at(2.0 * i, 2.0 * j, wavy * (1.7 * i + 0.9 * j).sin())
        })
        .collect();
    let (knots, mults) = ([0.0, 1.0, 2.0, 3.0], [4, 1, 1, 4]);
    let s = BSplineSurface::new(&poles, 6, &knots, &knots, &mults, &mults, 3, 3, false, false).unwrap();
    Surface::from(GeomAdaptorSurface::new(&Arc::new(GSurface::BSpline(s))).unwrap())
}

/// Every point of the line that has been filled up to `count` points.
fn filled(s1: &Surface, s2: &Surface, start: [f64; 4], increment: f64, count: i32) -> (bool, i32, Vec<u64>) {
    let mut walk = PWalking::new(s1, s2, 1e-7, 1e-6, 0.5, increment).unwrap();
    walk.perform(&start).unwrap();
    assert!(walk.is_done());
    walk.put_to_boundary(s1, s2).unwrap();
    let before = walk.nb_points().unwrap();
    let added = walk.seek_additional_points(s1, s2, count).unwrap();
    let numbers = walk.line().unwrap().points().iter().flat_map(|p| {
        let ((x, y, z), (a, b, c, d)) = (p.value().coord(), p.parameters());
        [x, y, z, a, b, c, d].map(f64::to_bits)
    });
    (added, before, numbers.collect())
}

#[test]
fn extra_points_do_not_depend_on_idle_cores() {
    for (wavy, tilt) in [(0.3, 0.2), (0.8, 0.0), (1.2, 0.5)] {
        for count in [10, 40, 150] {
            // A surface keeps the patch it was last evaluated in, so every run has its own.
            let run = || {
                let floor = patch(wavy, |x, y, h| Pnt::new(x, y, h));
                let wall = patch(wavy, |x, z, h| Pnt::new(x, 5.0 + h + tilt * z, z - 5.0));
                filled(&floor, &wall, [1.5; 4], 0.4, count)
            };
            occt_parallel::set_threads(1);
            let alone = run();
            let points = alone.2.len() as i32 / 7;
            assert!(alone.1 < points || alone.1 >= count, "{} points became {points} of {count}", alone.1);

            // Inside a loop with one long item the other cores are idle.
            occt_parallel::set_threads(8);
            let mut items = [true, false];
            let shared = occt_parallel::map_mut(true, true, &mut items, &mut (), || (), |_, _, long| long.then(run));
            assert!(shared[0].as_ref() == Some(&alone), "wavy {wavy}, tilt {tilt}, {count} points");
        }
    }
}

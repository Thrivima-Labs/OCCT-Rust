//! Booleans of prisms on smooth closed B-splines that stand on one plane. An extruded edge is its foot's
//! curve and a location, so the tops meet as moved edges: where they cross must not depend on that, nor on
//! where each closed curve starts.

use std::sync::Arc;

use occt_bop::{Common, Cut, Fuse};
use occt_brepbuilder::{MakeEdge, MakeFace, MakeWire};
use occt_check::Analyzer;
use occt_geom::{BSplineCurve, Curve, HCurve, HSurface, Plane, Surface};
use occt_gp::{Dir, Pnt, Vec3};
use occt_gprop::volume_properties;
use occt_prim::prism::MakePrism;
use occt_topo::Shape;

const HEIGHT: f64 = 4.0;

/// A closed uniform cubic B-spline.
struct Loop(Vec<[f64; 2]>);

impl Loop {
    /// `n` poles about `(x, y)`, on radii that go up and down `lobes` times, beginning at pole `start`.
    fn new(x: f64, y: f64, n: usize, lobes: f64, start: usize) -> Loop {
        let pole = |i: usize| {
            let a = std::f64::consts::TAU * ((i + start) % n) as f64 / n as f64;
            let r = 7.0 + 1.5 * (lobes * a + 0.4).cos();
            [x + 1.4 * r * a.cos(), y + r * a.sin()]
        };
        Loop((0..n).map(pole).collect())
    }

    fn prism(&self, z: f64) -> Shape {
        let n = self.0.len();
        let poles = self.0.iter().map(|p| Pnt::new(p[0], p[1], z)).collect();
        let curve = BSplineCurve::new(poles, (0..=n).map(|i| i as f64).collect(), vec![1; n + 1], 3, true).unwrap();
        let curve: HCurve = Arc::new(Curve::BSpline(curve));
        let edge = MakeEdge::curve(&curve).unwrap().edge().unwrap().clone();
        let wire = MakeWire::from_edges(&[edge]).unwrap().wire().unwrap().clone();
        let plane: HSurface = Arc::new(Surface::Plane(Plane::from_pnt_dir(Pnt::new(0.0, 0.0, z), Dir::DZ)));
        let face = MakeFace::planar_profile(&plane, &wire, &[]).unwrap();
        MakePrism::new(face.as_shape(), &Vec3::new(0.0, 0.0, HEIGHT), false, true).unwrap().shape
    }

    /// The curve as a fine polygon.
    fn polygon(&self) -> Vec<[f64; 2]> {
        let (n, fine) = (self.0.len(), 400);
        (0..n * fine)
            .map(|i| {
                let (k, t) = (i / fine, (i % fine) as f64 / fine as f64);
                let w = [(1. - t).powi(3), 3. * t.powi(3) - 6. * t * t + 4., -3. * t.powi(3) + 3. * t * t + 3. * t + 1., t.powi(3)];
                std::array::from_fn(|c| (0..4).map(|j| w[j] * self.0[(k + j) % n][c]).sum::<f64>() / 6.)
            })
            .collect()
    }

    /// Where the line at height `y` is inside.
    fn spans(polygon: &[[f64; 2]], y: f64) -> Vec<[f64; 2]> {
        let mut x: Vec<f64> = (0..polygon.len())
            .map(|i| (polygon[i], polygon[(i + 1) % polygon.len()]))
            .filter(|(p, q)| (p[1] > y) != (q[1] > y))
            .map(|(p, q)| p[0] + (y - p[1]) / (q[1] - p[1]) * (q[0] - p[0]))
            .collect();
        x.sort_by(f64::total_cmp);
        x.chunks(2).map(|c| [c[0], c[1]]).collect()
    }
}

/// The areas of `a`, of `b`, and of what they share.
fn areas(a: &Loop, b: &Loop) -> [f64; 3] {
    let (p, q) = (a.polygon(), b.polygon());
    let (rows, low, high) = (8000, -20.0, 20.0);
    let step = (high - low) / rows as f64;
    let mut sum = [0.0; 3];
    for i in 0..rows {
        let y = low + (i as f64 + 0.5) * step;
        let (s, t) = (Loop::spans(&p, y), Loop::spans(&q, y));
        sum[0] += s.iter().map(|s| s[1] - s[0]).sum::<f64>();
        sum[1] += t.iter().map(|t| t[1] - t[0]).sum::<f64>();
        for s in &s {
            sum[2] += t.iter().map(|t| (s[1].min(t[1]) - s[0].max(t[0])).max(0.0)).sum::<f64>();
        }
    }
    sum.map(|s| s * step)
}

fn check(what: &str, s: &Shape, want: f64) {
    assert!(Analyzer::new(s, true).unwrap().is_valid(s).unwrap(), "{what} is not valid");
    let got = volume_properties(s, true, false).unwrap().mass();
    assert!((got - want).abs() < 2e-3 * want, "{what}: {got} instead of {want}");
}

#[test]
fn prisms_with_moved_spline_edges_cross_where_their_curves_do() {
    // The second loop's place, the first one's and the second one's start, and how high the second stands.
    let mut wrong = vec![];
    for (x, y) in [(11.0, 1.0), (9.0, -4.0)] {
        for (i, j) in [(0, 0), (0, 5), (4, 5), (7, 2)] {
            for z in [0.0, -1.5] {
                let (a, b) = (Loop::new(0.0, 0.0, 9, 2.0, i), Loop::new(x, y, 11, 3.0, j));
                let [area_a, area_b, both] = areas(&a, &b);
                let shared = HEIGHT + z;
                let (p, q) = (a.prism(0.0), b.prism(z));
                let what = format!("second at {x}, {y}, {z}, starts {i} and {j}");
                let ok = std::panic::catch_unwind(|| {
                    check("common", Common::new(p.clone(), q.clone()).shape(), both * shared);
                    check("fuse", Fuse::new(p.clone(), q.clone()).shape(), (area_a + area_b) * HEIGHT - both * shared);
                    check("cut", Cut::new(p.clone(), q.clone()).shape(), area_a * HEIGHT - both * shared);
                });
                if ok.is_err() {
                    wrong.push(what);
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

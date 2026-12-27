//! Two walls of a post on a ball rounded at its foot, each at its own radius: past the corner of the post
//! the two rounds run on and are trimmed against each other, so there the fill is the lower of the two.

use occt_bop::Fuse;
use occt_check::Analyzer;
use occt_fillet::{FilletShape, MakeFillet};
use occt_gp::{Ax2, Dir, Pnt};
use occt_gprop::volume_properties;
use occt_prim::api::{MakeBox, MakeOneAxis};
use occt_topo::brep::tool as bt;
use occt_topo::{Edge, Explorer, Shape, ShapeEnum};

/// The fill at the foot of the wall `x = at` of a post on the side of larger x, on the ball about the origin.
struct Foot {
    big: f64,
    at: f64,
    r: f64,
}

impl Foot {
    /// Its height over the ball at `x` across the wall and `y` along it.
    fn height(&self, x: f64, y: f64) -> f64 {
        let (big, r, xc) = (self.big, self.r, self.at - self.r);
        let far = ((big + r) * (big + r) - xc * xc).sqrt();
        if x <= xc * big / (big + r) {
            return 0.;
        }
        let s = far - (r * r - (x - xc) * (x - xc)).max(0.).sqrt();
        ((s * s - y * y).sqrt() - (big * big - x * x - y * y).sqrt()).max(0.)
    }
}

/// By the midpoint rule on a fine grid.
fn over(x: [f64; 2], y: [f64; 2], f: impl Fn(f64, f64) -> f64) -> f64 {
    const N: usize = 1500;
    let (h, k) = ((x[1] - x[0]) / N as f64, (y[1] - y[0]) / N as f64);
    (0..N).flat_map(|i| (0..N).map(move |j| (i, j))).map(|(i, j)| f(x[0] + (i as f64 + 0.5) * h, y[0] + (j as f64 + 0.5) * k)).sum::<f64>() * h * k
}

fn foot_edges(s: &Shape, walls: [f64; 2], big: f64) -> [Edge; 2] {
    let on = |k: usize| {
        let mut x = Explorer::find(s, ShapeEnum::Edge);
        while x.more() {
            let e = Edge::from_shape_unchecked(x.current().clone());
            x.next();
            if bt::degenerated(&e) {
                continue;
            }
            let (Some(c), a, b) = bt::curve_transformed(&e).unwrap() else { continue };
            use occt_geom::GeomCurve;
            let all = [0., 0.3, 0.7, 1.].iter().all(|f| {
                let p = c.value(a + f * (b - a)).unwrap();
                ([p.x(), p.y()][k] - walls[k]).abs() < 1e-6 && (p.distance(&Pnt::new(0., 0., 0.)) - big).abs() < 1e-6
            });
            // Between the wall and the pole a crumb of the sphere's seam is left.
            if all && c.value(a).unwrap().distance(&c.value(b).unwrap()) > 0.1 {
                return e;
            }
        }
        panic!("no foot at wall {k}");
    };
    [on(0), on(1)]
}

#[test]
fn two_feet_of_a_post_with_radii_of_their_own() {
    let big = 6.0;
    for lo in [[-1.1, -0.7], [0.4, -1.6], [1e-6, -0.8]] {
        let hi = [lo[0] + 1.9, lo[1] + 1.5];
        let ball = MakeOneAxis::sphere_axes(Ax2::new(Pnt::new(0., 0., 0.), Dir::DZ, Dir::DX).unwrap(), big).solid().unwrap().clone().into_shape();
        let post = MakeBox::from_axes(Ax2::new(Pnt::new(lo[0], lo[1], 2.), Dir::DZ, Dir::DX).unwrap(), 1.9, 1.5, 7.).solid().unwrap().clone().into_shape();
        let solid = Fuse::new(ball, post).shape().clone();
        let edges = foot_edges(&solid, lo, big);
        for radii in [[0.1, 0.1], [0.1, 0.2], [0.22, 0.12], [0.05, 0.3]] {
            let name = format!("post at {lo:?}, radii {radii:?}");
            let mut mk = MakeFillet::with_shape(solid.clone(), FilletShape::Rational);
            mk.add_radius(radii[0], &edges[0]);
            mk.add_radius(radii[1], &edges[1]);
            mk.build();
            let shape = mk.shape().unwrap_or_else(|_| panic!("{name}: {:?}", mk.last_error())).clone();
            assert!(Analyzer::new(&shape, true).unwrap().is_valid(&shape).unwrap(), "{name}: not valid");
            let volume = |s: &Shape| volume_properties(s, false, false).unwrap().mass();
            let got = volume(&shape) - volume(&solid);
            let feet = [0, 1].map(|k| Foot { big, at: lo[k], r: radii[k] });
            let want = over([lo[0] - radii[0], lo[0]], [lo[1], hi[1]], |x, y| feet[0].height(x, y))
                + over([lo[1] - radii[1], lo[1]], [lo[0], hi[0]], |y, x| feet[1].height(y, x))
                + over([lo[0] - radii[0], lo[0]], [lo[1] - radii[1], lo[1]], |x, y| feet[0].height(x, y).min(feet[1].height(y, x)));
            assert!((got - want).abs() < 2e-5 * want + 1e-6, "{name}: {got} instead of {want}");
        }
    }
}

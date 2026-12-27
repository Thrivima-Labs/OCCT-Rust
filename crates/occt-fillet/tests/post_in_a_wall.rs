//! The foot of a wall with a post sunk into it, rounded: the two rounds cover each other in the inner corners,
//! and the wall's ends may be in several flush pieces.

use occt_bop::Fuse;
use occt_check::Analyzer;
use occt_fillet::{FilletShape, MakeFillet};
use occt_gp::{Ax2, Dir, Pnt};
use occt_gprop::brep_gprop::volume_properties_full;
use occt_prim::api::{MakeBox, MakeOneAxis};
use occt_topo::brep::tool as bt;
use occt_topo::{Edge, Explorer, IndexedMapOfShape, Shape, ShapeEnum};

/// Its seam looks away from the wall.
fn post(at: Pnt, r: f64, h: f64) -> Shape {
    let frame = Ax2::new(at, Dir::DZ, Dir::new(0., -1., 0.).unwrap()).unwrap();
    MakeOneAxis::cylinder_axes(frame, r, h).solid().unwrap().clone().into_shape()
}

fn block(lo: [f64; 3], hi: [f64; 3]) -> Shape {
    MakeBox::from_corners(&Pnt::new(lo[0], lo[1], lo[2]), &Pnt::new(hi[0], hi[1], hi[2])).solid().unwrap().clone().into_shape()
}

fn volume(name: &str, s: &Shape) -> f64 {
    assert!(Analyzer::new(s, true).unwrap().is_valid_shape().unwrap(), "{name}: not valid");
    volume_properties_full(s, 1e-9, false).unwrap().0.mass()
}

fn edges(s: &Shape, wanted: impl Fn(&Edge) -> bool) -> Vec<Edge> {
    let mut seen = IndexedMapOfShape::new();
    let mut found = vec![];
    let mut x = Explorer::find(s, ShapeEnum::Edge);
    while x.more() {
        let e = Edge::from_shape_unchecked(x.current().clone());
        if seen.find_index(e.as_shape()) == 0 {
            seen.add(e.as_shape());
            if !bt::degenerated(&e) && wanted(&e) {
                found.push(e);
            }
        }
        x.next();
    }
    found
}

fn round(name: &str, s: &Shape, r: f64, on: &[Edge]) -> f64 {
    let mut mk = MakeFillet::with_shape(s.clone(), FilletShape::Rational);
    for e in on {
        mk.add_radius(r, e);
    }
    mk.build();
    let result = mk.shape().unwrap_or_else(|_| panic!("{name}: {:?}", mk.last_error())).clone();
    volume(name, &result)
}

/// The wall stands on `y > 0`, the post's axis `d` before it.
fn wall_and_post(d: f64, big: f64, sunk: bool) -> Shape {
    let floor = block([-14., -12., -4.], [14., 5., 0.]);
    // The ends are flush: in two pieces when the wall stands on the floor, in three when it is sunk into it.
    let wall = block([-14., 0., if sunk { -1.5 } else { 0. }], [14., 5., 12.]);
    let body = Fuse::new(floor, wall).shape().clone();
    Fuse::new(body, post(Pnt::new(0., -d, -1.), big, 10.)).shape().clone()
}

/// Volume of the fills in the foot, by slices: at each height the wall and the post both stand wider by `w`.
fn fill(d: f64, big: f64, r: f64, long: f64) -> f64 {
    let area = |w: f64| {
        let (rho, h) = (big + w, d - w);
        long * w + rho * rho * (std::f64::consts::PI - (h / rho).acos()) + h * (rho * rho - h * h).sqrt()
    };
    // The height is r (1 - sin t), so that the slices are smooth in t.
    let slice = |t: f64| (area(r * (1. - t.cos())) - area(0.)) * r * t.cos();
    let n = 2000;
    let step = std::f64::consts::FRAC_PI_2 / n as f64;
    let sum: f64 = (0..=n).map(|i| slice(i as f64 * step) * if i == 0 || i == n { 1. } else if i % 2 == 1 { 4. } else { 2. }).sum();
    sum * step / 3.
}

#[test]
fn a_post_sunk_into_a_wall() {
    for (d, big, r) in [(1.2, 3., 0.8), (2., 3., 0.5), (0.4, 2.5, 1.)] {
        for sunk in [false, true] {
            let name = format!("post {d} before the wall, radius {big}, round {r}, sunk {sunk}");
            let body = wall_and_post(d, big, sunk);
            let foot = edges(&body, |e| {
                let (Some(c), a, b) = bt::curve_transformed(e).unwrap() else { return false };
                let p = occt_geom::GeomCurve::value(c.as_ref(), (a + b) / 2.).unwrap();
                p.z().abs() < 1e-7 && p.x().abs() < 13.9 && p.y() < 1e-7 && p.y() > -11.9
            });
            // The wall on both sides, and the circle in two arcs from its seam.
            assert_eq!(foot.len(), 4, "{name}");
            let got = round(&name, &body, r, &foot) - volume(&name, &body);
            let want = fill(d, big, r, 28.);
            assert!((got - want).abs() < 1e-6 * volume(&name, &body), "{name}: {got} instead of {want}");
        }
    }
}

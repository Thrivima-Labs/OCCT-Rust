//! Ordinary shapes that once failed: a ball cut flat and bored, the crease of two equal pipes, every edge of
//! a pin.

use occt_bop::{Common, Cut, Fuse};
use occt_check::Analyzer;
use occt_fillet::{FilletShape, MakeFillet};
use occt_gp::{Ax2, Dir, Pnt};
use occt_gprop::brep_gprop::volume_properties_full;
use occt_prim::api::{MakeBox, MakeOneAxis};
use occt_topo::brep::tool as bt;
use occt_topo::{Edge, Explorer, IndexedMapOfShape, Shape, ShapeEnum};

fn cylinder(at: Pnt, along: Dir, r: f64, h: f64) -> Shape {
    MakeOneAxis::cylinder_axes(Ax2::from_pnt_dir(at, along), r, h).solid().unwrap().clone().into_shape()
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

#[test]
fn a_ball_cut_flat_and_bored() {
    let ball = MakeOneAxis::sphere_axes(Ax2::new(Pnt::new(0., 0., 0.), Dir::DZ, Dir::DX).unwrap(), 20.).solid().unwrap().clone().into_shape();
    let flat = Common::new(ball, block([-30., -30., -30.], [30., 30., 5.])).shape().clone();
    let bored = Cut::new(flat, cylinder(Pnt::new(-30., 0., 0.), Dir::DX, 5., 60.)).shape().clone();
    let v = volume("ball", &bored);
    assert!((v - 19815.5).abs() < 0.1, "{v}");
}

#[test]
fn the_crease_of_two_equal_pipes() {
    let (a, b) = (cylinder(Pnt::new(0., 0., -30.), Dir::DZ, 10., 60.), cylinder(Pnt::new(-30., 0., 0.), Dir::DX, 10., 60.));
    let tee = Fuse::new(a, b).shape().clone();
    let on = edges(&tee, |e| {
        use occt_geom::GeomCurve;
        let (Some(c), a, b) = bt::curve_transformed(e).unwrap() else { return false };
        [0.2, 0.5, 0.8].iter().all(|f| {
            let p = c.value(a + f * (b - a)).unwrap();
            (p.x().hypot(p.y()) - 10.).abs() < 1e-5 && (p.y().hypot(p.z()) - 10.).abs() < 1e-5
        })
    });
    let v = round("tee", &tee, 2., &on);
    assert!((v - 32408.6).abs() < 0.1, "{v}");
}

/// The seam of the pin is an edge too, with nothing to round.
#[test]
fn every_edge_of_a_pin() {
    let (big, h, r) = (12., 18., 1.5);
    let pin = cylinder(Pnt::new(0., 0., 0.), Dir::DZ, big, h);
    let all = edges(&pin, |_| true);
    assert_eq!(all.len(), 3);
    let v = round("pin", &pin, r, &all);
    // Each rim loses what lies between the corner's square and its quarter disc, turned about the axis.
    let (pi, quarter) = (std::f64::consts::PI, std::f64::consts::FRAC_PI_4);
    let square = r * r * (big - r / 2.);
    let disc = quarter * r * r * (big - r + 4. * r / (3. * pi));
    let want = pi * big * big * h - 2. * 2. * pi * (square - disc);
    assert!((v - want).abs() < 1e-6, "{v} instead of {want}");
}

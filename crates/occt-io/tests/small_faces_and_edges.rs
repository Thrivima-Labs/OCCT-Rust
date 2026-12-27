//! Small pieces keep their shape through a STEP file: a cap over a sphere's pole, and an edge a few microns
//! long beside the seam of a closed B-spline.

use std::sync::Arc;

use occt_bop::Common;
use occt_brepbuilder::{MakeEdge, MakeFace, MakeWire};
use occt_check::Analyzer;
use occt_geom::{BSplineCurve, Curve, GeomCurve, HCurve, HSurface, Plane, Surface};
use occt_gp::{Ax2, Dir, Pnt, Vec3};
use occt_gprop::brep_gprop::volume_properties_full;
use occt_io::{read_step, write_step};
use occt_prim::api::{MakeBox, MakeOneAxis};
use occt_prim::prism::MakePrism;
use occt_topo::{Explorer, Shape, ShapeEnum};

fn volume(name: &str, s: &Shape) -> f64 {
    assert!(Analyzer::new(s, true).unwrap().is_valid_shape().unwrap(), "{name}: not valid");
    volume_properties_full(s, 1e-10, false).unwrap().0.mass()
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

fn there_and_back(name: &str, s: &Shape) {
    let text = write_step(s, "part").unwrap();
    let back = read_step(text.as_bytes()).unwrap().shape;
    let (was, is) = (volume(name, s), volume(name, &back));
    assert_eq!(faces(s), faces(&back), "{name}: faces");
    assert!((was - is).abs() < 1e-8 * was, "{name}: volume {was} came back as {is}");
}

fn block(lo: [f64; 3], hi: [f64; 3]) -> Shape {
    MakeBox::from_corners(&Pnt::new(lo[0], lo[1], lo[2]), &Pnt::new(hi[0], hi[1], hi[2])).solid().unwrap().clone().into_shape()
}

#[test]
fn a_small_cap_over_a_pole() {
    for (z, side) in [(9.9, 0.7), (9.99, 0.2), (9.0, 1.5)] {
        let frame = Ax2::new(Pnt::new(0., 0., 0.), Dir::DZ, Dir::DX).unwrap();
        let ball = MakeOneAxis::sphere_axes(frame, 10.).solid().unwrap().clone().into_shape();
        let cap = Common::new(ball, block([-side, -side, z], [side, side, 11.])).shape().clone();
        there_and_back(&format!("cap above {z}, half side {side}"), &cap);
    }
}

#[test]
fn a_short_edge_beside_a_seam() {
    let n = 8;
    let pole = |i: usize| {
        let a = std::f64::consts::TAU * i as f64 / n as f64;
        Pnt::new(9. * a.cos(), 6. * a.sin(), 0.)
    };
    let curve = BSplineCurve::new((0..n).map(pole).collect(), (0..=n).map(|i| i as f64).collect(), vec![1; n + 1], 3, true).unwrap();
    let curve: HCurve = Arc::new(Curve::BSpline(curve));
    let seam = curve.d0(curve.first_parameter()).unwrap();
    let edge = MakeEdge::curve(&curve).unwrap().edge().unwrap().clone();
    let wire = MakeWire::from_edges(&[edge]).unwrap().wire().unwrap().clone();
    let plane: HSurface = Arc::new(Surface::Plane(Plane::from_pnt_dir(Pnt::new(0., 0., 0.), Dir::DZ)));
    let face = MakeFace::planar_profile(&plane, &wire, &[]).unwrap();
    let prism = MakePrism::new(face.as_shape(), &Vec3::new(0., 0., 4.), false, true).unwrap().shape;
    for past in [3e-6, 6e-6, -4e-6, 1e-4] {
        let half = Common::new(prism.clone(), block([-20., -20., -1.], [20., seam.y() + past, 5.])).shape().clone();
        there_and_back(&format!("cut {past} past the seam"), &half);
    }
}

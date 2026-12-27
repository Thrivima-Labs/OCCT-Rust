//! A section with holes keeps them when it is added at a vertex of the spine, as it does without one.

use std::f64::consts::PI;
use std::sync::Arc;

use occt_brepbuilder::{MakeEdge, MakeFace, MakeWire};
use occt_brepfill::api::MakePipeShell;
use occt_geom::{Circle, Curve, HCurve, HSurface, Plane, Surface};
use occt_gp::{Ax2, Circ, Dir, Pnt};
use occt_gprop::volume_properties;
use occt_topo::{top_exp, Shape, Wire};

fn ring(at: &Pnt, outer: f64, holes: &[(f64, f64)]) -> Shape {
    let circle = |x: f64, r: f64| -> Wire {
        let c: HCurve = Arc::new(Curve::Circle(Circle::from_circ(&Circ::new(Ax2::new(Pnt::new(at.x() + x, at.y(), at.z()), Dir::DZ, Dir::DX).unwrap(), r).unwrap())));
        let e = MakeEdge::curve(&c).unwrap().edge().unwrap().clone();
        MakeWire::from_edges(&[e]).unwrap().wire().unwrap().clone()
    };
    let plane: HSurface = Arc::new(Surface::Plane(Plane::from_pnt_dir(at.clone(), Dir::DZ)));
    let holes: Vec<Wire> = holes.iter().map(|&(x, r)| Wire::from_shape_unchecked(circle(x, r).as_shape().reversed())).collect();
    MakeFace::planar_profile(&plane, &circle(0.0, outer), &holes).unwrap().as_shape().clone()
}

#[test]
fn holes_are_swept_with_a_section_at_a_vertex() {
    let (from, to) = (Pnt::new(1.0, 2.0, 3.0), Pnt::new(1.0, 2.0, 23.0));
    let edge = MakeEdge::from_points(&from, &to).unwrap().edge().unwrap().clone();
    let spine = MakeWire::from_edges(&[edge.clone()]).unwrap().wire().unwrap().clone();
    let section = ring(&from, 5.0, &[(-2.0, 1.0), (2.0, 1.5)]);
    let want = 20.0 * PI * (25.0 - 1.0 - 2.25);
    for at_vertex in [false, true] {
        let mut pipe = MakePipeShell::new(&spine);
        if at_vertex {
            pipe.add_at(&section, &top_exp::first_vertex(&edge, true), false, false).unwrap();
        } else {
            pipe.add(&section, false, false).unwrap();
        }
        pipe.build().unwrap();
        assert!(pipe.is_done() && pipe.make_solid().unwrap());
        let volume = volume_properties(pipe.shape(), false, false).unwrap().mass();
        assert!((volume - want).abs() < 1e-6, "at a vertex: {at_vertex}, volume {} for {want}", volume);
    }
}

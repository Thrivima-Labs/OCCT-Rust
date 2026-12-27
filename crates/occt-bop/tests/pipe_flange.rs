// Copyright (c) 1999-2026 Open CASCADE SAS
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! A bent pipe on a flange with the same bore. The bend was given through a rounded point, so its end is tilted
//! by a hair against the flange, and the edge round its bore passes the seam of the flange's bore by less than
//! a micrometre.

use std::f64::consts::FRAC_PI_2;
use std::sync::Arc;

use occt_bop::{Cut, Fuse};
use occt_brepbuilder::{MakeEdge, MakeFace, MakeWire};
use occt_check::Analyzer;
use occt_geom::{Circle, Curve, Plane, Surface};
use occt_gp::{Ax1, Ax2, Ax3, Dir, Pnt};
use occt_gprop::brep_gprop;
use occt_prim::api::MakeOneAxis;
use occt_prim::MakeRevol;
use occt_topo::{Explorer, Shape, ShapeEnum};

fn volume(s: &Shape) -> f64 {
    brep_gprop::volume_properties(s, false, false).unwrap().mass()
}

fn cylinder(r: f64) -> Shape {
    let at = Ax2::new(Pnt::new(0.0, 0.0, -4.0), Dir::new(0.0, 0.0, 1.0).unwrap(), Dir::new(1.0, 0.0, 0.0).unwrap()).unwrap();
    MakeOneAxis::cylinder_axes(at, r, 4.0).solid().unwrap().as_shape().clone()
}

/// A quarter of a rod that starts at the origin and turns about the axis through `(x, 0, z)` along y.
fn bend(r: f64, (x, z): (f64, f64)) -> Shape {
    let at = Ax2::new(Pnt::new(0.0, 0.0, 0.0), Dir::new(-z, 0.0, x).unwrap(), Dir::new(0.0, 1.0, 0.0).unwrap()).unwrap();
    let circle = Arc::new(Curve::Circle(Circle::new(at, r).unwrap()));
    let mut wire = MakeWire::new();
    wire.add_edge(MakeEdge::curve(&circle).unwrap().edge().unwrap()).unwrap();
    let plane = Arc::new(Surface::Plane(Plane::new(Ax3::from_ax2(&at))));
    let disc = MakeFace::surface_wire(&plane, wire.wire().unwrap(), true).unwrap().face_result().unwrap().clone();
    let axis = Ax1::new(Pnt::new(x, 0.0, z), Dir::new(0.0, 1.0, 0.0).unwrap());
    MakeRevol::new(disc.as_shape(), &axis, FRAC_PI_2, false).unwrap().shape().clone()
}

#[test]
fn pipe_and_flange() {
    for (x, z) in [(8.79, 21.21), (8.787, 21.213), (8.786, 21.21), (8.788, 21.21), (8.7895, 21.21)] {
        // The centre of the circle through the origin, (x, z) and (30, 30).
        let d = 60.0 * (x - z);
        let (p, q) = (x * x + z * z, 1800.0);
        let centre = ((30.0 * p - z * q) / d, (x * q - 30.0 * p) / d);
        let pipe = Cut::new(bend(10.0, centre), bend(8.0, centre)).shape().clone();
        let flange = Cut::new(cylinder(18.0), cylinder(8.0)).shape().clone();
        let parts = volume(&pipe) + volume(&flange);
        let fuse = Fuse::new(pipe, flange);
        let whole = fuse.shape();
        // They overlap by half of a wedge that is 0.004 high at most.
        let common = parts - volume(whole);
        assert!((0.0..0.2).contains(&common), "through {x} {z}: {common} is missing");
        let mut solids = Explorer::find(whole, ShapeEnum::Solid);
        solids.next();
        assert!(!solids.more(), "through {x} {z}: two solids");
        assert!(Analyzer::new(whole, true).unwrap().is_valid_shape().unwrap(), "through {x} {z}: not valid");
    }
}

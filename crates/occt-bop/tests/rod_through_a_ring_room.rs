// Copyright (c) 1999-2026 Open CASCADE SAS
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! A turned block with a ring-shaped room in it, and a leaning rod through the ring's wall. The section line
//! crosses the ring's seam: one piece of it was taken for a double of another and dropped, and what the two
//! have in common came out without any solid.

use occt_bop::{Common, Cut};
use occt_gp::Pnt;
use occt_gprop::brep_gprop;
use occt_topo::Shape;

fn volume(s: &Shape) -> f64 {
    brep_gprop::volume_properties_eps(s, 1e-9, false, false).unwrap().0.mass()
}

/// The rod's volume outside the ring-shaped room, counted over a fine grid of the rod.
fn counted() -> f64 {
    let (origin, axis) = (
        Pnt::new(9.78195091816624, 0.25364914450702136, 4.494189893313154),
        Pnt::new(0.13365279809606462, -0.057038426242305734, 0.9893854392969879),
    );
    let across = Pnt::new(0.9910282183475366, 0.007692359435527987, -0.13343124838366036);
    let other = Pnt::new(0.0, 0.998342348865416, 0.05755479529877861);
    let (radius, height) = (0.8816109993151026, 8.893974158034826);
    let (ring, tube, middle) = (5.929316105356551, 4.446987079017413, 8.893974158034826);
    let (nr, nt, nh) = (60, 120, 600);
    let mut sum = 0.0;
    for i in 0..nr {
        let r = radius * (i as f64 + 0.5) / nr as f64;
        for j in 0..nt {
            let (s, c) = (std::f64::consts::TAU * (j as f64 + 0.5) / nt as f64).sin_cos();
            let (p, q) = (r * c, r * s);
            for k in 0..nh {
                let h = height * (k as f64 + 0.5) / nh as f64;
                let at = |o: f64, x: f64, y: f64, z: f64| o + p * x + q * y + h * z;
                let x = at(origin.x(), across.x(), other.x(), axis.x());
                let y = at(origin.y(), across.y(), other.y(), axis.y());
                let z = at(origin.z(), across.z(), other.z(), axis.z());
                if (x.hypot(y) - ring).hypot(z - middle) > tube {
                    sum += r;
                }
            }
        }
    }
    sum * (radius / nr as f64) * (std::f64::consts::TAU / nt as f64) * (height / nh as f64)
}

#[test]
fn the_common_part_and_the_rest_are_right() {
    let read = |t: &str| occt_shapediff::read_text(t).unwrap();
    let block = read(include_str!("data/ring_room.brep"));
    let rod = read(include_str!("data/leaning_rod.brep"));
    let (whole, wanted) = (volume(&rod), counted());
    assert!(wanted > 0.1 && wanted < whole);
    let common = volume(Common::new(block.clone(), rod.clone()).shape());
    assert!((common - wanted).abs() < 2e-3 * wanted, "common {common}, counted {wanted}");
    let rest = volume(Cut::new(rod, block).shape());
    assert!((common + rest - whole).abs() < 1e-6 * whole, "{common} and {rest} make {whole}");
}

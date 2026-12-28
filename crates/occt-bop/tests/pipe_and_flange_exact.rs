// Copyright (c) 1999-2026 Open CASCADE SAS
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! A bent pipe whose end is tilted by a hair against the flange with the same bore. The two bores nearly
//! coincide, and one section line crosses a seam on its way: laid a second time from there, it left the union
//! without any solid when the pipe came first.

use occt_bop::Fuse;
use occt_gprop::brep_gprop;
use occt_topo::Shape;

fn volume(s: &Shape) -> f64 {
    brep_gprop::volume_properties(s, false, false).unwrap().mass()
}

#[test]
fn both_orders_give_the_whole() {
    let read = |t: &str| occt_shapediff::read_text(t).unwrap();
    let (pipe, flange) = (read(include_str!("data/pipe.brep")), read(include_str!("data/flange.brep")));
    let parts = volume(&pipe) + volume(&flange);
    for (name, a, b) in [("pipe first", &pipe, &flange), ("flange first", &flange, &pipe)] {
        let common = parts - volume(Fuse::new(a.clone(), b.clone()).shape());
        assert!((0.0..0.2).contains(&common), "{name}: {common} is missing");
    }
}

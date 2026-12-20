//! Benchmark pair for `occt-brepfill` vs `oracle/brepfill_bench.cpp`.
//! Identical splitmix64 inputs, single thread, best of 5 runs, prints checksum.
//!
//! SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

use std::f64::consts::FRAC_PI_2;
use std::sync::Arc;
use std::time::Instant;

use occt_brepbuilder::make_edge::MakeEdge;
use occt_brepbuilder2::find_surface::make_face_wire;
use occt_brepbuilder2::make_wire::MakeWire;
use occt_brepfill::api::{MakePipe, MakePipeShell, ThruSections};
use occt_geom::{Circle as GeomCircle, Curve, HCurve};
use occt_gp::{Ax2, Dir, Pnt};
use occt_gprop::brep_gprop::volume_properties;
use occt_topo::topods::{Edge, Shape, Wire};

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    fn uniform(&mut self, a: f64, b: f64) -> f64 {
        a + (b - a) * ((self.next() >> 11) as f64 * (1.0 / 9_007_199_254_740_992.0))
    }
}

fn edge_pts(p1: Pnt, p2: Pnt) -> Edge {
    MakeEdge::from_points(&p1, &p2).unwrap().edge().unwrap().clone()
}

fn make_rect(z: f64, hx: f64, hy: f64) -> Wire {
    let mut mw = MakeWire::new();
    let (p1, p2, p3, p4) = (
        Pnt::new(-hx, -hy, z),
        Pnt::new(hx, -hy, z),
        Pnt::new(hx, hy, z),
        Pnt::new(-hx, hy, z),
    );
    mw.add_edge(&edge_pts(p1, p2)).unwrap();
    mw.add_edge(&edge_pts(p2, p3)).unwrap();
    mw.add_edge(&edge_pts(p3, p4)).unwrap();
    mw.add_edge(&edge_pts(p4, p1)).unwrap();
    mw.wire().unwrap().clone()
}

fn make_circle(z: f64, r: f64) -> Wire {
    let ax = Ax2::from_pnt_dir(Pnt::new(0.0, 0.0, z), Dir::new(0.0, 0.0, 1.0).unwrap());
    let hc: HCurve = Arc::new(Curve::Circle(GeomCircle::new(ax, r).unwrap()));
    let e = MakeEdge::curve(&hc).unwrap().edge().unwrap().clone();
    let mut mw = MakeWire::new();
    mw.add_edge(&e).unwrap();
    mw.wire().unwrap().clone()
}

fn vol(s: &Shape) -> f64 {
    volume_properties(s, false, false).map(|g| g.mass()).unwrap_or(0.0)
}

fn main() {
    const N: usize = 50;
    const ROUNDS: usize = 5;

    let mut best_ms = f64::MAX;
    let mut checksum = 0.0;

    for _ in 0..ROUNDS {
        let mut rng = Rng(0xB4EF_1111_2233_4455);
        let mut sum = 0.0;
        let t0 = Instant::now();
        for _ in 0..N {
            let h = rng.uniform(3.0, 9.0);
            let r1 = rng.uniform(1.0, 2.5);
            let r2 = rng.uniform(0.8, 2.2);
            let r3 = rng.uniform(0.5, 1.8);

            // 1. Ruled frustum loft
            {
                let mut ts = ThruSections::new(true, true, 1.0e-6);
                ts.add_wire(&make_rect(0.0, r1, r2));
                ts.add_wire(&make_rect(h, r2, r3));
                if ts.build().is_ok() && ts.is_done() {
                    sum += vol(ts.shape());
                }
            }
            // 2. Smooth 3-circle loft
            {
                let mut ts = ThruSections::new(true, false, 1.0e-4);
                ts.add_wire(&make_circle(0.0, r1));
                ts.add_wire(&make_circle(h * 0.5, r2));
                ts.add_wire(&make_circle(h, r3));
                if ts.build().is_ok() && ts.is_done() {
                    sum += vol(ts.shape());
                }
            }
            // 3. MakePipe arc + rectangle face -> solid
            {
                let ax = Ax2::from_pnt_dir(Pnt::new(0.0, 0.0, 0.0), Dir::new(0.0, 0.0, 1.0).unwrap());
                let hc: HCurve = Arc::new(Curve::Circle(GeomCircle::new(ax, 5.0).unwrap()));
                let e = MakeEdge::curve_params(&hc, 0.0, FRAC_PI_2).unwrap().edge().unwrap().clone();
                let mut smw = MakeWire::new();
                smw.add_edge(&e).unwrap();
                let spine = smw.wire().unwrap().clone();
                let mut mw = MakeWire::new();
                let (dx, dz) = (0.4 * r1, 0.4 * r3);
                let (q1, q2, q3, q4) = (
                    Pnt::new(5.0 - dx, 0.0, -dz),
                    Pnt::new(5.0 + dx, 0.0, -dz),
                    Pnt::new(5.0 + dx, 0.0, dz),
                    Pnt::new(5.0 - dx, 0.0, dz),
                );
                mw.add_edge(&edge_pts(q1, q2)).unwrap();
                mw.add_edge(&edge_pts(q2, q3)).unwrap();
                mw.add_edge(&edge_pts(q3, q4)).unwrap();
                mw.add_edge(&edge_pts(q4, q1)).unwrap();
                let prof = make_face_wire(mw.wire().unwrap(), true).unwrap().1.unwrap();
                if let Ok(mp) = MakePipe::new(&spine, prof.as_shape()) {
                    if mp.is_done() {
                        sum += vol(mp.shape());
                    }
                }
            }
            // 4. MakePipeShell 3 circles along line
            {
                let mut smw = MakeWire::new();
                smw.add_edge(&edge_pts(Pnt::new(0.0, 0.0, 0.0), Pnt::new(0.0, 0.0, h))).unwrap();
                let spine = smw.wire().unwrap().clone();
                let mut ps = MakePipeShell::new(&spine);
                ps.add(make_circle(0.0, r1).as_shape(), false, false).unwrap();
                ps.add(make_circle(h * 0.5, r2).as_shape(), false, false).unwrap();
                ps.add(make_circle(h, r3).as_shape(), false, false).unwrap();
                if ps.build().is_ok() && ps.is_done() && ps.make_solid().unwrap_or(false) {
                    sum += vol(ps.shape());
                }
            }
        }
        let ms = t0.elapsed().as_secs_f64() * 1e3;
        if ms < best_ms {
            best_ms = ms;
        }
        checksum = sum;
    }
    println!("occt-rs:  n={N} best_ms={best_ms:.3} checksum={checksum:.12}");
}

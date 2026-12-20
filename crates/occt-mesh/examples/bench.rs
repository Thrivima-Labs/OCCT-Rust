// Copyright (c) 2016 OPEN CASCADE SAS
//
// This file is part of Open CASCADE Technology software library.
// (Rust port in occt-rs, derived from OCCT 8.0.2 ModelingAlgorithms/TKMesh.)
//
// Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

//! Benchmark pair matching `oracle/mesh_bench.cpp` (best of 5, identical checksums).

use std::time::Instant;

use occt_mesh::{IncrementalMesh, Parameters};
use occt_prim::api::{MakeBox, MakeOneAxis};
use occt_topo::top_abs::ShapeEnum;
use occt_topo::top_exp::Explorer;
use occt_topo::topods::{Face, Shape};

fn mesh_checksum(shape: &Shape, res: &occt_mesh::MeshResult) -> u64 {
    let mut sum = 0u64;
    for ex in Explorer::new(shape, ShapeEnum::Face, ShapeEnum::Shape) {
        let f = Face::from_shape_unchecked(ex.clone());
        let Some(tri) = res.triangulation_for_face(&f) else {
            continue;
        };
        sum = sum.wrapping_mul(1315423911).wrapping_add(tri.nb_nodes() as u64);
        sum = sum
            .wrapping_mul(1315423911)
            .wrapping_add(tri.nb_triangles() as u64);
    }
    sum
}

fn bench<F: Fn() -> Shape>(name: &str, iters: usize, make: F, lin_defl: f64, ang_defl: f64) {
    let params = Parameters {
        deflection: lin_defl,
        angle: ang_defl,
        in_parallel: false,
        ..Parameters::default()
    };
    let mut cksum = 0u64;
    let mut best_ns = f64::MAX;
    for run in 0..5 {
        let t0 = Instant::now();
        for i in 0..iters {
            let s = make();
            let m = IncrementalMesh::with_parameters(&s, params.clone());
            if run == 0 && i == 0 {
                cksum = mesh_checksum(&s, m.result());
            }
        }
        let ns = t0.elapsed().as_nanos() as f64 / iters as f64;
        if ns < best_ns {
            best_ns = ns;
        }
    }
    println!("{name:<20} {best_ns:10.1} ns/op  cksum={cksum}");
}

fn main() {
    bench(
        "box_0.1_0.5",
        200,
        || MakeBox::new(10.0, 20.0, 30.0).solid().unwrap().as_shape().clone(),
        0.1,
        0.5,
    );
    bench(
        "cyl_0.05_0.2",
        50,
        || MakeOneAxis::cylinder(5.0, 10.0).solid().unwrap().as_shape().clone(),
        0.05,
        0.2,
    );
    bench(
        "cone_0.1_0.4",
        50,
        || MakeOneAxis::cone(5.0, 2.0, 10.0).unwrap().solid().unwrap().as_shape().clone(),
        0.1,
        0.4,
    );
    bench(
        "sphere_0.1_0.4",
        20,
        || MakeOneAxis::sphere(5.0).solid().unwrap().as_shape().clone(),
        0.1,
        0.4,
    );
    bench(
        "torus_0.2_0.5",
        10,
        || MakeOneAxis::torus(10.0, 3.0).solid().unwrap().as_shape().clone(),
        0.2,
        0.5,
    );
}

// Copyright (c) 1995-2026 Open CASCADE SAS
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Single-threaded benchmark matching `oracle/fillet_bench.cpp`.

use std::f64::consts::PI;
use std::time::Instant;

use occt_fillet::{MakeChamfer, MakeFillet};
use occt_gp::Pnt;
use occt_gprop::brep_gprop;
use occt_prim::api::{MakeBox, MakeOneAxis};
use occt_topo::brep::tool as brep_tool;
use occt_topo::top_exp;
use occt_topo::topods::{edge as to_edge, face as to_face, vertex as to_vertex};
use occt_topo::{Edge, IndexedMapOfShape, Shape, ShapeEnum};

fn find_edge_between(s: &Shape, a: Pnt, b: Pnt) -> Edge {
    let mut m = IndexedMapOfShape::new();
    top_exp::map_shapes(s, ShapeEnum::Edge, &mut m);
    for i in 1..=m.extent() {
        let e = to_edge(m.find_key(i)).unwrap();
        let (v1, v2) = top_exp::vertices(&e, false);
        let p1 = brep_tool::pnt(&v1);
        let p2 = brep_tool::pnt(&v2);
        if (p1.distance(&a) < 1e-6 && p2.distance(&b) < 1e-6)
            || (p1.distance(&b) < 1e-6 && p2.distance(&a) < 1e-6)
        {
            return e;
        }
    }
    panic!("edge not found");
}

fn find_cyl_top_edge(s: &Shape, zval: f64) -> Edge {
    let mut fm = IndexedMapOfShape::new();
    top_exp::map_shapes(s, ShapeEnum::Face, &mut fm);
    for i in 1..=fm.extent() {
        let f = to_face(fm.find_key(i)).unwrap();
        let mut vm = IndexedMapOfShape::new();
        top_exp::map_shapes(f.as_shape(), ShapeEnum::Vertex, &mut vm);
        if vm.extent() == 0 {
            continue;
        }
        let all_z = (1..=vm.extent()).all(|j| {
            let p = brep_tool::pnt(&to_vertex(vm.find_key(j)).unwrap());
            (p.z() - zval).abs() < 1e-6
        });
        if all_z {
            let mut em = IndexedMapOfShape::new();
            top_exp::map_shapes(f.as_shape(), ShapeEnum::Edge, &mut em);
            for k in 1..=em.extent() {
                let e = to_edge(em.find_key(k)).unwrap();
                if !brep_tool::degenerated(&e) {
                    return e;
                }
            }
        }
    }
    panic!("cyl top edge not found");
}

fn bench<F: FnMut() -> f64>(name: &str, n: usize, mut f: F) {
    let mut best_ms = f64::INFINITY;
    let mut checksum = 0.0;
    for _ in 0..5 {
        let t0 = Instant::now();
        checksum = f();
        let ms = t0.elapsed().as_secs_f64() * 1e3;
        if ms < best_ms {
            best_ms = ms;
        }
    }
    println!("{name:<24} N={n:4}  {best_ms:8.3} ms  {checksum:.6}");
}

fn main() {
    let box_shape = MakeBox::new(10.0, 20.0, 30.0)
        .solid()
        .unwrap()
        .as_shape()
        .clone();
    let box_e = find_edge_between(&box_shape, Pnt::new(0.0, 0.0, 0.0), Pnt::new(10.0, 0.0, 0.0));
    let mut em = IndexedMapOfShape::new();
    top_exp::map_shapes(&box_shape, ShapeEnum::Edge, &mut em);
    let box_edges: Vec<Edge> = (1..=em.extent())
        .map(|i| to_edge(em.find_key(i)).unwrap())
        .collect();

    let cyl_shape = MakeOneAxis::cylinder(10.0, 30.0)
        .solid()
        .unwrap()
        .as_shape()
        .clone();
    let cyl_e = find_cyl_top_edge(&cyl_shape, 30.0);

    bench("fillet_box_1edge", 200, || {
        let mut sum = 0.0;
        for i in 0..200 {
            let r = 1.0 + 0.005 * i as f64;
            let mut mk = MakeFillet::new(box_shape.clone());
            mk.add_radius(r, &box_e);
            mk.build();
            assert!(mk.is_done());
            sum += 6000.0 - 10.0 * (1.0 - PI / 4.0) * r * r;
        }
        sum
    });

    bench("fillet_box_all_12", 50, || {
        let mut sum = 0.0;
        for i in 0..50 {
            let r = 1.0 + 0.01 * i as f64;
            let mut mk = MakeFillet::new(box_shape.clone());
            for e in &box_edges {
                mk.add_radius(r, e);
            }
            mk.build();
            assert!(mk.is_done());
            sum += brep_gprop::volume_properties(mk.shape().unwrap(), false, false)
                .unwrap()
                .mass();
        }
        sum
    });

    bench("chamfer_box_all_12", 100, || {
        let mut sum = 0.0;
        for i in 0..100 {
            let d = 1.0 + 0.01 * i as f64;
            let mut mk = MakeChamfer::new(box_shape.clone());
            for e in &box_edges {
                mk.add_sym(d, e);
            }
            mk.build();
            assert!(mk.is_done());
            sum += brep_gprop::volume_properties(mk.shape().unwrap(), false, false)
                .unwrap()
                .mass();
        }
        sum
    });

    bench("fillet_cyl_top_rim", 200, || {
        let mut sum = 0.0;
        for i in 0..200 {
            let r = 1.0 + 0.005 * i as f64;
            let mut mk = MakeFillet::new(cyl_shape.clone());
            mk.add_radius(r, &cyl_e);
            mk.build();
            assert!(mk.is_done());
            sum += brep_gprop::volume_properties(mk.shape().unwrap(), false, false)
                .unwrap()
                .mass();
        }
        sum
    });
}

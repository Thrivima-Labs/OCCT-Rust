//! Single-threaded benchmark pair matching `oracle/offset_bench.cpp`.
//!
//! Prints `name ns/op checksum` (best of 5).

use std::sync::Arc;
use std::time::Instant;

use occt_brepbuilder::{MakeEdge, MakeWire};
use occt_brepbuilder2::brep_lib::curves::build_curves3d;
use occt_geom::{Circle, Curve};
use occt_gp::{Ax2, Dir, Pnt};
use occt_gprop::brep_gprop;
use occt_offset::api::{MakeOffsetShape, MakeThickSolid, MakeWireOffset};
use occt_offset::{JoinType, OffsetMode};
use occt_prim::api::{MakeBox, MakeOneAxis};
use occt_topo::brep::{tool as bt, Continuity};
use occt_topo::{Explorer, Face, Orientation, Shape, ShapeEnum, Wire};

fn find_top_face(s: &Shape) -> Face {
    let mut best = -2.0f64;
    let mut res = Face::default();
    let mut exp = Explorer::find(s, ShapeEnum::Face);
    while exp.more() {
        if let Ok(f) = Face::try_from(exp.current().clone()) {
            if let (Some(surf), _) = bt::surface(&f) {
                if let occt_geom::Surface::Plane(pl) = surf.as_ref() {
                    let mut n = *pl.position().direction();
                    if f.orientation() == Orientation::Reversed {
                        n.reverse();
                    }
                    let d = n.dot(&Dir::DZ);
                    if d > best {
                        best = d;
                        res = f;
                    }
                }
            }
        }
        exp.next();
    }
    res
}

fn make_rect_wire() -> Wire {
    let pts = [
        Pnt::new(0.0, 0.0, 0.0),
        Pnt::new(20.0, 0.0, 0.0),
        Pnt::new(20.0, 10.0, 0.0),
        Pnt::new(0.0, 10.0, 0.0),
    ];
    let mut mw = MakeWire::new();
    for i in 0..4 {
        let e = MakeEdge::from_points(&pts[i], &pts[(i + 1) % 4])
            .unwrap()
            .edge()
            .unwrap()
            .clone();
        mw.add_edge(&e).unwrap();
    }
    mw.wire().unwrap().clone()
}

fn make_slot_wire() -> Wire {
    let p0 = Pnt::new(-10.0, -5.0, 0.0);
    let p1 = Pnt::new(10.0, -5.0, 0.0);
    let p2 = Pnt::new(10.0, 5.0, 0.0);
    let p3 = Pnt::new(-10.0, 5.0, 0.0);
    let c_right = Arc::new(Curve::Circle(
        Circle::new(Ax2::new(Pnt::new(10.0, 0.0, 0.0), Dir::DZ, Dir::DX).unwrap(), 5.0).unwrap(),
    ));
    let c_left = Arc::new(Curve::Circle(
        Circle::new(Ax2::new(Pnt::new(-10.0, 0.0, 0.0), Dir::DZ, Dir::DX).unwrap(), 5.0).unwrap(),
    ));
    let e0 = MakeEdge::from_points(&p0, &p1).unwrap().edge().unwrap().clone();
    let e1 = MakeEdge::curve_points_params(
        &c_right,
        &p1,
        &p2,
        -std::f64::consts::FRAC_PI_2,
        std::f64::consts::FRAC_PI_2,
    )
    .unwrap()
    .edge()
    .unwrap()
    .clone();
    let e2 = MakeEdge::from_points(&p2, &p3).unwrap().edge().unwrap().clone();
    let e3 = MakeEdge::curve_points_params(
        &c_left,
        &p3,
        &p0,
        std::f64::consts::FRAC_PI_2,
        3.0 * std::f64::consts::FRAC_PI_2,
    )
    .unwrap()
    .edge()
    .unwrap()
    .clone();
    let mut mw = MakeWire::new();
    for e in [e0, e1, e2, e3] {
        mw.add_edge(&e).unwrap();
    }
    let w = mw.wire().unwrap().clone();
    let _ = build_curves3d(w.as_shape(), 1e-7, Continuity::C1, 14, 16);
    w
}

fn run_bench<F: FnMut() -> f64>(name: &str, iters: usize, mut f: F) {
    let mut cs = f();
    let mut best_ns = f64::INFINITY;
    for _ in 0..5 {
        let t0 = Instant::now();
        let mut sum = 0.0;
        for _ in 0..iters {
            sum += f();
        }
        let ns = t0.elapsed().as_nanos() as f64 / (iters as f64);
        if ns < best_ns {
            best_ns = ns;
        }
        cs = sum / (iters as f64);
    }
    println!("{name:<26} {best_ns:12.1} ns/op  {cs:.12}");
}

fn main() {
    let box_s = MakeBox::new(10.0, 20.0, 30.0).solid().unwrap().as_shape().clone();
    let cyl_s = MakeOneAxis::cylinder(10.0, 25.0).solid().unwrap().as_shape().clone();
    let box_top = [find_top_face(&box_s)];
    let cyl_top = [find_top_face(&cyl_s)];
    let rect = make_rect_wire();
    let slot = make_slot_wire();

    run_bench("box_offset_intersect", 20, || {
        let mut mk = MakeOffsetShape::new();
        mk.perform_by_join(
            &box_s,
            2.0,
            1e-4,
            OffsetMode::Skin,
            false,
            false,
            JoinType::Intersection,
            false,
        );
        brep_gprop::volume_properties(mk.shape(), false, false)
            .unwrap()
            .mass()
    });

    run_bench("box_offset_arc", 10, || {
        let mut mk = MakeOffsetShape::new();
        mk.perform_by_join(
            &box_s,
            2.0,
            1e-4,
            OffsetMode::Skin,
            false,
            false,
            JoinType::Arc,
            false,
        );
        brep_gprop::volume_properties(mk.shape(), false, false)
            .unwrap()
            .mass()
    });

    run_bench("box_thick_solid", 20, || {
        let mut mk = MakeThickSolid::new();
        mk.make_thick_solid_by_join(
            &box_s,
            &box_top,
            -1.5,
            1e-4,
            OffsetMode::Skin,
            false,
            false,
            JoinType::Intersection,
            false,
        );
        brep_gprop::volume_properties(mk.shape(), false, false)
            .unwrap()
            .mass()
    });

    run_bench("cylinder_thick_cup", 20, || {
        let mut mk = MakeThickSolid::new();
        mk.make_thick_solid_by_join(
            &cyl_s,
            &cyl_top,
            -2.0,
            1e-4,
            OffsetMode::Skin,
            false,
            false,
            JoinType::Intersection,
            false,
        );
        brep_gprop::volume_properties(mk.shape(), false, false)
            .unwrap()
            .mass()
    });

    run_bench("wire_offset_rect_arc", 50, || {
        let mut mk = MakeWireOffset::from_wire(&rect, JoinType::Arc, false);
        let _ = mk.perform(1.5, 0.0);
        brep_gprop::linear_properties(mk.shape(), false)
            .unwrap()
            .mass()
    });

    run_bench("wire_offset_slot_arc", 50, || {
        let mut mk = MakeWireOffset::from_wire(&slot, JoinType::Arc, false);
        let _ = mk.perform(1.5, 0.0);
        brep_gprop::linear_properties(mk.shape(), false)
            .unwrap()
            .mass()
    });
}

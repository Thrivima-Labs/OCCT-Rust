//! Regression tests for:
//! 1. `boolean/diamond-plug-square-bore` (coplanar translated face `proj_ps` location fix)
//! 2. `scale/plate-drilled-with-ten-thousand-holes` (spatial indexing / O(N log N) scaling)

use occt_bop::{Cut, Fuse};
use occt_brepbuilder::{MakeEdge, MakeFace, MakeWire};
use occt_check::Analyzer;
use occt_geom::{Plane, Surface};
use occt_gp::{Ax2, Ax3, Dir, Pnt, Vec3};
use occt_gprop::{surface_properties, volume_properties};
use occt_prim::api::{MakeBox, MakeOneAxis};
use occt_prim::prism::MakePrism;
use occt_topo::Shape;
use std::sync::Arc;
use std::time::Instant;

fn box_corners(p1: Pnt, p2: Pnt) -> Shape {
    MakeBox::from_corners(&p1, &p2).solid().unwrap().into()
}

fn polygon_face(pts: &[Pnt]) -> Shape {
    let mut mw = MakeWire::new();
    for i in 0..pts.len() {
        let e = MakeEdge::from_points(&pts[i], &pts[(i + 1) % pts.len()])
            .unwrap()
            .edge()
            .unwrap()
            .clone();
        mw.add_edge(&e).unwrap();
    }
    let w = mw.wire().unwrap().clone();
    let pln = Arc::new(Surface::Plane(Plane::new(Ax3::from_pnt_dir(
        pts[0],
        Dir::DZ,
    ))));
    MakeFace::surface_wire(&pln, &w, true)
        .unwrap()
        .face_result()
        .unwrap()
        .clone()
        .into()
}

#[test]
fn diamond_plug_square_bore() {
    let r = 1.5;
    let stock = box_corners(Pnt::new(-2.0, -2.0, 0.0), Pnt::new(2.0, 2.0, 1.0));
    let bore = box_corners(Pnt::new(-1.0, -1.0, -1.0), Pnt::new(1.0, 1.0, 2.0));
    let cut_op = Cut::new(stock, bore);
    assert!(cut_op.is_done());
    let holed = cut_op.shape().clone();

    let diamond = polygon_face(&[
        Pnt::new(r, 0.0, 0.0),
        Pnt::new(0.0, r, 0.0),
        Pnt::new(-r, 0.0, 0.0),
        Pnt::new(0.0, -r, 0.0),
    ]);
    let plug = MakePrism::new(&diamond, &Vec3::new(0.0, 0.0, 1.0), false, true)
        .unwrap()
        .shape;

    let fuse_op = Fuse::new(holed, plug);
    assert!(fuse_op.is_done());
    let res = fuse_op.shape();

    let vol = volume_properties(res, false, false).unwrap().mass();
    let area = surface_properties(res, false).unwrap().mass();
    let exp_vol = 15.5;
    let exp_area = 53.82842712474619;

    assert!(
        (vol - exp_vol).abs() < 1e-6,
        "diamond_plug_square_bore vol {vol} vs {exp_vol}"
    );
    assert!(
        (area - exp_area).abs() < 1e-6,
        "diamond_plug_square_bore area {area} vs {exp_area}"
    );

    let ana = Analyzer::new(res, true).unwrap();
    assert!(
        ana.is_valid_shape().unwrap(),
        "diamond_plug_square_bore result failed BRepCheck"
    );
}

#[test]
#[ignore]
fn scale_plate_drilled_benchmark() {
    let n: usize = std::env::var("HOLE_GRID")
        .ok()
        .and_then(|s| s.parse().ok())
        .unwrap_or(100);
    let side = 4.0 * n as f64;
    let t0 = Instant::now();
    let plate = box_corners(Pnt::new(0.0, 0.0, 0.0), Pnt::new(side, side, 2.0));
    let mut drills = Vec::with_capacity(n * n);
    for i in 0..n {
        for j in 0..n {
            let axis = Ax2::from_pnt_dir(
                Pnt::new(2.0 + 4.0 * i as f64, 2.0 + 4.0 * j as f64, -1.0),
                Dir::DZ,
            );
            drills.push(
                MakeOneAxis::cylinder_axes(axis, 1.5, 4.0)
                    .solid()
                    .unwrap()
                    .into(),
            );
        }
    }
    let t1 = Instant::now();
    let mut cut_op = Cut::empty();
    cut_op.inner_mut().set_arguments(vec![plate]);
    cut_op.inner_mut().set_tools(drills);
    cut_op.inner_mut().set_run_parallel(true);
    cut_op.build();
    let t2 = Instant::now();
    assert!(cut_op.is_done());
    let vol = volume_properties(cut_op.shape(), false, false)
        .unwrap()
        .mass();
    let exp_vol = side * side * 2.0 - (n * n) as f64 * std::f64::consts::PI * 1.5 * 1.5 * 2.0;
    println!(
        "grid {n}x{n} ({} holes): build={:.3}s cut={:.3}s vol={vol:.4} exp={exp_vol:.4}",
        n * n,
        (t1 - t0).as_secs_f64(),
        (t2 - t1).as_secs_f64()
    );
    assert!((vol - exp_vol).abs() < 1e-1);
}

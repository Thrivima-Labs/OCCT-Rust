//! A slot cut by one slide and turned by a second leaves the Boolean's section edge dangling
//! inside a face (INTERNAL) at the turn. The STEP written for it holds only the face bounds, every
//! edge used by two faces, and reads back a closed, valid solid of the same volume. (The internal
//! edges were written as bound edges: read back, the shell did not close.)

use occt_bop::Fuse;
use occt_gp::{Ax2, Dir, Pnt, Vec3};
use occt_prim::api::{MakeBox, MakeOneAxis};
use occt_solidsweep::{sweep_cut, Motion};
use occt_topo::top_exp::Explorer;
use occt_topo::{Orientation, Shape, ShapeEnum};

fn fuse(a: Shape, b: Shape) -> Shape {
    let mut f = Fuse::new(a, b);
    f.build();
    assert!(f.is_done() && !f.has_errors());
    f.shape().clone()
}

fn closed_and_valid(s: &Shape) -> bool {
    let mut ex = Explorer::find(s, ShapeEnum::Shell);
    let mut n = 0;
    while ex.more() {
        if !occt_topo::brep::tool::is_closed(ex.current()) {
            return false;
        }
        n += 1;
        ex.next();
    }
    n > 0
        && occt_check::Analyzer::new(s, true)
            .unwrap()
            .is_valid_shape()
            .unwrap()
}

fn volume(s: &Shape) -> f64 {
    occt_gprop::volume_properties_eps(s, 1e-9, false, false)
        .unwrap()
        .0
        .mass()
}

/// A bull-nose mill (radius 2, corner 0.5) standing at `x`, `y`.
fn bull_nose(x: f64, y: f64) -> Shape {
    let (r, corner, z0, h) = (2.0, 0.5, -1.5, 6.5);
    let at = |z: f64| Ax2::from_pnt_dir(Pnt::new(x, y, z), Dir::DZ);
    let shank = MakeOneAxis::cylinder_axes(at(z0 + corner), r, h - corner)
        .solid()
        .unwrap()
        .into_shape();
    let end = MakeOneAxis::cylinder_axes(at(z0), r - corner, corner)
        .solid()
        .unwrap()
        .into_shape();
    let round = MakeOneAxis::torus_axes(at(z0 + corner), r - corner, corner)
        .solid()
        .unwrap()
        .into_shape();
    fuse(fuse(shank, end), round)
}

#[test]
fn a_slot_with_a_corner_round_trips_through_step() {
    let block = MakeBox::from_corners(&Pnt::new(-10.0, -10.0, -10.0), &Pnt::new(40.0, 40.0, 0.0))
        .solid()
        .unwrap()
        .into_shape();
    let one = sweep_cut(
        &block,
        &bull_nose(0.0, 0.0),
        &Motion::slide(Vec3::new(20.0, 0.0, 0.0)),
        0.0,
        1.0,
    )
    .unwrap();
    let two = sweep_cut(
        &one,
        &bull_nose(20.0, 0.0),
        &Motion::slide(Vec3::new(0.0, 10.0, 0.0)),
        0.0,
        1.0,
    )
    .unwrap();
    let mut internal = 0;
    let mut ex = Explorer::find(&two, ShapeEnum::Edge);
    while ex.more() {
        if matches!(
            ex.current().orientation(),
            Orientation::Internal | Orientation::External
        ) {
            internal += 1;
        }
        ex.next();
    }
    assert!(internal > 0, "the case is meant to carry an internal edge");
    assert!(closed_and_valid(&two));

    let step = occt_io::write_step(&two, "slot with a corner").unwrap();
    let back = occt_io::read_step(step.as_bytes()).unwrap();
    assert!(closed_and_valid(&back.shape), "the solid read back");
    let (v0, v1) = (volume(&two), volume(&back.shape));
    eprintln!("slot with a corner: {v0:.9} written, {v1:.9} read back");
    assert!((v0 - v1).abs() <= 1e-7 * v0, "{v0} written, {v1} read back");
}

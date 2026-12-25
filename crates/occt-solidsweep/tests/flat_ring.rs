//! A ring lying flat (a torus whose axis is parallel to the turn's) swung partway into a ring
//! sector: brep-bench's flat-ring-swung-partway-into-ring-sector, 70.5860824791 by three other
//! kernels.
//!
//! - The ring turned into place has its meridian seam on its contour (the seam edge is a contact
//!   edge, closed on itself). Its range written to 15 figures (2π read back 4 ulps long) made
//!   the distance from a point to that edge come out as the distance to its vertex, so points
//!   of the contour on the seam were taken for the face's own, and a stray contact curve broke
//!   the shadow's boundary. The range is swept at 2π and a few ulps either side.
//! - The ring built in place has its seam off the contour. A path probing just under its top
//!   circle crosses the tube twice 1.3e-5 apart; the intersector's copy of one crossing stood
//!   7.7e-6 from the exact one, three crossings where there are two, and the layered route was
//!   refused ("grazes the tool wherever it is probed").

use occt_gp::{Ax1, Ax2, Dir, Pnt, Trsf};
use occt_prim::api::MakeOneAxis;
use occt_solidsweep::{sweep_cut, Motion};
use occt_topo::top_exp::Explorer;
use occt_topo::{Edge, Shape, ShapeEnum};

const BOARD: f64 = 70.5860824791;

fn sector() -> Shape {
    let at = |z: f64| Ax2::from_pnt_dir(Pnt::new(0.0, 0.0, z), Dir::DZ);
    let outer = MakeOneAxis::cylinder_axes_angle(at(-1.0), 12.0, 2.0, 60f64.to_radians())
        .unwrap()
        .solid()
        .unwrap()
        .into_shape();
    let inner = MakeOneAxis::cylinder_axes(at(-2.0), 8.0, 4.0)
        .solid()
        .unwrap()
        .into_shape();
    let mut op = occt_bop::Cut::new(outer, inner);
    op.build();
    assert!(op.is_done() && !op.has_errors());
    op.shape().clone()
}

fn swing(tool: &Shape) -> f64 {
    let axis = Ax1::new(Pnt::new(0.0, 0.0, 0.0), Dir::DZ);
    let cut = sweep_cut(
        &sector(),
        tool,
        &Motion::turn(axis),
        0.0,
        170f64.to_radians(),
    )
    .unwrap();
    occt_gprop::volume_properties_eps(&cut, 1e-9, false, false)
        .unwrap()
        .0
        .mass()
}

fn check(v: f64, what: &str) {
    eprintln!("flat ring ({what}): {v:.10} against {BOARD}");
    assert!(
        (v - BOARD).abs() <= 1e-7 * BOARD,
        "{what}: {v} against {BOARD}"
    );
}

#[test]
fn a_ring_turned_into_place_whatever_its_seams_range_rounds_to() {
    let ring = MakeOneAxis::torus_axes(
        Ax2::from_pnt_dir(Pnt::new(10.0, 0.0, 0.0), Dir::DZ),
        1.0,
        0.4,
    )
    .solid()
    .unwrap()
    .into_shape();
    let mut t = Trsf::new();
    t.set_rotation(
        &Ax1::new(Pnt::new(0.0, 0.0, 0.0), Dir::DZ),
        (-140f64).to_radians(),
    );
    let turned = occt_brepbuilder2::modifier::Transform::new(&ring, &t, true)
        .unwrap()
        .shape()
        .unwrap()
        .clone();
    // 2π and a few ulps either side of it (written to 15 figures, 2π reads back 4 ulps long)
    let two_pi = 2.0 * std::f64::consts::PI;
    for k in [0i64, 1, -1, 4, -4, 5] {
        let last = f64::from_bits((two_pi.to_bits() as i64 + k) as u64);
        let tool = occt_brepbuilder2::modifier::Transform::new(&turned, &Trsf::new(), true)
            .unwrap()
            .shape()
            .unwrap()
            .clone();
        let mut ex = Explorer::find(&tool, ShapeEnum::Edge);
        while ex.more() {
            let e = Edge::from_shape_unchecked(ex.current().clone());
            occt_topo::topods::Builder
                .range(&e, 0.0, last, false)
                .unwrap();
            ex.next();
        }
        check(swing(&tool), &format!("seam range 2π {k:+} ulps"));
    }
}

#[test]
fn a_ring_built_in_place_with_its_seam_off_the_contour() {
    let a = (-140f64).to_radians();
    let at = Ax2::from_pnt_dir(Pnt::new(10.0 * a.cos(), 10.0 * a.sin(), 0.0), Dir::DZ);
    let tool = MakeOneAxis::torus_axes(at, 1.0, 0.4)
        .solid()
        .unwrap()
        .into_shape();
    check(swing(&tool), "seam off the contour");
}

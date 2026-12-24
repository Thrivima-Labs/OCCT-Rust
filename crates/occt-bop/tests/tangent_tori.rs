//! A bull-nose cutter plunged beside the groove another one left: the plunge's flat end touches
//! the groove's floor at one point, and the two corner tori share a tube circle through it. The
//! walk along the tori's intersection runs into a face edge short of that point, and the
//! sections left the faces split wrong: OCCT 8.0.2 itself gives a Common of 0 when the point
//! is where both cutters' seams meet (see docs/STATUS.md, "Deliberate departures").

use occt_bop::{Common, Cut};
use occt_brepbuilder::{MakeEdge, MakeFace, MakeWire};
use occt_brepbuilder2::modifier::Transform;
use occt_check::Analyzer;
use occt_geom::{Circle, Curve, Plane, Surface};
use occt_gp::{Ax1, Ax2, Ax3, Dir, Pnt, Trsf, Vec3};
use occt_gprop::volume_properties_eps;
use occt_prim::api::MakeOneAxis;
use occt_prim::revol::MakeRevol;
use occt_topo::{Edge, Shape};
use std::f64::consts::TAU;
use std::sync::Arc;

enum Seg {
    Line((f64, f64), (f64, f64)),
    /// From `s` to `e` anticlockwise in the (r, z) plane about `c`.
    Arc {
        c: (f64, f64),
        s: (f64, f64),
        e: (f64, f64),
    },
}

/// The solid swept by a closed (r, z) profile turning once about the z axis, moved to (x0, y0).
fn revolved(segs: &[Seg], x0: f64, y0: f64) -> Shape {
    let ny = Dir::new(0.0, -1.0, 0.0).unwrap();
    let mut edges: Vec<Edge> = Vec::new();
    for sg in segs {
        let e = match *sg {
            Seg::Line((r0, z0), (r1, z1)) => {
                MakeEdge::from_points(&Pnt::new(r0, 0.0, z0), &Pnt::new(r1, 0.0, z1)).unwrap()
            }
            Seg::Arc {
                c: (rc, zc),
                s: (r0, z0),
                e: (r1, z1),
            } => {
                let ax = Ax2::new(Pnt::new(rc, 0.0, zc), ny, Dir::DX).unwrap();
                let a0 = (z0 - zc).atan2(r0 - rc).rem_euclid(TAU);
                let mut a1 = (z1 - zc).atan2(r1 - rc).rem_euclid(TAU);
                if a1 <= a0 {
                    a1 += TAU;
                }
                let circle = Circle::new(ax, (r0 - rc).hypot(z0 - zc)).unwrap();
                MakeEdge::curve_params(&Arc::new(Curve::Circle(circle)), a0, a1).unwrap()
            }
        };
        edges.push(e.edge().unwrap().clone());
    }
    let wire = MakeWire::from_edges(&edges).unwrap();
    let plane = Arc::new(Surface::Plane(Plane::new(
        Ax3::new(Pnt::new(0.0, 0.0, 0.0), ny, Dir::DX).unwrap(),
    )));
    let face = MakeFace::surface_wire(&plane, wire.wire().unwrap(), true).unwrap();
    let axis = Ax1::new(Pnt::new(0.0, 0.0, 0.0), Dir::DZ);
    let mut s = MakeRevol::new(face.face_result().unwrap().as_shape(), &axis, TAU, true)
        .unwrap()
        .shape()
        .clone();
    if volume(&s) < 0.0 {
        s = s.reversed();
    }
    let mut t = Trsf::default();
    t.set_translation(&Vec3::new(x0, y0, 0.0));
    Transform::new(&s, &t, true)
        .unwrap()
        .shape()
        .unwrap()
        .clone()
}

/// A bull-nose cutter of radius `r` with corners rounded to `c`, its tip at (x0, y0, z).
fn plunge(r: f64, c: f64, x0: f64, y0: f64, z: f64) -> Shape {
    let f = r - c;
    revolved(
        &[
            Seg::Line((0.0, z), (f, z)),
            Seg::Arc {
                c: (f, z + c),
                s: (f, z),
                e: (r, z + c),
            },
            Seg::Line((r, z + c), (r, z + 40.0)),
            Seg::Line((r, z + 40.0), (0.0, z + 40.0)),
            Seg::Line((0.0, z + 40.0), (0.0, z)),
        ],
        x0,
        y0,
    )
}

/// The groove the same cutter cuts turning once about the z axis at radius `rr`.
fn groove(r: f64, c: f64, rr: f64, z: f64) -> Shape {
    let f = r - c;
    revolved(
        &[
            Seg::Line((rr - f, z), (rr + f, z)),
            Seg::Arc {
                c: (rr + f, z + c),
                s: (rr + f, z),
                e: (rr + r, z + c),
            },
            Seg::Line((rr + r, z + c), (rr + r, z + 40.0)),
            Seg::Line((rr + r, z + 40.0), (rr - r, z + 40.0)),
            Seg::Line((rr - r, z + 40.0), (rr - r, z + c)),
            Seg::Arc {
                c: (rr - f, z + c),
                s: (rr - r, z + c),
                e: (rr - f, z),
            },
        ],
        0.0,
        0.0,
    )
}

fn volume(s: &Shape) -> f64 {
    volume_properties_eps(s, 1e-9, false, false)
        .unwrap()
        .0
        .mass()
}

fn is_valid(s: &Shape) -> bool {
    Analyzer::new(s, true)
        .and_then(|a| a.is_valid_shape())
        .or_else(|_| Analyzer::new(s, false).and_then(|a| a.is_valid_shape()))
        .unwrap()
}

/// Cuts the groove at radius `rr` into a round block, plunges beside it where the two touch
/// (at angle `at` round the z axis), and checks Common and Cut: valid, `common` in volume, and
/// summing to the block.
fn check(r: f64, c: f64, rr: f64, at: f64, common: f64) {
    let f = r - c;
    let x0 = rr - 2.0 * f;
    let blank = MakeOneAxis::cylinder(50.0, 45.0)
        .solid()
        .unwrap()
        .as_shape()
        .clone();
    let block = Cut::new(blank, groove(r, c, rr, 41.0)).shape().clone();
    let tool = plunge(r, c, x0 * at.cos(), x0 * at.sin(), 41.0);
    let both = Common::new(block.clone(), tool.clone()).shape().clone();
    let rest = Cut::new(block.clone(), tool).shape().clone();
    assert!(is_valid(&both), "Common invalid ({r}, {c}, {rr}, {at})");
    assert!(is_valid(&rest), "Cut invalid ({r}, {c}, {rr}, {at})");
    let (vb, vc, vr) = (volume(&block), volume(&both), volume(&rest));
    assert!(
        (vc - common).abs() <= 1e-6 * common,
        "Common {vc}, not {common} ({r}, {c}, {rr}, {at})"
    );
    assert!(
        (vc + vr - vb).abs() <= 1e-9 * vb,
        "Common {vc} + Cut {vr} != block {vb} ({r}, {c}, {rr}, {at})"
    );
}

// The volumes are the integrals of the height between the plunge's end and the block's floor
// over the plunge's disc, by adaptive quadrature split where either surface changes.

#[test]
fn tangent_tori_where_both_seams_meet() {
    check(8.0, 2.0, 21.0, 0.0, 590.038_409_243_432_2);
}

#[test]
fn tangent_tori_off_the_seams() {
    check(8.0, 2.0, 21.0, 0.5, 590.038_409_243_432_2);
    check(8.0, 2.0, 21.0, 3.0, 590.038_409_243_432_2);
}

#[test]
fn tangent_tori_other_sizes() {
    check(5.0, 1.5, 17.0, 0.0, 218.309_407_306_366_5);
    check(5.0, 1.5, 17.0, 2.0, 218.309_407_306_366_5);
}

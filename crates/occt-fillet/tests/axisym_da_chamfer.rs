//! Distance-angle chamfers on solids of revolution, built by the exact axisymmetric chamfer.
//!
//! Regressions for two faults that sent these chamfers to the general builder (which refused them
//! or built a wrong solid):
//!
//! - fixed tolerances (1e-3 to chain the meridian, 1e-6 on parameters and angles, 1e-9 on volume)
//!   that a solid a ten-thousandth the size, a needle-thin sector or a chamfer within a millionth
//!   of a degree of its limits fell foul of;
//! - outward normals read off an elementary surface's main direction alone, so a face whose frame
//!   is left-handed (as a revolution builds for some meridian segments) was turned the wrong way
//!   and its meridian segment reversed.
//!
//! Each solid is checked against its exact volume from the meridian: V = π∮ρ² dz around it.

use std::f64::consts::{PI, TAU};
use std::sync::Arc;

use occt_brepbuilder::{MakeEdge, MakeFace, MakeWire};
use occt_check::Analyzer;
use occt_fillet::MakeChamfer;
use occt_geom::{Circle, Curve, GeomCurve, Plane, Surface};
use occt_gp::{Ax1, Ax2, Ax3, Dir, Pnt};
use occt_gprop::brep_gprop;
use occt_prim::revol::MakeRevol;
use occt_topo::brep::tool as brep_tool;
use occt_topo::top_exp;
use occt_topo::topods::{edge as to_edge, face as to_face};
use occt_topo::{Edge, Face, IndexedMapOfShape, Shape, ShapeEnum};

/// A meridian segment in the (ρ, z) half plane: a line, or an arc of the circle about (0, zc).
enum Seg {
    Line((f64, f64), (f64, f64)),
    Arc((f64, f64), (f64, f64), f64),
}

/// The volume the closed meridian turns out, by Green's theorem: π∮ρ² dz, counter-clockwise.
fn meridian_volume(segs: &[Seg]) -> f64 {
    let mut v = 0.0;
    for s in segs {
        match *s {
            Seg::Line((r0, z0), (r1, z1)) => v += (z1 - z0) * (r0 * r0 + r0 * r1 + r1 * r1) / 3.0,
            Seg::Arc((r0, z0), (r1, z1), zc) => {
                let rad = r0.hypot(z0 - zc);
                let (t0, t1) = ((z0 - zc).atan2(r0), (z1 - zc).atan2(r1));
                let f = |t: f64| t.sin() - t.sin().powi(3) / 3.0;
                v += rad.powi(3) * (f(t1) - f(t0));
            }
        }
    }
    PI * v.abs()
}

/// The solid the meridian turns out about the z axis (the meridian drawn in the xz plane).
fn revolved(segs: &[Seg]) -> Shape {
    let neg_y = Dir::new(0.0, -1.0, 0.0).unwrap();
    let edges: Vec<Edge> = segs
        .iter()
        .map(|s| match *s {
            Seg::Line((r0, z0), (r1, z1)) => {
                MakeEdge::from_points(&Pnt::new(r0, 0.0, z0), &Pnt::new(r1, 0.0, z1))
                    .unwrap()
                    .edge()
                    .unwrap()
                    .clone()
            }
            Seg::Arc((r0, z0), (r1, z1), zc) => {
                // Parametrised counter-clockwise in (ρ, z): about −y, x along ρ. A clockwise arc
                // is built the other way and used reversed.
                let ax = Ax2::new(Pnt::new(0.0, 0.0, zc), neg_y, Dir::DX).unwrap();
                let circle = Arc::new(Curve::Circle(Circle::new(ax, r0.hypot(z0 - zc)).unwrap()));
                let (t0, t1) = ((z0 - zc).atan2(r0), (z1 - zc).atan2(r1));
                let e = MakeEdge::curve_params(&circle, t0.min(t1), t0.max(t1))
                    .unwrap()
                    .edge()
                    .unwrap()
                    .clone();
                if t1 > t0 {
                    e
                } else {
                    to_edge(&e.as_shape().reversed()).unwrap()
                }
            }
        })
        .collect();
    let wire = MakeWire::from_edges(&edges).unwrap();
    let plane = Arc::new(Surface::Plane(Plane::new(
        Ax3::new(Pnt::new(0.0, 0.0, 0.0), neg_y, Dir::DX).unwrap(),
    )));
    let face = MakeFace::surface_wire(&plane, wire.wire().unwrap(), true).unwrap();
    let axis = Ax1::new(Pnt::new(0.0, 0.0, 0.0), Dir::DZ);
    let s = MakeRevol::new(face.face_result().unwrap().as_shape(), &axis, TAU, true)
        .unwrap()
        .shape()
        .clone();
    if volume(&s) < 0.0 {
        s.reversed()
    } else {
        s
    }
}

fn volume(s: &Shape) -> f64 {
    brep_gprop::volume_properties(s, false, false)
        .unwrap()
        .mass()
}

fn all_edges(s: &Shape) -> Vec<Edge> {
    let mut map = IndexedMapOfShape::new();
    top_exp::map_shapes(s, ShapeEnum::Edge, &mut map);
    (1..=map.extent())
        .filter_map(|i| to_edge(map.find_key(i)).ok())
        .filter(|e| !brep_tool::degenerated(e))
        .collect()
}

fn all_faces(s: &Shape) -> Vec<Face> {
    let mut map = IndexedMapOfShape::new();
    top_exp::map_shapes(s, ShapeEnum::Face, &mut map);
    (1..=map.extent())
        .filter_map(|i| to_face(map.find_key(i)).ok())
        .collect()
}

/// The circular edge of radius `r` at height `z`, and the face along it that is not a sphere.
fn rim(s: &Shape, r: f64, z: f64) -> (Edge, Face) {
    let tol = 1e-9 * r.max(z.abs());
    let edge = all_edges(s)
        .into_iter()
        .find(|e| {
            let (c, loc, f, l) = brep_tool::curve(e);
            let Some(c) = c else { return false };
            let Ok(q) = c.value(0.5 * (f + l)) else {
                return false;
            };
            let q = q.transformed(loc.transformation());
            (q.z() - z).abs() <= tol && (q.x().hypot(q.y()) - r).abs() <= tol
        })
        .expect("no rim edge");
    let face = all_faces(s)
        .into_iter()
        .filter(|f| {
            all_edges(f.as_shape())
                .iter()
                .any(|e| e.as_shape().is_same(edge.as_shape()))
        })
        .find(|f| !matches!(brep_tool::surface(f).0.as_deref(), Some(Surface::Sphere(_))))
        .expect("no reference face");
    (edge, face)
}

fn chamfer_da(s: &Shape, edge: &Edge, face: &Face, d: f64, angle: f64) -> Shape {
    let mut mk = MakeChamfer::new(s.clone());
    mk.add_da(d, angle, edge, face);
    mk.build();
    assert!(mk.is_done(), "chamfer failed: {:?}", mk.last_error());
    mk.shape().unwrap().clone()
}

fn assert_solid(label: &str, s: &Shape, expected: f64) {
    let ana =
        Analyzer::new(s, true).unwrap_or_else(|e| panic!("{label}: Analyzer::new failed: {e}"));
    if !ana.is_valid(s).unwrap() {
        let mut details = Vec::new();
        for i in 1..=ana.extent() {
            if let Some(r) = ana.result_at(i) {
                for st in r.status() {
                    if *st != occt_check::Status::NoError {
                        let msg = format!("{:?}:{:?}", ana.find_key(i).shape_type(), st);
                        if !details.contains(&msg) {
                            details.push(msg);
                        }
                    }
                }
            }
        }
        panic!("{label}: invalid shape: {details:?}");
    }
    let v = volume(s);
    let rel = (v - expected).abs() / expected;
    assert!(
        rel < 1e-9,
        "{label}: volume {v:e}, expected {expected:e} (rel {rel:e})"
    );
}

/// The spherical sector of radius `r` and half angle `alpha`, its rim chamfered `d` down its cone
/// at `theta` to it, turned into the sector: built, and its exact volume.
fn chamfered_sector(r: f64, alpha: f64, d: f64, theta: f64) -> (Shape, f64) {
    let rim_pt = (r * alpha.sin(), r * alpha.cos());
    let sector = revolved(&[
        Seg::Line((0.0, 0.0), rim_pt),
        Seg::Arc(rim_pt, (0.0, r), 0.0),
        Seg::Line((0.0, r), (0.0, 0.0)),
    ]);
    let (edge, face) = rim(&sector, rim_pt.0, rim_pt.1);
    let solid = chamfer_da(&sector, &edge, &face, d, theta);

    let b = r - d;
    let p = (b * alpha.sin(), b * alpha.cos());
    // The angle at the origin of the triangle origin–P–Q, whose angle at P is π − θ.
    let gamma = theta - (b * theta.sin() / r).asin();
    let beta = alpha - gamma;
    let q = (r * beta.sin(), r * beta.cos());
    let exact = meridian_volume(&[
        Seg::Line((0.0, 0.0), p),
        Seg::Line(p, q),
        Seg::Arc(q, (0.0, r), 0.0),
        Seg::Line((0.0, r), (0.0, 0.0)),
    ]);
    (solid, exact)
}

#[test]
fn sector_rim_distance_angle_exact() {
    let alpha = 0.6_f64.acos();
    let (s, v) = chamfered_sector(5.0, alpha, 1.0, PI / 4.0);
    assert_solid("sector", &s, v);
}

#[test]
fn sector_rim_a_ten_thousandth_the_size() {
    let alpha = 0.8_f64.acos();
    let (s, v) = chamfered_sector(1e-4, alpha, 4e-5, PI / 4.0);
    assert_solid("tiny sector", &s, v);
}

#[test]
fn needle_sector_rim() {
    // A sector a millionth of a right angle wide, the chamfer at half its width.
    let alpha = 1e-6 * PI / 2.0;
    let (s, v) = chamfered_sector(5.0, alpha, 2.0, alpha * 0.5);
    assert_solid("needle sector", &s, v);
}

#[test]
fn chamfer_angle_at_its_limits() {
    let alpha = 0.8_f64.acos();
    let (r, d) = (5.0, 2.0);
    let b = r - d;
    // The steepest chamfer that still meets the ball short of the pole; tried a millionth of
    // that range from either end.
    let limit = alpha + (b * alpha.sin()).atan2(r - b * alpha.cos());
    for theta in [1e-6 * limit, (1.0 - 1e-6) * limit] {
        let (s, v) = chamfered_sector(r, alpha, d, theta);
        assert_solid(&format!("theta {theta}"), &s, v);
    }
}

#[test]
fn concave_ball_in_conical_seat() {
    // A plate hollowed above the cone z = 1 + ρ/2, the ball of radius 5 about the origin standing
    // in it; the concave edge (ρ 4, z 3) is chamfered 1 up the seat's cone at 45°, filling the
    // groove. The revolution gives the seat's cone a left-handed frame.
    let solid = revolved(&[
        Seg::Line((0.0, -6.0), (8.0, -6.0)),
        Seg::Line((8.0, -6.0), (8.0, 5.0)),
        Seg::Line((8.0, 5.0), (4.0, 3.0)),
        Seg::Arc((4.0, 3.0), (0.0, 5.0), 0.0),
        Seg::Line((0.0, 5.0), (0.0, -6.0)),
    ]);
    let (edge, face) = rim(&solid, 4.0, 3.0);
    let theta = PI / 4.0;
    let chamfered = chamfer_da(&solid, &edge, &face, 1.0, theta);

    let up = (2.0 / 5f64.sqrt(), 1.0 / 5f64.sqrt());
    let p = (4.0 + up.0, 3.0 + up.1);
    // From P back toward the edge, turned up by θ toward the ball.
    let (vx, vz) = (-up.0, -up.1);
    let w = (
        vx * theta.cos() + vz * theta.sin(),
        -vx * theta.sin() + vz * theta.cos(),
    );
    let pw = p.0 * w.0 + p.1 * w.1;
    let s = -pw - (pw * pw - (p.0 * p.0 + p.1 * p.1 - 25.0)).sqrt();
    let q = (p.0 + s * w.0, p.1 + s * w.1);
    let exact = meridian_volume(&[
        Seg::Line((0.0, -6.0), (8.0, -6.0)),
        Seg::Line((8.0, -6.0), (8.0, 5.0)),
        Seg::Line((8.0, 5.0), p),
        Seg::Line(p, q),
        Seg::Arc(q, (0.0, 5.0), 0.0),
        Seg::Line((0.0, 5.0), (0.0, -6.0)),
    ]);
    assert_solid("ball in seat", &chamfered, exact);
}

fn chamfer_two_dist(s: &Shape, edge: &Edge, face: &Face, on_face: f64, other: f64) -> Shape {
    let mut mk = MakeChamfer::new(s.clone());
    mk.add_two_dist(on_face, other, edge, face);
    mk.build();
    assert!(mk.is_done(), "chamfer failed: {:?}", mk.last_error());
    mk.shape().unwrap().clone()
}

#[test]
fn chamfer_across_a_whole_flat_face() {
    // A hemisphere's rim chamfered 5 in on its flat face, the whole way to the centre, and 1 on
    // the ball: the flat face is gone and the chamfer is the cone from the origin.
    let hemisphere = revolved(&[
        Seg::Line((0.0, 0.0), (5.0, 0.0)),
        Seg::Arc((5.0, 0.0), (0.0, 5.0), 0.0),
        Seg::Line((0.0, 5.0), (0.0, 0.0)),
    ]);
    let (edge, face) = rim(&hemisphere, 5.0, 0.0);
    let solid = chamfer_two_dist(&hemisphere, &edge, &face, 5.0, 1.0);
    let delta = 2.0 * (0.1_f64).asin();
    let q = (5.0 * delta.cos(), 5.0 * delta.sin());
    let exact = meridian_volume(&[
        Seg::Line((0.0, 0.0), q),
        Seg::Arc(q, (0.0, 5.0), 0.0),
        Seg::Line((0.0, 5.0), (0.0, 0.0)),
    ]);
    assert_solid("hemisphere to its centre", &solid, exact);
}

#[test]
fn chamfer_down_a_whole_bore() {
    // A ball bored through by a hole of radius 2, its upper rim chamfered down the bore's whole
    // length and 1 on the ball: the bore is gone and the chamfer runs from the lower rim.
    let z = 21.0_f64.sqrt();
    let bored = revolved(&[
        Seg::Line((2.0, -z), (2.0, z)),
        Seg::Arc((2.0, z), (2.0, -z), 0.0),
    ]);
    assert_solid(
        "bored ball",
        &bored,
        meridian_volume(&[
            Seg::Line((2.0, -z), (2.0, z)),
            Seg::Arc((2.0, z), (2.0, -z), 0.0),
        ]),
    );
    let (edge, face) = rim(&bored, 2.0, z);
    let solid = chamfer_two_dist(&bored, &edge, &face, 2.0 * z, 1.0);
    let phi = z.atan2(2.0) - 2.0 * (0.1_f64).asin();
    let q = (5.0 * phi.cos(), 5.0 * phi.sin());
    let exact = meridian_volume(&[Seg::Line((2.0, -z), q), Seg::Arc(q, (2.0, -z), 0.0)]);
    assert_solid("bored ball through its bore", &solid, exact);
}

#[test]
fn distance_angle_chamfer_to_the_pole() {
    // The chamfer angle at its limit: the bevel meets the ball at its pole, so the spherical cap
    // is gone and the solid is two cones.
    let alpha = 0.8_f64.acos();
    let (r, d) = (5.0, 2.0);
    let b = r - d;
    let limit = alpha + (b * alpha.sin()).atan2(r - b * alpha.cos());
    let rim_pt = (r * alpha.sin(), r * alpha.cos());
    let sector = revolved(&[
        Seg::Line((0.0, 0.0), rim_pt),
        Seg::Arc(rim_pt, (0.0, r), 0.0),
        Seg::Line((0.0, r), (0.0, 0.0)),
    ]);
    let (edge, face) = rim(&sector, rim_pt.0, rim_pt.1);
    let solid = chamfer_da(&sector, &edge, &face, d, limit);
    let p = (b * alpha.sin(), b * alpha.cos());
    let exact = meridian_volume(&[
        Seg::Line((0.0, 0.0), p),
        Seg::Line(p, (0.0, r)),
        Seg::Line((0.0, r), (0.0, 0.0)),
    ]);
    assert_solid("sector chamfered to its pole", &solid, exact);
}

#[test]
fn sphere_zones_on_either_side_of_the_equator() {
    // A ball of radius 5 between two planes, its upper rim chamfered 0.5 and 0.5: the zone left
    // between two circles reaches below the equator in two of them (where the seam's parameters
    // once ran 2π off its pcurves').
    for (z0, z1) in [(1.0, 4.0), (-2.0, 4.0), (-4.0, -1.0)] {
        let (r0, r1) = ((25.0_f64 - z0 * z0).sqrt(), (25.0_f64 - z1 * z1).sqrt());
        let zone = revolved(&[
            Seg::Line((0.0, z0), (r0, z0)),
            Seg::Arc((r0, z0), (r1, z1), 0.0),
            Seg::Line((r1, z1), (0.0, z1)),
            Seg::Line((0.0, z1), (0.0, z0)),
        ]);
        let (edge, face) = rim(&zone, r1, z1);
        let solid = chamfer_two_dist(&zone, &edge, &face, 0.5, 0.5);
        let phi = z1.atan2(r1) - 2.0 * (0.05_f64).asin();
        let q = (5.0 * phi.cos(), 5.0 * phi.sin());
        let p = (r1 - 0.5, z1);
        let exact = meridian_volume(&[
            Seg::Line((0.0, z0), (r0, z0)),
            Seg::Arc((r0, z0), q, 0.0),
            Seg::Line(q, p),
            Seg::Line(p, (0.0, z1)),
            Seg::Line((0.0, z1), (0.0, z0)),
        ]);
        assert_solid(&format!("zone {z0}..{z1}"), &solid, exact);
    }
}

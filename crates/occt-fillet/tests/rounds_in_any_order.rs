// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! The same rounds made in another order give the same part.

use std::f64::consts::PI;

use occt_bop::{Common, Cut};
use occt_check::Analyzer;
use occt_fillet::{FilletShape, MakeFillet};
use occt_gp::{Ax2, Dir, Pnt};
use occt_gprop::brep_gprop::volume_properties_full;
use occt_prim::api::{MakeBox, MakeOneAxis, MakeWedge};
use occt_geom::GeomCurve;
use occt_topo::brep::tool;
use occt_topo::{Edge, Explorer, Shape, ShapeEnum};

fn block(lo: [f64; 3], hi: [f64; 3]) -> Shape {
    MakeBox::from_corners(&Pnt::new(lo[0], lo[1], lo[2]), &Pnt::new(hi[0], hi[1], hi[2])).solid().unwrap().clone().into_shape()
}

fn volume(s: &Shape) -> f64 {
    assert!(Analyzer::new(s, true).unwrap().is_valid_shape().unwrap(), "not valid");
    volume_properties_full(s, 1e-10, false).unwrap().0.mass()
}

/// The edge that passes the point.
fn edge_at(s: &Shape, [x, y, z]: [f64; 3]) -> Edge {
    let at = Pnt::new(x, y, z);
    let mut all = Explorer::find(s, ShapeEnum::Edge);
    while all.more() {
        let e = Edge::from_shape_unchecked(all.current().clone());
        if let Ok((Some(c), a, b)) = tool::curve_transformed(&e) {
            // Halve the step round the nearest point until it is found.
            let off = |t: f64| c.value(t.clamp(a, b)).unwrap().distance(&at);
            let mut step = (b - a) / 64.;
            let mut t = (0..=64).map(|i| a + f64::from(i) * step).min_by(|s, t| off(*s).total_cmp(&off(*t))).unwrap();
            for _ in 0..60 {
                t = [t - step, t, t + step].into_iter().min_by(|s, t| off(*s).total_cmp(&off(*t))).unwrap();
                step *= 0.6;
            }
            if off(t) < 1e-6 {
                return e;
            }
        }
        all.next();
    }
    panic!("no edge at {x} {y} {z}")
}

fn round(s: &Shape, r: f64, at: &[[f64; 3]]) -> Shape {
    let mut mk = MakeFillet::with_shape(s.clone(), FilletShape::Rational);
    for p in at {
        mk.add_radius(r, &edge_at(s, *p));
    }
    mk.build();
    mk.shape().unwrap_or_else(|_| panic!("radius {r} at {at:?}: {:?}", mk.last_error())).clone()
}

fn same(name: &str, a: f64, b: f64) {
    assert!((a - b).abs() < 1e-8 * b, "{name}: {a} and {b}");
}

/// Two rims first, then the wider upright edge between them, against the upright edge first.
#[test]
fn an_upright_edge_after_the_rims_it_ends_on() {
    for wide in [2.5, 3.0, 4.7] {
        let part = block([0., 0., 0.], [21., 18., 9.]);
        let rims = [[9., 0., 9.], [0., 9., 9.]];
        let after = round(&round(&part, 1.6, &rims), wide, &[[0., 0., 4.]]);
        let before = round(&round(&part, wide, &[[0., 0., 4.]]), 1.6, &rims);
        same("block", volume(&after), volume(&before));
    }
}

/// The same inside a corner of a room.
#[test]
fn an_upright_corner_after_the_floor_it_stands_on() {
    let room = Cut::new(block([-5., -5., -5.], [21., 18., 9.]), block([0., 0., 0.], [30., 30., 12.])).shape().clone();
    let floor = [[9., 0., 0.], [0., 9., 0.]];
    let after = round(&round(&room, 1.6, &floor), 3., &[[0., 0., 6.]]);
    let before = round(&round(&room, 3., &[[0., 0., 6.]]), 1.6, &floor);
    same("room", volume(&after), volume(&before));
}

/// A bar with a round back: its end rounded first, then its long edges with a wider ball that runs
/// over that round and on down the end's upright edges. Where it is only just wider it all but turns on
/// the spot as it comes to the end.
#[test]
fn long_edges_after_the_end_they_run_over() {
    let axis = Ax2::new(Pnt::new(-1., 0., 2.), Dir::DX, Dir::new(0., 0., -1.).unwrap()).unwrap();
    let back = MakeOneAxis::cylinder_axes(axis, 4., 20.).solid().unwrap().clone().into_shape();
    let bar = Common::new(back, block([0., -2., 0.], [16., 2., 9.])).shape().clone();
    let side = 2. + 12f64.sqrt();
    let end = [[16., 0., 6.]];
    let long = [[8., -2., side], [8., 2., side]];
    let upright = [[16., -2., 3.], [16., 2., 3.]];
    for (narrow, wide) in [(0.5, 0.8), (0.5, 1.2), (0.8, 1.6), (0.3, 1.5), (0.8, 0.9), (0.8, 0.805), (0.8, 0.80005), (0.8, 0.800001)] {
        let after = round(&round(&bar, narrow, &end), wide, &long);
        let before = round(&round(&bar, wide, &[long, upright].concat()), narrow, &end);
        same("bar", volume(&after), volume(&before));
    }
    // What the narrow round takes goes over smoothly into what it takes at its own radius.
    let taken = |wide: f64| {
        let rounded = round(&bar, wide, &[long, upright].concat());
        volume(&rounded) - volume(&round(&rounded, 0.8, &end))
    };
    let [a, b, c, d] = [0.803, 0.802, 0.801, 0.800001].map(taken);
    let want = a + 0.002999 / 0.001 * (b - a) + 0.002999 * 0.001999 / 2e-6 * (a - 2. * b + c);
    assert!((d - want).abs() < 1e-7, "{d}, not {want}");
}

/// The rims of a box whose upright edges have rounds of the same radius: at the corners the ball turns
/// on the spot.
#[test]
fn rims_over_corners_of_their_own_radius() {
    let part = block([0., 0., 0.], [20., 20., 8.]);
    let r = 2.;
    let all = [[9., 0., 8.], [9., 20., 8.], [0., 9., 8.], [20., 9., 8.]];
    let up = [[0., 0., 3.], [20., 0., 3.], [0., 20., 3.], [20., 20., 3.]];
    let v = volume(&round(&round(&part, r, &up), r, &all));
    // A slab under a frame of quarter discs, with quarter balls at the corners.
    let flat = 16. * 16. + 4. * 16. * r + PI * r * r;
    let want = flat * (8. - r) + 16. * 16. * r + 4. * 16. * PI * r * r / 4. + 2. / 3. * PI * r * r * r;
    same("boss", v, want);
}

/// The same on a box with leaning walls, against slightly smaller balls, which roll round the corners.
#[test]
fn rims_over_corners_of_their_own_radius_on_leaning_walls() {
    let mut wedge = MakeWedge::new_general(20., 8., 16., 1.5, 1.2, 18.5, 14.8);
    let part = wedge.solid().unwrap().into_shape();
    // The wedge stands along y; its four leaning edges end at y = 8.
    let up = [[0.75, 4., 0.6], [19.25, 4., 0.6], [0.75, 4., 15.4], [19.25, 4., 15.4]];
    let r = 1.5;
    let round_up = round(&part, r, &up);
    let rim = [[10., 8., 1.2]];
    let taken = |r: f64| volume(&round_up) - volume(&round(&round_up, r, &rim));
    // The volume taken grows smoothly up to the corners' own radius, the last one the ball still fits.
    let [a, b, c] = [0.98, 0.96, 0.94].map(|k| taken(k * r));
    let (own, want) = (taken(r), 3. * a - 3. * b + c);
    assert!((own - want).abs() < 1e-4 * want, "{own}, not about {want}");
}

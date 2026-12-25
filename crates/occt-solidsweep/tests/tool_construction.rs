//! The same box built three ways sweeps the same solid: `MakeBox`, a prism of a sketched
//! rectangle (as a sketch and an extrude make it, up from its bottom or down from its top, the
//! side faces' edges listed in whatever order the prism gives them) and six faces sewn, each wire
//! started at a different corner and run either way round. Nothing in the crate may depend on
//! how a tool's wires list or orient their edges.

use occt_brepbuilder::{MakeFace, MakePolygon, MakeSolid};
use occt_geom::{Curve, HCurve, HSurface, Plane, Surface};
use occt_gp::{Ax1, Ax3, Dir, Pnt, Vec3, D};
use occt_gprop::volume_properties_eps;
use occt_solidsweep::{sweep_solid, sweep_solid_general, Motion, PathMotion, PathOrientation};
use occt_topo::top_exp::Explorer;
use occt_topo::{Shape, ShapeEnum, Shell};
use std::f64::consts::PI;
use std::sync::Arc;

fn vol(s: &Shape) -> f64 {
    volume_properties_eps(s, 1e-10, false, false)
        .unwrap()
        .0
        .mass()
}
fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs()
}

#[derive(Clone, Copy, Debug)]
enum Build {
    MakeBox,
    PrismUp,
    PrismDown,
    Sewn,
}

const BUILDS: [Build; 4] = [
    Build::MakeBox,
    Build::PrismUp,
    Build::PrismDown,
    Build::Sewn,
];

fn plane_at(o: [f64; 3], n: [f64; 3]) -> HSurface {
    let n = Dir::new(n[0], n[1], n[2]).unwrap();
    Arc::new(Surface::Plane(Plane::new(Ax3::from_pnt_dir(
        Pnt::new(o[0], o[1], o[2]),
        n,
    ))))
}

fn polygon_face(pts: &[[f64; 3]], n: [f64; 3]) -> Shape {
    let mut poly = MakePolygon::new();
    for p in pts {
        poly.add_point(&Pnt::new(p[0], p[1], p[2])).unwrap();
    }
    poly.close().unwrap();
    let w = poly.wire().unwrap().clone();
    MakeFace::surface_wire(&plane_at(pts[0], n), &w, true)
        .unwrap()
        .face_result()
        .unwrap()
        .as_shape()
        .clone()
}

/// A solid whose volume is negative is inside out: turned the right way round, as a modeller
/// would before handing it on.
fn outward(s: Shape) -> Shape {
    if vol(&s) < 0.0 {
        s.reversed()
    } else {
        s
    }
}

/// The box `lo..hi` built the way `b` says.
fn make(b: Build, lo: [f64; 3], hi: [f64; 3]) -> Shape {
    let [x0, y0, z0] = lo;
    let [x1, y1, z1] = hi;
    match b {
        Build::MakeBox => {
            occt_prim::api::MakeBox::from_corners(&Pnt::new(x0, y0, z0), &Pnt::new(x1, y1, z1))
                .solid()
                .unwrap()
                .into_shape()
        }
        Build::PrismUp => {
            let f = polygon_face(
                &[[x0, y0, z0], [x1, y0, z0], [x1, y1, z0], [x0, y1, z0]],
                [0.0, 0.0, 1.0],
            );
            let p =
                occt_prim::prism::MakePrism::new(&f, &Vec3::new(0.0, 0.0, z1 - z0), false, true)
                    .unwrap();
            outward(p.shape.clone())
        }
        Build::PrismDown => {
            // the top, wound the other way, extruded down
            let f = polygon_face(
                &[[x1, y1, z1], [x1, y0, z1], [x0, y0, z1], [x0, y1, z1]],
                [0.0, 0.0, -1.0],
            );
            let p =
                occt_prim::prism::MakePrism::new(&f, &Vec3::new(0.0, 0.0, z0 - z1), false, true)
                    .unwrap();
            outward(p.shape.clone())
        }
        Build::Sewn => {
            let c = |i: usize| -> [f64; 3] {
                [
                    if i & 1 == 0 { x0 } else { x1 },
                    if i & 2 == 0 { y0 } else { y1 },
                    if i & 4 == 0 { z0 } else { z1 },
                ]
            };
            // each face's corners in order round it, then started elsewhere and some reversed
            let quads: [([usize; 4], [f64; 3]); 6] = [
                ([0, 2, 3, 1], [0.0, 0.0, -1.0]),
                ([4, 5, 7, 6], [0.0, 0.0, 1.0]),
                ([0, 1, 5, 4], [0.0, -1.0, 0.0]),
                ([2, 6, 7, 3], [0.0, 1.0, 0.0]),
                ([0, 4, 6, 2], [-1.0, 0.0, 0.0]),
                ([1, 3, 7, 5], [1.0, 0.0, 0.0]),
            ];
            let mut sewing = occt_sewing::Sewing::new(1e-7, true, true, true, false);
            for (k, (q, n)) in quads.iter().enumerate() {
                let mut pts: Vec<[f64; 3]> = (0..4).map(|i| c(q[(i + k) % 4])).collect();
                if k % 2 == 1 {
                    pts.reverse();
                }
                sewing.add(&polygon_face(&pts, *n)).unwrap();
            }
            sewing.perform().unwrap();
            let mut ex = Explorer::find(sewing.sewed_shape(), ShapeEnum::Shell);
            let shell = Shell::from_shape_unchecked(ex.current().clone());
            ex.next();
            assert!(!ex.more(), "the six faces sew into one shell");
            outward(MakeSolid::from_shells(&[shell]).unwrap().shape().clone())
        }
    }
}

/// ∫ f over [a, b] by composite Gauss–Legendre (5 points on each of n pieces).
fn gauss(f: impl Fn(f64) -> f64, a: f64, b: f64, n: usize) -> f64 {
    let x = [
        0.0,
        0.538_469_310_105_683_1,
        -0.538_469_310_105_683_1,
        0.906_179_845_938_664,
        -0.906_179_845_938_664,
    ];
    let w = [
        0.568_888_888_888_888_9,
        0.478_628_670_499_366_5,
        0.478_628_670_499_366_5,
        0.236_926_885_056_189_1,
        0.236_926_885_056_189_1,
    ];
    let h = (b - a) / n as f64;
    let mut s = 0.0;
    for i in 0..n {
        let m = a + h * (i as f64 + 0.5);
        for k in 0..5 {
            s += w[k] * f(m + 0.5 * h * x[k]) * 0.5 * h;
        }
    }
    s
}

/// a1's repro: the 4-cube (8..12, 13..17, 3..7) turned a quarter turn about the upright line
/// through (10, 25). The orbits of radius 12..√148 meet it twice (its near face is a chord of
/// them), so the layered route builds it, through the two bottom edges at x = 8 and x = 12 whose
/// shadows coincide running opposite ways. Volume 4·(16 + π/4·84 + ∫₁₂^√148 2r·asin(√(r²−144)/r)
/// dr): the tool, the quarter annulus 8..√148 less what the tool covers twice, and the two
/// intervals' overlap.
#[test]
fn a_box_turned_partway_whatever_built_it() {
    let lo = [8.0, 13.0, 3.0];
    let hi = [12.0, 17.0, 7.0];
    let m = Motion::turn(Ax1::new(
        Pnt::new(10.0, 25.0, 5.0),
        Dir::new(0.0, 0.0, 1.0).unwrap(),
    ));
    // r = √(144 + u²) takes the square root's kink at r = 12 out of the integrand
    let i = gauss(
        |u| 2.0 * u * (u / (144.0 + u * u).sqrt()).asin(),
        0.0,
        2.0,
        64,
    );
    let ve = 4.0 * (16.0 + PI / 4.0 * 84.0 + i);
    for b in BUILDS {
        let s = sweep_solid(&make(b, lo, hi), &m, 0.0, PI / 2.0)
            .unwrap_or_else(|e| panic!("{b:?}: {e}"));
        let v = vol(&s);
        eprintln!("turned, {b:?}: volume {v} vs {ve} ({:.2e})", rel(v, ve));
        assert!(rel(v, ve) < 1e-8, "{b:?}");
    }
}

/// Slid aslant by (3, 2, 1): the box's Minkowski sum with the segment, 64 + 16·(3 + 2 + 1).
#[test]
fn a_box_slid_aslant_whatever_built_it() {
    let m = Motion::slide(Vec3::new(3.0, 2.0, 1.0));
    for b in BUILDS {
        let s = sweep_solid(&make(b, [8.0, 13.0, 3.0], [12.0, 17.0, 7.0]), &m, 0.0, 1.0)
            .unwrap_or_else(|e| panic!("{b:?}: {e}"));
        let v = vol(&s);
        eprintln!("slid, {b:?}: volume {v} vs 160 ({:.2e})", rel(v, 160.0));
        assert!(rel(v, 160.0) < 1e-9, "{b:?}");
    }
}

/// Slid along one of its faces (the faces parallel to the slide slide within themselves): a
/// hexagonal prism, 64 + 16·(3 + 2).
#[test]
fn a_box_slid_along_its_faces_whatever_built_it() {
    let m = Motion::slide(Vec3::new(3.0, 2.0, 0.0));
    for b in BUILDS {
        let s = sweep_solid(&make(b, [8.0, 13.0, 3.0], [12.0, 17.0, 7.0]), &m, 0.0, 1.0)
            .unwrap_or_else(|e| panic!("{b:?}: {e}"));
        let v = vol(&s);
        eprintln!(
            "slid along, {b:?}: volume {v} vs 144 ({:.2e})",
            rel(v, 144.0)
        );
        assert!(rel(v, 144.0) < 1e-9, "{b:?}");
    }
}

/// A bar pointing at a screw's axis, screwed half a turn at lead 6: every way of building it
/// sweeps the solid the `MakeBox` bar does.
#[test]
fn a_bar_screwed_whatever_built_it() {
    let m = Motion::screw(Ax1::from_d(D::Z), 6.0);
    let (lo, hi) = ([4.0, -2.0, -1.0], [12.0, 2.0, 1.0]);
    let mut first: Option<f64> = None;
    for b in BUILDS {
        let s = sweep_solid(&make(b, lo, hi), &m, 0.0, PI).unwrap_or_else(|e| panic!("{b:?}: {e}"));
        let v = vol(&s);
        let ve = *first.get_or_insert(v);
        eprintln!("screwed, {b:?}: volume {v} vs {ve} ({:.2e})", rel(v, ve));
        assert!(rel(v, ve) < 1e-9, "{b:?}");
    }
}

/// A line and a quarter circle about (10, 5), as one rational B-spline.
fn line_and_arc() -> HCurve {
    let h = std::f64::consts::FRAC_1_SQRT_2;
    let poles = [
        (0.0, 0.0),
        (5.0, 0.0),
        (10.0, 0.0),
        (15.0, 0.0),
        (15.0, 5.0),
    ]
    .iter()
    .map(|&(x, y)| Pnt::new(x, y, 0.0))
    .collect();
    let c = occt_geom::BSplineCurve::new_rational(
        poles,
        vec![1.0, 1.0, 1.0, h, 1.0],
        vec![0.0, 1.0, 2.0],
        vec![3, 2, 3],
        2,
        false,
        true,
    )
    .unwrap();
    Arc::new(Curve::BSpline(c))
}

/// Carried along a line and an arc, turning with the path (the box from a sketch carried along a
/// path in Thrivima): every way of building it sweeps the solid the `MakeBox` cube does.
#[test]
fn a_box_carried_along_a_path_whatever_built_it() {
    let up = Dir::new(0.0, 0.0, 1.0).unwrap();
    let m = PathMotion::new(line_and_arc(), PathOrientation::Follow { up });
    let mut first: Option<f64> = None;
    for b in BUILDS {
        let s = sweep_solid_general(&make(b, [-2.0; 3], [2.0; 3]), &m, 0.0, 2.0)
            .unwrap_or_else(|e| panic!("{b:?}: {e}"));
        let v = vol(&s);
        let ve = *first.get_or_insert(v);
        eprintln!("carried, {b:?}: volume {v} vs {ve} ({:.2e})", rel(v, ve));
        assert!(rel(v, ve) < 1e-9, "{b:?}");
    }
}
